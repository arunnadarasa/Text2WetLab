"""
Official `Tierkreis 3.2.0` (`docs.quantinuum.com/tierkreis/`) Typed Hybrid `QM/MM -> Helios Drift/Leakage
NHS DCB0129 Gate -> Zero-Oracle S-CORE SQD -> Opentrons OT-2 Reflex` Workflow (`Text2WetLab v2.4.0`).

NOTE: Do NOT import `from __future__ import annotations` in this module because `tierkreis.builder.Graph`
inspects runtime `TKR[T]` generic types on `NamedTuple` input/output schemas directly.
"""

import asyncio
import hashlib
import json
from pathlib import Path
from typing import Any, NamedTuple

from tierkreis.builder import Graph
from tierkreis.builtins import fabs, fgte, flte, fsub, tkr_and
from tierkreis.models import TKR
from tierkreis.runtime import new_sqlite_memory


class HybridScoreWorkflowInputs(NamedTuple):
    leaked_shot_fraction: TKR[float]
    max_allowed_leakage: TKR[float]
    syndrome_survival_rate: TKR[float]
    min_allowed_survival: TKR[float]
    mean_shottime_ns: TKR[float]
    max_allowed_shottime_ns: TKR[float]
    doublet_score_e0_mha: TKR[float]
    quartet_score_e0_mha: TKR[float]
    exact_dmrg_tsr_mha: TKR[float]
    approved_dispense_ul: TKR[float]


class HybridScoreWorkflowOutputs(NamedTuple):
    dcb0129_hardware_gate_pass: TKR[bool]
    chemical_precision_pass: TKR[bool]
    full_commit_gate_pass: TKR[bool]
    tsr_splitting_mha: TKR[float]
    tsr_abs_error_mha: TKR[float]
    ot2_protocol_decision: TKR[str]
    ot2_dispense_volume_ul: TKR[float]


def build_tierkreis_hybrid_score_workflow():
    """
    Constructs a statically type-checked `Tierkreis 3.2.0` `Graph(HybridScoreWorkflowInputs, HybridScoreWorkflowOutputs)`
    connecting Helios `^{137}Ba+` real-time telemetry (`MEASLEAKED_COUNT`, `SHOTTIME_NS`), `[[16, 14, 2]]`
    flag-verified QED survival, and Zero-Oracle `S-CORE SQD` Two-State Reactivity (`TSR`) energies to an
    `ifelse`-gated Opentrons OT-2 liquid-handling release node.
    """
    g = Graph(HybridScoreWorkflowInputs, HybridScoreWorkflowOutputs)

    # 1. NHS DCB0129 HAZ-CQ-001 Helios hardware drift & Ba-137 ternary leakage checks
    leak_ok = g.task(flte(g.inputs.leaked_shot_fraction, g.inputs.max_allowed_leakage))
    surv_ok = g.task(fgte(g.inputs.syndrome_survival_rate, g.inputs.min_allowed_survival))
    time_ok = g.task(flte(g.inputs.mean_shottime_ns, g.inputs.max_allowed_shottime_ns))
    hw_gate = g.task(tkr_and(g.task(tkr_and(leak_ok, surv_ok)), time_ok))

    # 2. Zero-Oracle S-CORE SQD Quartet-Doublet TSR splitting & 1.60 mHa chemical-precision gate
    tsr_mha = g.task(fsub(g.inputs.quartet_score_e0_mha, g.inputs.doublet_score_e0_mha))
    tsr_err = g.task(fabs(g.task(fsub(tsr_mha, g.inputs.exact_dmrg_tsr_mha))))
    chem_ok = g.task(flte(tsr_err, g.const(1.60)))

    # 3. Joint Commit-Gate + lazy Tierkreis ifelse branching for Opentrons OT-2 reflex dispensing
    commit_ok = g.task(tkr_and(hw_gate, chem_ok))
    decision = g.ifelse(
        commit_ok,
        g.const("RELEASE_OPENTRONS_OT2_CYP2C19_CLOPIDOGREL_REFLEX_PROTOCOL"),
        g.const("HOLD_HUMAN_CSO_AND_RECALIBRATE_HELIOS_BA137_REPUMP"),
    )
    dispense_ul = g.ifelse(
        commit_ok,
        g.inputs.approved_dispense_ul,
        g.const(0.0),
    )

    return g.finish_with_outputs(
        HybridScoreWorkflowOutputs(
            dcb0129_hardware_gate_pass=hw_gate,
            chemical_precision_pass=chem_ok,
            full_commit_gate_pass=commit_ok,
            tsr_splitting_mha=tsr_mha,
            tsr_abs_error_mha=tsr_err,
            ot2_protocol_decision=decision,
            ot2_dispense_volume_ul=dispense_ul,
        )
    )


async def _execute_tierkreis_runs_async(
    nominal_inputs: dict[str, Any],
    fault_injected_inputs: dict[str, Any],
) -> dict[str, Any]:
    wf = build_tierkreis_hybrid_score_workflow()
    graph_json = json.dumps(str(wf.data), sort_keys=True)
    graph_sha256 = hashlib.sha256(graph_json.encode("utf-8")).hexdigest()

    rt = await new_sqlite_memory()
    with rt:
        wf_id = await rt.save_workflow("Text2WetLab_v24_QM_MM_Helios_SCORE_OT2_DAG", wf)

        run_pass_id = await rt.start_new_run(wf_id, nominal_inputs)
        await rt.wait_for(run_pass_id)
        out_pass = await rt.get_outputs(run_pass_id)

        run_hold_id = await rt.start_new_run(wf_id, fault_injected_inputs)
        await rt.wait_for(run_hold_id)
        out_hold = await rt.get_outputs(run_hold_id)

    return {
        "tierkreis_version": "3.2.0",
        "runtime_backend": "new_sqlite_memory",
        "workflow_name": "Text2WetLab_v24_QM_MM_Helios_SCORE_OT2_DAG",
        "workflow_id": str(wf_id),
        "workflow_graph_sha256": graph_sha256,
        "nominal_clinical_reflex_run": {
            "run_id": str(run_pass_id),
            "inputs": nominal_inputs,
            "outputs": out_pass,
        },
        "fault_injected_leakage_hold_run": {
            "run_id": str(run_hold_id),
            "inputs": fault_injected_inputs,
            "outputs": out_hold,
        },
    }


def execute_tierkreis_hybrid_score_audit(
    *,
    leaked_shot_fraction: float,
    syndrome_survival_rate: float,
    mean_shottime_ns: float,
    doublet_score_e0_ha: float,
    quartet_score_e0_ha: float,
    exact_dmrg_tsr_mha: float = 3.1298,
    fcidump_doublet_path: Path | None = None,
) -> dict[str, Any]:
    """
    Synchronous entrypoint executing both the nominal **PASS** clinical-reflex run and a
    fault-injected **HOLD** (`Ba-137` leakage `6.80% > 2.50%` safety ceiling) run on the
    `Tierkreis 3.2.0` SQLite-backed workflow runtime.
    """
    fcidump_sha256 = None
    if fcidump_doublet_path is not None and fcidump_doublet_path.exists():
        fcidump_sha256 = hashlib.sha256(fcidump_doublet_path.read_bytes()).hexdigest()

    # Offset energies relative to -2113.0 Ha before converting to mHa so float precision stays sub-nHa
    d_rel_mha = (float(doublet_score_e0_ha) + 2113.0) * 1000.0
    q_rel_mha = (float(quartet_score_e0_ha) + 2113.0) * 1000.0

    nominal = {
        "leaked_shot_fraction": float(leaked_shot_fraction),
        "max_allowed_leakage": 0.025,
        "syndrome_survival_rate": float(syndrome_survival_rate),
        "min_allowed_survival": 0.15,
        "mean_shottime_ns": float(mean_shottime_ns),
        "max_allowed_shottime_ns": 250_000_000.0,
        "doublet_score_e0_mha": round(d_rel_mha, 6),
        "quartet_score_e0_mha": round(q_rel_mha, 6),
        "exact_dmrg_tsr_mha": float(exact_dmrg_tsr_mha),
        "approved_dispense_ul": 25.0,
    }
    fault_injected = dict(nominal)
    fault_injected["leaked_shot_fraction"] = 0.068  # Simulates laser repump unlock -> 6.8% Ba-137 leakage!

    res = asyncio.run(_execute_tierkreis_runs_async(nominal, fault_injected))
    res["fcidump_doublet_sha256"] = fcidump_sha256
    res["opentrons_ot2_reflex_manifest"] = {
        "assay": "CYP2C19_Compound_I_Clopidogrel_2Oxo_Bioactivation_Reflex",
        "robot_target": "Opentrons_OT2_P300_Single_Gen2",
        "dcb0129_hazard": "HAZ-CQ-001 (OPEN — Mandatory Pharmacist/Clinician Sign-Off)",
        "workflow_id": res["workflow_id"],
        "nominal_run_id": res["nominal_clinical_reflex_run"]["run_id"],
        "decision": res["nominal_clinical_reflex_run"]["outputs"]["ot2_protocol_decision"],
        "dispense_volume_ul": res["nominal_clinical_reflex_run"]["outputs"]["ot2_dispense_volume_ul"],
        "fault_hold_verified": (
            res["fault_injected_leakage_hold_run"]["outputs"]["full_commit_gate_pass"] is False
            and float(res["fault_injected_leakage_hold_run"]["outputs"]["ot2_dispense_volume_ul"]) == 0.0
        ),
    }
    return res
