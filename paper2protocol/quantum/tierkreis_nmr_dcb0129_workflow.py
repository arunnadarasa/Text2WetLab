"""
Official `Tierkreis 3.2.0` Typed Hybrid `Opentrons OT-2 Plasma Lock -> Benchtop 60 MHz TSP-d4 Linewidth/pH
NHS DCB0129 Gate -> Quantum MPF Deconvolution -> FBAL Cardiotoxicity Alert` Workflow (`Text2WetLab v2.5.0`).

NOTE: Do NOT import `from __future__ import annotations` in this module so `tierkreis.builder.Graph`
can inspect runtime `TKR[T]` generic types on `NamedTuple` schemas directly.
"""

import asyncio
import hashlib
import json
from typing import Any, NamedTuple

from tierkreis.builder import Graph
from tierkreis.builtins import fabs, fgte, flte, fsub, tkr_and
from tierkreis.models import TKR
from tierkreis.runtime import new_sqlite_memory


class BenchtopNMRWorkflowInputs(NamedTuple):
    tsp_fwhm_hz: TKR[float]
    max_allowed_fwhm_hz: TKR[float]
    measured_buffer_ph: TKR[float]
    target_buffer_ph: TKR[float]
    max_allowed_ph_drift: TKR[float]
    mpf_spectral_rel_residual: TKR[float]
    max_allowed_mpf_residual: TKR[float]
    deconvolved_fbal_mm: TKR[float]
    cardiotoxic_fbal_threshold_mm: TKR[float]
    approved_ot2_nmr_transfer_ul: TKR[float]


class BenchtopNMRWorkflowOutputs(NamedTuple):
    shim_linewidth_pass: TKR[bool]
    ph_chemical_shift_lock_pass: TKR[bool]
    mpf_convergence_pass: TKR[bool]
    dcb0129_nmr_commit_gate_pass: TKR[bool]
    fbal_cardiotoxicity_flag: TKR[bool]
    clinical_report_decision: TKR[str]
    ot2_flowcell_inject_volume_ul: TKR[float]


def build_tierkreis_nmr_dcb0129_workflow():
    """
    Constructs a statically type-checked `Tierkreis 3.2.0` `Graph(BenchtopNMRWorkflowInputs, BenchtopNMRWorkflowOutputs)`
    enforcing `NHS DCB0129` Hazards `HAZ-CQ-007` (pre-analytical pH / TSP-d4 shift lock) and `HAZ-CQ-008`
    (benchtop 1.41 T Halbach shim linewidth <= 1.50 Hz & MPF spectral residual <= 5.0%) via `Graph.ifelse`.
    """
    g = Graph(BenchtopNMRWorkflowInputs, BenchtopNMRWorkflowOutputs)

    shim_ok = g.task(flte(g.inputs.tsp_fwhm_hz, g.inputs.max_allowed_fwhm_hz))
    ph_err = g.task(fabs(g.task(fsub(g.inputs.measured_buffer_ph, g.inputs.target_buffer_ph))))
    ph_ok = g.task(flte(ph_err, g.inputs.max_allowed_ph_drift))
    mpf_ok = g.task(flte(g.inputs.mpf_spectral_rel_residual, g.inputs.max_allowed_mpf_residual))

    commit_ok = g.task(tkr_and(g.task(tkr_and(shim_ok, ph_ok)), mpf_ok))
    fbal_high = g.task(fgte(g.inputs.deconvolved_fbal_mm, g.inputs.cardiotoxic_fbal_threshold_mm))

    alert_branch = g.ifelse(
        fbal_high,
        g.const("RELEASE_URGENT_SACT_PHARMACIST_FBAL_CARDIOTOXICITY_REVIEW"),
        g.const("RELEASE_STANDARD_SACT_5FU_INFUSION_TDM_REPORT"),
    )
    decision = g.ifelse(
        commit_ok,
        alert_branch,
        g.const("HOLD_SHIM_OR_PH_DRIFT_ROUTE_TO_CONFIRMATORY_LC_MS_MS"),
    )
    inject_ul = g.ifelse(
        commit_ok,
        g.inputs.approved_ot2_nmr_transfer_ul,
        g.const(0.0),
    )

    return g.finish_with_outputs(
        BenchtopNMRWorkflowOutputs(
            shim_linewidth_pass=shim_ok,
            ph_chemical_shift_lock_pass=ph_ok,
            mpf_convergence_pass=mpf_ok,
            dcb0129_nmr_commit_gate_pass=commit_ok,
            fbal_cardiotoxicity_flag=fbal_high,
            clinical_report_decision=decision,
            ot2_flowcell_inject_volume_ul=inject_ul,
        )
    )


async def _run_nmr_tierkreis_audit_async(
    nominal_toxic: dict[str, Any],
    nominal_safe: dict[str, Any],
    fault_shim_drift: dict[str, Any],
    fault_ph_drift: dict[str, Any],
) -> dict[str, Any]:
    wf = build_tierkreis_nmr_dcb0129_workflow()
    graph_sha256 = hashlib.sha256(json.dumps(str(wf.data), sort_keys=True).encode("utf-8")).hexdigest()

    rt = await new_sqlite_memory()
    with rt:
        wf_id = await rt.save_workflow("Text2WetLab_v25_Benchtop_60MHz_NMR_MPF_DCB0129_DAG", wf)
        runs_out = {}
        for key, inp in [
            ("nominal_cardiotoxic_fbal_run", nominal_toxic),
            ("nominal_safe_5fu_run", nominal_safe),
            ("fault_shim_broadening_hold_run", fault_shim_drift),
            ("fault_ph_buffer_drift_hold_run", fault_ph_drift),
        ]:
            rid = await rt.start_new_run(wf_id, inp)
            await rt.wait_for(rid)
            out = await rt.get_outputs(rid)
            runs_out[key] = {"run_id": str(rid), "inputs": inp, "outputs": out}

    return {
        "tierkreis_version": "3.2.0",
        "runtime_backend": "new_sqlite_memory",
        "workflow_name": "Text2WetLab_v25_Benchtop_60MHz_NMR_MPF_DCB0129_DAG",
        "workflow_id": str(wf_id),
        "workflow_graph_sha256": graph_sha256,
        **runs_out,
    }


def execute_tierkreis_nmr_dcb0129_audit(
    *,
    mpf_spectral_rel_residual: float = 0.019,
) -> dict[str, Any]:
    base = {
        "tsp_fwhm_hz": 0.92,
        "max_allowed_fwhm_hz": 1.50,
        "measured_buffer_ph": 7.41,
        "target_buffer_ph": 7.40,
        "max_allowed_ph_drift": 0.08,
        "mpf_spectral_rel_residual": float(mpf_spectral_rel_residual),
        "max_allowed_mpf_residual": 0.05,
        "deconvolved_fbal_mm": 0.48,
        "cardiotoxic_fbal_threshold_mm": 0.32,
        "approved_ot2_nmr_transfer_ul": 200.0,
    }
    nom_safe = dict(base, deconvolved_fbal_mm=0.14)
    fault_shim = dict(base, tsp_fwhm_hz=2.35)  # Thermal Halbach magnet drift > 1.50 Hz -> HOLD!
    fault_ph = dict(base, measured_buffer_ph=7.19)  # Unbuffered plasma pH shift -> HOLD!

    res = asyncio.run(_run_nmr_tierkreis_audit_async(base, nom_safe, fault_shim, fault_ph))
    res["all_safety_invariants_verified"] = (
        res["nominal_cardiotoxic_fbal_run"]["outputs"]["dcb0129_nmr_commit_gate_pass"] is True
        and res["nominal_cardiotoxic_fbal_run"]["outputs"]["clinical_report_decision"]
        == "RELEASE_URGENT_SACT_PHARMACIST_FBAL_CARDIOTOXICITY_REVIEW"
        and res["nominal_safe_5fu_run"]["outputs"]["clinical_report_decision"]
        == "RELEASE_STANDARD_SACT_5FU_INFUSION_TDM_REPORT"
        and res["fault_shim_broadening_hold_run"]["outputs"]["dcb0129_nmr_commit_gate_pass"] is False
        and float(res["fault_shim_broadening_hold_run"]["outputs"]["ot2_flowcell_inject_volume_ul"]) == 0.0
        and res["fault_ph_buffer_drift_hold_run"]["outputs"]["dcb0129_nmr_commit_gate_pass"] is False
        and float(res["fault_ph_buffer_drift_hold_run"]["outputs"]["ot2_flowcell_inject_volume_ul"]) == 0.0
    )
    return res
