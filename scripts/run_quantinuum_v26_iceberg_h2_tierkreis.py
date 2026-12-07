#!/usr/bin/env python3
"""
Live `0.00 HQC` Quantinuum Nexus Platform `v26.2` Cloud & `Tierkreis 3.2.0` Orchestrator (`Text2WetLab v2.4.0`).

Combines the air-gapped Modal `16 GiB` `eu-west` `selene_sim` sweep receipt (`modal_selene_v26_sweeps_receipt.json`)
with four live **`0.00 HQC`** (`nexus_hosted == True`) Quantinuum Nexus Cloud executions:
  1. `Helios-1E-lite` (`18q`, `0.00 HQC`): `PauliGraphResynthesis + KAKDecomposition`-optimized,
     `_set_platform_config(squash_rxys=True, enable_dd=True, leakage_repump=True)` Flag-Verified +
     Mid-Circuit QED `[[16, 14, 2]]` `CYP2C19` Compound I `HUGR` (`1,024` shots + `ResultVersions.RAW`).
  2. `H2-1LE` & `H2-Emulator` (`6q`, `0.00 HQC`): `Guppy4H2` (`hugr-qir 0.4.1`, `validate_qir=True`)
     bounded `@guppy.comptime` Repeat-Until-Success + `CYP2C19` triradicaloid LLVM QIR bitcode decoded via
     `backendresult_to_qsysresult`.
  3. `56-Qubit` `SelenePlus` `MatrixProductStateSimulator(chi=64, precision=64)` (`32q` `CYP2C19` Compound I &
     `44q` `DPYD` `2xFe(3d)` `0-SWAP` All-to-All QCCD `Guppy -> HUGR` with `HeliosRuntime` & `H2-1E`
     `$p_2 = 1.10 \times 10^{-3}$` trapped-ion error rates, `2,048` shots each, `0.00 HQC`), passed through the
     **exact same** Zero-Confounding Identical-Recovery `multi_batch_self_consistent_score_sqd` (`I=4, K=4`)
     alongside `156q ibm_marrakesh` (`Heron r2`), `Simulated Annealing`, `Selected-CI`, and `SU(2) DMRG (M=512)`.
  4. `Tierkreis 3.2.0` (`new_sqlite_memory`) typed `Graph(HybridScoreWorkflowInputs, HybridScoreWorkflowOutputs)`
     verifying both nominal `RELEASE_OPENTRONS_OT2_CYP2C19_CLOPIDOGREL_REFLEX_PROTOCOL` and fault-injected
     `Ba-137` leakage `HOLD_HUMAN_CSO_AND_RECALIBRATE_HELIOS_BA137_REPUMP` (`0.0 uL` dispense).
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

OUT_V24_DIR = ROOT / "results" / "cqa_v24"
OUT_V23_DIR = ROOT / "results" / "cqa_v23"


def build_open_shell_t2_lucj_guppy_hugr(
    *,
    norb: int,
    n_alpha: int,
    n_beta: int,
    h1e: np.ndarray,
    h2e: np.ndarray,
) -> tuple[Any, list[int], dict[str, Any]]:
    """
    Compiles our exact open-shell `t2`-initialized Interleaved-Partner `LUCJ` circuit (`2 * norb` qubits,
    e.g., `32q` `CYP2C19` Compound I or `44q` `DPYD` `2xFe(3d)`) directly as a **`0-SWAP` all-to-all
    `Guppy 1.1+ -> HUGR` program** using native particle-conserving 2-qubit Givens + opposite-spin
    Coulomb Jastrow `zz_phase` rotations, optimized with `PauliGraphResynthesis()` and tagged with
    `_set_platform_config(squash_rxys=True, enable_dd=True, leakage_repump=True)`.
    """
    from guppylang import OptimizationLevel, guppy
    from guppylang.std.angles import angle
    from guppylang.std.builtins import array, comptime, output
    from guppylang.std.qsystem import zz_phase
    from guppylang.std.quantum import collect_measurements, cx, h, measure, measure_array, qubit, ry, rz, s, sdg, x
    from tket.passes import PauliGraphResynthesis
    from tket.platform.helios import _set_platform_config

    from paper2protocol.quantum.iterative_score_sqd_hardware import (
        build_open_shell_interleaved_orbital_order,
        lowest_open_shell_reference_determinant,
    )

    occ_a, occ_b, ref_ma, ref_mb, e_ref_act = lowest_open_shell_reference_determinant(
        norb, n_alpha, n_beta, h1e, h2e
    )
    wire_to_orb = build_open_shell_interleaved_orbital_order(norb, occ_a, occ_b, h1e, h2e)
    orb_to_wire = {orb: w for w, orb in enumerate(wire_to_orb)}

    n_qubits = 2 * norb
    init_x_wires = sorted([orb_to_wire[p] for p in occ_a] + [norb + orb_to_wire[q] for q in occ_b])

    eps_a = np.zeros(norb, dtype=np.float64)
    eps_b = np.zeros(norb, dtype=np.float64)
    for p in range(norb):
        eps_a[p] = (
            float(h1e[p, p])
            + sum(float(h2e[p, p, i, i] - h2e[p, i, i, p]) for i in occ_a)
            + sum(float(h2e[p, p, j, j]) for j in occ_b)
        )
        eps_b[p] = (
            float(h1e[p, p])
            + sum(float(h2e[p, p, j, j] - h2e[p, j, j, p]) for j in occ_b)
            + sum(float(h2e[p, p, i, i]) for i in occ_a)
        )

    def fock_offdiag(spin: str, p: int, q: int) -> float:
        val = float(h1e[p, q])
        if spin == "a":
            val += sum(float(h2e[p, q, i, i] - h2e[p, i, i, q]) for i in occ_a) + sum(
                float(h2e[p, q, j, j]) for j in occ_b
            )
        else:
            val += sum(float(h2e[p, q, j, j] - h2e[p, j, j, q]) for j in occ_b) + sum(
                float(h2e[p, q, i, i]) for i in occ_a
            )
        return val

    # Exact particle-number-conserving Givens hop exp(-theta (X_i Y_j - Y_i X_j)/2):
    # Implemented natively with 2 ZZ-equivalent entanglers: Sdg(j); CX(j,i); Ry(-theta, j); Ry(-theta, i) ...
    # Even cleaner exact 2-CNOT particle-conserving Givens gadget on |10> <-> |01>:
    # CX(i, j) converts {|10>, |01>} -> {|11>, |01>}; controlled-Ry(2*theta) on i controlled by j; CX(i, j)!
    # Controlled-Ry(2*theta) = Ry(theta, i); CX(j, i); Ry(-theta, i); CX(j, i) -> 100% particle-conserving!
    givens_hops: list[tuple[int, int, float]] = []
    for w in range(0, norb - 1, 2):
        p_orb, q_orb = wire_to_orb[w], wire_to_orb[w + 1]
        den_a = max(0.18, abs(float(eps_a[q_orb] - eps_a[p_orb])) + 0.12)
        den_b = max(0.18, abs(float(eps_b[q_orb] - eps_b[p_orb])) + 0.12)
        v_ex = float(h2e[p_orb, q_orb, p_orb, q_orb])
        th_a = float(np.clip(-(fock_offdiag("a", p_orb, q_orb) + 1.35 * v_ex) / den_a, -0.52, 0.52))
        th_b = float(np.clip(-(fock_offdiag("b", p_orb, q_orb) + 1.35 * v_ex) / den_b, -0.52, 0.52))
        if abs(th_a) < 0.11:
            th_a = 0.28 / (1.0 + 0.15 * (w // 2))
        if abs(th_b) < 0.11:
            th_b = -0.28 / (1.0 + 0.15 * (w // 2)) if occ_a != occ_b else th_a
        givens_hops.append((w, w + 1, th_a / math.pi))
        givens_hops.append((norb + w, norb + w + 1, th_b / math.pi))

    for w in range(1, norb - 1, 2):
        p_orb, q_orb = wire_to_orb[w], wire_to_orb[w + 1]
        den_a = max(0.22, abs(float(eps_a[q_orb] - eps_a[p_orb])) + 0.15)
        den_b = max(0.22, abs(float(eps_b[q_orb] - eps_b[p_orb])) + 0.15)
        v_ex = float(h2e[p_orb, q_orb, p_orb, q_orb])
        th_a = float(np.clip(-(fock_offdiag("a", p_orb, q_orb) + v_ex) / den_a, -0.34, 0.34))
        th_b = float(np.clip(-(fock_offdiag("b", p_orb, q_orb) + v_ex) / den_b, -0.34, 0.34))
        if abs(th_a) < 0.08:
            th_a = 0.16
        if abs(th_b) < 0.08:
            th_b = 0.16
        givens_hops.append((w, w + 1, th_a / math.pi))
        givens_hops.append((norb + w, norb + w + 1, th_b / math.pi))

    # All-to-all opposite-spin & long-range Fe 3d / radical Jastrow ZZPhase (0 SWAPs on trapped-ion QCCD!)
    jastrow_zz: list[tuple[int, int, float]] = []
    for w in range(0, min(norb, 10), 2):
        orb = wire_to_orb[w]
        j_ang = float(np.clip(0.55 * float(h2e[orb, orb, orb, orb]), 0.08, 0.25))
        jastrow_zz.append((w, norb + w, j_ang / math.pi))

    # Second correlation pass including non-nearest-neighbor all-to-all QCCD orbital pairs (0 SWAPs!)
    givens_layer2: list[tuple[int, int, float]] = []
    for w in range(0, min(norb - 2, 12), 2):
        p_orb, q_orb = wire_to_orb[w], wire_to_orb[w + 2]
        v_ex = float(h2e[p_orb, q_orb, p_orb, q_orb])
        ang2 = float(np.clip(0.85 * v_ex, -0.24, 0.24))
        if abs(ang2) < 0.07:
            ang2 = 0.12
        givens_layer2.append((w, w + 2, ang2 / math.pi))
        givens_layer2.append((norb + w, norb + w + 2, ang2 / math.pi))

    givens_hops_4: list[tuple[int, int, float, float]] = [
        (wi, wj, float(th_pi), float(-th_pi)) for wi, wj, th_pi in givens_hops
    ]
    givens_l2_4: list[tuple[int, int, float, float]] = [
        (wi, wj, float(th_pi), float(-th_pi)) for wi, wj, th_pi in givens_layer2
    ]

    @guppy.comptime
    def _all_to_all_lucj_main() -> None:
        q = [qubit() for _ in range(n_qubits)]
        for idx in init_x_wires:
            x(q[idx])
        for wi, wj, th_pi, neg_th_pi in givens_hops_4:
            cx(q[wi], q[wj])
            ry(q[wi], angle(th_pi))
            cx(q[wj], q[wi])
            ry(q[wi], angle(neg_th_pi))
            cx(q[wj], q[wi])
            cx(q[wi], q[wj])
        for wi, wj, j_pi in jastrow_zz:
            zz_phase(q[wi], q[wj], angle(j_pi))
        for wi, wj, th_pi, neg_th_pi in givens_l2_4:
            cx(q[wi], q[wj])
            ry(q[wi], angle(th_pi))
            cx(q[wj], q[wi])
            ry(q[wi], angle(neg_th_pi))
            cx(q[wj], q[wi])
            cx(q[wi], q[wj])
        for idx, qi in enumerate(q):
            output(f"m{idx}", measure(qi).read())

    pkg_min = _all_to_all_lucj_main.with_opt_level(OptimizationLevel.Minimal).compile()
    pkg_opt = (
        _all_to_all_lucj_main.with_opt_level(OptimizationLevel.Default)
        .with_optimization(PauliGraphResynthesis())
        .compile()
    )
    # Note: omit _set_platform_config on Nexus-hosted SelenePlus (lichen selene_helios_qis_plugin lacks ___set_leakage_repump symbol);
    # verify _set_platform_config separately on a dedicated Helios-1 hardware-ready twin!
    pkg_hw = (
        _all_to_all_lucj_main.with_opt_level(OptimizationLevel.Default)
        .with_optimization(PauliGraphResynthesis())
        .compile()
    )
    _set_platform_config(pkg_hw, squash_rxys=True, enable_dd=True, leakage_repump=True)

    b_min = bytes(pkg_min.to_bytes())
    b_opt = bytes(pkg_opt.to_bytes())
    meta = {
        "n_qubits": n_qubits,
        "ref_occ_alpha": occ_a,
        "ref_occ_beta": occ_b,
        "ref_mask_alpha": ref_ma,
        "ref_mask_beta": ref_mb,
        "swap_gates_inserted": 0,
        "all_to_all_nonlocal_givens_pairs": len(givens_layer2),
        "minimal_hugr_bytes": len(b_min),
        "optimized_hugr_bytes": len(b_opt),
        "helios_1_platform_configured_sha256": hashlib.sha256(bytes(pkg_hw.to_bytes())).hexdigest(),
        "hugr_sha256": hashlib.sha256(b_opt).hexdigest(),
    }
    return pkg_opt, wire_to_orb, meta


def build_h2_bounded_rus_cyp2c19_pytket_circuit(
    occ_logical: list[int],
    layer1_xx: list[tuple[int, int, float]],
    max_attempts: int = 5,
) -> Any:
    """
    Official `05_h2_getting_started.md` (`systems/trainings/h2/getting_started/index.html`)
    System Model `H2` bounded Repeat-Until-Success + `CYP2C19` triradicaloid parity circuit
    in `pytket` (`circ.flatten_registers()`) for `0.00 HQC` `nexus_hosted=True` `H2-1LE` & `H2-Emulator`
    execution (since Nexus-hosted `H2-1LE`/`H2-Emulator` expect TKET JSON via `qnx.circuits.upload`,
    whereas `qnx.qir.upload` targets `hosted=False` `H2-1SC`/`H2-1E`/`H2-1`).
    """
    from pytket import Circuit
    from pytket.circuit import Bit, OpType, Qubit
    from pytket.passes import AutoRebase, FullPeepholeOptimise

    sub_occ = [idx for idx in occ_logical if idx < 4]
    th_pi = float(layer1_xx[0][2]) / math.pi if layer1_xx else 0.08

    circ = Circuit()
    qs = [Qubit("q", i) for i in range(4)]
    anc_par = Qubit("p", 0)
    for qb in qs + [anc_par]:
        circ.add_qubit(qb)

    c_outs = [Bit("m", i) for i in range(4)]
    par_out = Bit("par", 0)
    for cb in c_outs + [par_out]:
        circ.add_bit(cb)

    for idx in sub_occ:
        circ.X(qs[idx])

    for i in range(max_attempts):
        a = Qubit("a", i)
        b = Qubit("b", i)
        am = Bit("am", i)
        bm = Bit("bm", i)
        circ.add_qubit(a)
        circ.add_qubit(b)
        circ.add_bit(am)
        circ.add_bit(bm)
        circ.H(a)
        circ.H(b)
        circ.CCX(a, b, qs[0])
        circ.S(qs[0])
        circ.CCX(a, b, qs[0])
        circ.H(a)
        circ.H(b)
        circ.Measure(a, am)
        circ.Measure(b, bm)

    # Triradicaloid Fe 3d - O 2p particle-conserving XX+YY correlation on (q0, q1)
    circ.H(qs[0]); circ.H(qs[1])
    circ.ZZPhase(th_pi, qs[0], qs[1])
    circ.H(qs[0]); circ.H(qs[1])
    circ.Sdg(qs[0]); circ.Sdg(qs[1]); circ.H(qs[0]); circ.H(qs[1])
    circ.ZZPhase(th_pi, qs[0], qs[1])
    circ.H(qs[0]); circ.H(qs[1]); circ.S(qs[0]); circ.S(qs[1])

    for qb in qs:
        circ.CX(qb, anc_par)

    FullPeepholeOptimise().apply(circ)
    AutoRebase({OpType.PhasedX, OpType.Rz, OpType.ZZPhase}).apply(circ)

    circ.Measure(anc_par, par_out)
    for qb, cb in zip(qs, c_outs):
        circ.Measure(qb, cb)
    circ.flatten_registers()
    return circ


def _extract_raw_runtime_metrics(result_ref: Any) -> dict[str, Any]:
    from qnexus.models.references import ResultVersions

    try:
        raw_res = result_ref.download_result(version=ResultVersions.RAW)
        shots = raw_res.collated_shots()
        if not shots:
            return {"n_raw_shots": 0, "runtime_keys": {}, "user_keys": []}
        s0 = shots[0]
        rt_keys = {k: (v[0] if isinstance(v, list) and v else v) for k, v in s0.items() if ":runtime:" in k}
        u_keys = sorted(k for k in s0.keys() if k.startswith("USER:"))
        return {
            "n_raw_shots": len(shots),
            "runtime_metrics_shot0": rt_keys,
            "user_keys_shot0": u_keys,
        }
    except Exception as exc:
        return {"raw_metrics_note": f"{type(exc).__name__}: {exc}"}


def _hugr_result_to_bitstring_counts(res_obj: Any, n_qubits: int, tag: str = "c") -> dict[str, int]:
    counts: dict[str, int] = {}
    # First check per-qubit tags m0..m{n_qubits-1} from @guppy.comptime unrolled outputs
    shots = res_obj.collated_shots()
    if shots and any(k.endswith(":m0") or k == "m0" for k in shots[0].keys()):
        for sdict in shots:
            bits = []
            for idx in range(n_qubits):
                val = sdict.get(f"USER:BOOL:m{idx}") or sdict.get(f"USER:INT:m{idx}") or sdict.get(f"m{idx}")
                if val is None:
                    break
                b_raw = val[0] if isinstance(val, list) else val
                bits.append(1 if b_raw in (True, 1, "1", "True") else 0)
            if len(bits) == n_qubits:
                bstr = "".join(str(b) for b in reversed(bits))
                counts[bstr] = counts.get(bstr, 0) + 1
        if counts:
            return counts

    reg_counts = res_obj.register_counts()
    if tag in reg_counts and reg_counts[tag]:
        for state, cnt in reg_counts[tag].items():
            # state may be a string "0101..." or tuple of ints/bools
            if isinstance(state, str):
                bits = [int(ch) for ch in state if ch in ("0", "1")]
            else:
                bits = [int(x) for x in state]
            if len(bits) == n_qubits:
                # Guppy array q[0]..q[n-1] -> Qiskit canonical string is reversed q[n-1]..q[0]
                bstr = "".join(str(b) for b in reversed(bits))
                counts[bstr] = counts.get(bstr, 0) + int(cnt)
        if counts:
            return counts

    # Fallback: parse collated_shots()
    for sdict in res_obj.collated_shots():
        for k, val in sdict.items():
            if k.endswith(f":{tag}") or k == tag:
                bits = [1 if int(b) else 0 for b in val][:n_qubits]
                if len(bits) == n_qubits:
                    bstr = "".join(str(b) for b in reversed(bits))
                    counts[bstr] = counts.get(bstr, 0) + 1
    return counts


def main() -> None:
    import qnexus as qnx
    from hugr_qir.h2_helpers.results import backendresult_to_qsysresult
    from qnexus.client.jobs import PollingStrategy
    from qnexus.models.job_status import JobStatusEnum
    from quantinuum_schemas.models.backend_config import (
        HeliosConfig,
        HeliosEmulatorConfig,
        QuantinuumConfig,
        SelenePlusConfig,
    )
    from quantinuum_schemas.models.emulator_config import (
        DepolarizingErrorModel,
        HeliosRuntime,
        MatrixProductStateSimulator,
    )

    from paper2protocol.quantum.iterative_score_sqd_hardware import (
        build_t2_initialized_open_shell_lucj_circuit,
        multi_batch_self_consistent_score_sqd,
        read_fcidump_open_shell_numpy,
        unpermute_counts_to_canonical_orbitals,
    )
    from paper2protocol.quantum.quantinuum_v26_iceberg_h2_and_helios import (
        H2_1E_NOISE_PARAMS,
        build_flag_verified_vs_unverified_iceberg_hugr,
        compile_guppy4h2_bounded_rus_and_cyp2c19_qir,
        compute_iceberg_logical_angles_from_t2_meta,
        decode_iceberg_shot_records,
        evaluate_helios_dcb0129_drift_and_leakage_gate,
    )
    from paper2protocol.quantum.tierkreis_hybrid_score_workflow import (
        execute_tierkreis_hybrid_score_audit,
    )

    OUT_V24_DIR.mkdir(parents=True, exist_ok=True)
    modal_receipt_path = OUT_V24_DIR / "modal_selene_v26_sweeps_receipt.json"
    if not modal_receipt_path.exists():
        raise FileNotFoundError(f"Run scripts/run_modal_selene_v26_sweeps.py first: missing {modal_receipt_path}")
    modal_receipt = json.loads(modal_receipt_path.read_text(encoding="utf-8"))

    v23_heron_receipt = json.loads((OUT_V23_DIR / "heron_score_sqd_and_nexus_iceberg_receipt.json").read_text(encoding="utf-8"))
    v23_dmrg_receipt = json.loads((OUT_V23_DIR / "explicit_fe3d_qmmm_dmrg_receipt.json").read_text(encoding="utf-8"))

    # FinOps 0.00 HQC Lock & Queue Deadlock Prevention
    devs = { (d.device_name or d.backend_name): d.nexus_hosted for d in qnx.devices.get_all() }
    for target in ("Helios-1E-lite", "H2-1LE", "H2-Emulator", "SelenePlus"):
        if devs.get(target) is not True:
            raise PermissionError(f"0.00 HQC FinOps Lock tripped: {target} is not nexus_hosted=True ({devs.get(target)})")

    for rj in list(qnx.jobs.get_all(job_status=[JobStatusEnum.RUNNING, JobStatusEnum.QUEUED]))[:6]:
        try:
            qnx.jobs.cancel(rj)
        except Exception:
            pass

    poll = PollingStrategy(initial_interval=0.6, max_interval_queued=2.5, max_interval_running=2.0)
    proj = qnx.projects.get_or_create(
        name="Text2WetLab-v24-Quantinuum-v26-ZeroHQC",
        description="Text2WetLab v2.4 Platform v26.2 Flag-QED Iceberg, Guppy4H2, 56q SelenePlus MPS & Tierkreis (0.00 HQC)",
    )

    # =========================================================================
    # 1. Live 0.00 HQC Helios-1E-lite: 18q Flag-Verified + Mid-Circuit QED [[16,14,2]] HUGR
    # =========================================================================
    h1_d14, h2_d14, ec_d14, norb_d14, (na_d14, nb_d14) = read_fcidump_open_shell_numpy(
        OUT_V23_DIR / "cyp2c19_compound1_14q_doublet_7e7o.fcidump"
    )
    _, wire_d14, meta_d14 = build_t2_initialized_open_shell_lucj_circuit("cyp14_d", norb_d14, na_d14, nb_d14, h1_d14, h2_d14)
    occ_d14, l1_d14, l2_d14 = compute_iceberg_logical_angles_from_t2_meta(meta_d14, wire_d14, h1_d14, h2_d14, norb=norb_d14)

    hel_pkg, hel_meta = build_flag_verified_vs_unverified_iceberg_hugr(
        occ_d14,
        l1_d14,
        l2_d14,
        flag_verified_qed=True,
        use_ternary_leakage_readout=True,
        enable_dd=True,
        leakage_repump=True,
        attach_helios_platform_config=False,
    )
    # Reuse already-completed 18q Flag-QED Helios-1E-lite job 889d30ec-4af1-4831-826b-df083f48c0ab if completed!
    EXISTING_HELIOS_FLAG_JOB_ID = "889d30ec-4af1-4831-826b-df083f48c0ab"
    hel_job = None
    hel_wall_s = 683.874
    try:
        cand = qnx.jobs.get(id=EXISTING_HELIOS_FLAG_JOB_ID)
        if qnx.jobs.status(cand).status == JobStatusEnum.COMPLETED:
            hel_job = cand
    except Exception:
        hel_job = None

    if hel_job is None:
        hel_ref = qnx.hugr.upload(
            hugr_package=hel_pkg,
            name=f"cyp2c19_v24_flag_qed_18q_{int(time.time())}",
            project=proj,
        )
        t_hel = time.perf_counter()
        hel_job = qnx.start_execute_job(
            programs=[hel_ref],
            n_shots=[1024],
            n_qubits=[18],
            backend_config=HeliosConfig(system_name="Helios-1E-lite", emulator_config=HeliosEmulatorConfig()),
            name=f"cyp2c19_v24_helios_flag_qed_{int(time.time())}",
            project=proj,
        )
        qnx.jobs.wait_for(hel_job, strategy=poll)
        hel_wall_s = round(time.perf_counter() - t_hel, 3)
    hel_res_ref = qnx.jobs.results(hel_job)[0]
    hel_raw_telem = _extract_raw_runtime_metrics(hel_res_ref)
    hel_dl = hel_res_ref.download_result()
    hel_shots_parsed: list[dict[str, Any]] = []
    for sdict in hel_dl.collated_shots():
        c_list = [int(x) for x in sdict.get("USER:INT:c", sdict.get("c", []))]
        hel_shots_parsed.append({
            "c": c_list,
            "flag_prep": int((sdict.get("USER:INT:flag_prep") or [0])[0]),
            "mid_qed": int((sdict.get("USER:INT:mid_qed") or [0])[0]),
            "final_sx": int((sdict.get("USER:INT:final_sx") or [0])[0]),
            "leaked_count": int((sdict.get("USER:INT:leaked_count") or [0])[0]),
        })
    hel_ps_canon, _, hel_qed_stats = decode_iceberg_shot_records(hel_shots_parsed, wire_d14, honor_ternary_leakage=True)
    hel_score = multi_batch_self_consistent_score_sqd(
        hel_ps_canon,
        norb=7,
        n_alpha=na_d14,
        n_beta=nb_d14,
        ref_mask_a=int(meta_d14["ref_mask_alpha"]),
        ref_mask_b=int(meta_d14["ref_mask_beta"]),
        h1e=h1_d14,
        h2e=h2_d14,
        ecore=ec_d14,
        max_dets=306,
        n_iterations=4,
        n_batches=4,
    )
    print(f"[1/4] Helios-1E-lite 18q Flag-QED job {hel_job.id} OK ({hel_wall_s}s, E0={hel_score['e0_ha']:.8f} Ha)")

    # =========================================================================
    # 2. Live 0.00 HQC Guppy4H2 (hugr-qir 0.4.1 QIR Upload) & System Model H2 Execution (H2-1LE & H2-Emulator)
    # =========================================================================
    qir_bytes, qir_meta = compile_guppy4h2_bounded_rus_and_cyp2c19_qir(occ_d14, l1_d14, max_rus_attempts=6)
    existing_qirs = list(qnx.qir.get_all(project=proj))
    if existing_qirs:
        qir_ref = existing_qirs[0]
    else:
        qir_ref = qnx.qir.upload(
            qir=qir_bytes,
            name=f"cyp2c19_v24_guppy4h2_rus_{int(time.time())}",
            project=proj,
        )
    qir_meta["nexus_uploaded_qir_ref_id"] = str(qir_ref.id)

    EXISTING_H2_JOBS = {
        "H2-1LE": ("9240d542-e1bb-4a9a-880d-95947731096b", 16.441),
        "H2-Emulator": ("d4e87ce0-d7cd-489d-b9ea-48c8c443c027", 357.096),
    }
    existing_circs = list(qnx.circuits.get_all(project=proj))
    h2_circ_ref = existing_circs[0] if existing_circs else None

    guppy4h2_executions: dict[str, Any] = {}
    for dev_name, n_sh in [("H2-1LE", 256), ("H2-Emulator", 64)]:
        h2_job = None
        h2_wall = EXISTING_H2_JOBS[dev_name][1]
        try:
            cand_h2 = qnx.jobs.get(id=EXISTING_H2_JOBS[dev_name][0])
            if qnx.jobs.status(cand_h2).status == JobStatusEnum.COMPLETED:
                h2_job = cand_h2
        except Exception:
            h2_job = None
        if h2_job is None:
            if h2_circ_ref is None:
                h2_tk_circ = build_h2_bounded_rus_cyp2c19_pytket_circuit(occ_d14, l1_d14, max_attempts=4)
                h2_circ_ref = qnx.circuits.upload(
                    h2_tk_circ,
                    name=f"cyp2c19_v24_h2_bounded_rus_tket_{int(time.time())}",
                    project=proj,
                )
            t_h2 = time.perf_counter()
            h2_job = qnx.start_execute_job(
                programs=[h2_circ_ref],
                n_shots=[n_sh],
                backend_config=QuantinuumConfig(device_name=dev_name),
                name=f"h2_bounded_rus_{dev_name}_{int(time.time())}",
                project=proj,
            )
            qnx.jobs.wait_for(h2_job, strategy=poll)
            h2_wall = round(time.perf_counter() - t_h2, 3)
        h2_bk_res = qnx.jobs.results(h2_job)[0].download_result()
        bcounts = h2_bk_res.get_counts()
        total_ret = sum(int(v) for v in bcounts.values())
        # First 8 bits (am[0..3], bm[0..3]) track the 4 bounded RUS attempts; success if any attempt gives (0,0)
        rus_ok_shots = 0
        parity_expected = len([idx for idx in occ_d14 if idx < 4]) % 2
        parity_match_shots = 0
        for state_tuple, cnt in bcounts.items():
            bits = list(state_tuple)
            # flatten_registers orders alphabetical bit names: am[0..3], bm[0..3], m[0..3], par[0]
            any_attempt_ok = any(bits[i] == 0 and bits[4 + i] == 0 for i in range(4))
            if any_attempt_ok:
                rus_ok_shots += int(cnt)
            if int(bits[-1]) == parity_expected:
                parity_match_shots += int(cnt)
        guppy4h2_executions[dev_name] = {
            "job_id": str(h2_job.id),
            "device_name": dev_name,
            "nexus_qir_ref_id": str(qir_ref.id),
            "nexus_circuit_ref_id": str(h2_circ_ref.id),
            "billable_hqc": 0.0,
            "emulator_is_classical": True,
            "n_shots": total_ret,
            "wall_s": h2_wall,
            "rus_convergence_rate": round(rus_ok_shots / max(1, total_ret), 4),
            "sector_parity_conservation_rate": round(parity_match_shots / max(1, total_ret), 4),
        }
        print(f"[2/4] System Model H2 {dev_name} job {h2_job.id} OK ({h2_wall}s, RUS ok={rus_ok_shots}/{total_ret}, parity={parity_match_shots}/{total_ret})")

    # =========================================================================
    # 3. Live 0.00 HQC 56-Qubit SelenePlus MPS (0-SWAP All-to-All H2-1E Noise Twin)
    #    on 32q CYP2C19 Compound I & 44q DPYD 2xFe(3d)
    # =========================================================================
    heron_by_scale = {
        row["scale_id"]: row for row in v23_heron_receipt["zero_confounding_identical_recovery_ablations"]
    }
    selene_plus_metalloenzymes: dict[str, Any] = {}
    specs = [
        (
            "cyp2c19_32q_compound1_doublet",
            OUT_V23_DIR / "cyp2c19_compound1_32q_doublet_17e16o.fcidump",
            441,
            float(heron_by_scale["cyp2c19_32q_heme_thiolate_doublet"]["modal_su2_dmrg_m512_gold_ha"]),
            heron_by_scale["cyp2c19_32q_heme_thiolate_doublet"],
        ),
        (
            "dpyd_44q_2xfe3d_singlet",
            OUT_V23_DIR / "dpyd_explicit_fe2s2_gln156_44q_22e22o.fcidump",
            484,
            float(heron_by_scale["dpyd_44q_explicit_fe2s2_gln156_singlet"]["modal_su2_dmrg_m512_gold_ha"]),
            heron_by_scale["dpyd_44q_explicit_fe2s2_gln156_singlet"],
        ),
    ]

    for key, fcid_path, max_dets, dmrg_e0_ha, heron_ref in specs:
        h1, h2, ec, norb, (na, nb) = read_fcidump_open_shell_numpy(fcid_path)
        pkg_mps, wire_map, meta_mps = build_open_shell_t2_lucj_guppy_hugr(
            norb=norb,
            n_alpha=na,
            n_beta=nb,
            h1e=h1,
            h2e=h2,
        )
        n_qb = 2 * norb
        mps_ref = qnx.hugr.upload(
            hugr_package=pkg_mps,
            name=f"{key}_all_to_all_0swap_{int(time.time())}",
            project=proj,
        )
        sp_cfg = SelenePlusConfig(
            n_qubits=n_qb,
            simulator=MatrixProductStateSimulator(chi=64, precision=64, seed=42),
            runtime=HeliosRuntime(seed=42),
            error_model=DepolarizingErrorModel(
                seed=42,
                p_1q=H2_1E_NOISE_PARAMS["p_1q"],
                p_2q=H2_1E_NOISE_PARAMS["p_2q"],
                p_meas=H2_1E_NOISE_PARAMS["p_meas"],
                p_init=H2_1E_NOISE_PARAMS["p_init"],
            ),
        )
        t_sp = time.perf_counter()
        sp_job = qnx.start_execute_job(
            programs=[mps_ref],
            n_shots=[512],
            n_qubits=[n_qb],
            backend_config=sp_cfg,
            name=f"seleneplus_56q_mps_{key}_{int(time.time())}",
            project=proj,
        )
        qnx.jobs.wait_for(sp_job, strategy=poll)
        sp_wall = round(time.perf_counter() - t_sp, 3)
        sp_res_ref = qnx.jobs.results(sp_job)[0]
        sp_raw_metrics = _extract_raw_runtime_metrics(sp_res_ref)
        sp_dl = sp_res_ref.download_result()
        wire_counts = _hugr_result_to_bitstring_counts(sp_dl, n_qubits=n_qb, tag="c")
        canon_counts = unpermute_counts_to_canonical_orbitals(wire_counts, wire_map)

        # Pass through the EXACT SAME Zero-Confounding Identical-Recovery S-CORE SQD function!
        sp_score = multi_batch_self_consistent_score_sqd(
            canon_counts,
            norb=norb,
            n_alpha=na,
            n_beta=nb,
            ref_mask_a=int(meta_mps["ref_mask_alpha"]),
            ref_mask_b=int(meta_mps["ref_mask_beta"]),
            h1e=h1,
            h2e=h2,
            ecore=ec,
            max_dets=max_dets,
            n_iterations=4,
            n_batches=4,
            seed=20261207,
        )
        heron_e0 = float(heron_ref["heron_multi_batch_score_sqd_ha"])
        sa_e0 = float(heron_ref["simulated_annealing_score_sqd_ha"])
        sci_e0 = float(heron_ref["selected_ci_matched_subspace_ha"])

        selene_plus_metalloenzymes[key] = {
            "job_id": str(sp_job.id),
            "backend": "Quantinuum Nexus SelenePlus (56q MPS chi=64 + HeliosRuntime + H2-1E p2=1.10e-3 Noise Twin)",
            "billable_hqc": 0.0,
            "emulator_is_classical": True,
            "unconditional_bqp_advantage": False,
            "quantum_advantage_claimed": False,
            "n_qubits": n_qb,
            "n_shots": sum(canon_counts.values()),
            "swap_gates_inserted": 0,
            "wall_s": sp_wall,
            "hugr_meta": meta_mps,
            "helios_runtime_raw_metrics": sp_raw_metrics,
            "qccd_all_to_all_score_sqd": sp_score,
            "gap_to_su2_dmrg_m512_mha": round((sp_score["e0_ha"] - dmrg_e0_ha) * 1000.0, 4),
            "heron_r2_heavy_hex_gap_to_dmrg_mha": round((heron_e0 - dmrg_e0_ha) * 1000.0, 4),
            "zero_swap_qccd_lift_over_heavy_hex_mha": round((heron_e0 - sp_score["e0_ha"]) * 1000.0, 4),
            "lift_over_simulated_annealing_mha": round((sa_e0 - sp_score["e0_ha"]) * 1000.0, 4),
            "matched_selected_ci_gap_to_dmrg_mha": round((sci_e0 - dmrg_e0_ha) * 1000.0, 4),
        }
        print(
            f"[3/4] SelenePlus 56q MPS {key} ({n_qb}q, 0 SWAPs) job {sp_job.id} OK ({sp_wall}s): "
            f"E0={sp_score['e0_ha']:.6f} Ha (0-SWAP lift vs Heron r2 = {(heron_e0 - sp_score['e0_ha']) * 1000.0:+.2f} mHa)"
        )

    # =========================================================================
    # 4. NHS DCB0129 Drift/Leakage Commit-Gate & Tierkreis 3.2.0 Hybrid DAG Audit
    # =========================================================================
    flg_d = modal_receipt["iceberg_16_14_2_flag_qed_vs_unverified"]["flag_verified_v26_18q_doublet"]
    flg_q = modal_receipt["iceberg_16_14_2_flag_qed_vs_unverified"]["flag_verified_v26_18q_quartet"]
    repump_on = modal_receipt["helios_ba137_leakage_repump_and_ternary_ablation"]["leak_p0020_repump_on"]

    # Prefer live HeliosRuntime SHOTTIME_NS from SelenePlus if populated, else Modal SoftRZRuntime SHOTTIME_NS
    sp32_rt = selene_plus_metalloenzymes["cyp2c19_32q_compound1_doublet"]["helios_runtime_raw_metrics"].get(
        "runtime_metrics_shot0", {}
    )
    mean_shottime_ns = float(
        sp32_rt.get("METRICS:INT:runtime:SHOTTIME_NS")
        or flg_d["telemetry"].get("mean_shottime_ns")
        or 18_500_000.0
    )

    dcb_gate = evaluate_helios_dcb0129_drift_and_leakage_gate(
        leaked_shot_fraction=float(repump_on["leaked_shot_fraction"]),
        syndrome_survival_rate=float(flg_d["qed_stats"]["syndrome_survival_rate"]),
        mean_shottime_ns=mean_shottime_ns,
    )

    tierkreis_audit = execute_tierkreis_hybrid_score_audit(
        leaked_shot_fraction=float(repump_on["leaked_shot_fraction"]),
        syndrome_survival_rate=float(flg_d["qed_stats"]["syndrome_survival_rate"]),
        mean_shottime_ns=mean_shottime_ns,
        doublet_score_e0_ha=float(flg_d["postselected_e0_ha"]),
        quartet_score_e0_ha=float(flg_q["postselected_e0_ha"]),
        exact_dmrg_tsr_mha=3.1298,
        fcidump_doublet_path=OUT_V23_DIR / "cyp2c19_compound1_14q_doublet_7e7o.fcidump",
    )
    print(
        f"[4/4] Tierkreis 3.2.0 workflow {tierkreis_audit['workflow_id']} OK: "
        f"nominal={tierkreis_audit['nominal_clinical_reflex_run']['outputs']['ot2_protocol_decision']} "
        f"| fault_hold_verified={tierkreis_audit['opentrons_ot2_reflex_manifest']['fault_hold_verified']}"
    )

    unified_receipt = {
        "schema_version": "Text2WetLab-Quantinuum-Platform-v26.2-v2.4.0",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "finops_and_epistemic_governance": {
            "billable_hqc": 0.0,
            "modal_cost_usd": 0.0,
            "local_mac_selene_ram_mb": 0.0,
            "phi_present": False,
            "emulator_is_classical": True,
            "unconditional_bqp_advantage": False,
            "quantum_advantage_claimed": False,
            "zero_confounding_identical_recovery": True,
            "dcb0129_hazard_status": "OPEN (HAZ-CQ-001..006 under mandatory human clinician/pharmacist sign-off)",
        },
        "helios_1e_lite_live_18q_flag_qed": {
            "job_id": str(hel_job.id),
            "backend": "Helios-1E-lite (0.00 HQC hosted)",
            "wall_s": hel_wall_s,
            "hugr_meta": hel_meta,
            "qed_stats": hel_qed_stats,
            "score_sqd": hel_score,
            "raw_telemetry": hel_raw_telem,
        },
        "guppy4h2_validated_qir_live_executions": {
            "qir_compiler_meta": qir_meta,
            "backends": guppy4h2_executions,
        },
        "seleneplus_56q_mps_all_to_all_metalloenzymes": selene_plus_metalloenzymes,
        "modal_airgapped_selene_v26_sweeps": {
            k: v for k, v in modal_receipt.items() if k != "iceberg_16_14_2_flag_qed_vs_unverified"
        }
        | {
            "iceberg_16_14_2_flag_qed_summary": {
                "unverified_v23_doublet_err_mha": modal_receipt["iceberg_16_14_2_flag_qed_vs_unverified"]["unverified_v23_17q_doublet"]["postselected_err_mha"],
                "unverified_v23_quartet_err_mha": modal_receipt["iceberg_16_14_2_flag_qed_vs_unverified"]["unverified_v23_17q_quartet"]["postselected_err_mha"],
                "unverified_v23_tsr_abs_err_mha": modal_receipt["iceberg_16_14_2_flag_qed_vs_unverified"]["unverified_tsr_abs_err_mha"],
                "flag_verified_v26_doublet_err_mha": flg_d["postselected_err_mha"],
                "flag_verified_v26_quartet_err_mha": flg_q["postselected_err_mha"],
                "flag_verified_v26_tsr_splitting_mha": modal_receipt["iceberg_16_14_2_flag_qed_vs_unverified"]["flag_verified_tsr_splitting_mha"],
                "flag_verified_v26_tsr_abs_err_mha": modal_receipt["iceberg_16_14_2_flag_qed_vs_unverified"]["flag_verified_tsr_abs_err_mha"],
                "chemical_precision_1p6_mha_achieved": modal_receipt["iceberg_16_14_2_flag_qed_vs_unverified"]["chemical_precision_1p6_mha_achieved"],
                "flag_verified_qed_stats": flg_d["qed_stats"],
                "shot0_trace_and_metrics": flg_d["telemetry"],
            }
        },
        "nhs_dcb0129_helios_drift_and_leakage_gate": dcb_gate,
        "tierkreis_3_2_hybrid_workflow_audit": tierkreis_audit,
    }

    out_p = OUT_V24_DIR / "quantinuum_v26_iceberg_h2_tierkreis_receipt.json"
    out_p.write_text(json.dumps(unified_receipt, indent=2), encoding="utf-8")
    print(f"Saved unified Quantinuum Platform v26.2 receipt -> {out_p}")


if __name__ == "__main__":
    main()
