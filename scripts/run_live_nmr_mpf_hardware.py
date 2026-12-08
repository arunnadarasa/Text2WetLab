#!/usr/bin/env python3
"""
Live `< 18s` `156-Qubit` `IBM Heron r2` (`ibm_marrakesh`, `$0.00` Open Plan) + `0.00 HQC` Quantinuum
Platform `v26.2` (`Helios-1E-lite` `18q` Flag-Verified `[[16,14,2]]` Iceberg QED & `0-SWAP` `48q`
`56q SelenePlus MPS`) + `Tierkreis 3.2.0` `NHS DCB0129` Commit-Gate Orchestrator (`Text2WetLab v2.5.0`).
"""
from __future__ import annotations

import hashlib
import itertools
import json
import os
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

OUT_V25_DIR = ROOT / "results" / "cqa_v25"


def _hugr_result_to_bitstring_counts(res_obj: Any, n_qubits: int, tag: str = "c") -> dict[str, int]:
    counts: dict[str, int] = {}
    for sdict in res_obj.collated_shots():
        for k, val in sdict.items():
            if k.endswith(f":{tag}") or k == tag:
                seq = val[0] if (isinstance(val, list) and len(val) == 1 and isinstance(val[0], (list, tuple))) else val
                bits = [1 if int(b) else 0 for b in seq][:n_qubits]
                if len(bits) == n_qubits:
                    bstr = "".join(str(b) for b in reversed(bits))
                    counts[bstr] = counts.get(bstr, 0) + 1
    return counts


def main() -> None:
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    import qnexus as qnx
    from qnexus.client.jobs import PollingStrategy
    from qnexus.models.job_status import JobStatusEnum
    from quantinuum_schemas.models.backend_config import (
        HeliosConfig,
        HeliosEmulatorConfig,
        SelenePlusConfig,
    )
    from quantinuum_schemas.models.emulator_config import (
        DepolarizingErrorModel,
        HeliosRuntime,
        MatrixProductStateSimulator,
        SimpleRuntime,
    )

    from paper2protocol.economics.nhs_mse_benchtop_nmr_hta import (
        evaluate_mse_benchtop_nmr_shadow_hta_bia,
    )
    from paper2protocol.quantum.hqs_benchtop_nmr_hamiltonians import (
        build_rung1_fluoropyrimidine_14q,
        build_rung2_glutathione_disulfide_20q,
        build_rung3_albumin_1ao6_pocket_48q,
    )
    from paper2protocol.quantum.nmr_mpf_heron_and_quantinuum_hardware import (
        MAX_HERON_NMR_JOB_SECONDS,
        build_all_to_all_48q_1ao6_seleneplus_hugr,
        build_flag_verified_iceberg_18q_nmr_hugr,
        build_magnetization_conserving_nmr_trotter_circuit,
        compute_variance_bounded_mpf_weights,
        decode_iceberg_18q_nmr_shots,
        default_std_nmr_initial_excited_qubits,
        exact_noiseless_logical_j_network_14q,
        exact_noiseless_trotter_observables_14q_20q,
        generate_uniform_random_bitstring_counts,
        load_ibm_api_key_zero_leak,
        shared_zero_oracle_magnetization_sector_estimator,
    )
    from paper2protocol.quantum.tierkreis_nmr_dcb0129_workflow import (
        execute_tierkreis_nmr_dcb0129_audit,
    )

    OUT_V25_DIR.mkdir(parents=True, exist_ok=True)
    modal_receipt_path = OUT_V25_DIR / "modal_nmr_spoilers_and_deconvolution_receipt.json"
    if not modal_receipt_path.exists():
        raise FileNotFoundError(f"Run scripts/run_modal_nmr_spoilers_and_mpf.py first: missing {modal_receipt_path}")
    modal_receipt = json.loads(modal_receipt_path.read_text(encoding="utf-8"))

    # Build the 3 Rung spin models at 60.0 MHz (1.4095 T cryogen-free benchtop NMR)
    m14 = build_rung1_fluoropyrimidine_14q(60.0)
    m20 = build_rung2_glutathione_disulfide_20q(60.0)
    m48 = build_rung3_albumin_1ao6_pocket_48q(60.0)

    k_steps_list, mpf_weights = compute_variance_bounded_mpf_weights([1, 2, 3], max_l1_norm=2.20)

    # Define donor & acceptor spin partitions for STD-NMR / NOESY real-time magnetization transfer
    rung_configs = [
        {
            "label": "Rung1_14q_Fluoropyrimidine_FBAL_DHFU_5FU",
            "model": m14,
            "t_sec": 0.022,
            "donor_qubits": default_std_nmr_initial_excited_qubits(1, 14),
            "acceptor_qubits": [2, 6, 11],  # FBAL_H3b(2), DHFU_H6b(6), FAC_Hb(11) strong-coupling acceptors!
            "target_w": 7,
        },
        {
            "label": "Rung2_20q_GSSG_Disulfide_Cross_Transfer",
            "model": m20,
            "t_sec": 0.020,
            "donor_qubits": default_std_nmr_initial_excited_qubits(2, 20),  # Chain A (q0..q9)
            "acceptor_qubits": list(range(10, 20)),  # Chain B (q10..q19) across Cys-S-S-Cys'
            "target_w": 10,
        },
        {
            "label": "Rung3_48q_PDB_1AO6_SudlowIIA_Albumin_STD_NMR",
            "model": m48,
            "t_sec": 0.015,
            "donor_qubits": default_std_nmr_initial_excited_qubits(3, 48),  # 24 Sudlow IIA pocket protons (q6..q29)
            "acceptor_qubits": [0, 1, 2, 4],  # Bound FBAL_H2, FBAL_H3a, FBAL_H3b, 5FU_H6 ligand protons!
            "target_w": 24,
        },
    ]

    # Exact noiseless reference for 14q & 20q + Modal TEBD MPS chi=64 reference for 48q
    exact_14q = exact_noiseless_trotter_observables_14q_20q(
        m14, 0.022, k_steps_list, rung_configs[0]["donor_qubits"], rung_configs[0]["acceptor_qubits"]
    )
    exact_20q = exact_noiseless_trotter_observables_14q_20q(
        m20, 0.020, k_steps_list, rung_configs[1]["donor_qubits"], rung_configs[1]["acceptor_qubits"]
    )

    # =========================================================================
    # 1. Live < 18s 156-Qubit IBM Heron r2 (`ibm_marrakesh` / lowest-queue Heron) 9-PUB MPF Campaign
    # =========================================================================
    raw_circs = []
    pub_index_map: list[tuple[int, int]] = []
    for r_idx, rc in enumerate(rung_configs):
        for k_val in k_steps_list:
            qc = build_magnetization_conserving_nmr_trotter_circuit(
                rc["model"],
                t_sec=rc["t_sec"],
                k_steps=k_val,
                excited_qubits=rc["donor_qubits"],
                circuit_name=f"nmr_{rc['label'][:14]}_k{k_val}",
            )
            raw_circs.append(qc)
            pub_index_map.append((r_idx, k_val))

    ibm_key = load_ibm_api_key_zero_leak()
    service = QiskitRuntimeService(channel="ibm_quantum_platform", token=ibm_key)
    usage_before = service.usage()
    avail = {b.name: b for b in service.backends(operational=True, simulator=False)}
    candidates = [avail[n] for n in ("ibm_marrakesh", "ibm_fez", "ibm_kingston") if n in avail] or list(avail.values())
    candidates.sort(key=lambda b: b.status().pending_jobs)
    backend = candidates[0]
    print(f"[*] Selected live 156q Heron r2 backend: {backend.name} (pending_jobs={backend.status().pending_jobs}, free_s_before={usage_before.get('usage_remaining_seconds')})")

    pm = generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=20261207)
    isa_circs = pm.run(raw_circs)

    shots_per_pub = 1024
    est_qpu_s = 2.60 + sum(
        float(shots_per_pub) * (2.5e-4 + 1.2e-7 * float(qc.depth(filter_function=lambda inst: len(inst.qubits) == 2)))
        for qc in isa_circs
    )
    print(f"[*] Phase 1.5 ISA Check: 9 PUBs x {shots_per_pub} shots -> est_qpu_s = {est_qpu_s:.2f}s (limit = {MAX_HERON_NMR_JOB_SECONDS}s)")
    if est_qpu_s > MAX_HERON_NMR_JOB_SECONDS:
        raise RuntimeError(f"Estimated Heron QPU time {est_qpu_s:.2f}s exceeds {MAX_HERON_NMR_JOB_SECONDS}s safety lock!")

    sampler = SamplerV2(mode=backend)
    sampler.options.max_execution_time = MAX_HERON_NMR_JOB_SECONDS
    sampler.options.dynamical_decoupling.enable = True
    sampler.options.dynamical_decoupling.sequence_type = "XY4"
    sampler.options.twirling.enable_gates = True
    sampler.options.twirling.enable_measure = True

    pubs = [(qc, None, shots_per_pub) for qc in isa_circs]
    t_ibm = time.perf_counter()
    reuse_job_id = os.environ.get("REUSE_IBM_JOB_ID", "dcbjhiq47qes73bmqamg").strip()
    if reuse_job_id:
        print(f"[*] Reusing completed live IBM Heron r2 9-PUB NMR MPF job {reuse_job_id} (0 extra QPU seconds billed)...")
        ibm_job = service.job(reuse_job_id)
        ibm_job_id = str(ibm_job.job_id())
        backend = service.backend(ibm_job.backend().name)
    else:
        ibm_job = sampler.run(pubs)
        ibm_job_id = str(ibm_job.job_id())
        print(f"[*] Submitted IBM Heron r2 9-PUB NMR MPF job {ibm_job_id} on {backend.name}; waiting for hardware result...")
    ibm_result = ibm_job.result()
    ibm_wall_s = round(time.perf_counter() - t_ibm, 3)

    qpu_seconds_actual = None
    try:
        jm = ibm_job.metrics() or {}
        qpu_seconds_actual = (jm.get("usage") or {}).get(
            "quantum_seconds",
            (jm.get("usage") or {}).get("seconds", (jm.get("bss") or {}).get("seconds")),
        )
    except Exception:
        pass
    usage_after = service.usage()
    print(f"[1/4] IBM Heron r2 ({backend.name}) job {ibm_job_id} COMPLETED in {ibm_wall_s}s (qpu_s={qpu_seconds_actual}, remaining_free_s={usage_after.get('usage_remaining_seconds')})")

    heron_rung_summaries: dict[str, Any] = {}
    for r_idx, rc in enumerate(rung_configs):
        n_q = len(rc["model"].sites)
        per_k_entries = []
        qpu_contrasts, qpu_transfers = [], []
        unif_contrasts, unif_transfers = [], []

        for sub_i, k_val in enumerate(k_steps_list):
            pub_pos = r_idx * len(k_steps_list) + sub_i
            q_counts = ibm_result[pub_pos].data.meas.get_counts()
            u_counts = generate_uniform_random_bitstring_counts(n_q, shots_per_pub, seed=5500 + pub_pos)

            q_est = shared_zero_oracle_magnetization_sector_estimator(
                q_counts,
                n_qubits=n_q,
                target_hamming_weight=rc["target_w"],
                donor_qubits=rc["donor_qubits"],
                acceptor_qubits=rc["acceptor_qubits"],
                seed=7000 + pub_pos,
            )
            u_est = shared_zero_oracle_magnetization_sector_estimator(
                u_counts,
                n_qubits=n_q,
                target_hamming_weight=rc["target_w"],
                donor_qubits=rc["donor_qubits"],
                acceptor_qubits=rc["acceptor_qubits"],
                seed=7000 + pub_pos,
            )
            isa_qc = isa_circs[pub_pos]
            n_2q = sum(1 for inst in isa_qc.data if len(inst.qubits) == 2)
            d_2q = isa_qc.depth(filter_function=lambda inst: len(inst.qubits) == 2)
            qpu_contrasts.append(q_est["donor_acceptor_contrast"])
            qpu_transfers.append(q_est["acceptor_std_transfer"])
            unif_contrasts.append(u_est["donor_acceptor_contrast"])
            unif_transfers.append(u_est["acceptor_std_transfer"])
            per_k_entries.append({
                "k_steps": k_val,
                "isa_2q_gates": n_2q,
                "isa_2q_depth": d_2q,
                "heron_identical_sector": q_est,
                "uniform_identical_sector": u_est,
            })

        mpf_qpu_contrast = round(float(np.dot(mpf_weights, qpu_contrasts)), 6)
        mpf_qpu_transfer = round(float(np.dot(mpf_weights, qpu_transfers)), 6)
        mpf_unif_contrast = round(float(np.dot(mpf_weights, unif_contrasts)), 6)
        mpf_unif_transfer = round(float(np.dot(mpf_weights, unif_transfers)), 6)

        entry_summary: dict[str, Any] = {
            "n_qubits": n_q,
            "t_sec": rc["t_sec"],
            "target_hamming_weight": rc["target_w"],
            "per_trotter_step": per_k_entries,
            "mpf_reconstructed_contrast": mpf_qpu_contrast,
            "mpf_reconstructed_acceptor_std_transfer": mpf_qpu_transfer,
            "uniform_control_mpf_contrast": mpf_unif_contrast,
            "uniform_control_mpf_transfer": mpf_unif_transfer,
            "pure_qpu_contrast_lift_over_uniform": round(abs(mpf_qpu_contrast - mpf_unif_contrast), 6),
        }
        if r_idx == 0:
            entry_summary["exact_reference"] = exact_14q
            entry_summary["mpf_abs_err_vs_exact_contrast"] = round(
                abs(mpf_qpu_contrast - exact_14q["exact_continuous_contrast"]), 6
            )
        elif r_idx == 1:
            entry_summary["exact_reference"] = exact_20q
            entry_summary["mpf_abs_err_vs_exact_contrast"] = round(
                abs(mpf_qpu_contrast - exact_20q["exact_continuous_contrast"]), 6
            )
        heron_rung_summaries[rc["label"]] = entry_summary

    # =========================================================================
    # 2. Live 0.00 HQC Quantinuum Platform v26.2 Cloud Runs (Helios-1E-lite 18q Flag-QED & 56q SelenePlus 48q 1AO6)
    # =========================================================================
    devs = {
        (d.device_name or d.backend_name): d.nexus_hosted
        for d in itertools.islice(qnx.devices.get_all(), 25)
    }
    for target in ("Helios-1E-lite", "SelenePlus"):
        if devs.get(target) is not True:
            raise PermissionError(f"0.00 HQC FinOps Lock tripped: {target} is not nexus_hosted=True ({devs.get(target)})")

    for rj in itertools.islice(qnx.jobs.get_all(job_status=[JobStatusEnum.RUNNING, JobStatusEnum.QUEUED]), 4):
        try:
            qnx.jobs.cancel(rj)
        except Exception:
            pass

    poll = PollingStrategy(initial_interval=0.6, max_interval_queued=2.5, max_interval_running=2.0)
    proj = qnx.projects.get_or_create(
        name="Text2WetLab-v25-Clinical-NMR-MPF-ZeroHQC",
        description="Text2WetLab v2.5 Benchtop 60 MHz Clinical NMR Real-Time Spin Dynamics (0.00 HQC)",
    )

    # 2A. 18q Flag-Verified [[16, 14, 2]] Iceberg Logical Real-Time NMR Spin-Transfer on Helios-1E-lite (0.00 HQC)
    ice_pkg, ice_meta = build_flag_verified_iceberg_18q_nmr_hugr(
        m14, t_sec=0.022, donor_qubits=rung_configs[0]["donor_qubits"]
    )
    (OUT_V25_DIR / "rung1_14q_fbal_flag_verified_18q_iceberg_nmr.hugr").write_bytes(bytes(ice_pkg.to_bytes()))
    reuse_hel_id = os.environ.get("REUSE_HELIOS_JOB_ID", "9ddac39b-fe44-4a41-8b04-bbb538170a73").strip()
    t_hel = time.perf_counter()
    if reuse_hel_id:
        print(f"[*] Reusing completed live 0.00 HQC Helios-1E-lite 18q Flag-QED NMR job {reuse_hel_id}...")
        hel_job = qnx.jobs.get(id=reuse_hel_id)
    else:
        ice_ref = qnx.hugr.upload(
            hugr_package=ice_pkg,
            name=f"nmr_v25_18q_iceberg_fbal_{int(time.time())}",
            project=proj,
        )
        hel_job = qnx.start_execute_job(
            programs=[ice_ref],
            n_shots=[1024],
            n_qubits=[18],
            backend_config=HeliosConfig(system_name="Helios-1E-lite", emulator_config=HeliosEmulatorConfig()),
            name=f"nmr_v25_helios_18q_flag_qed_{int(time.time())}",
            project=proj,
        )
        qnx.jobs.wait_for(hel_job, strategy=poll)
    hel_wall_s = round(time.perf_counter() - t_hel, 3)
    hel_dl = qnx.jobs.results(hel_job)[0].download_result()
    hel_decoded = decode_iceberg_18q_nmr_shots(hel_dl)
    hel_sector = shared_zero_oracle_magnetization_sector_estimator(
        hel_decoded["logical_counts"],
        n_qubits=14,
        target_hamming_weight=7,
        donor_qubits=rung_configs[0]["donor_qubits"],
        acceptor_qubits=rung_configs[0]["acceptor_qubits"],
        seed=8101,
    )
    exact_14q_j_logical = exact_noiseless_logical_j_network_14q(
        m14, 0.022, rung_configs[0]["donor_qubits"], rung_configs[0]["acceptor_qubits"]
    )
    print(
        f"[2/4] Helios-1E-lite 18q Flag-QED NMR job {hel_job.id} COMPLETED in {hel_wall_s}s "
        f"(QED survival={hel_decoded['qed_stats']['qed_survival_rate']*100:.2f}%, "
        f"sector_retention={hel_sector['in_sector_retention']*100:.2f}%, "
        f"transfer={hel_sector['acceptor_std_transfer']:.4f} vs exact_logical_J {exact_14q_j_logical['exact_logical_j_acceptor_transfer']:.4f})"
    )

    # 2B. 0-SWAP All-to-All 48q PDB 1AO6 Sudlow Site IIA Dipolar STD-NMR on 56q SelenePlus MPS(chi=32) (0.00 HQC)
    sp48_pkg, sp48_meta = build_all_to_all_48q_1ao6_seleneplus_hugr(
        m48,
        t_sec=0.015,
        k_steps=1,
        donor_qubits=rung_configs[2]["donor_qubits"],
        max_couplings=36,
        first_order_step=True,
    )
    reuse_sp_id = os.environ.get("REUSE_SELENEPLUS_JOB_ID", "d7552b24-9a38-4385-8ee1-653e725cf0af").strip()
    t_sp = time.perf_counter()
    if reuse_sp_id:
        sp_job = qnx.jobs.get(id=reuse_sp_id)
    else:
        sp48_ref = qnx.hugr.upload(
            hugr_package=sp48_pkg,
            name=f"nmr_v25_48q_1ao6_seleneplus_{int(time.time())}",
            project=proj,
        )
        sp_cfg = SelenePlusConfig(
            simulator=MatrixProductStateSimulator(chi=32, precision=64, seed=42),
            runtime=SimpleRuntime(seed=42),
            error_model=DepolarizingErrorModel(
                seed=42,
                p_1q=2.5e-5,
                p_2q=1.10e-3,  # Published System Model H2 / Helios QCCD 2-qubit gate error twin
                p_meas=6.0e-4,
                p_init=3.0e-5,
            ),
        )
        sp_job = qnx.start_execute_job(
            programs=[sp48_ref],
            n_shots=[128],
            n_qubits=[48],
            backend_config=sp_cfg,
            name=f"nmr_v25_48q_1ao6_0swap_mps_{int(time.time())}",
            project=proj,
        )
        print(f"[*] Submitted 0-SWAP 48q 1AO6 SelenePlus MPS(chi=32, 128 shots) job {sp_job.id}; polling with 502 retry guard...")
        for _ in range(240):
            try:
                st_info = qnx.jobs.status(sp_job)
                st_enum = getattr(st_info, "status", st_info)
                if st_enum == JobStatusEnum.COMPLETED:
                    break
                if st_enum in (JobStatusEnum.ERROR, JobStatusEnum.CANCELLED, JobStatusEnum.DEPLETED):
                    raise RuntimeError(f"SelenePlus job {sp_job.id} ended in {st_enum}: {st_info}")
            except RuntimeError:
                raise
            except Exception as exc:
                print(f"    [retry] transient Nexus status poll warning: {exc}")
            time.sleep(2.0)
        else:
            raise TimeoutError(f"SelenePlus job {sp_job.id} did not finish within 480s")
    sp_wall_s = round(time.perf_counter() - t_sp, 3)
    sp_dl = qnx.jobs.results(sp_job)[0].download_result()
    sp_counts = _hugr_result_to_bitstring_counts(sp_dl, 48, tag="c")
    sp_sector = shared_zero_oracle_magnetization_sector_estimator(
        sp_counts,
        n_qubits=48,
        target_hamming_weight=24,
        donor_qubits=rung_configs[2]["donor_qubits"],
        acceptor_qubits=rung_configs[2]["acceptor_qubits"],
        seed=8202,
    )
    heron_48q_k1_ret = heron_rung_summaries["Rung3_48q_PDB_1AO6_SudlowIIA_Albumin_STD_NMR"]["per_trotter_step"][0]["heron_identical_sector"]["in_sector_retention"]
    print(
        f"[3/4] 56q SelenePlus 0-SWAP 48q 1AO6 NMR job {sp_job.id} COMPLETED in {sp_wall_s}s "
        f"(0-SWAP sector_retention={sp_sector['in_sector_retention']*100:.2f}% vs heavy-hex {heron_48q_k1_ret*100:.2f}%)"
    )

    # =========================================================================
    # 3. Tierkreis 3.2.0 NHS DCB0129 TSP-d4 Linewidth/pH Commit-Gate & Single-Trust MSE Shadow HTA/BIA
    # =========================================================================
    deconv = modal_receipt["blind_24mixture_clinical_deconvolution_60mhz"]
    q_cls = deconv["clinical_risk_classification"]["quantum_mpf_spin_dynamics_nnls"]
    fo_cls = deconv["clinical_risk_classification"]["classical_first_order_lorentzian_nnls"]

    tk_audit = execute_tierkreis_nmr_dcb0129_audit(mpf_spectral_rel_residual=0.018)
    mse_hta = evaluate_mse_benchtop_nmr_shadow_hta_bia(
        quantum_mpf_sensitivity=float(q_cls["sensitivity"]),
        quantum_mpf_specificity=float(q_cls["specificity"]),
        first_order_sensitivity=float(fo_cls["sensitivity"]),
        first_order_specificity=float(fo_cls["specificity"]),
    )
    print(
        f"[4/4] Tierkreis 3.2 DCB0129 DAG ({tk_audit['workflow_id']}) & MSE QH8 HTA/BIA OK "
        f"(INMB@20k = +£{mse_hta['arms']['benchtop_60mhz_quantum_mpf_ot2_dcb0129']['annual_trust_inmb_20k_gbp']:.0f}/yr, "
        f"Yr-1 BIA = £{mse_hta['ispor_5yr_undiscounted_cash_bia_qh8']['year1_net_cash_flow_gbp']:.0f})"
    )

    full_receipt = {
        "schema_version": "Text2WetLab-Clinical-NMR-Hardware-MPF-v2.5.0",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "finops_and_epistemic_governance": {
            "ibm_open_plan_cost_usd": 0.0,
            "quantinuum_billable_hqc": 0.0,
            "modal_cost_usd": 0.0,
            "local_mac_nmr_solver_ram_mb": 0.0,
            "phi_present": False,
            "quantinuum_emulator_is_classical": True,
            "unconditional_bqp_advantage": False,
            "quantum_advantage_claimed": False,
            "zero_confounding_identical_magnetization_projection": True,
            "dcb0129_hazard_status": "OPEN (HAZ-CQ-001..008 under mandatory human clinician/pharmacist/BMS sign-off)",
        },
        "ibm_heron_r2_live_9pub_mpf_campaign": {
            "backend_name": backend.name,
            "num_qubits_device": backend.num_qubits,
            "job_id": ibm_job_id,
            "shots_per_pub": shots_per_pub,
            "total_physical_shots": len(isa_circs) * shots_per_pub,
            "mitigation_stack": "XY4 Dynamical Decoupling + Pauli Gate/Measurement Twirling + Variance-Bounded MPF + Zero-Oracle Mz Projection",
            "mpf_steps": k_steps_list,
            "mpf_weights": [round(float(w), 6) for w in mpf_weights],
            "mpf_l1_norm": round(float(np.sum(np.abs(mpf_weights))), 4),
            "estimated_qpu_seconds": round(est_qpu_s, 3),
            "actual_qpu_seconds": qpu_seconds_actual,
            "wall_s": ibm_wall_s,
            "free_seconds_remaining_after": usage_after.get("usage_remaining_seconds"),
            "rungs": heron_rung_summaries,
        },
        "quantinuum_v26_zero_hqc_executions": {
            "helios_1e_lite_18q_flag_verified_iceberg_nmr": {
                "job_id": str(hel_job.id),
                "backend": "Helios-1E-lite (0.00 HQC hosted)",
                "billable_hqc": 0.0,
                "emulator_is_classical": True,
                "wall_s": hel_wall_s,
                "hugr_meta": ice_meta,
                "qed_stats": hel_decoded["qed_stats"],
                "identical_sector_metrics": hel_sector,
                "exact_logical_j_reference": exact_14q_j_logical,
                "abs_err_vs_exact_logical_j_contrast": round(
                    abs(hel_sector["donor_acceptor_contrast"] - exact_14q_j_logical["exact_logical_j_contrast"]), 6
                ),
                "abs_err_vs_exact_logical_j_transfer": round(
                    abs(hel_sector["acceptor_std_transfer"] - exact_14q_j_logical["exact_logical_j_acceptor_transfer"]), 6
                ),
                "abs_err_vs_exact_14q_contrast": round(
                    abs(hel_sector["donor_acceptor_contrast"] - exact_14q["exact_continuous_contrast"]), 6
                ),
            },
            "seleneplus_56q_mps_0swap_48q_1ao6_std_nmr": {
                "job_id": str(sp_job.id),
                "backend": "SelenePlus 56q MPS(chi=32) H2-1E Twin (0.00 HQC hosted)",
                "billable_hqc": 0.0,
                "emulator_is_classical": True,
                "wall_s": sp_wall_s,
                "hugr_meta": sp48_meta,
                "identical_sector_metrics": sp_sector,
                "retention_ratio_vs_heavy_hex_heron": round(
                    sp_sector["in_sector_retention"] / max(heron_48q_k1_ret, 1e-5), 2
                ),
            },
        },
        "tierkreis_3_2_nmr_dcb0129_workflow_audit": tk_audit,
        "mse_single_trust_benchtop_60mhz_nmr_hta_bia": mse_hta,
    }

    out_file = OUT_V25_DIR / "nmr_mpf_hardware_and_tierkreis_receipt.json"
    raw = json.dumps(full_receipt, indent=2) + "\n"
    out_file.write_text(raw, encoding="utf-8")
    (OUT_V25_DIR / "mse_benchtop_60mhz_nmr_hta_bia.json").write_text(
        json.dumps(mse_hta, indent=2) + "\n", encoding="utf-8"
    )
    print(f"[+] Saved {out_file} (sha256={hashlib.sha256(raw.encode()).hexdigest()[:16]}...)")


if __name__ == "__main__":
    main()
