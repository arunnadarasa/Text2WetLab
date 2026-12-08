"""
Automated Verification Suite for `Text2WetLab v2.5.0` — Toward Clinical NMR Quantum Advantage:
Real-Time Spin Dynamics (`e^{-iHt}`), `HQS struqture-py 2.6`, `Qiskit MPF`, Air-Gapped Modal `eu-west`
Classical `Gate G4` Spoilers, Live `156q IBM Heron r2` + `0.00 HQC` Quantinuum Platform `v26.2`,
`Tierkreis 3.2.0` `NHS DCB0129` `Graph.ifelse` Gate, Single-Trust `MSE` (`ODS: QH8`) `HTA/BIA`,
and `22` Harbor Tasks (`benchtop-nmr-5fu-fbal-plasma-prep` + `-hard` + 3D `MuJoCo` render).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
V25 = ROOT / "results" / "cqa_v25"


def test_global_antigravity_hqs_v2_skill_mirror_parity() -> None:
    p_cfg = Path.home() / ".gemini" / "config" / "skills" / "antigravity-hqs" / "SKILL.md"
    p_ag = Path.home() / ".agents" / "skills" / "antigravity-hqs" / "SKILL.md"
    assert p_cfg.exists()
    txt = p_cfg.read_text(encoding="utf-8")
    assert "v2.0" in txt and "qiskit-addon-mpf" in txt and "PauliLindbladOpenSystem" in txt
    if p_ag.exists():
        assert p_ag.read_text(encoding="utf-8") == txt


def test_hqs_3rung_spin_hamiltonians_and_1ao6_determinism() -> None:
    from paper2protocol.quantum.hqs_benchtop_nmr_hamiltonians import (
        build_rung1_fluoropyrimidine_14q,
        build_rung2_glutathione_disulfide_20q,
        build_rung3_albumin_1ao6_pocket_48q,
    )

    m14 = build_rung1_fluoropyrimidine_14q(60.0)
    m20 = build_rung2_glutathione_disulfide_20q(60.0)
    m48_a = build_rung3_albumin_1ao6_pocket_48q(60.0)
    m48_b = build_rung3_albumin_1ao6_pocket_48q(60.0)

    assert m14.metadata["n_spins"] == 14 and m14.metadata["strong_coupling_pairs_ratio_le_2"] >= 2
    assert m20.metadata["n_spins"] == 20 and m20.metadata["strong_coupling_pairs_ratio_le_2"] >= 8
    assert m48_a.metadata["n_spins"] == 48 and m48_a.metadata["rcsb_pdb_id"] == "1AO6"
    assert m48_a.edge_colored_layers == m48_b.edge_colored_layers
    assert len(m48_a.edge_colored_layers) <= 8


def test_zero_confounding_identical_magnetization_estimator_and_tierkreis_gate() -> None:
    from paper2protocol.quantum.nmr_mpf_heron_and_quantinuum_hardware import (
        generate_uniform_random_bitstring_counts,
        shared_zero_oracle_magnetization_sector_estimator,
    )
    from paper2protocol.quantum.tierkreis_nmr_dcb0129_workflow import (
        execute_tierkreis_nmr_dcb0129_audit,
    )

    unif = generate_uniform_random_bitstring_counts(14, 1024, seed=42)
    est = shared_zero_oracle_magnetization_sector_estimator(
        unif,
        n_qubits=14,
        target_hamming_weight=7,
        donor_qubits=[0, 1, 4, 5, 8, 10, 13],
        acceptor_qubits=[2, 6, 11],
        seed=99,
    )
    assert abs(est["donor_acceptor_contrast"]) < 0.12
    assert 0.12 < est["in_sector_retention"] < 0.30

    tk = execute_tierkreis_nmr_dcb0129_audit(mpf_spectral_rel_residual=0.019)
    assert tk["all_safety_invariants_verified"] is True


def test_modal_nmr_spoilers_live_hardware_receipts_and_22_harbor_tasks() -> None:
    modal_path = V25 / "modal_nmr_spoilers_and_deconvolution_receipt.json"
    hw_path = V25 / "nmr_mpf_hardware_and_tierkreis_receipt.json"
    assert modal_path.exists(), f"Missing Modal NMR receipt: {modal_path}"
    assert hw_path.exists(), f"Missing Hardware NMR receipt: {hw_path}"

    md = json.loads(modal_path.read_text(encoding="utf-8"))
    assert md["modal_cost_usd"] == 0.0
    assert md["local_mac_nmr_solver_ram_mb"] == 0.0
    assert md["phi_present"] is False
    assert md["all_workers_airgap_verified"] is True
    assert md["unconditional_bqp_advantage"] is False
    assert md["quantum_advantage_claimed"] is False

    # MPF beats matched-max-depth k=4 single Trotter
    mpf_b = md["field_sweep_and_mpf_basis"]["mpf_vs_single_trotter_benchmarks"]
    assert mpf_b["FBAL_4q_60MHz"]["mpf_lift_over_matched_k4"] > 5.0
    assert mpf_b["Rung1_Fluoropyrimidine_14q_60MHz"]["mpf_lift_over_matched_k4"] > 3.0

    # Blind 24-mixture 60 MHz clinical deconvolution: Quantum MPF beats First-Order Lorentzian
    dec = md["blind_24mixture_clinical_deconvolution_60mhz"]
    assert dec["zero_fitted_clinical_parameters"] is True
    assert dec["concentration_rmse_mM"]["quantum_mpf_spin_dynamics_nnls"] < dec["concentration_rmse_mM"]["classical_first_order_lorentzian_nnls"]
    q_cls = dec["clinical_risk_classification"]["quantum_mpf_spin_dynamics_nnls"]
    fo_cls = dec["clinical_risk_classification"]["classical_first_order_lorentzian_nnls"]
    assert q_cls["brier_score"] < fo_cls["brier_score"]
    assert q_cls["roc_auc"] >= fo_cls["roc_auc"]

    # Hardware & FinOps governance checks
    hw = json.loads(hw_path.read_text(encoding="utf-8"))
    gov = hw["finops_and_epistemic_governance"]
    assert gov["ibm_open_plan_cost_usd"] == 0.0
    assert gov["quantinuum_billable_hqc"] == 0.0
    assert gov["phi_present"] is False
    assert gov["quantinuum_emulator_is_classical"] is True
    assert gov["unconditional_bqp_advantage"] is False
    assert gov["zero_confounding_identical_magnetization_projection"] is True

    ibm = hw["ibm_heron_r2_live_9pub_mpf_campaign"]
    assert len(ibm["job_id"]) >= 10
    assert ibm["estimated_qpu_seconds"] <= 18.0

    qnx = hw["quantinuum_v26_zero_hqc_executions"]
    assert qnx["helios_1e_lite_18q_flag_verified_iceberg_nmr"]["billable_hqc"] == 0.0
    assert qnx["seleneplus_56q_mps_0swap_48q_1ao6_std_nmr"]["billable_hqc"] == 0.0

    hta = hw["mse_single_trust_benchtop_60mhz_nmr_hta_bia"]
    assert hta["nhs_ods_code"] == "QH8"
    assert hta["national_extrapolation_claimed"] is False
    assert hta["dwp_or_productivity_included"] is False
    assert hta["ispor_5yr_undiscounted_cash_bia_qh8"]["year1_net_cash_flow_gbp"] < 0.0

    # Confirm all 22 Harbor tasks + 3D MuJoCo render exist
    task_dirs = sorted(p.name for p in (ROOT / "tasks").iterdir() if p.is_dir())
    assert len(task_dirs) == 22
    assert "benchtop-nmr-5fu-fbal-plasma-prep" in task_dirs
    assert "benchtop-nmr-5fu-fbal-plasma-prep-hard" in task_dirs
    assert (ROOT / "assets" / "examples3d" / "benchtop-nmr-5fu-fbal-plasma-prep.mp4").exists()
    assert (ROOT / "assets" / "examples3d" / "benchtop-nmr-5fu-fbal-plasma-prep_frames.png").exists()
