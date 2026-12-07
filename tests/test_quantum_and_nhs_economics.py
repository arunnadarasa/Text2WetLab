"""
Referee-Grade Quantum Chemistry (`X2C/cc-pVDZ + QM/MM` `DMRG` & Live `IBM Heron r2` / `Nexus`)
and `AdViSHE` / `CHEERS 2022` Health-Economic Verification Suite (`tests/test_quantum_and_nhs_economics.py`).
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

from paper2protocol.economics.nhs_mse_hta_bia import (
    ara_brazier_uk_norm_utility,
    ons_monthly_background_mortality,
    run_markov_cohort_arm,
)
from paper2protocol.economics.rd_enpv import evaluate_rd_enpv_decision_tree

ROOT = Path(__file__).resolve().parent.parent


def test_cisd1_7p0o_x2c_ccpvdz_qmmm_fcidump_and_dmrg_invariants():
    summary_path = ROOT / "results" / "quantum" / "cisd1_7p0o_x2c_ccpvdz_qmmm_dmrg_summary.json"
    assert summary_path.exists()
    s = json.loads(summary_path.read_text(encoding="utf-8"))

    assert s["phi_present"] is False
    assert s["unconditional_bqp_advantage"] is False
    assert s["target_pdb"] == "7P0O"
    assert s["nao_cc_pvdz"] == 65
    assert s["n_mm_point_charges_holo"] >= 150

    # 12q CAS(6e,6o): PySCF exact CASCI vs pyblock2 SU(2) DMRG must agree to < 1e-9 Ha
    s12 = s["scale1_12q_cas6e6o"]
    assert s12["qubits"] == 12
    assert abs(s12["pyscf_exact_casci_ha"] - s12["block2_dmrg_m128_ha"]) < 1e-9
    fc12 = ROOT / "results" / "quantum" / "cisd1_7p0o_x2c_ccpvdz_qmmm_6e6o.fcidump"
    assert hashlib.sha256(fc12.read_bytes()).hexdigest() == s12["fcidump_sha256"]

    # 24q CAS(12e,12o) & 48q CAS(24e,24o): variational DMRG monotonicity across bond dimensions M=16..256
    s24 = s["scale2_24q_cas12e12o_holo_vs_apo"]
    m_e24 = {r["bond_dim_m"]: r["energy_ha"] for r in s24["dmrg_holo_trace"]["bond_dim_convergence"]}
    assert m_e24[256] <= m_e24[64] + 1e-9 <= m_e24[16] + 1e-9
    fc24 = ROOT / "results" / "quantum" / "cisd1_7p0o_x2c_ccpvdz_qmmm_12e12o_holo.fcidump"
    assert hashlib.sha256(fc24.read_bytes()).hexdigest() == s24["fcidump_holo_sha256"]

    s48 = s["scale3_48q_cas24e24o_homodimer"]
    assert s48["qubits"] == 48
    assert s48["fci_determinants"] > 7_000_000_000_000
    m_e48 = {r["bond_dim_m"]: r["energy_ha"] for r in s48["dmrg_trace"]["bond_dim_convergence"]}
    assert m_e48[256] <= m_e48[64] + 1e-9 <= m_e48[16] + 1e-9
    fc48 = ROOT / "results" / "quantum" / "cisd1_7p0o_x2c_ccpvdz_homodimer_24e24o.fcidump"
    assert hashlib.sha256(fc48.read_bytes()).hexdigest() == s48["fcidump_sha256"]


def test_live_ibm_heron_zero_confounding_and_nexus_logical_receipt():
    rec_path = ROOT / "results" / "quantum" / "quantum_hardware_receipt.json"
    assert rec_path.exists()
    r = json.loads(rec_path.read_text(encoding="utf-8"))

    assert r["phi_present"] is False
    assert r["unconditional_bqp_advantage"] is False
    assert r["billable_usd"] == 0.0
    assert r["billable_hqc"] == 0.0

    heron = r["ibm_heron_execution"]
    assert heron["backend_name"] == "ibm_marrakesh"
    assert heron["num_qubits_device"] == 156
    assert heron["job_id"] == "dc9hj306hquc73a62itg"
    assert heron["total_physical_shots"] == 6144

    abl = {a["qubits"]: a for a in r["zero_confounding_identical_recovery_ablations"]}
    assert set(abl) == {12, 24, 48}
    for q, row in abl.items():
        assert row["zero_oracle_identical_recovery_enforced"] is True
        # Variational lower-bound honesty: Block2 SU(2) DMRG beats noisy NISQ SQD at all 3 scales
        assert row["block2_su2_dmrg_gold_ha"] < row["heron_qpu_identical_recovery_ha"], q

    # At 48q (7.31e12 determinants), Heron r2 bitstrings beat Uniform-Random under identical recovery
    assert abl[48]["pure_qpu_lift_over_uniform_mha"] > 100.0

    nx = r["quantinuum_nexus_logical_witness"]
    assert nx["nexus_job_id"] == "2e45fbcd-bb81-4830-8fdb-188ac5e3ffb5"
    assert nx["hugr_bytes"] == 4745
    assert 0.35 <= nx["syndrome_postselection_survival"] <= 0.75


def test_two_ledger_separation_and_upstream_rd_enpv():
    la = json.loads((ROOT / "results" / "economics" / "ledger_a_upstream_rd_enpv.json").read_text(encoding="utf-8"))
    lb = json.loads((ROOT / "results" / "economics" / "ledger_b_nhs_mse_hta_bia.json").read_text(encoding="utf-8"))

    assert la["never_mixed_with_nhs_inmb"] is True
    assert lb["dwp_or_productivity_included"] is False
    assert lb["trust_ods_code"] == "QH8"
    assert lb["annual_sact_adc_starts_n"] == 1800

    # Zero-PTRS floor still yields positive eNPV lift from 3-month cycle compression + OT-2 plate waste avoided
    assert la["quantum_ot2_zero_ptrs_lift_floor"]["delta_enpv_gbp_m"] > 0.0
    assert la["quantum_ot2_base_case"]["delta_enpv_gbp_m"] > la["quantum_ot2_zero_ptrs_lift_floor"]["delta_enpv_gbp_m"]

    # Higher WACC strictly lowers discounted R&D eNPV lift
    wg = la["wacc_sensitivity_delta_enpv_gbp_m"]
    assert wg["wacc_8.5pct"] > wg["wacc_10.5pct"] > wg["wacc_12.0pct"] > 0.0


def test_advishe_markov_null_effect_stochasticity_and_monotonicity():
    # 1. Null-effect invariant: 0% adherence & £0 guardrail cost -> exact zero ΔCost and ΔQALY
    arm_a = run_markov_cohort_arm(
        arm_name="null_a",
        p_severe_tox_cycle1=0.048,
        p_false_positive_hold_cycle1=0.0,
        clinician_adherence=0.0,
        per_patient_guardrail_cost_gbp=0.0,
    )
    arm_b = run_markov_cohort_arm(
        arm_name="null_b",
        p_severe_tox_cycle1=0.048,
        p_false_positive_hold_cycle1=0.15,  # irrelevant when adherence == 0.0
        clinician_adherence=0.0,
        per_patient_guardrail_cost_gbp=0.0,
    )
    assert abs(arm_a["per_patient_discounted_cost_gbp"] - arm_b["per_patient_discounted_cost_gbp"]) < 1e-12
    assert abs(arm_a["per_patient_discounted_qalys"] - arm_b["per_patient_discounted_qalys"]) < 1e-12
    assert arm_a["transition_matrix_max_row_error"] < 1e-12

    # 2. Extreme-value stress test: transition matrix remains strictly stochastic
    arm_stress = run_markov_cohort_arm(
        arm_name="stress",
        p_severe_tox_cycle1=0.35,
        p_false_positive_hold_cycle1=0.25,
        clinician_adherence=1.0,
        fp_rdi_progression_hr=1.40,
    )
    assert arm_stress["transition_matrix_max_row_error"] < 1e-12
    assert 0.0 <= arm_stress["yr10_survival_pct"] <= 100.0

    # 3. Ara & Brazier UK age norm monotonicity and ONS mortality monotonicity
    ages = [65.0, 70.0, 75.0, 80.0, 85.0, 90.0]
    u_norms = [ara_brazier_uk_norm_utility(a) for a in ages]
    q_mort = [ons_monthly_background_mortality(a) for a in ages]
    assert all(u_norms[i] > u_norms[i + 1] for i in range(len(ages) - 1))
    assert all(q_mort[i] < q_mort[i + 1] for i in range(len(ages) - 1))
    # At age 80, general population norm (~0.728) caps naive 0.815 remission utility!
    assert ara_brazier_uk_norm_utility(80.0) < 0.815

    # 4. Discount-rate monotonicity (0% > 3.5% > 6.0%)
    r0 = run_markov_cohort_arm(arm_name="r0", annual_discount_rate=0.0)
    r35 = run_markov_cohort_arm(arm_name="r35", annual_discount_rate=0.035)
    r60 = run_markov_cohort_arm(arm_name="r60", annual_discount_rate=0.060)
    assert r0["per_patient_discounted_qalys"] > r35["per_patient_discounted_qalys"] > r60["per_patient_discounted_qalys"]
    assert r0["per_patient_discounted_cost_gbp"] > r35["per_patient_discounted_cost_gbp"] > r60["per_patient_discounted_cost_gbp"]

    # 5. Explicit false-positive carryover & RDI progression penalty harms QALYs & increases cost
    low_fp = run_markov_cohort_arm(arm_name="low_fp", p_false_positive_hold_cycle1=0.008, clinician_adherence=0.92)
    high_fp = run_markov_cohort_arm(arm_name="high_fp", p_false_positive_hold_cycle1=0.120, clinician_adherence=0.92)
    assert high_fp["per_patient_discounted_qalys"] < low_fp["per_patient_discounted_qalys"]
    assert high_fp["per_patient_discounted_cost_gbp"] > low_fp["per_patient_discounted_cost_gbp"]


def test_ispor_bia_year1_honesty_cheers28_and_csv_workbook():
    lb = json.loads((ROOT / "results" / "economics" / "ledger_b_nhs_mse_hta_bia.json").read_text(encoding="utf-8"))
    bia = lb["five_year_cash_bia"]
    assert bia["year1_requires_net_cash_investment"] is True
    assert bia["year1_net_cash_position_gbp"] < 0.0
    assert bia["cumulative_breakeven_year"] == 3
    assert bia["five_year_cumulative_net_cash_position_gbp"] > 0.0

    # CHEERS 2022 28-item checklist & CSV workbook
    assert lb["cheers_2022_items_fulfilled"] == 28
    cheers = json.loads((ROOT / "results" / "economics" / "cheers_2022_28item_checklist.json").read_text(encoding="utf-8"))
    assert len(cheers) == 28 and all(item["fulfilled"] is True for item in cheers)

    wb_path = ROOT / lb["csv_workbook_path"]
    assert wb_path.exists()
    rows = list(csv.reader(wb_path.open(encoding="utf-8")))
    assert len(rows) >= 25
    # Verify DCEA includes Atkinson EDE and IMD1 stress test
    dcea = lb["york_che_dcea"]
    assert dcea["equal_uptake_base_case"]["atkinson_ede_nhb_eps10p95_qalys"] > dcea["equal_uptake_base_case"]["utilitarian_nhb_at_15k_qalys"]
    assert dcea["stress_test_25pct_lower_imd1_uptake"]["atkinson_ede_nhb_eps10p95_qalys"] < dcea["equal_uptake_base_case"]["utilitarian_nhb_at_15k_qalys"] or dcea["stress_test_25pct_lower_imd1_uptake"]["atkinson_ede_nhb_eps10p95_qalys"] < dcea["equal_uptake_base_case"]["atkinson_ede_nhb_eps10p95_qalys"]


def test_dpyd_fe4s4_32q_56q_dmrg_discarded_weight_and_fcidump_hashes():
    dpyd_dir = ROOT / "results" / "dpyd_cqa"
    s = json.loads((dpyd_dir / "dpyd_1h7x_af_q12882_qmmm_dmrg.json").read_text(encoding="utf-8"))
    assert s["phi_present"] is False
    assert s["unconditional_bqp_advantage"] is False
    assert s["structural_hybrid"]["conserved_fe4s4_ligands_exact"] == "16/16"
    assert s["structural_hybrid"]["kabsch_rmsd_16_fe4s4_ca_a"] < 0.25

    s12 = s["scale0_12q_exact_anchor"]
    assert abs(s12["pyscf_exact_casci_ha"] - s12["block2_dmrg_m128_ha"]) < 1e-4
    assert hashlib.sha256((dpyd_dir / "dpyd_sf4_1026_x2c_ccpvdz_qmmm_6e6o.fcidump").read_bytes()).hexdigest() == s12["fcidump_sha256"]

    s32 = s["scale1_32q_single_k4_cubane"]
    assert s32["qubits"] == 32 and s32["dmrg_m512_discarded_weight"] > 1e-4
    e32 = [r["energy_ha"] for r in s32["dmrg_trace"]["bond_dim_convergence"]]
    assert all(e32[i + 1] <= e32[i] + 1e-9 for i in range(len(e32) - 1))
    assert hashlib.sha256((dpyd_dir / "dpyd_sf4_1026_k4_cubane_16e16o.fcidump").read_bytes()).hexdigest() == s32["fcidump_sha256"]

    s56 = s["scale2_56q_coupled_dicubane"]
    assert s56["qubits"] == 56 and s56["fci_determinants"] > 1_600_000_000_000_000
    assert s56["dmrg_m512_discarded_weight"] > 1e-4
    e56 = [r["energy_ha"] for r in s56["dmrg_trace"]["bond_dim_convergence"]]
    assert all(e56[i + 1] <= e56[i] + 1e-9 for i in range(len(e56) - 1))
    assert hashlib.sha256((dpyd_dir / "dpyd_dicubane_1026_1027_28e28o.fcidump").read_bytes()).hexdigest() == s56["fcidump_sha256"]


def test_dpyd_live_heron_lucj_sqd_56q_blind_mayo_cpic_and_single_trust_mse():
    dpyd_dir = ROOT / "results" / "dpyd_cqa"
    hw = json.loads((dpyd_dir / "dpyd_heron_lucj_hardware_receipt.json").read_text(encoding="utf-8"))
    assert hw["phi_present"] is False
    assert hw["quantum_advantage_claimed"] is False
    assert hw["unconditional_bqp_advantage"] is False
    assert hw["ibm_heron_execution"]["backend_name"] == "ibm_fez"
    assert hw["ibm_heron_execution"]["num_qubits_device"] == 156
    assert hw["ibm_heron_execution"]["job_id"] == "dcbe4isaia7s73esq5dg"
    assert hw["ibm_heron_execution"]["total_physical_shots"] == 12288

    abl = {a["qubits"]: a for a in hw["zero_confounding_identical_recovery_ablations"]}
    assert set(abl) == {12, 32, 56}
    assert abl[12]["heron_vs_dmrg_m512_gap_mha"] < 0.20  # Chemical precision < 1.6 mHa easily achieved
    assert abl[32]["pure_qpu_lift_over_uniform_mha"] > 300.0
    assert abl[56]["pure_qpu_lift_over_uniform_mha"] > 400.0
    assert abl[56]["pure_qpu_lift_over_sa_mha"] > 5.0  # Beats Simulated Annealing at 56q under identical recovery
    assert abl[56]["modal_block2_su2_dmrg_m512_ha"] < abl[56]["heron_lucj_qpu_identical_recovery_ha"]

    blind = json.loads((dpyd_dir / "dpyd_blind_wetlab_metrics.json").read_text(encoding="utf-8"))
    sm = blind["summary_metrics"]
    assert sm["zero_fitted_clinical_parameters"] is True
    assert sm["models"]["heron_lucj_sqd_qmmm_marcus"]["sensitivity"] == 1.0
    assert set(sm["alphamissense_fe4s4_blind_spots_rescued"]) == {"p.Tyr186Cys", "p.Asp949Val"}
    assert "p.Met166Val" in sm["sift_polyphen_false_positives_eliminated"]

    cea = json.loads((dpyd_dir / "mse_single_trust_sact_shadow_receipt.json").read_text(encoding="utf-8"))
    assert cea["national_extrapolation_claimed"] is False
    assert cea["all_6_dcb0129_hazards_strictly_open"] is True
    assert cea["trust_ods_code"] == "QH8" and cea["annual_fluoropyrimidine_starts_n"] == 1800
    flag = cea["incremental_vs_nhs_4snp_soc"]["quantum_sqd_plus_ot2_reflex_dcb0129"]
    assert 50_000.0 < flag["mse_trust_annual_inmb_20k_gbp"] < 1_000_000.0
    assert cea["quantum_ot2_reflex_vs_alphamissense_only"]["additional_severe_toxicities_averted_at_mse_yr"] > 4.0


def test_dpyd_60q_qprotsim_vs_kirchhoff_four_way_allosteric_ablation():
    dpyd_dir = ROOT / "results" / "dpyd_cqa"
    graph = json.loads((ROOT / "sources" / "dpyd-1h7x-fe4s4" / "dpyd_1031node_holo_contact_graph.json").read_text(encoding="utf-8"))
    assert graph["phi_present"] is False
    assert graph["n_nodes_total"] == 1031
    assert len(graph["subgraph_60_node_indices"]) == 60
    assert "211" in graph["variant_tertiary_3d_shortcuts"]["186"]

    rec = json.loads((dpyd_dir / "dpyd_60q_qprotsim_allosteric_receipt.json").read_text(encoding="utf-8"))
    assert rec["phi_present"] is False
    assert rec["zero_fitted_clinical_parameters"] is True
    assert rec["quantum_allosteric_advantage_over_kirchhoff_claimed"] is False
    assert rec["unconditional_bqp_advantage"] is False
    assert rec["mandatory_ot2_wetlab_reflex_on_positive_vus_dcb0129"] is True

    hw = rec["ibm_heron_60q_physical_execution"]
    assert hw["backend_name"] == "ibm_marrakesh"
    assert hw["num_qubits_device"] == 156
    assert hw["job_id"] == "dcbes44o36ts73d5jd4g"
    assert hw["total_physical_shots"] == 8192

    arms = rec["four_way_ablation_arms"]
    kir = arms["arm1_classical_kirchhoff_1031node"]
    qps_hw = arms["arm3b_qprotsim_60q_gamma095_physical_heron"]
    coh_mps = arms["arm4a_coherent_60q_gamma100_modal_mps"]
    assert kir["sensitivity"] == 1.0 and kir["specificity"] == 1.0 and kir["roc_auc"] == 1.0
    assert qps_hw["sensitivity"] == 1.0 and qps_hw["specificity"] == 1.0 and qps_hw["roc_auc"] == 1.0
    # Gate G4 honesty: classical Kirchhoff conductance achieves lower Brier error than noisy 60q circuit
    assert kir["brier_score"] < qps_hw["brier_score"]
    # Un-decayed gamma=1.0 coherent 60q MPS beats gamma=0.95^l decayed QProtSim MPS on sensitivity & Spearman rho
    assert coh_mps["sensitivity"] > arms["arm3a_qprotsim_60q_gamma095_modal_mps"]["sensitivity"]
    assert coh_mps["spearman_rho_vs_invitro_activity"] > arms["arm3a_qprotsim_60q_gamma095_modal_mps"]["spearman_rho_vs_invitro_activity"]

    mse_imp = rec["mse_single_trust_ot2_reflex_workload_impact"]
    assert mse_imp["mandatory_ot2_confirmation_for_all_positive_vus_hits"] is True
    assert mse_imp["benign_false_alarm_ot2_assays_eliminated_yr"] > 15.0
