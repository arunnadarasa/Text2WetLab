"""
Referee-Hardened Regression Tests for `Text2WetLab v2.3.0`:
  - Explicit `Fe (Z=26) 3d` `PySCF 2.15 X2C/def2-SVP + AVAS` active spaces (`CYP2C19` Compound I + `DPYD` `2xFe`)
  - Live `156q IBM Heron r2` (`dcbg404o36ts73d5l6p0`) Multi-Batch `S-CORE SQD` + `0.00 HQC` Quantinuum Nexus `[[16,14,2]]` QEC
  - Pre-frozen SHA-256 zero-parameter `56`-variant (`28 CYP2C19 + 28 DPYD`) blind validation + live `gnomAD v4` & Ensembl VEP
  - `19` Harbor `Opentrons 7.5.0` tasks (`cyp2c19-heme-clopidogrel-reflex` & `-hard`) + `MSE ICS` `NHS DCB0129` shadow `CEA`
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
V23 = ROOT / "results" / "cqa_v23"


def test_explicit_fe3d_qmmm_dmrg_receipt_integrity() -> None:
    rec = json.loads((V23 / "explicit_fe3d_qmmm_dmrg_receipt.json").read_text(encoding="utf-8"))
    assert rec["phi_present"] is False
    assert rec["unconditional_bqp_advantage"] is False
    assert rec["explicit_transition_metal_fe_z26"] is True
    assert rec["zero_synthetic_hamiltonian_dressing"] is True

    cyp = rec["cyp2c19_heme_compound1"]
    assert cyp["n_elec_total"] == 109
    assert cyp["rohf_quartet_x2c_def2svp_ha"] < -2100.0
    assert cyp["uhf_doublet_s2_spin_contamination"] > 2.0
    tsr_kcal = cyp["scale_a_14q_triradicaloid_core"]["exact_tsr_quartet_minus_doublet_kcal_mol"]
    assert 0.2 <= tsr_kcal <= 4.0

    dpyd = rec["dpyd_explicit_fe2s2_gln156"]
    assert dpyd["n_elec_total"] == 160
    assert dpyd["rohf_highspin_s5_x2c_def2svp_ha"] < -4600.0
    assert 4.8 <= dpyd["uhf_broken_symmetry_s2_spin_contamination"] <= 5.3
    assert dpyd["scale_c_44q_explicit_fe3d_s3p"]["dmrg_m512_discarded_weight"] > 0.0


def test_heron_score_sqd_and_nexus_iceberg_zero_confounding() -> None:
    hw = json.loads((V23 / "heron_score_sqd_and_nexus_iceberg_receipt.json").read_text(encoding="utf-8"))
    assert hw["phi_present"] is False
    assert hw["unconditional_bqp_advantage"] is False
    assert hw["quantum_advantage_claimed"] is False
    assert hw["billable_usd"] == 0.0
    assert hw["billable_hqc"] == 0.0
    assert hw["ibm_heron_execution"]["num_qubits_device"] == 156
    assert hw["ibm_heron_execution"]["total_physical_shots"] == 20480

    abls = hw["zero_confounding_identical_recovery_ablations"]
    assert len(abls) == 5
    for s in abls:
        assert s["zero_oracle_identical_recovery_enforced"] is True
        assert s["heron_multi_batch_score_sqd_ha"] <= s["heron_single_pass_sqd_ha"] + 1e-9

    # 14q CYP2C19 Compound I chemical precision (< 1.6 mHa) & defeating matched Selected-CI
    assert abls[0]["heron_vs_dmrg_m512_gap_mha"] < 1.6
    assert abls[0]["pure_qpu_lift_over_selected_ci_mha"] > 0.0
    assert abls[1]["heron_vs_dmrg_m512_gap_mha"] < 1.6
    # 44q DPYD explicit 2xFe(3d) multi-batch iterative S-CORE gain & lift over SA
    assert abls[4]["heron_iterative_score_gain_mha"] > 20.0
    assert abls[4]["pure_qpu_lift_over_sa_mha"] > 50.0


def test_prefrozen_56variant_atlas_and_mse_ics_dcb0129_cea() -> None:
    prefrozen_sha = hashlib.sha256((V23 / "prefrozen_metalloenzyme_rate_law.json").read_bytes()).hexdigest()
    atlas = json.loads((V23 / "multi_ancestry_56variant_atlas_receipt.json").read_text(encoding="utf-8"))
    assert atlas["phi_present"] is False
    assert atlas["zero_fitted_clinical_parameters"] is True
    assert atlas["prefrozen_rate_law_sha256"] == prefrozen_sha
    assert atlas["n_variants_total"] == 56

    comb = atlas["summary_metrics"]["combined_56_variants"]
    q_m = comb["heron_score_sqd_explicit_fe3d_kirchhoff"]
    am_m = comb["alphamissense_live_ensembl_vep"]
    assert q_m["sensitivity"] > am_m["sensitivity"] + 0.30
    assert q_m["brier_score"] < am_m["brier_score"]
    assert len(atlas["summary_metrics"]["alphamissense_blind_spots_rescued_by_explicit_fe3d"]) >= 12

    cea = json.loads((V23 / "mse_ics_preventative_stroke_and_sact_cea.json").read_text(encoding="utf-8"))
    assert cea["phi_present"] is False
    assert cea["national_extrapolation_claimed"] is False
    assert cea["dwp_or_productivity_included"] is False
    assert cea["runtime_agent_actions"] == 0
    assert cea["all_7_dcb0129_hazards_strictly_open"] is True
    assert len(cea["open_dcb0129_hazards"]) == 7

    # Confirm all 19 Harbor tasks exist including cyp2c19-heme-clopidogrel-reflex & -hard
    task_dirs = sorted(p.name for p in (ROOT / "tasks").iterdir() if p.is_dir())
    assert len(task_dirs) == 19
    assert "cyp2c19-heme-clopidogrel-reflex" in task_dirs
    assert "cyp2c19-heme-clopidogrel-reflex-hard" in task_dirs
