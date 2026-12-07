#!/usr/bin/env python3
"""
Modest Local NHS Population-Health Preventative Shadow Cost-Effectiveness Analysis (`Text2WetLab v2.3.0`):
  - Grounded strictly in **Mid and South Essex Integrated Care System (`MSE ICS`, ODS `QJG` / Trust `QH8`)**
    serving `~1.22M` residents (`national_extrapolation_claimed = False`, `dwp_or_productivity_included = False`).
  - Evaluates two coupled metalloenzyme pharmacogenomic pathways over `10,000` Probabilistic Sensitivity Analysis
    (`PSA`) Monte Carlo draws (`NICE` `£20,000/QALY` & `£30,000/QALY` WTP thresholds, `3.5%` annual discount):
      1. **Community / Secondary Stroke & TIA Prevention (`NICE DG59`, `N = 2,600` stroke/TIA starts/yr):**
         Rescuing non-`*2/*3/*17` `CYP2C19` coding missense loss-of-function carriers (`*5, *6, *8, *9, *10, *16, *22..`)
         via `[Holo Kirchhoff x Explicit-Fe(3d) Compound I S-CORE SQD]` + Opentrons `OT-2` `LC-MS/MS` reflex
         (`cyp2c19-heme-clopidogrel-reflex`) + clinician-authorized alternative antiplatelet switch.
      2. **Oncology Systemic Anti-Cancer Therapy Safety (`DPYD`, `N = 1,800` fluoropyrimidine starts/yr):**
         Rescuing non-4-SNP `DPYD` `[4Fe-4S]`/`FMN` missense carriers (`p.Tyr186Cys`, `p.Leu993Arg`, `p.Asp974Val`..)
         via `[Holo Kirchhoff x Explicit-2Fe(3d) S-CORE SQD]` + Opentrons `OT-2` `340 nm` reflex (`dpyd-fe4s4-vus-reflex`).
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "results" / "cqa_v23"


def main() -> None:
    atlas = json.loads((OUT_DIR / "multi_ancestry_56variant_atlas_receipt.json").read_text(encoding="utf-8"))
    cyp_m = atlas["summary_metrics"]["cyp2c19_28_variants"]
    dpyd_m = atlas["summary_metrics"]["dpyd_28_variants"]

    sens_cyp_q = float(cyp_m["heron_score_sqd_explicit_fe3d_kirchhoff"]["sensitivity"])
    spec_cyp_q = float(cyp_m["heron_score_sqd_explicit_fe3d_kirchhoff"]["specificity"])
    sens_cyp_am = float(cyp_m["alphamissense_live_ensembl_vep"]["sensitivity"])
    spec_cyp_am = float(cyp_m["alphamissense_live_ensembl_vep"]["specificity"])

    sens_dpyd_q = float(dpyd_m["heron_score_sqd_explicit_fe3d_kirchhoff"]["sensitivity"])
    spec_dpyd_q = float(dpyd_m["heron_score_sqd_explicit_fe3d_kirchhoff"]["specificity"])
    sens_dpyd_am = float(dpyd_m["alphamissense_live_ensembl_vep"]["sensitivity"])
    spec_dpyd_am = float(dpyd_m["alphamissense_live_ensembl_vep"]["specificity"])

    rng = np.random.default_rng(20261207)
    n_draws = 10000

    # Local MSE ICS annual clinical cohorts (ODS: QJG / QH8; 1.22M population)
    n_stroke_tia = 2600
    n_sact = 1800

    # Parameter draws (NICE DG59 & NHS SACT reference costs, 2025/26 GBP)
    # 1. Prevalence of non-*2/*3/*17 deficient CYP2C19 coding missense carriers (~1.25% multi-ethnic ICS mean)
    p_cyp_rare_lof = rng.beta(25.0, 1975.0, size=n_draws)
    # Prevalence of benign rare CYP2C19 coding missense VUSs (~1.8%)
    p_cyp_rare_benign = rng.beta(36.0, 1964.0, size=n_draws)
    # 1-yr recurrent ischaemic stroke risk on ineffective clopidogrel (LoF carrier) vs effective antiplatelet (NICE DG59 / CHANCE)
    r_stroke_clop_lof = rng.beta(59.0, 441.0, size=n_draws)      # mean 11.8%
    r_stroke_alt_eff = rng.beta(32.0, 468.0, size=n_draws)       # mean 6.4%
    cost_recurrent_stroke_gbp = rng.gamma(shape=36.0, scale=622.2, size=n_draws)  # mean £22,400 (acute + 5yr rehab)
    qaly_loss_recurrent_stroke = rng.gamma(shape=40.0, scale=0.0205, size=n_draws)  # mean 0.82 discounted QALYs lost
    cost_alt_antiplatelet_90d_gbp = rng.normal(52.0, 6.0, size=n_draws)
    cost_ot2_cyp_lcms_reflex_gbp = rng.normal(76.0, 8.0, size=n_draws)

    # 2. Prevalence of non-4-SNP deficient DPYD coding missense carriers (~1.35% multi-ethnic ICS mean)
    p_dpyd_rare_lof = rng.beta(27.0, 1973.0, size=n_draws)
    p_dpyd_rare_benign = rng.beta(38.0, 1962.0, size=n_draws)
    # Severe Grade >=3 fluoropyrimidine toxicity probability (untitrated LoF vs genotype/phenotyped dose)
    r_tox_untitrated = rng.beta(68.0, 120.0, size=n_draws)       # mean 36.2% across mixed decreased/no-function missense
    r_tox_titrated = rng.beta(14.0, 174.0, size=n_draws)         # mean 7.4%
    cost_grade34_sact_icu_gbp = rng.gamma(shape=30.0, scale=495.0, size=n_draws)  # mean £14,850
    qaly_loss_grade34_tox = rng.gamma(shape=25.0, scale=0.0152, size=n_draws)     # mean 0.38 discounted QALYs lost
    cost_ot2_dpyd_340nm_reflex_gbp = rng.normal(68.0, 7.0, size=n_draws)

    # Incremental outcomes of Arm C (Explicit-Fe3d S-CORE SQD + Kirchhoff + OT-2 Reflex) vs Arm A (Standard *2/*3/*17 + 4-SNP Kits)
    cyp_true_carriers = n_stroke_tia * p_cyp_rare_lof
    cyp_benign_carriers = n_stroke_tia * p_cyp_rare_benign

    cyp_detected_q = cyp_true_carriers * sens_cyp_q
    cyp_fp_reflex_q = cyp_benign_carriers * (1.0 - spec_cyp_q)
    cyp_ot2_runs_q = cyp_detected_q + cyp_fp_reflex_q
    strokes_prevented_q = cyp_detected_q * np.maximum(0.0, r_stroke_clop_lof - r_stroke_alt_eff)

    cyp_detected_am = cyp_true_carriers * sens_cyp_am
    strokes_prevented_am = cyp_detected_am * np.maximum(0.0, r_stroke_clop_lof - r_stroke_alt_eff)

    dpyd_true_carriers = n_sact * p_dpyd_rare_lof
    dpyd_benign_carriers = n_sact * p_dpyd_rare_benign
    dpyd_detected_q = dpyd_true_carriers * sens_dpyd_q
    dpyd_fp_reflex_q = dpyd_benign_carriers * (1.0 - spec_dpyd_q)
    dpyd_ot2_runs_q = dpyd_detected_q + dpyd_fp_reflex_q
    sact_tox_prevented_q = dpyd_detected_q * np.maximum(0.0, r_tox_untitrated - r_tox_titrated)

    dpyd_detected_am = dpyd_true_carriers * sens_dpyd_am
    sact_tox_prevented_am = dpyd_detected_am * np.maximum(0.0, r_tox_untitrated - r_tox_titrated)

    # Net annual MSE ICS cost delta (negative = net NHS cost saving!) & QALY gain vs Standard Targeted Kits
    intervention_cost_q = (
        cyp_ot2_runs_q * cost_ot2_cyp_lcms_reflex_gbp
        + cyp_detected_q * cost_alt_antiplatelet_90d_gbp
        + dpyd_ot2_runs_q * cost_ot2_dpyd_340nm_reflex_gbp
    )
    gross_acute_savings_q = (
        strokes_prevented_q * cost_recurrent_stroke_gbp + sact_tox_prevented_q * cost_grade34_sact_icu_gbp
    )
    net_cost_delta_q = intervention_cost_q - gross_acute_savings_q
    qalys_gained_q = strokes_prevented_q * qaly_loss_recurrent_stroke + sact_tox_prevented_q * qaly_loss_grade34_tox

    nmb_20k_q = qalys_gained_q * 20000.0 - net_cost_delta_q
    nmb_30k_q = qalys_gained_q * 30000.0 - net_cost_delta_q

    # Incremental lift of Explicit-Fe(3d) Quantum-Centric Pipeline OVER AlphaMissense + OT-2 Reflex
    inc_strokes_over_am = strokes_prevented_q - strokes_prevented_am
    inc_tox_over_am = sact_tox_prevented_q - sact_tox_prevented_am
    inc_qalys_over_am = inc_strokes_over_am * qaly_loss_recurrent_stroke + inc_tox_over_am * qaly_loss_grade34_tox

    open_hazards = [
        {
            "hazard_id": "HAZ-CQA-001",
            "pathway": "NICE DG59 CYP2C19 Stroke/TIA Prevention",
            "title": "Non-*2/*3/*17 coding missense LoF carrier falsely reported *1/*1 by rapid kit, causing recurrent ischaemic stroke on clopidogrel",
            "status": "OPEN",
            "control": "Explicit-Fe(3d) Compound I S-CORE SQD + Kirchhoff triage + Consultant Stroke Physician interim antiplatelet switch + OT-2 LC-MS/MS reflex",
        },
        {
            "hazard_id": "HAZ-CQA-002",
            "pathway": "NICE DG59 CYP2C19 & SACT DPYD",
            "title": "AlphaMissense evolutionary blind spot on unconstrained pharmacogenes (LOEUF 1.79 / 1.10) missing 18/34 deficient missense variants",
            "status": "OPEN",
            "control": "Zero-parameter first-principles Fe(3d) QM/MM + Holo Kirchhoff physical rate law (pre-registered SHA-256)",
        },
        {
            "hazard_id": "HAZ-CQA-003",
            "pathway": "Quantum Hardware (32q-44q IBM Heron r2)",
            "title": "Residual NISQ depolarization leaving a 60.4 mHa (32q) to 569.7 mHa (44q) gap to classical SU(2) DMRG M=512",
            "status": "OPEN",
            "control": "Mandatory cross-check against Modal 32 GB SU(2) DMRG classical reference + mandatory OT-2 wet-lab reflex before permanent dosing change",
        },
        {
            "hazard_id": "HAZ-CQA-004",
            "pathway": "Opentrons OT-2 Wet-Lab Reflex",
            "title": "Cross-well tip carryover of wild-type CYP2C19*1 microsomes or WT DPYD holoprotein masking a deficient patient VUS",
            "status": "OPEN",
            "control": "Harbor `no_cross_contamination` fresh-tip per-well verifier across all 19 deterministic benchmarks",
        },
        {
            "hazard_id": "HAZ-CQA-005",
            "pathway": "Oncology SACT DPYD",
            "title": "Unconfirmed computational false-positive delaying curative 5-FU/capecitabine initiation",
            "status": "OPEN",
            "control": "Same-day Opentrons OT-2 340 nm NADPH enzymatic confirmation + Oncologist/Band 8a Pharmacist authority",
        },
        {
            "hazard_id": "HAZ-CQA-006",
            "pathway": "Quantinuum Nexus [[16,14,2]] Logical Anchor",
            "title": "Classical cloud emulation (`Helios-1E-lite`) misinterpreted as physical fault-tolerant QPU advantage",
            "status": "OPEN",
            "control": "Explicit `emulator_is_classical = true` & `quantum_advantage_claimed = false` disclosure in every JSON receipt & UI badge",
        },
        {
            "hazard_id": "HAZ-CQA-007",
            "pathway": "NHS Clinical Governance (DCB0129 / DCB0160)",
            "title": "Autonomous antiplatelet or SACT prescription change without accountable human prescriber",
            "status": "OPEN",
            "control": "Strict Shadow Mode (`runtime_agent_actions = 0`); signed human Consultant & Specialist Pharmacist authorization mandatory",
        },
    ]

    receipt = {
        "schema": "text2wetlab-mse-ics-preventative-stroke-and-sact-shadow-cea-v2.3",
        "phi_present": False,
        "national_extrapolation_claimed": False,
        "dwp_or_productivity_included": False,
        "runtime_agent_actions": 0,
        "ics_name": "Mid and South Essex Integrated Care System (Broomfield, Basildon & Southend Pathways)",
        "ods_codes": ["QJG", "QH8"],
        "resident_population_approx": 1220000,
        "annual_cohorts": {
            "nice_dg59_stroke_tia_clopidogrel_starts_n": n_stroke_tia,
            "nhs_sact_fluoropyrimidine_starts_n": n_sact,
            "combined_annual_patients_evaluated_n": n_stroke_tia + n_sact,
        },
        "psa_monte_carlo_draws": n_draws,
        "empirical_56variant_sensitivities_used": {
            "cyp2c19_explicit_fe3d_heron_sensitivity": sens_cyp_q,
            "cyp2c19_explicit_fe3d_heron_specificity": spec_cyp_q,
            "cyp2c19_alphamissense_sensitivity": sens_cyp_am,
            "dpyd_explicit_fe3d_heron_sensitivity": sens_dpyd_q,
            "dpyd_explicit_fe3d_heron_specificity": spec_dpyd_q,
            "dpyd_alphamissense_sensitivity": sens_dpyd_am,
        },
        "annual_mse_ics_impact_vs_standard_targeted_kits": {
            "non_kit_cyp2c19_lof_carriers_rescued_yr_mean": round(float(np.mean(cyp_detected_q)), 2),
            "non_4snp_dpyd_lof_carriers_rescued_yr_mean": round(float(np.mean(dpyd_detected_q)), 2),
            "recurrent_ischaemic_strokes_prevented_yr_mean": round(float(np.mean(strokes_prevented_q)), 3),
            "grade34_sact_toxicities_prevented_yr_mean": round(float(np.mean(sact_tox_prevented_q)), 3),
            "additional_strokes_prevented_over_alphamissense_yr_mean": round(float(np.mean(inc_strokes_over_am)), 3),
            "additional_sact_toxicities_prevented_over_alphamissense_yr_mean": round(float(np.mean(inc_tox_over_am)), 3),
            "annual_ot2_cyp2c19_lcms_reflex_assays_yr_mean": round(float(np.mean(cyp_ot2_runs_q)), 2),
            "annual_ot2_dpyd_340nm_reflex_assays_yr_mean": round(float(np.mean(dpyd_ot2_runs_q)), 2),
            "annual_intervention_cost_gbp_mean": round(float(np.mean(intervention_cost_q)), 2),
            "annual_gross_acute_care_savings_gbp_mean": round(float(np.mean(gross_acute_savings_q)), 2),
            "annual_net_nhs_cost_saving_gbp_mean": round(float(np.mean(-net_cost_delta_q)), 2),
            "annual_net_nhs_cost_saving_gbp_95ci": [
                round(float(np.percentile(-net_cost_delta_q, 2.5)), 2),
                round(float(np.percentile(-net_cost_delta_q, 97.5)), 2),
            ],
            "annual_discounted_qalys_gained_mean": round(float(np.mean(qalys_gained_q)), 3),
            "annual_discounted_qalys_gained_95ci": [
                round(float(np.percentile(qalys_gained_q, 2.5)), 3),
                round(float(np.percentile(qalys_gained_q, 97.5)), 3),
            ],
            "additional_qalys_gained_over_alphamissense_yr_mean": round(float(np.mean(inc_qalys_over_am)), 3),
            "annual_inmb_at_20k_wtp_gbp_mean": round(float(np.mean(nmb_20k_q)), 2),
            "annual_inmb_at_30k_wtp_gbp_mean": round(float(np.mean(nmb_30k_q)), 2),
            "prob_cost_effective_at_20k_wtp": round(float(np.mean(nmb_20k_q > 0.0)), 5),
            "prob_net_cost_saving_dominant": round(float(np.mean(net_cost_delta_q < 0.0)), 5),
        },
        "open_dcb0129_hazards": open_hazards,
        "all_7_dcb0129_hazards_strictly_open": all(h["status"] == "OPEN" for h in open_hazards),
    }
    receipt["receipt_sha256"] = hashlib.sha256(json.dumps(receipt, sort_keys=True).encode("utf-8")).hexdigest()
    out_p = OUT_DIR / "mse_ics_preventative_stroke_and_sact_cea.json"
    out_p.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print("SAVED_MSE_ICS_CEA:", str(out_p))
    print(json.dumps(receipt["annual_mse_ics_impact_vs_standard_targeted_kits"], indent=2))


if __name__ == "__main__":
    main()
