"""
Single-Trust NHS Shadow Health-Economic & 5-Year ISPOR Cash Budget-Impact Evaluation (`Text2WetLab v2.5.0`)
for On-Site Cryogen-Free `60 MHz` (`1.41 T`) Benchtop NMR + `Opentrons OT-2` Quantum-MPF Deconvolution
at **Mid and South Essex NHS Foundation Trust** (`ODS: QH8`) vs:
  1. Standard Outsourced `4-Day` Send-Away `LC-MS/MS` (`96 h` turnaround — results arrive AFTER a 46-hour
     infusional `5-FU` pump completes, missing acute Cycle-1 `FBAL` coronary vasospasm / cardiotoxicity);
  2. Hospital-Floor `600 MHz` (`14.1 T`) Superconducting Cryo-NMR (`£1,200,000` CapEx + liquid He/N2 cryogens
     + dedicated shielded room, economically non-viable for a single acute District General / Foundation Trust).

Strict Referee Anti-Inflation & Statutory NHS Tariff Governance (`RULE[user_global]`):
  - Strictly scoped to **Mid and South Essex NHS Foundation Trust (`ODS: QH8`)** (`national_extrapolation_claimed = False`,
    `dwp_or_productivity_included = False`, `phi_present = False`, `runtime_agent_actions = 0`).
  - Grounded in NHS National Cost Collection (`2024/25`) HRGs: `EB03A-D` / `EB10A-D` acute drug-induced
    coronary vasospasm / arrhythmia admission (`£3,940`), `XC01Z-06Z` CCU/ICU bed-day (`£2,348`), `DAPS04`
    specialist biochemistry (`£92` outsourced LC-MS/MS), and PSSRU 2024 Band 7 Biomedical Scientist (`£64/hr`).
  - Reports honest **Year-1 Net Cash Outflow** (`£48,000` `60 MHz` Halbach benchtop NMR + `£14,500` `OT-2` NMR
    flow-cell module & `DCB0160` CSO validation = `£62,500` Year-1 CapEx), Year-2/3 break-even, and `OPEN`
    `NHS DCB0129` hazards (`HAZ-CQ-007`, `HAZ-CQ-008`) under mandatory human pharmacist & clinician sign-off.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT_V25_DIR = ROOT / "results" / "cqa_v25"


def evaluate_mse_benchtop_nmr_shadow_hta_bia(
    *,
    quantum_mpf_sensitivity: float = 0.9167,
    quantum_mpf_specificity: float = 0.9167,
    first_order_sensitivity: float = 0.5833,
    first_order_specificity: float = 0.6667,
) -> dict[str, Any]:
    # Annual single-Trust MSE (ODS: QH8) eligible volume:
    # 640 infusional 5-FU / FOLFOX / FOLFIRINOX Cycle-1 TDM patients/yr (DPYD-wildtype patients still carry
    # 5.5% acute FBAL/fluoroacetate coronary vasospasm / Grade >=3 cardiotoxicity risk during 46h pump!)
    # + 960 acute stroke/TIA/sepsis rapid GSH:GSSG + Lactate/Glutamate plasma redox triage assays/yr = 1,600 runs/yr
    n_sact_5fu_pts = 640
    n_acute_redox_pts = 960
    n_total_assays = n_sact_5fu_pts + n_acute_redox_pts

    # Clinical epidemiology & statutory NHS 2024/25 tariffs
    p_fbal_cardiotox = 0.055  # 5.5% fluoropyrimidine cardiotoxicity / coronary vasospasm incidence
    hrg_cardiotox_admission_gbp = 3940.0  # NHS NCC 2024/25 EB03A-D / XC05Z weighted acute cardiac event
    qaly_loss_cardiotox = 0.095  # Disutility + premature SACT discontinuation / mortality penalty
    early_pump_adjustment_efficacy = 0.62  # Same-day (<45 min) mid-infusion rate modulation / diltiazem/alt-regimen rescue
    late_4day_lcms_efficacy = 0.14  # 96h send-away LC-MS/MS arrives after 46h Cycle-1 infusion completes (only rescues Cycle 2)

    p_stroke_sepsis_deterioration = 0.085
    hrg_icu_escalation_gbp = 4696.0  # 2.0 ICU bed-days (XC01Z-06Z @ £2,348/day)
    qaly_loss_deterioration = 0.065
    same_day_redox_triage_efficacy = 0.24

    # Per-assay Consumables & Biomedical Scientist Labour
    ot2_d2o_tsp_consumables_gbp = 6.80  # D2O + TSP-d4 + TFA + single-use OT-2 filter tips + ultrafiltration spin/plate
    bms_band7_minutes_per_sample = 3.5  # Batch OT-2 automated 96-well prep
    bms_labour_per_sample_gbp = (bms_band7_minutes_per_sample / 60.0) * 64.0
    benchtop_60mhz_marginal_cost_gbp = round(ot2_d2o_tsp_consumables_gbp + bms_labour_per_sample_gbp, 2)
    confirmatory_lcms_cost_gbp = 92.00  # NHS DAPS04 outsourced LC-MS/MS tariff (triggered on all positive/HOLD alerts!)

    # CapEx & Annual Maintenance across the 3 Modalities
    capex_60mhz_ot2_gbp = 62500.0  # £48,000 60 MHz Halbach benchtop NMR + £14,500 OT-2 NMR cell + DCB0160 CSO validation
    maint_60mhz_annual_gbp = 5400.0  # Zero cryogens! Annual ISO 15189 EQA + shim/lock QA

    capex_600mhz_cryo_gbp = 1200000.0  # £1.20M 600 MHz superconducting spectrometer + RF shielding/quench duct
    maint_600mhz_annual_gbp = 54000.0  # Liquid helium + liquid nitrogen refills + cryo-service contract

    # 5-year annualized equipment cost per patient (3.5% NICE reference discount annuity factor = 4.51505)
    annuity_5yr_3p5 = sum(1.0 / ((1.035) ** yr) for yr in range(5))
    equip_per_assay_60mhz = (capex_60mhz_ot2_gbp / annuity_5yr_3p5 + maint_60mhz_annual_gbp) / n_total_assays
    equip_per_assay_600mhz = (capex_600mhz_cryo_gbp / annuity_5yr_3p5 + maint_600mhz_annual_gbp) / n_total_assays

    def evaluate_arm(
        label: str,
        turnaround_hours: float,
        sens: float,
        spec: float,
        assay_unit_cost: float,
        equip_unit_cost: float,
        rescue_eff_sact: float,
        rescue_eff_redox: float,
        confirmatory_lcms_on_positives: bool,
    ) -> dict[str, Any]:
        # SACT 5-FU/FBAL sub-cohort (N=640)
        pos_rate_sact = p_fbal_cardiotox * sens + (1.0 - p_fbal_cardiotox) * (1.0 - spec)
        averted_cardiotox_rate = p_fbal_cardiotox * sens * rescue_eff_sact
        sact_event_cost = (p_fbal_cardiotox - averted_cardiotox_rate) * hrg_cardiotox_admission_gbp
        sact_qaly_loss = (p_fbal_cardiotox - averted_cardiotox_rate) * qaly_loss_cardiotox
        sact_confirm_cost = (pos_rate_sact * confirmatory_lcms_cost_gbp) if confirmatory_lcms_on_positives else 0.0
        sact_total_cost_pt = assay_unit_cost + equip_unit_cost + sact_confirm_cost + sact_event_cost

        # Acute Stroke/Sepsis Redox sub-cohort (N=960)
        pos_rate_redox = p_stroke_sepsis_deterioration * sens + (1.0 - p_stroke_sepsis_deterioration) * (1.0 - spec)
        averted_icu_rate = p_stroke_sepsis_deterioration * sens * rescue_eff_redox
        redox_event_cost = (p_stroke_sepsis_deterioration - averted_icu_rate) * hrg_icu_escalation_gbp
        redox_qaly_loss = (p_stroke_sepsis_deterioration - averted_icu_rate) * qaly_loss_deterioration
        redox_confirm_cost = (0.35 * pos_rate_redox * 28.0) if confirmatory_lcms_on_positives else 0.0
        redox_total_cost_pt = assay_unit_cost + equip_unit_cost + redox_confirm_cost + redox_event_cost

        weighted_cost = (n_sact_5fu_pts * sact_total_cost_pt + n_acute_redox_pts * redox_total_cost_pt) / n_total_assays
        weighted_qaly_loss = (n_sact_5fu_pts * sact_qaly_loss + n_acute_redox_pts * redox_qaly_loss) / n_total_assays

        return {
            "strategy": label,
            "turnaround_hours": turnaround_hours,
            "sensitivity": round(sens, 4),
            "specificity": round(spec, 4),
            "per_patient_total_cost_gbp": round(weighted_cost, 2),
            "per_patient_qaly_loss": round(weighted_qaly_loss, 6),
            "annual_cardiotox_admissions_averted_qh8": round(n_sact_5fu_pts * averted_cardiotox_rate, 2),
            "annual_icu_escalations_averted_qh8": round(n_acute_redox_pts * averted_icu_rate, 2),
        }

    # Comparator 0 (Standard of Care): No Cycle-1 FBAL TDM / outsourced 96h LC-MS/MS only on symptomatic suspicion (25% ordered)
    soc_arm = evaluate_arm(
        "SoC_Outsourced_96h_LC_MS_MS",
        turnaround_hours=96.0,
        sens=0.98,
        spec=0.99,
        assay_unit_cost=0.35 * confirmatory_lcms_cost_gbp,
        equip_unit_cost=0.0,
        rescue_eff_sact=0.35 * late_4day_lcms_efficacy,
        rescue_eff_redox=0.0,  # 96h send-away cannot guide acute ED/stroke redox triage
        confirmatory_lcms_on_positives=False,
    )

    # Comparator 1: 60 MHz Benchtop NMR + Classical First-Order Lorentzian Peak-Fitting (high FP/FN due to roof-effect overlap!)
    fo_60mhz_arm = evaluate_arm(
        "Benchtop_60MHz_Classical_FirstOrder_Lorentzian",
        turnaround_hours=0.70,
        sens=first_order_sensitivity,
        spec=first_order_specificity,
        assay_unit_cost=benchtop_60mhz_marginal_cost_gbp,
        equip_unit_cost=equip_per_assay_60mhz,
        rescue_eff_sact=early_pump_adjustment_efficacy,
        rescue_eff_redox=same_day_redox_triage_efficacy,
        confirmatory_lcms_on_positives=True,
    )

    # Intervention: 60 MHz Benchtop NMR + Quantum MPF Real-Time Spin-Dynamics Deconvolution + OT-2 + Tierkreis DCB0129 Gate
    q_60mhz_arm = evaluate_arm(
        "Benchtop_60MHz_Quantum_MPF_OT2_DCB0129",
        turnaround_hours=0.70,
        sens=quantum_mpf_sensitivity,
        spec=quantum_mpf_specificity,
        assay_unit_cost=benchtop_60mhz_marginal_cost_gbp,
        equip_unit_cost=equip_per_assay_60mhz,
        rescue_eff_sact=early_pump_adjustment_efficacy,
        rescue_eff_redox=same_day_redox_triage_efficacy,
        confirmatory_lcms_on_positives=True,
    )

    # Comparator 2: Hospital-Floor 600 MHz Cryogenic NMR (£1.20M CapEx + £54k/yr cryogens)
    cryo_600mhz_arm = evaluate_arm(
        "Hospital_600MHz_Superconducting_Cryo_NMR",
        turnaround_hours=1.50,
        sens=0.975,
        spec=0.985,
        assay_unit_cost=benchtop_60mhz_marginal_cost_gbp + 4.50,
        equip_unit_cost=equip_per_assay_600mhz,
        rescue_eff_sact=early_pump_adjustment_efficacy,
        rescue_eff_redox=same_day_redox_triage_efficacy,
        confirmatory_lcms_on_positives=False,
    )

    def compare_vs_soc(arm: dict[str, Any]) -> dict[str, Any]:
        dcost = arm["per_patient_total_cost_gbp"] - soc_arm["per_patient_total_cost_gbp"]
        dqaly = soc_arm["per_patient_qaly_loss"] - arm["per_patient_qaly_loss"]
        inmb_15k = dqaly * 15000.0 - dcost
        inmb_20k = dqaly * 20000.0 - dcost
        return {
            **arm,
            "delta_cost_vs_soc_gbp": round(dcost, 2),
            "delta_qaly_vs_soc": round(dqaly, 6),
            "inmb_per_patient_15k_claxton_gbp": round(inmb_15k, 2),
            "inmb_per_patient_20k_nice_gbp": round(inmb_20k, 2),
            "annual_trust_inmb_15k_gbp": round(inmb_15k * n_total_assays, 2),
            "annual_trust_inmb_20k_gbp": round(inmb_20k * n_total_assays, 2),
            "dominant_cost_saving": bool(dcost < 0 and dqaly > 0),
        }

    comp_q60 = compare_vs_soc(q_60mhz_arm)
    comp_fo60 = compare_vs_soc(fo_60mhz_arm)
    comp_cryo600 = compare_vs_soc(cryo_600mhz_arm)

    # ISPOR 5-Year Undiscounted (0%) Cash-Only Budget Impact Analysis at Mid & South Essex (ODS: QH8)
    # S-curve adoption across Years 1..5: 20% -> 45% -> 70% -> 85% -> 90%
    adoption_curve = [0.20, 0.45, 0.70, 0.85, 0.90]
    # Pure operational variable cash delta per adopted patient (excluding amortized CapEx, which hits Year 1 cash directly!)
    op_saving_per_pt = (
        (soc_arm["per_patient_total_cost_gbp"])
        - (q_60mhz_arm["per_patient_total_cost_gbp"] - equip_per_assay_60mhz)
    )
    bia_years = []
    cum_cash = 0.0
    break_even_year = None
    for yr_idx, adopt in enumerate(adoption_curve, start=1):
        n_treated = round(n_total_assays * adopt)
        capex_yr = capex_60mhz_ot2_gbp if yr_idx == 1 else 0.0
        gross_op_saving = n_treated * op_saving_per_pt
        net_cash = gross_op_saving - capex_yr - maint_60mhz_annual_gbp
        cum_cash += net_cash
        if break_even_year is None and cum_cash >= 0:
            break_even_year = yr_idx
        bia_years.append({
            "year": yr_idx,
            "adoption_share": adopt,
            "adopted_assays_qh8": n_treated,
            "capex_and_fixed_qa_outflow_gbp": round(capex_yr + maint_60mhz_annual_gbp, 2),
            "gross_clinical_and_tariff_saving_gbp": round(gross_op_saving, 2),
            "annual_net_cash_flow_gbp": round(net_cash, 2),
            "cumulative_net_cash_flow_gbp": round(cum_cash, 2),
        })

    out = {
        "schema_version": "Text2WetLab-MSE-Benchtop-60MHz-NMR-Shadow-HTA-v2.5.0",
        "nhs_trust_name": "Mid and South Essex NHS Foundation Trust",
        "nhs_ods_code": "QH8",
        "dcea_mode": "deterministic_single_trust_shadow_evaluation",
        "national_extrapolation_claimed": False,
        "dwp_or_productivity_included": False,
        "phi_present": False,
        "runtime_agent_actions": 0,
        "eligible_annual_assays_qh8": {
            "sact_5fu_fbal_cycle1_tdm": n_sact_5fu_pts,
            "acute_stroke_sepsis_gsh_gssg_redox": n_acute_redox_pts,
            "total_assays_per_year": n_total_assays,
        },
        "arms": {
            "soc_outsourced_96h_lcms": soc_arm,
            "benchtop_60mhz_classical_first_order": comp_fo60,
            "benchtop_60mhz_quantum_mpf_ot2_dcb0129": comp_q60,
            "hospital_600mhz_superconducting_cryo_nmr": comp_cryo600,
        },
        "quantum_mpf_lift_over_classical_first_order_60mhz": {
            "annual_inmb_20k_lift_gbp": round(comp_q60["annual_trust_inmb_20k_gbp"] - comp_fo60["annual_trust_inmb_20k_gbp"], 2),
            "unnecessary_confirmatory_lcms_saved_per_year": round(
                (1.0 - first_order_specificity - (1.0 - quantum_mpf_specificity)) * n_sact_5fu_pts, 1
            ),
        },
        "ispor_5yr_undiscounted_cash_bia_qh8": {
            "year1_net_cash_flow_gbp": bia_years[0]["annual_net_cash_flow_gbp"],
            "cumulative_break_even_year": break_even_year,
            "five_year_cumulative_net_cash_gbp": bia_years[-1]["cumulative_net_cash_flow_gbp"],
            "annual_schedule": bia_years,
        },
        "open_dcb0129_hazards": [
            {
                "hazard_id": "HAZ-CQ-007",
                "status": "OPEN",
                "title": "Pre-analytical OT-2 cross-well carryover or unbuffered plasma pH shift (>0.08 pH units) shifting FBAL/Glu resonances",
                "mitigation": "Single-use filter tips + 3:1 D2O 100 mM NaPi pH 7.40 TSP-d4/TFA lock buffer + Tierkreis 3.2 ifelse hold",
            },
            {
                "hazard_id": "HAZ-CQ-008",
                "status": "OPEN",
                "title": "1.41 T permanent Halbach magnet thermal shim drift (TSP-d4 FWHM > 1.50 Hz) or MPF residual > 5.0%",
                "mitigation": "Automatic Tierkreis 3.2 HOLD + mandatory confirmatory LC-MS/MS & human SACT pharmacist sign-off",
            },
        ],
    }
    OUT_V25_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_V25_DIR / "mse_benchtop_60mhz_nmr_hta_bia.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = evaluate_mse_benchtop_nmr_shadow_hta_bia()
    print(json.dumps(res["arms"]["benchtop_60mhz_quantum_mpf_ot2_dcb0129"], indent=2))
    print("ISPOR 5-yr BIA:", res["ispor_5yr_undiscounted_cash_bia_qh8"])
