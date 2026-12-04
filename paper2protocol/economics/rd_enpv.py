"""
Ledger A — Upstream Biotech R&D Expected Net Present Value (`eNPV`) & Robotic Wet-Lab Waste Model
(`paper2protocol/economics/rd_enpv.py`).

Strictly separated from NHS care-pathway QALY budgets (`never_mixed_with_nhs_inmb = True`).
Grounded in Paul et al. (Nature Reviews Drug Discovery) & DiMasi et al. (J. Health Econ.) phase
transition benchmarks, discounted at biotech weighted average cost of capital (`WACC = 10.5%/yr`),
and tied directly to `tasks/quantum-chemistry-assay` (`7P0O` `CISD1` `[2Fe-2S]` + `49I` ferroptosis).
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ECON_OUT_DIR = ROOT / "results" / "economics"

# Benchmarked pharmaceutical oncology R&D phase parameters (Paul et al. / DiMasi, GBP 2024/25)
ONCOLOGY_RD_PHASES = (
    {"phase": "Hit-to-Lead", "cost_gbp_m": 4.20, "duration_yr": 1.25, "ptrs": 0.68},
    {"phase": "Lead-Optimization", "cost_gbp_m": 9.80, "duration_yr": 1.50, "ptrs": 0.52},
    {"phase": "Preclinical-IND", "cost_gbp_m": 7.50, "duration_yr": 1.00, "ptrs": 0.64},
    {"phase": "Phase-I", "cost_gbp_m": 16.40, "duration_yr": 1.60, "ptrs": 0.48},
    {"phase": "Phase-II", "cost_gbp_m": 38.50, "duration_yr": 2.40, "ptrs": 0.29},
    {"phase": "Phase-III", "cost_gbp_m": 112.00, "duration_yr": 3.00, "ptrs": 0.54},
    {"phase": "Regulatory-Review", "cost_gbp_m": 4.60, "duration_yr": 0.90, "ptrs": 0.88},
)


def compute_ot2_plate_waste_savings(
    *,
    annual_screening_plates: int = 180,
    unshielded_llm_failure_rate: float = 0.36,
    verifier_residual_failure_rate: float = 0.015,
) -> dict[str, Any]:
    """
    Physical wet-lab cost of running a faulty LLM-generated Opentrons OT-2 protocol at the bench
    (cross-contaminated enzyme stock, wrong stoichiometry, or overdrawn buffer) vs catching it
    offline at £0 reagent cost via Text2WetLab's 6-layer Harbor verifier (`spec_check` + `anti_hack`).
    """
    recomb_cisd1_protein_gbp = 285.00   # Purified human CISD1 [2Fe-2S] holoprotein (250 nM stock)
    inhibitor_stocks_gbp = 95.00        # 49I + Erastin + catalytic cofactor stocks
    labware_and_filter_tips_gbp = 42.00 # Corning 96-well optical plate + Opentrons filter tip racks
    scientist_bench_rework_gbp = 170.00 # 2.5 hr @ £68/hr MRC/PSSRU senior research technician FTE
    cost_per_ruined_plate_gbp = (
        recomb_cisd1_protein_gbp + inhibitor_stocks_gbp + labware_and_filter_tips_gbp + scientist_bench_rework_gbp
    )

    unshielded_ruined = annual_screening_plates * unshielded_llm_failure_rate
    gated_ruined = annual_screening_plates * verifier_residual_failure_rate
    plates_saved_yr = unshielded_ruined - gated_ruined
    annual_bench_savings_gbp = plates_saved_yr * cost_per_ruined_plate_gbp

    return {
        "annual_screening_plates": int(annual_screening_plates),
        "cost_per_ruined_ot2_plate_gbp": round(cost_per_ruined_plate_gbp, 2),
        "cost_breakdown_gbp": {
            "recombinant_cisd1_2fe2s_protein": recomb_cisd1_protein_gbp,
            "inhibitor_49i_erastin_stocks": inhibitor_stocks_gbp,
            "corning_96well_and_ot2_filter_tips": labware_and_filter_tips_gbp,
            "bench_scientist_rework_2p5h": scientist_bench_rework_gbp,
        },
        "unshielded_llm_failure_rate": unshielded_llm_failure_rate,
        "verifier_gated_residual_failure_rate": verifier_residual_failure_rate,
        "ruined_plates_avoided_per_year": round(plates_saved_yr, 2),
        "annual_wetlab_waste_avoided_gbp": round(annual_bench_savings_gbp, 2),
    }


def evaluate_rd_enpv_decision_tree(
    *,
    wacc: float = 0.105,
    commercial_launch_npv_gbp_m: float = 4200.0,
    hit_to_lead_months_saved: float = 3.0,
    phase1_ptrs_abs_lift: float = 0.015,
    annual_screening_plates: int = 180,
) -> dict[str, Any]:
    """
    Real-options pharmaceutical R&D decision tree comparing conventional hit-to-lead vs
    X2C/cc-pVDZ QM/MM + Opentrons OT-2 verified hit-to-lead.
    """
    def _tree_enpv(htl_months_cut: float, p1_lift: float, plate_sav_m: float) -> dict[str, float]:
        cum_prob = 1.0
        cum_time_yr = 0.0
        pv_costs_m = 0.0
        for idx, ph in enumerate(ONCOLOGY_RD_PHASES):
            dur = float(ph["duration_yr"])
            cost = float(ph["cost_gbp_m"])
            ptrs = float(ph["ptrs"])
            if idx == 0:
                dur = max(0.5, dur - htl_months_cut / 12.0)
                cost = max(1.0, cost - plate_sav_m * dur)
            elif idx == 3:
                ptrs = min(0.85, ptrs + p1_lift)
            # Mid-phase discounting at WACC
            disc_mid = (1.0 + wacc) ** (-(cum_time_yr + 0.5 * dur))
            pv_costs_m += cum_prob * cost * disc_mid
            cum_prob *= ptrs
            cum_time_yr += dur

        pv_rev_m = cum_prob * commercial_launch_npv_gbp_m * ((1.0 + wacc) ** (-cum_time_yr))
        return {
            "enpv_gbp_m": round(pv_rev_m - pv_costs_m, 4),
            "pv_expected_costs_gbp_m": round(pv_costs_m, 4),
            "pv_expected_launch_value_gbp_m": round(pv_rev_m, 4),
            "cumulative_launch_probability_pct": round(100.0 * cum_prob, 4),
            "time_to_launch_yr": round(cum_time_yr, 3),
        }

    waste = compute_ot2_plate_waste_savings(annual_screening_plates=annual_screening_plates)
    plate_sav_m = waste["annual_wetlab_waste_avoided_gbp"] / 1e6

    baseline = _tree_enpv(0.0, 0.0, 0.0)
    conservative_zero_ptrs_lift = _tree_enpv(hit_to_lead_months_saved, 0.0, plate_sav_m)
    base_case = _tree_enpv(hit_to_lead_months_saved, phase1_ptrs_abs_lift, plate_sav_m)
    upside_case = _tree_enpv(4.5, 0.030, plate_sav_m)

    # WACC sensitivity across 8.5%, 10.5%, 12.0%
    wacc_grid = {}
    for w in (0.085, 0.105, 0.120):
        b0 = evaluate_single_wacc_delta(w, commercial_launch_npv_gbp_m, hit_to_lead_months_saved, phase1_ptrs_abs_lift, plate_sav_m)
        wacc_grid[f"wacc_{w*100:.1f}pct"] = b0

    out = {
        "ledger": "LEDGER_A_UPSTREAM_BIOTECH_RD_ENPV",
        "never_mixed_with_nhs_inmb": True,
        "target_program": "7P0O Human CISD1 [2Fe-2S] Ferroptosis Selective Inhibitor (CTA Preclinical Program)",
        "wacc_discount_rate": wacc,
        "ot2_wetlab_waste_model": waste,
        "baseline_conventional_rd": baseline,
        "quantum_ot2_zero_ptrs_lift_floor": {
            **conservative_zero_ptrs_lift,
            "delta_enpv_gbp_m": round(conservative_zero_ptrs_lift["enpv_gbp_m"] - baseline["enpv_gbp_m"], 4),
        },
        "quantum_ot2_base_case": {
            **base_case,
            "delta_enpv_gbp_m": round(base_case["enpv_gbp_m"] - baseline["enpv_gbp_m"], 4),
        },
        "quantum_ot2_upside_case": {
            **upside_case,
            "delta_enpv_gbp_m": round(upside_case["enpv_gbp_m"] - baseline["enpv_gbp_m"], 4),
        },
        "wacc_sensitivity_delta_enpv_gbp_m": wacc_grid,
    }
    ECON_OUT_DIR.mkdir(parents=True, exist_ok=True)
    (ECON_OUT_DIR / "ledger_a_upstream_rd_enpv.json").write_text(json.dumps(out, indent=2))
    return out


def evaluate_single_wacc_delta(
    wacc: float,
    launch_val_m: float,
    htl_months: float,
    p1_lift: float,
    plate_sav_m: float,
) -> float:
    def _calc(hm: float, pl: float, ps: float) -> float:
        cp, ct, pvc = 1.0, 0.0, 0.0
        for idx, ph in enumerate(ONCOLOGY_RD_PHASES):
            d = float(ph["duration_yr"])
            c = float(ph["cost_gbp_m"])
            p = float(ph["ptrs"])
            if idx == 0:
                d = max(0.5, d - hm / 12.0)
                c = max(1.0, c - ps * d)
            elif idx == 3:
                p = min(0.85, p + pl)
            pvc += cp * c * ((1.0 + wacc) ** (-(ct + 0.5 * d)))
            cp *= p
            ct += d
        return cp * launch_val_m * ((1.0 + wacc) ** (-ct)) - pvc

    return round(_calc(htl_months, p1_lift, plate_sav_m) - _calc(0.0, 0.0, 0.0), 4)
