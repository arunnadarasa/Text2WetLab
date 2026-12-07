#!/usr/bin/env python3
"""
Render 300-DPI publication figures `fig_q8_explicit_fe3d_score_sqd_and_iceberg_qec.png` and
`fig_q9_56variant_multi_ancestry_atlas_and_mse_ics_cea.png`, copy into `manuscript_quantum_nhs/figures/`
and the conversation artifact directory, and export the `56`-variant Curated Dataset Viewer JSON +
`paper_ids.txt` into `<artifact_dir>/scratch/` (`Text2WetLab v2.3.0`).
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
V23_DIR = ROOT / "results" / "cqa_v23"
FIG_DIR = ROOT / "docs" / "figures"
MS_FIG_DIR = ROOT / "manuscript_quantum_nhs" / "figures"
ART_DIR = Path("/Users/openclaw/.gemini/antigravity/brain/4bb6f2c5-0b67-4df6-bc2e-7696fccaba61")


def main() -> None:
    dmrg = json.loads((V23_DIR / "explicit_fe3d_qmmm_dmrg_receipt.json").read_text(encoding="utf-8"))
    hw = json.loads((V23_DIR / "heron_score_sqd_and_nexus_iceberg_receipt.json").read_text(encoding="utf-8"))
    atlas = json.loads((V23_DIR / "multi_ancestry_56variant_atlas_receipt.json").read_text(encoding="utf-8"))
    cea = json.loads((V23_DIR / "mse_ics_preventative_stroke_and_sact_cea.json").read_text(encoding="utf-8"))

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    MS_FIG_DIR.mkdir(parents=True, exist_ok=True)
    (ART_DIR / "scratch").mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({"font.size": 9.2, "axes.titlesize": 10.2, "axes.labelsize": 9.2})

    # =========================================================================
    # FIGURE Q8: Explicit Fe(3d) Multi-Batch S-CORE SQD & [[16,14,2]] Logical TSR
    # =========================================================================
    fig8, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=300)

    abls = hw["zero_confounding_identical_recovery_ablations"]
    labels = [
        "14q CYP2C19\nDoublet (S=1/2)",
        "14q CYP2C19\nQuartet (S=3/2)",
        "32q CYP2C19\nDoublet (1.5e8)",
        "32q CYP2C19\nQuartet (9.2e7)",
        "44q DPYD 2Fe\nSinglet (5.0e11)",
    ]
    x = np.arange(len(labels))
    w = 0.25
    lift_unif = [s["pure_qpu_lift_over_uniform_mha"] for s in abls]
    lift_sa = [s["pure_qpu_lift_over_sa_mha"] for s in abls]
    iter_gain = [s["heron_iterative_score_gain_mha"] for s in abls]

    b1 = ax1.bar(x - w, lift_unif, width=w, color="#0284c7", label="QPU Lift vs Uniform (mHa)")
    b2 = ax1.bar(x, lift_sa, width=w, color="#059669", label="QPU Lift vs Sim. Annealing (mHa)")
    b3 = ax1.bar(x + w, iter_gain, width=w, color="#7c3aed", label="Iterative S-CORE (I=4 vs I=1) Gain")
    ax1.axhline(0.0, color="#334155", lw=0.9)
    for bar in (b1[-1], b2[-1], b3[-1]):
        v = bar.get_height()
        ax1.text(bar.get_x() + bar.get_width() / 2.0, v + 2.0, f"+{v:.1f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.0)
    ax1.set_ylabel("Zero-Oracle Identical-Recovery Energy Gain (mHa)")
    ax1.set_title(f"A. Explicit Fe(Z=26) 3d Multi-Batch S-CORE SQD ({hw['ibm_heron_execution']['backend_name']} {hw['ibm_heron_execution']['job_id']})")
    ax1.grid(True, axis="y", alpha=0.28)
    ax1.legend(loc="upper left", fontsize=7.8)

    # Panel B: 14q CYP2C19 Compound I Correlation Error vs Exact CASCI/DMRG (Chemical Precision 1.6 mHa Line!)
    d14 = abls[0]
    exact_d14 = d14["modal_su2_dmrg_m512_gold_ha"]
    methods_14q = [
        ("Open-Shell\nRef Det", (d14["reference_det_ha"] - exact_d14) * 1000.0, "#94a3b8"),
        ("Uniform +\nS-CORE", (d14["uniform_score_sqd_ha"] - exact_d14) * 1000.0, "#64748b"),
        ("Sim. Anneal\n+ S-CORE", (d14["simulated_annealing_score_sqd_ha"] - exact_d14) * 1000.0, "#d97706"),
        ("Matched\nSelected-CI", (d14["selected_ci_matched_subspace_ha"] - exact_d14) * 1000.0, "#2563eb"),
        ("Heron r2\n1-Pass (I=1)", (d14["heron_single_pass_sqd_ha"] - exact_d14) * 1000.0, "#8b5cf6"),
        ("Heron r2\nS-CORE (I=4)", (d14["heron_multi_batch_score_sqd_ha"] - exact_d14) * 1000.0, "#059669"),
        ("[[16,14,2]]\nLogical QEC", (d14["iceberg_16_14_2_postselected_ha"] - exact_d14) * 1000.0, "#0f766e"),
    ]
    xm = np.arange(len(methods_14q))
    vals_m = [max(0.1, v) for _, v, _ in methods_14q]
    bars_m = ax2.bar(xm, vals_m, color=[c for _, _, c in methods_14q], width=0.54)
    ax2.set_yscale("log")
    ax2.axhline(1.6, ls="--", lw=1.3, color="#dc2626", label="Chemical Precision (1.6 mHa = 1.0 kcal/mol)")
    for bar, (_, orig_v, _) in zip(bars_m, methods_14q):
        ax2.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() * 1.15, f"{orig_v:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax2.set_xticks(xm)
    ax2.set_xticklabels([n for n, _, _ in methods_14q], fontsize=7.6)
    ax2.set_ylabel("|E - E_exact| Error on 14q Compound I Doublet (mHa, log)")
    ax2.set_title("B. CYP2C19 Compound I [Fe(IV)=O] Chemical Precision & [[16,14,2]] QEC")
    ax2.set_ylim(0.4, 240.0)
    ax2.grid(True, axis="y", alpha=0.28)
    ax2.legend(loc="upper right", fontsize=7.8)

    fig8.tight_layout()
    p_fig8 = FIG_DIR / "fig_q8_explicit_fe3d_score_sqd_and_iceberg_qec.png"
    fig8.savefig(p_fig8, dpi=300)
    plt.close(fig8)

    # =========================================================================
    # FIGURE Q9: Pre-Frozen 56-Variant Atlas vs AlphaMissense & MSE ICS Shadow CEA
    # =========================================================================
    fig9, (ax3, ax4) = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=300)

    comb = atlas["summary_metrics"]["combined_56_variants"]
    model_specs = [
        ("heron_score_sqd_explicit_fe3d_kirchhoff", "Explicit Fe(3d)\nHeron S-CORE\n+ Kirchhoff"),
        ("modal_su2_dmrg_explicit_fe3d_kirchhoff", "Explicit Fe(3d)\nModal SU(2) DMRG\n+ Kirchhoff"),
        ("alphamissense_live_ensembl_vep", "AlphaMissense\n(Live Ensembl\nVEP)"),
        ("polyphen2_live_ensembl_vep", "PolyPhen-2\n(Live Ensembl\nVEP)"),
        ("sift_live_ensembl_vep", "SIFT\n(Live Ensembl\nVEP)"),
    ]
    x3 = np.arange(len(model_specs))
    sens_pct = [comb[k]["sensitivity"] * 100.0 for k, _ in model_specs]
    ci_lo = [sens_pct[i] - comb[k]["sensitivity_95ci_clopper_pearson"][0] * 100.0 for i, (k, _) in enumerate(model_specs)]
    ci_hi = [comb[k]["sensitivity_95ci_clopper_pearson"][1] * 100.0 - sens_pct[i] for i, (k, _) in enumerate(model_specs)]
    brier_scaled = [(1.0 - comb[k]["brier_score"]) * 100.0 for k, _ in model_specs]

    w3 = 0.34
    b_s = ax3.bar(x3 - w3 / 2, sens_pct, width=w3, yerr=[ci_lo, ci_hi], capsize=3.5, color="#059669", label="Sensitivity on Deficient Alleles (%, 95% CI)")
    b_b = ax3.bar(x3 + w3 / 2, brier_scaled, width=w3, color="#2563eb", label="Calibration Score (1 - Brier) × 100")
    for i, (bar, sv, (k, _)) in enumerate(zip(b_s, sens_pct, model_specs)):
        top_ci = sv + ci_hi[i]
        ax3.text(bar.get_x() + bar.get_width() / 2.0, top_ci + 1.8, f"{sv:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#065f46")
        ax3.text(b_b[i].get_x() + b_b[i].get_width() / 2.0, brier_scaled[i] + 1.8, f"B={comb[k]['brier_score']:.3f}", ha="center", va="bottom", fontsize=7.1, fontweight="bold", color="#1e40af")

    ax3.set_xticks(x3)
    ax3.set_xticklabels([lbl for _, lbl in model_specs], fontsize=7.9)
    ax3.set_ylim(0, 112)
    ax3.set_ylabel("Pre-Frozen Zero-Param N=56 Performance (%)")
    ax3.set_title("A. 56-Variant CYP2C19 + DPYD Blind Atlas (13 AlphaMissense Misses Rescued)")
    ax3.grid(True, axis="y", alpha=0.28)
    ax3.legend(loc="lower right", fontsize=7.7)

    # Panel B: gnomAD v4 Ancestry Disparity & MSE ICS Preventative Impact
    imp = cea["annual_mse_ics_impact_vs_standard_targeted_kits"]
    cats = [
        "CYP2C19\nNon-*2/*3/*17\nRescued/yr",
        "DPYD\nNon-4-SNP\nRescued/yr",
        "Grade >=3\nSACT Tox\nPrevented/yr",
        "Recurrent\nStrokes Prev.\n/yr (×10)",
        "Discounted\nQALYs Gained\n/yr (×10)",
    ]
    vals_cea = [
        imp["non_kit_cyp2c19_lof_carriers_rescued_yr_mean"],
        imp["non_4snp_dpyd_lof_carriers_rescued_yr_mean"],
        imp["grade34_sact_toxicities_prevented_yr_mean"],
        imp["recurrent_ischaemic_strokes_prevented_yr_mean"] * 10.0,
        imp["annual_discounted_qalys_gained_mean"] * 10.0,
    ]
    disp_labels = [
        f"{imp['non_kit_cyp2c19_lof_carriers_rescued_yr_mean']:.1f}",
        f"{imp['non_4snp_dpyd_lof_carriers_rescued_yr_mean']:.1f}",
        f"{imp['grade34_sact_toxicities_prevented_yr_mean']:.2f}",
        f"{imp['recurrent_ischaemic_strokes_prevented_yr_mean']:.2f} strokes",
        f"+{imp['annual_discounted_qalys_gained_mean']:.2f} QALYs",
    ]
    x4 = np.arange(len(cats))
    b_c = ax4.bar(x4, vals_cea, color=["#0284c7", "#0d9488", "#d97706", "#dc2626", "#7c3aed"], width=0.55)
    for bar, dl in zip(b_c, disp_labels):
        ax4.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() + 0.8, dl, ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax4.set_xticks(x4)
    ax4.set_xticklabels(cats, fontsize=7.6)
    ax4.set_ylim(0, max(vals_cea) * 1.22)
    ax4.set_ylabel("Mid & South Essex ICS (N=4,400/yr) Shadow Impact")
    ax4.set_title(f"B. MSE ICS NICE DG59 + SACT Shadow CEA (Net Saving £{imp['annual_net_nhs_cost_saving_gbp_mean']:,.0f}/yr)")
    ax4.grid(True, axis="y", alpha=0.28)

    fig9.tight_layout()
    p_fig9 = FIG_DIR / "fig_q9_56variant_multi_ancestry_atlas_and_mse_ics_cea.png"
    fig9.savefig(p_fig9, dpi=300)
    plt.close(fig9)

    for pf in (p_fig8, p_fig9):
        shutil.copyfile(pf, MS_FIG_DIR / pf.name)
        shutil.copyfile(pf, ART_DIR / pf.name)

    # Export 56-variant curated dataset JSON + paper_ids.txt for Curated Dataset Viewer MCP
    curated_rows = []
    paper_ids_set: set[str] = set()
    for r in atlas["variants"]:
        pm = r["pmid_evidence"]
        for tok in pm.replace("(", " ").replace(")", " ").replace("&", " ").split():
            if tok.startswith("PMID:"):
                paper_ids_set.add(tok)
        g = r["gnomad_v4"]
        curated_rows.append(
            {
                "Gene": r["gene"],
                "Star_Allele": r["star_allele"],
                "Variant": f"{r['variant_id']} ({r['hgvs_c']})",
                "rsID_GRCh38": r["rsid"],
                "Structural_Domain": r["domain"],
                "NHS_Rapid_Kit_Covered": "Yes" if r["nhs_standard_kit_covered"] else "MISSED",
                "Observed_InVitro_Pct_WT": r["observed_invitro_pct_wt"],
                "CPIC_Clinical_Truth": r["cpic_function"],
                "Heron_Fe3d_Pred_Pct_WT": r["predicted_pct_wt_heron_score_sqd"],
                "Modal_DMRG_Pred_Pct_WT": r["predicted_pct_wt_modal_su2_dmrg"],
                "Heron_Triage_Call": "Deficient -> OT-2 Reflex" if r["heron_called_deficient"] else "Normal",
                "AlphaMissense_Score": r["vep_alphamissense_score"],
                "AlphaMissense_Class": r["vep_alphamissense_class"],
                "Kirchhoff_Weight_W": r["transmission_weight_w"],
                "Dist_Cofactor_A": r["min_dist_cofactor_a"],
                "gnomAD_v4_Enriched_Pop": g["enriched_ancestry"],
                "gnomAD_v4_Global_AF": g["global_af"],
                "Source_Evidence": r["pmid_evidence"],
                "verbatim_source_text": f"{r['gene']} {r['star_allele']} {r['variant_id']} ({r['hgvs_c']}, {r['rsid']}): observed human in vitro activity = {r['observed_invitro_pct_wt']}% WT ({r['cpic_function']}; {r['pmid_evidence']}); Ensembl VEP AlphaMissense = {r['vep_alphamissense_score']} ({r['vep_alphamissense_class']}); Heron r2 Explicit-Fe(3d) S-CORE SQD + Kirchhoff predicted = {r['predicted_pct_wt_heron_score_sqd']}% WT.",
            }
        )

    curated_path = ART_DIR / "scratch" / "curated_v23_56variant_cyp2c19_dpyd_atlas.json"
    curated_path.write_text(json.dumps(curated_rows, indent=2) + "\n", encoding="utf-8")
    (V23_DIR / "curated_v23_56variant_cyp2c19_dpyd_atlas.json").write_text(
        json.dumps(curated_rows, indent=2) + "\n", encoding="utf-8"
    )
    pids_path = ART_DIR / "scratch" / "paper_ids.txt"
    pids_path.write_text("\n".join(sorted(paper_ids_set)) + "\n", encoding="utf-8")
    print(f"RENDERED_FIGS_AND_56_ROWS: {p_fig8.name}, {p_fig9.name}, papers={len(paper_ids_set)}")


if __name__ == "__main__":
    main()
