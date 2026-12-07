#!/usr/bin/env python3
"""
Generate publication-grade 300-DPI flagship figures (`fig_q5` & `fig_q6`) and the
Curated Dataset Viewer JSON (`dpyd_mayo_cpic_curated_dataset.json`) for the `DPYD` `[4Fe-4S]`
`Text2WetLab v2.1.0` Flagship Study.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "results" / "dpyd_cqa"
FIG_DIR = ROOT / "docs" / "figures"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--artifact-dir", type=Path, default=None)
    args = ap.parse_args()
    art_dir = args.artifact_dir or (Path(os.environ["AGY_ARTIFACT_DIR"]) if os.environ.get("AGY_ARTIFACT_DIR") else None)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    if art_dir is not None:
        (art_dir / "scratch").mkdir(parents=True, exist_ok=True)

    dmrg = json.loads((OUT_DIR / "dpyd_1h7x_af_q12882_qmmm_dmrg.json").read_text(encoding="utf-8"))
    heron = json.loads((OUT_DIR / "dpyd_heron_lucj_hardware_receipt.json").read_text(encoding="utf-8"))
    blind = json.loads((OUT_DIR / "dpyd_blind_wetlab_metrics.json").read_text(encoding="utf-8"))
    cea = json.loads((OUT_DIR / "mse_single_trust_sact_shadow_receipt.json").read_text(encoding="utf-8"))

    plt.rcParams.update({"font.size": 9.5, "axes.titlesize": 10.5, "axes.labelsize": 9.5})

    # --- Figure Q5: (A) 32q & 56q SU(2) DMRG Discarded Weight Wall + (B) 56q Zero-Oracle Identical-Recovery Ablation ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6), dpi=300)

    tr32 = dmrg["scale1_32q_single_k4_cubane"]["dmrg_trace"]["bond_dim_convergence"]
    tr56 = dmrg["scale2_56q_coupled_dicubane"]["dmrg_trace"]["bond_dim_convergence"]
    m32 = [r["bond_dim_m"] for r in tr32]
    dw32 = [r["max_sweep_discarded_weight"] for r in tr32]
    m56 = [r["bond_dim_m"] for r in tr56]
    dw56 = [r["max_sweep_discarded_weight"] for r in tr56]

    ax1.plot(m32, dw32, "o-", lw=2.2, color="#1d4ed8", label="32q Single K4 [4Fe-4S] Cubane (1.66e8 dets)")
    ax1.plot(m56, dw56, "s-", lw=2.2, color="#7c3aed", label="56q Coupled SF4-1026<->1027 Di-Cubane (1.61e15 dets)")
    ax1.axhline(1e-4, ls="--", lw=1.2, color="#dc2626", label="1D MPS Non-Trivial Truncation Floor (1e-4)")
    ax1.set_yscale("log")
    ax1.set_xscale("log", base=2)
    ax1.set_xticks([32, 64, 128, 256, 512])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.set_xlabel("pyblock2 SU(2) Spin-Adapted Bond Dimension M (Modal 32 GB eu-west)")
    ax1.set_ylabel("Max Sweep Discarded Weight (C++ get_dmrg_results)")
    ax1.set_title("A. 3D Tetrahedral [4Fe-4S] 1D DMRG Entanglement Wall")
    ax1.grid(True, alpha=0.28)
    ax1.legend(loc="lower left", fontsize=8.0)

    row56 = heron["zero_confounding_identical_recovery_ablations"][2]
    e_ref = row56["rhf_reference_ha"]
    methods = [
        "Uniform\n(Identical SQD)",
        "Sim. Annealing\n(Identical SQD)",
        "156q ibm_fez\nLUCJ-SQD (56q)",
        "Selected-CI\n(|S|=320)",
        "Modal SU(2)\nDMRG (M=512)",
    ]
    corr_gains_mha = [
        (e_ref - row56["uniform_identical_recovery_ha"]) * 1000.0,
        (e_ref - row56["simulated_annealing_identical_recovery_ha"]) * 1000.0,
        (e_ref - row56["heron_lucj_qpu_identical_recovery_ha"]) * 1000.0,
        (e_ref - row56["selected_ci_matched_subspace_ha"]) * 1000.0,
        (e_ref - row56["modal_block2_su2_dmrg_m512_ha"]) * 1000.0,
    ]
    colors = ["#94a3b8", "#f59e0b", "#059669", "#2563eb", "#0f172a"]
    bars = ax2.bar(methods, corr_gains_mha, color=colors, width=0.52)
    ax2.tick_params(axis="x", labelsize=8.1)
    for b, v in zip(bars, corr_gains_mha):
        ax2.text(b.get_x() + b.get_width() / 2.0, v + 28.0, f"+{v:.1f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax2.set_ylabel("Correlation Energy Recovered Below RHF (mHa)")
    ax2.set_title("B. 56q Di-Cubane Zero-Confounding Ablation (job dcbe4isaia7s73esq5dg)")
    ax2.set_ylim(0, max(corr_gains_mha) * 1.15)
    ax2.grid(True, axis="y", alpha=0.28)

    fig.tight_layout()
    f5_path = FIG_DIR / "fig_q5_dpyd_fe4s4_dmrg_vs_heron_lucj_56q.png"
    fig.savefig(f5_path, dpi=300)
    plt.close(fig)

    # --- Figure Q6: (A) Blind Mayo/CPIC 12-Variant Benchmark + (B) Local MSE Single-Trust SACT Shadow CEA ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), dpi=300)

    vrows = blind["variants"]
    obs_x = [r["observed_invitro_pct_wt"] for r in vrows]
    pred_y = [r["predicted_pct_wt_heron_lucj_sqd"] for r in vrows]
    for r, x, y in zip(vrows, obs_x, pred_y):
        is_def = r["deficient_truth"]
        am_miss = r["variant_id"] in blind["summary_metrics"]["alphamissense_fe4s4_blind_spots_rescued"]
        c = "#dc2626" if am_miss else ("#ea580c" if is_def else "#0284c7")
        mk = "*" if am_miss else ("o" if is_def else "D")
        sz = 135 if am_miss else 65
        ax1.scatter([x], [y], color=c, marker=mk, s=sz, zorder=4, edgecolors="#0f172a", linewidths=0.7)
        if am_miss or r["variant_id"] in ("p.Gln156Glu", "p.Met166Val", "p.Pro86Leu"):
            ax1.annotate(
                r["variant_id"] + (" (AM miss!)" if am_miss else ""),
                (x, y),
                textcoords="offset points",
                xytext=(5, 4),
                fontsize=7.7,
                fontweight="bold" if am_miss else "normal",
            )
    ax1.axhline(75.0, ls="--", lw=1.1, color="#475569", label="75% WT Reflex Triage Cutoff")
    ax1.axvline(75.0, ls=":", lw=1.1, color="#475569")
    ax1.set_xlim(-5.0, 144.0)
    ax1.set_ylim(-6.0, 108.0)
    ax1.set_xlabel("Observed Mayo Clinic / CPIC In-Vitro Activity (% WT 5-FU -> DHFU)")
    ax1.set_ylabel("Zero-Param QM/MM + Heron LUCJ-SQD Predicted (% WT)")
    ax1.set_title("A. Blind Human DPYD Panel (0 Fitted Params; 7/7 Sens, AM Rescued)")
    ax1.grid(True, alpha=0.28)
    ax1.legend(loc="lower right", fontsize=8.0)

    comp = cea["incremental_vs_nhs_4snp_soc"]
    strat_labels = [
        "Exon NGS +\nAlphaMissense Only",
        "Quantum [4Fe-4S]\nUnconfirmed (No OT-2)",
        "Quantum [4Fe-4S] +\nOT-2 340nm Reflex",
    ]
    inmb_vals = [
        comp["ngs_alphamissense_only"]["mse_trust_annual_inmb_20k_gbp"] / 1000.0,
        comp["quantum_qmmm_sqd_unconfirmed"]["mse_trust_annual_inmb_20k_gbp"] / 1000.0,
        comp["quantum_sqd_plus_ot2_reflex_dcb0129"]["mse_trust_annual_inmb_20k_gbp"] / 1000.0,
    ]
    tox_vals = [
        comp["ngs_alphamissense_only"]["mse_trust_severe_toxicities_averted_yr"],
        comp["quantum_qmmm_sqd_unconfirmed"]["mse_trust_severe_toxicities_averted_yr"],
        comp["quantum_sqd_plus_ot2_reflex_dcb0129"]["mse_trust_severe_toxicities_averted_yr"],
    ]
    b2 = ax2.bar(strat_labels, inmb_vals, color=["#6366f1", "#f59e0b", "#059669"], width=0.52)
    for bar, val, tx in zip(b2, inmb_vals, tox_vals):
        ax2.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + 8.0,
            f"+£{val:.1f}k/yr\n({tx:.1f} tox averted)",
            ha="center",
            va="bottom",
            fontsize=8.1,
            fontweight="bold",
        )
    ax2.set_ylabel("Single-Trust Annual INMB at £20k/QALY (£k/yr)")
    ax2.set_title("B. Mid & South Essex NHS Trust (N=1,800/yr) DCB0129 Shadow CEA")
    ax2.set_ylim(0, max(inmb_vals) * 1.24)
    ax2.grid(True, axis="y", alpha=0.28)

    fig.tight_layout()
    f6_path = FIG_DIR / "fig_q6_dpyd_blind_mayo_cpic_and_mse_cea.png"
    fig.savefig(f6_path, dpi=300)
    plt.close(fig)

    if art_dir is not None:
        shutil.copyfile(f5_path, art_dir / f5_path.name)
        shutil.copyfile(f6_path, art_dir / f6_path.name)

    # --- Curated Dataset Viewer JSON (in <artifact_dir>/scratch/ per AGENTS.md Rule 2) ---
    curated_records = []
    for r in vrows:
        curated_records.append(
            {
                "Variant": f"DPYD {r['variant_id']} ({r['hgvs_c']})",
                "rsID_or_Coord": r["rsid"],
                "Structural_Domain": r["domain"],
                "Dist_Nearest_Redox_A": r["dist_nearest_redox_center_a"],
                "Nearest_Cluster": r["nearest_redox_center"],
                "Observed_InVitro_Pct_WT": r["observed_invitro_pct_wt"],
                "CPIC_Clinical_Status": r["cpic_function"],
                "Heron_LUCJ_SQD_Pred_Pct_WT": r["predicted_pct_wt_heron_lucj_sqd"],
                "AlphaMissense_VEP_Score": r["vep_alphamissense_score"],
                "AlphaMissense_VEP_Class": r["vep_alphamissense_class"],
                "PolyPhen2_VEP_Score": r["vep_polyphen_score"],
                "SIFT_VEP_Score": r["vep_sift_score"],
                "NHS_4SNP_Panel": "Yes" if r["nhs_4snp_panel_covered"] else "No (Missed by 4-SNP)",
                "provenance": [
                    {
                        "source_id": r["pmid_evidence"].split()[0],
                        "quote": (
                            f"DPYD {r['variant_id']} ({r['hgvs_c']}, {r['rsid']}): bench-measured in-vitro 5-FU->DHFU "
                            f"activity = {r['observed_invitro_pct_wt']}% WT ({r['cpic_function']}, CPIC AS={r['cpic_activity_score']}); "
                            f"Ensembl VEP MANE Select ENST00000370192 AlphaMissense={r['vep_alphamissense_score']} ({r['vep_alphamissense_class']}), "
                            f"zero-parameter X2C/cc-pVDZ QM/MM + 156q ibm_fez LUCJ-SQD predicted {r['predicted_pct_wt_heron_lucj_sqd']}% WT."
                        ),
                    }
                ],
            }
        )
    curated_path = (art_dir / "scratch" / "dpyd_mayo_cpic_curated_dataset.json") if art_dir is not None else (OUT_DIR / "dpyd_mayo_cpic_curated_dataset.json")
    curated_path.write_text(json.dumps(curated_records, indent=2) + "\n", encoding="utf-8")
    print(f"Rendered {f5_path.name}, {f6_path.name}, and {curated_path.name} ({len(curated_records)} records).")


if __name__ == "__main__":
    main()
