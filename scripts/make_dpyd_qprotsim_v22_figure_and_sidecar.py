#!/usr/bin/env python3
"""
Render Figure Q7 (`fig_q7_qprotsim_60q_vs_kirchhoff_allosteric_ablation.png`) and update the
Curated Dataset Viewer JSON (`dpyd_mayo_cpic_curated_dataset.json`) with the 4-way `60-qubit`
`QProtSim` (`arXiv:2608.05491`) vs. Classical Kirchhoff & Potts `MCMC` Allosteric Ablation (`Text2WetLab v2.2.0`).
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

    rec = json.loads((OUT_DIR / "dpyd_60q_qprotsim_allosteric_receipt.json").read_text(encoding="utf-8"))
    blind = json.loads((OUT_DIR / "dpyd_blind_wetlab_metrics.json").read_text(encoding="utf-8"))
    arms = rec["four_way_ablation_arms"]
    hw = rec["ibm_heron_60q_physical_execution"]

    plt.rcParams.update({"font.size": 9.3, "axes.titlesize": 10.4, "axes.labelsize": 9.3})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8), dpi=300)

    # Panel A: Specificity, Sensitivity & ROC-AUC across the 4-way allosteric ablation vs v2.1 Isotropic 1/r
    arm_keys = [
        ("v21_isotropic_1_over_r_baseline", "v2.1 Isotropic\n1/r QM/MM"),
        ("arm1_classical_kirchhoff_1031node", "Arm 1: Classical\nKirchhoff (63ms)"),
        ("arm2_classical_potts_mcmc_60node", "Arm 2: Classical\nPotts MCMC"),
        ("arm3b_qprotsim_60q_gamma095_physical_heron", "Arm 3: 60q QProtSim\n(0.95^l, Heron r2)"),
        ("arm4b_coherent_60q_gamma100_physical_heron", "Arm 4: 60q Coherent\n(1.0, Heron r2)"),
    ]
    x = np.arange(len(arm_keys))
    w = 0.25
    sens_v = [arms[k]["sensitivity"] * 100.0 for k, _ in arm_keys]
    spec_v = [arms[k]["specificity"] * 100.0 for k, _ in arm_keys]
    auc_v = [arms[k]["roc_auc"] * 100.0 for k, _ in arm_keys]

    ax1.bar(x - w, sens_v, width=w, color="#059669", label="Sensitivity (%)")
    b_sp = ax1.bar(x, spec_v, width=w, color="#2563eb", label="Specificity (%)")
    ax1.bar(x + w, auc_v, width=w, color="#7c3aed", label="ROC-AUC (×100)")
    for bar, sv in zip(b_sp, spec_v):
        ax1.text(bar.get_x() + bar.get_width() / 2.0, sv + 1.8, f"{sv:.0f}%", ha="center", va="bottom", fontsize=7.9, fontweight="bold")

    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl in arm_keys], fontsize=8.0)
    ax1.set_ylim(0, 116)
    ax1.set_ylabel("Blind 12-Variant Mayo/CPIC Performance (%)")
    ax1.set_title(f"A. 4-Way Zero-Param Allosteric Ablation (job {hw['job_id']})")
    ax1.grid(True, axis="y", alpha=0.28)
    ax1.legend(loc="lower right", fontsize=7.9)

    # Panel B: Per-Variant Predicted % WT on Physical 156q Heron r2 60q QProtSim + 56q LUCJ-SQD vs Kirchhoff
    qps_rows = arms["arm3b_qprotsim_60q_gamma095_physical_heron"]["per_variant"]
    kir_rows = {r["variant_id"]: r for r in arms["arm1_classical_kirchhoff_1031node"]["per_variant"]}

    for r in qps_rows:
        vid = r["variant_id"]
        ox = r["observed_invitro_pct_wt"]
        py_q = r["predicted_pct_wt"]
        py_k = kir_rows[vid]["predicted_pct_wt"]
        is_def = r["deficient_truth"]
        c = "#dc2626" if vid in ("p.Tyr186Cys", "p.Asp949Val") else ("#ea580c" if is_def else "#0284c7")
        mk = "*" if vid in ("p.Tyr186Cys", "p.Asp949Val") else ("o" if is_def else "D")
        ax2.scatter([ox], [py_q], color=c, marker=mk, s=125 if mk == "*" else 62, zorder=4, edgecolors="#0f172a", linewidths=0.7)
        ax2.plot([ox, ox], [py_q, py_k], ls=":", lw=0.9, color="#64748b", alpha=0.75)
        if vid in ("p.Tyr186Cys", "p.Asp949Val", "p.Arg21Gln", "p.Cys29Arg", "p.Gln156Glu"):
            offs = (-46, -13) if vid == "p.Arg21Gln" else ((5, -11) if vid == "p.Cys29Arg" else (5, 3))
            ax2.annotate(vid, (ox, py_q), textcoords="offset points", xytext=offs, fontsize=7.6, fontweight="bold")

    ax2.axhline(75.0, ls="--", lw=1.1, color="#475569", label="75% WT OT-2 Reflex Triage Cutoff")
    ax2.axvline(75.0, ls=":", lw=1.1, color="#475569")
    ax2.set_xlim(-5, 142)
    ax2.set_ylim(-6, 108)
    ax2.set_xlabel("Observed Mayo Clinic / CPIC In-Vitro Activity (% WT 5-FU -> DHFU)")
    ax2.set_ylabel(f"60q QProtSim ({hw['backend_name']}) × 56q LUCJ-SQD (% WT)")
    ax2.set_title("B. Multi-Scale Quantum vs Kirchhoff (Arg21Gln & Cys29Arg Rescued)")
    ax2.grid(True, alpha=0.28)
    ax2.legend(loc="lower right", fontsize=7.9)

    fig.tight_layout()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    f7 = FIG_DIR / "fig_q7_qprotsim_60q_vs_kirchhoff_allosteric_ablation.png"
    fig.savefig(f7, dpi=300)
    plt.close(fig)

    if art_dir is not None:
        (art_dir / "scratch").mkdir(parents=True, exist_ok=True)
        shutil.copyfile(f7, art_dir / f7.name)

    # Update Curated Dataset Viewer JSON with allosteric columns
    qps_map = {r["variant_id"]: r for r in qps_rows}
    coh_map = {r["variant_id"]: r for r in arms["arm4b_coherent_60q_gamma100_physical_heron"]["per_variant"]}
    curated = []
    for r in blind["variants"]:
        vid = r["variant_id"]
        qr = qps_map[vid]
        kr = kir_rows[vid]
        cr = coh_map[vid]
        curated.append(
            {
                "Variant": f"DPYD {vid} ({r['hgvs_c']})",
                "rsID_or_Coord": r["rsid"],
                "Observed_InVitro_Pct_WT": r["observed_invitro_pct_wt"],
                "CPIC_Status": r["cpic_function"],
                "v21_Isotropic_Pred_Pct_WT": r["predicted_pct_wt_heron_lucj_sqd"],
                "Kirchhoff_1031_Pred_Pct_WT": kr["predicted_pct_wt"],
                "Heron_60q_QProtSim_Pred_Pct_WT": qr["predicted_pct_wt"],
                "Heron_60q_Coherent_Pred_Pct_WT": cr["predicted_pct_wt"],
                "SASA_Exposure_Alpha": qr["alpha_exposure"],
                "AlphaMissense_VEP": f"{r['vep_alphamissense_score']} ({r['vep_alphamissense_class']})",
                "PolyPhen2_VEP": r["vep_polyphen_score"],
                "provenance": [
                    {
                        "source_id": r["pmid_evidence"].split()[0],
                        "quote": (
                            f"DPYD {vid} ({r['rsid']}): observed in-vitro 5-FU->DHFU = {r['observed_invitro_pct_wt']}% WT "
                            f"({r['cpic_function']}); SASA exposure alpha={qr['alpha_exposure']}; "
                            f"Classical 1,031-node Kirchhoff + 56q LUCJ-SQD = {kr['predicted_pct_wt']}% WT; "
                            f"Physical 156q {hw['backend_name']} 60q QProtSim (job {hw['job_id']}) + 56q LUCJ-SQD = {qr['predicted_pct_wt']}% WT."
                        ),
                    }
                ],
            }
        )
    c_path = (art_dir / "scratch" / "dpyd_mayo_cpic_curated_dataset.json") if art_dir is not None else (OUT_DIR / "dpyd_mayo_cpic_curated_dataset.json")
    c_path.write_text(json.dumps(curated, indent=2) + "\n", encoding="utf-8")
    print(f"Rendered {f7.name} and updated {c_path.name} ({len(curated)} records).")


if __name__ == "__main__":
    main()
