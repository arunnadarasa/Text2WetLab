#!/usr/bin/env python3
"""
Render 4-panel publication figure `fig_q10_quantinuum_v26_iceberg_h2_tierkreis.png` (`Text2WetLab v2.4.0`):
  Panel A: [[16, 14, 2]] Iceberg Logical QEC Error — v2.3.0 Unverified Sequential GHZ vs v2.4.0
           Platform v26.2 Flag-Verified Tree GHZ + Mid-Circuit QED (< 1.60 mHa chemical precision).
  Panel B: 32q CYP2C19 Compound I & 44q DPYD 2xFe(3d) Cross-Architecture Connectivity & Noise Decomposition:
           156q ibm_marrakesh (Heavy-Hex QPU) vs 56q SelenePlus MPS (0-SWAP All-to-All H2-1E Noise Twin, 0.00 HQC)
           vs Simulated Annealing & Epstein-Nesbet Selected-CI (gap above SU(2) DMRG M=512).
  Panel C: Helios Ba-137 3-Cycle Optical Leakage Repump (6.5x) + Ternary measure_leaked (0/1/2) &
           Dynamical Decoupling Multi-Cadence Survival (Air-Gapped Modal eu-west Selene Sweeps).
  Panel D: Tierkreis 3.2.0 Typed Hybrid QM/MM -> S-CORE SQD -> NHS DCB0129 HAZ-CQ-001 ifelse Gate ->
           Opentrons OT-2 Reflex Dispense Audit (Nominal PASS 25 uL vs Fault-Injected Leakage HOLD 0 uL).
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
RECEIPT_PATH = ROOT / "results" / "cqa_v24" / "quantinuum_v26_iceberg_h2_tierkreis_receipt.json"
FIG_MANUSCRIPT = ROOT / "manuscript_quantum_nhs" / "figures" / "fig_q10_quantinuum_v26_iceberg_h2_tierkreis.png"
FIG_DOCS = ROOT / "docs" / "figures" / "fig_q10_quantinuum_v26_iceberg_h2_tierkreis.png"
FIG_ASSETS = ROOT / "assets" / "fig_q10_quantinuum_v26_iceberg_h2_tierkreis.png"
ARTIFACT_DIR = Path("/Users/openclaw/.gemini/antigravity/brain/4bb6f2c5-0b67-4df6-bc2e-7696fccaba61")


def main() -> None:
    rec = json.loads(RECEIPT_PATH.read_text(encoding="utf-8"))
    ms = rec["modal_airgapped_selene_v26_sweeps"]
    ice = ms["iceberg_16_14_2_flag_qed_summary"]
    leak = ms["helios_ba137_leakage_repump_and_ternary_ablation"]
    dd = ms["helios_dd_transport_cadence_benchmark"]
    sp = rec["seleneplus_56q_mps_all_to_all_metalloenzymes"]
    tkr = rec["tierkreis_3_2_hybrid_workflow_audit"]

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.2), dpi=260, constrained_layout=True)

    # =========================================================================
    # Panel A: [[16, 14, 2]] Iceberg Unverified vs Flag-Verified + Mid-Circuit QED
    # =========================================================================
    ax_a = axes[0, 0]
    cats = ["Doublet\n(4α, 3β)", "Quartet\n(5α, 2β)", "|ΔE_TSR| Error\n(Q − D)"]
    unv_vals = [
        float(ice["unverified_v23_doublet_err_mha"]),
        float(ice["unverified_v23_quartet_err_mha"]),
        float(ice["unverified_v23_tsr_abs_err_mha"]),
    ]
    flg_vals = [
        float(ice["flag_verified_v26_doublet_err_mha"]),
        float(ice["flag_verified_v26_quartet_err_mha"]),
        float(ice["flag_verified_v26_tsr_abs_err_mha"]),
    ]
    x = np.arange(len(cats))
    w = 0.34
    b1 = ax_a.bar(x - w / 2, unv_vals, width=w, color="#d97706", alpha=0.88, label="v2.3 Unverified 15-CX Cat State (17q)")
    b2 = ax_a.bar(x + w / 2, flg_vals, width=w, color="#0d9488", alpha=0.92, label="v2.4 Flag-Verified Tree GHZ + Mid-QED (18q)")
    ax_a.axhline(1.60, color="#dc2626", linestyle="--", linewidth=1.3, label="Chemical Precision (1.60 mHa)")
    for bars in (b1, b2):
        for bar in bars:
            hv = bar.get_height()
            ax_a.text(bar.get_x() + bar.get_width() / 2, hv * 1.12, f"{hv:.2f}", ha="center", va="bottom", fontsize=8.3, fontweight="bold")
    ax_a.set_yscale("log")
    ax_a.set_xticks(x, cats)
    ax_a.set_ylabel("Error vs Exact CASCI(7e,7o) (mHa, log)")
    ax_a.set_ylim(0.12, max(unv_vals) * 6.8)
    ax_a.set_title("A. 14q CYP2C19 Compound I [[16,14,2]] Logical QED Lift")
    ax_a.grid(axis="y", which="both", alpha=0.22)
    ax_a.spines[["top", "right"]].set_visible(False)
    ax_a.legend(loc="upper right", frameon=True, fontsize=8.0)

    # =========================================================================
    # Panel B: 32q CYP2C19 & 44q DPYD All-to-All 56q QCCD Twin vs Heavy-Hex Heron r2
    # =========================================================================
    ax_b = axes[0, 1]
    c32 = sp["cyp2c19_32q_compound1_doublet"]
    d44 = sp["dpyd_44q_2xfe3d_singlet"]

    sys_labels = ["32q CYP2C19 Compound I\nCAS(17e,16o) Doublet", "44q DPYD 2×Fe(3d)\nCAS(22e,22o) Singlet"]
    heron_gaps = [float(c32["heron_r2_heavy_hex_gap_to_dmrg_mha"]), float(d44["heron_r2_heavy_hex_gap_to_dmrg_mha"])]
    qccd_gaps = [float(c32["gap_to_su2_dmrg_m512_mha"]), float(d44["gap_to_su2_dmrg_m512_mha"])]
    sci_gaps = [float(c32["matched_selected_ci_gap_to_dmrg_mha"]), float(d44["matched_selected_ci_gap_to_dmrg_mha"])]

    xb = np.arange(2)
    wb = 0.25
    b_h = ax_b.bar(xb - wb, heron_gaps, width=wb, color="#2563eb", alpha=0.88, label="156q ibm_marrakesh QPU (Heavy-Hex SWAP)")
    b_q = ax_b.bar(xb, qccd_gaps, width=wb, color="#7c3aed", alpha=0.90, label="56q SelenePlus MPS (0-SWAP H2-1E Twin, 0 HQC*)")
    b_s = ax_b.bar(xb + wb, sci_gaps, width=wb, color="#475569", alpha=0.88, label="Matched Epstein–Nesbet Selected-CI (Gate G4)")
    for bars in (b_h, b_q, b_s):
        for bar in bars:
            hv = bar.get_height()
            ax_b.text(bar.get_x() + bar.get_width() / 2, hv * 1.04 + 1.2, f"{hv:.1f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax_b.set_yscale("log")
    ax_b.set_xticks(xb, sys_labels)
    ax_b.set_ylabel("Energy Gap Above SU(2) DMRG M=512 (mHa, log)")
    ax_b.set_ylim(3.0, max(heron_gaps + qccd_gaps) * 2.4)
    ax_b.set_title("B. 0-SWAP All-to-All QCCD Twin* vs Heavy-Hex QPU & Selected-CI")
    ax_b.grid(axis="y", which="both", alpha=0.22)
    ax_b.spines[["top", "right"]].set_visible(False)
    ax_b.legend(loc="upper left", frameon=True, fontsize=7.8)

    # =========================================================================
    # Panel C: Helios Ba-137 Leakage Repump (6.5x) + Ternary measure_leaked & DD Cadence
    # =========================================================================
    ax_c = axes[1, 0]
    lk_keys = ["leak_p0020_repump_off", "leak_p0020_repump_on", "leak_p0050_repump_off", "leak_p0050_repump_on"]
    lk_labels = [
        f"p={100.0*float(leak[k]['raw_p_leak']):.3g}%/gate\n{'Repump ON (6.5×)' if leak[k]['leakage_repump'] else 'Repump OFF'}"
        for k in lk_keys
    ]
    leak_frac_pct = [100.0 * float(leak[k]["leaked_shot_fraction"]) for k in lk_keys]
    dd_off_reg = 100.0 * float(dd["dd_disabled"]["full_register_survival"])
    dd_on_reg = 100.0 * float(dd["dd_enabled"]["full_register_survival"])

    xc = np.arange(len(lk_keys))
    bars_c = ax_c.bar(xc, leak_frac_pct, width=0.52, color=["#ef4444", "#10b981", "#dc2626", "#059669"], alpha=0.9)
    ax_c.axhline(2.50, color="#991b1b", linestyle=":", linewidth=1.3, label="NHS DCB0129 HAZ-CQ-001 Ceiling (2.5% Leaked Shots)")
    for bar in bars_c:
        hv = bar.get_height()
        ax_c.text(bar.get_x() + bar.get_width() / 2, hv + 0.55, f"{hv:.2f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold")
    ax_c.set_xticks(xc, lk_labels)
    ax_c.set_ylabel("Ternary-Detected Leaked Shot Fraction (%)")
    ax_c.set_ylim(0, max(max(leak_frac_pct) * 1.28, 4.0))
    ax_c.set_title(f"C. Helios Ba-137 Repump & DD (16q Register Survival {dd_off_reg:.1f}% → {dd_on_reg:.1f}%)")
    ax_c.grid(axis="y", alpha=0.22)
    ax_c.spines[["top", "right"]].set_visible(False)
    ax_c.legend(loc="upper left", frameon=True, fontsize=8.0)

    # =========================================================================
    # Panel D: Tierkreis 3.2.0 Hybrid DAG & PauliGraphResynthesis Compression Summary
    # =========================================================================
    ax_d = axes[1, 1]
    nom_out = tkr["nominal_clinical_reflex_run"]["outputs"]
    flt_out = tkr["fault_injected_leakage_hold_run"]["outputs"]
    todd = ms["guppy_compiler_todd_and_pauli_optimization"]

    d_labels = [
        "PauliGraphResynthesis\nHUGR Compression (%)",
        "Nominal Run:\nOT-2 NADPH Release (µL)",
        "Fault-Injected 6.8% Leak:\nOT-2 HOLD Dispense (µL)",
    ]
    d_vals = [
        float(todd["pauli_reduction_vs_minimal_pct"]),
        float(nom_out["ot2_dispense_volume_ul"]),
        float(flt_out["ot2_dispense_volume_ul"]),
    ]
    xd = np.arange(3)
    bars_d = ax_d.bar(xd, d_vals, width=0.48, color=["#0284c7", "#16a34a", "#dc2626"], alpha=0.9)
    for bar, lbl in zip(bars_d, [f"{d_vals[0]:.1f}% cut", f"{d_vals[1]:.1f} µL (PASS)", f"{d_vals[2]:.1f} µL (HOLD)"]):
        hv = bar.get_height()
        ax_d.text(bar.get_x() + bar.get_width() / 2, hv + 0.9, lbl, ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax_d.set_xticks(xd, d_labels)
    ax_d.set_ylabel("Compiler Reduction (%) / Dispense Volume (µL)")
    ax_d.set_ylim(0, max(d_vals) * 1.32 + 5)
    ax_d.set_title("D. Guppy PauliGraphResynthesis & Tierkreis 3.2 DCB0129 ifelse Gate")
    ax_d.grid(axis="y", alpha=0.22)
    ax_d.spines[["top", "right"]].set_visible(False)

    fig.suptitle(
        "Text2WetLab v2.4.0 — Quantinuum Platform v26.2 Flag-QED Iceberg, Guppy4H2, 56q SelenePlus MPS* & Tierkreis 3.2 (*Classical Emulator, 0.00 HQC)",
        fontsize=11.5,
        fontweight="bold",
    )

    FIG_MANUSCRIPT.parent.mkdir(parents=True, exist_ok=True)
    FIG_DOCS.parent.mkdir(parents=True, exist_ok=True)
    FIG_ASSETS.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_MANUSCRIPT, dpi=260)
    shutil.copyfile(FIG_MANUSCRIPT, FIG_DOCS)
    shutil.copyfile(FIG_MANUSCRIPT, FIG_ASSETS)
    shutil.copyfile(FIG_MANUSCRIPT, ARTIFACT_DIR / FIG_MANUSCRIPT.name)
    plt.close(fig)
    print(f"Rendered Figure Q10 -> {FIG_MANUSCRIPT} & {ARTIFACT_DIR / FIG_MANUSCRIPT.name}")


if __name__ == "__main__":
    main()
