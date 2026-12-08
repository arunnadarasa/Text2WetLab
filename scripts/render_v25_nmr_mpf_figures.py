#!/usr/bin/env python3
"""
Render 300-DPI Publication Figures `Q11` and `Q12` for `Text2WetLab v2.5.0`:
  - `fig_q11_clinical_nmr_mpf_entanglement_wall_and_heron.png`:
      Panel A: 60 MHz (1.41 T) Strong-Coupling Roof-Effect Collapse vs 600 MHz (14.1 T) & Quantum MPF Basis
      Panel B: 48q PDB 1AO6 Sudlow Site IIA 1D TEBD/MPS Entanglement Wall S_vN(t) & OBP Pauli Proliferation
      Panel C: Live 156q ibm_marrakesh 9-PUB MPF + 0.00 HQC Quantinuum 18q Flag-QED & 56q 0-SWAP SelenePlus*
      Panel D: Blind 24-Mixture 60 MHz Clinical Biofluid Deconvolution (FBAL Cardiotoxicity & GSH:GSSG Redox)
  - `fig_q12_ot2_mujoco_nmr_tierkreis_and_mse_hta.png`:
      Panel A: Headless 3D MuJoCo Gantry Kinematics (Harbor Tasks #21 & #22: 254 Frames, 0 Collisions)
      Panel B: Tierkreis 3.2.0 NHS DCB0129 Graph.ifelse Commit-Gate (TSP-d4 Linewidth <= 1.50 Hz & pH 7.40 Lock)
      Panel C: Single-Trust MSE (ODS: QH8) Shadow HTA: £48k 60 MHz + OT-2 (<45m) vs 96h LC-MS/MS & £1.2M 600 MHz
      Panel D: ISPOR 5-Year Undiscounted Cash BIA at MSE (Honest Year-1 CapEx Outflow -> Break-Even -> 5-Yr Net Cash)
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
V25 = ROOT / "results" / "cqa_v25"
ART_ENV = os.environ.get("ANTIGRAVITY_ARTIFACT_DIR", "")
ART_DIR = Path(ART_ENV) if ART_ENV else None


def _copy_all_targets(src: Path) -> None:
    for dest_dir in [
        ROOT / "manuscript_quantum_nhs" / "figures",
        ROOT / "docs" / "figures",
        ROOT / "assets",
    ]:
        dest_dir.mkdir(parents=True, exist_ok=True)
        dst = dest_dir / src.name
        if dst.resolve() != src.resolve():
            shutil.copy2(src, dst)
    if ART_DIR and ART_DIR.exists():
        shutil.copy2(src, ART_DIR / src.name)


def render_fig_q11(md: dict, hw: dict) -> Path:
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5})
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 9.6), dpi=250)
    fig.suptitle(
        "Text2WetLab v2.5.0 — Toward Clinical NMR Quantum Advantage:\n60 MHz Strong-Coupling MPF, 48q PDB 1AO6 Entanglement Wall & Live Hardware (*Classical Emulator, 0.00 HQC)",
        fontsize=10.8,
        fontweight="bold",
        y=0.988,
    )

    # Panel A: 60 MHz Exact Quantum vs Classical First-Order Lorentzian & 600 MHz Reference
    ax = axes[0, 0]
    fe = md["field_sweep_and_mpf_basis"]["field_sweep_explorer"]
    ppm = np.array(fe["ppm_grid"], dtype=float)
    q60 = np.array(fe["fields_mhz"]["60.0"]["quantum_exact_composite"], dtype=float)
    c60 = np.array(fe["fields_mhz"]["60.0"]["classical_first_order_composite"], dtype=float)
    q600 = np.array(fe["fields_mhz"]["600.0"]["quantum_exact_composite"], dtype=float)
    q60_n = q60 / max(np.max(q60), 1e-9)
    c60_n = c60 / max(np.max(q60), 1e-9)
    q600_n = (q600 / max(np.max(q600), 1e-9)) * 0.55 + 1.12

    ax.plot(ppm, q60_n, color="#0d9488", lw=2.0, label="60 MHz Exact Quantum / MPF (Strong Coupling)")
    ax.plot(ppm, c60_n, color="#d97706", lw=1.6, ls="--", label=f"60 MHz First-Order Lorentzian (L2 err = {fe['fields_mhz']['60.0']['composite_first_order_rel_l2_error']*100:.1f}%)")
    ax.plot(ppm, q600_n, color="#1d4ed8", lw=1.4, alpha=0.88, label="600 MHz Superconducting Reference (Offset +1.1)")
    ax.invert_xaxis()
    ax.set_ylim(-0.06, 2.08)
    ax.set_xlabel("1H Chemical Shift δ (ppm vs TSP-d4 at pH 7.40)")
    ax.set_ylabel("Normalized Absorption Intensity (a.u.)")
    ax.set_title("A. 60 MHz (1.41 T) ABX/GSH Roof-Effect Congestion vs 600 MHz", fontweight="bold")
    ax.legend(loc="upper left", fontsize=8.0, framealpha=0.93)
    ax.grid(True, alpha=0.22)

    # Panel B: 48q PDB 1AO6 Sudlow Site IIA MPS Half-Chain Entanglement S_vN(t) & OBP Pauli Wall
    ax = axes[0, 1]
    mps48 = md["tebd_mps_entanglement_wall_20q_and_48q"]["rung3_48q_1ao6_sudlow_mps_entanglement_wall"]
    t48_ms = np.array(mps48["t_sec"], dtype=float) * 1000.0
    colors_chi = {"chi_8": "#ef4444", "chi_16": "#f59e0b", "chi_32": "#3b82f6", "chi_64": "#7c3aed"}
    for ck, col in colors_chi.items():
        sw = mps48["mps_sweeps"][ck]
        ax.plot(
            t48_ms,
            sw["half_chain_entropy_nats"],
            marker="o",
            ms=4.0,
            lw=1.9,
            color=col,
            label=f"48q 1AO6 1D MPS χ={sw['chi_max']} (disc={sw['cumulative_discarded_weight']:.2e})",
        )
    obp48 = md["obp_pauli_backpropagation_wall"]["obp_sweeps"]["Rung3_48q_1AO6_SudlowIIA"]
    obp_note = f"OBP (budget=2,048 Paulis): k=1->{obp48[0]['backpropagated_pauli_terms']} terms, k=4->{obp48[-1]['backpropagated_pauli_terms']} terms (rem slices={obp48[-1]['uncontracted_remaining_slices']})"
    ax.text(
        0.03,
        0.06,
        obp_note,
        transform=ax.transAxes,
        fontsize=7.9,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#f1f5f9", "edgecolor": "#94a3b8"},
    )
    ax.set_ylim(0.0, max(mps48["mps_sweeps"]["chi_64"]["half_chain_entropy_nats"]) * 1.42 + 0.15)
    ax.set_xlabel("Real-Time Spin-Bath Evolution Time t (ms)")
    ax.set_ylabel("Half-Chain Entanglement Entropy S_vN(t) (nats)")
    ax.set_title("B. 48q HSA (PDB 1AO6) 3D Dipolar Bath: 1D MPS & OBP Entanglement Wall", fontweight="bold")
    ax.legend(loc="upper left", fontsize=8.0, framealpha=0.93)
    ax.grid(True, alpha=0.22)

    # Panel C: Live 156q ibm_marrakesh + 0.00 HQC Quantinuum 18q Flag-QED & 56q 0-SWAP SelenePlus*
    ax = axes[1, 0]
    ibm = hw["ibm_heron_r2_live_9pub_mpf_campaign"]
    r1 = ibm["rungs"]["Rung1_14q_Fluoropyrimidine_FBAL_DHFU_5FU"]
    r2 = ibm["rungs"]["Rung2_20q_GSSG_Disulfide_Cross_Transfer"]
    r3 = ibm["rungs"]["Rung3_48q_PDB_1AO6_SudlowIIA_Albumin_STD_NMR"]
    qnx = hw["quantinuum_v26_zero_hqc_executions"]
    hel18 = qnx["helios_1e_lite_18q_flag_verified_iceberg_nmr"]
    sp48 = qnx["seleneplus_56q_mps_0swap_48q_1ao6_std_nmr"]

    cats = [
        "14q FBAL/5-FU\nSector Retention (%)",
        "20q GSSG Disulfide\nSTD Contrast (%)",
        "48q 1AO6 Albumin\nSector Retention (%)",
    ]
    x = np.arange(len(cats))
    w = 0.24

    v_heron = [
        r1["per_trotter_step"][0]["heron_identical_sector"]["in_sector_retention"] * 100.0,
        r2["mpf_reconstructed_contrast"] * 100.0,
        r3["per_trotter_step"][0]["heron_identical_sector"]["in_sector_retention"] * 100.0,
    ]
    v_qnx = [
        hel18["identical_sector_metrics"]["in_sector_retention"] * 100.0,
        r2["exact_reference"]["exact_continuous_contrast"] * 100.0,
        sp48["identical_sector_metrics"]["in_sector_retention"] * 100.0,
    ]
    v_unif = [
        r1["per_trotter_step"][0]["uniform_identical_sector"]["in_sector_retention"] * 100.0,
        abs(r2["uniform_control_mpf_contrast"]) * 100.0,
        r3["per_trotter_step"][0]["uniform_identical_sector"]["in_sector_retention"] * 100.0,
    ]

    b1 = ax.bar(x - w, v_heron, width=w, color="#2563eb", label=f"Live 156q {ibm['backend_name']} (Heavy-Hex)")
    b2 = ax.bar(x, v_qnx, width=w, color="#7c3aed", label="18q Flag-QED* / Exact 20q / 56q 0-SWAP MPS*")
    b3 = ax.bar(x + w, v_unif, width=w, color="#94a3b8", label="Uniform Random Sector Floor")
    for bars in (b1, b2, b3):
        for b in bars:
            h_val = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2.0, h_val + 1.5, f"{h_val:.1f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylim(0.0, max(max(v_heron), max(v_qnx)) * 1.30 + 8.0)
    ax.set_ylabel("Mz Sector Retention / STD Transfer (%)")
    ax.set_title("C. Live 156q Heron r2 & 0.00 HQC Quantinuum v26.2* Spin-Transfer", fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.93)
    ax.grid(True, axis="y", alpha=0.22)

    # Panel D: Blind 24-Mixture 60 MHz Clinical Biofluid Deconvolution
    ax = axes[1, 1]
    dec = md["blind_24mixture_clinical_deconvolution_60mhz"]
    q_m = dec["clinical_risk_classification"]["quantum_mpf_spin_dynamics_nnls"]
    f_m = dec["clinical_risk_classification"]["classical_first_order_lorentzian_nnls"]
    rmse_q = dec["concentration_rmse_mM"]["quantum_mpf_spin_dynamics_nnls"] * 100.0
    rmse_f = dec["concentration_rmse_mM"]["classical_first_order_lorentzian_nnls"] * 100.0

    m_labels = ["Conc. RMSE\n(×0.01 mM, ↓)", "Sensitivity\n(%, ↑)", "Specificity\n(%, ↑)", "ROC-AUC\n(×100, ↑)", "1 - Brier\n(×100, ↑)"]
    xm = np.arange(len(m_labels))
    wm = 0.34
    fo_vals = [rmse_f, f_m["sensitivity"] * 100.0, f_m["specificity"] * 100.0, f_m["roc_auc"] * 100.0, (1.0 - f_m["brier_score"]) * 100.0]
    qm_vals = [rmse_q, q_m["sensitivity"] * 100.0, q_m["specificity"] * 100.0, q_m["roc_auc"] * 100.0, (1.0 - q_m["brier_score"]) * 100.0]

    bf = ax.bar(xm - wm / 2, fo_vals, width=wm, color="#d97706", label="Classical First-Order Lorentzian NNLS")
    bq = ax.bar(xm + wm / 2, qm_vals, width=wm, color="#0d9488", label=f"Quantum MPF Spin-Dynamics NNLS ({dec['concentration_rmse_mM']['rmse_reduction_factor']}× lower RMSE)")
    for bars in (bf, bq):
        for b in bars:
            hv = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2.0, hv + 1.4, f"{hv:.1f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax.set_xticks(xm)
    ax.set_xticklabels(m_labels)
    ax.set_ylim(0.0, 126.0)
    ax.set_ylabel("Score / Scaled Metric")
    ax.set_title("D. Blind 24-Mixture 60 MHz Clinical Deconvolution (0 Fitted Params)", fontweight="bold")
    ax.legend(loc="upper left", fontsize=8.0, framealpha=0.93)
    ax.grid(True, axis="y", alpha=0.22)

    for a in axes.flat:
        a.spines["top"].set_visible(False)
        a.spines["right"].set_visible(False)

    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.945])
    out = ROOT / "manuscript_quantum_nhs" / "figures" / "fig_q11_clinical_nmr_mpf_entanglement_wall_and_heron.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=250)
    plt.close(fig)
    _copy_all_targets(out)
    return out


def render_fig_q12(hw: dict) -> Path:
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5})
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 9.4), dpi=250)
    fig.suptitle(
        "Text2WetLab v2.5.0 — Headless 3D MuJoCo OT-2 NMR Prep (22 Harbor Tasks),\nTierkreis 3.2 DCB0129 Gate & Mid and South Essex (ODS: QH8) Shadow HTA/BIA",
        fontsize=10.8,
        fontweight="bold",
        y=0.988,
    )

    # Panel A: Embedded 3D MuJoCo contact sheet for benchtop-nmr-5fu-fbal-plasma-prep
    ax = axes[0, 0]
    frames_png = ROOT / "assets" / "examples3d" / "benchtop-nmr-5fu-fbal-plasma-prep_frames.png"
    if frames_png.exists():
        img = mpimg.imread(frames_png)
        ax.imshow(img)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title("A. 3D MuJoCo OT-2 3:1 D2O/TSP-d4/TFA NMR Prep (254 Frames, 0 Collisions)", fontweight="bold")

    # Panel B: Tierkreis 3.2.0 NHS DCB0129 TSP-d4 Linewidth & pH Commit-Gate
    ax = axes[0, 1]
    tk = hw["tierkreis_3_2_nmr_dcb0129_workflow_audit"]
    runs = [
        ("Nominal Toxic\nFBAL=0.48 mM", tk["nominal_cardiotoxic_fbal_run"]["outputs"]["ot2_flowcell_inject_volume_ul"], "#dc2626", "URGENT SACT\nALERT (200 µL)"),
        ("Nominal Safe\nFBAL=0.14 mM", tk["nominal_safe_5fu_run"]["outputs"]["ot2_flowcell_inject_volume_ul"], "#16a34a", "STANDARD TDM\nPASS (200 µL)"),
        ("Shim Drift Fault\nFWHM=2.35 Hz", tk["fault_shim_broadening_hold_run"]["outputs"]["ot2_flowcell_inject_volume_ul"], "#64748b", "HOLD -> LC-MS\n(0.0 µL)"),
        ("pH Drift Fault\npH=7.19", tk["fault_ph_buffer_drift_hold_run"]["outputs"]["ot2_flowcell_inject_volume_ul"], "#475569", "HOLD -> LC-MS\n(0.0 µL)"),
    ]
    xb = np.arange(len(runs))
    vols = [float(r[1]) for r in runs]
    cols = [r[2] for r in runs]
    bars = ax.bar(xb, vols, width=0.52, color=cols)
    for b, r in zip(bars, runs):
        hv = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2.0, hv + 6.0, r[3], ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax.set_xticks(xb)
    ax.set_xticklabels([r[0] for r in runs])
    ax.set_ylim(0.0, 265.0)
    ax.set_ylabel("OT-2 Flow-Cell Injection Volume (µL)")
    ax.set_title("B. Tierkreis 3.2.0 Graph.ifelse NHS DCB0129 Commit-Gate (HAZ-CQ-007/008)", fontweight="bold")
    ax.grid(True, axis="y", alpha=0.22)

    # Panel C: Single-Trust MSE (ODS: QH8) Modality Cost & Annual INMB (@ £20k/QALY) Comparison
    ax = axes[1, 0]
    hta = hw["mse_single_trust_benchtop_60mhz_nmr_hta_bia"]
    arms = hta["arms"]
    arm_names = ["60 MHz Classical\nFirst-Order", "60 MHz Quantum\nMPF + OT-2", "600 MHz Cryo\n(£1.20M CapEx)"]
    inmb_vals = [
        arms["benchtop_60mhz_classical_first_order"]["annual_trust_inmb_20k_gbp"] / 1000.0,
        arms["benchtop_60mhz_quantum_mpf_ot2_dcb0129"]["annual_trust_inmb_20k_gbp"] / 1000.0,
        arms["hospital_600mhz_superconducting_cryo_nmr"]["annual_trust_inmb_20k_gbp"] / 1000.0,
    ]
    c_arms = ["#d97706", "#0d9488", "#dc2626"]
    xc = np.arange(len(arm_names))
    bc = ax.bar(xc, inmb_vals, width=0.50, color=c_arms)
    ax.axhline(0.0, color="#1e293b", lw=1.0)
    for b, val in zip(bc, inmb_vals):
        y_txt = val + 8.0 if val >= 0 else val - 18.0
        ax.text(b.get_x() + b.get_width() / 2.0, y_txt, f"{val:+.1f}k £/yr", ha="center", va="bottom", fontsize=8.3, fontweight="bold")
    ax.set_xticks(xc)
    ax.set_xticklabels(arm_names)
    ymin = min(inmb_vals) * 1.28 - 20.0
    ymax = max(inmb_vals) * 1.35 + 25.0
    ax.set_ylim(ymin, ymax)
    ax.set_ylabel("Annual Single-Trust INMB vs 96h LC-MS (£k/yr @ £20k)")
    ax.set_title("C. Mid & South Essex (ODS: QH8, N=1,600/yr) Shadow Cost-Effectiveness", fontweight="bold")
    ax.grid(True, axis="y", alpha=0.22)

    # Panel D: ISPOR 5-Year Undiscounted Cash BIA Schedule at MSE (ODS: QH8)
    ax = axes[1, 1]
    bia = hta["ispor_5yr_undiscounted_cash_bia_qh8"]["annual_schedule"]
    yrs = [f"Year {r['year']}\n({int(r['adoption_share']*100)}%)" for r in bia]
    ann_cash = [r["annual_net_cash_flow_gbp"] / 1000.0 for r in bia]
    cum_cash = [r["cumulative_net_cash_flow_gbp"] / 1000.0 for r in bia]
    xd = np.arange(len(yrs))
    bar_cols = ["#ef4444" if v < 0 else "#10b981" for v in ann_cash]
    ax.bar(xd, ann_cash, width=0.46, color=bar_cols, label="Annual Net Cash Flow (£k)")
    ax.plot(xd, cum_cash, color="#1d4ed8", marker="o", lw=2.2, label="Cumulative 5-Yr Net Cash (£k)")
    ax.axhline(0.0, color="#1e293b", lw=1.0, ls="--")
    for i, cv in enumerate(cum_cash):
        if cv < 0:
            y_lbl = cv - 46.0
        elif i == 1:
            y_lbl = max(cv, ann_cash[i]) + 18.0
        else:
            y_lbl = cv + 18.0
        ax.text(i, y_lbl, f"{cv:+.1f}k", ha="center", va="bottom", fontsize=8.0, color="#1e3a8a", fontweight="bold")
    ax.set_xticks(xd)
    ax.set_xticklabels(yrs)
    ax.set_ylim(-105.0, max(cum_cash) * 1.25 + 25.0)
    ax.set_ylabel("Undiscounted NHS Cash Impact (£k)")
    ax.set_title("D. ISPOR 5-Year Cash BIA (Honest Yr-1 CapEx Outflow -> Break-Even)", fontweight="bold")
    ax.legend(loc="upper left", fontsize=8.0, framealpha=0.93)
    ax.grid(True, axis="y", alpha=0.22)

    for a in (axes[0, 1], axes[1, 0], axes[1, 1]):
        a.spines["top"].set_visible(False)
        a.spines["right"].set_visible(False)

    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.945])
    out = ROOT / "manuscript_quantum_nhs" / "figures" / "fig_q12_ot2_mujoco_nmr_tierkreis_and_mse_hta.png"
    fig.savefig(out, dpi=250)
    plt.close(fig)
    _copy_all_targets(out)
    return out


def main() -> None:
    md = json.loads((V25 / "modal_nmr_spoilers_and_deconvolution_receipt.json").read_text(encoding="utf-8"))
    hw = json.loads((V25 / "nmr_mpf_hardware_and_tierkreis_receipt.json").read_text(encoding="utf-8"))
    f11 = render_fig_q11(md, hw)
    f12 = render_fig_q12(hw)
    print(f"[+] Rendered {f11.name} ({f11.stat().st_size/1024:.1f} KB) and {f12.name} ({f12.stat().st_size/1024:.1f} KB)")


if __name__ == "__main__":
    main()
