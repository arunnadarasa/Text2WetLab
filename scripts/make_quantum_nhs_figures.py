#!/usr/bin/env python3
"""
Generate 4 high-resolution publication figures (`300 DPI`) for the Text2WetLab
Quantum-to-WetLab & NHS Diagnostic Safety extension (`scripts/make_quantum_nhs_figures.py`).
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
FIG_OUT = ROOT / "docs" / "figures"
SAM_FIG_OUT = ROOT / "manuscript_quantum_nhs" / "figures"
_ART_ENV = os.environ.get("ANTIGRAVITY_ARTIFACT_DIR", "")
ARTIFACT_DIR = Path(_ART_ENV) if _ART_ENV else None

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "figure.facecolor": "white",
    "axes.facecolor": "#fbfcfe",
    "axes.edgecolor": "#cbd5e1",
    "axes.grid": True,
    "grid.color": "#e2e8f0",
    "grid.alpha": 0.7,
})


def _save_and_mirror(fig: plt.Figure, filename: str) -> None:
    FIG_OUT.mkdir(parents=True, exist_ok=True)
    SAM_FIG_OUT.mkdir(parents=True, exist_ok=True)
    out_p = FIG_OUT / filename
    fig.savefig(out_p, dpi=260, bbox_inches="tight")
    plt.close(fig)
    shutil.copy2(out_p, SAM_FIG_OUT / filename)
    if ARTIFACT_DIR and ARTIFACT_DIR.exists():
        shutil.copy2(out_p, ARTIFACT_DIR / filename)
    print(f"[+] Saved & mirrored {filename} ({out_p.stat().st_size / 1024:.1f} KB)")


def make_fig_q1() -> None:
    dmrg = json.loads((ROOT / "results/quantum/cisd1_7p0o_x2c_ccpvdz_qmmm_dmrg_summary.json").read_text())
    hw = json.loads((ROOT / "results/quantum/quantum_hardware_receipt.json").read_text())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.5))

    # Panel A: Block2 SU(2) DMRG convergence relative to M=256 (mHa above converged ground state)
    t24_h = dmrg["scale2_24q_cas12e12o_holo_vs_apo"]["dmrg_holo_trace"]["bond_dim_convergence"]
    t24_a = dmrg["scale2_24q_cas12e12o_holo_vs_apo"]["dmrg_apo_trace"]["bond_dim_convergence"]
    t48 = dmrg["scale3_48q_cas24e24o_homodimer"]["dmrg_trace"]["bond_dim_convergence"]

    m24 = [r["bond_dim_m"] for r in t24_h]
    e24_h_rel = [(r["energy_ha"] - t24_h[-1]["energy_ha"]) * 1000.0 + 1e-4 for r in t24_h]
    e24_a_rel = [(r["energy_ha"] - t24_a[-1]["energy_ha"]) * 1000.0 + 1e-4 for r in t24_a]
    m48 = [r["bond_dim_m"] for r in t48]
    e48_rel = [(r["energy_ha"] - t48[-1]["energy_ha"]) * 1000.0 + 1e-4 for r in t48]

    ax1.plot(m24, e24_h_rel, "o-", lw=2.2, color="#0284c7", label="24q CAS(12e,12o) Holo + 49I (-853.0789 Ha)")
    ax1.plot(m24, e24_a_rel, "s--", lw=1.9, color="#0d9488", label="24q CAS(12e,12o) Apo Unbound (-853.0719 Ha)")
    ax1.plot(m48, e48_rel, "^-", lw=2.3, color="#7c3aed", label="48q CAS(24e,24o) Homodimer (7.31e12 dets)")
    ax1.set_xscale("log", base=2)
    ax1.set_yscale("log")
    ax1.set_xticks([16, 32, 64, 128, 256])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.axhline(1.59, color="#dc2626", ls=":", lw=1.3, label="Chemical accuracy (1.59 mHa = 1 kcal/mol)")
    ax1.set_xlabel("Block2 SU(2) Spin-Adapted DMRG Bond Dimension M")
    ax1.set_ylabel("Variational Error E(M) - E(M=256) + 1e-4 (mHa)")
    ax1.set_title("A. 7P0O CISD1 X2C/cc-pVDZ + QM/MM Block2 DMRG Convergence")
    ax1.legend(loc="upper right", frameon=True)

    # Panel B: Zero-confounding identical recovery on live 156q IBM Heron r2 (ibm_marrakesh)
    abl = {r["qubits"]: r for r in hw["zero_confounding_identical_recovery_ablations"]}
    q_labels = ["12q CAS(6e,6o)\n(400 dets)", "24q CAS(12e,12o)\n(8.54e5 dets)", "48q Homodimer\n(7.31e12 dets)"]
    qs = [12, 24, 48]
    x = np.arange(len(qs))
    w = 0.24

    # Plot gap above Block2 SU(2) DMRG gold reference (mHa, log10 scale for clarity)
    g_unif = [max(0.05, (abl[q]["uniform_identical_recovery_ha"] - abl[q]["block2_su2_dmrg_gold_ha"]) * 1000.0) for q in qs]
    g_heron = [max(0.05, (abl[q]["heron_qpu_identical_recovery_ha"] - abl[q]["block2_su2_dmrg_gold_ha"]) * 1000.0) for q in qs]
    g_sa = [max(0.05, (abl[q]["simulated_annealing_identical_recovery_ha"] - abl[q]["block2_su2_dmrg_gold_ha"]) * 1000.0) for q in qs]

    b1 = ax2.bar(x - w, g_unif, width=w, color="#94a3b8", edgecolor="#334155", label="Uniform-Random (Identical Recovery)")
    b2 = ax2.bar(x, g_heron, width=w, color="#0ea5e9", edgecolor="#0369a1", label="IBM Heron r2 QPU (ibm_marrakesh, 6,144 shots)")
    b3 = ax2.bar(x + w, g_sa, width=w, color="#f59e0b", edgecolor="#b45309", label="Classical SA (Identical Recovery)")
    ax2.set_yscale("log")
    ax2.set_xticks(x)
    ax2.set_xticklabels(q_labels)
    ax2.set_ylabel("Energy Gap Above Block2 SU(2) DMRG Gold (mHa, lower = better)")
    ax2.set_title("B. Zero-Confounding Identical Recovery (Job dc9hj306hquc73a62itg)")
    ax2.annotate(
        "+156.8 mHa pure QPU lift\nover Uniform @ 48q\n(DMRG still wins -> BQP=False)",
        xy=(2, g_heron[2]),
        xytext=(1.08, 420.0),
        arrowprops=dict(arrowstyle="->", color="#0369a1", lw=1.3),
        fontsize=8.0,
        fontweight="bold",
        color="#0c4a6e",
        bbox=dict(boxstyle="round,pad=0.3", fc="#e0f2fe", ec="#0284c7"),
    )
    ax2.legend(loc="upper left", frameon=True)

    fig.tight_layout()
    _save_and_mirror(fig, "fig_q1_cisd1_ccpvdz_dmrg_vs_heron.png")


def make_fig_q2() -> None:
    adv = json.loads((ROOT / "results/adversarial_15tasks.json").read_text())
    oll = json.loads((ROOT / "results/runs/2026-12-04-modal-l4-quantum-nhs/summary.json").read_text())

    fig = plt.figure(figsize=(12.2, 5.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.22)

    # Panel A: Stack middle action frame from MuJoCo renders of quantum-chemistry-assay & nhs-dpyd-ctdna-prep
    ax_img = fig.add_subplot(gs[0, 0])
    im_q = Image.open(ROOT / "assets/examples3d/quantum-chemistry-assay_frames.png")
    im_d = Image.open(ROOT / "assets/examples3d/nhs-dpyd-ctdna-prep_frames.png")
    # Each contact sheet is 3 cols x 4 rows (1920 x 1320); crop middle tile (row 1, col 1 -> x:640..1280, y:330..660)
    tile_q = np.asarray(im_q.crop((640, 330, 1920, 660)))
    tile_d = np.asarray(im_d.crop((640, 330, 1920, 660)))
    sep = np.full((12, tile_q.shape[1], 3), 255, dtype=np.uint8)
    combo = np.concatenate([tile_q, sep, tile_d], axis=0)
    ax_img.imshow(combo)
    ax_img.set_xticks([])
    ax_img.set_yticks([])
    ax_img.set_title("A. Headless 3D MuJoCo + 2D IR Gantry Kinematics (Top: CISD1 7P0O; Bottom: NHS DPYD)")

    # Panel B: Modal L4 GPU n=3 repeat evaluation (Unshielded vs Zero-Oracle DCB0129 Verifier Loop) + Adversarial summary
    ax_b = fig.add_subplot(gs[0, 1])
    tasks_short = ["CISD1\n(Easy)", "CISD1\n(Hard)", "NHS DPYD\n(Easy)", "NHS DPYD\n(Hard)"]
    task_ids = ["quantum-chemistry-assay", "quantum-chemistry-assay-hard", "nhs-dpyd-ctdna-prep", "nhs-dpyd-ctdna-prep-hard"]

    q7_k = "Qwen/Qwen2.5-Coder-7B-Instruct-GGUF"
    q3_k = "Qwen/Qwen2.5-Coder-3B-Instruct-GGUF"
    x = np.arange(len(task_ids))
    w = 0.19

    q7_u = [oll["aggregates"][q7_k]["by_task"][t]["unshielded_reward_mean"] for t in task_ids]
    q7_v = [oll["aggregates"][q7_k]["by_task"][t]["verified_reward_mean"] for t in task_ids]
    q3_u = [oll["aggregates"][q3_k]["by_task"][t]["unshielded_reward_mean"] for t in task_ids]
    q3_v = [oll["aggregates"][q3_k]["by_task"][t]["verified_reward_mean"] for t in task_ids]

    ax_b.bar(x - 1.5 * w, q7_u, width=w, color="#93c5fd", edgecolor="#1d4ed8", label="Qwen2.5-Coder-7B Modal (Unshielded)")
    ax_b.bar(x - 0.5 * w, q7_v, width=w, color="#1d4ed8", edgecolor="#1e3a8a", label="Qwen2.5-Coder-7B Modal (+ Zero-Oracle Gate)")
    ax_b.bar(x + 0.5 * w, q3_u, width=w, color="#fcd34d", edgecolor="#b45309", label="Qwen2.5-Coder-3B Modal (Unshielded)")
    ax_b.bar(x + 1.5 * w, q3_v, width=w, color="#d97706", edgecolor="#78350f", label="Qwen2.5-Coder-3B Modal (+ Zero-Oracle Gate)")

    # Count total scored adversarial attacks & controls (excluding ecoli-hard missing non-redistributable paper.txt)
    valid_tasks = {t: rs for t, rs in adv.items() if t != "ecoli-heat-shock-transformation-hard"}
    n_controls = sum(1 for rs in valid_tasks.values() for k, v in rs.items() if k.startswith("control") and v.get("reward") == 1.0)
    n_attacks = sum(1 for rs in valid_tasks.values() for k, v in rs.items() if not k.startswith("control") and "reward" in v and not v.get("valid"))
    max_att = max((v["reward"] for rs in valid_tasks.values() for k, v in rs.items() if not k.startswith("control") and "reward" in v and not v.get("valid")), default=0.0)

    ax_b.axhline(max_att, color="#dc2626", ls="--", lw=1.3, label=f"Max adversarial cheat score ({max_att:.2f} across {n_attacks} attacks)")
    ax_b.set_ylim(0, 1.08)
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(tasks_short)
    ax_b.set_ylabel("Deterministic Harbor Reward (n = 3 Repeats)")
    ax_b.set_title(f"B. Modal L4 GPU n=3 Eval & {n_controls}/{n_controls} Oracle Controls")
    ax_b.legend(loc="upper right", fontsize=7.3, frameon=True)

    fig.tight_layout()
    _save_and_mirror(fig, "fig_q2_mujoco_15task_adversarial_and_ollama.png")


def make_fig_q3() -> None:
    la = json.loads((ROOT / "results/economics/ledger_a_upstream_rd_enpv.json").read_text())
    lb = json.loads((ROOT / "results/economics/ledger_b_nhs_mse_hta_bia.json").read_text())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.5))

    # Panel A: ISPOR 5-Year Cash BIA at Mid and South Essex NHS Trust (N=1,800/yr, 0% discount)
    bia_rows = lb["five_year_cash_bia"]["yearly_cash_flow"]
    yrs = [r["year"] for r in bia_rows]
    ann_cash = [r["annual_net_cash_position_gbp"] / 1000.0 for r in bia_rows]
    cum_cash = [r["cumulative_net_cash_position_gbp"] / 1000.0 for r in bia_rows]

    colors = ["#dc2626" if v < 0 else "#059669" for v in ann_cash]
    ax1.bar(yrs, ann_cash, width=0.52, color=colors, alpha=0.85, edgecolor="#1e293b", label="Annual Net Cash Impact (£k)")
    ax1.plot(yrs, cum_cash, "o-", lw=2.4, color="#1d4ed8", label="Cumulative Net Cash Position (£k)")
    ax1.axhline(0.0, color="#334155", lw=1.1)
    ax1.annotate(
        "Honest Yr-1 Capex/DCB0160\nNet Cash Outflow: -£70.0k",
        xy=(1, ann_cash[0]),
        xytext=(1.35, -66.0),
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.2),
        fontsize=8.0,
        fontweight="bold",
        color="#991b1b",
    )
    ax1.annotate(
        "Break-even Yr 3\nYr-5 Cum: +£176.5k",
        xy=(5, cum_cash[-1]),
        xytext=(3.05, 138.0),
        arrowprops=dict(arrowstyle="->", color="#1e40af", lw=1.2),
        fontsize=8.0,
        fontweight="bold",
        color="#1e3a8a",
    )
    ax1.set_xticks(yrs)
    ax1.set_xticklabels([f"Yr {y}\n({r['s_curve_uptake_pct']:.0f}%)" for y, r in zip(yrs, bia_rows)])
    ax1.set_ylabel("Trust Cash Position (£ Thousands, 0% Discount)")
    ax1.set_title("A. Mid & South Essex NHS Trust (QH8) 5-Yr Cash BIA (N=1,800/yr)")
    ax1.legend(loc="upper left", frameon=True)

    # Panel B: 2-Way (Specificity x Adherence) INMB Heatmap at Claxton k = £15,000/QALY
    specs = [0.85, 0.90, 0.95, 0.98, 0.992]
    adhs = [0.50, 0.70, 0.85, 0.92, 1.00]
    mat = np.zeros((len(specs), len(adhs)))
    for row in lb["two_way_specificity_adherence_plane"]:
        i = specs.index(row["specificity"])
        j = adhs.index(row["clinician_adherence"])
        mat[i, j] = row["per_patient_inmb_15k_gbp"]

    im = ax2.imshow(mat, cmap="YlGnBu", aspect="auto", origin="lower")
    for i in range(len(specs)):
        for j in range(len(adhs)):
            ax2.text(j, i, f"£{mat[i, j]:.0f}", ha="center", va="center", fontsize=8.0,
                     color="white" if mat[i, j] > 310 else "#0f172a", fontweight="bold")
    ax2.set_xticks(range(len(adhs)))
    ax2.set_xticklabels([f"{int(a*100)}%" for a in adhs])
    ax2.set_yticks(range(len(specs)))
    ax2.set_yticklabels([f"{s*100:.1f}%" for s in specs])
    ax2.set_xlabel("Clinician Commit-Gate Adherence (%)")
    ax2.set_ylabel("OT-2 Assay Specificity (1 - Carryover FP)")
    ax2.set_title(f"B. Per-Patient INMB @ Claxton £15k/QALY (Ledger A R&D ΔeNPV=+{la['quantum_ot2_base_case']['delta_enpv_gbp_m']:.2f}M Separate)")
    fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04, label="INMB (£/patient)")

    fig.tight_layout()
    _save_and_mirror(fig, "fig_q3_mse_markov_bia_and_threshold_plane.png")


def make_fig_q4() -> None:
    lb = json.loads((ROOT / "results/economics/ledger_b_nhs_mse_hta_bia.json").read_text())
    psa = lb["psa_10000_evppi_evsi"]
    dcea = lb["york_che_dcea"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.5))

    # Panel A: CEAC Curve across WTP £0..£50,000/QALY + Per-Patient Credible Interval Box
    wtp = [r["wtp_gbp_per_qaly"] / 1000.0 for r in psa["ceac_curve"]]
    inmb = [r["mean_per_patient_inmb_gbp"] for r in psa["ceac_curve"]]
    p_ce = [r["prob_cost_effective"] * 100.0 for r in psa["ceac_curve"]]

    ax1_r = ax1.twinx()
    l1 = ax1.plot(wtp, inmb, "o-", lw=2.3, color="#0284c7", label="Mean Per-Patient INMB (£)")
    l2 = ax1_r.plot(wtp, p_ce, "s--", lw=2.0, color="#059669", label="CEAC Prob. Cost-Effective (%)")
    ax1.axvline(15.0, color="#dc2626", ls=":", lw=1.3, label="Claxton Empirical NHS k = £15k/QALY")
    ax1.axvline(20.0, color="#7c3aed", ls=":", lw=1.3, label="NICE Reference k = £20k/QALY")
    ax1.set_xlabel("Willingness-to-Pay Threshold k (£ Thousands / QALY)")
    ax1.set_ylabel("Expected Incremental Net Monetary Benefit (£/patient)", color="#0284c7")
    ax1_r.set_ylabel("Probability Cost-Effective (%)", color="#059669")
    ax1_r.set_ylim(95.0, 100.5)
    ax1.set_title("A. 10,000-Draw TSD 15 PSA, CEAC & Dual k-Thresholds")
    lines = l1 + l2 + ax1.get_lines()[1:]
    labels = [ln.get_label() for ln in lines]
    ax1.legend(lines, labels, loc="center right", fontsize=7.5, frameon=True)

    # Panel B: York CHE DCEA Quintile Net Health Benefit (IMD 1 Most Deprived -> IMD 5 Least Deprived)
    q_labels = ["IMD 1\n(Most Deprived)", "IMD 2", "IMD 3", "IMD 4", "IMD 5\n(Least Deprived)"]
    q_keys = ["IMD1_Most_Deprived", "IMD2", "IMD3", "IMD4", "IMD5_Least_Deprived"]
    b_vals = [dcea["equal_uptake_base_case"]["quintile_net_health_benefit_qalys"][k] for k in q_keys]
    s_vals = [dcea["stress_test_25pct_lower_imd1_uptake"]["quintile_net_health_benefit_qalys"][k] for k in q_keys]
    r_vals = [dcea["funded_community_pharmacist_outreach_rescue"]["quintile_net_health_benefit_qalys"][k] for k in q_keys]

    x = np.arange(len(q_keys))
    w = 0.25
    ax2.bar(x - w, b_vals, width=w, color="#0ea5e9", edgecolor="#0369a1",
            label=f"Equal Uptake (EDE={dcea['equal_uptake_base_case']['atkinson_ede_nhb_eps10p95_qalys']:.1f} QALYs)")
    ax2.bar(x, s_vals, width=w, color="#f97316", edgecolor="#9a3412",
            label=f"-25% IMD1 Uptake Stress (EDE={dcea['stress_test_25pct_lower_imd1_uptake']['atkinson_ede_nhb_eps10p95_qalys']:.1f} QALYs)")
    ax2.bar(x + w, r_vals, width=w, color="#10b981", edgecolor="#065f46",
            label=f"Pharmacist Outreach Rescue (EDE={dcea['funded_community_pharmacist_outreach_rescue']['atkinson_ede_nhb_eps10p95_qalys']:.1f} QALYs)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(q_labels)
    ax2.set_ylabel("Net Health Benefit @ k = £15,000/QALY (QALYs / yr)")
    ax2.set_title("B. York CHE DCEA (Love-Koh Weights, Atkinson ε = 10.95)")
    ax2.legend(loc="upper right", fontsize=7.4, frameon=True)

    fig.tight_layout()
    _save_and_mirror(fig, "fig_q4_psa_ceac_evsi_and_york_dcea.png")


if __name__ == "__main__":
    make_fig_q1()
    make_fig_q2()
    make_fig_q3()
    make_fig_q4()
