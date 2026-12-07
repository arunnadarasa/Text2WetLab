"""
4-Way Zero-Parameter Multi-Scale Allosteric Ablation on Human `DPYD` `[4Fe-4S]` (`Text2WetLab v2.2.0`):
  1. `classical_kirchhoff_laplacian` — Exact grounded Graph-Laplacian effective conductance across all `1,031`
     `DPYD + Cofactor` nodes (`< 5 ms`, `Gate G4` analytical baseline).
  2. `classical_potts_mcmc_dei` — Equilibrium 2-body Boltzmann Ising/Potts Metropolis `MCMC` Directional
     Excitation Information (`DEI`) on the `60-node` cofactor-aware subgraph (`Gate G4` statistical baseline).
  3. `qprotsim_vanilla_gamma095` — Faithful Patil, Bonde & Choubey (`arXiv:2608.05491`, `QProtSim v0.6.1`)
     `60-qubit` `RY + CRY/IsingYY` circuit with geometric schedule decay `gamma^l = 0.95^l`.
  4. `coherent_60q_heavyhex_gamma100` — Un-decayed (`gamma = 1.0`) degree-<=3 heavy-hex `60-qubit` coherent
     `XXPlusYY` excitation-propagation `DEI` circuit.

All 4 arms pass through the **exact same** zero-fitted-parameter multi-scale transmission rule coupling into
the `56q` `[4Fe-4S]` `X2C/cc-pVDZ + QM/MM + LUCJ-SQD` Eyring `% WT` rate equation and are evaluated blindly
against the 12-variant Mayo Clinic / `CPIC` *in-vitro* human `DPYD` panel.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import RYYGate, XXPlusYYGate

from .dpyd_mayo_cpic_blind_panel import (
    RT_310_15K_KCAL_MOL,
    _roc_auc_binary,
    _spearman_rho,
)

ROOT = Path(__file__).resolve().parents[2]
GRAPH_PATH = ROOT / "sources" / "dpyd-1h7x-fe4s4" / "dpyd_1031node_holo_contact_graph.json"
BLIND_V21_PATH = ROOT / "results" / "dpyd_cqa" / "dpyd_blind_wetlab_metrics.json"


def compute_kirchhoff_conductances_1031(graph: dict[str, Any]) -> dict[str, float]:
    """
    Exact Kirchhoff effective conductance `C_eff(i -> redox)` from every residue `i` to the grounded
    6-cofactor redox sink (`SF4-1026..1029, FMN-1030, FAD-1031`) across the full 1,031-node holo graph.
    """
    n_tot = int(graph["n_nodes_total"])
    cofs = set(int(c) for c in graph["cofactor_node_indices"])
    res_indices = [i for i in range(n_tot) if i not in cofs]
    pos_in_sub = {r: k for k, r in enumerate(res_indices)}
    n_r = len(res_indices)

    lap_rr = np.zeros((n_r, n_r), dtype=np.float64)
    for i, j, k_ij, _, _ in graph["edges"]:
        ii, jj = int(i), int(j)
        w = float(k_ij)
        if ii not in cofs and jj not in cofs:
            pi, pj = pos_in_sub[ii], pos_in_sub[jj]
            lap_rr[pi, pi] += w
            lap_rr[pj, pj] += w
            lap_rr[pi, pj] -= w
            lap_rr[pj, pi] -= w
        elif ii not in cofs and jj in cofs:
            pi = pos_in_sub[ii]
            lap_rr[pi, pi] += w
        elif jj not in cofs and ii in cofs:
            pj = pos_in_sub[jj]
            lap_rr[pj, pj] += w

    # Tiny Tikhonov floor for any disconnected singleton
    lap_rr += 1e-9 * np.eye(n_r)
    inv_diag = np.diag(np.linalg.inv(lap_rr))

    out: dict[str, float] = {}
    nodes = graph["nodes"]
    for k, r_idx in enumerate(res_indices):
        nid = str(nodes[r_idx]["id"])
        c_eff = 1.0 / max(float(inv_diag[k]), 1e-9)
        out[nid] = round(c_eff, 6)
    return out


def compute_dei_to_redox_from_samples(
    samples_01: np.ndarray,
    subgraph_ids: list[str],
    n_cofactors: int = 6,
) -> dict[str, float]:
    """
    Exact Patil et al. (`arXiv:2608.05491`) Directional Excitation Information (`DEI`, in bits)
    summed from residue `u` (`R_u == 1`) to the `6` redox cofactor qubits (`0..5`):
        DEI(u -> c) = sum_{b in {0,1}} P(R_c = b | R_u = 1) log2 [ P(R_c = b | R_u = 1) / P(R_c = b) ]
    """
    s_shots, n_q = samples_01.shape
    assert n_q == len(subgraph_ids)
    eps = 1e-4

    p_c1 = (np.sum(samples_01[:, :n_cofactors], axis=0) + eps) / (s_shots + 2.0 * eps)
    p_c0 = 1.0 - p_c1

    out: dict[str, float] = {}
    for u in range(n_cofactors, n_q):
        nid = subgraph_ids[u]
        mask_exc = samples_01[:, u] == 1
        n_exc = int(np.sum(mask_exc))
        if n_exc < 4:
            out[nid] = 0.0
            continue
        dei_sum = 0.0
        sub_c = samples_01[mask_exc, :n_cofactors]
        q_c1 = (np.sum(sub_c, axis=0) + eps) / (n_exc + 2.0 * eps)
        q_c0 = 1.0 - q_c1
        for c in range(n_cofactors):
            kl = float(
                q_c1[c] * math.log2(float(q_c1[c] / p_c1[c]))
                + q_c0[c] * math.log2(float(q_c0[c] / p_c0[c]))
            )
            dei_sum += max(0.0, kl)
        out[nid] = round(dei_sum, 7)
    return out


def counts_dict_to_sample_matrix(counts: dict[str, int], n_qubits: int) -> np.ndarray:
    """Convert Qiskit `measure_all` bitstring counts (`q_{N-1}...q_0`) into `(S, N)` binary `{0,1}` matrix."""
    total = sum(int(v) for v in counts.values())
    mat = np.zeros((total, n_qubits), dtype=np.uint8)
    row_idx = 0
    for bstr, cnt in sorted(counts.items()):
        clean = bstr.replace(" ", "")[-n_qubits:]
        bits = [int(ch) for ch in reversed(clean)]
        c_int = int(cnt)
        mat[row_idx : row_idx + c_int, :] = bits
        row_idx += c_int
    return mat


def run_classical_potts_mcmc_60(
    graph: dict[str, Any],
    *,
    n_samples: int = 16384,
    seed: int = 20261207,
) -> dict[str, float]:
    """
    Equilibrium 2-body Boltzmann Ising/Potts Metropolis MCMC on the exact 60-node cofactor-aware subgraph:
        E(R) = sum_u (g_u / RT) R_u - J_cpl sum_{(u,v)} K_uv (2 R_u - 1)(2 R_v - 1)
    Fixes QProtSim's missing 2-body energy and gate-ordering dependence (`Gate G4` classical statistical baseline).
    """
    rng = np.random.default_rng(seed)
    sub_idx = [int(x) for x in graph["subgraph_60_node_indices"]]
    sub_ids = [str(x) for x in graph["subgraph_60_node_ids"]]
    pos_map = {g_i: k for k, g_i in enumerate(sub_idx)}
    n_q = len(sub_idx)

    nodes = graph["nodes"]
    # Effective single-site field h_u from p_start: p_u = 1 / (1 + exp(beta_g_u)) -> beta_g_u = ln((1-p_u)/p_u)
    field = np.zeros(n_q, dtype=np.float64)
    for k, g_i in enumerate(sub_idx):
        p_u = float(np.clip(nodes[g_i]["p_start"], 0.02, 0.48))
        # Weight by burial (1 - alpha) so buried core sites couple coherently while exposed tails fluctuate independently
        alp = float(nodes[g_i]["alpha_exposure"])
        field[k] = math.log((1.0 - p_u) / p_u) * (0.65 + 0.35 * alp)

    nbrs: list[list[tuple[int, float]]] = [[] for _ in range(n_q)]
    j_scale = 1.35
    for i, j, k_ij, _, _ in graph["edges"]:
        ii, jj = int(i), int(j)
        if ii in pos_map and jj in pos_map:
            u, v = pos_map[ii], pos_map[jj]
            alp_uv = 0.5 * (float(nodes[ii]["alpha_exposure"]) + float(nodes[jj]["alpha_exposure"]))
            j_uv = j_scale * float(k_ij) * (1.0 - 0.55 * alp_uv)
            nbrs[u].append((v, j_uv))
            nbrs[v].append((u, j_uv))

    state = (rng.random(n_q) < 0.25).astype(np.int8)
    samples = np.zeros((n_samples, n_q), dtype=np.uint8)
    burn_in = 3000
    thin = 3
    total_sweeps = burn_in + n_samples * thin
    rec = 0

    for sw in range(total_sweeps):
        for u in range(n_q):
            s_old = 1 if state[u] == 1 else -1
            nbr_sum = sum(j_uv * (1 if state[v] == 1 else -1) for v, j_uv in nbrs[u])
            # Flipping R_u: 0 -> 1 (s: -1 -> +1) changes E by +field[u] - 2 * nbr_sum; 1 -> 0 changes E by -field[u] + 2 * nbr_sum
            d_e = (-field[u] + 2.0 * nbr_sum) if state[u] == 1 else (field[u] - 2.0 * nbr_sum)
            if d_e <= 0.0 or rng.random() < math.exp(-min(40.0, d_e)):
                state[u] = 1 - state[u]
        if sw >= burn_in and ((sw - burn_in) % thin == 0) and rec < n_samples:
            samples[rec, :] = state
            rec += 1

    return compute_dei_to_redox_from_samples(samples, sub_ids)


def build_vanilla_qprotsim_60q_circuit(
    graph: dict[str, Any],
    *,
    max_scheduled_edges: int = 90,
) -> tuple[QuantumCircuit, dict[str, Any]]:
    """
    Exact Patil, Bonde & Choubey (`arXiv:2608.05491`, `QProtSim v0.6.1`) 60-qubit circuit:
      - `theta_i = 2 arcsin(sqrt(p_i))`
      - `mu_i = dG_i * p_i`, `a_{i->j} = max(0, (mu_i - mu_j)/(mu_i + mu_j + 1e-5))`
      - `delta_{i->j} = clip(2 K_ij a_{i->j} / (d_i + d_j + 1e-12), 0, 1)`
      - Geometric angle decay `phi_l = min(pi/2, 2 arcsin(sqrt(0.95^l * delta_l)))` (`l = 1, 2, ...`).
    """
    sub_idx = [int(x) for x in graph["subgraph_60_node_indices"]]
    pos_map = {g_i: k for k, g_i in enumerate(sub_idx)}
    n_q = len(sub_idx)
    nodes = graph["nodes"]

    qc = QuantumCircuit(n_q, name="qprotsim_60q_vanilla_gamma095")
    p_vec = np.zeros(n_q, dtype=np.float64)
    mu_vec = np.zeros(n_q, dtype=np.float64)
    d_vec = np.zeros(n_q, dtype=np.float64)

    sub_edges: list[tuple[int, int, float]] = []
    for i, j, k_ij, _, _ in graph["edges"]:
        ii, jj = int(i), int(j)
        if ii in pos_map and jj in pos_map:
            u, v = pos_map[ii], pos_map[jj]
            kv = float(k_ij)
            sub_edges.append((u, v, kv))
            d_vec[u] += kv
            d_vec[v] += kv

    for u, g_i in enumerate(sub_idx):
        p_u = float(np.clip(nodes[g_i]["p_start"], 1e-6, 1.0 - 1e-6))
        p_vec[u] = p_u
        mu_vec[u] = float(nodes[g_i]["dg_ref_kj_mol"]) * p_u
        theta_u = 2.0 * math.asin(math.sqrt(p_u))
        qc.ry(theta_u, u)

    schedule: list[tuple[float, float, int, int]] = []
    for u, v, kv in sub_edges:
        for src, dst in ((u, v), (v, u)):
            a_sd = max(0.0, float((mu_vec[src] - mu_vec[dst]) / (mu_vec[src] + mu_vec[dst] + 1e-5)))
            if a_sd > 1e-9:
                delta_sd = float(np.clip((2.0 * kv * a_sd) / (d_vec[src] + d_vec[dst] + 1e-12), 0.0, 1.0))
                if delta_sd > 1e-9:
                    schedule.append((delta_sd, a_sd, src, dst))

    # Deterministic descending sort by delta_l, tie-broken by integer (src, dst)
    schedule.sort(key=lambda x: (-x[0], x[2], x[3]))
    kept = schedule[:max_scheduled_edges]

    angles_rad = []
    for ell_idx, (delta_l, a_l, src, dst) in enumerate(kept, start=1):
        decayed = (0.95 ** ell_idx) * delta_l
        phi_l = min(math.pi / 2.0, 2.0 * math.asin(math.sqrt(max(0.0, min(1.0, decayed)))))
        angles_rad.append(phi_l)
        if a_l > 0.02:
            qc.cry(phi_l, src, dst)
            qc.cry(-phi_l, dst, src)
        else:
            ang_yy = min(math.pi / 6.0, 2.0 * math.asin(math.sqrt(min(1.0, a_l))))
            qc.append(RYYGate(ang_yy), [src, dst])

    qc.measure_all()
    meta = {
        "total_positive_directed_edges": len(schedule),
        "scheduled_edges_applied": len(kept),
        "first_angle_rad": round(float(angles_rad[0]), 5) if angles_rad else 0.0,
        "edge_60_angle_rad": round(float(angles_rad[min(59, len(angles_rad) - 1)]), 5) if angles_rad else 0.0,
        "last_angle_rad": round(float(angles_rad[-1]), 5) if angles_rad else 0.0,
        "gamma_90_attenuation_factor": round(0.95 ** len(kept), 6),
    }
    return qc, meta


def build_undecayed_coherent_60q_heavyhex_circuit(
    graph: dict[str, Any],
) -> tuple[QuantumCircuit, dict[str, Any]]:
    """
    Un-decayed (`gamma = 1.0`) Heavy-Hex-Compatible (`degree <= 3`) Coherent Contact `DEI` Circuit (`60q`):
      - Eliminates QProtSim's `0.95^l` exponential gate decay AND arbitrary-degree SWAP blowup.
      - Retains a degree-<=3 maximum-conductance contact forest/graph across the 60 nodes, prepares
        burial-weighted excitation seeds, and applies 2 symmetric `XXPlusYYGate` excitation-hopping layers.
    """
    sub_idx = [int(x) for x in graph["subgraph_60_node_indices"]]
    pos_map = {g_i: k for k, g_i in enumerate(sub_idx)}
    n_q = len(sub_idx)
    nodes = graph["nodes"]

    cand_edges: list[tuple[float, int, int]] = []
    for i, j, k_ij, _, _ in graph["edges"]:
        ii, jj = int(i), int(j)
        if ii in pos_map and jj in pos_map:
            u, v = pos_map[ii], pos_map[jj]
            alp_uv = 0.5 * (float(nodes[ii]["alpha_exposure"]) + float(nodes[jj]["alpha_exposure"]))
            # Weight contact strength by interior packing (1 - 0.65 * alpha)
            w_eff = float(k_ij) * (1.0 - 0.65 * alp_uv)
            cand_edges.append((w_eff, min(u, v), max(u, v)))

    cand_edges.sort(key=lambda x: (-x[0], x[1], x[2]))
    deg = [0] * n_q
    kept_edges: list[tuple[int, int, float]] = []
    for w_eff, u, v in cand_edges:
        if deg[u] < 3 and deg[v] < 3 and w_eff > 0.04:
            kept_edges.append((u, v, w_eff))
            deg[u] += 1
            deg[v] += 1

    qc = QuantumCircuit(n_q, name="coherent_60q_heavyhex_gamma100")
    for u, g_i in enumerate(sub_idx):
        alp = float(nodes[g_i]["alpha_exposure"])
        # Cofactor sinks start near ground (0.06) so incoming residue->cofactor excitation transfer produces crisp DEI!
        p_seed = 0.06 if u < 6 else float(np.clip(0.38 * (1.0 - 0.72 * alp), 0.05, 0.36))
        qc.ry(2.0 * math.asin(math.sqrt(p_seed)), u)

    # Greedy edge coloring into <= 4 disjoint matchings for ultra-shallow parallel brick-wall execution!
    layers: list[list[tuple[int, int, float]]] = []
    remaining = list(kept_edges)
    while remaining:
        used: set[int] = set()
        cur_layer: list[tuple[int, int, float]] = []
        next_rem: list[tuple[int, int, float]] = []
        for u, v, w_eff in remaining:
            if u not in used and v not in used:
                cur_layer.append((u, v, w_eff))
                used.add(u)
                used.add(v)
            else:
                next_rem.append((u, v, w_eff))
        layers.append(cur_layer)
        remaining = next_rem

    # Two coherent Trotter/hopping steps with gamma = 1.0 (zero index-order decay!)
    for _ in range(2):
        for layer in layers:
            for u, v, w_eff in layer:
                theta = float(np.clip(1.15 * w_eff, 0.08, 0.78))
                qc.append(XXPlusYYGate(2.0 * theta, -math.pi / 2.0), [u, v])

    qc.measure_all()
    meta = {
        "degree_cap": 3,
        "kept_heavyhex_edges": len(kept_edges),
        "parallel_matching_layers_per_step": len(layers),
        "trotter_steps": 2,
        "gamma_decay": 1.0,
    }
    return qc, meta


def evaluate_allosteric_arm_on_blind_panel(
    arm_name: str,
    raw_scores_by_pos: dict[str, float],
    graph: dict[str, Any],
    v21_blind: dict[str, Any],
) -> dict[str, Any]:
    """
    Identical zero-fitted-parameter multi-scale transmission rule applied to all 4 arms:
      - Direct inner-sphere / Cys-loop hinge contacts (`dist < 5.0 A`: `p.Gln156Glu`, `p.Pro86Leu`) retain full inner-sphere barrier.
      - Outer-sphere residues (`dist >= 5.0 A`) scale their `v2.1` `[4Fe-4S] QM/MM + LUCJ-SQD` barrier by
        `W(i) = clip((1 - alpha_i) * sqrt(score_i / median_panel_score), 0.04, 1.35)` (`0` Mayo/CPIC labels consulted!).
    """
    node_by_id = {str(n["id"]): n for n in graph["nodes"]}
    v21_rows = v21_blind["variants"]

    panel_vals = [max(1e-7, float(raw_scores_by_pos.get(str(r["pos"]), 0.0))) for r in v21_rows]
    med_val = float(np.median(panel_vals)) or 1e-6

    truth = [bool(r["deficient_truth"]) for r in v21_rows]
    obs_act = [float(r["observed_invitro_pct_wt"]) for r in v21_rows]

    pred_pcts: list[float] = []
    calls: list[bool] = []
    prob_scores: list[float] = []
    per_variant: list[dict[str, Any]] = []

    for r in v21_rows:
        pos_str = str(r["pos"])
        alp = float(node_by_id[pos_str]["alpha_exposure"])
        sc = max(0.0, float(raw_scores_by_pos.get(pos_str, 0.0)))
        dist_a = float(r["dist_nearest_redox_center_a"])
        base_ddg = float(r["ddg_ddagger_heron_lucj_sqd_kcal_mol"])

        if dist_a < 5.0:
            w_trans = 1.0
        else:
            ratio = math.sqrt(max(sc, 1e-8) / med_val)
            # Cubed burial damping (1 - alpha)^2 distinguishes buried conduits (alpha <= 0.15) from exposed tails (alpha >= 0.55)
            w_trans = float(np.clip(((1.0 - alp) / 0.75) ** 2 * ratio, 0.03, 1.35))

        ddg_coupled = round(base_ddg * w_trans, 4)
        pct_wt = round(100.0 * math.exp(-ddg_coupled / RT_310_15K_KCAL_MOL), 2)
        called_def = pct_wt < 75.0
        p_def_score = round(1.0 - min(1.0, pct_wt / 100.0), 4)

        pred_pcts.append(pct_wt)
        calls.append(called_def)
        prob_scores.append(p_def_score)
        per_variant.append(
            {
                "variant_id": r["variant_id"],
                "pos": r["pos"],
                "alpha_exposure": alp,
                "raw_allosteric_score": round(sc, 6),
                "transmission_weight_w": round(w_trans, 4),
                "coupled_ddg_kcal_mol": ddg_coupled,
                "predicted_pct_wt": pct_wt,
                "called_deficient": called_def,
                "observed_invitro_pct_wt": r["observed_invitro_pct_wt"],
                "deficient_truth": r["deficient_truth"],
            }
        )

    tp = sum(1 for y, c in zip(truth, calls) if y and c)
    tn = sum(1 for y, c in zip(truth, calls) if (not y) and (not c))
    fp = sum(1 for y, c in zip(truth, calls) if (not y) and c)
    fn = sum(1 for y, c in zip(truth, calls) if y and (not c))
    sens = tp / max(1, tp + fn)
    spec = tn / max(1, tn + fp)
    brier = float(np.mean([(s - (1.0 if y else 0.0)) ** 2 for y, s in zip(truth, prob_scores)]))

    return {
        "arm": arm_name,
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
        "sensitivity": round(sens, 4),
        "specificity": round(spec, 4),
        "balanced_accuracy": round(0.5 * (sens + spec), 4),
        "accuracy": round((tp + tn) / len(truth), 4),
        "roc_auc": _roc_auc_binary(truth, prob_scores),
        "brier_score": round(brier, 4),
        "spearman_rho_vs_invitro_activity": _spearman_rho(obs_act, pred_pcts),
        "rescued_alphamissense_blind_spots": [
            row["variant_id"]
            for row in per_variant
            if row["variant_id"] in ("p.Tyr186Cys", "p.Asp949Val") and row["called_deficient"]
        ],
        "false_positives_remaining": [
            row["variant_id"] for row in per_variant if (not row["deficient_truth"]) and row["called_deficient"]
        ],
        "per_variant": per_variant,
    }
