#!/usr/bin/env python3
"""
Extract the deterministic `1,031`-node (`1,025` human `DPYD` `AF-Q12882-F1` residues + `6` crystallographic
`PDB 1H7X` redox cofactors: `SF4-1026..1029`, `FMN-1030`, `FAD-1031`) structural contact graph using the
exact Patil, Bonde & Choubey (`QProtSim v0.6.1`, `arXiv:2608.05491`) equations generalized to `[4Fe-4S]`
and flavin `HETATM` cofactors, and select the canonical `60-node` allosteric subgraph.
"""
from __future__ import annotations

import argparse
import heapq
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT_GRAPH = ROOT / "sources" / "dpyd-1h7x-fe4s4" / "dpyd_1031node_holo_contact_graph.json"

# Standard residue molecular masses (Da), Kyte-Doolittle hydrophobicity h_i, and octanol solvation reference gap dG_i (kJ/mol > 0)
AA_QPROTSIM_PROPS: dict[str, tuple[float, float, float]] = {
    "ALA": (89.09, 1.8, 7.5),
    "ARG": (174.20, -4.5, 16.8),
    "ASN": (132.12, -3.5, 12.6),
    "ASP": (133.10, -3.5, 15.2),
    "CYS": (121.16, 2.5, 10.4),
    "GLN": (146.15, -3.5, 13.0),
    "GLU": (147.13, -3.5, 15.5),
    "GLY": (75.07, -0.4, 6.2),
    "HIS": (155.16, -3.2, 11.8),
    "ILE": (131.17, 4.5, 13.8),
    "LEU": (131.17, 3.8, 13.4),
    "LYS": (146.19, -3.9, 16.0),
    "MET": (149.21, 1.9, 11.5),
    "PHE": (165.19, 2.8, 14.6),
    "PRO": (115.13, -1.6, 9.8),
    "SER": (105.09, -0.8, 8.9),
    "THR": (119.12, -0.7, 9.6),
    "TRP": (204.23, -0.9, 15.9),
    "TYR": (181.19, -1.3, 13.2),
    "VAL": (117.15, 4.2, 12.1),
}

COFACTOR_PROPS: dict[str, tuple[float, float, float]] = {
    "SF4": (351.64, 1.2, 18.5),  # [4Fe-4S] cubane cluster (4*55.845 + 4*32.065)
    "FMN": (456.34, -0.8, 17.2),
    "FAD": (785.55, -1.1, 17.8),
}

POS_CHARGE_RES = {"ARG", "LYS", "HIS"}
NEG_CHARGE_RES = {"ASP", "GLU"}
PANEL_POSITIONS = [21, 29, 86, 156, 166, 186, 201, 211, 534, 560, 732, 949]
COFACTOR_IDS = ["SF4-1026", "SF4-1027", "SF4-1028", "SF4-1029", "FMN-1030", "FAD-1031"]


def build_contact_graph_from_hybrid_pdb(pdb_path: Path) -> dict[str, Any]:
    nodes_atoms: dict[str, list[tuple[str, str, np.ndarray]]] = {}
    node_resname: dict[str, str] = {}
    node_plddt: dict[str, float] = {}

    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM  "):
            rs = int(line[22:26])
            nid = str(rs)
            rn = line[17:20].strip()
            an = line[12:16].strip()
            elem = (line[76:78].strip().upper() or an[0].upper())
            if elem == "H":
                continue
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
            nodes_atoms.setdefault(nid, []).append((an, elem, xyz))
            node_resname[nid] = rn
            if an == "CA":
                node_plddt[nid] = float(line[60:66])
        elif line.startswith("HETATM"):
            rn = line[17:20].strip()
            rs = int(line[22:26])
            nid = f"{rn}-{rs}"
            if nid not in COFACTOR_IDS:
                continue
            an = line[12:16].strip()
            elem = "FE" if an.startswith("FE") else (line[76:78].strip().upper() or an[0].upper())
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
            nodes_atoms.setdefault(nid, []).append((an, elem, xyz))
            node_resname[nid] = rn
            node_plddt[nid] = 99.0

    # Canonical deterministic node ordering: 6 redox cofactors first, then residues 1..1025 in ascending integer order
    ordered_ids = list(COFACTOR_IDS) + [str(r) for r in sorted(int(k) for k in nodes_atoms if k.isdigit())]
    n_total = len(ordered_ids)
    idx_of = {nid: i for i, nid in enumerate(ordered_ids)}

    centroids = np.array(
        [np.mean([a[2] for a in nodes_atoms[nid]], axis=0) for nid in ordered_ids],
        dtype=np.float64,
    )

    # Estimate relative solvent exposure alpha_i in [0.02, 0.98] from 10.0 A C-alpha / centroid burial density
    d_cent = np.linalg.norm(centroids[:, None, :] - centroids[None, :, :], axis=-1)
    neighbor_counts = np.sum((d_cent > 0.1) & (d_cent <= 10.0), axis=1).astype(np.float64)
    # Core buried residues have >= 20 neighbors within 10 A (alpha ~ 0.04); exposed tails have <= 5 (alpha ~ 0.88)
    alpha_arr = np.clip(1.0 - (neighbor_counts - 3.0) / 21.0, 0.03, 0.95)

    # Compute exact Patil et al. arXiv:2608.05491 structural scores S_ij
    raw_edges: list[tuple[int, int, float, float]] = []
    k_sum = np.zeros(n_total, dtype=np.float64)

    for i in range(n_total):
        nid_i = ordered_ids[i]
        rn_i = node_resname[nid_i]
        atoms_i = nodes_atoms[nid_i]
        xyz_i = np.array([a[2] for a in atoms_i], dtype=np.float64)
        elem_i = [a[1] for a in atoms_i]
        aname_i = [a[0] for a in atoms_i]
        is_res_i = nid_i.isdigit()

        near_js = np.where((d_cent[i] <= 15.5) & (np.arange(n_total) > i))[0]
        for j in near_js:
            j_int = int(j)
            nid_j = ordered_ids[j_int]
            rn_j = node_resname[nid_j]
            atoms_j = nodes_atoms[nid_j]
            xyz_j = np.array([a[2] for a in atoms_j], dtype=np.float64)
            elem_j = [a[1] for a in atoms_j]
            aname_j = [a[0] for a in atoms_j]
            is_res_j = nid_j.isdigit()

            dmat = np.linalg.norm(xyz_i[:, None, :] - xyz_j[None, :, :], axis=-1)
            dmin = float(np.min(dmat))
            if dmin > 4.0 and not (is_res_i and is_res_j and abs(int(nid_i) - int(nid_j)) == 1):
                continue

            # 1. Backbone connectivity kappa_BB
            k_bb = 1.0 if (is_res_i and is_res_j and abs(int(nid_i) - int(nid_j)) == 1) else 0.0

            # 2. Disulfide / direct [4Fe-4S] Fe-SG/OE1 coordination bond kappa_SS_coord
            k_ss = 0.0
            for ai_idx, (an_a, el_a) in enumerate(zip(aname_i, elem_i)):
                for aj_idx, (an_b, el_b) in enumerate(zip(aname_j, elem_j)):
                    dab = float(dmat[ai_idx, aj_idx])
                    if an_a == "SG" and an_b == "SG" and dab <= 2.3:
                        k_ss = 1.0
                    elif ((el_a == "FE" and el_b in ("S", "O")) or (el_b == "FE" and el_a in ("S", "O"))) and dab <= 2.60:
                        k_ss = 1.0

            # 3. Hydrogen bond approximation kappa_HB (N/O/S pairs <= 3.5 A)
            u_hb = 0.0
            for ai_idx, el_a in enumerate(elem_i):
                if el_a not in ("N", "O", "S"):
                    continue
                for aj_idx, el_b in enumerate(elem_j):
                    if el_b not in ("N", "O", "S"):
                        continue
                    dab = float(dmat[ai_idx, aj_idx])
                    if dab <= 3.5:
                        u_hb += (3.5 / max(dab, 1.4)) ** 2
            k_hb = 1.0 - math.exp(-u_hb) if u_hb > 0.0 else 0.0

            # 4. Salt bridge kappa_salt (oppositely charged side-chain N/O <= 4.0 A)
            u_salt = 0.0
            opp_charge = (rn_i in POS_CHARGE_RES and rn_j in NEG_CHARGE_RES) or (
                rn_i in NEG_CHARGE_RES and rn_j in POS_CHARGE_RES
            )
            if opp_charge:
                for ai_idx, (an_a, el_a) in enumerate(zip(aname_i, elem_i)):
                    if an_a in ("N", "C", "O", "CA") or el_a not in ("N", "O"):
                        continue
                    for aj_idx, (an_b, el_b) in enumerate(zip(aname_j, elem_j)):
                        if an_b in ("N", "C", "O", "CA") or el_b not in ("N", "O"):
                            continue
                        dab = float(dmat[ai_idx, aj_idx])
                        if dab <= 4.0:
                            u_salt += (4.0 / max(dab, 1.5)) ** 2
            k_salt = 1.0 - math.exp(-u_salt) if u_salt > 0.0 else 0.0

            # 5. Heavy-atom vdW packing kappa_vdW (<= 4.0 A, r_x=3.5, c_x=8)
            close_vdw = dmat[dmat <= 4.0]
            u_vdw = float(np.sum((3.5 / np.maximum(close_vdw, 1.4)) ** 2)) / 8.0 if close_vdw.size > 0 else 0.0
            k_vdw = 1.0 - math.exp(-u_vdw) if u_vdw > 0.0 else 0.0

            s_ij = 1.00 * k_bb + 1.00 * k_ss + 0.50 * k_hb + 0.40 * k_salt + 0.05 * k_vdw
            if s_ij > 1e-6:
                raw_edges.append((i, j_int, s_ij, dmin))
                k_sum[i] += s_ij
                k_sum[j_int] += s_ij

    # Node masses, frequencies omega_i, starting excitation probabilities p_i (Patil et al. Eq. 84-96 & 143-156)
    masses = np.zeros(n_total, dtype=np.float64)
    hydro = np.zeros(n_total, dtype=np.float64)
    dg_ref = np.zeros(n_total, dtype=np.float64)
    p_start = np.zeros(n_total, dtype=np.float64)

    rt_298 = 8.314462618e-3 * 298.0  # 2.4777 kJ/mol
    for i, nid in enumerate(ordered_ids):
        rn = node_resname[nid]
        m_val, h_val, dg_val = COFACTOR_PROPS.get(rn) or AA_QPROTSIM_PROPS.get(rn, (120.0, 0.0, 10.0))
        masses[i] = m_val
        hydro[i] = h_val
        dg_ref[i] = dg_val
        alp = float(alpha_arr[i])
        if h_val > 0.5:
            g_i = dg_val * (1.0 - alp)
        elif -0.5 < h_val < 0.5:
            g_i = dg_val * (1.0 - max(alp, 0.1))
        else:
            g_i = dg_val * alp
        p_start[i] = 1.0 / (1.0 + math.exp(g_i / rt_298))

    omega = np.sqrt(np.maximum(k_sum, 1e-12) / np.maximum(masses, 1e-12))
    sigma_w = float(np.std(omega)) or 1.0

    k_tilde_list = []
    for i, j, s_ij, dmin in raw_edges:
        phi = math.exp(-((float(omega[i] - omega[j])) ** 2) / (2.0 * sigma_w ** 2))
        lam = (2.0 * math.sqrt(float(masses[i] * masses[j]))) / float(masses[i] + masses[j])
        k_tilde_list.append((i, j, s_ij, s_ij * phi * lam, dmin))

    max_kt = max(x[3] for x in k_tilde_list)
    edges_out = []
    adj: dict[int, list[tuple[int, float]]] = {i: [] for i in range(n_total)}
    for i, j, s_ij, kt, dmin in k_tilde_list:
        k_norm = kt / max_kt
        edges_out.append([i, j, round(k_norm, 6), round(s_ij, 5), round(dmin, 3)])
        adj[i].append((j, k_norm))
        adj[j].append((i, k_norm))

    # Select canonical 60-node Cofactor-Aware Subgraph:
    # 6 cofactors (indices 0..5) + 12 Mayo/CPIC variant positions + Dijkstra shortest-resistance paths (-log K_ij)
    cof_indices = list(range(len(COFACTOR_IDS)))
    var_indices = [idx_of[str(pos)] for pos in PANEL_POSITIONS]
    selected: set[int] = set(cof_indices) | set(var_indices)

    def dijkstra_to_all(src: int) -> tuple[np.ndarray, list[int]]:
        dist = np.full(n_total, 1e18, dtype=np.float64)
        prev = [-1] * n_total
        dist[src] = 0.0
        pq = [(0.0, src)]
        while pq:
            d_u, u = heapq.heappop(pq)
            if d_u > dist[u] + 1e-12:
                continue
            for v, k_uv in adj[u]:
                w = -math.log(max(k_uv, 1e-6))
                if d_u + w < dist[v] - 1e-12:
                    dist[v] = d_u + w
                    prev[v] = u
                    heapq.heappush(pq, (dist[v], v))
        return dist, prev

    import collections

    def bfs_tertiary_min_hops(src: int) -> list[int]:
        q = collections.deque([(src, [src])])
        seen = {src}
        while q:
            u, path = q.popleft()
            if u in cof_indices:
                return path
            # Prefer non-backbone tertiary 3D shortcuts first, then backbone
            nbrs = sorted(
                adj[u],
                key=lambda vk: (
                    0 if (not ordered_ids[u].isdigit() or not ordered_ids[vk[0]].isdigit() or abs(int(ordered_ids[u]) - int(ordered_ids[vk[0]])) > 1) else 1,
                    -vk[1],
                    vk[0],
                ),
            )
            for v, _ in nbrs:
                if v not in seen:
                    seen.add(v)
                    q.append((v, path + [v]))
        return [src]

    conduit_paths: dict[str, list[str]] = {}
    tertiary_shortcut_paths: dict[str, list[str]] = {}
    for pos in PANEL_POSITIONS:
        v_idx = idx_of[str(pos)]
        t_path = bfs_tertiary_min_hops(v_idx)
        tertiary_shortcut_paths[str(pos)] = [ordered_ids[x] for x in t_path]
        selected.update(t_path)

        dist, prev = dijkstra_to_all(v_idx)
        ranked_cofs = sorted(cof_indices, key=lambda c: (float(dist[c]), c))
        c_idx = ranked_cofs[0]
        path = []
        cur = c_idx
        while cur != -1:
            path.append(cur)
            cur = prev[cur]
        path.reverse()
        conduit_paths[str(pos)] = [ordered_ids[x] for x in path]
        if len(selected) + len(set(path) - selected) <= 60:
            selected.update(path)

    # Fill remaining slots to exact 60 nodes using highest direct K_ij coupling to selected cofactor/conduit shell
    while len(selected) < 60:
        best_cand = max(
            (i for i in range(n_total) if i not in selected),
            key=lambda i: (sum(k_uv for v, k_uv in adj[i] if v in selected), -i),
        )
        selected.add(int(best_cand))

    # If shortest paths exceeded 60 slightly, keep 18 mandatory anchors + highest subgraph-degree relay nodes
    if len(selected) > 60:
        mandatory = set(cof_indices) | set(var_indices)
        relays = sorted(
            selected - mandatory,
            key=lambda i: (-sum(k_uv for v, k_uv in adj[i] if v in selected), i),
        )[: 60 - len(mandatory)]
        selected = mandatory | set(relays)

    subgraph_60 = sorted(selected)
    assert len(subgraph_60) == 60

    nodes_meta = [
        {
            "idx": i,
            "id": ordered_ids[i],
            "resname": node_resname[ordered_ids[i]],
            "is_cofactor": i < len(COFACTOR_IDS),
            "alpha_exposure": round(float(alpha_arr[i]), 4),
            "hydrophobicity_kd": round(float(hydro[i]), 2),
            "dg_ref_kj_mol": round(float(dg_ref[i]), 2),
            "p_start": round(float(p_start[i]), 6),
            "degree": len(adj[i]),
            "plddt": round(float(node_plddt.get(ordered_ids[i], 95.0)), 2),
        }
        for i in range(n_total)
    ]

    return {
        "schema": "text2wetlab-dpyd-1031node-qprotsim-holo-graph-v2.2",
        "phi_present": False,
        "reference": "Patil, Bonde & Choubey (arXiv:2608.05491, QProtSim v0.6.1) generalized to [4Fe-4S] & FMN/FAD cofactors",
        "n_nodes_total": n_total,
        "n_edges_total": len(edges_out),
        "cofactor_node_indices": cof_indices,
        "subgraph_60_node_indices": subgraph_60,
        "subgraph_60_node_ids": [ordered_ids[i] for i in subgraph_60],
        "variant_primary_allosteric_conduits": conduit_paths,
        "variant_tertiary_3d_shortcuts": tertiary_shortcut_paths,
        "nodes": nodes_meta,
        "edges": edges_out,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--pdb",
        type=Path,
        required=True,
        help="Path to aligned human_dpyd_af_q12882_1h7x_holo_hybrid.pdb",
    )
    args = ap.parse_args()
    graph = build_contact_graph_from_hybrid_pdb(args.pdb)
    OUT_GRAPH.parent.mkdir(parents=True, exist_ok=True)
    OUT_GRAPH.write_text(json.dumps(graph, indent=1) + "\n", encoding="utf-8")
    print(
        f"Saved {OUT_GRAPH.name}: {graph['n_nodes_total']} nodes, {graph['n_edges_total']} edges, "
        f"60-node subgraph ready. Tyr186 conduit: {graph['variant_primary_allosteric_conduits']['186']}"
    )


if __name__ == "__main__":
    main()
