#!/usr/bin/env python3
"""
Assemble the experimental + full-length human CYP2C19 Compound I holo hybrid structure
(`PDB 4GQS` 2.87 A Chain A + `AlphaFold AF-P33261-F1-v6` 490 residues + `HEM-501` + distal ferryl-oxo
`OXO-502` at 1.630 A trans to proximal `Cys435 SG` + active-site ligand `0XV-503`), export the compact
12 A `QM/MM` pocket into `sources/cyp2c19-4gqs-heme/`, and build the deterministic `493`-node holo
contact matrix + exact Kirchhoff Laplacian conductance vector (`PYTHONHASHSEED`-invariant integer nodes).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "sources" / "cyp2c19-4gqs-heme"
DEFAULT_ARTIFACT_STRUCT_DIR = Path(
    "/Users/openclaw/.gemini/antigravity/brain/4bb6f2c5-0b67-4df6-bc2e-7696fccaba61/cyp2c19_structures"
)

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
    "HEM": (616.49, 1.5, 19.2),  # Protoporphyrin IX containing Fe (Z=26)
    "OXO": (16.00, -1.2, 18.0),  # Ferryl-oxo Compound I oxygen [Fe(IV)=O]
    "0XV": (280.32, 2.1, 15.4),  # Bound active-site substrate proxy in 4GQS
}

POS_CHARGE_RES = {"ARG", "LYS", "HIS"}
NEG_CHARGE_RES = {"ASP", "GLU"}
COFACTOR_IDS = ["HEM-501", "OXO-502", "0XV-503"]


def parse_af_mmcif_atoms(cif_path: Path) -> list[dict[str, Any]]:
    """Parse ATOM records from AlphaFold mmCIF file AF-P33261-F1-model_v6.cif."""
    atoms: list[dict[str, Any]] = []
    lines = cif_path.read_text(encoding="utf-8").splitlines()
    col_names: list[str] = []
    in_atom_loop = False
    for idx, line in enumerate(lines):
        s = line.strip()
        if s == "loop_":
            col_names = []
            in_atom_loop = False
            continue
        if s.startswith("_atom_site."):
            col_names.append(s.split(".", 1)[1])
            in_atom_loop = True
            continue
        if in_atom_loop and col_names:
            if not (s.startswith("ATOM ") or s.startswith("HETATM ")):
                if s.startswith("#") or s.startswith("_"):
                    in_atom_loop = False
                continue
            parts = s.split()
            if len(parts) < len(col_names):
                continue
            rec = dict(zip(col_names, parts))
            if rec.get("group_PDB") != "ATOM":
                continue
            elem = rec.get("type_symbol", "C").upper()
            if elem == "H":
                continue
            atoms.append(
                {
                    "atom_name": rec["label_atom_id"],
                    "res_name": rec["label_comp_id"],
                    "res_seq": int(rec["label_seq_id"]),
                    "elem": elem,
                    "xyz": np.array(
                        [float(rec["Cartn_x"]), float(rec["Cartn_y"]), float(rec["Cartn_z"])],
                        dtype=np.float64,
                    ),
                    "plddt": float(rec.get("B_iso_or_equiv", 90.0)),
                }
            )
    return atoms


def parse_4gqs_chain_a(pdb_path: Path) -> tuple[dict[int, np.ndarray], list[dict[str, Any]], list[dict[str, Any]]]:
    """Extract Chain A CA coordinates, HEM-501 atoms, and 0XV-502 substrate atoms from PDB 4GQS."""
    ca_4gqs: dict[int, np.ndarray] = {}
    hem_atoms: list[dict[str, Any]] = []
    sub_atoms: list[dict[str, Any]] = []
    chain_a_protein: list[dict[str, Any]] = []
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if len(line) < 54 or line[21] != "A":
            continue
        if line.startswith("ATOM  "):
            an = line[12:16].strip()
            rn = line[17:20].strip()
            rs = int(line[22:26])
            elem = (line[76:78].strip().upper() or an[0].upper())
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
            bf = float(line[60:66]) if len(line) >= 66 else 40.0
            if an == "CA":
                ca_4gqs[rs] = xyz
            chain_a_protein.append(
                {"atom_name": an, "res_name": rn, "res_seq": rs, "elem": elem, "xyz": xyz, "bfac": bf}
            )
        elif line.startswith("HETATM"):
            rn = line[17:20].strip()
            rs = int(line[22:26])
            an = line[12:16].strip()
            elem = "FE" if an.upper().startswith("FE") else (line[76:78].strip().upper() or an[0].upper())
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
            bf = float(line[60:66]) if len(line) >= 66 else 44.0
            if rn == "HEM" and rs == 501:
                hem_atoms.append(
                    {"atom_name": an, "res_name": "HEM", "res_seq": 501, "elem": elem, "xyz": xyz, "bfac": bf}
                )
            elif rn == "0XV" and rs == 502:
                sub_atoms.append(
                    {"atom_name": an, "res_name": "0XV", "res_seq": 503, "elem": elem, "xyz": xyz, "bfac": bf}
                )
    return ca_4gqs, hem_atoms, sub_atoms, chain_a_protein


def kabsch_superpose(mobile_pts: np.ndarray, target_pts: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Rigid-body Kabsch alignment mapping mobile_pts onto target_pts."""
    c_mob = np.mean(mobile_pts, axis=0)
    c_tgt = np.mean(target_pts, axis=0)
    p = mobile_pts - c_mob
    q = target_pts - c_tgt
    h = p.T @ q
    u, _, vt = np.linalg.svd(h)
    d = np.linalg.det(vt.T @ u.T)
    s = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    rot = (vt.T @ s @ u.T).T  # x_aligned = (x - c_mob) @ rot + c_tgt
    aligned = p @ rot + c_tgt
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target_pts) ** 2, axis=1))))
    return rot, c_mob, c_tgt, rmsd


def format_pdb_line(
    rec_type: str,
    serial: int,
    atom_name: str,
    res_name: str,
    chain_id: str,
    res_seq: int,
    xyz: np.ndarray,
    bfac: float,
    elem: str,
) -> str:
    an_fmt = f" {atom_name:<3s}" if len(atom_name) < 4 and len(elem) == 1 else f"{atom_name:<4s}"
    return (
        f"{rec_type:<6s}{serial:5d} {an_fmt} {res_name:>3s} {chain_id:1s}{res_seq:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00{bfac:6.2f}          {elem:>2s}"
    )


def compute_kirchhoff_conductance(
    n_total: int,
    edges_out: list[list[float]],
    sink_indices: list[int],
) -> np.ndarray:
    """Exact Kirchhoff effective conductance C_eff(i -> sinks) from graph Laplacian L = D - K."""
    lap = np.zeros((n_total, n_total), dtype=np.float64)
    for e in edges_out:
        u, v, w = int(e[0]), int(e[1]), float(e[2])
        lap[u, v] -= w
        lap[v, u] -= w
        lap[u, u] += w
        lap[v, v] += w
    pinv = np.linalg.pinv(lap, rcond=1e-12)
    cond = np.zeros(n_total, dtype=np.float64)
    for i in range(n_total):
        if i in sink_indices:
            cond[i] = 1.0
            continue
        best_c = 0.0
        for s in sink_indices:
            r_eff = max(float(pinv[i, i] + pinv[s, s] - 2.0 * pinv[i, s]), 1e-6)
            best_c = max(best_c, 1.0 / r_eff)
        cond[i] = best_c
    return cond


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--struct-dir", type=Path, default=DEFAULT_ARTIFACT_STRUCT_DIR)
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cif_path = args.struct_dir / "AF-P33261-F1-model_v6.cif"
    pdb_4gqs = args.struct_dir / "4gqs.pdb"

    af_atoms = parse_af_mmcif_atoms(cif_path)
    ca_4gqs, hem_atoms, sub_atoms, chain_a_protein = parse_4gqs_chain_a(pdb_4gqs)

    af_ca = {a["res_seq"]: a["xyz"] for a in af_atoms if a["atom_name"] == "CA"}
    shared_res = sorted(set(af_ca).intersection(ca_4gqs))
    mob = np.array([af_ca[r] for r in shared_res], dtype=np.float64)
    tgt = np.array([ca_4gqs[r] for r in shared_res], dtype=np.float64)
    rot, c_mob, c_tgt, kabsch_rmsd = kabsch_superpose(mob, tgt)

    for a in af_atoms:
        a["xyz"] = (a["xyz"] - c_mob) @ rot + c_tgt

    # Locate Fe (HEM-501), pyrrole N plane, and aligned Cys435 SG to construct Compound I ferryl-oxo [Fe(IV)=O]
    fe_atom = next(a for a in hem_atoms if a["elem"] == "FE")
    fe_xyz = fe_atom["xyz"]
    cys435_sg = next(a["xyz"] for a in af_atoms if a["res_seq"] == 435 and a["atom_name"] == "SG")
    cys435_sg_4gqs = next(
        a["xyz"] for a in chain_a_protein if a["res_seq"] == 435 and a["atom_name"] == "SG"
    )
    # Distal Fe=O vector trans to experimental Cys435 SG (1.630 A canonical Compound I ferryl-oxo bond)
    distal_vec = fe_xyz - cys435_sg_4gqs
    distal_unit = distal_vec / float(np.linalg.norm(distal_vec))
    oxo_xyz = fe_xyz + 1.630 * distal_unit
    oxo_atom = {
        "atom_name": "O1",
        "res_name": "OXO",
        "res_seq": 502,
        "elem": "O",
        "xyz": oxo_xyz,
        "bfac": 98.5,
    }

    # Write full 490-residue + HEM-501 + OXO-502 + 0XV-503 holo PDB
    holo_pdb_path = args.struct_dir / "human_cyp2c19_af_p33261_4gqs_compound1_holo.pdb"
    lines_out = [
        "REMARK   1 HUMAN CYP2C19 (AF-P33261-F1-v6 + PDB 4GQS HEME COMPOUND I [Fe(IV)=O])",
        f"REMARK   2 KABSCH_CA_RMSD_A {kabsch_rmsd:.4f} ACROSS {len(shared_res)} SHARED RESIDUES",
        f"REMARK   3 FE_CYS435_SG_4GQS_A {float(np.linalg.norm(fe_xyz - cys435_sg_4gqs)):.4f}",
        f"REMARK   4 FE_CYS435_SG_AF_ALIGNED_A {float(np.linalg.norm(fe_xyz - cys435_sg)):.4f}",
        "REMARK   5 FE_OXO_COMPOUND_I_A 1.6300",
    ]
    serial = 1
    for a in af_atoms:
        lines_out.append(
            format_pdb_line("ATOM", serial, a["atom_name"], a["res_name"], "A", a["res_seq"], a["xyz"], a["plddt"], a["elem"])
        )
        serial += 1
    for a in hem_atoms:
        lines_out.append(
            format_pdb_line("HETATM", serial, a["atom_name"], "HEM", "A", 501, a["xyz"], a["bfac"], a["elem"])
        )
        serial += 1
    lines_out.append(
        format_pdb_line("HETATM", serial, oxo_atom["atom_name"], "OXO", "A", 502, oxo_atom["xyz"], oxo_atom["bfac"], "O")
    )
    serial += 1
    for a in sub_atoms:
        lines_out.append(
            format_pdb_line("HETATM", serial, a["atom_name"], "0XV", "A", 503, a["xyz"], a["bfac"], a["elem"])
        )
        serial += 1
    lines_out.append("END")
    holo_pdb_path.write_text("\n".join(lines_out) + "\n", encoding="utf-8")

    # Export 14.0 A pocket files around Fe for air-gapped Modal QM/MM
    pocket_4gqs_lines = []
    s_idx = 1
    pocket_res_4gqs = {
        a["res_seq"] for a in chain_a_protein if float(np.linalg.norm(a["xyz"] - fe_xyz)) <= 14.0
    }
    for a in chain_a_protein:
        if a["res_seq"] in pocket_res_4gqs:
            pocket_4gqs_lines.append(
                format_pdb_line("ATOM", s_idx, a["atom_name"], a["res_name"], "A", a["res_seq"], a["xyz"], a["bfac"], a["elem"])
            )
            s_idx += 1
    for a in hem_atoms:
        pocket_4gqs_lines.append(
            format_pdb_line("HETATM", s_idx, a["atom_name"], "HEM", "A", 501, a["xyz"], a["bfac"], a["elem"])
        )
        s_idx += 1
    pocket_4gqs_lines.append(
        format_pdb_line("HETATM", s_idx, "O1", "OXO", "A", 502, oxo_xyz, 98.5, "O")
    )
    s_idx += 1
    for a in sub_atoms:
        pocket_4gqs_lines.append(
            format_pdb_line("HETATM", s_idx, a["atom_name"], "0XV", "A", 503, a["xyz"], a["bfac"], a["elem"])
        )
        s_idx += 1
    pocket_4gqs_lines.append("END")
    (OUT_DIR / "4gqs_heme_pocket_chainA.pdb").write_text("\n".join(pocket_4gqs_lines) + "\n", encoding="utf-8")

    pocket_af_lines = []
    s_idx = 1
    pocket_res_af = {a["res_seq"] for a in af_atoms if float(np.linalg.norm(a["xyz"] - fe_xyz)) <= 14.0}
    for a in af_atoms:
        if a["res_seq"] in pocket_res_af:
            pocket_af_lines.append(
                format_pdb_line("ATOM", s_idx, a["atom_name"], a["res_name"], "A", a["res_seq"], a["xyz"], a["plddt"], a["elem"])
            )
            s_idx += 1
    for a in hem_atoms:
        pocket_af_lines.append(
            format_pdb_line("HETATM", s_idx, a["atom_name"], "HEM", "A", 501, a["xyz"], a["bfac"], a["elem"])
        )
        s_idx += 1
    pocket_af_lines.append(
        format_pdb_line("HETATM", s_idx, "O1", "OXO", "A", 502, oxo_xyz, 98.5, "O")
    )
    pocket_af_lines.append("END")
    (OUT_DIR / "af_p33261_heme_aligned_pocket.pdb").write_text("\n".join(pocket_af_lines) + "\n", encoding="utf-8")

    # Export per-residue metadata JSON (all 490 residues: CA xyz, pLDDT, min distance to HEM-501/OXO-502)
    hem_oxo_xyz = np.array([a["xyz"] for a in hem_atoms] + [oxo_xyz], dtype=np.float64)
    res_grouped: dict[int, list[dict[str, Any]]] = {}
    for a in af_atoms:
        res_grouped.setdefault(a["res_seq"], []).append(a)

    aligned_res_summary: dict[str, Any] = {}
    for rs in sorted(res_grouped):
        ratoms = res_grouped[rs]
        rxyz = np.array([x["xyz"] for x in ratoms], dtype=np.float64)
        dmin_heme = float(np.min(np.linalg.norm(rxyz[:, None, :] - hem_oxo_xyz[None, :, :], axis=-1)))
        d_fe = float(np.min(np.linalg.norm(rxyz - fe_xyz[None, :], axis=-1)))
        ca_entry = next((x for x in ratoms if x["atom_name"] == "CA"), ratoms[0])
        aligned_res_summary[str(rs)] = {
            "res_seq": rs,
            "res_name": ratoms[0]["res_name"],
            "plddt": round(float(ca_entry["plddt"]), 2),
            "ca_xyz": [round(float(v), 3) for v in ca_entry["xyz"]],
            "min_dist_heme_oxo_a": round(dmin_heme, 3),
            "min_dist_fe_a": round(d_fe, 3),
        }
    (OUT_DIR / "human_cyp2c19_p33261_aligned_residues.json").write_text(
        json.dumps(aligned_res_summary, indent=2), encoding="utf-8"
    )

    # Build full 493-node holo contact graph & Kirchhoff conductance vector
    nodes_atoms: dict[str, list[tuple[str, str, np.ndarray]]] = {
        "HEM-501": [(a["atom_name"], a["elem"], a["xyz"]) for a in hem_atoms],
        "OXO-502": [("O1", "O", oxo_xyz)],
        "0XV-503": [(a["atom_name"], a["elem"], a["xyz"]) for a in sub_atoms],
    }
    node_resname: dict[str, str] = {"HEM-501": "HEM", "OXO-502": "OXO", "0XV-503": "0XV"}
    node_plddt: dict[str, float] = {"HEM-501": 99.0, "OXO-502": 99.0, "0XV-503": 96.0}
    for rs in sorted(res_grouped):
        nid = str(rs)
        nodes_atoms[nid] = [(a["atom_name"], a["elem"], a["xyz"]) for a in res_grouped[rs]]
        node_resname[nid] = res_grouped[rs][0]["res_name"]
        node_plddt[nid] = float(aligned_res_summary[nid]["plddt"])

    ordered_ids = list(COFACTOR_IDS) + [str(r) for r in sorted(res_grouped)]
    n_total = len(ordered_ids)
    centroids = np.array(
        [np.mean([a[2] for a in nodes_atoms[nid]], axis=0) for nid in ordered_ids],
        dtype=np.float64,
    )
    d_cent = np.linalg.norm(centroids[:, None, :] - centroids[None, :, :], axis=-1)
    neighbor_counts = np.sum((d_cent > 0.1) & (d_cent <= 10.0), axis=1).astype(np.float64)
    alpha_arr = np.clip(1.0 - (neighbor_counts - 3.0) / 21.0, 0.03, 0.95)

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

        near_js = np.where((d_cent[i] <= 16.0) & (np.arange(n_total) > i))[0]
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

            k_bb = 1.0 if (is_res_i and is_res_j and abs(int(nid_i) - int(nid_j)) == 1) else 0.0
            k_ss = 0.0
            for ai_idx, (an_a, el_a) in enumerate(zip(aname_i, elem_i)):
                for aj_idx, (an_b, el_b) in enumerate(zip(aname_j, elem_j)):
                    dab = float(dmat[ai_idx, aj_idx])
                    if an_a == "SG" and an_b == "SG" and dab <= 2.3:
                        k_ss = 1.0
                    elif ((el_a == "FE" and el_b in ("S", "O", "N")) or (el_b == "FE" and el_a in ("S", "O", "N"))) and dab <= 2.75:
                        k_ss = 1.0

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

            u_salt = 0.0
            opp_charge = (rn_i in POS_CHARGE_RES and rn_j in NEG_CHARGE_RES) or (
                rn_i in NEG_CHARGE_RES and rn_j in POS_CHARGE_RES
            ) or ("HEM" in (rn_i, rn_j) and (rn_i in POS_CHARGE_RES or rn_j in POS_CHARGE_RES))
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

            close_vdw = dmat[dmat <= 4.0]
            u_vdw = float(np.sum((3.5 / np.maximum(close_vdw, 1.4)) ** 2)) / 8.0 if close_vdw.size > 0 else 0.0
            k_vdw = 1.0 - math.exp(-u_vdw) if u_vdw > 0.0 else 0.0

            s_ij = 1.00 * k_bb + 1.00 * k_ss + 0.50 * k_hb + 0.40 * k_salt + 0.05 * k_vdw
            if s_ij > 1e-6:
                raw_edges.append((i, j_int, s_ij, dmin))
                k_sum[i] += s_ij
                k_sum[j_int] += s_ij

    masses = np.zeros(n_total, dtype=np.float64)
    p_start = np.zeros(n_total, dtype=np.float64)
    rt_298 = 8.314462618e-3 * 298.0
    for i, nid in enumerate(ordered_ids):
        rn = node_resname[nid]
        m_val, h_val, dg_val = COFACTOR_PROPS.get(rn) or AA_QPROTSIM_PROPS.get(rn, (120.0, 0.0, 10.0))
        masses[i] = m_val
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
    edges_out = [
        [i, j, round(kt / max_kt, 6), round(s_ij, 5), round(dmin, 3)]
        for (i, j, s_ij, kt, dmin) in k_tilde_list
    ]
    cond_to_heme = compute_kirchhoff_conductance(n_total, edges_out, sink_indices=[0, 1])

    graph_payload = {
        "schema": "text2wetlab-cyp2c19-493node-holo-contact-graph-v2.3",
        "pdb_id": "4GQS",
        "alphafold_id": "AF-P33261-F1-v6",
        "uniprot_id": "P33261",
        "kabsch_ca_rmsd_a": round(kabsch_rmsd, 4),
        "shared_ca_residues": len(shared_res),
        "fe_xyz": [round(float(v), 3) for v in fe_xyz],
        "oxo_compound1_xyz": [round(float(v), 3) for v in oxo_xyz],
        "fe_cys435_sg_4gqs_dist_a": round(float(np.linalg.norm(fe_xyz - cys435_sg_4gqs)), 4),
        "fe_cys435_sg_af_aligned_dist_a": round(float(np.linalg.norm(fe_xyz - cys435_sg)), 4),
        "fe_oxo_dist_a": 1.63,
        "n_nodes": n_total,
        "n_edges": len(edges_out),
        "ordered_node_ids": ordered_ids,
        "node_resnames": [node_resname[nid] for nid in ordered_ids],
        "node_plddt": [round(node_plddt[nid], 2) for nid in ordered_ids],
        "alpha_exposure": [round(float(x), 4) for x in alpha_arr],
        "p_start": [round(float(x), 6) for x in p_start],
        "kirchhoff_conductance_to_compound1": [round(float(x), 6) for x in cond_to_heme],
        "edges": edges_out,
    }
    (OUT_DIR / "cyp2c19_493node_holo_contact_graph.json").write_text(
        json.dumps(graph_payload, indent=2), encoding="utf-8"
    )
    (OUT_DIR / "record.json").write_text(
        json.dumps(
            {
                "source_id": "cyp2c19-4gqs-heme",
                "title": "Structure of Human Microsomal Cytochrome P450 (CYP) 2C19 (PDB 4GQS + AF-P33261-F1 Compound I)",
                "pmid": "23118231",
                "pdb_id": "4GQS",
                "uniprot_id": "P33261",
                "clinical_guideline": "NICE DG59 (July 2024) & CPIC CYP2C19-Clopidogrel (PMID:35034351)",
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "status": "ok",
                "kabsch_ca_rmsd_a": round(kabsch_rmsd, 4),
                "shared_ca_residues": len(shared_res),
                "fe_cys435_sg_4gqs_a": round(float(np.linalg.norm(fe_xyz - cys435_sg_4gqs)), 4),
                "fe_cys435_sg_af_a": round(float(np.linalg.norm(fe_xyz - cys435_sg)), 4),
                "n_nodes": n_total,
                "n_edges": len(edges_out),
            }
        )
    )


if __name__ == "__main__":
    main()
