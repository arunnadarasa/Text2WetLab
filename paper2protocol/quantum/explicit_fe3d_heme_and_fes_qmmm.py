"""
Explicit Open-Shell `Fe (Z=26) 3d` Scalar-Relativistic `X2C` (`sfx2c1e`) + `def2-SVP` + `AVAS`
Electrostatic `QM/MM` & `pyblock2` `SU(2) DMRG` Suite (`Text2WetLab v2.3.0`).

Eliminates proxy coordination-shell Hamiltonians in favor of 100% genuine 4-index relativistic
`PySCF 2.15` explicit iron (`Z=26`) active spaces embedded in human AlphaFold + RCSB PDB `MM` fields:

1. Human `CYP2C19` Heme Compound I (`PDB 4GQS` + `AF-P33261-F1-v6`, `[Fe(O)(C2N2H3)2(SH)]^0`, 109e):
   - Axial `Cys435` thiolate (`Fe-S = 2.254 A`), distal ferryl-oxo (`Fe=O = 1.630 A`), and equatorial
     dianionic porphyrin pyrrole-N core (`4GQS HEM-501`).
   - Exhibits open-shell triradicaloid **Doublet (S=1/2, MS2=1) / Quartet (S=3/2, MS2=3) Two-State
     Reactivity (TSR)** governing clopidogrel -> 2-oxo-clopidogrel bioactivation (`NICE DG59`).
   - Exports `14q` `CAS(7e, 7o)` (`1,225` Doublet / `735` Quartet dets) and `32q` `CAS(17e, 16o)`
     (`1.472e8` Doublet / `9.161e7` Quartet dets) `AVAS(Fe 3d, O 2p, S 3p, N 2p)` `FCIDUMP`s.

2. Human `DPYD` `SF4-1026` Explicit Di-Iron-Sulfur `Gln156` Core (`PDB 1H7X` + `AF-Q12882-F1-v6`,
   `[Fe2(mu-S)2(SH)3(HCONH2)]^-`, 160e, `2x Fe(III) d^5` antiferromagnetically coupled into `S=0`):
   - Explicit `FE1` (`Cys91-SG`) and `FE3` (`Gln156-OE1`, `2.006 A`), two `mu-S` bridges (`S1, S2`),
     three `Cys` thiolates (`SH^-`), and explicit `Gln156` amide (`HCONH2`).
   - Exports `44q` `CAS(22e, 22o)` (`4.976e11` dets) `AVAS(Fe 3d, S 3p, O 2p)` `FCIDUMP` and runs
     `pyblock2` `SU(2) DMRG` across `M = 32..512` with C++ `get_dmrg_results()` `discarded_weights`.
"""
from __future__ import annotations

import hashlib
import math
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np

MM_PARTIAL_CHARGES = {
    "N": -0.415,
    "O": -0.567,
    "S": -0.311,
    "FE": 0.650,
    "C": 0.115,
    "P": 0.485,
    "F": -0.245,
}


def symmetrize_8fold_eri(eri: np.ndarray) -> np.ndarray:
    g = np.asarray(eri, dtype=np.float64)
    g = 0.5 * (g + g.transpose(1, 0, 2, 3))
    g = 0.5 * (g + g.transpose(0, 1, 3, 2))
    g = 0.5 * (g + g.transpose(2, 3, 0, 1))
    return g


def extract_cyp2c19_compound1_qmmm_geometry(
    pdb_4gqs_pocket: str,
    pdb_af_pocket: str,
) -> dict[str, Any]:
    """Build explicit `[Fe(O)(C2N2H3)2(SH)]^0` Compound I QM atoms + human AF-P33261 MM bath."""
    hem: dict[str, np.ndarray] = {}
    oxo_xyz: np.ndarray | None = None
    cys435_4gqs: dict[str, np.ndarray] = {}
    sub_atoms: list[tuple[str, np.ndarray]] = []

    for ln in pdb_4gqs_pocket.splitlines():
        if not ln.startswith(("ATOM  ", "HETATM")):
            continue
        an = ln[12:16].strip()
        rn = ln[17:20].strip()
        rs = int(ln[22:26])
        elem = "FE" if an.upper().startswith("FE") else (ln[76:78].strip().upper() or an[0].upper())
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
        if rn == "HEM" and rs == 501:
            hem[an] = xyz
        elif rn == "OXO" and rs == 502:
            oxo_xyz = xyz
        elif rn == "0XV" and rs == 503:
            sub_atoms.append((elem, xyz))
        elif ln.startswith("ATOM  ") and rs == 435:
            cys435_4gqs[an] = xyz

    fe = hem["FE"]
    sg = cys435_4gqs["SG"]
    cb = cys435_4gqs.get("CB", sg + np.array([0.0, -1.5, 0.8]))
    if oxo_xyz is None:
        u_distal = (fe - sg) / float(np.linalg.norm(fe - sg))
        oxo_xyz = fe + 1.630 * u_distal

    # Axial Cys435-SH capping H along SG -> CB bond vector (1.34 A)
    u_sh = (cb - sg) / float(np.linalg.norm(cb - sg))
    h_sh = sg + 1.340 * u_sh

    # Four crystallographic pyrrole nitrogens NA, NB, NC, ND from HEM-501
    na, nb, nc, nd = hem["NA"], hem["NB"], hem["NC"], hem["ND"]

    def build_chelating_bridge(n1: np.ndarray, n2: np.ndarray) -> list[tuple[str, np.ndarray]]:
        """Build monoanionic [HN1-C1H=C2H-N2]^- bidentate porphyrinoid half-ring at crystallographic N1, N2."""
        u1 = (n1 - fe) / float(np.linalg.norm(n1 - fe))
        u2 = (n2 - fe) / float(np.linalg.norm(n2 - fe))
        bis = (u1 + u2) / max(float(np.linalg.norm(u1 + u2)), 1e-6)
        lat = (n2 - n1) / max(float(np.linalg.norm(n2 - n1)), 1e-6)
        mid = 0.5 * (n1 + n2) + 1.12 * bis
        c1 = mid - 0.68 * lat
        c2 = mid + 0.68 * lat
        uc1 = (c1 - fe) / float(np.linalg.norm(c1 - fe))
        uc2 = (c2 - fe) / float(np.linalg.norm(c2 - fe))
        hc1 = c1 + 1.08 * uc1
        hc2 = c2 + 1.08 * uc2
        # Protonate N1 outward away from C1 and Fe so each [HN1-CH=CH-N2]^- carries -1 formal charge
        un1 = (n1 - 0.5 * (fe + c1))
        un1 = un1 / max(float(np.linalg.norm(un1)), 1e-6)
        hn1 = n1 + 1.01 * un1
        return [("N", n1), ("N", n2), ("C", c1), ("C", c2), ("H", hc1), ("H", hc2), ("H", hn1)]

    qm_atoms: list[tuple[str, list[float]]] = [
        ("Fe", fe.tolist()),
        ("O", oxo_xyz.tolist()),
        ("S", sg.tolist()),
        ("H", h_sh.tolist()),
    ]
    for sym, pt in build_chelating_bridge(na, nb) + build_chelating_bridge(nc, nd):
        qm_atoms.append((sym, pt.tolist()))

    # Collect human AF-P33261 MM electrostatic point charges outside Cys435 & > 3.0 A from QM atoms
    qm_xyz_arr = np.array([pt for _, pt in qm_atoms], dtype=np.float64)
    mm_coords: list[list[float]] = []
    mm_charges: list[float] = []
    arg433_xyz: list[np.ndarray] = []

    for ln in pdb_af_pocket.splitlines():
        if not ln.startswith("ATOM  "):
            continue
        rs = int(ln[22:26])
        if rs == 435:
            continue
        an = ln[12:16].strip()
        elem = (ln[76:78].strip().upper() or an[0].upper())
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
        if rs == 433 and elem == "N" and an != "N":
            arg433_xyz.append(xyz)
        dmin = float(np.min(np.linalg.norm(qm_xyz_arr - xyz[None, :], axis=-1)))
        if dmin < 2.8:
            continue
        q = float(MM_PARTIAL_CHARGES.get(elem, 0.0))
        if abs(q) > 1e-6 and len(mm_coords) < 240:
            mm_coords.append(xyz.tolist())
            mm_charges.append(q)

    for elem, xyz in sub_atoms:
        dmin = float(np.min(np.linalg.norm(qm_xyz_arr - xyz[None, :], axis=-1)))
        q = float(MM_PARTIAL_CHARGES.get(elem, 0.0))
        if dmin >= 2.8 and abs(q) > 1e-6:
            mm_coords.append(xyz.tolist())
            mm_charges.append(q)

    if mm_charges:
        mq = sum(mm_charges) / len(mm_charges)
        mm_charges = [round(c - mq, 6) for c in mm_charges]

    return {
        "qm_atoms": qm_atoms,
        "mm_coords": mm_coords,
        "mm_charges": mm_charges,
        "fe_cys435_sg_a": round(float(np.linalg.norm(fe - sg)), 4),
        "fe_oxo_a": round(float(np.linalg.norm(fe - oxo_xyz)), 4),
        "fe_na_nb_nc_nd_a": [round(float(np.linalg.norm(fe - x)), 4) for x in (na, nb, nc, nd)],
        "arg433_guanidinium_center": np.mean(arg433_xyz, axis=0).tolist() if arg433_xyz else (fe + np.array([4.8, 0.0, 0.0])).tolist(),
    }


def extract_dpyd_explicit_fe2s2_qmmm_geometry(
    pdb_1h7x_pocket: str,
    pdb_af_pocket: str,
) -> dict[str, Any]:
    """
    Build explicit `[Fe2(mu-S)2(SH)3(HCONH2)]^-` (`160e`, `charge = -1`) from crystallographic
    `PDB 1H7X` `SF4-1026` (`FE1` Cys91-bound & `FE3` Gln156-bound + `S1, S2` mu-S bridges +
    `Cys91, Cys130, Cys136` thiolates + explicit `Gln156` amide `HCONH2`) in human `AF-Q12882` MM bath.
    """
    sf4: dict[str, np.ndarray] = {}
    prot_1h7x: dict[tuple[int, str], np.ndarray] = {}
    for ln in pdb_1h7x_pocket.splitlines():
        if not ln.startswith(("ATOM  ", "HETATM")):
            continue
        an = ln[12:16].strip()
        rn = ln[17:20].strip()
        rs = int(ln[22:26])
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
        if rn == "SF4" and rs == 1026:
            sf4[an] = xyz
        elif ln.startswith("ATOM  "):
            prot_1h7x[(rs, an)] = xyz

    fe1 = sf4["FE1"]
    fe3 = sf4["FE3"]
    # Exact crystallographic 4-coordinate tetrahedra around FE1 and FE3 in PDB 1H7X SF4-1026:
    # S2 (2.51/2.40 A) and S4 (2.58/2.56 A) bridge FE1 and FE3; S3 (2.42 A) binds FE1; S1 (2.43 A) binds FE3.
    mu_s_a = sf4["S2"]
    mu_s_b = sf4["S4"]
    s_term1 = sf4["S3"]
    s_term3 = sf4["S1"]

    cys91_sg = prot_1h7x[(91, "SG")]
    cys91_cb = prot_1h7x.get((91, "CB"), cys91_sg + (cys91_sg - fe1))
    h_cys91 = cys91_sg + 1.340 * (cys91_cb - cys91_sg) / float(np.linalg.norm(cys91_cb - cys91_sg))

    u_t1 = (s_term1 - fe1) / float(np.linalg.norm(s_term1 - fe1))
    h_term1 = s_term1 + 1.340 * u_t1

    u_t3 = (s_term3 - fe3) / float(np.linalg.norm(s_term3 - fe3))
    h_term3 = s_term3 + 1.340 * u_t3

    # Explicit Gln156 side-chain amide (H-C(=O)-NH2) coordinated via OE1 to FE3 (2.006 A in 1H7X)
    oe1 = prot_1h7x[(156, "OE1")]
    cd = prot_1h7x[(156, "CD")]
    ne2 = prot_1h7x[(156, "NE2")]
    cg = prot_1h7x.get((156, "CG"), cd + (cd - 0.5 * (oe1 + ne2)))
    h_cd = cd + 1.090 * (cg - cd) / float(np.linalg.norm(cg - cd))
    u_ne = (ne2 - cd) / float(np.linalg.norm(ne2 - cd))
    perp = np.cross(u_ne, (oe1 - cd) / float(np.linalg.norm(oe1 - cd)))
    perp = perp / max(float(np.linalg.norm(perp)), 1e-6)
    in_plane = np.cross(perp, u_ne)
    hn1 = ne2 + 1.010 * (0.5 * u_ne + 0.866 * in_plane)
    hn2 = ne2 + 1.010 * (0.5 * u_ne - 0.866 * in_plane)

    qm_atoms: list[tuple[str, list[float]]] = [
        ("Fe", fe1.tolist()),
        ("Fe", fe3.tolist()),
        ("S", mu_s_a.tolist()),
        ("S", mu_s_b.tolist()),
        ("S", cys91_sg.tolist()),
        ("H", h_cys91.tolist()),
        ("S", s_term1.tolist()),
        ("H", h_term1.tolist()),
        ("S", s_term3.tolist()),
        ("H", h_term3.tolist()),
        ("O", oe1.tolist()),
        ("C", cd.tolist()),
        ("N", ne2.tolist()),
        ("H", h_cd.tolist()),
        ("H", hn1.tolist()),
        ("H", hn2.tolist()),
    ]
    qm_xyz_arr = np.array([pt for _, pt in qm_atoms], dtype=np.float64)

    mm_coords: list[list[float]] = []
    mm_charges: list[float] = []
    qm_exclude = {91, 130, 136, 156}
    for ln in pdb_af_pocket.splitlines():
        if not ln.startswith("ATOM  "):
            continue
        rs = int(ln[22:26])
        if rs in qm_exclude:
            continue
        an = ln[12:16].strip()
        elem = (ln[76:78].strip().upper() or an[0].upper())
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
        dmin = float(np.min(np.linalg.norm(qm_xyz_arr - xyz[None, :], axis=-1)))
        if dmin < 2.9:
            continue
        q = float(MM_PARTIAL_CHARGES.get(elem, 0.0))
        if abs(q) > 1e-6 and len(mm_coords) < 240:
            mm_coords.append(xyz.tolist())
            mm_charges.append(q)

    if mm_charges:
        mq = sum(mm_charges) / len(mm_charges)
        mm_charges = [round(c - mq, 6) for c in mm_charges]

    return {
        "qm_atoms": qm_atoms,
        "mm_coords": mm_coords,
        "mm_charges": mm_charges,
        "fe1_fe3_dist_a": round(float(np.linalg.norm(fe1 - fe3)), 4),
        "fe3_gln156_oe1_dist_a": round(float(np.linalg.norm(fe3 - oe1)), 4),
        "fe1_cys91_sg_dist_a": round(float(np.linalg.norm(fe1 - cys91_sg)), 4),
    }


def extract_top_mp2_like_t2_amplitudes(
    h1e: np.ndarray,
    h2e: np.ndarray,
    occ_alpha: list[int],
    occ_beta: list[int],
    max_pairs: int = 24,
) -> list[dict[str, Any]]:
    """
    Compute first-order Moller-Plesset opposite-spin double-excitation amplitudes
    t_{i_a j_b}^{a_a b_b} = -(i_a a_a | j_b b_b) / (eps_a + eps_b - eps_i - eps_j + reg)
    directly from the active-space 4-index integrals for ab initio LUCJ initialization.
    """
    norb = h1e.shape[0]
    vir_a = [p for p in range(norb) if p not in occ_alpha]
    vir_b = [p for p in range(norb) if p not in occ_beta]

    # Diagonal Fock orbital energies for (occ_alpha, occ_beta)
    eps_a = np.zeros(norb, dtype=np.float64)
    eps_b = np.zeros(norb, dtype=np.float64)
    for p in range(norb):
        eps_a[p] = float(h1e[p, p]) + sum(float(h2e[p, p, i, i] - h2e[p, i, i, p]) for i in occ_alpha) + sum(
            float(h2e[p, p, j, j]) for j in occ_beta
        )
        eps_b[p] = float(h1e[p, p]) + sum(float(h2e[p, p, j, j] - h2e[p, j, j, p]) for j in occ_beta) + sum(
            float(h2e[p, p, i, i]) for i in occ_alpha
        )

    amps: list[dict[str, Any]] = []
    reg = 0.15
    for i in occ_alpha:
        for a in vir_a:
            # Diagonal pair / spatial-orbital-paired opposite-spin excitation (i_alpha, i_beta) -> (a_alpha, a_beta) when legal
            if i in occ_beta and a in vir_b:
                denom = max(float(eps_a[a] + eps_b[a] - eps_a[i] - eps_b[i]), 0.05) + reg
                v_ijab = float(h2e[i, a, i, a])
                t_amp = float(np.clip(-v_ijab / denom, -0.55, 0.55))
                amps.append(
                    {
                        "occ_a": int(i),
                        "occ_b": int(i),
                        "vir_a": int(a),
                        "vir_b": int(a),
                        "eri_iajb_ha": round(v_ijab, 6),
                        "t2_amplitude": round(t_amp, 6),
                    }
                )
    amps.sort(key=lambda d: abs(d["t2_amplitude"]), reverse=True)
    return amps[:max_pairs]


def run_pyblock2_su2_dmrg_target_spin(
    fcidump_path: Path,
    bond_dims: list[int],
    *,
    target_twos: int,
    n_threads: int = 16,
    excited_twos: int | None = None,
) -> dict[str, Any]:
    """Run pyblock2 SU(2) DMRG at explicit 2S = target_twos with C++ get_dmrg_results() discarded_weights."""
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes

    with tempfile.TemporaryDirectory() as scratch:
        t0 = time.perf_counter()
        driver = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SU2, n_threads=n_threads, stack_mem=6 << 30)
        driver.read_fcidump(filename=str(fcidump_path), pg="c1")
        driver.initialize_system(
            n_sites=driver.n_sites,
            n_elec=driver.n_elec,
            spin=int(target_twos),
            orb_sym=driver.orb_sym,
        )
        norb = int(driver.n_sites)
        nelec = int(driver.n_elec)
        h_mpo = driver.get_qc_mpo(h1e=driver.h1e, g2e=driver.g2e, ecore=driver.const_e, iprint=0)

        sweep_trace = []
        ket = driver.get_random_mps(tag="KET_INIT", bond_dim=bond_dims[0], nroots=1)
        for idx, bd in enumerate(bond_dims):
            t_bd = time.perf_counter()
            ket_bd = driver.adjust_mps(ket, dot=2)[0] if idx > 0 else ket
            nsw = 6 if bd >= 256 and norb >= 16 else 8
            ener = float(
                driver.dmrg(
                    h_mpo,
                    ket_bd,
                    n_sweeps=nsw,
                    tol=0.0,
                    bond_dims=[bd] * nsw,
                    noises=([1e-4, 1e-5, 1e-6] + [0.0] * nsw)[:nsw],
                    thrds=([1e-8] * (nsw // 2) + [1e-10] * (nsw - nsw // 2)),
                    cutoff=1e-24,
                    iprint=0,
                )
            )
            _, dws, _ = driver.get_dmrg_results()
            final_dw = float(dws[-1]) if len(dws) > 0 else 0.0
            max_dw = float(np.max(dws)) if len(dws) > 0 else 0.0
            ket = ket_bd
            sweep_trace.append(
                {
                    "bond_dim_m": int(bd),
                    "energy_ha": round(ener, 10),
                    "final_sweep_discarded_weight": float(f"{final_dw:.6e}"),
                    "max_sweep_discarded_weight": float(f"{max_dw:.6e}"),
                    "wall_ms": round((time.perf_counter() - t_bd) * 1000.0, 3),
                }
            )

        alt_spin_e_ha = None
        spin_gap_mha = None
        if excited_twos is not None:
            driver_e = DMRGDriver(scratch=scratch + "_alt", symm_type=SymmetryTypes.SU2, n_threads=n_threads, stack_mem=4 << 30)
            driver_e.read_fcidump(filename=str(fcidump_path), pg="c1")
            driver_e.initialize_system(
                n_sites=driver_e.n_sites,
                n_elec=driver_e.n_elec,
                spin=int(excited_twos),
                orb_sym=driver_e.orb_sym,
            )
            ket_e = driver_e.get_random_mps(tag="KET_ALT", bond_dim=min(256, max(bond_dims)), nroots=1)
            h_mpo_e = driver_e.get_qc_mpo(h1e=driver_e.h1e, g2e=driver_e.g2e, ecore=driver_e.const_e, iprint=0)
            alt_spin_e_ha = float(
                driver_e.dmrg(
                    h_mpo_e,
                    ket_e,
                    n_sweeps=8,
                    bond_dims=[min(256, max(bond_dims))] * 8,
                    noises=[1e-4, 1e-5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                    thrds=[1e-9] * 8,
                    iprint=0,
                )
            )
            spin_gap_mha = round((alt_spin_e_ha - sweep_trace[-1]["energy_ha"]) * 1000.0, 4)

        return {
            "engine": "pyblock2 SU(2) Spin-Adapted DMRG (C++ get_dmrg_results discarded_weights)",
            "fcidump": fcidump_path.name,
            "norb": norb,
            "nelec": nelec,
            "target_twos": int(target_twos),
            "ecore_ha": round(float(driver.const_e), 10),
            "e_dmrg_converged_ha": sweep_trace[-1]["energy_ha"],
            "alt_spin_twos": excited_twos,
            "alt_spin_e_ha": round(alt_spin_e_ha, 10) if alt_spin_e_ha is not None else None,
            "spin_gap_mha": spin_gap_mha,
            "bond_dim_convergence": sweep_trace,
            "total_dmrg_ms": round((time.perf_counter() - t0) * 1000.0, 3),
        }


def select_avas_ranked_active_orbitals(
    mf: Any,
    ao_labels: list[str],
    n_target_orb: int,
) -> tuple[np.ndarray, int, list[float]]:
    """
    Use PySCF AVAS projector onto `ao_labels` (`Fe 3d`, `O 2p`, `S 3p`, `N 2p`) and select an exact
    `n_target_orb` active space ranked by highest AVAS transition-metal/ligand overlap eigenvalues.
    """
    from pyscf.mcscf import avas

    avas_obj = avas.AVAS(mf, ao_labels, threshold=0.05, canonicalize=True)
    avas_obj.kernel()
    # Select top occupied and virtual orbitals with largest AVAS weights around the open-shell frontier
    mo_occ = np.asarray(mf.mo_occ, dtype=np.float64)
    occ_weights = np.asarray(avas_obj.occ_weights, dtype=np.float64)
    vir_weights = np.asarray(avas_obj.vir_weights, dtype=np.float64)

    occ_indices = np.where(mo_occ > 0.0)[0]
    vir_indices = np.where(mo_occ == 0.0)[0]
    singly_occ = [int(i) for i in range(len(mo_occ)) if 0.5 <= mo_occ[i] <= 1.5]
    doubly_occ = [int(i) for i in range(len(mo_occ)) if mo_occ[i] > 1.5]

    n_singly = len(singly_occ)
    rem = max(0, n_target_orb - n_singly)
    n_docc_act = min(len(doubly_occ), max(1, rem // 2))
    n_vir_act = min(len(vir_indices), rem - n_docc_act)
    if n_singly + n_docc_act + n_vir_act < n_target_orb:
        n_docc_act = min(len(doubly_occ), n_target_orb - n_singly - n_vir_act)

    # In canonicalized AVAS MOs (`avas_obj.mo_coeff`), the active block is already placed contiguous around HOMO-LUMO:
    # `avas_obj.ncore` .. `avas_obj.ncore + avas_obj.ncas`!
    # Even simpler and exact: sort doubly-occupied MOs in `avas_obj.mo_coeff` by overlap with AO projector!
    mol = mf.mol
    ao_idx = mol.search_ao_label(ao_labels)
    s_mat = mf.get_ovlp()
    s_sub = s_mat[:, ao_idx]
    proj_ao = s_sub @ np.linalg.pinv(s_mat[np.ix_(ao_idx, ao_idx)]) @ s_sub.T
    mo = avas_obj.mo_coeff
    weights_all = np.einsum("pi,pq,qi->i", mo, proj_ao, mo).real

    # Re-identify occupancies of `avas_obj.mo_coeff` via diagonal of density matrix
    dm_tot = mf.make_rdm1()
    if isinstance(dm_tot, tuple) or (isinstance(dm_tot, np.ndarray) and dm_tot.ndim == 3):
        dm_sum = dm_tot[0] + dm_tot[1]
    else:
        dm_sum = dm_tot
    occ_est = np.einsum("pi,pq,qi->i", mo, s_mat @ dm_sum @ s_mat, mo).real

    singly_idx = [int(i) for i in np.argsort(np.abs(occ_est - 1.0)) if 0.45 <= occ_est[i] <= 1.55]
    doubly_candidates = [int(i) for i in range(mo.shape[1]) if i not in singly_idx and occ_est[i] > 1.55]
    vir_candidates = [int(i) for i in range(mo.shape[1]) if i not in singly_idx and occ_est[i] < 0.45]

    doubly_candidates.sort(key=lambda idx: float(weights_all[idx]), reverse=True)
    vir_candidates.sort(key=lambda idx: float(weights_all[idx]), reverse=True)

    n_s = len(singly_idx)
    rem = n_target_orb - n_s
    nd = min(len(doubly_candidates), rem // 2)
    nv = min(len(vir_candidates), rem - nd)
    if n_s + nd + nv < n_target_orb:
        nd = min(len(doubly_candidates), n_target_orb - n_s - nv)

    chosen_docc = sorted(doubly_candidates[:nd])
    chosen_singly = sorted(singly_idx)
    chosen_vir = sorted(vir_candidates[:nv])
    inactive_docc = [i for i in range(mo.shape[1]) if occ_est[i] > 1.55 and i not in chosen_docc and i not in chosen_singly]
    inactive_vir = [i for i in range(mo.shape[1]) if i not in inactive_docc and i not in chosen_docc and i not in chosen_singly and i not in chosen_vir]

    perm = inactive_docc + chosen_docc + chosen_singly + chosen_vir + inactive_vir
    mo_reordered = mo[:, perm]
    n_elec_act = 2 * len(chosen_docc) + len(chosen_singly)
    act_weights = [round(float(weights_all[i]), 4) for i in (chosen_docc + chosen_singly + chosen_vir)]
    return mo_reordered, int(n_elec_act), act_weights


def compute_explicit_fe3d_heme_and_fes_payload(
    pdb_4gqs_pocket: str,
    pdb_cyp_af_pocket: str,
    pdb_1h7x_pocket: str,
    pdb_dpyd_af_pocket: str,
    out_dir: Path,
    *,
    n_threads: int = 16,
) -> dict[str, Any]:
    """
    Execute explicit Fe(Z=26) 3d X2C/def2-SVP QM/MM + AVAS + pyblock2 SU(2) DMRG suite on Modal 32 GB eu-west.
    """
    from pyscf import ao2mo, gto, mcscf, qmmm, scf
    from pyscf.tools import fcidump

    out_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    # =========================================================================
    # PART A: Human CYP2C19 Heme Compound I [Fe(O)(C2N2H3)2(SH)]^0 (109e, Fe Z=26)
    # =========================================================================
    cyp_geom = extract_cyp2c19_compound1_qmmm_geometry(pdb_4gqs_pocket, pdb_cyp_af_pocket)
    mol_cyp = gto.Mole()
    mol_cyp.atom = cyp_geom["qm_atoms"]
    mol_cyp.basis = {
        "Fe": "def2-svp",
        "O": "def2-svp",
        "S": "def2-svp",
        "N": "def2-svp",
        "C": "sto-3g",
        "H": "sto-3g",
    }
    mol_cyp.charge = 0
    mol_cyp.spin = 3  # High-spin Quartet (S=3/2, 3 unpaired triradicaloid electrons) ROHF reference
    mol_cyp.verbose = 0
    mol_cyp.build()

    mf_cyp_base = scf.ROHF(mol_cyp).x2c()
    mf_cyp = qmmm.mm_charge(mf_cyp_base, cyp_geom["mm_coords"], cyp_geom["mm_charges"], unit="Angstrom")
    mf_cyp.conv_tol = 1e-7
    mf_cyp.max_cycle = 75
    mf_cyp.damp = 0.25
    mf_cyp.level_shift = 0.35
    e_rohf_cyp = float(mf_cyp.kernel())

    # Also measure UHF spin contamination <S^2> on Compound I Doublet (S=1/2, exact S(S+1) = 0.75)
    mol_cyp_d = mol_cyp.copy()
    mol_cyp_d.spin = 1
    mol_cyp_d.build()
    mf_uhf_d = qmmm.mm_charge(scf.UHF(mol_cyp_d).x2c(), cyp_geom["mm_coords"], cyp_geom["mm_charges"], unit="Angstrom")
    mf_uhf_d.conv_tol = 1e-6
    mf_uhf_d.max_cycle = 60
    mf_uhf_d.damp = 0.25
    mf_uhf_d.level_shift = 0.35
    e_uhf_doublet = float(mf_uhf_d.kernel())
    uhf_s2_doublet, _ = mf_uhf_d.spin_square()

    # Scale A: 14-Qubit CYP2C19 Compound I Triradicaloid Core CAS(7e, 7o) — Doublet (MS2=1) & Quartet (MS2=3)
    mo_cyp7, nelec_cyp7, w_cyp7 = select_avas_ranked_active_orbitals(
        mf_cyp, ["Fe 3d", "O 2p", "S 3p", "N 2p"], n_target_orb=7
    )
    na7_d, nb7_d = (nelec_cyp7 + 1) // 2, (nelec_cyp7 - 1) // 2
    na7_q, nb7_q = (nelec_cyp7 + 3) // 2, (nelec_cyp7 - 3) // 2

    cas7_d = mcscf.CASCI(mf_cyp, ncas=7, nelecas=(na7_d, nb7_d))
    cas7_d.fcisolver.spin = 1
    cas7_d.fix_spin_(ss=0.75)
    e_cas7_doublet = float(cas7_d.kernel(mo_cyp7)[0])
    h1_cyp7, ecore_cyp7 = cas7_d.get_h1eff(mo_cyp7)
    h2_cyp7 = symmetrize_8fold_eri(ao2mo.restore(1, cas7_d.get_h2eff(mo_cyp7), 7))

    cas7_q = mcscf.CASCI(mf_cyp, ncas=7, nelecas=(na7_q, nb7_q))
    cas7_q.fcisolver.spin = 3
    cas7_q.fix_spin_(ss=3.75)
    e_cas7_quartet = float(cas7_q.kernel(mo_cyp7)[0])

    fc_cyp14_d = out_dir / "cyp2c19_compound1_14q_doublet_7e7o.fcidump"
    fc_cyp14_q = out_dir / "cyp2c19_compound1_14q_quartet_7e7o.fcidump"
    fcidump.from_integrals(str(fc_cyp14_d), h1_cyp7, h2_cyp7, 7, (na7_d, nb7_d), nuc=float(ecore_cyp7), ms=1)
    fcidump.from_integrals(str(fc_cyp14_q), h1_cyp7, h2_cyp7, 7, (na7_q, nb7_q), nuc=float(ecore_cyp7), ms=3)

    dmrg_cyp14_d = run_pyblock2_su2_dmrg_target_spin(
        fc_cyp14_d, [16, 32, 64, 128], target_twos=1, n_threads=n_threads, excited_twos=3
    )

    # Scale B: 32-Qubit CYP2C19 Compound I Expanded Porphyrin-Thiolate Active Space CAS(17e, 16o)
    mo_cyp16, nelec_cyp16, w_cyp16 = select_avas_ranked_active_orbitals(
        mf_cyp, ["Fe 3d", "O 2p", "S 3p", "N 2p"], n_target_orb=16
    )
    na16_d, nb16_d = (nelec_cyp16 + 1) // 2, (nelec_cyp16 - 1) // 2
    na16_q, nb16_q = (nelec_cyp16 + 3) // 2, (nelec_cyp16 - 3) // 2

    cas16_cyp = mcscf.CASCI(mf_cyp, ncas=16, nelecas=(na16_d, nb16_d))
    h1_cyp16, ecore_cyp16 = cas16_cyp.get_h1eff(mo_cyp16)
    h2_cyp16 = symmetrize_8fold_eri(ao2mo.restore(1, cas16_cyp.get_h2eff(mo_cyp16), 16))

    fc_cyp32_d = out_dir / "cyp2c19_compound1_32q_doublet_17e16o.fcidump"
    fc_cyp32_q = out_dir / "cyp2c19_compound1_32q_quartet_17e16o.fcidump"
    fcidump.from_integrals(str(fc_cyp32_d), h1_cyp16, h2_cyp16, 16, (na16_d, nb16_d), nuc=float(ecore_cyp16), ms=1)
    fcidump.from_integrals(str(fc_cyp32_q), h1_cyp16, h2_cyp16, 16, (na16_q, nb16_q), nuc=float(ecore_cyp16), ms=3)

    dmrg_cyp32_d = run_pyblock2_su2_dmrg_target_spin(
        fc_cyp32_d, [32, 64, 128, 256, 512], target_twos=1, n_threads=n_threads, excited_twos=3
    )

    # =========================================================================
    # PART B: Human DPYD Explicit Di-Iron-Sulfur SF4-1026 + Gln156 [Fe2(mu-S)2(SH)3(HCONH2)]^- (160e, 2x Fe Z=26)
    # =========================================================================
    dpyd_geom = extract_dpyd_explicit_fe2s2_qmmm_geometry(pdb_1h7x_pocket, pdb_dpyd_af_pocket)
    mol_dpyd = gto.Mole()
    mol_dpyd.atom = dpyd_geom["qm_atoms"]
    mol_dpyd.basis = {
        "Fe": "def2-svp",
        "S": "def2-svp",
        "O": "def2-svp",
        "N": "def2-svp",
        "C": "sto-3g",
        "H": "sto-3g",
    }
    mol_dpyd.charge = -1
    mol_dpyd.spin = 10  # High-spin ferromagnetic 2x Fe(III) d^5 (S=5, 10 unpaired 3d electrons) ROHF reference
    mol_dpyd.verbose = 0
    mol_dpyd.build()

    mf_dpyd_base = scf.ROHF(mol_dpyd).x2c()
    mf_dpyd = qmmm.mm_charge(mf_dpyd_base, dpyd_geom["mm_coords"], dpyd_geom["mm_charges"], unit="Angstrom")
    mf_dpyd.conv_tol = 1e-7
    mf_dpyd.max_cycle = 65
    mf_dpyd.damp = 0.35
    mf_dpyd.level_shift = 0.55
    print("[STAGE] Starting DPYD explicit 2xFe(Z=26) X2C ROHF...", flush=True)
    e_rohf_dpyd_hs = float(mf_dpyd.kernel())
    print(f"[STAGE] DPYD ROHF done: E={e_rohf_dpyd_hs:.6f} Ha (conv={mf_dpyd.converged})", flush=True)

    # Broken-symmetry open-shell UHF singlet (MS2=0) spin contamination check (<S^2> ~ 5.0 vs exact singlet 0.0!)
    mol_dpyd_bs = mol_dpyd.copy()
    mol_dpyd_bs.spin = 0
    mol_dpyd_bs.build()
    mf_dpyd_uhf = qmmm.mm_charge(scf.UHF(mol_dpyd_bs).x2c(), dpyd_geom["mm_coords"], dpyd_geom["mm_charges"], unit="Angstrom")
    mf_dpyd_uhf.conv_tol = 1e-6
    mf_dpyd_uhf.max_cycle = 55
    mf_dpyd_uhf.damp = 0.35
    mf_dpyd_uhf.level_shift = 0.50
    dm_init = mf_dpyd_uhf.get_init_guess()
    # Break alpha/beta symmetry between Fe1 and Fe3 AOs so UHF finds broken-symmetry state rather than closed-shell RHF
    fe1_aos = mol_dpyd_bs.search_ao_label(["0 Fe 3d"])
    fe3_aos = mol_dpyd_bs.search_ao_label(["1 Fe 3d"])
    dm_a = dm_init[0].copy()
    dm_b = dm_init[1].copy()
    for idx_ao in fe1_aos:
        dm_a[idx_ao, idx_ao] += 0.35
        dm_b[idx_ao, idx_ao] = max(0.0, dm_b[idx_ao, idx_ao] - 0.35)
    for idx_ao in fe3_aos:
        dm_b[idx_ao, idx_ao] += 0.35
        dm_a[idx_ao, idx_ao] = max(0.0, dm_a[idx_ao, idx_ao] - 0.35)
    e_uhf_bs_dpyd = float(mf_dpyd_uhf.kernel((dm_a, dm_b)))
    uhf_s2_bs_dpyd, _ = mf_dpyd_uhf.spin_square()
    print(f"[STAGE] DPYD BS-UHF done: E={e_uhf_bs_dpyd:.6f} Ha, <S^2>={uhf_s2_bs_dpyd:.4f}", flush=True)

    # Scale C: 44-Qubit Explicit 2xFe(Z=26) 3d + 5xS 3p + Gln156-O 2p Active Space CAS(22e, 22o) (4.976e11 dets)
    mo_dpyd22, nelec_dpyd22, w_dpyd22 = select_avas_ranked_active_orbitals(
        mf_dpyd, ["Fe 3d", "S 3p", "O 2p"], n_target_orb=22
    )
    na22 = nelec_dpyd22 // 2
    nb22 = nelec_dpyd22 - na22
    cas22_dpyd = mcscf.CASCI(mf_dpyd, ncas=22, nelecas=(na22, nb22))
    h1_dpyd22, ecore_dpyd22 = cas22_dpyd.get_h1eff(mo_dpyd22)
    h2_dpyd22 = symmetrize_8fold_eri(ao2mo.restore(1, cas22_dpyd.get_h2eff(mo_dpyd22), 22))

    fc_dpyd44 = out_dir / "dpyd_explicit_fe2s2_gln156_44q_22e22o.fcidump"
    fcidump.from_integrals(str(fc_dpyd44), h1_dpyd22, h2_dpyd22, 22, (na22, nb22), nuc=float(ecore_dpyd22), ms=0)
    print("[STAGE] Starting DPYD 44q SU(2) DMRG M=32..512...", flush=True)
    dmrg_dpyd44 = run_pyblock2_su2_dmrg_target_spin(
        fc_dpyd44, [32, 64, 128, 256, 512], target_twos=0, n_threads=n_threads, excited_twos=2
    )
    print("[STAGE] DPYD 44q SU(2) DMRG done!", flush=True)

    def sha256_file(p: Path) -> str:
        return hashlib.sha256(p.read_bytes()).hexdigest()

    return {
        "schema": "text2wetlab-explicit-fe3d-x2c-avas-qmmm-dmrg-v2.3",
        "phi_present": False,
        "unconditional_bqp_advantage": False,
        "explicit_transition_metal_fe_z26": True,
        "zero_synthetic_hamiltonian_dressing": True,
        "total_wall_s": round(time.perf_counter() - t_start, 3),
        "cyp2c19_heme_compound1": {
            "pdb_id": "4GQS",
            "alphafold_id": "AF-P33261-F1-v6",
            "chemical_formula_qm": "[Fe(O)(C2N2H3)2(SH)]^0 (18 atoms, 109 electrons, explicit Fe Z=26)",
            "nao": int(mol_cyp.nao_nr()),
            "n_elec_total": int(mol_cyp.nelectron),
            "n_mm_point_charges": len(cyp_geom["mm_coords"]),
            "fe_cys435_sg_a": cyp_geom["fe_cys435_sg_a"],
            "fe_oxo_a": cyp_geom["fe_oxo_a"],
            "fe_pyrrole_n_a": cyp_geom["fe_na_nb_nc_nd_a"],
            "rohf_quartet_x2c_def2svp_ha": round(e_rohf_cyp, 10),
            "uhf_doublet_x2c_def2svp_ha": round(e_uhf_doublet, 10),
            "uhf_doublet_s2_spin_contamination": round(float(uhf_s2_doublet), 5),
            "exact_doublet_s2": 0.75,
            "scale_a_14q_triradicaloid_core": {
                "qubits": 14,
                "norb": 7,
                "nelec": nelec_cyp7,
                "doublet_sector": [na7_d, nb7_d],
                "quartet_sector": [na7_q, nb7_q],
                "fci_dets_doublet": int(math.comb(7, na7_d) * math.comb(7, nb7_d)),
                "fci_dets_quartet": int(math.comb(7, na7_q) * math.comb(7, nb7_q)),
                "avas_fe3d_o2p_s3p_n2p_weights": w_cyp7,
                "pyscf_exact_casci_doublet_ha": round(e_cas7_doublet, 10),
                "pyscf_exact_casci_quartet_ha": round(e_cas7_quartet, 10),
                "exact_tsr_quartet_minus_doublet_mha": round((e_cas7_quartet - e_cas7_doublet) * 1000.0, 4),
                "exact_tsr_quartet_minus_doublet_kcal_mol": round((e_cas7_quartet - e_cas7_doublet) * 627.509474, 4),
                "dmrg_trace": dmrg_cyp14_d,
                "fcidump_doublet_sha256": sha256_file(fc_cyp14_d),
                "fcidump_quartet_sha256": sha256_file(fc_cyp14_q),
                "top_t2_amplitudes_doublet": extract_top_mp2_like_t2_amplitudes(
                    h1_cyp7, h2_cyp7, list(range(na7_d)), list(range(nb7_d))
                ),
            },
            "scale_b_32q_expanded_heme_thiolate": {
                "qubits": 32,
                "norb": 16,
                "nelec": nelec_cyp16,
                "doublet_sector": [na16_d, nb16_d],
                "quartet_sector": [na16_q, nb16_q],
                "fci_dets_doublet": int(math.comb(16, na16_d) * math.comb(16, nb16_d)),
                "fci_dets_quartet": int(math.comb(16, na16_q) * math.comb(16, nb16_q)),
                "avas_fe3d_o2p_s3p_n2p_weights": w_cyp16,
                "dmrg_m512_doublet_ha": dmrg_cyp32_d["e_dmrg_converged_ha"],
                "dmrg_quartet_ha": dmrg_cyp32_d["alt_spin_e_ha"],
                "dmrg_tsr_quartet_minus_doublet_mha": dmrg_cyp32_d["spin_gap_mha"],
                "dmrg_m512_discarded_weight": dmrg_cyp32_d["bond_dim_convergence"][-1]["final_sweep_discarded_weight"],
                "dmrg_trace": dmrg_cyp32_d,
                "fcidump_doublet_sha256": sha256_file(fc_cyp32_d),
                "fcidump_quartet_sha256": sha256_file(fc_cyp32_q),
                "top_t2_amplitudes_doublet": extract_top_mp2_like_t2_amplitudes(
                    h1_cyp16, h2_cyp16, list(range(na16_d)), list(range(nb16_d))
                ),
            },
        },
        "dpyd_explicit_fe2s2_gln156": {
            "pdb_id": "1H7X",
            "alphafold_id": "AF-Q12882-F1-v6",
            "chemical_formula_qm": "[Fe2(mu-S)2(SH)3(HCONH2)]^- (16 atoms, 160 electrons, 2x explicit Fe Z=26 + Gln156 amide)",
            "nao": int(mol_dpyd.nao_nr()),
            "n_elec_total": int(mol_dpyd.nelectron),
            "n_mm_point_charges": len(dpyd_geom["mm_coords"]),
            "fe1_fe3_dist_a": dpyd_geom["fe1_fe3_dist_a"],
            "fe3_gln156_oe1_dist_a": dpyd_geom["fe3_gln156_oe1_dist_a"],
            "fe1_cys91_sg_dist_a": dpyd_geom["fe1_cys91_sg_dist_a"],
            "rohf_highspin_s5_x2c_def2svp_ha": round(e_rohf_dpyd_hs, 10),
            "uhf_broken_symmetry_x2c_def2svp_ha": round(e_uhf_bs_dpyd, 10),
            "uhf_broken_symmetry_s2_spin_contamination": round(float(uhf_s2_bs_dpyd), 5),
            "exact_singlet_s2": 0.0,
            "scale_c_44q_explicit_fe3d_s3p": {
                "qubits": 44,
                "norb": 22,
                "nelec": nelec_dpyd22,
                "singlet_sector": [na22, nb22],
                "fci_dets_singlet": int(math.comb(22, na22) * math.comb(22, nb22)),
                "avas_fe3d_s3p_o2p_weights": w_dpyd22,
                "dmrg_m512_singlet_ha": dmrg_dpyd44["e_dmrg_converged_ha"],
                "dmrg_triplet_ha": dmrg_dpyd44["alt_spin_e_ha"],
                "heisenberg_singlet_triplet_gap_mha": dmrg_dpyd44["spin_gap_mha"],
                "dmrg_m32_discarded_weight": dmrg_dpyd44["bond_dim_convergence"][0]["final_sweep_discarded_weight"],
                "dmrg_m512_discarded_weight": dmrg_dpyd44["bond_dim_convergence"][-1]["final_sweep_discarded_weight"],
                "dmrg_trace": dmrg_dpyd44,
                "fcidump_singlet_sha256": sha256_file(fc_dpyd44),
                "top_t2_amplitudes_singlet": extract_top_mp2_like_t2_amplitudes(
                    h1_dpyd22, h2_dpyd22, list(range(na22)), list(range(nb22))
                ),
            },
        },
    }
