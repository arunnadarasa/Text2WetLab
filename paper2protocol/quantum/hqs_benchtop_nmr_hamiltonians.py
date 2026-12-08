"""
Three-Rung Clinical Benchtop Low-Field (`43-80 MHz`) vs High-Field (`600 MHz`) NMR Spin Hamiltonians
Built with HQS Quantum Simulations `struqture-py 2.6+` (`PauliHamiltonian` & `PauliLindbladOpenSystem`),
Qiskit `SparsePauliOp` + `qiskit-addon-mpf` Multi-Product Formulas, and Deterministic Misra-Gries Edge Coloring.

Rung 1 (14q): Fluoropyrimidine Cardiotoxicity Panel — FBAL (CID 13351, 4q), DHFU (CID 121997, 4q),
              5-FU (CID 3385, 2q), Fluoroacetate FAC (3q), and Lactate-CH reference (1q).
Rung 2 (20q): Contiguous Ferroptosis & Stroke/Sepsis Redox Spin Network — Oxidized/Reduced Glutathione
              (GSSG/GSH, CID 65359 / 124886) + L-Glutamate / L-Glutamine strong-coupling roof-effect panel.
Rung 3 (48q): 3D Residual-Dipolar + Scalar-Coupled Human Serum Albumin Sudlow Site IIA Pocket Bath
              extracted deterministically from experimental 2.50 A RCSB PDB 1AO6 Chain A coordinates (CC0 1.0).
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import math
from pathlib import Path
from typing import Any

import numpy as np
from qiskit.quantum_info import SparsePauliOp
import rustworkx as rx
from struqture_py.spins import (
    DecoherenceProduct,
    PauliHamiltonian,
    PauliLindbladNoiseOperator,
    PauliLindbladOpenSystem,
    PauliProduct,
)

ROOT = Path(__file__).resolve().parents[2]
ALBUMIN_PDB = ROOT / "sources" / "albumin-1ao6" / "1ao6_chainA.pdb"

IUPAC_GAMMA_RAD_S_T: dict[str, float] = {
    "1H": 267.52218744e6,
    "19F": 251.8148e6,
    "13C": 67.2828e6,
    "31P": 108.394e6,
}

# Dipolar constant (mu0 * gamma_H^2 * hbar) / (8 * pi^2) in Hz * Angstrom^3
DIPOLAR_1H_1H_HZ_A3 = 120120.0


@dataclass(frozen=True)
class SpinSite:
    index: int
    label: str
    isotope: str
    delta_ppm: float
    ref_ppm: float
    molecule: str
    coord_xyz: tuple[float, float, float] | None = None


@dataclass(frozen=True)
class SpinCoupling:
    u: int
    v: int
    j_scalar_hz: float
    d_dipolar_hz: float
    kind: str  # "homonuclear" | "heteronuclear"


@dataclass
class NMRSpinSystemModel:
    name: str
    rung: int
    proton_freq_mhz: float
    b0_tesla: float
    t2_star_sec: float
    sites: list[SpinSite]
    couplings: list[SpinCoupling]
    struqture_hamiltonian: PauliHamiltonian
    struqture_open_system: PauliLindbladOpenSystem
    qiskit_hamiltonian: SparsePauliOp
    edge_colored_layers: list[list[tuple[int, int, float, float]]]
    metadata: dict[str, Any]


def b0_from_proton_mhz(proton_mhz: float) -> float:
    return (proton_mhz * 1.0e6 * 2.0 * math.pi) / IUPAC_GAMMA_RAD_S_T["1H"]


def isotope_larmor_mhz(isotope: str, b0_tesla: float) -> float:
    return (IUPAC_GAMMA_RAD_S_T[isotope] * b0_tesla / (2.0 * math.pi)) / 1.0e6


def deterministic_edge_colored_layers(
    n_spins: int,
    couplings: list[SpinCoupling],
) -> list[list[tuple[int, int, float, float]]]:
    """
    PYTHONHASHSEED-invariant Misra-Gries edge coloring for secular two-spin NMR couplings.
    Each tuple is `(u, v, coeff_xy_rad_s, coeff_zz_rad_s)` where:
      H_{uv} = coeff_xy * (X_u X_v + Y_u Y_v) + coeff_zz * (Z_u Z_v).
    """
    merged: dict[tuple[int, int], tuple[float, float]] = {}
    for c in couplings:
        u, v = (c.u, c.v) if c.u < c.v else (c.v, c.u)
        if c.kind == "homonuclear":
            # Scalar: (pi*J/2)*(XX + YY + ZZ); Dipolar: (pi*D/2)*(2*ZZ - XX - YY)
            c_xy = 0.5 * math.pi * (c.j_scalar_hz - c.d_dipolar_hz)
            c_zz = 0.5 * math.pi * (c.j_scalar_hz + 2.0 * c.d_dipolar_hz)
        else:
            # Secular heteronuclear: (pi*J/2)*ZZ + pi*D*ZZ
            c_xy = 0.0
            c_zz = 0.5 * math.pi * (c.j_scalar_hz + 2.0 * c.d_dipolar_hz)
        prev_xy, prev_zz = merged.get((u, v), (0.0, 0.0))
        merged[(u, v)] = (prev_xy + c_xy, prev_zz + c_zz)

    g = rx.PyGraph()
    g.add_nodes_from(list(range(n_spins)))
    edge_payload: dict[int, tuple[int, int, float, float]] = {}
    for idx, (u, v) in enumerate(sorted(merged.keys())):
        c_xy, c_zz = merged[(u, v)]
        if abs(c_xy) < 1e-12 and abs(c_zz) < 1e-12:
            continue
        e_idx = g.add_edge(u, v, idx)
        edge_payload[e_idx] = (u, v, float(c_xy), float(c_zz))

    if not edge_payload:
        return []
    color_map = rx.graph_misra_gries_edge_color(g)
    by_color: dict[int, list[tuple[int, int, float, float]]] = {}
    for e_idx, col in color_map.items():
        by_color.setdefault(int(col), []).append(edge_payload[e_idx])
    return [sorted(by_color[c], key=lambda item: (item[0], item[1])) for c in sorted(by_color)]


def _compile_spin_system(
    name: str,
    rung: int,
    sites: list[SpinSite],
    couplings: list[SpinCoupling],
    proton_freq_mhz: float = 60.0,
    t2_star_sec: float = 0.35,
    extra_meta: dict[str, Any] | None = None,
) -> NMRSpinSystemModel:
    n_spins = len(sites)
    b0_t = b0_from_proton_mhz(proton_freq_mhz)
    ham = PauliHamiltonian()
    pauli_terms: dict[str, float] = {}

    def _accumulate_qiskit(pauli_map: dict[int, str], coeff: float) -> None:
        if abs(coeff) < 1e-13:
            return
        chars = ["I"] * n_spins
        for q_idx, p_ch in pauli_map.items():
            chars[n_spins - 1 - q_idx] = p_ch
        key = "".join(chars)
        pauli_terms[key] = pauli_terms.get(key, 0.0) + float(coeff)

    # 1. Rotating-frame Zeeman offsets: -pi * Delta_nu_ell * Z_ell
    for s in sites:
        nu_iso_mhz = isotope_larmor_mhz(s.isotope, b0_t)
        delta_nu_hz = (s.delta_ppm - s.ref_ppm) * nu_iso_mhz
        coeff_z = -math.pi * delta_nu_hz
        ham.add_operator_product(PauliProduct().z(s.index), coeff_z)
        _accumulate_qiskit({s.index: "Z"}, coeff_z)

    # 2. Secular two-spin scalar + residual dipolar terms
    layers = deterministic_edge_colored_layers(n_spins, couplings)
    for layer in layers:
        for u, v, c_xy, c_zz in layer:
            if abs(c_xy) > 1e-13:
                ham.add_operator_product(PauliProduct().x(u).x(v), c_xy)
                ham.add_operator_product(PauliProduct().y(u).y(v), c_xy)
                _accumulate_qiskit({u: "X", v: "X"}, c_xy)
                _accumulate_qiskit({u: "Y", v: "Y"}, c_xy)
            if abs(c_zz) > 1e-13:
                ham.add_operator_product(PauliProduct().z(u).z(v), c_zz)
                _accumulate_qiskit({u: "Z", v: "Z"}, c_zz)

    # 3. Open-system T2* pure-dephasing Lindblad noise operator
    noise = PauliLindbladNoiseOperator()
    gamma_phi = 0.5 / max(t2_star_sec, 1e-4)
    for s in sites:
        dp = DecoherenceProduct().z(s.index)
        noise.add_operator_product((dp, dp), gamma_phi)
    open_sys = PauliLindbladOpenSystem.group(ham, noise)

    qiskit_op = SparsePauliOp.from_list(sorted(pauli_terms.items()))
    strong_pairs = 0
    for c in couplings:
        if c.kind == "homonuclear" and abs(c.j_scalar_hz) > 0.5:
            nu_iso = isotope_larmor_mhz(sites[c.u].isotope, b0_t)
            d_nu = abs(sites[c.u].delta_ppm - sites[c.v].delta_ppm) * nu_iso
            if d_nu / abs(c.j_scalar_hz) <= 2.0:
                strong_pairs += 1

    meta = {
        "n_spins": n_spins,
        "n_couplings": len(couplings),
        "n_pauli_terms": len(ham),
        "n_edge_color_layers": len(layers),
        "proton_freq_mhz": proton_freq_mhz,
        "b0_tesla": round(b0_t, 6),
        "nu0_19f_mhz": round(isotope_larmor_mhz("19F", b0_t), 4),
        "t2_star_sec": t2_star_sec,
        "strong_coupling_pairs_ratio_le_2": strong_pairs,
        "hilbert_dim": 1 << n_spins,
        "liouville_dim": 1 << (2 * n_spins),
    }
    if extra_meta:
        meta.update(extra_meta)

    return NMRSpinSystemModel(
        name=name,
        rung=rung,
        proton_freq_mhz=proton_freq_mhz,
        b0_tesla=b0_t,
        t2_star_sec=t2_star_sec,
        sites=sites,
        couplings=couplings,
        struqture_hamiltonian=ham,
        struqture_open_system=open_sys,
        qiskit_hamiltonian=qiskit_op,
        edge_colored_layers=layers,
        metadata=meta,
    )


def build_single_metabolite_spin_system(
    metabolite: str,
    proton_freq_mhz: float = 60.0,
    t2_star_sec: float = 0.45,
) -> NMRSpinSystemModel:
    """
    Build exact literature-grounded single-metabolite rotating-frame spin Hamiltonians
    (`1H` ref = 4.00 ppm carrier for 5-FU/FBAL/DHFU/Lactate aliphatic-vinylic window or 2.80 ppm for Glu/Gln/GSH;
    `19F` ref = -190.0 ppm rotating-frame carrier).
    """
    key = metabolite.upper()
    if key == "FBAL":
        # 2-Fluoro-beta-alanine (PubChem CID 13351, pH 7.40 D2O): CHF(2)-CH2(3a,3b)NH3+COO-
        sites = [
            SpinSite(0, "FBAL_H2", "1H", 4.96, 3.50, "FBAL"),
            SpinSite(1, "FBAL_H3a", "1H", 3.31, 3.50, "FBAL"),
            SpinSite(2, "FBAL_H3b", "1H", 3.45, 3.50, "FBAL"),
            SpinSite(3, "FBAL_F2", "19F", -189.60, -190.00, "FBAL"),
        ]
        couplings = [
            SpinCoupling(1, 2, -14.1, 0.0, "homonuclear"),  # Delta_nu_60 = 8.4 Hz vs |2J| = 14.1 Hz!
            SpinCoupling(0, 1, 6.9, 0.0, "homonuclear"),
            SpinCoupling(0, 2, 3.6, 0.0, "homonuclear"),
            SpinCoupling(0, 3, 48.6, 0.0, "heteronuclear"),
            SpinCoupling(1, 3, 28.1, 0.0, "heteronuclear"),
            SpinCoupling(2, 3, 15.6, 0.0, "heteronuclear"),
        ]
        return _compile_spin_system("FBAL_4q", 1, sites, couplings, proton_freq_mhz, t2_star_sec, {"pubchem_cid": 13351})

    if key == "DHFU":
        # 5,6-Dihydro-5-fluorouracil (PubChem CID 121997, pH 7.40 D2O): CHF(5)-CH2(6a,6b)
        sites = [
            SpinSite(0, "DHFU_H5", "1H", 5.21, 3.50, "DHFU"),
            SpinSite(1, "DHFU_H6a", "1H", 3.62, 3.50, "DHFU"),
            SpinSite(2, "DHFU_H6b", "1H", 3.74, 3.50, "DHFU"),
            SpinSite(3, "DHFU_F5", "19F", -203.40, -203.00, "DHFU"),
        ]
        couplings = [
            SpinCoupling(1, 2, -13.6, 0.0, "homonuclear"),  # Delta_nu_60 = 7.2 Hz vs |2J| = 13.6 Hz!
            SpinCoupling(0, 1, 5.8, 0.0, "homonuclear"),
            SpinCoupling(0, 2, 3.4, 0.0, "homonuclear"),
            SpinCoupling(0, 3, 46.8, 0.0, "heteronuclear"),
            SpinCoupling(1, 3, 27.2, 0.0, "heteronuclear"),
            SpinCoupling(2, 3, 12.4, 0.0, "heteronuclear"),
        ]
        return _compile_spin_system("DHFU_4q", 1, sites, couplings, proton_freq_mhz, t2_star_sec, {"pubchem_cid": 121997})

    if key == "5FU":
        # 5-Fluorouracil (PubChem CID 3385, pH 7.40 D2O): C(5)F=C(6)H
        sites = [
            SpinSite(0, "5FU_H6", "1H", 7.66, 3.50, "5FU"),
            SpinSite(1, "5FU_F5", "19F", -171.20, -171.00, "5FU"),
        ]
        couplings = [SpinCoupling(0, 1, 5.4, 0.0, "heteronuclear")]
        return _compile_spin_system("5FU_2q", 1, sites, couplings, proton_freq_mhz, t2_star_sec, {"pubchem_cid": 3385})

    if key == "GLUTAMATE":
        # L-Glutamate (BMRB bmse000036, 5q contiguous CH(alpha)-CH2(beta)-CH2(gamma) at pH 7.40)
        sites = [
            SpinSite(0, "Glu_Ha", "1H", 3.75, 2.80, "Glutamate"),
            SpinSite(1, "Glu_Hb1", "1H", 2.06, 2.80, "Glutamate"),
            SpinSite(2, "Glu_Hb2", "1H", 2.13, 2.80, "Glutamate"),
            SpinSite(3, "Glu_Hg1", "1H", 2.34, 2.80, "Glutamate"),
            SpinSite(4, "Glu_Hg2", "1H", 2.36, 2.80, "Glutamate"),
        ]
        couplings = [
            SpinCoupling(0, 1, 7.3, 0.0, "homonuclear"),
            SpinCoupling(0, 2, 4.7, 0.0, "homonuclear"),
            SpinCoupling(1, 2, -14.8, 0.0, "homonuclear"),
            SpinCoupling(3, 4, -15.9, 0.0, "homonuclear"),
            SpinCoupling(1, 3, 6.4, 0.0, "homonuclear"),
            SpinCoupling(1, 4, 8.4, 0.0, "homonuclear"),
            SpinCoupling(2, 3, 8.5, 0.0, "homonuclear"),
            SpinCoupling(2, 4, 6.9, 0.0, "homonuclear"),
        ]
        return _compile_spin_system("Glutamate_5q", 2, sites, couplings, proton_freq_mhz, t2_star_sec, {"bmrb_id": "bmse000036"})

    if key == "GLUTAMINE":
        # L-Glutamine (BMRB bmse000038, 5q contiguous CH(alpha)-CH2(beta)-CH2(gamma) at pH 7.40)
        sites = [
            SpinSite(0, "Gln_Ha", "1H", 3.77, 2.80, "Glutamine"),
            SpinSite(1, "Gln_Hb1", "1H", 2.12, 2.80, "Glutamine"),
            SpinSite(2, "Gln_Hb2", "1H", 2.15, 2.80, "Glutamine"),
            SpinSite(3, "Gln_Hg1", "1H", 2.43, 2.80, "Glutamine"),
            SpinSite(4, "Gln_Hg2", "1H", 2.47, 2.80, "Glutamine"),
        ]
        couplings = [
            SpinCoupling(0, 1, 6.8, 0.0, "homonuclear"),
            SpinCoupling(0, 2, 5.5, 0.0, "homonuclear"),
            SpinCoupling(1, 2, -14.6, 0.0, "homonuclear"),
            SpinCoupling(3, 4, -15.5, 0.0, "homonuclear"),
            SpinCoupling(1, 3, 6.7, 0.0, "homonuclear"),
            SpinCoupling(1, 4, 8.2, 0.0, "homonuclear"),
            SpinCoupling(2, 3, 8.1, 0.0, "homonuclear"),
            SpinCoupling(2, 4, 7.1, 0.0, "homonuclear"),
        ]
        return _compile_spin_system("Glutamine_5q", 2, sites, couplings, proton_freq_mhz, t2_star_sec, {"bmrb_id": "bmse000038"})

    if key == "GSH":
        # Reduced Glutathione (PubChem CID 124886, BMRB bmse000037, 10q aliphatic protons at pH 7.40)
        sites = [
            SpinSite(0, "GSH_Glu_Ha", "1H", 3.77, 2.80, "GSH"),
            SpinSite(1, "GSH_Glu_Hb1", "1H", 2.14, 2.80, "GSH"),
            SpinSite(2, "GSH_Glu_Hb2", "1H", 2.17, 2.80, "GSH"),
            SpinSite(3, "GSH_Glu_Hg1", "1H", 2.53, 2.80, "GSH"),
            SpinSite(4, "GSH_Glu_Hg2", "1H", 2.57, 2.80, "GSH"),
            SpinSite(5, "GSH_Cys_Ha", "1H", 4.56, 2.80, "GSH"),
            SpinSite(6, "GSH_Cys_Hb1", "1H", 2.93, 2.80, "GSH"),
            SpinSite(7, "GSH_Cys_Hb2", "1H", 2.97, 2.80, "GSH"),
            SpinSite(8, "GSH_Gly_Ha1", "1H", 3.76, 2.80, "GSH"),
            SpinSite(9, "GSH_Gly_Ha2", "1H", 3.78, 2.80, "GSH"),
        ]
        couplings = [
            SpinCoupling(0, 1, 7.1, 0.0, "homonuclear"),
            SpinCoupling(0, 2, 5.2, 0.0, "homonuclear"),
            SpinCoupling(1, 2, -14.4, 0.0, "homonuclear"),
            SpinCoupling(3, 4, -15.2, 0.0, "homonuclear"),
            SpinCoupling(1, 3, 7.4, 0.0, "homonuclear"),
            SpinCoupling(1, 4, 7.9, 0.0, "homonuclear"),
            SpinCoupling(2, 3, 7.8, 0.0, "homonuclear"),
            SpinCoupling(2, 4, 7.2, 0.0, "homonuclear"),
            SpinCoupling(5, 6, 7.3, 0.0, "homonuclear"),
            SpinCoupling(5, 7, 4.9, 0.0, "homonuclear"),
            SpinCoupling(6, 7, -14.1, 0.0, "homonuclear"),
            SpinCoupling(8, 9, -17.3, 0.0, "homonuclear"),
            # Weak long-range peptide-backbone carbonyl coupling linking sub-blocks
            SpinCoupling(4, 5, 0.85, 0.0, "homonuclear"),
            SpinCoupling(5, 8, 0.65, 0.0, "homonuclear"),
        ]
        return _compile_spin_system("GSH_10q", 2, sites, couplings, proton_freq_mhz, t2_star_sec, {"pubchem_cid": 124886})

    if key == "GSSG":
        # Oxidized Glutathione Disulfide monomer-equivalent / coupled Cys-S-S-Cys 10q signature (BMRB bmse000046)
        sites = [
            SpinSite(0, "GSSG_Glu_Ha", "1H", 3.78, 2.80, "GSSG"),
            SpinSite(1, "GSSG_Glu_Hb1", "1H", 2.15, 2.80, "GSSG"),
            SpinSite(2, "GSSG_Glu_Hb2", "1H", 2.18, 2.80, "GSSG"),
            SpinSite(3, "GSSG_Glu_Hg1", "1H", 2.52, 2.80, "GSSG"),
            SpinSite(4, "GSSG_Glu_Hg2", "1H", 2.56, 2.80, "GSSG"),
            SpinSite(5, "GSSG_Cys_Ha", "1H", 4.73, 2.80, "GSSG"),
            SpinSite(6, "GSSG_Cys_Hb1", "1H", 2.97, 2.80, "GSSG"),
            SpinSite(7, "GSSG_Cys_Hb2", "1H", 3.29, 2.80, "GSSG"),
            SpinSite(8, "GSSG_Gly_Ha1", "1H", 3.77, 2.80, "GSSG"),
            SpinSite(9, "GSSG_Gly_Ha2", "1H", 3.79, 2.80, "GSSG"),
        ]
        couplings = [
            SpinCoupling(0, 1, 7.0, 0.0, "homonuclear"),
            SpinCoupling(0, 2, 5.4, 0.0, "homonuclear"),
            SpinCoupling(1, 2, -14.5, 0.0, "homonuclear"),
            SpinCoupling(3, 4, -15.3, 0.0, "homonuclear"),
            SpinCoupling(1, 3, 7.5, 0.0, "homonuclear"),
            SpinCoupling(1, 4, 7.8, 0.0, "homonuclear"),
            SpinCoupling(2, 3, 7.7, 0.0, "homonuclear"),
            SpinCoupling(2, 4, 7.3, 0.0, "homonuclear"),
            SpinCoupling(5, 6, 9.2, 0.0, "homonuclear"),
            SpinCoupling(5, 7, 4.3, 0.0, "homonuclear"),
            SpinCoupling(6, 7, -14.3, 0.0, "homonuclear"),
            SpinCoupling(8, 9, -17.2, 0.0, "homonuclear"),
            SpinCoupling(4, 5, 0.85, 0.0, "homonuclear"),
            SpinCoupling(5, 8, 0.65, 0.0, "homonuclear"),
        ]
        return _compile_spin_system("GSSG_10q", 2, sites, couplings, proton_freq_mhz, t2_star_sec, {"pubchem_cid": 65359})

    raise ValueError(f"Unknown metabolite: {metabolite}")


def build_rung1_fluoropyrimidine_14q(proton_freq_mhz: float = 60.0) -> NMRSpinSystemModel:
    """
    14-qubit Fluoropyrimidine Cardiotoxicity Register matching all 14 logical qubits
    of the 18q Flag-Verified [[16, 14, 2]] Quantinuum Iceberg QED code:
      q0..q3:  FBAL (4q: H2, H3a, H3b, F2)
      q4..q7:  DHFU (4q: H5, H6a, H6b, F5)
      q8..q9:  5-FU (2q: H6, F5)
      q10..q12: Fluoroacetate FAC cardiotoxic downstream metabolite CH2F-COO- (3q: Ha, Hb, F)
      q13:     Plasma Lactate CH(alpha) quartet center marker (1q: 4.11 ppm)
    Includes weak intermolecular macromolecular-crowding residual dipolar couplings (1.2-2.4 Hz)
    connecting co-bound fluoropyrimidine catabolites in viscous serum.
    """
    sites = [
        # FBAL (0..3)
        SpinSite(0, "FBAL_H2", "1H", 4.96, 4.00, "FBAL"),
        SpinSite(1, "FBAL_H3a", "1H", 3.31, 4.00, "FBAL"),
        SpinSite(2, "FBAL_H3b", "1H", 3.45, 4.00, "FBAL"),
        SpinSite(3, "FBAL_F2", "19F", -189.60, -190.00, "FBAL"),
        # DHFU (4..7)
        SpinSite(4, "DHFU_H5", "1H", 5.21, 4.00, "DHFU"),
        SpinSite(5, "DHFU_H6a", "1H", 3.62, 4.00, "DHFU"),
        SpinSite(6, "DHFU_H6b", "1H", 3.74, 4.00, "DHFU"),
        SpinSite(7, "DHFU_F5", "19F", -203.40, -190.00, "DHFU"),
        # 5-FU (8..9)
        SpinSite(8, "5FU_H6", "1H", 7.66, 4.00, "5FU"),
        SpinSite(9, "5FU_F5", "19F", -171.20, -190.00, "5FU"),
        # Fluoroacetate FAC (10..12)
        SpinSite(10, "FAC_Ha", "1H", 4.71, 4.00, "FAC"),
        SpinSite(11, "FAC_Hb", "1H", 4.82, 4.00, "FAC"),
        SpinSite(12, "FAC_F", "19F", -217.60, -190.00, "FAC"),
        # Lactate CH (13)
        SpinSite(13, "Lac_CH", "1H", 4.11, 4.00, "Lactate"),
    ]
    couplings = [
        # FBAL intra
        SpinCoupling(1, 2, -14.1, 0.0, "homonuclear"),
        SpinCoupling(0, 1, 6.9, 0.0, "homonuclear"),
        SpinCoupling(0, 2, 3.6, 0.0, "homonuclear"),
        SpinCoupling(0, 3, 48.6, 0.0, "heteronuclear"),
        SpinCoupling(1, 3, 28.1, 0.0, "heteronuclear"),
        SpinCoupling(2, 3, 15.6, 0.0, "heteronuclear"),
        # DHFU intra
        SpinCoupling(5, 6, -13.6, 0.0, "homonuclear"),
        SpinCoupling(4, 5, 5.8, 0.0, "homonuclear"),
        SpinCoupling(4, 6, 3.4, 0.0, "homonuclear"),
        SpinCoupling(4, 7, 46.8, 0.0, "heteronuclear"),
        SpinCoupling(5, 7, 27.2, 0.0, "heteronuclear"),
        SpinCoupling(6, 7, 12.4, 0.0, "heteronuclear"),
        # 5-FU intra
        SpinCoupling(8, 9, 5.4, 0.0, "heteronuclear"),
        # FAC intra
        SpinCoupling(10, 11, -14.8, 0.0, "homonuclear"),
        SpinCoupling(10, 12, 47.9, 0.0, "heteronuclear"),
        SpinCoupling(11, 12, 47.9, 0.0, "heteronuclear"),
        # Weak macromolecular-bound co-pocket residual dipolar bridges (coupled 14q register)
        SpinCoupling(2, 5, 0.0, 2.2, "homonuclear"),
        SpinCoupling(6, 8, 0.0, 1.8, "homonuclear"),
        SpinCoupling(0, 10, 0.0, 2.4, "homonuclear"),
        SpinCoupling(11, 13, 0.0, 1.9, "homonuclear"),
    ]
    return _compile_spin_system(
        "Rung1_Fluoropyrimidine_Cardiotoxicity_14q",
        1,
        sites,
        couplings,
        proton_freq_mhz=proton_freq_mhz,
        t2_star_sec=0.40,
        extra_meta={"clinical_pathway": "NHS SACT 5-FU -> DHFU -> FBAL/FAC Coronary Vasospasm & Cardiotoxicity TDM"},
    )


def build_rung2_glutathione_disulfide_20q(proton_freq_mhz: float = 60.0) -> NMRSpinSystemModel:
    """
    20-qubit Contiguous Oxidized Glutathione Disulfide (GSSG, PubChem CID 65359) Spin Network:
    Two covalently disulfide-linked (Cys-S-S-Cys') gamma-Glu-Cys-Gly chains (10q + 10q = 20q)
    connected across the disulfide bridge via through-space residual dipolar + 4-bond Cys(beta)-S-S-Cys'(beta')
    spin couplings in macromolecular cytosol/plasma.
    """
    chain_a = build_single_metabolite_spin_system("GSSG", proton_freq_mhz=proton_freq_mhz)
    sites: list[SpinSite] = []
    for s in chain_a.sites:
        sites.append(SpinSite(s.index, f"A_{s.label}", s.isotope, s.delta_ppm, s.ref_ppm, "GSSG_ChainA"))
    # Slight conformational asymmetry across the Cys-S-S-Cys' disulfide dihedral (~0.02-0.04 ppm)
    asym_shifts = [0.015, -0.020, 0.025, -0.015, 0.020, 0.035, -0.030, 0.040, -0.010, 0.015]
    for s, d_ppm in zip(chain_a.sites, asym_shifts):
        sites.append(
            SpinSite(s.index + 10, f"B_{s.label}", s.isotope, round(s.delta_ppm + d_ppm, 4), s.ref_ppm, "GSSG_ChainB")
        )

    couplings: list[SpinCoupling] = list(chain_a.couplings)
    for c in chain_a.couplings:
        couplings.append(SpinCoupling(c.u + 10, c.v + 10, c.j_scalar_hz, c.d_dipolar_hz, c.kind))

    # Cross-disulfide bridge (Cys6/7 <-> Cys16/17, ~2.9-3.8 A across C_beta-S-S-C_beta' chi_3 = +/-90 deg)
    cross_bridge = [
        SpinCoupling(6, 16, 1.4, -6.8, "homonuclear"),
        SpinCoupling(6, 17, 0.9, 5.2, "homonuclear"),
        SpinCoupling(7, 16, 0.9, 4.9, "homonuclear"),
        SpinCoupling(7, 17, 1.3, -6.1, "homonuclear"),
        SpinCoupling(5, 15, 0.0, 3.4, "homonuclear"),
        SpinCoupling(3, 13, 0.0, -2.6, "homonuclear"),
        SpinCoupling(8, 18, 0.0, 2.2, "homonuclear"),
    ]
    couplings.extend(cross_bridge)
    return _compile_spin_system(
        "Rung2_Glutathione_Disulfide_Redox_20q",
        2,
        sites,
        couplings,
        proton_freq_mhz=proton_freq_mhz,
        t2_star_sec=0.32,
        extra_meta={
            "pubchem_cid": 65359,
            "bmrb_id": "bmse000046",
            "clinical_pathway": "CISD1 Ferroptosis & Acute Ischemic Stroke / Sepsis GSH:GSSG Redox Triage",
        },
    )


def build_rung3_albumin_1ao6_pocket_48q(
    proton_freq_mhz: float = 60.0,
    s_align: float = 2.0e-3,
    n_qubits: int = 48,
) -> NMRSpinSystemModel:
    """
    48-qubit 3D Residual-Dipolar + Scalar-Coupled Sudlow Site IIA Binding Pocket Spin Bath
    extracted deterministically from experimental 2.50 A RCSB PDB 1AO6 (*Homo sapiens* Serum Albumin,
    Sugio et al., Protein Eng. 1999;12:439-446, PMID: 10388840, CC0 1.0) bound to FBAL/5-FU.
    """
    if not ALBUMIN_PDB.exists():
        raise FileNotFoundError(f"Missing PDB 1AO6 Chain A coordinate file at {ALBUMIN_PDB}")

    pdb_bytes = ALBUMIN_PDB.read_bytes()
    pdb_sha256 = hashlib.sha256(pdb_bytes).hexdigest()

    # Canonical Sudlow Site IIA binding-cavity residues surrounding Trp214 & cationic drug anchor
    sudlow_residues = [199, 211, 214, 215, 218, 219, 222, 223, 238, 242, 257, 264, 290, 291]
    res_set = set(sudlow_residues)

    # Empirical 1H chemical shift table by (resname, heavy_atom_class) in ppm
    ppm_lookup: dict[tuple[str, str], float] = {
        ("TRP", "CD1"): 7.24, ("TRP", "CE3"): 7.52, ("TRP", "CZ3"): 7.08, ("TRP", "CH2"): 7.16, ("TRP", "CZ2"): 7.41,
        ("PHE", "CD1"): 7.22, ("PHE", "CD2"): 7.25, ("PHE", "CE1"): 7.31, ("PHE", "CE2"): 7.33, ("PHE", "CZ"): 7.28,
        ("HIS", "CD2"): 7.14, ("HIS", "CE1"): 7.92,
        ("LYS", "CB"): 1.76, ("LYS", "CG"): 1.43, ("LYS", "CD"): 1.68, ("LYS", "CE"): 2.99,
        ("ARG", "CB"): 1.81, ("ARG", "CG"): 1.63, ("ARG", "CD"): 3.21,
        ("LEU", "CB"): 1.62, ("LEU", "CG"): 1.54, ("LEU", "CD1"): 0.91, ("LEU", "CD2"): 0.87,
        ("ILE", "CB"): 1.86, ("ILE", "CG1"): 1.38, ("ILE", "CG2"): 0.92, ("ILE", "CD1"): 0.84,
        ("ALA", "CB"): 1.39,
    }

    pocket_heavy: list[tuple[int, str, str, np.ndarray]] = []
    for ln in pdb_bytes.decode("utf-8").splitlines():
        if not ln.startswith("ATOM  "):
            continue
        resseq = int(ln[22:26].strip())
        if resseq not in res_set:
            continue
        atom_name = ln[12:16].strip()
        resname = ln[17:20].strip()
        if atom_name == "CA" or (resname, atom_name) in ppm_lookup:
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=float)
            pocket_heavy.append((resseq, resname, atom_name, xyz))

    # Deterministic canonical sort by (resseq, atom_name) — AGENTS.md Rule 3
    pocket_heavy.sort(key=lambda row: (row[0], row[2]))

    # Compute pocket centroid to place bound 4-spin FBAL + 2-spin 5-FU probe at Sudlow Site IIA center
    centroid = np.mean(np.stack([row[3] for row in pocket_heavy], axis=0), axis=0)

    # Select top (n_qubits - 6) pocket protons closest to the Sudlow Site IIA drug centroid
    pocket_by_dist = sorted(
        pocket_heavy,
        key=lambda row: (round(float(np.linalg.norm(row[3] - centroid)), 4), row[0], row[2]),
    )[: max(0, n_qubits - 6)]
    pocket_by_dist.sort(key=lambda row: (row[0], row[2]))

    sites: list[SpinSite] = []
    # 0..3: Bound FBAL (4q: H2, H3a, H3b, F2) + 4..5: Co-bound 5-FU (2q: H6, F5)
    ligand_offsets = [
        ("FBAL_H2", "1H", 4.99, 3.80, "FBAL", np.array([0.0, 0.0, 0.0])),
        ("FBAL_H3a", "1H", 3.34, 3.80, "FBAL", np.array([1.78, 0.42, -0.35])),
        ("FBAL_H3b", "1H", 3.48, 3.80, "FBAL", np.array([1.62, -1.28, 0.24])),
        ("FBAL_F2", "19F", -189.35, -189.00, "FBAL", np.array([-1.32, 0.85, 0.60])),
        ("5FU_H6", "1H", 7.62, 3.80, "5FU", np.array([-2.35, -1.15, -0.80])),
        ("5FU_F5", "19F", -171.45, -189.00, "5FU", np.array([-3.40, -0.25, -1.55])),
    ]
    for idx, (lbl, iso, ppm, ref_p, mol, off) in enumerate(ligand_offsets[: min(6, n_qubits)]):
        pt = centroid + off
        sites.append(SpinSite(idx, lbl, iso, ppm, ref_p, mol, (float(pt[0]), float(pt[1]), float(pt[2]))))

    # 6..(n_qubits-1): Real 1AO6 Sudlow Site IIA protons (offset 1.09 A C-H vector radially toward pocket center)
    for offset_idx, (resseq, resname, atom_name, heavy_xyz) in enumerate(pocket_by_dist, start=len(sites)):
        vec = centroid - heavy_xyz
        norm = float(np.linalg.norm(vec))
        unit = (vec / norm) if norm > 1e-6 else np.array([1.0, 0.0, 0.0])
        h_xyz = heavy_xyz + 1.08 * unit
        base_ppm = ppm_lookup.get((resname, atom_name), 4.22)
        # Subtle deterministic ring-current / local dielectric micro-shift (+/-0.06 ppm) from crystal z-coordinate
        micro = 0.04 * math.sin(0.37 * resseq + 0.19 * h_xyz[2])
        sites.append(
            SpinSite(
                offset_idx,
                f"{resname}{resseq}_{atom_name}H",
                "1H",
                round(base_ppm + micro, 4),
                3.80,
                "HSA_1AO6_SudlowIIA",
                (float(h_xyz[0]), float(h_xyz[1]), float(h_xyz[2])),
            )
        )

    couplings: list[SpinCoupling] = [
        SpinCoupling(1, 2, -14.1, 4.2, "homonuclear"),
        SpinCoupling(0, 1, 6.9, -3.1, "homonuclear"),
        SpinCoupling(0, 2, 3.6, 2.7, "homonuclear"),
        SpinCoupling(0, 3, 48.6, -5.4, "heteronuclear"),
        SpinCoupling(1, 3, 28.1, 2.9, "heteronuclear"),
        SpinCoupling(2, 3, 15.6, -2.1, "heteronuclear"),
        SpinCoupling(4, 5, 5.4, -3.8, "heteronuclear"),
    ]

    # Add 3D PDB 1AO6 intra-residue scalar + inter-residue residual dipolar couplings (r <= 6.2 A, top 6 neighbors/spin)
    coords = np.array([s.coord_xyz for s in sites], dtype=float)
    existing_pairs = {(min(c.u, c.v), max(c.u, c.v)) for c in couplings}
    candidate_dipolar: list[tuple[float, int, int, float, float, str]] = []
    for u in range(len(sites)):
        for v in range(u + 1, len(sites)):
            if (u, v) in existing_pairs:
                continue
            r_vec = coords[v] - coords[u]
            dist = float(np.linalg.norm(r_vec))
            if dist < 1.35 or dist > 6.40:
                continue
            cos_theta = float(r_vec[2] / dist)
            gamma_scale = 1.0
            kind = "homonuclear"
            if sites[u].isotope != sites[v].isotope:
                kind = "heteronuclear"
                gamma_scale = IUPAC_GAMMA_RAD_S_T["19F"] / IUPAC_GAMMA_RAD_S_T["1H"]
            d_hz = -s_align * (DIPOLAR_1H_1H_HZ_A3 * gamma_scale / (dist ** 3)) * (3.0 * (cos_theta ** 2) - 1.0)
            # Clamp extreme sub-1.8 A steric clashes to physical +/- 24 Hz RDC ceiling
            d_hz = max(-24.0, min(24.0, d_hz))
            same_res = (
                u >= 6
                and v >= 6
                and sites[u].label.split("_")[0] == sites[v].label.split("_")[0]
                and dist <= 3.15
            )
            j_hz = 7.4 if (same_res and kind == "homonuclear") else 0.0
            strength = abs(j_hz) + abs(d_hz)
            if strength >= 1.15:
                candidate_dipolar.append((strength, u, v, j_hz, d_hz, kind))

    # Keep top degree-bounded 3D network (degree <= 6) so edge-colored layers remain compact & physically dense
    candidate_dipolar.sort(key=lambda item: (-round(item[0], 6), item[1], item[2]))
    deg = [0] * len(sites)
    for c in couplings:
        deg[c.u] += 1
        deg[c.v] += 1
    for _, u, v, j_hz, d_hz, kind in candidate_dipolar:
        if deg[u] < 6 and deg[v] < 6:
            couplings.append(SpinCoupling(u, v, round(j_hz, 3), round(d_hz, 3), kind))
            deg[u] += 1
            deg[v] += 1

    return _compile_spin_system(
        f"Rung3_HSA_1AO6_SudlowIIA_{n_qubits}q",
        3,
        sites,
        couplings,
        proton_freq_mhz=proton_freq_mhz,
        t2_star_sec=0.22,
        extra_meta={
            "rcsb_pdb_id": "1AO6",
            "pdb_resolution_angstrom": 2.50,
            "pdb_pmid": "10388840",
            "pdb_chainA_sha256": pdb_sha256,
            "alignment_order_parameter_S": s_align,
            "sudlow_site_iia_residues": sudlow_residues,
            "mean_graph_degree": round(float(np.mean(deg)), 3),
        },
    )
