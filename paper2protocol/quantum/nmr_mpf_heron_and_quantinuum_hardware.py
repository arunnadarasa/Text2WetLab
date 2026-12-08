"""
Live `< 18s` `156-Qubit` `IBM Heron r2` (`ibm_marrakesh`, `$0.00` Open Plan) + `0.00 HQC` Quantinuum
Platform `v26.2` (`18q` Flag-Verified `[[16,14,2]]` Iceberg QED on `Helios-1E-lite` & `0-SWAP` `48q`
`56q SelenePlus MPS`) Real-Time Clinical NMR Spin-Dynamics & `Qiskit MPF` Execution Module (`v2.5.0`).

Strict Zero-Confounding Identical Symmetry-Projection Invariant (`RULE[user_global]`):
  - Every secular rotating-frame NMR Hamiltonian (`Z`, `ZZ`, `XX + YY`) conserves total longitudinal
    magnetization `[H_rot, sum_q Z_q] == 0` (exact Hamming weight `W_0`).
  - Physical `156q ibm_marrakesh` bitstrings, `0.00 HQC` Quantinuum `Helios-1E-lite` / `SelenePlus`
    bitstrings, `Uniform-Random` bitstrings, and `Depolarized-Noise` control bitstrings ALL pass through
    the **exact same** zero-oracle `shared_zero_oracle_magnetization_sector_estimator` (`0` Hamiltonian
    energy/eigenvalue oracle used during filtering or repair).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import time
from typing import Any

import dotenv
import numpy as np
from qiskit import QuantumCircuit
from qiskit_addon_mpf.costs import setup_sum_of_squares_problem
from qiskit_addon_mpf.static import setup_static_lse

from paper2protocol.quantum.hqs_benchtop_nmr_hamiltonians import (
    NMRSpinSystemModel,
    b0_from_proton_mhz,
    build_rung1_fluoropyrimidine_14q,
    build_rung2_glutathione_disulfide_20q,
    build_rung3_albumin_1ao6_pocket_48q,
    isotope_larmor_mhz,
)

ROOT = Path(__file__).resolve().parents[2]
OUT_V25_DIR = ROOT / "results" / "cqa_v25"
MAX_HERON_NMR_JOB_SECONDS = 18


def load_ibm_api_key_zero_leak() -> str:
    tok = os.environ.get("IBM_API_KEY") or os.environ.get("IBM_QUANTUM_TOKEN")
    if tok:
        return tok.strip()
    env_p = Path.home() / ".env"
    if env_p.exists():
        vals = dotenv.dotenv_values(env_p)
        tok = vals.get("IBM_API_KEY") or vals.get("IBM_QUANTUM_TOKEN")
        if tok:
            return str(tok).strip()
    raise RuntimeError("IBM_API_KEY missing in environment and ~/.env")


def compute_variance_bounded_mpf_weights(
    steps: list[int] | None = None,
    max_l1_norm: float = 2.20,
) -> tuple[list[int], np.ndarray]:
    k_list = steps or [1, 2, 3]
    lse = setup_static_lse(k_list, order=2, symmetric=True)
    prob, coeffs = setup_sum_of_squares_problem(lse, max_l1_norm=max_l1_norm)
    prob.solve()
    return k_list, np.asarray(coeffs.value, dtype=float)


def default_std_nmr_initial_excited_qubits(rung: int, n_qubits: int) -> list[int]:
    """
    Deterministic initial longitudinal polarization pattern |s_0> with exact balanced
    Hamming weight W_0 = n_qubits // 2 (STD-NMR / NOESY selective saturation state):
      - Rung 1 (14q, W_0=7): Saturate donor spins {FBAL_H2(0), FBAL_H3a(1), DHFU_H5(4),
        DHFU_H6a(5), 5FU_H6(8), FAC_Ha(10), Lac_CH(13)} -> track transfer onto FBAL_H3b(2) & DHFU_H6b(6).
      - Rung 2 (20q, W_0=10): Saturate GSSG Chain A (q0..q9) -> track cross-disulfide Cys-S-S-Cys'
        transfer onto Chain B (q10..q19).
      - Rung 3 (48q, W_0=24): Saturate 24 Sudlow Site IIA Human Serum Albumin (PDB 1AO6) pocket protons
        (q6..q29: Lys199/Trp214/Arg218/Arg222/His242) -> track STD-NMR transfer onto bound FBAL/5-FU (q0..q5).
    """
    if rung == 1 and n_qubits == 14:
        return [0, 1, 4, 5, 8, 10, 13]
    if rung == 2 and n_qubits == 20:
        return list(range(0, 10))
    if rung == 3 and n_qubits == 48:
        return list(range(6, 30))
    return list(range(0, n_qubits // 2))


def build_magnetization_conserving_nmr_trotter_circuit(
    model: NMRSpinSystemModel,
    t_sec: float,
    k_steps: int,
    excited_qubits: list[int] | None = None,
    circuit_name: str | None = None,
) -> QuantumCircuit:
    """
    Build a magnetization-conserving (`[U_trotter, sum_q Z_q] == 0`) symmetric 2nd-order
    Suzuki-Trotter NMR real-time evolution circuit using deterministic Misra-Gries edge-colored layers.
    """
    n = len(model.sites)
    exc = excited_qubits if excited_qubits is not None else default_std_nmr_initial_excited_qubits(model.rung, n)
    qc = QuantumCircuit(n, name=circuit_name or f"{model.name}_t{t_sec:.4f}_k{k_steps}")
    if exc:
        qc.x(sorted(exc))

    dt = float(t_sec) / max(1, int(k_steps))
    b0 = b0_from_proton_mhz(model.proton_freq_mhz)

    # Precompute clamped rotating-frame Zeeman angles (half-step): exp(-i * (dt/2) * (-pi*d_nu) * Z) = Rz(-pi*d_nu*dt)
    zeeman_rz_half: list[tuple[int, float]] = []
    for s in model.sites:
        nu_iso = isotope_larmor_mhz(s.isotope, b0)
        d_nu = max(-45.0, min(45.0, (s.delta_ppm - s.ref_ppm) * nu_iso))
        theta_rz = -math.pi * d_nu * dt  # Rz(phi) = exp(-i * phi/2 * Z) -> phi = 2 * (dt/2) * (-pi*d_nu)
        if abs(theta_rz) > 1e-10:
            zeeman_rz_half.append((s.index, theta_rz))

    for _ in range(int(k_steps)):
        for q_idx, th in zeeman_rz_half:
            qc.rz(th, q_idx)

        # Forward half-step across Misra-Gries edge-colored commuting bond layers
        for layer in model.edge_colored_layers:
            for u, v, c_xy, c_zz in layer:
                # exp(-i * (dt/2) * (c_xy*(XX+YY) + c_zz*ZZ)); RXX(phi) = exp(-i * phi/2 * XX) -> phi = c * dt
                if abs(c_xy) > 1e-10:
                    qc.rxx(float(c_xy) * dt, int(u), int(v))
                    qc.ryy(float(c_xy) * dt, int(u), int(v))
                if abs(c_zz) > 1e-10:
                    qc.rzz(float(c_zz) * dt, int(u), int(v))

        # Reverse half-step for symmetric 2nd-order Suzuki-Trotter S_2(dt)
        for layer in reversed(model.edge_colored_layers):
            for u, v, c_xy, c_zz in layer:
                if abs(c_zz) > 1e-10:
                    qc.rzz(float(c_zz) * dt, int(u), int(v))
                if abs(c_xy) > 1e-10:
                    qc.ryy(float(c_xy) * dt, int(u), int(v))
                    qc.rxx(float(c_xy) * dt, int(u), int(v))

        for q_idx, th in zeeman_rz_half:
            qc.rz(th, q_idx)

    qc.measure_all()
    return qc


def shared_zero_oracle_magnetization_sector_estimator(
    counts: dict[str, int],
    *,
    n_qubits: int,
    target_hamming_weight: int,
    donor_qubits: list[int],
    acceptor_qubits: list[int],
    seed: int = 20261207,
) -> dict[str, Any]:
    """
    Zero-Confounding Identical Symmetry-Projection Estimator (`RULE[user_global]`):
    Applies the EXACT SAME zero-oracle Hamming-weight conservation check (`popcount(b) == W_0`)
    and neutral uniform bit-flip sector projection (for out-of-sector shots when exact postselection
    has < 16 survivors) to QPU bitstrings, classical emulator bitstrings, and Uniform-Random controls.

    Computes:
      - `in_sector_retention`: fraction of raw shots satisfying exact `[H_rot, M_z] == 0` conservation;
      - `contrast_z`: `mean_{q in donor} <Z_q> - mean_{q in acceptor} <Z_q>` (`<Z_q> = +1` for `0`, `-1` for `1`;
        since donor starts excited `|1>` (`Z=-1`) and acceptor starts `|0>` (`Z=+1`), Define spin-excitation
        contrast `P_1(donor) - P_1(acceptor)` which starts at `+1.000` at `t=0` and decays via spin transfer!);
      - `acceptor_std_transfer`: `mean_{q in acceptor} P_1(q)` (direct STD-NMR saturation transfer onto ligand/acceptor!).
    """
    rng = np.random.default_rng(seed)
    total_shots = sum(int(c) for c in counts.values())
    if total_shots == 0:
        return {
            "total_shots": 0,
            "in_sector_shots": 0,
            "in_sector_retention": 0.0,
            "donor_acceptor_contrast": 0.0,
            "acceptor_std_transfer": 0.0,
        }

    in_sector_records: list[tuple[list[int], int]] = []
    repaired_records: list[tuple[list[int], int]] = []

    for raw_bstr, cnt in sorted(counts.items()):
        clean = raw_bstr.replace(" ", "")
        if len(clean) != n_qubits:
            continue
        # Qiskit bitstring clean[0] = q_{n-1} ... clean[-1] = q_0
        bits = [1 if clean[n_qubits - 1 - q] == "1" else 0 for q in range(n_qubits)]
        w = sum(bits)
        if w == target_hamming_weight:
            in_sector_records.append((bits, int(cnt)))
            repaired_records.append((bits, int(cnt)))
        else:
            # Zero-oracle uniform random bit-flip repair to target_hamming_weight (zero donor/acceptor knowledge!)
            rep = list(bits)
            if w > target_hamming_weight:
                ones = [i for i, b in enumerate(rep) if b == 1]
                drop = rng.choice(ones, size=(w - target_hamming_weight), replace=False)
                for idx in drop:
                    rep[int(idx)] = 0
            else:
                zeros = [i for i, b in enumerate(rep) if b == 0]
                add = rng.choice(zeros, size=(target_hamming_weight - w), replace=False)
                for idx in add:
                    rep[int(idx)] = 1
            repaired_records.append((rep, int(cnt)))

    in_shots = sum(c for _, c in in_sector_records)
    active = in_sector_records if in_shots >= 16 else repaired_records
    used_exact_postselection = in_shots >= 16
    denom = max(1, sum(c for _, c in active))

    p1 = np.zeros(n_qubits, dtype=np.float64)
    for bits, cnt in active:
        for q in range(n_qubits):
            if bits[q] == 1:
                p1[q] += cnt
    p1 /= float(denom)

    donor_p1 = float(np.mean([p1[q] for q in donor_qubits])) if donor_qubits else 0.0
    acc_p1 = float(np.mean([p1[q] for q in acceptor_qubits])) if acceptor_qubits else 0.0
    return {
        "total_shots": total_shots,
        "in_sector_shots": in_shots,
        "in_sector_retention": round(in_shots / float(total_shots), 5),
        "used_exact_postselection": used_exact_postselection,
        "donor_excitation_p1": round(donor_p1, 6),
        "acceptor_std_transfer": round(acc_p1, 6),
        "donor_acceptor_contrast": round(donor_p1 - acc_p1, 6),
    }


def generate_uniform_random_bitstring_counts(n_qubits: int, shots: int, seed: int) -> dict[str, int]:
    rng = np.random.default_rng(seed)
    mat = rng.integers(0, 2, size=(shots, n_qubits))
    counts: dict[str, int] = {}
    for row in mat:
        bstr = "".join(str(int(b)) for b in row)
        counts[bstr] = counts.get(bstr, 0) + 1
    return counts


def exact_noiseless_trotter_observables_14q_20q(
    model: NMRSpinSystemModel,
    t_sec: float,
    steps_list: list[int],
    donor_qubits: list[int],
    acceptor_qubits: list[int],
) -> dict[str, Any]:
    """Compute exact noiseless continuous-time exp(-iHt) and k-step Suzuki-Trotter observables for 14q and 20q."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import expm_multiply

    n = len(model.sites)
    dim = 1 << n
    idx_arr = np.arange(dim, dtype=np.int64)
    b0 = b0_from_proton_mhz(model.proton_freq_mhz)
    diag_z = np.zeros(dim, dtype=np.float64)
    for s in model.sites:
        nu_iso = isotope_larmor_mhz(s.isotope, b0)
        d_nu = max(-45.0, min(45.0, (s.delta_ppm - s.ref_ppm) * nu_iso))
        diag_z += (-math.pi * d_nu) * (1.0 - 2.0 * ((idx_arr >> s.index) & 1).astype(np.float64))

    diag_zz = np.zeros(dim, dtype=np.float64)
    h_off = sp.csr_matrix((dim, dim), dtype=np.complex128)
    layer_mats = []
    for layer in model.edge_colored_layers:
        lmat = sp.csr_matrix((dim, dim), dtype=np.complex128)
        for u, v, c_xy, c_zz in layer:
            ui, vi = int(u), int(v)
            zu = 1.0 - 2.0 * ((idx_arr >> ui) & 1).astype(np.float64)
            zv = 1.0 - 2.0 * ((idx_arr >> vi) & 1).astype(np.float64)
            zz_v = float(c_zz) * (zu * zv)
            diag_zz += zz_v
            pm = sp.diags(zz_v.astype(np.complex128), format="csr")
            if abs(float(c_xy)) > 1e-12:
                mask = ((idx_arr >> ui) & 1) != ((idx_arr >> vi) & 1)
                src = idx_arr[mask]
                dst = src ^ ((1 << ui) | (1 << vi))
                xym = sp.csr_matrix((np.full(src.shape[0], 2.0 * float(c_xy), dtype=np.complex128), (dst, src)), shape=(dim, dim))
                pm = pm + xym
                h_off = h_off + xym
            lmat = lmat + pm
        layer_mats.append(lmat)

    h_z = sp.diags(diag_z.astype(np.complex128), format="csr")
    h_tot = sp.diags((diag_z + diag_zz).astype(np.complex128), format="csr") + h_off

    init_idx = sum(1 << q for q in donor_qubits)
    psi0 = np.zeros(dim, dtype=np.complex128)
    psi0[init_idx] = 1.0

    def measure_vec(vec: np.ndarray) -> tuple[float, float]:
        probs = np.abs(vec) ** 2
        p1 = [float(np.sum(probs[((idx_arr >> q) & 1) == 1])) for q in range(n)]
        d_p1 = float(np.mean([p1[q] for q in donor_qubits]))
        a_p1 = float(np.mean([p1[q] for q in acceptor_qubits]))
        return d_p1 - a_p1, a_p1

    psi_ex = expm_multiply(-1j * t_sec * h_tot, psi0)
    ex_contrast, ex_transfer = measure_vec(psi_ex)

    by_k_contrast, by_k_transfer = [], []
    for k in steps_list:
        dt = t_sec / k
        cur = psi0.copy()
        for _ in range(k):
            cur = expm_multiply(-0.5j * dt * h_z, cur)
            for lm in layer_mats:
                cur = expm_multiply(-0.5j * dt * lm, cur)
            for lm in reversed(layer_mats):
                cur = expm_multiply(-0.5j * dt * lm, cur)
            cur = expm_multiply(-0.5j * dt * h_z, cur)
        c_val, tr_val = measure_vec(cur)
        by_k_contrast.append(round(c_val, 6))
        by_k_transfer.append(round(tr_val, 6))

    return {
        "exact_continuous_contrast": round(ex_contrast, 6),
        "exact_continuous_acceptor_transfer": round(ex_transfer, 6),
        "noiseless_trotter_contrast_by_k": by_k_contrast,
        "noiseless_trotter_transfer_by_k": by_k_transfer,
    }


def exact_noiseless_logical_j_network_14q(
    model_14q: NMRSpinSystemModel,
    t_sec: float,
    donor_qubits: list[int],
    acceptor_qubits: list[int],
) -> dict[str, float]:
    """Exact noiseless reference for the compiled 14q [[16,14,2]] Iceberg J-coupling unitary."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import expm_multiply

    n = len(model_14q.sites)
    dim = 1 << n
    idx_arr = np.arange(dim, dtype=np.int64)
    init_idx = sum(1 << q for q in donor_qubits)
    psi = np.zeros(dim, dtype=np.complex128)
    psi[init_idx] = 1.0

    xy_bonds: list[tuple[int, int, float]] = []
    zz_bonds: list[tuple[int, int, float]] = []
    for layer in model_14q.edge_colored_layers:
        for u, v, c_xy, c_zz in layer:
            if abs(c_xy) > 1e-9:
                xy_bonds.append((int(u), int(v), float(c_xy)))
            if abs(c_zz) > 1e-9:
                zz_bonds.append((int(u), int(v), float(c_zz)))
    half = max(1, len(xy_bonds) // 2)

    def apply_xy_list(vec: np.ndarray, bonds: list[tuple[int, int, float]]) -> np.ndarray:
        cur = vec
        for ui, vi, c_xy in bonds:
            mask = ((idx_arr >> ui) & 1) != ((idx_arr >> vi) & 1)
            src = idx_arr[mask]
            dst = src ^ ((1 << ui) | (1 << vi))
            xym = sp.csr_matrix((np.full(src.shape[0], 2.0 * c_xy, dtype=np.complex128), (dst, src)), shape=(dim, dim))
            cur = expm_multiply(-1j * t_sec * xym, cur)
        return cur

    psi = apply_xy_list(psi, xy_bonds[:half])
    diag_zz = np.zeros(dim, dtype=np.float64)
    for ui, vi, c_zz in zz_bonds:
        zu = 1.0 - 2.0 * ((idx_arr >> ui) & 1).astype(np.float64)
        zv = 1.0 - 2.0 * ((idx_arr >> vi) & 1).astype(np.float64)
        diag_zz += c_zz * (zu * zv)
    psi = np.exp(-1j * t_sec * diag_zz) * psi
    psi = apply_xy_list(psi, xy_bonds[half:])

    probs = np.abs(psi) ** 2
    p1 = [float(np.sum(probs[((idx_arr >> q) & 1) == 1])) for q in range(n)]
    d_p1 = float(np.mean([p1[q] for q in donor_qubits]))
    a_p1 = float(np.mean([p1[q] for q in acceptor_qubits]))
    return {
        "exact_logical_j_contrast": round(d_p1 - a_p1, 6),
        "exact_logical_j_acceptor_transfer": round(a_p1, 6),
    }


def build_flag_verified_iceberg_18q_nmr_hugr(
    model_14q: NMRSpinSystemModel,
    t_sec: float,
    donor_qubits: list[int],
) -> tuple[Any, dict[str, Any]]:
    """
    Compile an 18-qubit Flag-Verified `[[16, 14, 2]]` Iceberg QED logical real-time NMR spin-transfer
    `Guppy 1.3 -> HUGR` program for `Helios-1E-lite` (`0.00 HQC`):
      - Physical q0..q15: `[[16, 14, 2]]` data block (`q0` top reference, `q_{1+i}` logical spin `i`, `q15` bottom parity);
      - Depth-4 binary-tree GHZ preparation verified by hook-error flag ancilla `q16`;
      - Logical initial state |s_0>_L via weight-2 `X_L(i) = X_{1+i} X_{15}`;
      - Logical real-time Heisenberg + dipolar evolution:
          exp(-i * theta/2 * (X_L(u)X_L(v) + Y_L(u)Y_L(v))) -> 2 physical ZZPhase gates on (q_{1+u}, q_{1+v})!
          exp(-i * phi/2 * Z_L(u)Z_L(v))                    -> 1 physical ZZPhase gate on (q_{1+u}, q_{1+v})!
      - Mid-circuit `(S_X, S_Z)` syndrome QED check (`q16, q17`) + final destructive `S_Z` parity check!
    """
    from guppylang import OptimizationLevel, guppy
    from guppylang.std.angles import angle
    from guppylang.std.builtins import array, comptime, output
    from guppylang.std.qsystem import measure_and_reset, zz_phase
    from guppylang.std.quantum import cx, h, measure, qubit, s, sdg, x
    from tket.passes import PauliGraphResynthesis

    assert len(model_14q.sites) == 14
    init_logical = sorted(donor_qubits)

    # Extract homonuclear + heteronuclear bond angles in units of pi (`zz_phase(q1, q2, angle(phi_pi))` = exp(-i * pi*phi_pi/2 * ZZ))
    xy_bonds: list[tuple[int, int, float]] = []
    zz_bonds: list[tuple[int, int, float]] = []
    for layer in model_14q.edge_colored_layers:
        for u, v, c_xy, c_zz in layer:
            pu, pv = 1 + int(u), 1 + int(v)
            # exp(-i * t_sec * c_xy * (XX + YY)) => phi/2 = t_sec * c_xy => phi_pi = (2 * t_sec * c_xy) / pi
            if abs(c_xy) > 1e-9:
                xy_bonds.append((pu, pv, round((2.0 * t_sec * float(c_xy)) / math.pi, 6)))
            if abs(c_zz) > 1e-9:
                zz_bonds.append((pu, pv, round((2.0 * t_sec * float(c_zz)) / math.pi, 6)))

    half = max(1, len(xy_bonds) // 2)
    xy_first = xy_bonds[:half]
    xy_second = xy_bonds[half:]

    @guppy
    def _logical_nmr_first(qs: array[qubit, 16]) -> None:
        for u, v, ph_pi in comptime(xy_first):
            h(qs[u]); h(qs[v])
            zz_phase(qs[u], qs[v], angle(ph_pi))
            h(qs[u]); h(qs[v])
            sdg(qs[u]); sdg(qs[v]); h(qs[u]); h(qs[v])
            zz_phase(qs[u], qs[v], angle(ph_pi))
            h(qs[u]); h(qs[v]); s(qs[u]); s(qs[v])
        for u, v, z_pi in comptime(zz_bonds):
            zz_phase(qs[u], qs[v], angle(z_pi))

    @guppy
    def _logical_nmr_second(qs: array[qubit, 16]) -> None:
        for u, v, ph_pi in comptime(xy_second):
            h(qs[u]); h(qs[v])
            zz_phase(qs[u], qs[v], angle(ph_pi))
            h(qs[u]); h(qs[v])
            sdg(qs[u]); sdg(qs[v]); h(qs[u]); h(qs[v])
            zz_phase(qs[u], qs[v], angle(ph_pi))
            h(qs[u]); h(qs[v]); s(qs[u]); s(qs[v])

    @guppy
    def iceberg_18q_nmr_main() -> None:
        qs = array(qubit() for _ in range(16))
        a_x = qubit()
        a_z = qubit()

        # Depth-4 binary-tree 16q GHZ preparation + weight-2 hook flag check
        h(qs[0])
        cx(qs[0], qs[8])
        cx(qs[0], qs[4]); cx(qs[8], qs[12])
        cx(qs[0], qs[2]); cx(qs[4], qs[6]); cx(qs[8], qs[10]); cx(qs[12], qs[14])
        cx(qs[0], qs[1]); cx(qs[2], qs[3]); cx(qs[4], qs[5]); cx(qs[6], qs[7])
        cx(qs[8], qs[9]); cx(qs[10], qs[11]); cx(qs[12], qs[13]); cx(qs[14], qs[15])

        cx(qs[0], a_x)
        cx(qs[8], a_x)
        flag_prep = bool(measure_and_reset(a_x))

        # Prepare logical STD-NMR donor state |s_0>_L via X_L(i) = X_{1+i} X_{15}
        for li in comptime(init_logical):
            x(qs[1 + li])
            x(qs[15])

        _logical_nmr_first(qs)

        # Mid-circuit (S_X, S_Z) syndrome extraction
        h(a_x)
        for idx in comptime(list(range(16))):
            cx(a_x, qs[idx])
            cx(qs[idx], a_z)
        h(a_x)
        mid_sx = bool(measure_and_reset(a_x))
        mid_sz = bool(measure_and_reset(a_z))

        _logical_nmr_second(qs)

        # Final S_X ancilla check + destructive Z-basis logical readout
        h(a_x)
        for idx in comptime(list(range(16))):
            cx(a_x, qs[idx])
        h(a_x)
        final_sx = bool(measure(a_x))
        _ = bool(measure(a_z))

        raw_bits = array(bool(measure(q)) for q in qs)
        output("flag_prep", int(flag_prep))
        output("mid_sx", int(mid_sx))
        output("mid_sz", int(mid_sz))
        output("final_sx", int(final_sx))
        output("c", array(int(b) for b in raw_bits))

    pkg_min = iceberg_18q_nmr_main.with_opt_level(OptimizationLevel.Minimal).compile()
    min_bytes = len(bytes(pkg_min.to_bytes()))
    pkg_opt = (
        iceberg_18q_nmr_main.with_opt_level(OptimizationLevel.Default)
        .with_optimization(PauliGraphResynthesis())
        .compile()
    )
    opt_bytes = bytes(pkg_opt.to_bytes())
    # Note: Do NOT attach _set_platform_config on Nexus-hosted 0.00 HQC Helios-1E-lite (avoids ld.lld ___set_leakage_repump symbol error)
    return pkg_opt, {
        "n_physical_qubits": 18,
        "n_logical_qubits": 14,
        "minimal_hugr_bytes": min_bytes,
        "optimized_hugr_bytes": len(opt_bytes),
        "hugr_reduction_pct": round(100.0 * (1.0 - len(opt_bytes) / max(1, min_bytes)), 2),
        "hugr_sha256": hashlib.sha256(opt_bytes).hexdigest(),
        "n_logical_xy_bonds": len(xy_bonds),
        "n_logical_zz_bonds": len(zz_bonds),
    }


def decode_iceberg_18q_nmr_shots(qsys_res: Any) -> dict[str, Any]:
    """Decode 18q Flag-Verified [[16,14,2]] Iceberg NMR shots into 14-qubit logical bitstring counts."""
    counts_logical: dict[str, int] = {}
    total = 0
    flag_rej = 0
    mid_rej = 0
    final_sx_rej = 0
    final_sz_rej = 0
    kept = 0

    for shot in qsys_res.collated_shots():
        total += 1
        fp = shot.get("USER:INT:flag_prep", shot.get("flag_prep", [0]))
        msx = shot.get("USER:INT:mid_sx", shot.get("mid_sx", [0]))
        msz = shot.get("USER:INT:mid_sz", shot.get("mid_sz", [0]))
        fsx = shot.get("USER:INT:final_sx", shot.get("final_sx", [0]))
        c_arr = shot.get("USER:INT:c", shot.get("c", []))
        fp_v = int(fp[0] if isinstance(fp, list) else fp)
        mq_v = int(msx[0] if isinstance(msx, list) else msx) + int(msz[0] if isinstance(msz, list) else msz)
        fsx_v = int(fsx[0] if isinstance(fsx, list) else fsx)
        if isinstance(c_arr, list) and len(c_arr) == 1 and isinstance(c_arr[0], (list, tuple)):
            c_arr = c_arr[0]
        bits16 = [int(x) for x in c_arr]
        if len(bits16) != 16:
            continue
        if fp_v != 0:
            flag_rej += 1
            continue
        if mq_v != 0:
            mid_rej += 1
            continue
        if fsx_v != 0:
            final_sx_rej += 1
            continue
        # Destructive S_Z = Z^{\otimes 16} global parity check
        if (sum(bits16) % 2) != 0:
            final_sz_rej += 1
            continue
        kept += 1
        # Decode Z_L(i) = Z_0 * Z_{1+i} => logical bit l_i = bits16[0] XOR bits16[1+i]
        b0 = bits16[0]
        l_bits = [b0 ^ bits16[1 + i] for i in range(14)]
        bstr = "".join(str(b) for b in reversed(l_bits))
        counts_logical[bstr] = counts_logical.get(bstr, 0) + 1

    return {
        "logical_counts": counts_logical,
        "qed_stats": {
            "total_shots": total,
            "qed_kept_shots": kept,
            "qed_survival_rate": round(kept / max(1, total), 5),
            "flag_prep_rejected": flag_rej,
            "mid_qed_rejected": mid_rej,
            "final_sx_rejected": final_sx_rej,
            "final_sz_rejected": final_sz_rej,
        },
    }


def build_all_to_all_48q_1ao6_seleneplus_hugr(
    model_48q: NMRSpinSystemModel,
    t_sec: float,
    k_steps: int,
    donor_qubits: list[int],
    max_couplings: int = 36,
    first_order_step: bool = True,
) -> tuple[Any, dict[str, Any]]:
    """
    Compile a `0-SWAP` all-to-all `48-qubit` `PDB 1AO6` Sudlow Site IIA 3D Dipolar + Scalar NMR
    real-time spin-transfer `Guppy 1.3 -> HUGR` program for `56q SelenePlus MPS(chi=32)` (`0.00 HQC`),
    optimized with `PauliGraphResynthesis()`.
    """
    from guppylang import OptimizationLevel, guppy
    from guppylang.std.angles import angle
    from guppylang.std.builtins import array, comptime, output
    from guppylang.std.qsystem import rz, zz_phase
    from guppylang.std.quantum import collect_measurements, h, measure_array, qubit, s, sdg, x
    from tket.passes import PauliGraphResynthesis

    n_qubits = len(model_48q.sites)
    assert n_qubits == 48
    init_qs = sorted(donor_qubits)
    dt = float(t_sec) / max(1, int(k_steps))
    b0 = b0_from_proton_mhz(model_48q.proton_freq_mhz)

    rz_step_pi: list[tuple[int, float]] = []
    for site in model_48q.sites:
        nu_iso = isotope_larmor_mhz(site.isotope, b0)
        d_nu = max(-45.0, min(45.0, (site.delta_ppm - site.ref_ppm) * nu_iso))
        scale_z = 2.0 if first_order_step else 1.0
        phi_pi = (scale_z * (-math.pi * d_nu * dt)) / math.pi
        if abs(phi_pi) > 1e-8:
            rz_step_pi.append((site.index, round(phi_pi, 6)))

    # Flatten edge-colored couplings and deterministically prioritize ligand-pocket STD-NMR bridges + strongest 3D RDCs
    flat_terms: list[tuple[int, float, int, int, float, float]] = []
    for layer in model_48q.edge_colored_layers:
        for u, v, c_xy, c_zz in layer:
            ui, vi = (int(u), int(v)) if int(u) < int(v) else (int(v), int(u))
            is_ligand_bridge = 1 if (ui < 6) else 0
            strength = abs(float(c_xy)) + abs(float(c_zz))
            flat_terms.append((is_ligand_bridge, round(strength, 6), ui, vi, float(c_xy), float(c_zz)))
    flat_terms.sort(key=lambda row: (-row[0], -row[1], row[2], row[3]))
    selected_terms = flat_terms[: max(1, int(max_couplings))]

    pair_scale = 2.0 if first_order_step else 1.0
    xy_step_pi: list[tuple[int, int, float]] = []
    zz_step_pi: list[tuple[int, int, float]] = []
    for _, _, ui, vi, c_xy, c_zz in selected_terms:
        if abs(c_xy) > 1e-9:
            xy_step_pi.append((ui, vi, round((pair_scale * c_xy * dt) / math.pi, 6)))
        if abs(c_zz) > 1e-9:
            zz_step_pi.append((ui, vi, round((pair_scale * c_zz * dt) / math.pi, 6)))

    rz_pre = list(rz_step_pi)
    xy_fwd_all: list[tuple[int, int, float]] = []
    zz_all: list[tuple[int, int, float]] = []
    for _ in range(max(1, int(k_steps))):
        xy_fwd_all.extend(xy_step_pi)
        zz_all.extend(zz_step_pi)
        if not first_order_step:
            zz_all.extend(reversed(zz_step_pi))
            xy_fwd_all.extend(reversed(xy_step_pi))

    @guppy
    def albumin_48q_std_nmr_main() -> None:
        qs = array(qubit() for _ in range(48))
        for qi in comptime(init_qs):
            x(qs[qi])
        for q_i, ph_pi in comptime(rz_pre):
            rz(qs[q_i], angle(ph_pi))
        for u, v, xy_pi in comptime(xy_fwd_all):
            h(qs[u]); h(qs[v])
            zz_phase(qs[u], qs[v], angle(xy_pi))
            h(qs[u]); h(qs[v])
            sdg(qs[u]); sdg(qs[v]); h(qs[u]); h(qs[v])
            zz_phase(qs[u], qs[v], angle(xy_pi))
            h(qs[u]); h(qs[v]); s(qs[u]); s(qs[v])
        for u, v, z_pi in comptime(zz_all):
            zz_phase(qs[u], qs[v], angle(z_pi))
        ms = measure_array(qs)
        output("c", collect_measurements(ms))

    pkg_min = albumin_48q_std_nmr_main.with_opt_level(OptimizationLevel.Minimal).compile()
    min_b = len(bytes(pkg_min.to_bytes()))
    pkg_opt = (
        albumin_48q_std_nmr_main.with_opt_level(OptimizationLevel.Default)
        .with_optimization(PauliGraphResynthesis())
        .compile()
    )
    opt_b = bytes(pkg_opt.to_bytes())
    return pkg_opt, {
        "n_qubits": 48,
        "k_steps": k_steps,
        "t_sec": t_sec,
        "selected_couplings": len(selected_terms),
        "swap_gates_inserted": 0,
        "minimal_hugr_bytes": min_b,
        "optimized_hugr_bytes": len(opt_b),
        "hugr_reduction_pct": round(100.0 * (1.0 - len(opt_b) / max(1, min_b)), 2),
        "hugr_sha256": hashlib.sha256(opt_b).hexdigest(),
    }
