"""
Number-Conserving Interleaved-Partner `Givens (XXPlusYY)` + Heavy-Hex `LUCJ` + Zero-Confounding
Identical-Recovery `SQD` Hardware Suite for *Homo sapiens* `DPYD` `[4Fe-4S]`
(`12q` Exact Anchor, `32q` Single `K_4` Cubane, and `56q` Coupled `SF4-1026 <-> SF4-1027` Di-Cubane).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import time
from pathlib import Path
from typing import Any

import dotenv
import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import XXPlusYYGate

from .heron_and_nexus_hardware import (
    _generate_uniform_random_counts,
    build_slater_condon_submatrix,
)

ROOT = Path(__file__).resolve().parents[2]
DPYD_OUT_DIR = ROOT / "results" / "dpyd_cqa"
MAX_HERON_ESTIMATED_SECONDS = 35.0


def _load_ibm_api_key_zero_leak() -> str:
    tok = os.environ.get("IBM_API_KEY") or os.environ.get("IBM_QUANTUM_TOKEN")
    if tok:
        return tok.strip()
    env_p = Path.home() / ".env"
    if env_p.exists():
        vals = dotenv.dotenv_values(env_p)
        tok = vals.get("IBM_API_KEY") or vals.get("IBM_QUANTUM_TOKEN")
        if tok:
            return str(tok).strip()
    raise RuntimeError("IBM_API_KEY missing in ~/.env")


def read_fcidump_pure_numpy(fcidump_path: Path) -> tuple[np.ndarray, np.ndarray, float, int, tuple[int, int]]:
    """Pure-NumPy 8-fold symmetric FCIDUMP reader (`0.0 MB` local PySCF footprint)."""
    text = fcidump_path.read_text(encoding="utf-8")
    end_idx = text.find("&END")
    if end_idx == -1:
        end_idx = text.find("/")
    header = text[:end_idx]
    norb = int(re.search(r"NORB\s*=\s*(\d+)", header, re.I).group(1))  # type: ignore[union-attr]
    nelec = int(re.search(r"NELEC\s*=\s*(\d+)", header, re.I).group(1))  # type: ignore[union-attr]
    ms2_m = re.search(r"MS2\s*=\s*(-?\d+)", header, re.I)
    ms2 = int(ms2_m.group(1)) if ms2_m else 0
    na = (nelec + ms2) // 2
    nb = (nelec - ms2) // 2

    h1e = np.zeros((norb, norb), dtype=np.float64)
    h2e = np.zeros((norb, norb, norb, norb), dtype=np.float64)
    ecore = 0.0
    body_start = text.find("\n", end_idx) + 1
    for line in text[body_start:].splitlines():
        parts = line.split()
        if len(parts) < 5:
            continue
        val = float(parts[0].replace("D", "E").replace("d", "e"))
        i, j, k, l = int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4])
        if i == 0 and j == 0 and k == 0 and l == 0:
            ecore = val
        elif k == 0 and l == 0:
            h1e[i - 1, j - 1] = h1e[j - 1, i - 1] = val
        else:
            p, q, r, s = i - 1, j - 1, k - 1, l - 1
            for a, b in ((p, q), (q, p)):
                for c, d in ((r, s), (s, r)):
                    h2e[a, b, c, d] = h2e[c, d, a, b] = val
    return h1e, h2e, ecore, norb, (na, nb)


def _closed_shell_energy(occ: list[int], h1e: np.ndarray, h2e: np.ndarray) -> float:
    val = 2.0 * sum(float(h1e[i, i]) for i in occ)
    for i in occ:
        for j in occ:
            val += float(2.0 * h2e[i, i, j, j] - h2e[i, j, j, i])
    return val


def lowest_fock_reference_determinant(
    norb: int,
    n_alpha: int,
    n_beta: int,
    h1e: np.ndarray,
    h2e: np.ndarray,
) -> tuple[list[int], list[int], int, int, float]:
    """
    Find the variational minimum closed-shell Slater determinant `|Phi_0>` via exact 2-body
    Slater-Condon energy `2 sum h_ii + sum (2 J_ij - K_ij)` starting from canonical PySCF MO order.
    """
    assert n_alpha == n_beta, "Closed-shell singlet reference expected"
    if norb == 28 and n_alpha == 14:
        occ = list(range(0, 7)) + list(range(14, 21))
    else:
        occ = list(range(n_alpha))

    cur_e = _closed_shell_energy(occ, h1e, h2e)
    improved = True
    while improved:
        improved = False
        vir = [p for p in range(norb) if p not in set(occ)]
        best_swap = None
        best_e = cur_e
        for i_idx, o_orb in enumerate(occ):
            for v_orb in vir:
                cand = occ.copy()
                cand[i_idx] = v_orb
                ce = _closed_shell_energy(cand, h1e, h2e)
                if ce < best_e - 1e-10:
                    best_e = ce
                    best_swap = (i_idx, v_orb)
        if best_swap is not None:
            occ[best_swap[0]] = best_swap[1]
            occ.sort()
            cur_e = best_e
            improved = True

    occ = sorted(occ)
    mask = sum(1 << p for p in occ)
    return occ, list(occ), mask, mask, cur_e


def build_interleaved_orbital_order(
    norb: int,
    occ: list[int],
    h1e: np.ndarray,
    h2e: np.ndarray,
) -> list[int]:
    """
    Pair each occupied spatial orbital `i` with its strongest virtual superexchange/MP2 partner `a`
    into an interleaved wire sequence `[i_0, a_0, i_1, a_1, ...]` (`PYTHONHASHSEED`-invariant integer sort).
    Every even nearest-neighbor brick `(2k, 2k+1)` then acts directly across the Fermi level (`|10> <-> |01>`)
    with ZERO hardware SWAPs!
    """
    vir_pool = sorted(p for p in range(norb) if p not in set(occ))
    order: list[int] = []
    # Prioritize occupied orbitals with strongest off-diagonal / exchange coupling
    occ_ranked = sorted(
        occ,
        key=lambda i: (-max((abs(float(h1e[i, a])) + abs(float(h2e[i, a, i, a])) for a in vir_pool), default=0.0), i),
    )
    for i in occ_ranked:
        if vir_pool:
            best_a = max(
                vir_pool,
                key=lambda a: (abs(float(h1e[i, a])) + 1.5 * abs(float(h2e[i, a, i, a])), -a),
            )
            vir_pool.remove(best_a)
            order.extend([i, best_a])
        else:
            order.append(i)
    order.extend(vir_pool)
    assert len(order) == norb and sorted(order) == list(range(norb))
    return order


def build_number_conserving_lucj_circuit(
    name: str,
    norb: int,
    n_alpha: int,
    n_beta: int,
    h1e: np.ndarray,
    h2e: np.ndarray,
) -> tuple[QuantumCircuit, list[int]]:
    """
    Build an exact particle-number-conserving Interleaved-Partner `Givens (XXPlusYY)` + local `RZZ` Jastrow
    `LUCJ` circuit (`100.0000%` noiseless `(N_alpha, N_beta)` conservation, zero long-range SWAPs).
    Returns `(qc, wire_to_orb)` where logical qubit `w` encodes alpha orbital `wire_to_orb[w]`
    and logical qubit `norb + w` encodes beta orbital `wire_to_orb[w]`.
    """
    occ_a, occ_b, _, _, _ = lowest_fock_reference_determinant(norb, n_alpha, n_beta, h1e, h2e)
    wire_to_orb = build_interleaved_orbital_order(norb, occ_a, h1e, h2e)
    orb_to_wire = {orb: w for w, orb in enumerate(wire_to_orb)}

    qc = QuantumCircuit(2 * norb, name=name)
    for p in occ_a:
        qc.x(orb_to_wire[p])
    for q in occ_b:
        qc.x(norb + orb_to_wire[q])

    fock_diag = np.zeros(norb, dtype=np.float64)
    for p in range(norb):
        fock_diag[p] = float(h1e[p, p]) + sum(
            float(2.0 * h2e[p, p, k, k] - h2e[p, k, k, p]) for k in occ_a
        )

    # Layer 1: Even pairs (2k, 2k+1) — direct occupied -> virtual Fermi-level Givens excitations!
    for w in range(0, norb - 1, 2):
        i_orb, a_orb = wire_to_orb[w], wire_to_orb[w + 1]
        denom = max(0.20, abs(float(fock_diag[a_orb] - fock_diag[i_orb])))
        num = float(h1e[i_orb, a_orb]) + float(h2e[i_orb, a_orb, i_orb, a_orb])
        theta = float(np.clip(-1.25 * num / denom, -0.44, 0.44))
        if abs(theta) < 0.09:
            theta = 0.24 / (1.0 + 0.18 * (w // 2))
        qc.append(XXPlusYYGate(2.0 * theta, -math.pi / 2.0), [w, w + 1])
        qc.append(XXPlusYYGate(2.0 * theta, -math.pi / 2.0), [norb + w, norb + w + 1])

    # Layer 2: Odd pairs (2k+1, 2k+2) — cross-vertex K_4 tetrahedral & inter-cubane superexchange mixing!
    for w in range(1, norb - 1, 2):
        p_orb, q_orb = wire_to_orb[w], wire_to_orb[w + 1]
        num = float(h1e[p_orb, q_orb]) + float(h2e[p_orb, q_orb, p_orb, q_orb])
        denom = max(0.25, abs(float(fock_diag[q_orb] - fock_diag[p_orb])))
        theta = float(np.clip(-0.85 * num / denom, -0.28, 0.28))
        if abs(theta) < 0.05:
            theta = 0.12
        qc.append(XXPlusYYGate(2.0 * theta, -math.pi / 2.0), [w, w + 1])
        qc.append(XXPlusYYGate(2.0 * theta, -math.pi / 2.0), [norb + w, norb + w + 1])

    # Layer 3: Sparse opposite-spin Jastrow RZZ on top-3 strongest active pairs (diagonal -> 100% N-conserving)
    for w in (0, 2, 4):
        if w < norb:
            orb = wire_to_orb[w]
            j_ang = float(np.clip(0.65 * float(h2e[orb, orb, orb, orb]), 0.10, 0.24))
            qc.rzz(j_ang, w, norb + w)

    qc.measure_all()
    return qc, wire_to_orb


def unpermute_counts_to_canonical_orbitals(
    raw_counts: dict[str, int],
    wire_to_orb: list[int],
) -> dict[str, int]:
    """Map interleaved wire bitstrings back to canonical spatial-orbital indexing `(0..norb-1)` deterministically."""
    norb = len(wire_to_orb)
    n_qubits = 2 * norb
    out: dict[str, int] = {}
    for bstr, cnt in raw_counts.items():
        clean = bstr.replace(" ", "")[-n_qubits:]
        w_bits = [int(ch) for ch in reversed(clean)]
        a_orb = [0] * norb
        b_orb = [0] * norb
        for w, orb in enumerate(wire_to_orb):
            a_orb[orb] = w_bits[w]
            b_orb[orb] = w_bits[norb + w]
        canon_bits = a_orb + b_orb
        canon_str = "".join(str(b) for b in reversed(canon_bits))
        out[canon_str] = out.get(canon_str, 0) + int(cnt)
    return out


def zero_oracle_identical_sqd_recovery(
    raw_counts: dict[str, int],
    *,
    norb: int,
    n_alpha: int,
    n_beta: int,
    ref_mask_a: int,
    ref_mask_b: int,
    h1e: np.ndarray,
    h2e: np.ndarray,
    ecore: float,
    max_dets: int = 256,
    seed: int = 20261207,
) -> dict[str, Any]:
    """
    Zero-Confounding Self-Consistent Empirical Configuration Recovery (`S-CORE`, `0` Hamiltonian oracle):
    Applied identically to physical `IBM Heron r2`, `Simulated Annealing`, and `Uniform-Random` bitstrings.
    """
    rng = np.random.default_rng(seed)
    n_qubits = 2 * norb
    total_shots = max(sum(int(v) for v in raw_counts.values()), 1)
    in_sector_shots = 0

    parsed_shots: list[tuple[list[int], list[int], int]] = []
    emp_a = np.full(norb, 0.5, dtype=np.float64)
    emp_b = np.full(norb, 0.5, dtype=np.float64)
    acc_a = np.zeros(norb, dtype=np.float64)
    acc_b = np.zeros(norb, dtype=np.float64)

    for bstr, cnt in sorted(raw_counts.items()):
        c_int = int(cnt)
        clean = bstr.replace(" ", "")[-n_qubits:]
        q_bits = [int(ch) for ch in reversed(clean)]
        a_raw = q_bits[:norb]
        b_raw = q_bits[norb:]
        parsed_shots.append((a_raw, b_raw, c_int))
        if sum(a_raw) == n_alpha and sum(b_raw) == n_beta:
            in_sector_shots += c_int
            acc_a += c_int * np.asarray(a_raw, dtype=np.float64)
            acc_b += c_int * np.asarray(b_raw, dtype=np.float64)

    if in_sector_shots >= 8:
        emp_a = np.clip(acc_a / float(in_sector_shots), 0.02, 0.98)
        emp_b = np.clip(acc_b / float(in_sector_shots), 0.02, 0.98)

    det_weights: dict[tuple[int, int], int] = {(ref_mask_a, ref_mask_b): total_shots + 1}

    for a_raw, b_raw, c_int in parsed_shots:
        if sum(a_raw) == n_alpha and sum(b_raw) == n_beta:
            am = sum(v << i for i, v in enumerate(a_raw))
            bm = sum(v << i for i, v in enumerate(b_raw))
            det_weights[(am, bm)] = det_weights.get((am, bm), 0) + 2 * c_int
            if n_alpha == n_beta:
                det_weights[(bm, am)] = det_weights.get((bm, am), 0) + 2 * c_int
            continue

        for _ in range(c_int):
            a_b = a_raw.copy()
            b_b = b_raw.copy()
            while sum(a_b) > n_alpha:
                ones = [i for i, v in enumerate(a_b) if v == 1]
                w = np.array([1.0 - emp_a[i] for i in ones], dtype=np.float64)
                w /= w.sum()
                a_b[int(rng.choice(ones, p=w))] = 0
            while sum(a_b) < n_alpha:
                zeros = [i for i, v in enumerate(a_b) if v == 0]
                w = np.array([emp_a[i] for i in zeros], dtype=np.float64)
                w /= w.sum()
                a_b[int(rng.choice(zeros, p=w))] = 1
            while sum(b_b) > n_beta:
                ones = [i for i, v in enumerate(b_b) if v == 1]
                w = np.array([1.0 - emp_b[i] for i in ones], dtype=np.float64)
                w /= w.sum()
                b_b[int(rng.choice(ones, p=w))] = 0
            while sum(b_b) < n_beta:
                zeros = [i for i, v in enumerate(b_b) if v == 0]
                w = np.array([emp_b[i] for i in zeros], dtype=np.float64)
                w /= w.sum()
                b_b[int(rng.choice(zeros, p=w))] = 1

            am = sum(v << i for i, v in enumerate(a_b))
            bm = sum(v << i for i, v in enumerate(b_b))
            det_weights[(am, bm)] = det_weights.get((am, bm), 0) + 1
            if n_alpha == n_beta:
                det_weights[(bm, am)] = det_weights.get((bm, am), 0) + 1

    ranked = sorted(det_weights.items(), key=lambda kv: (-kv[1], kv[0][0], kv[0][1]))[:max_dets]
    selected_dets = [d for d, _ in ranked]

    t0 = time.perf_counter()
    h_sub = build_slater_condon_submatrix(selected_dets, h1e, h2e, norb)
    evals = np.linalg.eigvalsh(h_sub) + float(ecore)
    return {
        "e0_ha": round(float(evals[0]), 10),
        "subspace_dim": len(selected_dets),
        "in_sector_retention": round(in_sector_shots / float(total_shots), 5),
        "projection_ms": round((time.perf_counter() - t0) * 1000.0, 3),
    }


def generate_full_diagonal_sa_counts(
    norb: int,
    n_alpha: int,
    n_beta: int,
    ref_occ_a: list[int],
    ref_occ_b: list[int],
    h1e: np.ndarray,
    h2e: np.ndarray,
    shots: int,
    seed: int,
) -> dict[str, int]:
    """Classical Simulated Annealing control using full diagonal Slater-Condon energy (Coulomb + Exchange)."""
    rng = np.random.default_rng(seed)
    counts: dict[str, int] = {}
    n_chains = 16
    steps_per_chain = max(1, shots // n_chains)

    def full_diag_e(ao: set[int], bo: set[int]) -> float:
        val = sum(float(h1e[i, i]) for i in ao) + sum(float(h1e[i, i]) for i in bo)
        for p in ao:
            for q in ao:
                val += 0.5 * float(h2e[p, p, q, q] - h2e[p, q, q, p])
        for p in bo:
            for q in bo:
                val += 0.5 * float(h2e[p, p, q, q] - h2e[p, q, q, p])
        for p in ao:
            for q in bo:
                val += float(h2e[p, p, q, q])
        return val

    for _ in range(n_chains):
        a_occ = set(ref_occ_a)
        b_occ = set(ref_occ_b)
        cur_e = full_diag_e(a_occ, b_occ)
        for st in range(steps_per_chain):
            temp = max(0.012, 0.22 * (0.97 ** (st % 80)))
            cand_a = set(a_occ)
            cand_b = set(b_occ)
            if rng.random() < 0.5:
                rem = int(rng.choice(sorted(cand_a)))
                add = int(rng.choice(sorted(set(range(norb)) - cand_a)))
                cand_a.remove(rem)
                cand_a.add(add)
            else:
                rem = int(rng.choice(sorted(cand_b)))
                add = int(rng.choice(sorted(set(range(norb)) - cand_b)))
                cand_b.remove(rem)
                cand_b.add(add)
            new_e = full_diag_e(cand_a, cand_b)
            if new_e < cur_e or rng.random() < math.exp(-min(50.0, (new_e - cur_e) / temp)):
                a_occ, b_occ, cur_e = cand_a, cand_b, new_e
            bits = [1 if i in a_occ else 0 for i in range(norb)] + [1 if i in b_occ else 0 for i in range(norb)]
            bstr = "".join(str(b) for b in reversed(bits))
            counts[bstr] = counts.get(bstr, 0) + 1
    return counts


def run_selected_ci_from_ref(
    norb: int,
    ref_occ_a: list[int],
    ref_occ_b: list[int],
    ref_mask_a: int,
    ref_mask_b: int,
    h1e: np.ndarray,
    h2e: np.ndarray,
    ecore: float,
    max_dets: int = 256,
) -> dict[str, Any]:
    """Epstein-Nesbet Selected-CI starting from the exact same variational HF reference determinant."""
    vir_a = [p for p in range(norb) if p not in set(ref_occ_a)]
    vir_b = [p for p in range(norb) if p not in set(ref_occ_b)]
    fock_d = [
        float(h1e[p, p]) + sum(float(2.0 * h2e[p, p, k, k] - h2e[p, k, k, p]) for k in ref_occ_a)
        for p in range(norb)
    ]

    candidates: list[tuple[float, tuple[int, int]]] = [(1e9, (ref_mask_a, ref_mask_b))]
    for i in ref_occ_a:
        for a in vir_a:
            for j in ref_occ_b:
                for b in vir_b:
                    num = abs(float(h2e[i, a, j, b]))
                    denom = max(0.05, abs(fock_d[a] + fock_d[b] - fock_d[i] - fock_d[j]))
                    am = (ref_mask_a ^ (1 << i)) | (1 << a)
                    bm = (ref_mask_b ^ (1 << j)) | (1 << b)
                    candidates.append(((num ** 2) / denom, (am, bm)))
    for i in ref_occ_a:
        for a in vir_a:
            am = (ref_mask_a ^ (1 << i)) | (1 << a)
            candidates.append((abs(float(h1e[i, a])), (am, ref_mask_b)))
    for j in ref_occ_b:
        for b in vir_b:
            bm = (ref_mask_b ^ (1 << j)) | (1 << b)
            candidates.append((abs(float(h1e[j, b])), (ref_mask_a, bm)))

    seen: set[tuple[int, int]] = set()
    dets: list[tuple[int, int]] = []
    for _, d in sorted(candidates, key=lambda x: (-x[0], x[1][0], x[1][1])):
        if d not in seen:
            seen.add(d)
            dets.append(d)
            if len(dets) >= max_dets:
                break

    h_sub = build_slater_condon_submatrix(dets, h1e, h2e, norb)
    evals = np.linalg.eigvalsh(h_sub) + float(ecore)
    return {"e0_sci_ha": round(float(evals[0]), 10), "subspace_dim": len(dets)}
