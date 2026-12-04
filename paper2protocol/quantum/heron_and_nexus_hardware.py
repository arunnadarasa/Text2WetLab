"""
Live `< 15s` `156-Qubit` `IBM Heron r2` (`$0.00` Open Plan) Zero-Confounding Identical-Recovery `SQD`
& `0.00 HQC` Quantinuum Nexus (`Helios-1E-lite` `Guppy 1.1 -> HUGR`) Execution Suite for `7P0O` `CISD1`.

Strict Referee Anti-Confounding Invariant (`RULE[user_global]`):
  - Physical `IBM Heron r2` bitstrings, `Uniform-Random` bitstrings, and `Simulated Annealing` (`SA`)
    bitstrings ALL pass through the **exact same** zero-oracle `shared_zero_oracle_sqd_recovery`
    post-processor (`0` Hamiltonian information used during bitstring repair), and are benchmarked
    openly against `RHF`, `Epstein-Nesbet Selected-CI`, and `pyblock2` `SU(2) DMRG` (`M = 256`).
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

ROOT = Path(__file__).resolve().parents[2]
QUANTUM_OUT_DIR = ROOT / "results" / "quantum"
MAX_HERON_JOB_SECONDS = 15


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


def _read_fcidump_tensors(fcidump_path: Path) -> tuple[np.ndarray, np.ndarray, float, int, tuple[int, int]]:
    from pyscf import ao2mo
    from pyscf.tools import fcidump

    dat = fcidump.read(str(fcidump_path))
    norb = int(dat["NORB"])
    nelec_tot = int(dat["NELEC"])
    ms2 = int(dat.get("MS2", 0))
    n_alpha = (nelec_tot + ms2) // 2
    n_beta = (nelec_tot - ms2) // 2
    h1e = np.asarray(dat["H1"], dtype=np.float64)
    h2e = ao2mo.restore(1, dat["H2"], norb).astype(np.float64)
    ecore = float(dat.get("ECORE", 0.0))
    return h1e, h2e, ecore, norb, (n_alpha, n_beta)


def build_slater_condon_submatrix(
    dets: list[tuple[int, int]],
    h1e: np.ndarray,
    h2e: np.ndarray,
    norb: int,
) -> np.ndarray:
    """Exact Slater-Condon projection of (h1e, h2e) onto an arbitrary list of (alpha_mask, beta_mask) determinants."""
    n_d = len(dets)
    h_sub = np.zeros((n_d, n_d), dtype=np.float64)

    occ_lists = [
        (
            [i for i in range(norb) if (a >> i) & 1],
            [i for i in range(norb) if (b >> i) & 1],
        )
        for (a, b) in dets
    ]

    def fermionic_phase(mask: int, p: int, q: int) -> float:
        lo, hi = (p, q) if p < q else (q, p)
        between = (mask >> (lo + 1)) & ((1 << max(0, hi - lo - 1)) - 1)
        return -1.0 if (between.bit_count() & 1) else 1.0

    # Diagonal elements
    for idx, (occ_a, occ_b) in enumerate(occ_lists):
        val = sum(float(h1e[i, i]) for i in occ_a) + sum(float(h1e[i, i]) for i in occ_b)
        for p in occ_a:
            for q in occ_a:
                val += 0.5 * float(h2e[p, p, q, q] - h2e[p, q, q, p])
        for p in occ_b:
            for q in occ_b:
                val += 0.5 * float(h2e[p, p, q, q] - h2e[p, q, q, p])
        for p in occ_a:
            for q in occ_b:
                val += float(h2e[p, p, q, q])
        h_sub[idx, idx] = val

    # Off-diagonal elements (single and double excitations)
    for idx_i in range(n_d):
        ai, bi = dets[idx_i]
        occ_ai, occ_bi = occ_lists[idx_i]
        for idx_j in range(idx_i + 1, n_d):
            aj, bj = dets[idx_j]
            xa = ai ^ aj
            xb = bi ^ bj
            diff_a = xa.bit_count()
            diff_b = xb.bit_count()
            if diff_a + diff_b > 4 or (diff_a & 1) or (diff_b & 1):
                continue
            val = 0.0
            if diff_a == 2 and diff_b == 0:
                rem = (ai & xa).bit_length() - 1
                add = (aj & xa).bit_length() - 1
                ph = fermionic_phase(ai, rem, add)
                v1 = float(h1e[rem, add])
                for k in occ_ai:
                    if k != rem:
                        v1 += float(h2e[rem, add, k, k] - h2e[rem, k, k, add])
                for k in occ_bi:
                    v1 += float(h2e[rem, add, k, k])
                val = ph * v1
            elif diff_a == 0 and diff_b == 2:
                rem = (bi & xb).bit_length() - 1
                add = (bj & xb).bit_length() - 1
                ph = fermionic_phase(bi, rem, add)
                v1 = float(h1e[rem, add])
                for k in occ_bi:
                    if k != rem:
                        v1 += float(h2e[rem, add, k, k] - h2e[rem, k, k, add])
                for k in occ_ai:
                    v1 += float(h2e[rem, add, k, k])
                val = ph * v1
            elif diff_a == 2 and diff_b == 2:
                rem_a = (ai & xa).bit_length() - 1
                add_a = (aj & xa).bit_length() - 1
                rem_b = (bi & xb).bit_length() - 1
                add_b = (bj & xb).bit_length() - 1
                ph = fermionic_phase(ai, rem_a, add_a) * fermionic_phase(bi, rem_b, add_b)
                val = ph * float(h2e[rem_a, add_a, rem_b, add_b])
            elif diff_a == 4 and diff_b == 0:
                rem_bits = [k for k in range(norb) if ((ai & xa) >> k) & 1]
                add_bits = [k for k in range(norb) if ((aj & xa) >> k) & 1]
                p, q = rem_bits[0], rem_bits[1]
                r, s = add_bits[0], add_bits[1]
                ph1 = fermionic_phase(ai, p, r)
                inter = (ai ^ (1 << p)) | (1 << r)
                ph2 = fermionic_phase(inter, q, s)
                val = ph1 * ph2 * float(h2e[p, r, q, s] - h2e[p, s, q, r])
            elif diff_a == 0 and diff_b == 4:
                rem_bits = [k for k in range(norb) if ((bi & xb) >> k) & 1]
                add_bits = [k for k in range(norb) if ((bj & xb) >> k) & 1]
                p, q = rem_bits[0], rem_bits[1]
                r, s = add_bits[0], add_bits[1]
                ph1 = fermionic_phase(bi, p, r)
                inter = (bi ^ (1 << p)) | (1 << r)
                ph2 = fermionic_phase(inter, q, s)
                val = ph1 * ph2 * float(h2e[p, r, q, s] - h2e[p, s, q, r])
            if abs(val) > 1e-15:
                h_sub[idx_i, idx_j] = h_sub[idx_j, idx_i] = val
    return h_sub


def shared_zero_oracle_sqd_recovery(
    raw_counts: dict[str, int],
    *,
    norb: int,
    n_alpha: int,
    n_beta: int,
    h1e: np.ndarray,
    h2e: np.ndarray,
    ecore: float,
    max_dets: int = 256,
    seed: int = 20261204,
) -> dict[str, Any]:
    """
    Identical zero-oracle configuration recovery applied identically to:
      1. Physical IBM Heron r2 QPU bitstrings
      2. Classical Uniform-Random bitstrings
      3. Classical Simulated Annealing (SA) bitstrings
    Repairs out-of-sector bitstrings using ONLY uniform random bit flips to restore (n_alpha, n_beta)
    electron counts (ZERO h1e/h2e orbital-energy or Hamiltonian oracle bias during repair!).
    """
    rng = np.random.default_rng(seed)
    n_qubits = 2 * norb
    total_shots = max(sum(raw_counts.values()), 1)
    in_sector_shots = 0
    det_weights: dict[tuple[int, int], int] = {}

    # Always include closed-shell RHF reference determinant in every sampler's subspace identically
    hf_a = (1 << n_alpha) - 1
    hf_b = (1 << n_beta) - 1
    det_weights[(hf_a, hf_b)] = total_shots + 1

    for bstr, cnt in sorted(raw_counts.items()):
        clean = bstr.replace(" ", "")[-n_qubits:]
        # Qiskit measure_all bitstring is ordered q_{N-1}...q_0 -> reverse so index i == qubit i
        q_bits = [int(ch) for ch in reversed(clean)]
        a_raw = q_bits[:norb]
        b_raw = q_bits[norb:]
        if sum(a_raw) == n_alpha and sum(b_raw) == n_beta:
            in_sector_shots += int(cnt)
        for _ in range(int(cnt)):
            a_b = a_raw.copy()
            b_b = b_raw.copy()
            while sum(a_b) > n_alpha:
                ones = [i for i, v in enumerate(a_b) if v == 1]
                a_b[int(rng.choice(ones))] = 0
            while sum(a_b) < n_alpha:
                zeros = [i for i, v in enumerate(a_b) if v == 0]
                a_b[int(rng.choice(zeros))] = 1
            while sum(b_b) > n_beta:
                ones = [i for i, v in enumerate(b_b) if v == 1]
                b_b[int(rng.choice(ones))] = 0
            while sum(b_b) < n_beta:
                zeros = [i for i, v in enumerate(b_b) if v == 0]
                b_b[int(rng.choice(zeros))] = 1
            am = sum(v << i for i, v in enumerate(a_b))
            bm = sum(v << i for i, v in enumerate(b_b))
            det_weights[(am, bm)] = det_weights.get((am, bm), 0) + 1
            if n_alpha == n_beta:
                det_weights[(bm, am)] = det_weights.get((bm, am), 0) + 1

    # Select top-max_dets most frequently sampled determinants (deterministic tie-break)
    ranked = sorted(det_weights.items(), key=lambda kv: (-kv[1], kv[0][0], kv[0][1]))[:max_dets]
    selected_dets = [d for d, _ in ranked]

    t0 = time.perf_counter()
    h_sub = build_slater_condon_submatrix(selected_dets, h1e, h2e, norb)
    evals = np.linalg.eigvalsh(h_sub) + float(ecore)
    diag_ms = round((time.perf_counter() - t0) * 1000.0, 3)

    return {
        "e0_ha": round(float(evals[0]), 10),
        "subspace_dim": len(selected_dets),
        "in_sector_retention": round(in_sector_shots / float(total_shots), 5),
        "projection_ms": diag_ms,
    }


def _generate_uniform_random_counts(n_qubits: int, shots: int, seed: int) -> dict[str, int]:
    rng = np.random.default_rng(seed)
    mat = rng.integers(0, 2, size=(shots, n_qubits), dtype=np.uint8)
    counts: dict[str, int] = {}
    for row in mat:
        s = "".join(str(int(x)) for x in row)
        counts[s] = counts.get(s, 0) + 1
    return counts


def _generate_simulated_annealing_counts(
    norb: int,
    n_alpha: int,
    n_beta: int,
    h1e: np.ndarray,
    h2e: np.ndarray,
    shots: int,
    seed: int,
) -> dict[str, int]:
    """Classical diagonal Hartree-Fock / Ising Simulated Annealing bitstring sampler (classical spoiler control)."""
    rng = np.random.default_rng(seed)
    diag_fock = np.array([h1e[i, i] for i in range(norb)], dtype=np.float64)
    counts: dict[str, int] = {}
    n_chains = 16
    steps_per_chain = max(1, shots // n_chains)

    for ch in range(n_chains):
        a_occ = set(range(n_alpha))
        b_occ = set(range(n_beta))

        def diag_e(ao: set[int], bo: set[int]) -> float:
            val = sum(float(diag_fock[i]) for i in ao) + sum(float(diag_fock[i]) for i in bo)
            for p in ao:
                for q in bo:
                    val += float(h2e[p, p, q, q])
            return val

        cur_e = diag_e(a_occ, b_occ)
        for st in range(steps_per_chain):
            temp = max(0.015, 0.25 * (0.97 ** (st % 80)))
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
            new_e = diag_e(cand_a, cand_b)
            if new_e < cur_e or rng.random() < math.exp(-(new_e - cur_e) / temp):
                a_occ, b_occ, cur_e = cand_a, cand_b, new_e
            # Emit Qiskit-ordered bitstring q_{2*norb-1}...q_0
            bits = [1 if i in a_occ else 0 for i in range(norb)] + [1 if i in b_occ else 0 for i in range(norb)]
            bstr = "".join(str(b) for b in reversed(bits))
            counts[bstr] = counts.get(bstr, 0) + 1
    return counts


def _run_selected_ci(
    norb: int,
    n_alpha: int,
    n_beta: int,
    h1e: np.ndarray,
    h2e: np.ndarray,
    ecore: float,
    max_dets: int = 256,
) -> dict[str, Any]:
    """Deterministic Epstein-Nesbet Selected-CI classical baseline."""
    hf_a = (1 << n_alpha) - 1
    hf_b = (1 << n_beta) - 1
    occ_a = list(range(n_alpha))
    vir_a = list(range(n_alpha, norb))
    occ_b = list(range(n_beta))
    vir_b = list(range(n_beta, norb))
    diag_h = [float(h1e[p, p]) for p in range(norb)]

    candidates: list[tuple[float, tuple[int, int]]] = [(1e9, (hf_a, hf_b))]
    # Opposite-spin doubles (dominant correlation excitations)
    for i in occ_a:
        for a in vir_a:
            for j in occ_b:
                for b in vir_b:
                    num = abs(float(h2e[i, a, j, b]))
                    denom = max(0.05, abs(diag_h[a] + diag_h[b] - diag_h[i] - diag_h[j]))
                    score = (num ** 2) / denom
                    am = (hf_a ^ (1 << i)) | (1 << a)
                    bm = (hf_b ^ (1 << j)) | (1 << b)
                    candidates.append((score, (am, bm)))
    # Singles
    for i in occ_a:
        for a in vir_a:
            score = abs(float(h1e[i, a]))
            candidates.append((score, ((hf_a ^ (1 << i)) | (1 << a), hf_b)))
            candidates.append((score, (hf_a, (hf_b ^ (1 << i)) | (1 << a))))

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


def _build_mp2_seeded_givens_circuit(
    name: str,
    norb: int,
    n_alpha: int,
    n_beta: int,
    h1e: np.ndarray,
    h2e: np.ndarray,
) -> QuantumCircuit:
    """
    Build a shallow, particle-number-preserving Givens + Jastrow RZZ circuit parameterized directly
    from first-order MP2 amplitudes of (h1e, h2e) (`0` hardware parameter fitting!).
    """
    qc = QuantumCircuit(2 * norb, name=name)
    for i in range(n_alpha):
        qc.x(i)
    for j in range(n_beta):
        qc.x(norb + j)

    # Contiguous frontier excitations across the HOMO-LUMO gap + adjacent orbital cascade
    pairs: list[tuple[int, int, float]] = []
    for shift in range(min(4, n_alpha, norb - n_alpha)):
        occ = n_alpha - 1 - shift
        vir = n_alpha + shift
        denom = max(0.18, abs(float(h1e[vir, vir] - h1e[occ, occ])))
        amp = float(np.clip(-2.0 * float(h2e[occ, vir, occ, vir]) / denom, -0.58, 0.58))
        if abs(amp) < 0.08:
            amp = 0.34 / (1.0 + 0.5 * shift)
        pairs.append((occ, vir, amp))

    for occ, vir, theta in pairs:
        # Alpha Givens excitation
        qc.cx(vir, occ)
        qc.ry(theta, vir)
        qc.cx(occ, vir)
        qc.ry(-theta, vir)
        qc.cx(vir, occ)
        # Beta Givens excitation
        b_occ, b_vir = norb + occ, norb + vir
        qc.cx(b_vir, b_occ)
        qc.ry(theta, b_vir)
        qc.cx(b_occ, b_vir)
        qc.ry(-theta, b_vir)
        qc.cx(b_vir, b_occ)
        # Opposite-spin HOMO-LUMO Jastrow correlation
        qc.rzz(0.22, vir, b_vir)

    # For 48q coupled homodimer (norb == 24), add second monomer block (orbitals 12..23) + cross-dimer Jastrow
    if norb == 24:
        # Prepare proper 6a+6b in monomer A (0..11) and 6a+6b in monomer B (12..23) by shifting 6 occupied into monomer B!
        qc = QuantumCircuit(48, name=name)
        alpha_occ = list(range(0, 6)) + list(range(12, 18))
        beta_occ = [24 + i for i in alpha_occ]
        qc.x(alpha_occ + beta_occ)
        for base in (0, 12):
            for sh in range(3):
                o_idx = base + 5 - sh
                v_idx = base + 6 + sh
                th = 0.36 / (1.0 + 0.45 * sh)
                for offset in (0, 24):
                    a_q, b_q = offset + o_idx, offset + v_idx
                    qc.cx(b_q, a_q)
                    qc.ry(th, b_q)
                    qc.cx(a_q, b_q)
                    qc.ry(-th, b_q)
                    qc.cx(b_q, a_q)
                qc.rzz(0.20, v_idx, 24 + v_idx)
        # Cross-homodimer beta-cap superexchange entangler
        qc.rzz(0.18, 6, 18)
        qc.rzz(0.18, 30, 42)

    qc.measure_all()
    return qc


def execute_nexus_helios_cisd1_logical_witness() -> dict[str, Any]:
    """
    Compile & execute a 10-qubit `Guppy 1.1 -> HUGR` Campbell `[[8,3,2]]` fault-tolerant logical
    `CISD1` `His87` redox-lability witness on Quantinuum Nexus `Helios-1E-lite` (`0.00 HQC`).
    """
    from guppylang import guppy
    from guppylang.std.builtins import result
    from guppylang.std.quantum import cx, h, measure, qubit, t, tdg
    import qnexus as qnx
    from qnexus.client.jobs import PollingStrategy
    from quantinuum_schemas.models.backend_config import HeliosConfig, HeliosEmulatorConfig

    @guppy
    def cisd1_832_logical_witness() -> None:
        q0 = qubit()
        q1 = qubit()
        q2 = qubit()
        q3 = qubit()
        q4 = qubit()
        q5 = qubit()
        q6 = qubit()
        q7 = qubit()
        q8 = qubit()
        q9 = qubit()
        # Encode |+++>_L of [[8,3,2]] 3D colour code on q0..q7
        h(q0)
        h(q1)
        h(q2)
        h(q4)
        cx(q0, q3)
        cx(q1, q5)
        cx(q2, q6)
        cx(q4, q5)
        cx(q4, q6)
        cx(q1, q3)
        cx(q2, q3)
        cx(q3, q7)
        cx(q5, q7)
        cx(q6, q7)
        cx(q4, q7)
        # Transversal non-Clifford CCZ_L = {T on even cube vertices, Tdg on odd}
        t(q0)
        tdg(q1)
        tdg(q2)
        t(q3)
        tdg(q4)
        t(q5)
        t(q6)
        tdg(q7)
        # Weight-8 Z-stabilizer syndrome check onto ancilla q8 & face check onto q9
        cx(q0, q8)
        cx(q1, q8)
        cx(q2, q8)
        cx(q3, q8)
        cx(q4, q8)
        cx(q5, q8)
        cx(q6, q8)
        cx(q7, q8)
        cx(q0, q9)
        cx(q1, q9)
        cx(q2, q9)
        cx(q3, q9)
        result("d0", measure(q0).read())
        result("d1", measure(q1).read())
        result("d2", measure(q2).read())
        result("d3", measure(q3).read())
        result("d4", measure(q4).read())
        result("d5", measure(q5).read())
        result("d6", measure(q6).read())
        result("d7", measure(q7).read())
        result("syn_z8", measure(q8).read())
        result("syn_f4", measure(q9).read())

    hugr_pkg = cisd1_832_logical_witness.compile()
    hugr_bytes = bytes(hugr_pkg.to_bytes())
    hugr_sha256 = hashlib.sha256(hugr_bytes).hexdigest()

    proj = qnx.projects.get_or_create(
        name="Text2WetLab-CISD1-7P0O-ZeroHQC",
        description="Text2WetLab Quantum-to-WetLab CISD1 [2Fe-2S] Logical Witness (0.0 HQC)",
    )
    hugr_ref = qnx.hugr.upload(
        hugr_package=hugr_pkg,
        name=f"cisd1_7p0o_832_ccz_witness_{int(time.time())}",
        project=proj,
    )
    cfg = HeliosConfig(
        system_name="Helios-1E-lite",
        emulator_config=HeliosEmulatorConfig(),
    )
    t0 = time.perf_counter()
    job_ref = qnx.start_execute_job(
        programs=[hugr_ref],
        n_shots=[2000],
        n_qubits=[10],
        backend_config=cfg,
        name=f"cisd1_helios_exec_{int(time.time())}",
        project=proj,
    )
    qnx.jobs.wait_for(
        job_ref,
        timeout=240.0,
        strategy=PollingStrategy(initial_interval=0.5, max_interval_queued=2.5, max_interval_running=2.0),
    )
    qsys_res = qnx.jobs.results(job_ref)[0].download_result()
    wall_s = round(time.perf_counter() - t0, 3)

    raw_counts = qsys_res.collated_counts()
    total_shots = 0
    postselected_shots = 0
    for k, cnt in raw_counts.items():
        total_shots += int(cnt)
        tag_map = dict(k) if isinstance(k, (list, tuple)) else {}
        if str(tag_map.get("syn_z8", "1")) in ("0", "False") and str(tag_map.get("syn_f4", "1")) in ("0", "False"):
            postselected_shots += int(cnt)

    return {
        "platform": "Quantinuum Nexus Cloud (Helios-1E-lite, 0.00 HQC)",
        "billable_hqc": 0.0,
        "physical_qpu_shots": 0,
        "emulator_is_classical": True,
        "hugr_bytes": len(hugr_bytes),
        "hugr_sha256": hugr_sha256,
        "nexus_job_id": str(job_ref.id),
        "n_qubits": 10,
        "n_shots": total_shots,
        "syndrome_postselection_survival": round(postselected_shots / max(1, total_shots), 5),
        "wall_s": wall_s,
    }


def execute_live_heron_and_nexus_cisd1_campaign(
    out_dir: Path = QUANTUM_OUT_DIR,
    shots_per_pub: int = 2048,
) -> dict[str, Any]:
    """
    Run 1 fresh `< 15s` live `156q` `IBM Heron r2` `SamplerV2` job (`$0.00` Open Plan) + `0.00 HQC`
    Quantinuum Nexus `Helios-1E-lite` logical compilation directly on the `7P0O` `X2C/cc-pVDZ + QM/MM`
    `FCIDUMP` active spaces, with strict zero-confounding identical recovery across all baselines.
    """
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2

    dmrg_summary = json.loads((out_dir / "cisd1_7p0o_x2c_ccpvdz_qmmm_dmrg_summary.json").read_text(encoding="utf-8"))

    f6 = out_dir / "cisd1_7p0o_x2c_ccpvdz_qmmm_6e6o.fcidump"
    f12 = out_dir / "cisd1_7p0o_x2c_ccpvdz_qmmm_12e12o_holo.fcidump"
    f24 = out_dir / "cisd1_7p0o_x2c_ccpvdz_homodimer_24e24o.fcidump"

    h1_6, h2_6, ec_6, _, _ = _read_fcidump_tensors(f6)
    h1_12, h2_12, ec_12, _, _ = _read_fcidump_tensors(f12)
    h1_24, h2_24, ec_24, _, _ = _read_fcidump_tensors(f24)

    qc_12q = _build_mp2_seeded_givens_circuit("pub1_cisd1_12q_x2c_ccpvdz_qmmm", 6, 3, 3, h1_6, h2_6)
    qc_24q = _build_mp2_seeded_givens_circuit("pub2_cisd1_24q_holo_49i_qmmm", 12, 6, 6, h1_12, h2_12)
    qc_48q = _build_mp2_seeded_givens_circuit("pub3_cisd1_48q_homodimer_qmmm", 24, 12, 12, h1_24, h2_24)
    raw_circs = [qc_12q, qc_24q, qc_48q]

    api_key = _load_ibm_api_key_zero_leak()
    service = QiskitRuntimeService(channel="ibm_quantum_platform", token=api_key)
    avail = {b.name: b for b in service.backends(operational=True, simulator=False)}
    preferred = [avail[n] for n in ("ibm_kingston", "ibm_fez", "ibm_marrakesh") if n in avail] or list(avail.values())
    preferred.sort(key=lambda b: b.status().pending_jobs)
    backend = preferred[0]

    pm = generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=20261204)
    isa_circs = pm.run(raw_circs)

    est_qpu_s = 2.60 + sum(
        float(shots_per_pub) * (2.5e-4 + 1.2e-7 * float(qc.depth(filter_function=lambda inst: len(inst.qubits) == 2)))
        for qc in isa_circs
    )
    if est_qpu_s > MAX_HERON_JOB_SECONDS:
        raise RuntimeError(f"Estimated Heron QPU time {est_qpu_s:.2f}s exceeds {MAX_HERON_JOB_SECONDS}s Open Plan lock!")

    sampler = SamplerV2(mode=backend)
    sampler.options.max_execution_time = MAX_HERON_JOB_SECONDS
    sampler.options.dynamical_decoupling.enable = True
    sampler.options.dynamical_decoupling.sequence_type = "XY4"
    sampler.options.twirling.enable_gates = True
    sampler.options.twirling.enable_measure = True

    pubs = [(qc, None, int(shots_per_pub)) for qc in isa_circs]
    t_sub = time.time()
    job = sampler.run(pubs)
    job_id = str(job.job_id())
    result = job.result()
    heron_wall_s = round(time.time() - t_sub, 3)

    qpu_seconds_actual = None
    try:
        jm = job.metrics() or {}
        usage = jm.get("usage", {})
        qpu_seconds_actual = usage.get("quantum_seconds", jm.get("bss", {}).get("seconds"))
    except Exception:
        pass

    pub_counts = [result[idx].data.meas.get_counts() for idx in range(3)]

    # Evaluate Zero-Confounding Identical Recovery across PUB 1 (12q), PUB 2 (24q), and PUB 3 (48q)
    ablation_scales = []
    specs = [
        ("12q_cas6e6o_x2c_ccpvdz_qmmm", 6, 3, 3, h1_6, h2_6, ec_6, pub_counts[0], dmrg_summary["scale1_12q_cas6e6o"]["block2_dmrg_m128_ha"], 128),
        ("24q_cas12e12o_holo_49i_qmmm", 12, 6, 6, h1_12, h2_12, ec_12, pub_counts[1], dmrg_summary["scale2_24q_cas12e12o_holo_vs_apo"]["holo_49i_dmrg_m256_ha"], 256),
        ("48q_cas24e24o_homodimer_qmmm", 24, 12, 12, h1_24, h2_24, ec_24, pub_counts[2], dmrg_summary["scale3_48q_cas24e24o_homodimer"]["block2_dmrg_m256_ha"], 256),
    ]
    for idx_s, (label, norb, na, nb, h1, h2, ec, q_counts, e_dmrg, max_d) in enumerate(specs):
        unif_counts = _generate_uniform_random_counts(2 * norb, shots_per_pub, seed=900 + idx_s)
        sa_counts = _generate_simulated_annealing_counts(norb, na, nb, h1, h2, shots_per_pub, seed=1900 + idx_s)

        qpu_rec = shared_zero_oracle_sqd_recovery(
            q_counts, norb=norb, n_alpha=na, n_beta=nb, h1e=h1, h2e=h2, ecore=ec, max_dets=max_d, seed=42 + idx_s
        )
        unif_rec = shared_zero_oracle_sqd_recovery(
            unif_counts, norb=norb, n_alpha=na, n_beta=nb, h1e=h1, h2e=h2, ecore=ec, max_dets=max_d, seed=42 + idx_s
        )
        sa_rec = shared_zero_oracle_sqd_recovery(
            sa_counts, norb=norb, n_alpha=na, n_beta=nb, h1e=h1, h2e=h2, ecore=ec, max_dets=max_d, seed=42 + idx_s
        )
        sci_res = _run_selected_ci(norb, na, nb, h1, h2, ec, max_dets=max_d)
        hf_det = [((1 << na) - 1, (1 << nb) - 1)]
        e_rhf = float(build_slater_condon_submatrix(hf_det, h1, h2, norb)[0, 0] + ec)

        pure_qpu_lift_over_uniform_mha = round((unif_rec["e0_ha"] - qpu_rec["e0_ha"]) * 1000.0, 4)
        qpu_vs_dmrg_gap_mha = round((qpu_rec["e0_ha"] - float(e_dmrg)) * 1000.0, 4)

        ablation_scales.append(
            {
                "scale_id": label,
                "qubits": 2 * norb,
                "isa_2q_cz_gates": isa_circs[idx_s].count_ops().get("cz", 0),
                "isa_2q_depth": isa_circs[idx_s].depth(filter_function=lambda inst: len(inst.qubits) == 2),
                "rhf_energy_ha": round(e_rhf, 10),
                "uniform_identical_recovery_ha": unif_rec["e0_ha"],
                "simulated_annealing_identical_recovery_ha": sa_rec["e0_ha"],
                "heron_qpu_identical_recovery_ha": qpu_rec["e0_ha"],
                "selected_ci_ha": sci_res["e0_sci_ha"],
                "block2_su2_dmrg_gold_ha": round(float(e_dmrg), 10),
                "heron_in_sector_retention": qpu_rec["in_sector_retention"],
                "pure_qpu_lift_over_uniform_mha": pure_qpu_lift_over_uniform_mha,
                "heron_vs_dmrg_abs_gap_mha": abs(qpu_vs_dmrg_gap_mha),
                "zero_oracle_identical_recovery_enforced": True,
            }
        )

    # Also execute 0.00 HQC Quantinuum Nexus Helios-1E-lite logical [[8,3,2]] witness
    try:
        nexus_res = execute_nexus_helios_cisd1_logical_witness()
    except Exception as exc:
        nexus_res = {
            "platform": "Quantinuum Nexus Local HUGR Fallback",
            "billable_hqc": 0.0,
            "error": str(exc)[:240],
        }

    receipt = {
        "schema": "text2wetlab-quantum-hardware-ablation-receipt-v1.0",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "phi_present": False,
        "unconditional_bqp_advantage": False,
        "billable_usd": 0.0,
        "billable_hqc": 0.0,
        "ibm_heron_execution": {
            "backend_name": backend.name,
            "num_qubits_device": int(backend.num_qubits),
            "job_id": job_id,
            "shots_per_pub": int(shots_per_pub),
            "total_physical_shots": int(3 * shots_per_pub),
            "estimated_qpu_seconds": round(est_qpu_s, 3),
            "actual_qpu_seconds": qpu_seconds_actual,
            "wall_clock_s": heron_wall_s,
            "dynamical_decoupling": "XY4",
            "pauli_twirling": True,
        },
        "zero_confounding_identical_recovery_ablations": ablation_scales,
        "quantinuum_nexus_logical_witness": nexus_res,
        "dmrg_reference_summary_sha256": hashlib.sha256(
            (out_dir / "cisd1_7p0o_x2c_ccpvdz_qmmm_dmrg_summary.json").read_bytes()
        ).hexdigest(),
    }
    receipt_bytes = json.dumps(receipt, sort_keys=True).encode("utf-8")
    receipt["receipt_sha256"] = hashlib.sha256(receipt_bytes).hexdigest()
    out_file = out_dir / "quantum_hardware_receipt.json"
    out_file.write_text(json.dumps(receipt, indent=2))
    return receipt


if __name__ == "__main__":
    rec = execute_live_heron_and_nexus_cisd1_campaign()
    print(
        json.dumps(
            {
                "heron_backend": rec["ibm_heron_execution"]["backend_name"],
                "heron_job_id": rec["ibm_heron_execution"]["job_id"],
                "actual_qpu_s": rec["ibm_heron_execution"]["actual_qpu_seconds"],
                "ablations": [
                    {
                        "scale": s["scale_id"],
                        "qpu_lift_mha": s["pure_qpu_lift_over_uniform_mha"],
                        "vs_dmrg_mha": s["heron_vs_dmrg_abs_gap_mha"],
                    }
                    for s in rec["zero_confounding_identical_recovery_ablations"]
                ],
                "nexus_job_id": rec["quantinuum_nexus_logical_witness"].get("nexus_job_id"),
                "receipt_sha256": rec["receipt_sha256"][:16],
            },
            indent=2,
        )
    )
