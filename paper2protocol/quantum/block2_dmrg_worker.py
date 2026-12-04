"""
Real Block2 Spin-Adapted DMRG Worker (`paper2protocol/quantum/block2_dmrg_worker.py`).
Executed via `uv run --python 3.11 --with block2` on PySCF-exported `FCIDUMP` files.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import tempfile
import time

import numpy as np
from pyblock2.driver.core import DMRGDriver, SymmetryTypes


def run_dmrg_sweep_on_fcidump(
    fcidump_path: Path,
    bond_dims: list[int],
    compute_triplet: bool = False,
) -> dict:
    with tempfile.TemporaryDirectory() as scratch:
        t0 = time.perf_counter()
        driver = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SU2, n_threads=4)
        driver.read_fcidump(filename=str(fcidump_path), pg="c1")
        driver.initialize_system(n_sites=driver.n_sites, n_elec=driver.n_elec, spin=driver.spin, orb_sym=driver.orb_sym)
        norb = int(driver.n_sites)
        nelec = int(driver.n_elec)
        h_mpo = driver.get_qc_mpo(h1e=driver.h1e, g2e=driver.g2e, ecore=driver.const_e, iprint=0)

        sweep_trace = []
        for bd in bond_dims:
            t_bd = time.perf_counter()
            ket = driver.get_random_mps(tag=f"KET_{bd}", bond_dim=bd, nroots=1)
            bdims = [min(bd, max(16, bd // 2))] * 4 + [bd] * 6
            noises = [1e-4, 1e-5, 1e-6, 0.0] + [0.0] * 6
            thrds = [1e-8] * 4 + [1e-10] * 6
            ener = float(
                driver.dmrg(
                    h_mpo,
                    ket,
                    n_sweeps=10,
                    bond_dims=bdims,
                    noises=noises,
                    thrds=thrds,
                    iprint=0,
                )
            )
            dw = float(getattr(driver, "SweepDiscardedWeight", [0.0])[-1]) if hasattr(driver, "SweepDiscardedWeight") else 0.0
            sweep_trace.append(
                {
                    "bond_dim_m": int(bd),
                    "energy_ha": round(ener, 10),
                    "discarded_weight": dw,
                    "wall_ms": round((time.perf_counter() - t_bd) * 1000.0, 3),
                }
            )

        triplet_e_ha = None
        singlet_triplet_gap_mha = None
        if compute_triplet and nelec >= 2:
            driver_t = DMRGDriver(scratch=scratch + "_trip", symm_type=SymmetryTypes.SU2, n_threads=4)
            driver_t.read_fcidump(filename=str(fcidump_path), pg="c1")
            driver_t.initialize_system(n_sites=driver_t.n_sites, n_elec=driver_t.n_elec, spin=2, orb_sym=driver_t.orb_sym)
            ket_t = driver_t.get_random_mps(tag="KET_TRIP", bond_dim=max(bond_dims), nroots=1)
            h_mpo_t = driver_t.get_qc_mpo(h1e=driver_t.h1e, g2e=driver_t.g2e, ecore=driver_t.const_e, iprint=0)
            triplet_e_ha = float(
                driver_t.dmrg(
                    h_mpo_t,
                    ket_t,
                    n_sweeps=10,
                    bond_dims=[max(bond_dims)] * 8,
                    noises=[1e-4, 1e-5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                    thrds=[1e-9] * 8,
                    iprint=0,
                )
            )
            singlet_triplet_gap_mha = round((triplet_e_ha - sweep_trace[-1]["energy_ha"]) * 1000.0, 4)

        total_ms = round((time.perf_counter() - t0) * 1000.0, 3)
        return {
            "engine": "pyblock2 SU(2) Spin-Adapted DMRG",
            "fcidump": fcidump_path.name,
            "norb": norb,
            "nelec": nelec,
            "ecore_ha": round(float(driver.const_e), 10),
            "e_dmrg_converged_ha": sweep_trace[-1]["energy_ha"],
            "triplet_e_ha": round(triplet_e_ha, 10) if triplet_e_ha is not None else None,
            "singlet_triplet_gap_mha": singlet_triplet_gap_mha,
            "bond_dim_convergence": sweep_trace,
            "total_dmrg_ms": total_ms,
        }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fcidump", required=True, type=Path)
    ap.add_argument("--bond-dims", default="16,32,64,128,256")
    ap.add_argument("--triplet", action="store_true")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    bds = [int(x) for x in args.bond_dims.split(",") if x.strip()]
    res = run_dmrg_sweep_on_fcidump(args.fcidump, bds, compute_triplet=args.triplet)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=2))
    print(json.dumps({"fcidump": args.fcidump.name, "e_dmrg_ha": res["e_dmrg_converged_ha"], "ms": res["total_dmrg_ms"]}))


if __name__ == "__main__":
    main()
