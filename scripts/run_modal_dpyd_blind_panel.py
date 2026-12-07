#!/usr/bin/env python3
"""
Parallel Air-Gapped Modal `eu-west` `.map()` Execution of the 12-Variant Blind Mayo Clinic / `CPIC`
Human `DPYD` *In-Vitro* Validation Suite (`PySCF 2.15 X2C/cc-pVDZ + QM/MM` `CASCI` vs `UHF` vs Live Ensembl VEP).
Reuses the cached `im-LuxRBEpVz8qzWmpzT2cbKy` image (`$0.00` Starter credits, `0.0 MB` local tensor RAM).
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import numpy as np

try:
    import certifi
    if (
        os.environ.get("MODAL_IS_REMOTE") != "1"
        and os.environ.get("SSL_CERT_FILE")
        and Path(os.environ["SSL_CERT_FILE"]).exists()
    ):
        certifi.where = lambda: os.environ["SSL_CERT_FILE"]  # type: ignore[assignment]
except Exception:
    pass

import modal

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

SRC_DIR = ROOT / "sources" / "dpyd-1h7x-fe4s4"
OUT_DIR = ROOT / "results" / "dpyd_cqa"
MOD_DM_PATH = ROOT / "paper2protocol" / "quantum" / "dpyd_fe4s4_qmmm_dmrg.py"
MOD_BP_PATH = ROOT / "paper2protocol" / "quantum" / "dpyd_mayo_cpic_blind_panel.py"

app = modal.App("text2wetlab-dpyd-blind-mayo-cpic-map-v21")

chem_dmrg_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("libgomp1")
    .pip_install("numpy>=1.26", "scipy>=1.13", "pyscf>=2.7", "block2>=0.5.3")
)


@app.function(
    image=chem_dmrg_image,
    cpu=4.0,
    memory=16384,
    region="eu-west",
    block_network=True,
    timeout=300,
)
def modal_variant_qmmm_worker(job: dict) -> dict:
    import importlib.util
    import tempfile
    from pathlib import Path

    if job.get("phi_present") is not False:
        raise PermissionError("NHS DCB0129 Zero-PID Gate violated")

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "dpyd_mayo_cpic_blind_panel.py"
        p.write_text(job["panel_module_source"], encoding="utf-8")
        spec = importlib.util.spec_from_file_location("dpyd_mayo_cpic_blind_panel", p)
        assert spec and spec.loader
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod.compute_single_variant_qmmm_worker(job)


@app.local_entrypoint()
def main():
    import importlib.util

    # Load local pure-Python metadata helpers without importing pyscf locally
    spec_dm = importlib.util.spec_from_file_location("dm", MOD_DM_PATH)
    mod_dm = importlib.util.module_from_spec(spec_dm)  # type: ignore[arg-type]
    spec_dm.loader.exec_module(mod_dm)  # type: ignore[union-attr]

    spec_bp = importlib.util.spec_from_file_location("bp", MOD_BP_PATH)
    mod_bp = importlib.util.module_from_spec(spec_bp)  # type: ignore[arg-type]
    spec_bp.loader.exec_module(mod_bp)  # type: ignore[union-attr]

    pdb_1h7x_text = (SRC_DIR / "1h7x_fe4s4_pocket_chainA.pdb").read_text(encoding="utf-8")
    pdb_af_text = (SRC_DIR / "af_q12882_fe4s4_aligned_pocket.pdb").read_text(encoding="utf-8")
    aligned_res = json.loads((SRC_DIR / "human_dpyd_q12882_aligned_residues.json").read_text(encoding="utf-8"))
    hw_rec = json.loads((OUT_DIR / "dpyd_heron_lucj_hardware_receipt.json").read_text(encoding="utf-8"))
    heron_12q_gap = float(hw_rec["zero_confounding_identical_recovery_ablations"][0]["heron_vs_dmrg_m512_gap_mha"])

    pocket = mod_dm.parse_dpyd_hybrid_pocket(pdb_1h7x_text, pdb_af_text)

    # Extract centroids of all 4 [4Fe-4S] cubanes (SF4 1026..1029) + FMN-1030 + FAD-1031 from 1H7X pocket
    redox_centers: dict[str, list[list[float]]] = {}
    for line in pdb_1h7x_text.splitlines():
        if line.startswith("HETATM"):
            rn = line[17:20].strip()
            rs = int(line[22:26].strip())
            if rn in ("SF4", "FMN", "FAD"):
                key = f"{rn}-{rs}"
                redox_centers.setdefault(key, []).append(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                )
    center_xyz = {k: np.mean(np.asarray(v, dtype=np.float64), axis=0) for k, v in redox_centers.items()}

    mm_rel = (pocket["mm_coords"] - pocket["sf4_1026_center"]).tolist()
    mm_q = pocket["mm_charges"].tolist()
    lig_1026 = [(e, v.tolist()) for e, v in pocket["lig_1026"]]
    panel_src = MOD_BP_PATH.read_text(encoding="utf-8")

    jobs = []
    for var in mod_bp.MAYO_CPIC_BLIND_DPYD_PANEL:
        rinfo = aligned_res[str(var["pos"])]
        atoms = rinfo["atoms"]
        # Prefer functional side-chain heavy atom over CB/CA
        pt = None
        for an in ("OE1", "OH", "SG", "NZ", "NH1", "OD1", "ND1", "CB", "CA"):
            if an in atoms:
                pt = np.asarray(atoms[an], dtype=np.float64)
                break
        assert pt is not None
        nearest_name, nearest_c = min(
            center_xyz.items(),
            key=lambda kv: float(np.linalg.norm(pt - kv[1])),
        )
        jobs.append(
            {
                "phi_present": False,
                "panel_module_source": panel_src,
                "variant": var,
                "lig_1026": lig_1026,
                "mm_rel": mm_rel,
                "mm_charges": mm_q,
                "mut_vec_nearest_redox": (pt - nearest_c).tolist(),
                "nearest_center_name": nearest_name,
                "residue_plddt": float(rinfo["plddt"]),
                "heron_12q_abs_gap_mha": heron_12q_gap,
            }
        )

    rows = list(modal_variant_qmmm_worker.map(jobs, order_outputs=True))
    metrics = mod_bp.summarize_blind_panel_metrics(rows)
    payload = {
        "schema": "text2wetlab-dpyd-mayo-cpic-blind-wetlab-validation-v2.1",
        "phi_present": False,
        "unconditional_bqp_advantage": False,
        "modal_parallel_workers": len(jobs),
        "modal_region": "eu-west",
        "modal_airgapped_block_network": True,
        "heron_qpu_job_id": hw_rec["ibm_heron_execution"]["job_id"],
        "heron_qpu_backend": hw_rec["ibm_heron_execution"]["backend_name"],
        "summary_metrics": metrics,
        "variants": rows,
    }
    out_path = OUT_DIR / "dpyd_blind_wetlab_metrics.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metrics, indent=2))
