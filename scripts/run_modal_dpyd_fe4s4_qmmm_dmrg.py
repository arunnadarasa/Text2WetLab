#!/usr/bin/env python3
"""
Offload `DPYD` `[4Fe-4S]` (`12q`, `32q` single-cubane, and `56q` coupled di-cubane)
`PySCF 2.15 X2C/cc-pVDZ + QM/MM` + `pyblock2 SU(2) DMRG (M = 32..512)` to air-gapped
Modal `32 GB` `eu-west` (`block_network=True`, `$0.00` Starter credits) via `antigravity-modal-quantum`.
"""
from __future__ import annotations

import gzip
import base64
import json
import os
from pathlib import Path
import sys

# Host-only sandboxed TLS proxy patch for grpclib (`MODAL_IS_REMOTE != "1"`)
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
SRC_DIR = ROOT / "sources" / "dpyd-1h7x-fe4s4"
MODULE_PATH = ROOT / "paper2protocol" / "quantum" / "dpyd_fe4s4_qmmm_dmrg.py"
OUT_DIR = ROOT / "results" / "dpyd_cqa"

app = modal.App("text2wetlab-dpyd-fe4s4-qmmm-dmrg-v21")

chem_dmrg_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("libgomp1")
    .pip_install("numpy>=1.26", "scipy>=1.13", "pyscf>=2.7", "block2>=0.5.3")
)


@app.function(
    image=chem_dmrg_image,
    cpu=8.0,
    memory=32768,
    region="eu-west",
    block_network=True,
    timeout=1200,
)
def remote_compute_dpyd_qmmm_and_dmrg(payload: dict) -> dict:
    import base64
    import gzip
    import importlib.util
    import os
    import socket
    import tempfile
    from pathlib import Path

    if payload.get("phi_present") is not False:
        raise PermissionError("NHS DCB0129 Zero-PID Gate violated: phi_present must be False")

    # Confirm air-gapped runtime isolation
    airgapped = False
    try:
        socket.create_connection(("1.1.1.1", 443), timeout=1.5)
    except OSError:
        airgapped = True

    os.environ["OMP_NUM_THREADS"] = "16"
    with tempfile.TemporaryDirectory() as tmp:
        tmp_p = Path(tmp)
        mod_file = tmp_p / "dpyd_fe4s4_qmmm_dmrg.py"
        mod_file.write_text(payload["module_source"], encoding="utf-8")
        spec = importlib.util.spec_from_file_location("dpyd_fe4s4_qmmm_dmrg", mod_file)
        assert spec and spec.loader
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        out_dir = tmp_p / "out"
        summary = mod.compute_dpyd_fe4s4_qmmm_and_dmrg_payload(
            payload["pdb_1h7x_text"],
            payload["pdb_af_text"],
            out_dir,
            n_threads=16,
        )
        fcidumps_b64 = {}
        for fc in sorted(out_dir.glob("*.fcidump")):
            fcidumps_b64[fc.name] = base64.b64encode(gzip.compress(fc.read_bytes(), compresslevel=6)).decode("ascii")

        summary["modal_cloud_execution"] = {
            "region": "eu-west",
            "airgapped_verified": airgapped,
            "cpu_threads_used": 16,
            "visible_cpu_cores": os.cpu_count(),
            "local_mac_tensor_ram_mb": 0.0,
            "phi_present": False,
        }
        return {"summary": summary, "fcidumps_gz_b64": fcidumps_b64}


@app.local_entrypoint()
def main():
    pdb_1h7x_text = (SRC_DIR / "1h7x_fe4s4_pocket_chainA.pdb").read_text(encoding="utf-8")
    pdb_af_text = (SRC_DIR / "af_q12882_fe4s4_aligned_pocket.pdb").read_text(encoding="utf-8")
    module_source = MODULE_PATH.read_text(encoding="utf-8")

    res = remote_compute_dpyd_qmmm_and_dmrg.remote(
        {
            "phi_present": False,
            "pdb_1h7x_text": pdb_1h7x_text,
            "pdb_af_text": pdb_af_text,
            "module_source": module_source,
        }
    )
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for name, b64_gz in res["fcidumps_gz_b64"].items():
        raw = gzip.decompress(base64.b64decode(b64_gz))
        (OUT_DIR / name).write_bytes(raw)

    summary = res["summary"]
    summary_path = OUT_DIR / "dpyd_1h7x_af_q12882_qmmm_dmrg.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "saved": str(summary_path),
                "scale0_12q_diff_ha": summary["scale0_12q_exact_anchor"]["casci_vs_dmrg_abs_diff_ha"],
                "scale1_32q_e_m512_ha": summary["scale1_32q_single_k4_cubane"]["dmrg_m512_energy_ha"],
                "scale1_32q_dw_m32": summary["scale1_32q_single_k4_cubane"]["dmrg_m32_discarded_weight"],
                "scale1_32q_dw_m512": summary["scale1_32q_single_k4_cubane"]["dmrg_m512_discarded_weight"],
                "scale2_56q_e_m512_ha": summary["scale2_56q_coupled_dicubane"]["dmrg_m512_energy_ha"],
                "scale2_56q_dw_m32": summary["scale2_56q_coupled_dicubane"]["dmrg_m32_discarded_weight"],
                "scale2_56q_dw_m512": summary["scale2_56q_coupled_dicubane"]["dmrg_m512_discarded_weight"],
                "wall_s": summary["total_wall_s"],
            },
            indent=2,
        )
    )
