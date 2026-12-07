#!/usr/bin/env python3
"""
Offload explicit open-shell `Fe (Z=26) 3d` scalar-relativistic `X2C/def2-SVP` + `AVAS` `QM/MM`
and `pyblock2` `SU(2) DMRG (M = 32..512)` for human `CYP2C19` Heme Compound I (`14q` & `32q`
Doublet/Quartet Two-State Reactivity) and human `DPYD` `[Fe2(mu-S)2(SH)3(HCONH2)]^-` (`44q`
antiferromagnetic `2x Fe(III) d^5`) to air-gapped Modal `32 GB` `eu-west` (`block_network=True`, `$0.00`).
"""
from __future__ import annotations

import base64
import gzip
import json
import os
from pathlib import Path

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
CYP_SRC = ROOT / "sources" / "cyp2c19-4gqs-heme"
DPYD_SRC = ROOT / "sources" / "dpyd-1h7x-fe4s4"
MODULE_PATH = ROOT / "paper2protocol" / "quantum" / "explicit_fe3d_heme_and_fes_qmmm.py"
OUT_DIR = ROOT / "results" / "cqa_v23"

app = modal.App("text2wetlab-explicit-fe3d-x2c-avas-dmrg-v23")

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
    timeout=1500,
)
def remote_compute_explicit_fe3d_qmmm_dmrg(payload: dict) -> dict:
    import base64
    import gzip
    import importlib.util
    import os
    import socket
    import tempfile
    from pathlib import Path

    if payload.get("phi_present") is not False:
        raise PermissionError("NHS DCB0129 Zero-PID Gate violated: phi_present must be False")

    airgapped = False
    try:
        socket.create_connection(("1.1.1.1", 443), timeout=1.5)
    except OSError:
        airgapped = True

    os.environ["OMP_NUM_THREADS"] = "16"
    with tempfile.TemporaryDirectory() as tmp:
        tmp_p = Path(tmp)
        mod_file = tmp_p / "explicit_fe3d_heme_and_fes_qmmm.py"
        mod_file.write_text(payload["module_source"], encoding="utf-8")
        spec = importlib.util.spec_from_file_location("explicit_fe3d_heme_and_fes_qmmm", mod_file)
        assert spec and spec.loader
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        out_dir = tmp_p / "out"
        summary = mod.compute_explicit_fe3d_heme_and_fes_payload(
            payload["pdb_4gqs_pocket"],
            payload["pdb_cyp_af_pocket"],
            payload["pdb_1h7x_pocket"],
            payload["pdb_dpyd_af_pocket"],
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
    res = remote_compute_explicit_fe3d_qmmm_dmrg.remote(
        {
            "phi_present": False,
            "pdb_4gqs_pocket": (CYP_SRC / "4gqs_heme_pocket_chainA.pdb").read_text(encoding="utf-8"),
            "pdb_cyp_af_pocket": (CYP_SRC / "af_p33261_heme_aligned_pocket.pdb").read_text(encoding="utf-8"),
            "pdb_1h7x_pocket": (DPYD_SRC / "1h7x_fe4s4_pocket_chainA.pdb").read_text(encoding="utf-8"),
            "pdb_dpyd_af_pocket": (DPYD_SRC / "af_q12882_fe4s4_aligned_pocket.pdb").read_text(encoding="utf-8"),
            "module_source": MODULE_PATH.read_text(encoding="utf-8"),
        }
    )
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for name, b64_gz in res["fcidumps_gz_b64"].items():
        raw = gzip.decompress(base64.b64decode(b64_gz))
        (OUT_DIR / name).write_bytes(raw)
    receipt_path = OUT_DIR / "explicit_fe3d_qmmm_dmrg_receipt.json"
    receipt_path.write_text(json.dumps(res["summary"], indent=2) + "\n", encoding="utf-8")
    print("SAVED_RECEIPT:", str(receipt_path))
    print("FCIDUMPS:", sorted(res["fcidumps_gz_b64"].keys()))
    cyp = res["summary"]["cyp2c19_heme_compound1"]
    dpyd = res["summary"]["dpyd_explicit_fe2s2_gln156"]
    print(
        json.dumps(
            {
                "cyp2c19_rohf_ha": cyp["rohf_quartet_x2c_def2svp_ha"],
                "cyp2c19_uhf_doublet_s2": cyp["uhf_doublet_s2_spin_contamination"],
                "cyp14q_tsr_gap_kcal_mol": cyp["scale_a_14q_triradicaloid_core"]["exact_tsr_quartet_minus_doublet_kcal_mol"],
                "cyp32q_dmrg_m512_ha": cyp["scale_b_32q_expanded_heme_thiolate"]["dmrg_m512_doublet_ha"],
                "cyp32q_dmrg_dw": cyp["scale_b_32q_expanded_heme_thiolate"]["dmrg_m512_discarded_weight"],
                "dpyd_rohf_ha": dpyd["rohf_highspin_s5_x2c_def2svp_ha"],
                "dpyd_uhf_bs_s2": dpyd["uhf_broken_symmetry_s2_spin_contamination"],
                "dpyd44q_dmrg_m512_ha": dpyd["scale_c_44q_explicit_fe3d_s3p"]["dmrg_m512_singlet_ha"],
                "dpyd44q_dmrg_dw": dpyd["scale_c_44q_explicit_fe3d_s3p"]["dmrg_m512_discarded_weight"],
            },
            indent=2,
        )
    )
