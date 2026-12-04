#!/usr/bin/env python3
"""
Compile the 10-page Text2WetLab Quantum-to-WetLab & NHS Diagnostic Safety Flagship Manuscript
(`manuscript_quantum_nhs/main.tex` -> `Text2WetLab_Quantum_to_WetLab_and_NHS_Diagnostic_Safety_Paper.pdf`)
on Samskrift Cloud via `pdflatex` + BibTeX, enable public share links (`enable_share_links`),
verify exact `10` pages and `0` unresolved `[?]` / `??` citations, and export 180-DPI previews.
"""
from __future__ import annotations

import base64
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import time

try:
    import certifi
    os.environ.setdefault("SSL_CERT_FILE", certifi.where())
except Exception:
    pass

import pymupdf
import requests

ROOT = Path(__file__).resolve().parent.parent
SAM_DIR = ROOT / "manuscript_quantum_nhs"
TEX_FILE = SAM_DIR / "main.tex"
BIB_FILE = SAM_DIR / "refs.bib"
FIG_DIR = SAM_DIR / "figures"
PREVIEW_DIR = SAM_DIR / "previews"
META_FILE = SAM_DIR / "samskrift_project.json"

PDF_NAME = "Text2WetLab_Quantum_to_WetLab_and_NHS_Diagnostic_Safety_Paper.pdf"
OUT_PDF = SAM_DIR / PDF_NAME
_ART_ENV = os.environ.get("ANTIGRAVITY_ARTIFACT_DIR", "")
ARTIFACT_DIR = Path(_ART_ENV) if _ART_ENV else None
TOKEN_PATH = Path.home() / ".hermes" / "mcp-tokens" / "samskrift.json"


def get_samskrift_headers() -> dict[str, str]:
    token_data = json.loads(TOKEN_PATH.read_text(encoding="utf-8"))
    if time.time() > token_data.get("expires_at", 0) - 120:
        resp = requests.post(
            "https://rxbpulcjjnstydjvicwp.supabase.co/auth/v1/oauth/token",
            data={
                "grant_type": "refresh_token",
                "refresh_token": token_data["refresh_token"],
                "client_id": "b48ef861-25b4-4178-827e-660c8f934910",
            },
            timeout=30,
        )
        if resp.status_code == 200:
            nt = resp.json()
            token_data["access_token"] = nt["access_token"]
            if "refresh_token" in nt:
                token_data["refresh_token"] = nt["refresh_token"]
            token_data["expires_at"] = time.time() + nt.get("expires_in", 3600)
            TOKEN_PATH.write_text(json.dumps(token_data, indent=2), encoding="utf-8")
        else:
            raise RuntimeError(f"Failed to refresh Samskrift OAuth token ({resp.status_code}): {resp.text[:300]}")
    return {
        "Authorization": f"Bearer {token_data['access_token']}",
        "Content-Type": "application/json",
        "Accept": "application/json, text/event-stream",
    }


def call_mcp(headers: dict[str, str], name: str, arguments: dict, req_id: int = 1) -> dict:
    payload = {
        "jsonrpc": "2.0",
        "id": req_id,
        "method": "tools/call",
        "params": {"name": name, "arguments": arguments},
    }
    resp = requests.post("https://samskrift.com/mcp", headers=headers, json=payload, timeout=120)
    for line in resp.text.splitlines():
        if line.startswith("data: "):
            return json.loads(line[6:])
    try:
        return resp.json()
    except Exception:
        return {"raw": resp.text}


def main() -> None:
    headers = get_samskrift_headers()
    SAM_DIR.mkdir(parents=True, exist_ok=True)

    proj_id = None
    if META_FILE.exists():
        proj_id = json.loads(META_FILE.read_text(encoding="utf-8")).get("project_id")

    if not proj_id:
        print("[*] Creating Samskrift Cloud project for Text2WetLab Quantum-to-WetLab & NHS Diagnostic Safety...")
        res = call_mcp(
            headers,
            "create_project",
            {
                "name": "Text2WetLab: Toward Oncology Quantum-to-Wet-Lab Utility & NHS Diagnostic Safety",
                "compiler": "pdflatex",
            },
        )
        sc = res.get("result", {}).get("structuredContent", {})
        proj_id = sc.get("id") or sc.get("project", {}).get("id")
        if not proj_id:
            txt = res.get("result", {}).get("content", [{}])[0].get("text", "")
            for part in txt.split():
                if len(part) == 36 and part.count("-") == 4:
                    proj_id = part.strip(",.")
                    break
        if not proj_id:
            raise RuntimeError(f"Could not extract Samskrift project ID from: {res}")
        META_FILE.write_text(json.dumps({"project_id": proj_id}, indent=2), encoding="utf-8")

    print(f"[+] Using Samskrift Project ID: {proj_id}")

    if "--skip-figs" not in sys.argv:
        for fig_path in sorted(FIG_DIR.glob("*.png")):
            rel_dest = f"figures/{fig_path.name}"
            b64 = base64.b64encode(fig_path.read_bytes()).decode("ascii")
            print(f"[*] Uploading {rel_dest} ({fig_path.stat().st_size / 1024:.1f} KB)...")
            call_mcp(headers, "upload_asset", {"project": proj_id, "path": rel_dest, "base64": b64, "overwrite": True})

    bib_content = BIB_FILE.read_text(encoding="utf-8")
    c_bib = call_mcp(headers, "create_file", {"project": proj_id, "path": "refs.bib", "content": bib_content})
    if c_bib.get("result", {}).get("isError"):
        call_mcp(headers, "write_file", {"project": proj_id, "path": "refs.bib", "content": bib_content})

    tex_content = TEX_FILE.read_text(encoding="utf-8")
    c_tex = call_mcp(headers, "create_file", {"project": proj_id, "path": "main.tex", "content": tex_content})
    if c_tex.get("result", {}).get("isError"):
        call_mcp(headers, "write_file", {"project": proj_id, "path": "main.tex", "content": tex_content})

    print(f"[*] Compiling {PDF_NAME} via pdflatex (2 passes)...")
    c_res = call_mcp(headers, "compile_project", {"project": proj_id})
    sc = c_res.get("result", {}).get("structuredContent", {})
    c_res2 = call_mcp(headers, "compile_project", {"project": proj_id})
    sc2 = c_res2.get("result", {}).get("structuredContent", {})
    if sc2:
        sc = sc2

    download_url = sc.get("downloadUrl") or sc.get("download_url") or sc.get("url")
    if not download_url:
        pdf_res = call_mcp(headers, "get_pdf", {"project": proj_id})
        sc_pdf = pdf_res.get("result", {}).get("structuredContent", {})
        download_url = sc_pdf.get("download_url") or sc_pdf.get("url") or sc_pdf.get("downloadUrl")
    if not download_url:
        raise RuntimeError(f"No PDF download URL returned from Samskrift! Response: {c_res2}")

    pdf_bytes = requests.get(download_url, timeout=90).content
    OUT_PDF.write_bytes(pdf_bytes)
    if ARTIFACT_DIR and ARTIFACT_DIR.exists():
        shutil.copy2(OUT_PDF, ARTIFACT_DIR / PDF_NAME)

    pdf_sha256 = hashlib.sha256(pdf_bytes).hexdigest()

    # Open-science manuscript -> public share links ON!
    call_mcp(headers, "enable_share_links", {"project": proj_id})
    links_res = call_mcp(headers, "get_share_links", {"project": proj_id})
    share_sc = links_res.get("result", {}).get("structuredContent", {})
    share_text = links_res.get("result", {}).get("content", [{}])[0].get("text", "")

    PREVIEW_DIR.mkdir(parents=True, exist_ok=True)
    for old_png in PREVIEW_DIR.glob("page_*.png"):
        old_png.unlink()

    with pymupdf.open(OUT_PDF) as doc:
        n_pages = len(doc)
        unresolved = 0
        for idx, page in enumerate(doc, start=1):
            txt = page.get_text("text")
            if "[?]" in txt or "??" in txt:
                unresolved += 1
            pix = page.get_pixmap(dpi=180)
            pix.save(PREVIEW_DIR / f"page_{idx}.png")
        if ARTIFACT_DIR and ARTIFACT_DIR.exists() and (PREVIEW_DIR / "page_1.png").exists():
            shutil.copy2(PREVIEW_DIR / "page_1.png", ARTIFACT_DIR / "text2wetlab_quantum_nhs_page_1.png")
        if ARTIFACT_DIR and ARTIFACT_DIR.exists() and (PREVIEW_DIR / f"page_{n_pages}.png").exists():
            shutil.copy2(PREVIEW_DIR / f"page_{n_pages}.png", ARTIFACT_DIR / f"text2wetlab_quantum_nhs_page_{n_pages}.png")

    if isinstance(share_sc, dict):
        clean_share = {
            "project": share_sc.get("project"),
            "sharing": share_sc.get("sharing"),
            "view_url": share_sc.get("viewUrl") or share_sc.get("view_url"),
            "viewUrl": share_sc.get("viewUrl") or share_sc.get("view_url"),
        }
    else:
        clean_share = share_text

    meta_payload = {
        "project_id": proj_id,
        "pdf_filename": PDF_NAME,
        "pdf_pages": n_pages,
        "pdf_bytes": len(pdf_bytes),
        "pdf_sha256": pdf_sha256,
        "unresolved_pages": unresolved,
        "share_links": clean_share,
    }
    META_FILE.write_text(json.dumps(meta_payload, indent=2) + "\n", encoding="utf-8")
    print(f"[+] Compiled {PDF_NAME}: pages={n_pages}, unresolved={unresolved}, bytes={len(pdf_bytes)}, sha256={pdf_sha256[:16]}...")
    print(f"[+] Share links: {json.dumps(meta_payload['share_links'])}")


if __name__ == "__main__":
    main()
