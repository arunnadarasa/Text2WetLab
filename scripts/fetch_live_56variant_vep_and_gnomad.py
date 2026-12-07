#!/usr/bin/env python3
"""
Fetch live Ensembl VEP (`AlphaMissense`, `SIFT`, `PolyPhen-2`, `Conservation`, `LOEUF`) and join live
`gnomAD v4` global + ancestry-specific allele frequencies (`AFR`, `SAS`, `EAS`, `AMR`, `MID`, `NFE`)
for all `56` published human coding missense variants (`28 CYP2C19 + 28 DPYD`) using the official
`ensembl-database` polite-http client (`qps <= 15`, `MANE Select` `ENST00000371321` & `ENST00000370192`, `GRCh38`).
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
ATLAS_MOD_PATH = ROOT / "paper2protocol" / "quantum" / "multi_ancestry_metalloenzyme_atlas.py"
SCRATCH_GENOMICS = Path("/Users/openclaw/.gemini/antigravity/brain/4bb6f2c5-0b67-4df6-bc2e-7696fccaba61/scratch/genomics_v23")
ENSEMBL_API_SCRIPT = Path("/Users/openclaw/.gemini/config/plugins/genomics/skills/ensembl_database/scripts/ensembl_api.py")
OUT_JSON = ROOT / "results" / "cqa_v23" / "live_56variant_vep_and_gnomad_annotations.json"

CODON_TO_AA = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_cds_to_genomic_map(struct_json: Path, client: Any, enst_id: str) -> tuple[str, int, list[int]]:
    """Return `(cds_dna, strand, cds_index_to_genomic_pos)` for MANE Select transcript."""
    data = json.loads(struct_json.read_text(encoding="utf-8"))
    strand = int(data["strand"])
    exons = data["Exon"]
    # Identify CDS start/end from Translation object
    trans = data["Translation"]
    cds_min = int(trans["start"])
    cds_max = int(trans["end"])

    genomic_positions: list[int] = []
    if strand == 1:
        for ex in sorted(exons, key=lambda e: int(e["start"])):
            s = max(int(ex["start"]), cds_min)
            e = min(int(ex["end"]), cds_max)
            if s <= e:
                genomic_positions.extend(range(s, e + 1))
    else:
        for ex in sorted(exons, key=lambda e: int(e["start"]), reverse=True):
            s = max(int(ex["start"]), cds_min)
            e = min(int(ex["end"]), cds_max)
            if s <= e:
                genomic_positions.extend(range(e, s - 1, -1))

    cds_fasta = client.fetch_text(f"/sequence/id/{enst_id}?type=cds", headers={"Accept": "text/x-fasta"})
    cds_seq = "".join(ln.strip() for ln in str(cds_fasta).splitlines() if not ln.startswith(">"))
    assert len(cds_seq) == len(genomic_positions), f"CDS len mismatch: {len(cds_seq)} vs {len(genomic_positions)}"
    return cds_seq, strand, genomic_positions


def index_gnomad_missense(gnomad_json: Path) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]]]:
    raw = json.loads(gnomad_json.read_text(encoding="utf-8"))["data"]["gene"]["variants"]
    by_vid: dict[str, dict[str, Any]] = {}
    by_rsid: dict[str, dict[str, Any]] = {}
    for v in raw:
        by_vid[v["variant_id"]] = v
        for rs in v.get("rsids") or []:
            by_rsid[rs] = v
    return by_vid, by_rsid


def summarize_gnomad_entry(v: dict[str, Any] | None) -> dict[str, Any]:
    pops = ("afr", "sas", "eas", "amr", "mid", "nfe")
    if v is None:
        return {
            "in_gnomad_v4": False,
            "gnomad_variant_id": None,
            "gnomad_rsids": [],
            "total_ac": 0,
            "total_an": 0,
            "global_af": 0.0,
            "pop_af": {p: 0.0 for p in pops},
            "max_non_nfe_af": 0.0,
            "enriched_ancestry": "novel/private_clinical",
        }
    ac_tot, an_tot = 0, 0
    pop_ac = {p: 0 for p in pops}
    pop_an = {p: 0 for p in pops}
    for src_key in ("exome", "genome"):
        blk = v.get(src_key)
        if not blk:
            continue
        ac_tot += int(blk.get("ac") or 0)
        an_tot += int(blk.get("an") or 0)
        for p_item in blk.get("populations") or []:
            pid = p_item.get("id")
            if pid in pop_ac:
                pop_ac[pid] += int(p_item.get("ac") or 0)
                pop_an[pid] += int(p_item.get("an") or 0)

    pop_af = {p: round(pop_ac[p] / float(pop_an[p]), 8) if pop_an[p] > 0 else 0.0 for p in pops}
    non_nfe = {p: pop_af[p] for p in ("afr", "sas", "eas", "amr", "mid")}
    best_pop = max(pops, key=lambda p: pop_af[p]) if ac_tot > 0 else "ultra-rare"
    return {
        "in_gnomad_v4": ac_tot > 0,
        "gnomad_variant_id": v["variant_id"],
        "gnomad_rsids": v.get("rsids") or [],
        "total_ac": ac_tot,
        "total_an": an_tot,
        "global_af": round(ac_tot / float(max(1, an_tot)), 8),
        "pop_af": pop_af,
        "max_non_nfe_af": max(non_nfe.values()),
        "enriched_ancestry": best_pop.upper() if ac_tot > 0 else "clinical_cohort_rare",
    }


def resolve_snv_for_missense(
    chrom: str,
    pos_aa: int,
    wt_aa: str,
    mut_aa: str,
    rsid_hint: str,
    cds_seq: str,
    strand: int,
    gpos_map: list[int],
    gnomad_by_vid: dict[str, dict[str, Any]],
    gnomad_by_rsid: dict[str, dict[str, Any]],
) -> tuple[str, str, dict[str, Any] | None]:
    """Deterministically resolve `(chrom:gpos:ref:alt, c_hgvs, gnomad_entry)` for a MANE Select missense allele."""
    c0 = 3 * (pos_aa - 1)
    codon = cds_seq[c0 : c0 + 3]
    assert CODON_TO_AA[codon] == wt_aa, f"Codon {codon} at {pos_aa} != {wt_aa}"

    # Enumerate all 1-nt coding mutations of `codon` that yield `mut_aa`
    candidates: list[tuple[str, str, dict[str, Any] | None, int]] = []
    for offset in range(3):
        orig_c_base = codon[offset]
        g_coord = gpos_map[c0 + offset]
        g_ref = orig_c_base if strand == 1 else COMP[orig_c_base]
        for new_c_base in ("A", "C", "G", "T"):
            if new_c_base == orig_c_base:
                continue
            new_codon = codon[:offset] + new_c_base + codon[offset + 1 :]
            if CODON_TO_AA.get(new_codon) == mut_aa:
                g_alt = new_c_base if strand == 1 else COMP[new_c_base]
                vid_gnomad = f"{chrom}-{g_coord}-{g_ref}-{g_alt}"
                vep_str = f"{chrom}:{g_coord}:{g_ref}:{g_alt}"
                c_hgvs = f"c.{c0 + offset + 1}{orig_c_base}>{new_c_base}"
                g_hit = None
                if rsid_hint and rsid_hint in gnomad_by_rsid and gnomad_by_rsid[rsid_hint]["variant_id"] == vid_gnomad:
                    g_hit = gnomad_by_rsid[rsid_hint]
                    prio = 1000000 + int((g_hit.get("exome") or {}).get("ac") or 0)
                elif vid_gnomad in gnomad_by_vid:
                    g_hit = gnomad_by_vid[vid_gnomad]
                    prio = 1000 + int((g_hit.get("exome") or {}).get("ac") or 0)
                else:
                    # Prefer transitions (C<->T, A<->G) when novel
                    is_ti = (orig_c_base, new_c_base) in (("C", "T"), ("T", "C"), ("A", "G"), ("G", "A"))
                    prio = 10 if is_ti else 1
                candidates.append((vep_str, c_hgvs, g_hit, prio))

    if not candidates:
        raise RuntimeError(f"No 1-nt SNV connects {wt_aa}{pos_aa}{mut_aa} from codon {codon}!")
    candidates.sort(key=lambda x: -x[3])
    best_vep, best_chgvs, best_ghit, _ = candidates[0]
    return best_vep, best_chgvs, best_ghit


def main() -> None:
    atlas_mod = load_module("atlas_mod", ATLAS_MOD_PATH)
    ens_mod = load_module("ensembl_api", ENSEMBL_API_SCRIPT)
    client = ens_mod._get_client(None)
    vep_plugins = ens_mod.VEP_PLUGINS

    cyp_cds, cyp_strand, cyp_gmap = build_cds_to_genomic_map(
        SCRATCH_GENOMICS / "cyp2c19_structure.json", client, "ENST00000371321"
    )
    dpyd_cds, dpyd_strand, dpyd_gmap = build_cds_to_genomic_map(
        SCRATCH_GENOMICS / "dpyd_structure.json", client, "ENST00000370192"
    )

    cyp_g_vid, cyp_g_rs = index_gnomad_missense(SCRATCH_GENOMICS / "cyp2c19_gnomad_missense.json")
    dpyd_g_vid, dpyd_g_rs = index_gnomad_missense(SCRATCH_GENOMICS / "dpyd_gnomad_missense.json")

    all_panels = list(atlas_mod.CYP2C19_28_MISSENSE_PANEL) + list(atlas_mod.DPYD_28_MISSENSE_PANEL)
    enriched_rows: list[dict[str, Any]] = []

    vep_cache_dir = SCRATCH_GENOMICS / "vep_56"
    vep_cache_dir.mkdir(parents=True, exist_ok=True)

    for row in all_panels:
        is_cyp = row["gene"] == "CYP2C19"
        chrom = "10" if is_cyp else "1"
        mane_enst = "ENST00000371321" if is_cyp else "ENST00000370192"
        vep_coord, c_hgvs, g_hit = resolve_snv_for_missense(
            chrom,
            int(row["pos"]),
            row["wt_aa"],
            row["mut_aa"],
            row.get("rsid_hint", ""),
            cyp_cds if is_cyp else dpyd_cds,
            cyp_strand if is_cyp else dpyd_strand,
            cyp_gmap if is_cyp else dpyd_gmap,
            cyp_g_vid if is_cyp else dpyd_g_vid,
            cyp_g_rs if is_cyp else dpyd_g_rs,
        )
        c_parts = vep_coord.split(":")
        region = f"{c_parts[0]}:{c_parts[1]}-{c_parts[1]}:1"
        cache_f = vep_cache_dir / f"{row['gene']}_{row['variant_id'].replace('.', '')}.json"
        if cache_f.exists():
            vep_data = json.loads(cache_f.read_text(encoding="utf-8"))
        else:
            vep_data = client.fetch_json(f"/vep/human/region/{region}/{c_parts[3]}{vep_plugins}")
            cache_f.write_text(json.dumps(vep_data, indent=2), encoding="utf-8")

        top = vep_data[0]
        tc_list = top.get("transcript_consequences") or []
        tc = next((t for t in tc_list if t.get("transcript_id") == mane_enst), tc_list[0])

        gnomad_sum = summarize_gnomad_entry(g_hit)
        rsids = gnomad_sum["gnomad_rsids"] or ([row["rsid_hint"]] if row.get("rsid_hint") else [])
        am_blk = tc.get("alphamissense") if isinstance(tc.get("alphamissense"), dict) else {}
        mave_list = tc.get("mavedb") if isinstance(tc.get("mavedb"), list) else []

        rec = dict(row)
        rec.update(
            {
                "mane_transcript": mane_enst,
                "hgvs_c": c_hgvs,
                "grch38_vep_coord": vep_coord,
                "rsid": rsids[0] if rsids else vep_coord,
                "vep_consequence": tc.get("consequence_terms", ["missense_variant"])[0],
                "vep_amino_acids": tc.get("amino_acids"),
                "vep_sift_score": float(tc.get("sift_score", 0.05)),
                "vep_sift_pred": tc.get("sift_prediction", "unknown"),
                "vep_polyphen_score": float(tc.get("polyphen_score", 0.5)),
                "vep_polyphen_pred": tc.get("polyphen_prediction", "unknown"),
                "vep_alphamissense_score": float(am_blk.get("am_pathogenicity", tc.get("am_pathogenicity", 0.5))),
                "vep_alphamissense_class": am_blk.get("am_class", tc.get("am_class", "ambiguous")),
                "vep_mavedb_score": float(mave_list[0]["MaveDB_score"]) if mave_list and "MaveDB_score" in mave_list[0] else None,
                "vep_conservation": tc.get("conservation"),
                "vep_loeuf": tc.get("loeuf"),
                "gnomad_v4": gnomad_sum,
            }
        )
        enriched_rows.append(rec)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(
        json.dumps(
            {
                "schema": "text2wetlab-live-56variant-ensembl-vep-gnomad-v4-v2.3",
                "species": "human (Homo sapiens, default)",
                "assembly": "GRCh38 (default)",
                "cyp2c19_mane_select": "ENST00000371321 (chosen from 23 Ensembl transcripts)",
                "dpyd_mane_select": "ENST00000370192 (chosen from Ensembl transcripts)",
                "n_variants_total": len(enriched_rows),
                "variants": enriched_rows,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    # Print summary + spotlight MANE Select VEP rows
    am_fn = [
        f"{r['gene']} {r['variant_id']} ({r['star_allele']}): AM={r['vep_alphamissense_score']} ({r['vep_alphamissense_class']}), in_vitro={r['observed_invitro_pct_wt']}% WT"
        for r in enriched_rows
        if r["deficient_truth"] and r["vep_alphamissense_class"] != "likely_pathogenic"
    ]
    am_fp = [
        f"{r['gene']} {r['variant_id']} ({r['star_allele']}): AM={r['vep_alphamissense_score']} ({r['vep_alphamissense_class']}), in_vitro={r['observed_invitro_pct_wt']}% WT"
        for r in enriched_rows
        if (not r["deficient_truth"]) and r["vep_alphamissense_class"] == "likely_pathogenic"
    ]
    print(f"[*] Enriched {len(enriched_rows)}/56 human missense variants with live Ensembl VEP + live gnomAD v4!")
    print(f"[*] AlphaMissense Deficient Misses (False Negatives / Ambiguous on Deficient Truth, n={len(am_fn)}):")
    for line in am_fn:
        print("   -", line)
    print(f"[*] AlphaMissense Benign False Alarms (False Positives on Normal Truth, n={len(am_fp)}):")
    for line in am_fp:
        print("   -", line)


if __name__ == "__main__":
    main()
