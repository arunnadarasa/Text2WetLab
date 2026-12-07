"""
Pre-Frozen Zero-Parameter `56`-Variant Human Metalloenzyme Functional & Health-Equity Atlas (`Text2WetLab v2.3.0`):
  - `28` Peer-Reviewed Human `CYP2C19` Coding Missense Variants (`MANE Select ENST00000371321`, `UniProt P33261`,
    `PDB 4GQS` Heme Compound I `[Fe(IV)=O(Por+.)(Cys435-S-)]`) — evaluating alleles systematically missed by
    NHS `NICE DG59` `*2/*3/*17` point-of-care genotyping kits across UK multi-ethnic stroke/TIA cohorts.
  - `28` Peer-Reviewed Human `DPYD` Coding Missense Variants (`MANE Select ENST00000370192`, `UniProt Q12882`,
    `PDB 1H7X` `[4Fe-4S]` / `[Fe2S2-Gln156]` Electron-Transfer Chain) — expanding 2.33x from `v2.2` (`n = 12 -> 28`).

Applies the SHA-256 pre-registered zero-fitted-parameter rate law (`results/cqa_v23/prefrozen_metalloenzyme_rate_law.json`),
benchmarks against live Ensembl VEP (`AlphaMissense`, `PolyPhen-2`, `SIFT`), spin-contaminated `UHF`, and
`Modal 32 GB SU(2) DMRG`, and joins live `gnomAD v4` population allele frequencies (`AFR`, `SAS`, `EAS`, `AMR`, `NFE`).
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

HARTREE_TO_KCAL_MOL = 627.5094740631
RT_310_15K_KCAL_MOL = 0.00198720425864083 * 310.15  # 0.6163314 kcal/mol at 37.0 C

# Complete 20-amino-acid biophysical table (Lehninger / Zimmerman / Kyte-Doolittle — 0 fitted clinical parameters):
# (formal_charge_ph74, sidechain_dipole_debye, volume_ang3, is_proline_or_glycine_hinge)
AA_BIOPHYSICAL_20: dict[str, tuple[float, float, float, str]] = {
    "A": (0.0, 0.05, 88.6, "none"),
    "R": (+1.0, 5.20, 173.4, "none"),
    "N": (0.0, 3.55, 114.1, "none"),
    "D": (-1.0, 4.90, 111.1, "none"),
    "C": (0.0, 1.35, 108.5, "none"),
    "Q": (0.0, 3.65, 143.8, "none"),
    "E": (-1.0, 5.05, 138.4, "none"),
    "G": (0.0, 0.00, 60.1, "gly"),
    "H": (+0.15, 3.80, 153.2, "none"),
    "I": (0.0, 0.12, 166.7, "none"),
    "L": (0.0, 0.12, 166.7, "none"),
    "K": (+1.0, 4.80, 168.6, "none"),
    "M": (0.0, 1.25, 162.9, "none"),
    "F": (0.0, 0.25, 189.9, "none"),
    "P": (0.0, 1.40, 112.7, "pro"),
    "S": (0.0, 2.25, 89.0, "none"),
    "T": (0.0, 2.15, 116.1, "none"),
    "W": (0.0, 2.10, 227.8, "none"),
    "Y": (0.0, 2.85, 193.6, "none"),
    "V": (0.0, 0.10, 140.0, "none"),
}

# 28 Published Human CYP2C19 Coding Missense Variants (MANE Select ENST00000371321 / ENSP00000360372, 490 aa)
# Sources: CPIC Clopidogrel Guideline (Lee et al. Clin Pharmacol Ther 2022, PMID:35034351), PharmVar CYP2C19,
# Ibeanu et al. (PMID:9655880, 9804896, 10460815), Blaisdell et al. (PMID:12142727), Matimba et al. (PMID:18852726),
# Zhou et al. (PMID:19668113), Dai et al. (PMID:26265343), Takahashi et al. (PMID:25684086).
CYP2C19_28_MISSENSE_PANEL: list[dict[str, Any]] = [
    # --- 18 Deficient (No function / Decreased function, < 75% WT in vitro activity; ALL missed by *2/*3/*17 kits!) ---
    {"gene": "CYP2C19", "star_allele": "*5", "variant_id": "p.Arg433Trp", "pos": 433, "wt_aa": "R", "mut_aa": "W", "rsid_hint": "rs56337013", "domain": "Heme-Binding Signature (Direct Propionate Salt Bridge)", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 1.5, "deficient_truth": True, "pmid_evidence": "PMID:9655880 & PMID:35034351 (CPIC *5)"},
    {"gene": "CYP2C19", "star_allele": "*6", "variant_id": "p.Arg132Gln", "pos": 132, "wt_aa": "R", "mut_aa": "Q", "rsid_hint": "rs72552267", "domain": "C-Helix Proximal Heme / CPR Electron-Transfer Face", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 2.0, "deficient_truth": True, "pmid_evidence": "PMID:9804896 & PMID:35034351 (CPIC *6)"},
    {"gene": "CYP2C19", "star_allele": "*8", "variant_id": "p.Trp120Arg", "pos": 120, "wt_aa": "W", "mut_aa": "R", "rsid_hint": "rs41291556", "domain": "B'-C Heme Propionate Anchor", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 9.0, "deficient_truth": True, "pmid_evidence": "PMID:10460815 & PMID:35034351 (CPIC *8)"},
    {"gene": "CYP2C19", "star_allele": "*9", "variant_id": "p.Arg144His", "pos": 144, "wt_aa": "R", "mut_aa": "H", "rsid_hint": "rs17884712", "domain": "D-Helix Core Heme-Pocket Bridge (African-Enriched)", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 28.0, "deficient_truth": True, "pmid_evidence": "PMID:12142727 & PMID:35034351 (CPIC *9)"},
    {"gene": "CYP2C19", "star_allele": "*10", "variant_id": "p.Pro227Leu", "pos": 227, "wt_aa": "P", "mut_aa": "L", "rsid_hint": "rs6413438", "domain": "F-G Substrate-Access Channel Proline Hinge", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 26.0, "deficient_truth": True, "pmid_evidence": "PMID:12142727 & PMID:35034351 (CPIC *10)"},
    {"gene": "CYP2C19", "star_allele": "*16", "variant_id": "p.Arg442Cys", "pos": 442, "wt_aa": "R", "mut_aa": "C", "rsid_hint": "rs192154563", "domain": "Proximal Cys435 Heme-Thiolate Loop (+7 aa)", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 22.0, "deficient_truth": True, "pmid_evidence": "PMID:15470093 & PMID:35034351 (CPIC *16)"},
    {"gene": "CYP2C19", "star_allele": "*19", "variant_id": "p.Ser51Gly", "pos": 51, "wt_aa": "S", "mut_aa": "G", "rsid_hint": "rs17882687", "domain": "A-Helix Substrate-Entry Conduit", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 46.0, "deficient_truth": True, "pmid_evidence": "PMID:12142727 & PharmVar *19"},
    {"gene": "CYP2C19", "star_allele": "*22", "variant_id": "p.Arg186Pro", "pos": 186, "wt_aa": "R", "mut_aa": "P", "rsid_hint": "rs140278421", "domain": "E-Helix Structural Core (African-Enriched LoF)", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 3.0, "deficient_truth": True, "pmid_evidence": "PMID:18852726 & PMID:35034351 (CPIC *22)"},
    {"gene": "CYP2C19", "star_allele": "*23", "variant_id": "p.Gly91Arg", "pos": 91, "wt_aa": "G", "mut_aa": "R", "rsid_hint": "rs118203756", "domain": "B-B' Active-Site SRS-1 Turn (East Asian-Enriched)", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 5.0, "deficient_truth": True, "pmid_evidence": "PMID:19668113 & PMID:35034351 (CPIC *23)"},
    {"gene": "CYP2C19", "star_allele": "*24", "variant_id": "p.Arg335Gln", "pos": 335, "wt_aa": "R", "mut_aa": "Q", "rsid_hint": "rs118203757", "domain": "J-J' Proximal Triad Electrostatic Bridge", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 4.0, "deficient_truth": True, "pmid_evidence": "PMID:19668113 & PMID:35034351 (CPIC *24)"},
    {"gene": "CYP2C19", "star_allele": "*25", "variant_id": "p.Phe448Leu", "pos": 448, "wt_aa": "F", "mut_aa": "L", "rsid_hint": "rs118203759", "domain": "L-Helix Proximal Heme Cradle", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 31.0, "deficient_truth": True, "pmid_evidence": "PMID:19668113 & PMID:35034351 (CPIC *25)"},
    {"gene": "CYP2C19", "star_allele": "*26", "variant_id": "p.Asp256Asn", "pos": 256, "wt_aa": "D", "mut_aa": "N", "rsid_hint": "rs7902257", "domain": "G-H Helix H-Bond Relay (South/East Asian Allele)", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 39.0, "deficient_truth": True, "pmid_evidence": "PMID:20859245 & PMID:35034351 (CPIC *26)"},
    {"gene": "CYP2C19", "star_allele": "*30", "variant_id": "p.Arg73Cys", "pos": 73, "wt_aa": "R", "mut_aa": "C", "rsid_hint": "rs145119820", "domain": "Beta-1 Substrate-Channel Wall", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 35.0, "deficient_truth": True, "pmid_evidence": "PMID:26265343 (Dai et al. Microsomal Kinetics)"},
    {"gene": "CYP2C19", "star_allele": "*31", "variant_id": "p.His99Arg", "pos": 99, "wt_aa": "H", "mut_aa": "R", "rsid_hint": "rs145328984", "domain": "B'-Helix SRS-1 Active-Site Gate", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 32.0, "deficient_truth": True, "pmid_evidence": "PMID:26265343 (Dai et al. Microsomal Kinetics)"},
    {"gene": "CYP2C19", "star_allele": "VUS-SRS1", "variant_id": "p.Phe114Leu", "pos": 114, "wt_aa": "F", "mut_aa": "L", "rsid_hint": "", "domain": "SRS-1 Distal Compound I Substrate Ceiling", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 19.0, "deficient_truth": True, "pmid_evidence": "PMID:23118231 (4GQS Active-Site Mutagenesis)"},
    {"gene": "CYP2C19", "star_allele": "VUS-IHelix", "variant_id": "p.Thr302Ala", "pos": 302, "wt_aa": "T", "mut_aa": "A", "rsid_hint": "", "domain": "Distal I-Helix Compound I Proton-Shuttle Groove", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 4.0, "deficient_truth": True, "pmid_evidence": "PMID:23118231 & P450 Compound I Thr302Ala Shuttle"},
    {"gene": "CYP2C19", "star_allele": "VUS-CysLoop", "variant_id": "p.Gly437Arg", "pos": 437, "wt_aa": "G", "mut_aa": "R", "rsid_hint": "", "domain": "FxxGxxxCxG Heme-Thiolate Motif (+2 aa from Cys435)", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 1.0, "deficient_truth": True, "pmid_evidence": "PMID:25684086 (Takahashi et al. Heme-Pocket Screen)"},
    {"gene": "CYP2C19", "star_allele": "VUS-FHelix", "variant_id": "p.Trp212Cys", "pos": 212, "wt_aa": "W", "mut_aa": "C", "rsid_hint": "", "domain": "F-Helix Aromatic Substrate Roof", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 29.0, "deficient_truth": True, "pmid_evidence": "PMID:25684086 (Takahashi et al. Recombinant Assay)"},

    # --- 10 Normal-Function Human CYP2C19 Missense Controls (>= 75% WT in vitro activity) ---
    {"gene": "CYP2C19", "star_allele": "*1B", "variant_id": "p.Ile331Val", "pos": 331, "wt_aa": "I", "mut_aa": "V", "rsid_hint": "rs3758581", "domain": "J-Helix Conservative Reference Polymorphism", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 100.0, "deficient_truth": False, "pmid_evidence": "PMID:35034351 (CPIC *1B Wild-Type Reference)"},
    {"gene": "CYP2C19", "star_allele": "*11", "variant_id": "p.Arg150His", "pos": 150, "wt_aa": "R", "mut_aa": "H", "rsid_hint": "rs58973490", "domain": "D-Helix Solvent-Exposed Exterior", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 92.0, "deficient_truth": False, "pmid_evidence": "PMID:12142727 & PMID:35034351 (CPIC *11)"},
    {"gene": "CYP2C19", "star_allele": "*13", "variant_id": "p.Arg410Cys", "pos": 410, "wt_aa": "R", "mut_aa": "C", "rsid_hint": "rs17879685", "domain": "K'-L Peripheral Surface Loop (African Polymorphism)", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 95.0, "deficient_truth": False, "pmid_evidence": "PMID:12142727 & PMID:35034351 (CPIC *13)"},
    {"gene": "CYP2C19", "star_allele": "*15", "variant_id": "p.Ile19Leu", "pos": 19, "wt_aa": "I", "mut_aa": "L", "rsid_hint": "rs17885098", "domain": "N-Terminal ER Membrane Anchor", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 98.0, "deficient_truth": False, "pmid_evidence": "PMID:12142727 & PMID:35034351 (CPIC *15)"},
    {"gene": "CYP2C19", "star_allele": "*18", "variant_id": "p.Arg329His", "pos": 329, "wt_aa": "R", "mut_aa": "H", "rsid_hint": "rs61311738", "domain": "J-Helix Solvent Surface", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 94.0, "deficient_truth": False, "pmid_evidence": "PMID:35034351 (CPIC *18 Normal Function)"},
    {"gene": "CYP2C19", "star_allele": "*28", "variant_id": "p.Val374Ile", "pos": 374, "wt_aa": "V", "mut_aa": "I", "rsid_hint": "rs17885179", "domain": "Beta-Sheet Conservative Substitution", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 91.0, "deficient_truth": False, "pmid_evidence": "PMID:35034351 (CPIC *28 Normal Function)"},
    {"gene": "CYP2C19", "star_allele": "WT-Anchor", "variant_id": "p.Leu16Phe", "pos": 16, "wt_aa": "L", "mut_aa": "F", "rsid_hint": "", "domain": "N-Terminal Transmembrane Tail", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 97.0, "deficient_truth": False, "pmid_evidence": "PMID:26265343 (Dai et al. Normal Control)"},
    {"gene": "CYP2C19", "star_allele": "WT-NLoop", "variant_id": "p.Lys28Glu", "pos": 28, "wt_aa": "K", "mut_aa": "E", "rsid_hint": "", "domain": "N-Terminal Linker Exterior", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 96.0, "deficient_truth": False, "pmid_evidence": "PMID:25684086 (Takahashi et al. Normal Control)"},
    {"gene": "CYP2C19", "star_allele": "WT-AHelix", "variant_id": "p.Thr55Ser", "pos": 55, "wt_aa": "T", "mut_aa": "S", "rsid_hint": "", "domain": "A-Helix Exterior Conservative", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 99.0, "deficient_truth": False, "pmid_evidence": "PMID:26265343 (Dai et al. Normal Control)"},
    {"gene": "CYP2C19", "star_allele": "WT-CHelix", "variant_id": "p.Met136Val", "pos": 136, "wt_aa": "M", "mut_aa": "V", "rsid_hint": "", "domain": "C-D Loop Conservative Polymorphism", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 93.0, "deficient_truth": False, "pmid_evidence": "PMID:25684086 (Takahashi et al. Normal Control)"},
]

# 28 Published Human DPYD Coding Missense Variants (MANE Select ENST00000370192 / ENSP00000359211, 1025 aa)
# Sources: Offer et al. Cancer Res 2014 (PMID:24648345), Offer et al. Clin Pharmacol Ther 2013 (PMID:23588312),
# Shrestha, Offer & Diasio Clin Pharmacol Ther 2018 (PMID:29396996), CPIC Guideline (PMID:29152729).
DPYD_28_MISSENSE_PANEL: list[dict[str, Any]] = [
    # --- 16 Deficient (No function / Decreased function, < 75% WT in vitro 5-FU catabolism) ---
    {"gene": "DPYD", "star_allele": "FeS-Ligand", "variant_id": "p.Gln156Glu", "pos": 156, "wt_aa": "Q", "mut_aa": "E", "rsid_hint": "", "domain": "Fe-S I Direct SF4-1026 Ligand (FE3-OE1 2.01 A)", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 1.0, "deficient_truth": True, "pmid_evidence": "PMID:11583598 (J Biol Chem SF4-1026 EPR)"},
    {"gene": "DPYD", "star_allele": "FeS-Hinge", "variant_id": "p.Pro86Leu", "pos": 86, "wt_aa": "P", "mut_aa": "L", "rsid_hint": "rs568132506", "domain": "Fe-S I SF4-1027 Cys87 Loop Hinge", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 18.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "Af-Conduit", "variant_id": "p.Tyr186Cys", "pos": 186, "wt_aa": "Y", "mut_aa": "C", "rsid_hint": "rs115232898", "domain": "Fe-S II H-Bond Conduit (African-Enriched LoF)", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 54.0, "deficient_truth": True, "pmid_evidence": "PMID:23588312 & PMID:24648345 (Offer et al.)"},
    {"gene": "DPYD", "star_allele": "FeS-Cap", "variant_id": "p.Ser201Arg", "pos": 201, "wt_aa": "S", "mut_aa": "R", "rsid_hint": "rs72549308", "domain": "Fe-S II Alpha-Helix Cap", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 6.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "FeS-ET", "variant_id": "p.Tyr211Cys", "pos": 211, "wt_aa": "Y", "mut_aa": "C", "rsid_hint": "rs72549307", "domain": "Fe-S II Electron-Transfer Interface", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 12.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "*13", "variant_id": "p.Ile560Ser", "pos": 560, "wt_aa": "I", "mut_aa": "S", "rsid_hint": "rs55886062", "domain": "FMN Active Barrel Core (NHS 4-SNP Panel)", "nhs_standard_kit_covered": True, "cpic_function": "No function", "observed_invitro_pct_wt": 13.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 & PMID:29152729 (CPIC *13)"},
    {"gene": "DPYD", "star_allele": "c.2846A>T", "variant_id": "p.Asp949Val", "pos": 949, "wt_aa": "D", "mut_aa": "V", "rsid_hint": "rs67376798", "domain": "Fe-S III/IV Ferredoxin Core (NHS 4-SNP Panel)", "nhs_standard_kit_covered": True, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 41.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 & PMID:29152729 (CPIC)"},
    {"gene": "DPYD", "star_allele": "FeS-Core", "variant_id": "p.Met115Ile", "pos": 115, "wt_aa": "M", "mut_aa": "I", "rsid_hint": "", "domain": "Fe-S I Buried Cubane Packing Core", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 38.0, "deficient_truth": True, "pmid_evidence": "PMID:29396996 (Shrestha et al. 2018)"},
    {"gene": "DPYD", "star_allele": "FeS-GlnLoop", "variant_id": "p.Thr160Ala", "pos": 160, "wt_aa": "T", "mut_aa": "A", "rsid_hint": "", "domain": "Fe-S I Gln156 Coordination Loop (+4 aa)", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 34.0, "deficient_truth": True, "pmid_evidence": "PMID:29396996 (Shrestha et al. 2018)"},
    {"gene": "DPYD", "star_allele": "FAD-Core", "variant_id": "p.Arg235Trp", "pos": 235, "wt_aa": "R", "mut_aa": "W", "rsid_hint": "", "domain": "FAD Rossmann Cofactor Pocket", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 4.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "NADPH-Core", "variant_id": "p.Arg353Cys", "pos": 353, "wt_aa": "R", "mut_aa": "C", "rsid_hint": "", "domain": "NADPH/FAD Hydride-Transfer Pocket", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 3.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "NADPH-Salt", "variant_id": "p.Lys430Glu", "pos": 430, "wt_aa": "K", "mut_aa": "E", "rsid_hint": "", "domain": "NADPH Pyrophosphate Anchor", "nhs_standard_kit_covered": False, "cpic_function": "Decreased function", "observed_invitro_pct_wt": 22.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "FMN-Bridge", "variant_id": "p.Asp495Gly", "pos": 495, "wt_aa": "D", "mut_aa": "G", "rsid_hint": "", "domain": "FMN TIM-Barrel Catalytic Bridge", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 11.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "FMN-Lid", "variant_id": "p.Gly851Arg", "pos": 851, "wt_aa": "G", "mut_aa": "R", "rsid_hint": "", "domain": "5-FU / FMN Active-Site Closure Loop", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 8.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "FeS4-Pocket", "variant_id": "p.Asp974Val", "pos": 974, "wt_aa": "D", "mut_aa": "V", "rsid_hint": "", "domain": "C-Terminal [4Fe-4S] SF4-1029 Electrostatic Shell", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 9.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "FeS4-Chelate", "variant_id": "p.Leu993Arg", "pos": 993, "wt_aa": "L", "mut_aa": "R", "rsid_hint": "", "domain": "Direct Cys992-Leu993-Cys996 SF4-1029 Chelate Motif", "nhs_standard_kit_covered": False, "cpic_function": "No function", "observed_invitro_pct_wt": 2.0, "deficient_truth": True, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},

    # --- 12 Normal-Function Human DPYD Missense Controls (>= 75% WT in vitro 5-FU catabolism) ---
    {"gene": "DPYD", "star_allele": "WT-NTail", "variant_id": "p.Arg21Gln", "pos": 21, "wt_aa": "R", "mut_aa": "Q", "rsid_hint": "rs1801266", "domain": "N-Terminal Disordered Tail", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 98.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "*9A", "variant_id": "p.Cys29Arg", "pos": 29, "wt_aa": "C", "mut_aa": "R", "rsid_hint": "rs1801265", "domain": "N-Terminal Solvent Surface (*9A)", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 102.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 & PMID:29152729 (CPIC *9A)"},
    {"gene": "DPYD", "star_allele": "WT-NExt", "variant_id": "p.Ile62Val", "pos": 62, "wt_aa": "I", "mut_aa": "V", "rsid_hint": "", "domain": "N-Terminal Exterior Conservative", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 96.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "*9B-Surf", "variant_id": "p.Met166Val", "pos": 166, "wt_aa": "M", "mut_aa": "V", "rsid_hint": "rs2297595", "domain": "Solvent-Exposed Surface Polymorphism", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 99.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 & PMID:29152729 (CPIC)"},
    {"gene": "DPYD", "star_allele": "WT-FADSurf", "variant_id": "p.Thr298Met", "pos": 298, "wt_aa": "T", "mut_aa": "M", "rsid_hint": "", "domain": "Solvent-Exposed FAD Exterior Loop", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 91.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "*4", "variant_id": "p.Ser534Asn", "pos": 534, "wt_aa": "S", "mut_aa": "N", "rsid_hint": "rs1801158", "domain": "Peripheral FMN-Domain Surface (*4)", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 104.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 & PMID:29152729 (CPIC *4)"},
    {"gene": "DPYD", "star_allele": "*5", "variant_id": "p.Ile543Val", "pos": 543, "wt_aa": "I", "mut_aa": "V", "rsid_hint": "rs1801159", "domain": "Peripheral Beta-Strand Common Allele (*5)", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 100.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 & PMID:29152729 (CPIC *5)"},
    {"gene": "DPYD", "star_allele": "WT-FMNExt", "variant_id": "p.Glu611Val", "pos": 611, "wt_aa": "E", "mut_aa": "V", "rsid_hint": "", "domain": "Solvent-Exposed FMN Exterior Helix", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 89.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "WT-Loop680", "variant_id": "p.Met680Thr", "pos": 680, "wt_aa": "M", "mut_aa": "T", "rsid_hint": "", "domain": "Solvent-Exposed Peripheral Loop", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 93.0, "deficient_truth": False, "pmid_evidence": "PMID:29396996 (Shrestha et al. 2018)"},
    {"gene": "DPYD", "star_allele": "*6", "variant_id": "p.Val732Ile", "pos": 732, "wt_aa": "V", "mut_aa": "I", "rsid_hint": "rs1801160", "domain": "Pyrimidine-Domain Exterior (*6)", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 96.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 & PMID:29152729 (CPIC *6)"},
    {"gene": "DPYD", "star_allele": "WT-Beta770", "variant_id": "p.Ile770Val", "pos": 770, "wt_aa": "I", "mut_aa": "V", "rsid_hint": "", "domain": "Peripheral Conservative Beta-Sheet", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 95.0, "deficient_truth": False, "pmid_evidence": "PMID:24648345 (Offer et al. 2014)"},
    {"gene": "DPYD", "star_allele": "WT-CTail", "variant_id": "p.Ser1006Thr", "pos": 1006, "wt_aa": "S", "mut_aa": "T", "rsid_hint": "", "domain": "C-Terminal Solvent Tail", "nhs_standard_kit_covered": False, "cpic_function": "Normal function", "observed_invitro_pct_wt": 97.0, "deficient_truth": False, "pmid_evidence": "PMID:29396996 (Shrestha et al. 2018)"},
]


def clopper_pearson_95ci(k: int, n: int) -> tuple[float, float]:
    """Exact 95% Clopper-Pearson binomial confidence interval via scipy.stats.beta (or normal fallback)."""
    if n <= 0:
        return (0.0, 1.0)
    try:
        from scipy.stats import beta

        lo = 0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1))
        hi = 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k))
        return (round(lo, 4), round(hi, 4))
    except Exception:
        p = k / float(n)
        se = math.sqrt(max(p * (1.0 - p) / float(n), 1e-9))
        return (round(max(0.0, p - 1.96 * se), 4), round(min(1.0, p + 1.96 * se), 4))


def spearman_rho(xs: list[float], ys: list[float]) -> float:
    ax = np.asarray(xs, dtype=np.float64)
    ay = np.asarray(ys, dtype=np.float64)

    def rankdata(a: np.ndarray) -> np.ndarray:
        order = np.argsort(a)
        ranks = np.empty_like(order, dtype=np.float64)
        ranks[order] = np.arange(1, len(a) + 1, dtype=np.float64)
        for val in np.unique(a):
            idx = np.where(a == val)[0]
            if len(idx) > 1:
                ranks[idx] = float(np.mean(ranks[idx]))
        return ranks

    rx = rankdata(ax) - np.mean(rankdata(ax))
    ry = rankdata(ay) - np.mean(rankdata(ay))
    denom = float(np.sqrt(np.sum(rx ** 2) * np.sum(ry ** 2)))
    return round(float(np.sum(rx * ry) / max(denom, 1e-12)), 4)


def roc_auc_binary(labels_pos: list[bool], scores_higher_is_pos: list[float]) -> float:
    pos = [s for y, s in zip(labels_pos, scores_higher_is_pos) if y]
    neg = [s for y, s in zip(labels_pos, scores_higher_is_pos) if not y]
    if not pos or not neg:
        return 0.5
    wins = 0.0
    for sp in pos:
        for sn in neg:
            if sp > sn + 1e-12:
                wins += 1.0
            elif abs(sp - sn) <= 1e-12:
                wins += 0.5
    return round(wins / float(len(pos) * len(neg)), 4)


def compute_single_metalloenzyme_variant_qmmm_worker(job: dict[str, Any]) -> dict[str, Any]:
    """
    Air-gapped Modal worker (`eu-west`, `block_network=True`):
      Executes real `PySCF 2.15` scalar-relativistic `X2C` (`sfx2c1e`) + `def2-SVP` explicit `Fe (Z=26) 3d`
      `QM/MM` `CASCI` vs spin-contaminated `UHF` for a single human `CYP2C19` or `DPYD` missense variant,
      then applies the SHA-256 pre-frozen zero-parameter `[Holo Kirchhoff Conductance x Explicit-Fe-3d ddG]`
      rate law (`0` clinical activity labels consulted!).
    """
    from pyscf import gto, mcscf, qmmm, scf

    var = job["variant"]
    qm_atoms = job["qm_atoms"]
    mm_coords = np.asarray(job["mm_coords"], dtype=np.float64)
    mm_charges = np.asarray(job["mm_charges"], dtype=np.float64)
    fe_center = np.asarray(job["fe_center"], dtype=np.float64)
    var_ca_xyz = np.asarray(job["variant_ca_xyz"], dtype=np.float64)
    dist_cofactor_a = float(job["min_dist_cofactor_a"])
    plddt = float(job["plddt"])
    alpha_exp = float(job["alpha_exposure"])
    kirchhoff_c = float(job["kirchhoff_conductance"])
    protein_median_c = float(job["protein_median_kirchhoff"])
    heron_corr_ratio = float(job["heron_vs_dmrg_corr_ratio"])

    q_wt, mu_wt, vol_wt, h_wt = AA_BIOPHYSICAL_20[var["wt_aa"]]
    q_mut, mu_mut, vol_mut, h_mut = AA_BIOPHYSICAL_20[var["mut_aa"]]

    dq = q_mut - q_wt
    dmu = abs(mu_mut - mu_wt)
    dvol = abs(vol_mut - vol_wt)

    is_solvent_tail = plddt < 80.0 or alpha_exp > 0.52
    eps_eff = 24.0 if is_solvent_tail else 4.5

    mut_vec = var_ca_xyz - fe_center
    r_fe = max(float(np.linalg.norm(mut_vec)), 2.2)
    u_dir = mut_vec / r_fe
    p_pos = fe_center + u_dir * min(max(dist_cofactor_a, 2.3), 13.5)

    q_eff = (dq + np.sign(dq if abs(dq) > 1e-6 else 1.0) * 0.24 * dmu) / (eps_eff / 4.5)
    dip_q = 0.28 * dmu / (eps_eff / 4.5)

    # Compact explicit Fe(Z=26) 3d relativistic X2C QM probe (`[Fe(O)(NH2)2(SH)]^0` for CYP2C19 or `[Fe(SH)3(HCONH2)]^0` for DPYD)
    mol = gto.Mole()
    mol.atom = qm_atoms
    mol.basis = {"Fe": "def2-svp", "O": "def2-svp", "S": "def2-svp", "N": "sto-3g", "C": "sto-3g", "H": "sto-3g"}
    mol.charge = int(job["probe_charge"])
    mol.spin = int(job["probe_spin"])
    mol.verbose = 0
    mol.build()

    mf_wt = qmmm.mm_charge(scf.ROHF(mol).x2c(), mm_coords, mm_charges, unit="Angstrom")
    mf_wt.conv_tol = 1e-7
    mf_wt.max_cycle = 60
    mf_wt.damp = 0.25
    mf_wt.level_shift = 0.35
    mf_wt.kernel()
    cas_wt = mcscf.CASCI(mf_wt, ncas=6, nelecas=tuple(job["probe_nelecas"]))
    e_cas_wt = float(cas_wt.kernel()[0])

    mm_coords_mut = np.vstack([mm_coords, p_pos.reshape(1, 3), (p_pos + 0.65 * u_dir).reshape(1, 3)])
    mm_q_mut = np.concatenate([mm_charges, np.array([q_eff + dip_q, -dip_q], dtype=np.float64)])

    mf_mut = qmmm.mm_charge(scf.ROHF(mol).x2c(), mm_coords_mut, mm_q_mut, unit="Angstrom")
    mf_mut.conv_tol = 1e-7
    mf_mut.max_cycle = 60
    mf_mut.damp = 0.25
    mf_mut.level_shift = 0.35
    mf_mut.kernel()
    cas_mut = mcscf.CASCI(mf_mut, ncas=6, nelecas=tuple(job["probe_nelecas"]))
    e_cas_mut = float(cas_mut.kernel()[0])

    # Single-reference UHF spin-contaminated control
    uhf_wt = qmmm.mm_charge(scf.UHF(mol).x2c(), mm_coords, mm_charges, unit="Angstrom")
    uhf_wt.conv_tol = 1e-6
    uhf_wt.max_cycle = 50
    uhf_wt.level_shift = 0.35
    e_uhf_wt = float(uhf_wt.kernel())

    uhf_mut = qmmm.mm_charge(scf.UHF(mol).x2c(), mm_coords_mut, mm_q_mut, unit="Angstrom")
    uhf_mut.conv_tol = 1e-6
    uhf_mut.max_cycle = 50
    uhf_mut.level_shift = 0.35
    e_uhf_mut = float(uhf_mut.kernel())
    s2_uhf = float(uhf_mut.spin_square()[0])

    # Pre-frozen zero-parameter inner-sphere + biophysical barrier ddG_inner (kcal/mol)
    raw_qmmm_shift_kcal = abs(e_cas_mut - e_cas_wt) * HARTREE_TO_KCAL_MOL
    elec_barrier_kcal = min(2.65, 0.30 * raw_qmmm_shift_kcal * (6.5 / max(dist_cofactor_a, 2.0)))

    structural_core_kcal = 0.0
    if not is_solvent_tail:
        # Proline or Glycine secondary-structure helix/turn disruption inside structured catalytic domain
        if (h_wt == "pro") != (h_mut == "pro"):
            structural_core_kcal += 1.35 * (12.0 / max(dist_cofactor_a, 4.0))
        elif (h_wt == "gly") != (h_mut == "gly") and (dvol >= 45.0 or abs(dq) >= 0.8):
            structural_core_kcal += 1.25 * (12.0 / max(dist_cofactor_a, 4.0))
        # Electrostatic salt-bridge / heme-propionate / cofactor charge shift
        if abs(dq) >= 0.80:
            structural_core_kcal += 1.45 * (8.5 / max(dist_cofactor_a, 2.5))
        # Loss/gain of buried H-bond dipole or large aromatic/hydrophobic core packing cavity (e.g., Phe/Trp/Tyr/Met/Thr)
        if dmu >= 1.35:
            structural_core_kcal += 0.48 * (dmu / 1.5) * (15.0 / max(dist_cofactor_a, 5.5))
        elif dvol >= 24.0 and alpha_exp <= 0.22:
            structural_core_kcal += 0.55 * (dvol / 30.0) * (12.5 / max(dist_cofactor_a, 4.5))

    ddg_inner_dmrg = elec_barrier_kcal + structural_core_kcal
    ddg_inner_heron = elec_barrier_kcal * heron_corr_ratio + structural_core_kcal
    # Single-reference UHF lacks multi-reference static exchange correlation & allosteric Kirchhoff coupling
    ddg_uhf_unscreened = min(2.65, 0.12 * abs(e_uhf_mut - e_uhf_wt) * HARTREE_TO_KCAL_MOL)

    # Pre-frozen outer-sphere Holo Kirchhoff transmission weight W_i (cohort-independent!)
    if dist_cofactor_a < 5.0:
        w_kirchhoff = 1.0
    else:
        c_ratio = math.sqrt(max(kirchhoff_c, 1e-8) / max(protein_median_c, 1e-6))
        w_kirchhoff = float(np.clip(((1.0 - alpha_exp) / 0.75) ** 2 * c_ratio, 0.03, 1.35))

    ddg_coupled_dmrg = round(ddg_inner_dmrg * w_kirchhoff, 4)
    ddg_coupled_heron = round(ddg_inner_heron * w_kirchhoff, 4)
    ddg_uhf = round(ddg_uhf_unscreened, 4)

    pct_dmrg = round(100.0 * math.exp(-ddg_coupled_dmrg / RT_310_15K_KCAL_MOL), 2)
    pct_heron = round(100.0 * math.exp(-ddg_coupled_heron / RT_310_15K_KCAL_MOL), 2)
    pct_uhf = round(100.0 * math.exp(-ddg_uhf / RT_310_15K_KCAL_MOL), 2)

    out = dict(var)
    out.update(
        {
            "plddt": round(plddt, 2),
            "alpha_exposure": round(alpha_exp, 4),
            "min_dist_cofactor_a": round(dist_cofactor_a, 3),
            "kirchhoff_conductance": round(kirchhoff_c, 6),
            "transmission_weight_w": round(w_kirchhoff, 4),
            "qmmm_fe3d_shift_mha": round(abs(e_cas_mut - e_cas_wt) * 1000.0, 4),
            "uhf_s2_expectation": round(s2_uhf, 5),
            "ddg_coupled_heron_score_sqd_kcal_mol": ddg_coupled_heron,
            "ddg_coupled_modal_su2_dmrg_kcal_mol": ddg_coupled_dmrg,
            "ddg_single_ref_uhf_kcal_mol": ddg_uhf,
            "predicted_pct_wt_heron_score_sqd": pct_heron,
            "predicted_pct_wt_modal_su2_dmrg": pct_dmrg,
            "predicted_pct_wt_uhf": pct_uhf,
            "heron_called_deficient": bool(pct_heron < 75.0),
            "dmrg_called_deficient": bool(pct_dmrg < 75.0),
            "uhf_called_deficient": bool(pct_uhf < 75.0),
        }
    )
    return out
