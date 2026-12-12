"""
Automated scientific integrity, legal segregation & hygiene verification for mecfs-open-discovery
(permanent archive alias: mecfs-alphafold-kinome; Zenodo Concept DOI: 10.5281/zenodo.25124129).

Verifies ALL v3.1, v4.0, v5.0, and v6.0 invariants:
1. All required deliverables (v3/v4/v5/v6 docs, plain-language PDFs, interactive web app docs/index.html,
   .zenodo.json, CITATION.cff v6.0.0, Fig1-Fig15, CSVs, cofolding/ + 5 flagship Boltz-2 v6 CIFs,
   scripts 01_-30_ + verify_results.py, 36 BOM-free licenses) exist.
2. v3.1 Kinome, AFDB v6 pLDDT, OpenFDA Drug/DDI, and STRING v12 invariants.
3. Track A legal compliance: 36 BOM-free upstream license notices (incl. cellgemma_apache2, boltz2_mit,
   admet_ai_mit, gse214283_geo), strict CC BY-SA 3.0 segregation for results/v4_cc_by_sa_chembl/,
   results/v5_cc_by_sa_chembl/, results/v6_cc_by_sa_chembl/, Fig7, Fig12 & Fig15 (zero AlphaFold /
   AlphaGenome / CellGemma leakage), zero ChEMBL leakage in results/v6/ & cofolding/boltz2_v6_models/.
4. v4.0 Tracks B1-E invariants & v5.0 Tracks A1-A5 invariants.
5. v6.0 GPU Foundation-Model invariants:
   - Real GSE214283 human scRNA-seq (116 samples, 30 ME/CFS + 28 CTRL, 479,234 QC cells, 0 BH-FDR<0.10)
   - CellGemma null-calibrated primary PBMC cytokines (CSF2 0.4921, CD40LG 0.2681), CRISPR (TBK1 0.2139,
     NFE2L2 null 0.0011 + 0.1395 IFN storm), combinatorial synergy (DMF+Nerandomilast 0.1333, GRK5+PDE4B 0.1760)
   - MIT Boltz-2 3D validation (6NZP 0.723 A, PDE4B Leu674 3.17 A vs PDE4D Gln730 7.90 A, BTK Cys481 2.76 A
     vs 4.88 A / Tyr551 3.50 A, n=30 calibration r=0.5849, rho=0.5004, TAOK3 non-binders <0.08, PF-4800567 flip)
   - MIT ADMET-AI safety audit (Paroxetine CYP2D6=0.9747 / 99.4%, Trazodone hERG=88.8%, Rilzabrutinib/Avacopan
     CYP3A4, clean DMF/MMF/Nerandomilast/Seladelpar, segregated CHEMBL3718965 vs CHEMBL5653589)
   - Updated Part B (.zenodo.json & CITATION.cff v6.0.0 + DOI, 12-PDF zero-CDN docs/index.html with v6 Tab 5)
6. Deep security & hygiene: zero .env files, zero leaked API keys, zero RFC1918 private IPs, zero SSH
   credentials, zero hardcoded local/private paths across all tracked docs, HTML, JSON, YAML, CSV, CIF,
   license files, all 31 Python scripts, and all 12 PDF text streams.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent


def read_csv(rel_path: str) -> list[dict[str, str]]:
    with (REPO_ROOT / rel_path).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def check(condition: bool, msg: str, failures: list[str]) -> None:
    if condition:
        print(f"  [PASS] {msg}")
    else:
        print(f"  [FAIL] {msg}")
        failures.append(msg)


def main() -> int:
    failures: list[str] = []
    print("=== mecfs-open-discovery v6.0 Automated Integrity, Legal & Hygiene Audit ===\n")

    # ------------------------------------------------------------------
    # 1. File presence checks (v3.1 + v4.0 + v5.0 + v6.0)
    # ------------------------------------------------------------------
    required_files = [
        "README.md",
        "LICENSE",
        "CITATION.cff",
        ".zenodo.json",
        "requirements.txt",
        "CONTRIBUTING.md",
        # v3.1 deliverables
        "docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.md",
        "docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.pdf",
        "docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.md",
        "docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.pdf",
        "docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.md",
        "docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf",
        "docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.md",
        "docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.pdf",
        "figures/Fig1_Kinase_Enrichment_Audit.png",
        "figures/Fig2_Kinase_x_MECFS_Pillar_Heatmap.png",
        "figures/Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png",
        "results/MECFS_v3_Matched_ClusterPerm_Stats.csv",
        "results/MECFS_v3_Site_Directionality_pLDDT_Table.csv",
        "results/MECFS_v3_Drug_Safety_DDI_Matrix.csv",
        "results/MECFS_v3_STRING_Edges_9606.csv",
        # v4.0 deliverables
        "docs/MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.md",
        "docs/MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.pdf",
        "docs/MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.md",
        "docs/MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.pdf",
        "docs/plain-language/MECFS_Forschung_Einfach_Erklaert_DE.md",
        "docs/plain-language/MECFS_Forschung_Einfach_Erklaert_DE.pdf",
        "docs/plain-language/MECFS_Research_Plain_Language_Guide_EN.md",
        "docs/plain-language/MECFS_Research_Plain_Language_Guide_EN.pdf",
        "figures/Fig4_DecodeME_AlphaGenome_Tracks.png",
        "figures/Fig5_Foldseek_HumanVirus_3D_Mimicry.png",
        "figures/Fig6_MECFS_Endotypes_and_Trial_Gaps.png",
        "figures/Fig7_Isoform_Selectivity_Medicinal_Chemistry.png",
        "figures/Fig8_Supplements_Evidence_vs_Risk_Matrix.png",
        "results/v4/MECFS_v4_DecodeME_AlphaGenome_Triangulation.csv",
        "results/v4/MECFS_v4_Foldseek_HumanVirus_Mimicry.csv",
        "results/v4/MECFS_v4_Endotype_Biomarker_Drug_Atlas.csv",
        "results/v4/MECFS_v4_ClinicalTrials_Interventional_289.csv",
        "results/v4/MECFS_v4_PDB_Isoform_Selectivity_Pockets.csv",
        "results/v4/MECFS_v4_Supplements_Evidence_DDI_Audit.csv",
        "results/v4_cc_by_sa_chembl/LICENSE_CC_BY_SA_3.0.txt",
        "results/v4_cc_by_sa_chembl/MECFS_v4_ChEMBL_RDKit_Selectivity_Leads.csv",
        # v5.0 deliverables
        "docs/index.html",
        "docs/MECFS_v5_Expanded_Discovery_TAOK3_TyrosineKinome_Repurposing_EN.md",
        "docs/MECFS_v5_Expanded_Discovery_TAOK3_TyrosineKinome_Repurposing_EN.pdf",
        "docs/MECFS_v5_Erweiterte_Forschung_TAOK3_Tyrosinkinom_Repurposing_DE.md",
        "docs/MECFS_v5_Erweiterte_Forschung_TAOK3_Tyrosinkinom_Repurposing_DE.pdf",
        "figures/Fig9_TAOK3_and_SuSiE_AlphaGenome_FineMap.png",
        "figures/Fig10_TyrosineKinome_and_Overlooked_Repurposing_Atlas.png",
        "figures/Fig11_GPCR_Linear_Epitope_Mimicry_Audit.png",
        "figures/Fig12_3D_Selectivity_Pockets_and_Cofolding_Blueprints.png",
        "results/v5/MECFS_v5_DecodeME_SuSiE_AlphaGenome_FineMap.csv",
        "results/v5/MECFS_v5_TAOK3_Genomic_Junction_Audit.csv",
        "results/v5/MECFS_v5_TyrosineKinome_Clinical_Safety_Matrix.csv",
        "results/v5/MECFS_v5_TyrosineKinome_STRING_Summary.csv",
        "results/v5/MECFS_v5_GPCR_Epitope_Mimicry_Controlled.csv",
        "results/v5/MECFS_v5_GPCR_Epitope_Summary_Stats.csv",
        "results/v5/MECFS_v5_Structural_PDB_Inventory_and_Pockets.csv",
        "results/v5/MECFS_v5_Overlooked_Repurposing_Atlas.csv",
        "results/v5_cc_by_sa_chembl/LICENSE_CC_BY_SA_3.0.txt",
        "results/v5_cc_by_sa_chembl/MECFS_v5_TAOK3_ChEMBL_RDKit_Leads.csv",
        "results/v5_cc_by_sa_chembl/MECFS_v5_TKI_ChEMBL_RDKit_Audit.csv",
        "cofolding/README.md",
        "cofolding/cofolding_manifest.json",
        "scripts/19_taok3_and_susie_alphagenome_finemap.py",
        "scripts/20_tyrosine_kinome_network_and_safety.py",
        "scripts/21_gpcr_epitope_mimicry_audit.py",
        "scripts/22_structures_pymol_and_cofolding.py",
        "scripts/23_repurposing_levers_atlas.py",
        "scripts/24_generate_v5_figures.py",
        "scripts/25_render_v5_pdfs.py",
        "scripts/26_build_web_app.py",
        # v6.0 deliverables
        "docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_EN.md",
        "docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_EN.pdf",
        "docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_DE.md",
        "docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_DE.pdf",
        "figures/Fig13_GSE214283_and_CellGemma_Perturbation_Audit.png",
        "figures/Fig14_Boltz2_3D_Structures_Affinity_and_TAOK3_Screen.png",
        "figures/Fig15_ADMET_AI_Safety_and_ChEMBL_Selectivity_Audit.png",
        "results/v6/gse214283_sample_cell_counts.csv",
        "results/v6/gse214283_v3v5_targets_validation.csv",
        "results/v6/MECFS_v6_CellGemma_Null_Baselines.csv",
        "results/v6/MECFS_v6_CellGemma_Drug_Reversal_Screen.csv",
        "results/v6/MECFS_v6_CellGemma_CRISPR_Knockdowns.csv",
        "results/v6/MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv",
        "results/v6/MECFS_v6_CellGemma_Combinatorial_Synergy.csv",
        "results/v6/MECFS_v6_Boltz2_Approved_and_TAOK3_Screen.csv",
        "results/v6/MECFS_v6_ADMET_AI_Approved_Drugs.csv",
        "results/v6_cc_by_sa_chembl/LICENSE_CC_BY_SA_3.0.txt",
        "results/v6_cc_by_sa_chembl/MECFS_v6_Boltz2_ChEMBL_Selectivity_CC_BY_SA.csv",
        "results/v6_cc_by_sa_chembl/MECFS_v6_ADMET_AI_ChEMBL_Leads_CC_BY_SA.csv",
        "cofolding/boltz2_v6_models/README.md",
        "cofolding/boltz2_v6_models/A01_TYK2_JH2_Deucravacitinib_model_0.cif",
        "cofolding/boltz2_v6_models/A03_PDE4B_CR3_Nerandomilast_model_0.cif",
        "cofolding/boltz2_v6_models/A04_PDE4D_CR3_Nerandomilast_model_0.cif",
        "cofolding/boltz2_v6_models/A07_BTK_Remibrutinib_model_0.cif",
        "cofolding/boltz2_v6_models/A08_BTK_Fenebrutinib_model_0.cif",
        "scripts/27_v6_gse214283_and_cellgemma_audit.py",
        "scripts/28_v6_boltz2_and_admet_audit.py",
        "scripts/29_generate_v6_figures.py",
        "scripts/30_render_v6_pdfs.py",
    ]
    for rel in required_files:
        p = REPO_ROOT / rel
        check(p.exists() and p.stat().st_size > 0, f"File exists & non-empty: {rel}", failures)

    # ------------------------------------------------------------------
    # 2. v3.1 Statistical, Structural, Drug & STRING invariants
    # ------------------------------------------------------------------
    stats = read_csv("results/MECFS_v3_Matched_ClusterPerm_Stats.csv")
    check(len(stats) == 117, f"v3 Stats table has 117 ME/CFS-active kinases (got {len(stats)})", failures)
    fdr_sig = sum(1 for r in stats if float(r["CTRLMatched_ClusterPerm_BH_FDR"]) < 0.05)
    check(fdr_sig == 0, f"v3 Zero individual kinases survive BH-FDR < 0.05 (got {fdr_sig})", failures)
    nom_kinases = {r["Kinase_Gene"] for r in stats if float(r["CTRLMatched_ClusterPerm_p"]) < 0.05}
    for expected in ["ADRBK1", "ADRBK2", "GRK5", "CSNK1D", "PRKAA1"]:
        check(expected in nom_kinases, f"v3 Expected nominal kinase present (p_clust < 0.05): {expected}", failures)
    ck2_rows = [r for r in stats if r["Kinase_Gene"] == "CSNK2A1"]
    ck2_p = float(ck2_rows[0]["CTRLMatched_ClusterPerm_p"]) if ck2_rows else -1.0
    check(abs(ck2_p - 0.2416) < 0.005, f"v3 CSNK2A1 matched cluster p_clust ~ 0.2416 (got {ck2_p:.4f})", failures)

    sites = read_csv("results/MECFS_v3_Site_Directionality_pLDDT_Table.csv")
    check(len(sites) == 34, f"v3 Site table has 34 prioritized phosphosites (got {len(sites)})", failures)
    folded = sum(1 for r in sites if float(r["Residue_pLDDT"]) >= 70.0)
    check(folded == 2, f"v3 Exactly 2/34 sites reside in folded domains pLDDT >= 70 (got {folded})", failures)

    drugs = read_csv("results/MECFS_v3_Drug_Safety_DDI_Matrix.csv")
    check(len(drugs) == 14, f"v3 Drug safety/DDI matrix has 14 evaluated rows (got {len(drugs)})", failures)

    edges = read_csv("results/MECFS_v3_STRING_Edges_9606.csv")
    check(len(edges) == 343, f"v3 STRING v12 human network has 343 edges >= 0.400 (got {len(edges)})", failures)
    hc_edges = sum(1 for r in edges if float(r["combined_score"]) >= 0.700)
    check(hc_edges == 152, f"v3 STRING v12 high-confidence edges >= 0.700 = 152 (got {hc_edges})", failures)

    # ------------------------------------------------------------------
    # 3. Track A — Legal, BOM-free Licenses & CC BY-SA 3.0 Segregation
    # ------------------------------------------------------------------
    lic_files = sorted((REPO_ROOT / "licenses").glob("*.txt"))
    check(len(lic_files) == 36, f"Track A: 36 upstream license files mirrored in licenses/ (got {len(lic_files)})", failures)
    bom_files = [p.name for p in lic_files if p.read_bytes().startswith(b"\xef\xbb\xbf")]
    check(len(bom_files) == 0, f"Track A: Zero UTF-8 BOMs in licenses/ (found {bom_files})", failures)
    for req_lic in (
        "alphagenome_atlas_website_links_LICENSE.txt",
        "ucsc_genome_browser_LICENSE.txt",
        "cheminformatics_cofolding_LICENSE.txt",
        "ensembl_database_LICENSE.txt",
        "pymol_LICENSE.txt",
        "cellgemma_apache2_LICENSE.txt",
        "boltz2_mit_LICENSE.txt",
        "admet_ai_mit_LICENSE.txt",
        "gse214283_geo_LICENSE.txt",
    ):
        check((REPO_ROOT / "licenses" / req_lic).exists(), f"Track A: Required notice present: {req_lic}", failures)

    lic_txt = (REPO_ROOT / "LICENSE").read_text(encoding="utf-8")
    for tok in (
        "CC BY-NC 4.0",
        "CC BY-SA 3.0",
        "Fig7_Isoform_Selectivity_Medicinal_Chemistry.png",
        "Fig12_3D_Selectivity_Pockets_and_Cofolding_Blueprints.png",
        "Fig15_ADMET_AI_Safety_and_ChEMBL_Selectivity_Audit.png",
        "results/v5_cc_by_sa_chembl/",
        "results/v6_cc_by_sa_chembl/",
        "CellGemma",
        "Boltz-2",
        "ADMET-AI",
        "GSE214283",
        "PMID:38232699",
        "10.5281/zenodo.25124129",
        "10.1038/s41586-025-10014-0",
        "10.64898/2026.09.16.26363192",
        "10.64898/2026.11.11.765857",
        "GENCODE v46",
        "10.1101/2025.08.06.25333109",
        "PMID:36517845",
        "PMID:42015188",
        "PMID:22037378",
        "PMID:40703261",
    ):
        check(tok in lic_txt, f"Track A: LICENSE contains mandatory notice/citation '{tok}'", failures)
    check("aertzlich" not in lic_txt, "Track A: LICENSE German disclaimer has zero spelling typos", failures)

    # Ensure zero AlphaFold/AlphaGenome/CellGemma leakage across ALL CC BY-SA 3.0 ChEMBL CSVs (v4 + v5 + v6)
    for rel_sa in (
        "results/v4_cc_by_sa_chembl/MECFS_v4_ChEMBL_RDKit_Selectivity_Leads.csv",
        "results/v5_cc_by_sa_chembl/MECFS_v5_TAOK3_ChEMBL_RDKit_Leads.csv",
        "results/v5_cc_by_sa_chembl/MECFS_v5_TKI_ChEMBL_RDKit_Audit.csv",
        "results/v6_cc_by_sa_chembl/MECFS_v6_Boltz2_ChEMBL_Selectivity_CC_BY_SA.csv",
        "results/v6_cc_by_sa_chembl/MECFS_v6_ADMET_AI_ChEMBL_Leads_CC_BY_SA.csv",
    ):
        sa_txt = (REPO_ROOT / rel_sa).read_text(encoding="utf-8").lower()
        check(
            "alphagenome" not in sa_txt and "alphafold" not in sa_txt and "cellgemma" not in sa_txt,
            f"Track A: Segregated CC BY-SA 3.0 table has zero AF/AG/CellGemma leakage: {rel_sa}",
            failures,
        )

    # Ensure zero ChEMBL leakage across ALL non-ChEMBL v6 tables & flagship CIF models
    v6_non_chembl_files = sorted((REPO_ROOT / "results/v6").glob("*.csv")) + sorted(
        (REPO_ROOT / "cofolding/boltz2_v6_models").glob("*.cif")
    )
    bad_v6_non_ch = [
        str(p.relative_to(REPO_ROOT))
        for p in v6_non_chembl_files
        if re.search(r"(?<!non_)chembl", p.read_text(encoding="utf-8"), re.IGNORECASE)
    ]
    check(
        len(v6_non_chembl_files) == 14 and not bad_v6_non_ch,
        f"Track A: All {len(v6_non_chembl_files)} v6 non-ChEMBL CSVs & flagship CIFs have ZERO ChEMBL leakage"
        + (f" (found {bad_v6_non_ch})" if bad_v6_non_ch else ""),
        failures,
    )

    # ------------------------------------------------------------------
    # 4. v4.0 Invariants (Tracks B1 - E)
    # ------------------------------------------------------------------
    ag_rows = read_csv("results/v4/MECFS_v4_DecodeME_AlphaGenome_Triangulation.csv")
    check(len(ag_rows) == 10, f"v4 Track B1: 10 DecodeME lead variants audited (got {len(ag_rows)})", failures)
    ag_by_rs = {r["rsid"]: r for r in ag_rows}
    check(all(r["alphagenome_atlas_url"].startswith("https://deepmind.google.com/science/alphagenome/atlas?") for r in ag_rows),
          "v4 Track B1: All 10 variants have valid clickable AlphaGenome Atlas deep-links", failures)
    tp_url = ag_by_rs["rs58282262"]["alphagenome_track_predictions_url"]
    check(
        "track-predictions?" in tp_url
        and "scores=" in tp_url
        and "SPLICE_JUNCTIONS" in tp_url
        and "RNA_SEQ" in tp_url
        and "ENSG00000135090.14" in tp_url
        and "m=variant" in tp_url
        and "i=chr12:" in tp_url,
        "v4 Track B1: rs58282262 /track-predictions URL includes official scores= (TAOK3 SPLICE_JUNCTIONS + RNA_SEQ) & bounded i=",
        failures,
    )
    check("8.517705" not in ag_by_rs["rs6066909"]["interpretation_tier"],
          "v4 Track B1: rs6066909 AVI Phred cleanly rounded in CSV tier text", failures)
    check(abs(float(ag_by_rs["rs58282262"]["or_gwas"]) - 1.111) < 1e-4,
          "v4 Track B1: rs58282262 GWAS-2 OR == 1.111", failures)
    check(int(ag_by_rs["rs58282262"]["ag1_n_raw_ge_01"]) == 1010,
          "v4 Track B1: rs58282262 has 1,010 AG1 tracks |raw|>=0.1", failures)
    check("SPLICE_JUNCTIONS:TAOK3" in ag_by_rs["rs58282262"]["ag1_top_splice"],
          "v4 Track B1: rs58282262 records TAOK3 SPLICE_JUNCTIONS hit", failures)
    check(int(ag_by_rs["rs35306732"]["ag1_n_raw_ge_01"]) == 41 and ag_by_rs["rs35306732"]["interpretation_tier"].startswith("Tier B"),
          "v4 Track B1: rs35306732 (OLFM4) upgraded to Tier B with 41 tracks |raw|>=0.1", failures)
    check(int(ag_by_rs["rs9358913"]["ag1_n_raw_ge_01"]) == 30 and abs(float(ag_by_rs["rs9358913"]["ag1_top1_raw"]) - 0.2919) < 0.002,
          "v4 Track B1: rs9358913 (BTN2A2) records 30 tracks & POLR2A +0.2919", failures)
    check(all(int(r["encode_ucsc_direct_overlap"]) == 0 for r in ag_rows),
          "v4 Track B1: UCSC ENCODE cCREs confirms 0/10 direct overlaps", failures)
    check(all(int(ag_by_rs[rs]["encode_ucsc_ccres_2500bp"]) == 0 for rs in ("rs7165327", "rs58282262", "rs35306732")),
          "v4 Track B1: 0 cCREs within +/-2.5 kb for rs7165327, rs58282262, rs35306732", failures)
    check(float(ag_by_rs["rs58282262"]["gnomad_v4_af"]) > 0.10 and float(ag_by_rs["rs34626694"]["gnomad_v4_af"]) > 0.20 and float(ag_by_rs["rs11482246"]["gnomad_v4_af"]) > 0.60,
          "v4 Track B1: All 3 multiallelic gnomAD v4 AFs accurately resolved", failures)
    check("PROTECTIVE" in ag_by_rs["rs12071663"]["allele_polarity"] and "PROTECTIVE" in ag_by_rs["rs59732267"]["allele_polarity"],
          "v4 Track B1: Protective GRCh38 ALT polarity explicitly documented for rs12071663 & rs59732267", failures)

    fs_rows = read_csv("results/v4/MECFS_v4_Foldseek_HumanVirus_Mimicry.csv")
    check(len(fs_rows) == 7, f"v4 Track B2: 7 Foldseek targets/controls audited (got {len(fs_rows)})", failures)
    fs_by_g = {r["gene"]: r for r in fs_rows}
    check(all(int(r["ebv_hhv4_strict_n"]) == 0 for r in fs_rows),
          "v4 Track B2: Strictly 0 Human EBV (HHV-4) significant 3D hits across all 7 proteins", failures)
    for g, cnt in {"AGTR1": 234, "EDNRA": 233, "CTRL_RHO": 210, "ADRB2": 75, "CHRM3": 26, "WASF3_WHD": 0, "CTRL_GAPDH": 0}.items():
        got = int(fs_by_g[g]["strict_human_virus_sig_n"])
        check(got == cnt, f"v4 Track B2: {g} strict human-virus hits == {cnt} (got {got})", failures)

    endo_rows = read_csv("results/v4/MECFS_v4_Endotype_Biomarker_Drug_Atlas.csv")
    endo_pmids: set[str] = set()
    for r in endo_rows:
        endo_pmids.update(re.findall(r"PMID:\d+", r["key_verified_pmids"]))
    check(len(endo_rows) == 7, f"v4 Track C: 7 biological ME/CFS endotypes mapped (got {len(endo_rows)})", failures)
    check(len(endo_pmids) == 14, f"v4 Track C: Exactly 14 unique verified PMIDs in Endotype Atlas (got {len(endo_pmids)})", failures)
    endo_all_txt = (REPO_ROOT / "results/v4/MECFS_v4_Endotype_Biomarker_Drug_Atlas.csv").read_text(encoding="utf-8")
    check("41057909" in endo_all_txt and "ZERO disease controls" in endo_all_txt and "10^-21" not in endo_all_txt,
          "v4 Track C: EpiSwitch discovery caveat documented & unverified PrecisionLife p<10^-21 omitted", failures)

    ct_rows = read_csv("results/v4/MECFS_v4_ClinicalTrials_Interventional_289.csv")
    supp_rows = [r for r in ct_rows if r["is_dietary_supplement"] == "True"]
    nac_rows = [r for r in ct_rows if r["nct_id"] == "NCT04542161"]
    check(len(ct_rows) == 289, f"v4 Track C: ClinicalTrials.gov table has 289 interventional trials (got {len(ct_rows)})", failures)
    check(sum(1 for r in ct_rows if r["truly_stopped"] == "True") == 18, "v4 Track C: Exactly 18 truly stopped trials excluding NCT07573709", failures)
    check(sum(1 for r in ct_rows if r["has_results"] == "True") == 25, "v4 Track C: Exactly 25/289 trials with results posted overall", failures)
    check(len(supp_rows) == 38 and sum(1 for r in supp_rows if r["has_results"] == "True") == 0,
          "v4 Track C: Dietary supplement trials results posted == 0/38", failures)
    check(len(nac_rows) == 1 and int(nac_rows[0]["enrollment"]) == 95,
          "v4 Track C: Active ME/CFS NAC trial NCT04542161 (n=95) verified", failures)

    pdb_rows = read_csv("results/v4/MECFS_v4_PDB_Isoform_Selectivity_Pockets.csv")
    pdb_ids = {r["pdb_id"] for r in pdb_rows}
    check(len(pdb_rows) == 9 and {"4HNI", "3V5W", "5UKL"}.issubset(pdb_ids),
          "v4 Track D: All 9 PDB co-crystals analyzed including 4HNI, 3V5W, 5UKL", failures)
    ch_rows = read_csv("results/v4_cc_by_sa_chembl/MECFS_v4_ChEMBL_RDKit_Selectivity_Leads.csv")
    ch_by_id = {r["chembl_id"]: r for r in ch_rows}
    check("CHEMBL3980829" not in ch_by_id and "CHEMBL4459120" not in ch_by_id,
          "v4 Track D: Cross-regime false-selectivity artifacts CHEMBL3980829 & CHEMBL4459120 eliminated", failures)
    check(ch_by_id["CHEMBL6159900"]["Brenk_pass"] == "False" and "Michael_acceptor_1" in ch_by_id["CHEMBL6159900"]["Alert_Details"],
          "v4 Track D: Fixed RDKit alert screening catches Brenk:Michael_acceptor_1 on CHEMBL6159900", failures)
    for clean_id in ("CHEMBL4855324", "CHEMBL3923163", "CHEMBL2069623", "CHEMBL3915353", "CHEMBL3125728", "CHEMBL3093260", "CHEMBL4742990"):
        check(clean_id in ch_by_id and ch_by_id[clean_id]["All_Alerts_Clean"] == "True",
              f"v4 Track D: Flagship alert-free lead verified clean: {clean_id}", failures)
    check("CHEMBL490" in ch_by_id and "CHEMBL577784" in ch_by_id and "CHEMBL101892" in ch_by_id and "PDB:K0E" in ch_by_id,
          "v4 Track D: Reference probes Paroxetine, BX-795, Sangivamycin & SR-3029 present", failures)
    check(ch_by_id["CHEMBL2069623"]["pref_name"] == "PF-4800567",
          "v4 Track D: CHEMBL2069623 preferred name PF-4800567 populated", failures)
    check(sum(1 for r in ch_rows if r["All_Alerts_Clean"] == "False") == 27,
          "v4 Track D: Total PAINS/Brenk/NIH alert-flagged compounds == 27", failures)

    supps = read_csv("results/v4/MECFS_v4_Supplements_Evidence_DDI_Audit.csv")
    check(len(supps) == 16, f"v4 Track E: Complete 16-supplement audit table present (got {len(supps)})", failures)
    supp_names = " ".join(r["supplement"] for r in supps)
    check("Sulforaphane" in supp_names and "TUDCA" in supp_names,
          "v4 Track E: Live-verified Sulforaphane & TUDCA entries included", failures)
    supp_txt = (REPO_ROOT / "results/v4/MECFS_v4_Supplements_Evidence_DDI_Audit.csv").read_text(encoding="utf-8")
    for kw in ("42964321", "41357333", "41683343", "34444817", "NCT02063126", "IVABRADINE", "NEUROPATHY", "MCAS", "38909349"):
        check(kw in supp_txt, f"v4 Track E: Critical evidence/safety marker present: '{kw}'", failures)

    en_mono = (REPO_ROOT / "docs/MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.md").read_text(encoding="utf-8")
    de_mono = (REPO_ROOT / "docs/MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.md").read_text(encoding="utf-8")
    check("97.5%" in en_mono and "72.8%" in en_mono and "49.8%" in en_mono and "96.8%" not in en_mono and "63.9%" not in en_mono,
          "v4 Docs Consistency: EN Monograph Table 5.1 kinase domain identities match CSV (97.5%, 72.8%, 49.8%)", failures)
    for exact_doc in ("CHEMBL4804285", "CHEMBL3887015", "CHEMBL2086267", "CHEMBL3124838", "CHEMBL4699564", "CHEMBL6096645"):
        check(exact_doc in en_mono, f"v4 Docs Consistency: EN Monograph Table 5.2 cites exact CSV document {exact_doc}", failures)
    check("7RKN" in en_mono and "2.25e-07" in en_mono and "7RKN" in de_mono and "2,25e-07" in de_mono,
          "v4 Docs Consistency: EN & DE Monographs CTRL_RHO PDB100 US28 matches CSV", failures)
    check("scores=chr12:118202773" in en_mono and "scores=chr12:118202773" in de_mono,
          "v4 Docs Consistency: EN & DE Monographs use official AlphaGenome Atlas scores= track-predictions URL", failures)

    # ------------------------------------------------------------------
    # 5. v5.0 Track A1 — LD-Verified SuSiE AlphaGenome & TAOK3 Invariants
    # ------------------------------------------------------------------
    fm_rows = read_csv("results/v5/MECFS_v5_DecodeME_SuSiE_AlphaGenome_FineMap.csv")
    check(len(fm_rows) == 26, f"v5 A1: 26 SuSiE fine-map variants audited (got {len(fm_rows)})", failures)
    fm_by_ot = {r["ot_id"]: r for r in fm_rows}
    check(all(r["alphagenome_atlas_url"].startswith("https://deepmind.google.com/science/alphagenome/atlas?") for r in fm_rows),
          "v5 A1: All 26 SuSiE variants have valid clickable AlphaGenome Atlas deep-links", failures)
    for ot_id, rs_exp, r2_exp in (
        ("20_48915069_T_C", "rs6019519", 1.0000),
        ("15_54873376_C_A", "rs8035778", 1.0000),
        ("1_173843501_C_A", "rs9425755", 1.0000),
        ("17_52221081_C_A", "rs12937096", 1.0000),
        ("20_49084802_A_G", "rs2075678", 0.8028),
        ("20_48895255_T_C", "rs6095352", 0.9259),
        ("17_52216139_T_C", "rs34127605", 0.9741),
        ("20_49153552_C_CA", "rs35209552", 0.6519),
    ):
        row = fm_by_ot[ot_id]
        check(
            row["cand_rsid"] == rs_exp and abs(float(row["ld_1000g_gbr_r2"]) - r2_exp) < 0.001,
            f"v5 A1: Live 1000G GBR LD verified for {rs_exp} ({ot_id}) r^2={row['ld_1000g_gbr_r2']}",
            failures,
        )
    check(
        fm_by_ot["17_52238771_C_T"]["ag1_vs_ag2_status"] == "AG1_Null_AG2_Active"
        and int(fm_by_ot["17_52238771_C_T"]["ag2_mono_n_ge01"]) == 135
        and fm_by_ot["1_173725403_G_A"]["ag1_vs_ag2_status"] == "AG1_Null_AG2_Active"
        and int(fm_by_ot["1_173725403_G_A"]["ag2_mono_n_ge01"]) == 3
        and fm_by_ot["6_97984426_C_CAA"]["ag1_vs_ag2_status"] == "AG1_Null_AG2_Active"
        and int(fm_by_ot["6_97984426_C_CAA"]["ag2_mono_n_ge01"]) == 2
        and fm_by_ot["12_118340992_A_T"]["ag1_vs_ag2_status"] == "AG1_and_AG2_Null",
        "v5 A1: AG1-null vs AG2-active separation accurately verified (17_52238771=135, 1_173725403=3, 6_97984426=2; 12_118340992=0/0)",
        failures,
    )
    check("0.405" in fm_by_ot["12_118170173_G_GT"]["ld_verification_tier"],
          "v5 A1: rs34175555 low GBR LD (<=0.405) & chr12 poly-T LD gap explicitly flagged", failures)

    j_rows = read_csv("results/v5/MECFS_v5_TAOK3_Genomic_Junction_Audit.csv")
    i11 = [r for r in j_rows if r["junction_str"] == "118201463:118212913"]
    check(
        len(j_rows) == 39 and len(i11) == 1 and "PRIMARY_FLANKING_CANDIDATE_JUNCTION" in i11[0]["candidate_role"],
        "v5 A1: TAOK3 Canonical Intron 11 (118201463:118212913) framed as primary flanking candidate junction",
        failures,
    )

    t3_ch = {r["chembl_id"]: r for r in read_csv("results/v5_cc_by_sa_chembl/MECFS_v5_TAOK3_ChEMBL_RDKit_Leads.csv")}
    c565 = t3_ch.get("CHEMBL5653589", {})
    rub = t3_ch.get("CHEMBL91829", {})
    check(
        c565.get("MW") == "503.5"
        and c565.get("cLogP") == "5.75"
        and c565.get("Ro5_MW_cLogP_violations") == "2"
        and c565.get("taok1_nM") == "Untested",
        "v5 A1: CHEMBL5653589 corrected to MW=503.5, cLogP=5.75, 2 Ro5 violations, TAOK1 Untested",
        failures,
    )
    check(
        rub.get("pref_name") == "RUBOXISTAURIN"
        and rub.get("taok3_nM") == "97.0"
        and rub.get("fold_sel_vs_taok1") == "18.6"
        and rub.get("fold_sel_vs_taok2") == "40.2"
        and "#8/115" in rub.get("audit_notes", ""),
        "v5 A1: Ruboxistaurin Davis 2011 Kd=97.0 nM (18.6x T1, 40.2x T2, #8/115) with caveats verified",
        failures,
    )

    # ------------------------------------------------------------------
    # 6. v5.0 Track A2 — Tyrosine Kinome & Safety Invariants
    # ------------------------------------------------------------------
    tki_cl = {r["drug"]: r for r in read_csv("results/v5/MECFS_v5_TyrosineKinome_Clinical_Safety_Matrix.csv")}
    check(len(tki_cl) == 17, f"v5 A2: 17 clinical TKIs audited (got {len(tki_cl)})", failures)
    check(
        tki_cl["Abrocitinib"]["mecfs_trials_n"] == "0"
        and tki_cl["Abrocitinib"]["long_covid_trials_n"] == "1"
        and tki_cl["Abrocitinib"]["faers_total_reports"] == "3948",
        "v5 A2: Abrocitinib (NCT06597396) fixed to 0 ME/CFS | 1 Long COVID and live FAERS=3948",
        failures,
    )
    check(
        "5.5 Rhabdomyolysis" in tki_cl["Deucravacitinib"]["key_fda_warnings_and_safety"]
        and "5.4 Malignancy" in tki_cl["Deucravacitinib"]["key_fda_warnings_and_safety"],
        "v5 A2: Deucravacitinib full FDA Sec 5 warnings (incl. 5.5 Rhabdomyolysis/CPK & 5.4 Malignancy) present",
        failures,
    )
    check(
        tki_cl["Rilzabrutinib"]["ddi_feasibility_score_5"] == "2.0"
        and "2.2x midazolam" in tki_cl["Rilzabrutinib"]["ddi_and_mecfs_comed_notes"]
        and "0.8 nM" in tki_cl["Rilzabrutinib"]["key_fda_warnings_and_safety"],
        "v5 A2: Rilzabrutinib downgraded to DDI 2.0/5 (2.2x CYP3A4 + PPI/famotidine + 0.8 nM TEC)",
        failures,
    )
    check(
        "EXCLUDED" in tki_cl["Tolebrutinib"]["v5_priority_tier"]
        and "Dec 2025" in tki_cl["Tolebrutinib"]["regulatory_status"],
        "v5 A2: Tolebrutinib strictly EXCLUDED (FDA CRL Dec 2025 fatal DILI)",
        failures,
    )
    check(
        "CSU" in tki_cl["Remibrutinib"]["regulatory_status"]
        and "Sept 30, 2026" in tki_cl["Fenebrutinib"]["regulatory_status"],
        "v5 A2: Remibrutinib (FDA CSU) & Fenebrutinib (NDA Priority Review Sept 30, 2026) verified",
        failures,
    )

    tki_str = read_csv("results/v5/MECFS_v5_TyrosineKinome_STRING_Summary.csv")
    check(
        len(tki_str) == 2
        and tki_str[0]["mapped_nodes_total"] == "36"
        and tki_str[0]["observed_edges"] == "131"
        and tki_str[1]["connected_nodes"] == "26"
        and tki_str[1]["observed_edges"] == "73"
        and tki_str[1]["cross_module_tk_mecfs_edges"] == "28",
        "v5 A2: STRING v12 dual-threshold summary verified (>=0.400: 36/131; >=0.700: 26/73/28)",
        failures,
    )

    tki_ch = read_csv("results/v5_cc_by_sa_chembl/MECFS_v5_TKI_ChEMBL_RDKit_Audit.csv")
    tki_cids = {r["chembl_id"] for r in tki_ch}
    check(
        "CHEMBL475251" in tki_cids and "CHEMBL461101" not in tki_cids,
        "v5 A2: Segregated TKI ChEMBL table fixed R406 to CHEMBL475251 (zero CHEMBL461101 Eltrombopag)",
        failures,
    )

    # ------------------------------------------------------------------
    # 7. v5.0 Track A3 — GPCR Linear Epitope Clean Negative Invariants
    # ------------------------------------------------------------------
    a3_ctrl = read_csv("results/v5/MECFS_v5_GPCR_Epitope_Mimicry_Controlled.csv")
    a3_stat = read_csv("results/v5/MECFS_v5_GPCR_Epitope_Summary_Stats.csv")
    hcmv_ecl2 = [r for r in a3_stat if r["loop"] == "ECL2" and r["virus"] == "HCMV_HHV5"][0]
    ic_rk = [r for r in a3_stat if r["test_type"] == "Intracellular_PolyRK_Motif_Audit"][0]
    check(
        len(a3_ctrl) == 370
        and any(r["gene"] == "OPN1MW" and r["excluded_identical_paralog_dedup"] == "True" for r in a3_ctrl),
        "v5 A3: 370 controlled rows with OPN1MW identical paralog flagged excluded",
        failures,
    )
    check(
        hcmv_ecl2["n_ctrl_dedup"] == "8"
        and hcmv_ecl2["p_mwu_2sided_core"] == "0.0127"
        and hcmv_ecl2["bh_fdr_10test_core"] == "0.1265"
        and hcmv_ecl2["p_subfamily_collapsed_core"] == "0.0667"
        and hcmv_ecl2["fisher_p_core_vs_null"] == "0.0537"
        and hcmv_ecl2["fisher_10test_fdr_core"] == "0.5365"
        and hcmv_ecl2["fisher_p_all9_vs_null"] == "0.1124",
        "v5 A3: Exact deduplicated ECL2 x HCMV clean-negative stats verified (0.0127 / 0.1265 / 0.0667 / 0.0537 / 0.5365 / 0.1124)",
        failures,
    )
    check(
        ic_rk["n_mecfs_all"] == "4/9"
        and ic_rk["n_ctrl_dedup"] == "1/10"
        and ic_rk["p_mwu_2sided_core"] == "0.1409"
        and ic_rk["med_z_all9"] == "427_aa"
        and ic_rk["med_z_ctrl_dedup"] == "342_aa",
        "v5 A3: Cytoplasmic [RK]{3,} clean negative verified (4/9 vs 1/10, p=0.1409, length 427 vs 342 aa)",
        failures,
    )

    # ------------------------------------------------------------------
    # 8. v5.0 Track A4 — 21 Experimental PDBs & 11 Portable Co-Folding Bundles
    # ------------------------------------------------------------------
    inv_rows = read_csv("results/v5/MECFS_v5_Structural_PDB_Inventory_and_Pockets.csv")
    n_exp_pdb = sum(1 for r in inv_rows if r["source_type"] == "Experimental_XRay")
    n_afdb = sum(1 for r in inv_rows if r["source_type"] == "AlphaFold_DB_v6")
    inv_ids = {r["structure_id"] for r in inv_rows}
    inv_by_id = {r["structure_id"]: r for r in inv_rows}
    check(
        n_exp_pdb == 21
        and n_afdb == 2
        and {"6BDN", "6NZP", "4KP6", "8UAP", "3V5W"}.issubset(inv_ids)
        and "Val651" in inv_by_id["4L00"]["selectivity_pocket_handles"]
        and "Val658" not in inv_by_id["4L00"]["selectivity_pocket_handles"]
        and "Val610" in inv_by_id["8BA3"]["selectivity_pocket_handles"],
        "v5 A4: Structural inventory has 21 PDBs + 2 AFDB v6 with verified JAK1:Val651 & JAK2:Val610 alignment",
        failures,
    )

    cf_manifest = json.loads((REPO_ROOT / "cofolding/cofolding_manifest.json").read_text(encoding="utf-8"))
    cf_names = {x["name"] for x in cf_manifest}
    check(
        len(cf_manifest) == 11
        and {
            "PDE4B_NERANDOMILAST",
            "GRK5_RH_KINASE_15_543_CHEMBL3093260",
            "TYK2_JH2_DEUCRAVACITINIB",
            "TYK2_JH2_DEUCRAVACITINIB_PROTIATED",
        }.issubset(cf_names),
        f"v5 A4: cofolding_manifest.json has all 11 bundles (9 primary + 2 controls; got {len(cf_manifest)})",
        failures,
    )
    cf_files_ok = True
    cf_msa_enabled = True
    for item in cf_manifest:
        for k in ("af3_json", "boltz2_yaml", "boltz_api_json"):
            fp = REPO_ROOT / item[k]
            if not fp.exists() or fp.stat().st_size == 0:
                cf_files_ok = False
            else:
                txt = fp.read_text(encoding="utf-8")
                if fp.suffix == ".json":
                    json.loads(txt)
                    if '"unpairedMsa"' in txt or '"type": "empty"' in txt:
                        cf_msa_enabled = False
                elif "msa: empty" in txt:
                    cf_msa_enabled = False
    pde4b_af3 = json.loads((REPO_ROOT / "cofolding/PDE4B_NERANDOMILAST_af3.json").read_text(encoding="utf-8"))
    check(
        cf_files_ok and cf_msa_enabled and len(pde4b_af3["sequences"]) == 4,
        "v5 A4: All 33 cofolding JSON/YAML files valid & MSA-enabled (no hardcoded msa:empty); PDE4B_NERANDOMILAST has ZN+MG",
        failures,
    )

    # ------------------------------------------------------------------
    # 9. v5.0 Track A5 — Overlooked Repurposing Atlas & Real PMIDs
    # ------------------------------------------------------------------
    a5_rows = {r["drug"]: r for r in read_csv("results/v5/MECFS_v5_Overlooked_Repurposing_Atlas.csv")}
    a5_txt = (REPO_ROOT / "results/v5/MECFS_v5_Overlooked_Repurposing_Atlas.csv").read_text(encoding="utf-8")
    check(len(a5_rows) == 22, f"v5 A5: 22 repurposing atlas entries verified (got {len(a5_rows)})", failures)
    check(
        a5_rows["Nerandomilast"]["mecfs_trials_n"] == "0"
        and a5_rows["Nerandomilast"]["long_covid_trials_n"] == "0"
        and a5_rows["Nerandomilast"]["fda_boxed_warning"] == "False"
        and a5_rows["Nerandomilast"]["ddi_feasibility_5"] == "4.5"
        and "PMID:36517845" in a5_rows["Nerandomilast"]["genetic_and_mechanistic_rationale"]
        and "PMID:42015188" in a5_rows["Nerandomilast"]["genetic_and_mechanistic_rationale"]
        and "NOT univariate DecodeME GWAS" in a5_rows["Nerandomilast"]["genetic_and_mechanistic_rationale"]
        and "36443866" not in a5_txt,
        "v5 A5: Nerandomilast 0|0 ZERO Sec 5 accurately attributed to PrecisionLife PMID:36517845 & PMID:42015188 (zero wrong 36443866)",
        failures,
    )
    for dname in ("Elamipretide", "Seladelpar", "Anifrolumab", "Avacopan"):
        check(
            dname in a5_rows
            and a5_rows[dname]["mecfs_trials_n"] == "0"
            and a5_rows[dname]["long_covid_trials_n"] == "0"
            and a5_rows[dname]["fda_boxed_warning"] == "False",
            f"v5 A5: Newly verified FDA-approved 0-trial drug present: {dname}",
            failures,
        )
    check(
        a5_rows["Iptacopan"]["fda_boxed_warning"] == "True"
        and a5_rows["Efgartigimod"]["fda_boxed_warning"] == "False"
        and "medicinalproduct" in a5_rows["Efgartigimod"]["faers_query_standard"]
        and "NCT05633407" in a5_rows["Efgartigimod"]["key_nct_ids"]
        and "NCT07260877" in a5_rows["VENT-03"]["key_nct_ids"]
        and "PMID:40703261" in a5_rows["Daratumumab"]["genetic_and_mechanistic_rationale"]
        and a5_rows["Daratumumab"]["faers_total_reports"] == "43812",
        "v5 A5: Live-fixed Iptacopan (BOXED=True), Efgartigimod (BOXED=False, honest FAERS query, POTS miss), VENT-03 & Daratumumab (FAERS=43812) verified",
        failures,
    )

    # ------------------------------------------------------------------
    # 10. v6.0 GPU Foundation-Model Invariants (GSE214283 + CellGemma + Boltz-2 + ADMET-AI)
    # ------------------------------------------------------------------
    gse_sc = read_csv("results/v6/gse214283_sample_cell_counts.csv")
    gse_qc = sum(int(r["n_cells_qc"]) for r in gse_sc)
    gse_cases = {r["subject_id"] for r in gse_sc if r["disease_state"] == "case"}
    gse_ctrls = {r["subject_id"] for r in gse_sc if r["disease_state"] == "control"}
    check(
        len(gse_sc) == 116 and len(gse_cases) == 30 and len(gse_ctrls) == 28 and gse_qc == 479234,
        f"v6 GSE214283: 116 samples (30 ME/CFS + 28 CTRL) & 479,234 QC cells verified (got {gse_qc})",
        failures,
    )
    gse_val = read_csv("results/v6/gse214283_v3v5_targets_validation.csv")
    gse_idx = {(r["cell_type"], r["day"], r["gene"]): r for r in gse_val}
    check(
        len(gse_val) == 583
        and sum(1 for r in gse_val if float(r["bh_fdr"]) < 0.10) == 0
        and abs(float(gse_idx[("B_Cell", "D2", "CD22")]["delta_log1p"]) - 0.0962) < 1e-4
        and abs(float(gse_idx[("B_Cell", "D2", "BTK")]["delta_log1p"]) - 0.0715) < 1e-4
        and abs(float(gse_idx[("Whole_PBMC", "D1", "S100A8")]["delta_log1p"]) - 0.2536) < 1e-4
        and abs(float(gse_idx[("Platelet", "D1", "HMOX1")]["delta_log1p"]) + 0.1135) < 1e-4
        and abs(float(gse_idx[("NK", "D1", "CSNK1D")]["delta_log1p"]) + 0.0790) < 1e-4,
        "v6 GSE214283: 583 donor-level DE rows, 0 transcriptome BH-FDR<0.10 & exact CD22/BTK/S100A8/HMOX1/CSNK1D signals verified",
        failures,
    )
    # Cross-verify Table 1 mean_case & mean_ctrl in EN & DE v6 monographs directly against GSE214283 CSV
    en_v6_md = (REPO_ROOT / "docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_EN.md").read_text(encoding="utf-8")
    de_v6_md = (REPO_ROOT / "docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_DE.md").read_text(encoding="utf-8")
    t1_keys = [
        ("Platelet", "D1", "ATG13"),
        ("B_Cell", "D2", "CD22"),
        ("B_Cell", "D2", "BTK"),
        ("CD14_Mono", "D2", "ADRB2"),
        ("Platelet", "D1", "WASF3"),
        ("Whole_PBMC", "D2", "ADRB2"),
        ("Whole_PBMC", "D2", "CCR2"),
        ("Whole_PBMC", "D1", "S100A8"),
        ("NK", "D1", "CSNK1D"),
        ("CD14_Mono", "D2", "TNF"),
        ("Whole_PBMC", "D1", "S100A9"),
        ("Whole_PBMC", "D2", "GRK5"),
        ("Platelet", "D1", "HMOX1"),
    ]
    t1_mismatches: list[str] = []
    for ct, day, g in t1_keys:
        row = gse_idx[(ct, day, g)]
        mc_en = f"`{float(row['mean_case']):.4f}` | `{float(row['mean_ctrl']):.4f}`"
        mc_de = mc_en.replace(".", ",")
        if mc_en not in en_v6_md:
            t1_mismatches.append(f"EN:{ct}_{day}_{g}")
        if mc_de not in de_v6_md:
            t1_mismatches.append(f"DE:{ct}_{day}_{g}")
    check(
        not t1_mismatches,
        "v6 GSE214283: All 13 Table 1 mean_case/mean_ctrl rows in EN & DE monographs exactly match CSV"
        + (f" (mismatches: {t1_mismatches})" if t1_mismatches else ""),
        failures,
    )

    cg_null = read_csv("results/v6/MECFS_v6_CellGemma_Null_Baselines.csv")
    cg_drug = read_csv("results/v6/MECFS_v6_CellGemma_Drug_Reversal_Screen.csv")
    cg_cr = read_csv("results/v6/MECFS_v6_CellGemma_CRISPR_Knockdowns.csv")
    cg_cy = read_csv("results/v6/MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv")
    cg_syn = read_csv("results/v6/MECFS_v6_CellGemma_Combinatorial_Synergy.csv")
    check(
        len(cg_null) == 11
        and len(cg_drug) == 72
        and len(cg_cr) == 36
        and len(cg_cy) == 54
        and len(cg_syn) == 12
        and all("mean_global_null_r" in rows[0] and "residual_gain_r" in rows[0] for rows in (cg_drug, cg_cr, cg_cy, cg_syn)),
        "v6 CellGemma: All 5 tables present (11/72/36/54/12 rows) with exact mean_global_null_r & residual_gain_r columns",
        failures,
    )
    cy_idx = {(r["cell_type"], r["cytokine"]): r for r in cg_cy}
    cr_idx = {(r["decoder"], r["target_gene"]): r for r in cg_cr}
    syn_idx = {r["perturbation_pair"]: r for r in cg_syn}
    dr_idx = {(r["cell_type"], r["drug_name"]): r for r in cg_drug}
    check(
        abs(float(cy_idx[("CD14_Mono", "CSF2")]["phenocopy_r_D2_case_vs_ctrl"]) - 0.4921) < 1e-4
        and abs(float(cy_idx[("CD14_Mono", "CSF2")]["residual_gain_r"]) - 0.3818) < 1e-4
        and abs(float(cy_idx[("B_Cell", "CD40LG")]["phenocopy_r_D2_case_vs_ctrl"]) - 0.2681) < 1e-4
        and abs(float(cr_idx[("k562", "TBK1")]["reversal_pearson_r"]) - 0.2139) < 1e-4
        and abs(float(cr_idx[("k562", "NFE2L2")]["reversal_pearson_r"]) - 0.0011) < 1e-4
        and abs(float(cr_idx[("k562", "NFE2L2")]["pw_IFN_I_ISG"]) - 0.13953) < 1e-4
        and abs(float(syn_idx["Dimethyl fumarate + Nerandomilast"]["reversal_r"]) - 0.1333) < 1e-4
        and abs(float(syn_idx["GRK5 + PDE4B"]["reversal_r"]) - 0.1760) < 1e-4
        and abs(float(dr_idx[("Whole_PBMC", "Sodium phenylbutyrate")]["reversal_pearson_r"]) - 0.3811) < 1e-4,
        "v6 CellGemma: Exact CSF2 (0.4921), CD40LG (0.2681), TBK1 (0.2139), NFE2L2 null (0.0011/IFN +0.140), DMF+Nerandomilast (0.1333), GRK5+PDE4B (0.1760) verified",
        failures,
    )

    b2_non = read_csv("results/v6/MECFS_v6_Boltz2_Approved_and_TAOK3_Screen.csv")
    b2_ch = read_csv("results/v6_cc_by_sa_chembl/MECFS_v6_Boltz2_ChEMBL_Selectivity_CC_BY_SA.csv")
    b2_exp = [r for r in (b2_non + b2_ch) if (r.get("exp_pActivity") or "").strip()]
    bx = np.array([float(r["exp_pActivity"]) for r in b2_exp])
    by = np.array([float(r["pred_pIC50"]) for r in b2_exp])
    b2_r = float(np.corrcoef(bx, by)[0, 1])

    def _ranks(arr: np.ndarray) -> np.ndarray:
        order = np.argsort(arr)
        out = np.empty_like(arr, dtype=float)
        i = 0
        while i < len(arr):
            j = i
            while j + 1 < len(arr) and arr[order[j + 1]] == arr[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                out[order[k]] = avg
            i = j + 1
        return out

    b2_rho = float(np.corrcoef(_ranks(bx), _ranks(by))[0, 1])
    b2_mae = float(np.mean(np.abs(bx - by)))
    b2_by_id = {r["complex_id"]: r for r in b2_non}
    b2_ch_id = {r["complex_id"]: r for r in b2_ch}
    taok3_clean_ok = all(
        float(b2_by_id[cid]["affinity_prob_binder"]) < 0.08
        for cid in ("A25_TAOK3_Deucravacitinib", "A26_TAOK3_Remibrutinib", "A27_TAOK3_Fenebrutinib", "A30_TAOK3_Nerandomilast")
    )
    pf_flip_ok = float(b2_ch_id["B12_CSNK1E_PF4800567"]["pred_pIC50"]) > float(b2_ch_id["B11_CSNK1D_PF4800567"]["pred_pIC50"])
    check(
        len(b2_non) == 30
        and len(b2_ch) == 12
        and len(b2_exp) == 30
        and "6NZP RMSD=0.723A" in b2_by_id["A01_TYK2_JH2_Deucravacitinib"]["notes"]
        and abs(b2_r - 0.5849) < 0.001
        and abs(b2_rho - 0.5004) < 0.001
        and abs(b2_mae - 0.989) < 0.005
        and taok3_clean_ok
        and pf_flip_ok,
        f"v6 Boltz-2: 30 non-ChEMBL + 12 ChEMBL complexes, 6NZP RMSD=0.723A, n=30 r={b2_r:.4f}, rho={b2_rho:.4f}, MAE={b2_mae:.3f}, TAOK3 non-binders <0.08 & PF-4800567 flip verified",
        failures,
    )

    # Verify exact 3D atomic contacts directly from the 5 published non-ChEMBL Boltz-2 CIFs
    def _cif_min_dist(cif_rel: str, res_seq: int) -> float:
        headers: list[str] = []
        p_pts: list[np.ndarray] = []
        l_pts: list[np.ndarray] = []
        in_atom = False
        for line in (REPO_ROOT / cif_rel).read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if s.startswith("_atom_site."):
                headers.append(s)
                in_atom = True
                continue
            if in_atom and (s.startswith("ATOM ") or s.startswith("HETATM ")):
                rec = dict(zip(headers, s.split()))
                if rec.get("_atom_site.type_symbol") == "H":
                    continue
                xyz = np.array([float(rec["_atom_site.Cartn_x"]), float(rec["_atom_site.Cartn_y"]), float(rec["_atom_site.Cartn_z"])])
                ch = rec.get("_atom_site.auth_asym_id")
                if ch == "A" and rec.get("_atom_site.auth_seq_id") == str(res_seq):
                    p_pts.append(xyz)
                elif ch == "L":
                    l_pts.append(xyz)
            elif in_atom and s.startswith("#"):
                in_atom = False
        return min(float(np.linalg.norm(px - lx)) for px in p_pts for lx in l_pts)

    d_l674 = _cif_min_dist("cofolding/boltz2_v6_models/A03_PDE4B_CR3_Nerandomilast_model_0.cif", 351)
    d_q730 = _cif_min_dist("cofolding/boltz2_v6_models/A04_PDE4D_CR3_Nerandomilast_model_0.cif", 351)
    d_c481_rem = _cif_min_dist("cofolding/boltz2_v6_models/A07_BTK_Remibrutinib_model_0.cif", 95)
    d_c481_fen = _cif_min_dist("cofolding/boltz2_v6_models/A08_BTK_Fenebrutinib_model_0.cif", 95)
    d_y551_fen = _cif_min_dist("cofolding/boltz2_v6_models/A08_BTK_Fenebrutinib_model_0.cif", 165)
    check(
        abs(d_l674 - 3.17) < 0.02
        and abs(d_q730 - 7.90) < 0.02
        and abs(d_c481_rem - 2.76) < 0.02
        and abs(d_c481_fen - 4.88) < 0.02
        and abs(d_y551_fen - 3.50) < 0.02,
        f"v6 Boltz-2 CIF 3D contacts verified: PDE4B Leu674={d_l674:.2f}A vs PDE4D Gln730={d_q730:.2f}A; BTK Remib Cys481={d_c481_rem:.2f}A vs Feneb Cys481={d_c481_fen:.2f}A / Tyr551={d_y551_fen:.2f}A",
        failures,
    )

    adm_app = {r["compound"]: r for r in read_csv("results/v6/MECFS_v6_ADMET_AI_Approved_Drugs.csv")}
    adm_ch = {r["chembl_id"]: r for r in read_csv("results/v6_cc_by_sa_chembl/MECFS_v6_ADMET_AI_ChEMBL_Leads_CC_BY_SA.csv")}
    check(
        len(adm_app) == 31
        and len(adm_ch) == 13
        and abs(float(adm_app["Paroxetine"]["CYP2D6_Veith"]) - 0.9747) < 1e-4
        and abs(float(adm_app["Paroxetine"]["CYP2D6_Veith_drugbank_approved_percentile"]) - 99.3673) < 0.1
        and abs(float(adm_app["Trazodone"]["hERG_drugbank_approved_percentile"]) - 88.7522) < 0.1
        and float(adm_app["Rilzabrutinib"]["CYP3A4_Veith_drugbank_approved_percentile"]) > 97.5
        and float(adm_app["Avacopan"]["CYP3A4_Veith_drugbank_approved_percentile"]) > 97.5
        and float(adm_app["Nerandomilast"]["AMES_drugbank_approved_percentile"]) < 7.0
        and float(adm_ch["CHEMBL3718965"]["hERG_drugbank_approved_percentile"]) < float(adm_ch["CHEMBL5653589"]["hERG_drugbank_approved_percentile"]),
        "v6 ADMET-AI: 31 approved + 13 ChEMBL rows, Paroxetine CYP2D6=0.9747 (99.4%), Trazodone hERG=88.8%, Rilzabrutinib/Avacopan CYP3A4, Nerandomilast AMES=6.2% & CHEMBL3718965>CHEMBL5653589 verified",
        failures,
    )

    # ------------------------------------------------------------------
    # 11. Part B — Web App (docs/index.html), .zenodo.json, CITATION.cff & Plain Guides (v6.0)
    # ------------------------------------------------------------------
    zen = json.loads((REPO_ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    cff = (REPO_ROOT / "CITATION.cff").read_text(encoding="utf-8")
    check(
        zen.get("version") == "6.0.0"
        and 'version: "6.0.0"' in cff
        and "mecfs-open-discovery" in cff
        and "10.5281/zenodo.25124129" in cff,
        "Part B: Valid .zenodo.json & CITATION.cff v6.0.0 referencing mecfs-open-discovery & Zenodo DOI 10.5281/zenodo.25124129",
        failures,
    )

    html_txt = (REPO_ROOT / "docs/index.html").read_text(encoding="utf-8")
    has_cdn = bool(re.search(r"<(?:script|link)\b[^>]*(?:src|href)=[\"']https?://", html_txt, re.I))
    m_data = re.search(r"const DATA = (\{.*?\});\nlet LANG =", html_txt, re.S)
    web_data = json.loads(m_data.group(1).replace("<\\/", "</")) if m_data else {}
    web_drugs = {d["drug"]: d for d in web_data.get("drugs", [])}
    web_supps = {s["name"]: s for s in web_data.get("supps", [])}
    web_v6 = web_data.get("v6", {})
    dmf_d = next((v for k, v in web_drugs.items() if "dimethyl fumarate" in k.lower()), {})
    drf_d = next((v for k, v in web_drugs.items() if "diroximel fumarate" in k.lower()), {})
    aml_d = next((v for k, v in web_drugs.items() if "amlexanox" in k.lower()), {})
    ptx_d = next((v for k, v in web_drugs.items() if "pentoxifylline" in k.lower()), {})
    oaa_s = next((v for k, v in web_supps.items() if "oxaloacetate" in k.lower()), {})
    cre_s = next((v for k, v in web_supps.items() if "creatine" in k.lower()), {})
    qct_s = next((v for k, v in web_supps.items() if "quercetin" in k.lower()), {})
    coq_s = next((v for k, v in web_supps.items() if "coenzyme q10" in k.lower()), {})
    pdf_hrefs = re.findall(r'href="([^"]+\.pdf)"', html_txt)
    all_pdfs_exist = len(pdf_hrefs) == 12 and all((REPO_ROOT / "docs" / h).exists() for h in pdf_hrefs)
    web_v6_txt = json.dumps(web_v6)
    synergy_web = [r for r in web_v6.get("crispr", []) if str(r.get("mod", "")).startswith("Dual")]
    dmf_admet = next((r for r in web_v6.get("admet", []) if r.get("drug") == "Dimethyl fumarate"), {})
    check(
        not has_cdn
        and all_pdfs_exist
        and "10.5281/zenodo.25124129" in html_txt
        and "ivabradine" in html_txt.lower()
        and "fexofenadine" in html_txt.lower()
        and "Nerandomilast" in html_txt
        and "deepmind.google.com/science/alphagenome/atlas" in html_txt
        and "NCT04542161" in html_txt
        and len(web_v6.get("cyto", [])) == 54
        and len(web_v6.get("crispr", [])) == 48
        and len(web_v6.get("boltz", [])) == 30
        and len(web_v6.get("admet", [])) == 31
        and len(synergy_web) == 12
        and all(r.get("fdr") is None for r in synergy_web)
        and "dmf" in str(dmf_admet.get("alias", "")).lower()
        and "`.cif`" not in html_txt
        and "`results/v6/`" not in html_txt
        and not re.search(r"chembl\d+", web_v6_txt, re.I),
        "Part B: docs/index.html is self-contained (zero CDN trackers, zero ChEMBL IDs in v6 payload, zero raw backticks, honest Synergy fdr=null, DMF alias) with all 12 local PDF links, Zenodo DOI & v6 Tab 5 payload (54/48/30/31) verified",
        failures,
    )
    check(
        dmf_d.get("boxed") is False
        and dmf_d.get("approved") is True
        and dmf_d.get("zero_trials") is True
        and drf_d.get("boxed") is False
        and aml_d.get("approved") is False
        and ptx_d.get("mecfs_n") == 0
        and web_drugs.get("Abrocitinib", {}).get("faers") == "3948"
        and web_drugs.get("Daratumumab", {}).get("faers") == "43812",
        "Part B: docs/index.html drug payload accurate (DMF/DRF boxed=False, Amlexanox approved=False, PTX mecfs_n=0, Abrocitinib=3948, Daratumumab=43812)",
        failures,
    )
    check(
        all(v == "ok" for v in oaa_s.get("flags", {}).values())
        and all(v == "ok" for v in cre_s.get("flags", {}).values())
        and qct_s.get("flags", {}).get("ivabradine") == "danger"
        and qct_s.get("flags", {}).get("fexofenadine") == "danger"
        and coq_s.get("flags", {}).get("anticoag") == "danger"
        and coq_s.get("flags", {}).get("pots") == "caution",
        "Part B: docs/index.html supplement co-med flags accurate (Oxaloacetate & Creatine clean; Quercetin & CoQ10 hazards verified)",
        failures,
    )

    de_plain = (REPO_ROOT / "docs/plain-language/MECFS_Forschung_Einfach_Erklaert_DE.md").read_text(encoding="utf-8")
    en_plain = (REPO_ROOT / "docs/plain-language/MECFS_Research_Plain_Language_Guide_EN.md").read_text(encoding="utf-8")
    check(
        "Thiamin" in de_plain
        and "Thiamine" in en_plain
        and "Nerandomilast" in de_plain
        and "Nerandomilast" in en_plain
        and "deepmind.google.com/science/alphagenome/atlas" in de_plain
        and "deepmind.google.com/science/alphagenome/atlas" in en_plain
        and "479.234" in de_plain
        and "479,234" in en_plain
        and "CSF2" in de_plain
        and "CSF2" in en_plain
        and "10.5281/zenodo.25124129" in de_plain
        and "10.5281/zenodo.25124129" in en_plain,
        "Part B: Updated v6.0 DE & EN Plain-Language Guides include Nerandomilast, Thiamine/Thiamin, Atlas links, 479k GSE214283, CSF2 & Zenodo DOI",
        failures,
    )

    # ------------------------------------------------------------------
    # 12. Deep Security, Privacy, RFC1918 IP & SSH Hygiene Checks (ALL Tracked Files + PDFs)
    # ------------------------------------------------------------------
    ignored_env_dirs = {".git", ".venv", "venv", ".ruff_cache", "__pycache__"}
    env_files = [
        p for p in REPO_ROOT.rglob("*.env*") if not ignored_env_dirs.intersection(p.relative_to(REPO_ROOT).parts)
    ]
    check(len(env_files) == 0, f"Security: Zero .env files in repository (found {env_files})", failures)

    def _tok(sep: str, *parts: str) -> str:
        return sep.join(parts)

    _u = _tok("", "us", "ers")
    _h = _tok("", "ho", "me")
    _oct = r"(?:25[0-5]|2[0-4]\d|1?\d{1,2})"
    forbidden_path_rxs = (
        ("local_research_dir", re.compile(r"[a-z]:[/\\]{1,2}" + _tok("", "for", "schung"), re.IGNORECASE)),
        ("win_users_path", re.compile(r"[a-z]:[/\\]{1,2}" + _u + r"[/\\]", re.IGNORECASE)),
        ("users_path", re.compile(r"(?<![a-z0-9._-])" + _u + r"[/\\]{1,2}[a-z0-9_.-]+", re.IGNORECASE)),
        ("unix_home_path", re.compile(r"(?<![a-z0-9.-])/" + _h + r"/[a-z0-9_.-]+", re.IGNORECASE)),
        ("agent_dotdir", re.compile(r"\." + _tok("", "gem", "ini"), re.IGNORECASE)),
        ("win_python_abs", re.compile(r"[a-z]:[/\\]{1,2}" + _tok("", "py", "thon") + r"\d", re.IGNORECASE)),
        ("file_uri", re.compile(r"file:///(?:[a-z]:|" + _u + r"/|" + _h + r"/)", re.IGNORECASE)),
        (
            "rfc1918_private_ip",
            re.compile(
                r"(?<![0-9.])(?:10\."
                + _oct
                + r"\."
                + _oct
                + r"\."
                + _oct
                + r"|172\.(?:1[6-9]|2\d|3[01])\."
                + _oct
                + r"\."
                + _oct
                + r"|192\.168\."
                + _oct
                + r"\."
                + _oct
                + r")(?![0-9.])"
            ),
        ),
    )
    forbidden_secret_rxs = (
        ("google_api_key", re.compile(_tok("", "AI", "za"))),
        ("alphagenome_key_assign", re.compile(_tok("", "ALPHAGENOME_", "API_KEY") + r"\s*=")),
        ("github_token", re.compile(_tok("", r"\b(?:gh[pousr]", r"_|github_", r"pat_)"))),
        ("pem_private_key", re.compile(_tok(" ", "BEGIN", "[A-Z ]*PRIVATE", "KEY"))),
        (
            "ssh_credential",
            re.compile(
                r"\b(?:"
                + _tok("", "ssh", "pass")
                + r"|"
                + _tok("@", "ro" + "ot", "")
                + r"|"
                + _tok("@", "ubu" + "ntu", "")
                + r"|"
                + _tok("@", "ec2-" + "user", "")
                + r"|"
                + _tok(" ", "ssh", r"-i\s+")
                + r")",
                re.IGNORECASE,
            ),
        ),
        ("hardcoded_password", re.compile(r"\b(?:password|passwd)\s*[:=]\s*['\"][^'\"]+['\"]", re.IGNORECASE)),
    )
    forbidden_drafts = (
        _tok("_", "Charite", "DoorOpener"),
        _tok("_", "Charite", "CoverLetter"),
        _tok("-", "Charite", "Fassung"),
        _tok("_", "Charite", "MECFS"),
    )
    forbidden_license_wording = _tok("", "Gemein", "frei")

    def _scan_text(txt: str, *, check_license_wording: bool = False) -> list[str]:
        hits = [name for name, rx in forbidden_path_rxs if rx.search(txt)]
        hits += [name for name, rx in forbidden_secret_rxs if rx.search(txt)]
        hits += [tok for tok in forbidden_drafts if tok in txt]
        if check_license_wording and forbidden_license_wording in txt:
            hits.append(forbidden_license_wording)
        return hits

    # Scan ALL text, markdown, HTML, JSON, YAML, CIF, CSV, license, metadata, and Python files
    all_text_files = sorted(
        list((REPO_ROOT / "docs").rglob("*.md"))
        + list((REPO_ROOT / "docs").rglob("*.html"))
        + list((REPO_ROOT / "licenses").glob("*.txt"))
        + list((REPO_ROOT / "results").rglob("*.csv"))
        + list((REPO_ROOT / "results").rglob("*.txt"))
        + list((REPO_ROOT / "cofolding").rglob("*.json"))
        + list((REPO_ROOT / "cofolding").rglob("*.yaml"))
        + list((REPO_ROOT / "cofolding").rglob("*.md"))
        + list((REPO_ROOT / "cofolding").rglob("*.cif"))
        + [
            REPO_ROOT / "README.md",
            REPO_ROOT / "CONTRIBUTING.md",
            REPO_ROOT / "LICENSE",
            REPO_ROOT / "CITATION.cff",
            REPO_ROOT / ".zenodo.json",
            REPO_ROOT / "requirements.txt",
            REPO_ROOT / ".gitignore",
        ]
    )
    bad_text: list[str] = []
    for fp in all_text_files:
        hits = _scan_text(fp.read_text(encoding="utf-8"), check_license_wording=True)
        if hits:
            bad_text.append(f"{fp.relative_to(REPO_ROOT)}:{hits}")
    check(
        not bad_text,
        f"Security/Hygiene: Zero private paths/RFC1918 IPs/SSH secrets/drafts across {len(all_text_files)} docs/HTML/CSV/JSON/YAML/CIF/license files"
        + (f" (found: {bad_text})" if bad_text else ""),
        failures,
    )

    # Scan ALL 31 Python scripts in scripts/
    all_scripts = sorted((REPO_ROOT / "scripts").glob("*.py"))
    check(len(all_scripts) == 31, f"Hygiene: All 31 scripts in scripts/ discovered (got {len(all_scripts)})", failures)
    bad_scripts: list[str] = []
    for sc in all_scripts:
        hits = _scan_text(sc.read_text(encoding="utf-8"), check_license_wording=True)
        if sc.stat().st_size == 0 or hits:
            bad_scripts.append(f"{sc.name}:{hits}")
    check(
        not bad_scripts,
        f"Security/Hygiene/Portability: All {len(all_scripts)} Python scripts clean (zero private paths/RFC1918 IPs/SSH creds)"
        + (f" (found: {bad_scripts})" if bad_scripts else ""),
        failures,
    )

    # Scan extracted text streams of ALL 12 tracked PDFs in docs/
    all_pdfs = sorted((REPO_ROOT / "docs").rglob("*.pdf"))
    try:
        import pymupdf

        bad_pdfs: list[str] = []
        for pdf_p in all_pdfs:
            doc = pymupdf.open(str(pdf_p))
            txt_parts = [page.get_text("text") for page in doc]
            for page in doc:
                for lnk in page.get_links():
                    uri = lnk.get("uri")
                    if uri:
                        txt_parts.append(str(uri))
            meta = doc.metadata or {}
            txt_parts.extend(str(v) for v in meta.values() if v)
            doc.close()
            hits = _scan_text("\n".join(txt_parts), check_license_wording=True)
            if hits:
                bad_pdfs.append(f"{pdf_p.relative_to(REPO_ROOT)}:{hits}")
        check(
            len(all_pdfs) == 12 and not bad_pdfs,
            f"Security/Hygiene: All {len(all_pdfs)} PDF text streams, URI link annotations & metadata clean of private paths/RFC1918 IPs/secrets"
            + (f" (found: {bad_pdfs})" if bad_pdfs else ""),
            failures,
        )
    except ImportError:
        check(len(all_pdfs) == 12, f"PDF count == 12 (got {len(all_pdfs)}; pymupdf unavailable for text scan)", failures)

    print(f"\n=== Summary: {len(failures)} failure(s) ===")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
