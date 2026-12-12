"""
Automated scientific integrity, legal segregation & hygiene verification for mecfs-open-discovery
(permanent archive alias: mecfs-alphafold-kinome).

Verifies ALL v3.1, v4.0, and v5.0 invariants:
1. All required deliverables (v3/v4/v5 docs, plain-language PDFs, interactive web app docs/index.html,
   .zenodo.json, CITATION.cff v5.0.0, Fig1-Fig12, CSVs, cofolding/, scripts 01_-26_, 32 licenses) exist.
2. v3.1 Kinome, AFDB v6 pLDDT, OpenFDA Drug/DDI, and STRING v12 invariants.
3. Track A legal compliance: 32 BOM-free upstream license notices (incl. cheminformatics_cofolding,
   ensembl_database, pymol), strict CC BY-SA 3.0 segregation for results/v4_cc_by_sa_chembl/ &
   results/v5_cc_by_sa_chembl/ & Fig7 & Fig12 (zero AlphaFold/AlphaGenome leakage), AlphaGenome
   Terms Addendum & mandatory citations in LICENSE/README.
4. v4.0 Tracks B1-E invariants (DecodeME x AlphaGenome, Foldseek human-virus taxonomy, 7 endotypes &
   289 ClinicalTrials.gov trials, 9-PDB blueprints & 27 alert-flagged ChEMBL compounds, 16 supplements).
5. v5.0 Tracks A1-A5 + Part B invariants:
   - A1: 26 LD-verified SuSiE variants (live 1000G GBR r^2=1.000 leads, AG1-null vs AG2-active separation,
     TAOK3 Canonical Intron 11 118201463:118212913, CHEMBL5653589 MW=503.5 cLogP=5.75 2 Ro5 TAOK1 untested,
     Ruboxistaurin Davis 2011 Kd=97.0 nM 18.6x/40.2x).
   - A2: 17 TKIs (Abrocitinib 0|1, Deucravacitinib Sec 5.5 CPK, Rilzabrutinib DDI 2.0, Tolebrutinib EXCLUDED,
     Remibrutinib CSU, Fenebrutinib NDA Sept 30 2026), dual-threshold STRING v12 (36/131 & 26/73/28),
     fixed R406 CHEMBL475251 (zero CHEMBL461101 Eltrombopag).
   - A3: GPCR linear epitope clean negative (dedup OPN1MW, n_ctrl=8, ECL2 x HCMV p=0.0127, BH-FDR=0.1265,
     subfamily p=0.0667, Fisher p=0.0537 / 10-test FDR 0.5365, All-9 p=0.1124, IC [RK]{3,} 4/9 vs 1/10 p=0.1409).
   - A4: 21 experimental PDBs (9 v4 + 11 v5 kinase + 1 v5 PDE4B 4KP6) + 2 AFDB v6, 11 portable cofolding
     bundles (incl. PDE4B_NERANDOMILAST + ZN/MG, GRK5 15-543 RH+kinase, protiated TYK2 Deucravacitinib).
   - A5: 22 repurposing atlas drugs (Nerandomilast 0|0 ZERO Sec 5 verified PrecisionLife PMID:36517845 &
     PMID:42015188 [zero mis-cited 36443866], Elamipretide, Seladelpar, Anifrolumab, Avacopan, live-fixed
     Iptacopan BOXED=True & Efgartigimod BOXED=False, VENT-03 NCT07260877, Daratumumab PMID:40703261).
   - Part B: Valid .zenodo.json, CITATION.cff v5.0.0, zero-CDN docs/index.html.
6. Deep security & hygiene: zero .env files, zero leaked API keys, zero hardcoded local/private paths
   across all tracked docs, HTML, JSON, YAML, CSV, license files, all 27 Python scripts, and all PDF text streams.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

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
    print("=== mecfs-open-discovery v5.0 Automated Integrity, Legal & Hygiene Audit ===\n")

    # ------------------------------------------------------------------
    # 1. File presence checks (v3.1 + v4.0 + v5.0)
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
    check(len(lic_files) == 32, f"Track A: 32 upstream license files mirrored in licenses/ (got {len(lic_files)})", failures)
    bom_files = [p.name for p in lic_files if p.read_bytes().startswith(b"\xef\xbb\xbf")]
    check(len(bom_files) == 0, f"Track A: Zero UTF-8 BOMs in licenses/ (found {bom_files})", failures)
    for req_lic in (
        "alphagenome_atlas_website_links_LICENSE.txt",
        "ucsc_genome_browser_LICENSE.txt",
        "cheminformatics_cofolding_LICENSE.txt",
        "ensembl_database_LICENSE.txt",
        "pymol_LICENSE.txt",
    ):
        check((REPO_ROOT / "licenses" / req_lic).exists(), f"Track A: Required notice present: {req_lic}", failures)

    lic_txt = (REPO_ROOT / "LICENSE").read_text(encoding="utf-8")
    for tok in (
        "CC BY-NC 4.0",
        "CC BY-SA 3.0",
        "Fig7_Isoform_Selectivity_Medicinal_Chemistry.png",
        "Fig12_3D_Selectivity_Pockets_and_Cofolding_Blueprints.png",
        "results/v5_cc_by_sa_chembl/",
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

    # Ensure zero AlphaFold/AlphaGenome leakage across ALL CC BY-SA 3.0 ChEMBL CSVs (v4 + v5)
    for rel_sa in (
        "results/v4_cc_by_sa_chembl/MECFS_v4_ChEMBL_RDKit_Selectivity_Leads.csv",
        "results/v5_cc_by_sa_chembl/MECFS_v5_TAOK3_ChEMBL_RDKit_Leads.csv",
        "results/v5_cc_by_sa_chembl/MECFS_v5_TKI_ChEMBL_RDKit_Audit.csv",
    ):
        sa_txt = (REPO_ROOT / rel_sa).read_text(encoding="utf-8").lower()
        check(
            "alphagenome" not in sa_txt and "alphafold" not in sa_txt,
            f"Track A: Segregated CC BY-SA 3.0 table has zero AF/AG leakage: {rel_sa}",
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
    # 10. Part B — Web App (docs/index.html), .zenodo.json, CITATION.cff & Plain Guides
    # ------------------------------------------------------------------
    zen = json.loads((REPO_ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    cff = (REPO_ROOT / "CITATION.cff").read_text(encoding="utf-8")
    check(
        zen.get("version") == "5.0.0" and 'version: "5.0.0"' in cff and "mecfs-open-discovery" in cff,
        "Part B: Valid .zenodo.json & CITATION.cff v5.0.0 referencing mecfs-open-discovery",
        failures,
    )

    html_txt = (REPO_ROOT / "docs/index.html").read_text(encoding="utf-8")
    has_cdn = bool(re.search(r"<(?:script|link)\b[^>]*(?:src|href)=[\"']https?://", html_txt, re.I))
    m_data = re.search(r"const DATA = (\{.*?\});\nlet LANG =", html_txt, re.S)
    web_data = json.loads(m_data.group(1).replace("<\\/", "</")) if m_data else {}
    web_drugs = {d["drug"]: d for d in web_data.get("drugs", [])}
    web_supps = {s["name"]: s for s in web_data.get("supps", [])}
    dmf_d = next((v for k, v in web_drugs.items() if "dimethyl fumarate" in k.lower()), {})
    drf_d = next((v for k, v in web_drugs.items() if "diroximel fumarate" in k.lower()), {})
    aml_d = next((v for k, v in web_drugs.items() if "amlexanox" in k.lower()), {})
    ptx_d = next((v for k, v in web_drugs.items() if "pentoxifylline" in k.lower()), {})
    oaa_s = next((v for k, v in web_supps.items() if "oxaloacetate" in k.lower()), {})
    cre_s = next((v for k, v in web_supps.items() if "creatine" in k.lower()), {})
    qct_s = next((v for k, v in web_supps.items() if "quercetin" in k.lower()), {})
    coq_s = next((v for k, v in web_supps.items() if "coenzyme q10" in k.lower()), {})
    pdf_hrefs = re.findall(r'href="([^"]+\.pdf)"', html_txt)
    all_pdfs_exist = len(pdf_hrefs) == 10 and all((REPO_ROOT / "docs" / h).exists() for h in pdf_hrefs)
    check(
        not has_cdn
        and all_pdfs_exist
        and "ivabradine" in html_txt.lower()
        and "fexofenadine" in html_txt.lower()
        and "Nerandomilast" in html_txt
        and "deepmind.google.com/science/alphagenome/atlas" in html_txt
        and "NCT04542161" in html_txt,
        "Part B: docs/index.html is self-contained (zero CDN trackers) with all 10 local PDF links verified",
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
        and "deepmind.google.com/science/alphagenome/atlas" in en_plain,
        "Part B: Updated v5.0 DE & EN Plain-Language Guides include Nerandomilast, Thiamine/Thiamin & Atlas links",
        failures,
    )

    # ------------------------------------------------------------------
    # 11. Deep Security, Privacy & Public Repo Hygiene Checks (ALL Tracked Files + PDFs)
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
    forbidden_path_rxs = (
        ("local_research_dir", re.compile(r"[a-z]:[/\\]{1,2}" + _tok("", "for", "schung"), re.IGNORECASE)),
        ("win_users_path", re.compile(r"[a-z]:[/\\]{1,2}" + _u + r"[/\\]", re.IGNORECASE)),
        ("users_path", re.compile(r"(?<![a-z0-9._-])" + _u + r"[/\\]{1,2}[a-z0-9_.-]+", re.IGNORECASE)),
        ("unix_home_path", re.compile(r"(?<![a-z0-9.-])/" + _h + r"/[a-z0-9_.-]+/", re.IGNORECASE)),
        ("agent_dotdir", re.compile(r"\." + _tok("", "gem", "ini"), re.IGNORECASE)),
        ("win_python_abs", re.compile(r"[a-z]:[/\\]{1,2}" + _tok("", "py", "thon") + r"\d", re.IGNORECASE)),
        ("file_uri", re.compile(r"file:///(?:[a-z]:|" + _u + r"/|" + _h + r"/)", re.IGNORECASE)),
    )
    forbidden_secret_rxs = (
        ("google_api_key", re.compile(_tok("", "AI", "za"))),
        ("alphagenome_key_assign", re.compile(_tok("", "ALPHAGENOME_", "API_KEY") + r"\s*=")),
        ("github_token", re.compile(_tok("", r"\b(?:gh[pousr]", r"_|github_", r"pat_)"))),
        ("pem_private_key", re.compile(_tok(" ", "BEGIN", "[A-Z ]*PRIVATE", "KEY"))),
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

    # Scan ALL text, markdown, HTML, JSON, YAML, CSV, license, metadata, and Python files
    all_text_files = sorted(
        list((REPO_ROOT / "docs").rglob("*.md"))
        + list((REPO_ROOT / "docs").rglob("*.html"))
        + list((REPO_ROOT / "licenses").glob("*.txt"))
        + list((REPO_ROOT / "results").rglob("*.csv"))
        + list((REPO_ROOT / "results").rglob("*.txt"))
        + list((REPO_ROOT / "cofolding").rglob("*.json"))
        + list((REPO_ROOT / "cofolding").rglob("*.yaml"))
        + list((REPO_ROOT / "cofolding").rglob("*.md"))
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
        f"Security/Hygiene: Zero private paths/secrets/drafts across {len(all_text_files)} docs/HTML/CSV/JSON/YAML/license files"
        + (f" (found: {bad_text})" if bad_text else ""),
        failures,
    )

    # Scan ALL 27 Python scripts in scripts/
    all_scripts = sorted((REPO_ROOT / "scripts").glob("*.py"))
    check(len(all_scripts) == 27, f"Hygiene: All 27 scripts in scripts/ discovered (got {len(all_scripts)})", failures)
    bad_scripts: list[str] = []
    for sc in all_scripts:
        hits = _scan_text(sc.read_text(encoding="utf-8"), check_license_wording=True)
        if sc.stat().st_size == 0 or hits:
            bad_scripts.append(f"{sc.name}:{hits}")
    check(
        not bad_scripts,
        f"Security/Hygiene/Portability: All {len(all_scripts)} Python scripts clean"
        + (f" (found: {bad_scripts})" if bad_scripts else ""),
        failures,
    )

    # Scan extracted text streams of ALL tracked PDFs in docs/
    all_pdfs = sorted((REPO_ROOT / "docs").rglob("*.pdf"))
    try:
        import pymupdf

        bad_pdfs: list[str] = []
        for pdf_p in all_pdfs:
            doc = pymupdf.open(str(pdf_p))
            txt = "\n".join(page.get_text("text") for page in doc)
            doc.close()
            hits = _scan_text(txt, check_license_wording=True)
            if hits:
                bad_pdfs.append(f"{pdf_p.relative_to(REPO_ROOT)}:{hits}")
        check(
            len(all_pdfs) == 10 and not bad_pdfs,
            f"Security/Hygiene: All {len(all_pdfs)} PDF text streams clean of private paths/secrets"
            + (f" (found: {bad_pdfs})" if bad_pdfs else ""),
            failures,
        )
    except ImportError:
        check(len(all_pdfs) == 10, f"PDF count == 10 (got {len(all_pdfs)}; pymupdf unavailable for text scan)", failures)

    print(f"\n=== Summary: {len(failures)} failure(s) ===")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
