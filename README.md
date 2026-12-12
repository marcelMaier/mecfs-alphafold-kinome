# `mecfs-alphafold-kinome` — Statistically Audited Preclinical Ser/Thr Kinome & Drug-Repurposing Analysis for ME/CFS (v3)

> **Important Research Disclaimer:** This repository contains a **preclinical, computational, and statistically audited hypothesis-generation study** for academic ME/CFS and post-infectious illness research. It is **not** medical advice or a clinical treatment recommendation. All drugs discussed—including EMA/FDA-approved medicines—are **unapproved for ME/CFS** and require *ex vivo* validation and regulated clinical trials prior to any clinical use.

---

## Overview

We applied **AlphaFold Kinome (AFK)**—3D structure-based Ser/Thr kinase–substrate prediction—across **56 AFK-scored human ME/CFS core proteins** spanning **8 mechanistic disease pillars** (1,438 scored phosphosites), controlled against both an unfiltered human phosphoprotein background (`CTRL127`, `n = 127`) and an **exact 2:1 compartment-, kinase-, and sequence-length-matched human control panel (`CTRL_Matched`, `n = 112`, 2,587 scored sites)** using **5,000× protein-cluster permutations + Benjamini-Hochberg FDR**.

Mechanistic triangulation integrates:
- **Non-circular proteome-wide reverse-scan Reactome enrichment** (`GRK5` `FDR = 2.00e-15`; `CSNK1D` `FDR = 6.36e-5`)
- **STRING v12 (`TaxID 9606`)** physical/functional interaction network (65 mapped nodes, 343 edges `≥ 0.400`, 152 high-confidence `≥ 0.700`)
- **AlphaFold DB v6 per-residue `pLDDT`** structural accessibility coordinates across 34 prioritized phosphosites
- **Five published human ME/CFS omics datasets** (Chacko et al. 2016 NK kinome `PMC5003121`, Sweetman 2020 PBMC SWATH-MS, Germain 2025 & Glass/Giloteaux 2025 PEM proteomics, and 2026 serum phosphoproteomics `PMC13173925`)
- **Live OpenFDA FAERS/label, unbound PK (`Cmax_u` vs. `IC50`/`Kd`), and ME/CFS co-medication DDI auditing** (ivabradine, β-blockers, LDN, pyridostigmine, fludrocortisone, midodrine) plus **ClinicalTrials.gov** gap verification (including preliminary negative results of the completed RECLAIM Long COVID RCT `NCT05513560`, `N = 460`).

---

## Key Verified Findings

1. **Statistical Honesty:** **Zero individual kinases survive kinome-wide `BH-FDR < 0.05`** after removing paralog double-counting and within-protein pseudoreplication. Against `CTRL_Matched`, exactly **three collapsed kinase families** remain nominally enriched (`p_clust < 0.05`): **`CAMKL`** (`p = 0.0042`, protective `PRKAA1`/AMPKα1 — preserve!), **`GRK`** (`p = 0.0120`, `ADRBK1`/`ADRBK2`/`GRK5`, with **`BDKRB2 T372`** ranking `#1` proteome-wide for `GRK5` alongside `ADRB2`/`AGTR1`/`EDNRA` and novel `WASF3 S230`), and **`CK1`** (`p = 0.0306`, `CSNK1D` across 7/8 pillars including `PER2`, `NFE2L2`/NRF2 `S344/S347`, `CD22`, `ATG13`, `SQSTM1`, and `STOML2 S332`). Promiscuous background kinases (`ATM`, `ATR`, `PLK1`, `STK3/4`, global `CSNK2A1`) are cleanly rejected.
2. **DDI- & PK-Gated Repurposing Leads (`0` Registered ME/CFS Trials):**
   - **#1 Immediate EU/US IIT Feasibility:** **Dimethyl fumarate** / **Diroximel fumarate** (NRF2 activation + GAPDH modulation; zero CYP/P-gp DDIs with standard ME/CFS/POTS co-medications, negative thorough-QT).
   - **#2 Dual-Axis Candidate (Strictly Gated by *Ex Vivo* Assay B):** **Fostamatinib (`R406`)** — clinical unbound `Cmax_u ≈ 20–30 nM` engages both **`SYK` (`Kd 19–30 nM`)** and **`TBK1` (`Kd ≈ 22 nM`)**, gated against paradoxical TAK1 activation.
   - **#3–#6 Stratified / Preclinical Probes:** **Amlexanox** (`TBK1/IKKε` + `PDE4B` + sub-IC50 `GRK5`), **Ruboxistaurin** (`PKCβ → eNOS T495`), **`PF-05251749`/`PF-670462`** (`CK1δ/ε`), **4-PBA** (ER stress/WASF3), and **Neflamapimod/Losmapimod** (`p38`).
   - **Downgraded / Excluded:** **Pentoxifylline & Ibudilast** (RECLAIM RCT `NCT05513560`), **Paroxetine** (strong CYP2D6/β-blocker hazard), **Trazodone** (QT prolongation w/ ivabradine + syncope), and **`SGC-CK2-2`** (strictly bidirectional preclinical probe for `TRPM3 S1620`).

---

## Key Figures

| Figure 1 — Matched-Control Enrichment Audit | Figure 2 — 8-Pillar Convergence & Chacko 2016 NK Kinome | Figure 3 — Translational DDI & OpenFDA Scorecard |
| :---: | :---: | :---: |
| ![Fig 1](figures/Fig1_Kinase_Enrichment_Audit.png) | ![Fig 2](figures/Fig2_Kinase_x_MECFS_Pillar_Heatmap.png) | ![Fig 3](figures/Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png) |

---

## Repository Structure

```text
mecfs-alphafold-kinome/
├── CITATION.cff                                            # Machine-readable academic citation metadata
├── CONTRIBUTING.md                                         # Scientific standards & collaboration guide
├── requirements.txt                                        # Python dependencies
├── docs/
│   ├── MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.pdf         # Full Technical Whitepaper (English, v3)
│   ├── MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.md
│   ├── MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.pdf   # 4-page English Executive Briefing + Figures
│   ├── MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.md
│   ├── MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf         # Full Technical Whitepaper (German + EN Abstract)
│   ├── MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.md
│   ├── MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.pdf   # 2-page German Executive Summary (neutral)
│   └── MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.md
├── figures/
│   ├── Fig1_Kinase_Enrichment_Audit.png                    # 300 DPI
│   ├── Fig2_Kinase_x_MECFS_Pillar_Heatmap.png              # 300 DPI
│   └── Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png  # 300 DPI
├── results/
│   ├── MECFS_v3_Matched_ClusterPerm_Stats.csv              # 117 kinases, CTRL127 & CTRL_Matched 5,000x perm
│   ├── MECFS_v3_Site_Directionality_pLDDT_Table.csv        # 34 sites, UniProt PTMs & AFDB v6 pLDDT
│   ├── MECFS_v3_Drug_Safety_DDI_Matrix.csv                 # 14 drugs, OpenFDA FAERS & ME/CFS DDIs
│   └── MECFS_v3_STRING_Edges_9606.csv                      # 343 STRING v12 human edges (65 nodes)
├── scripts/
│   ├── 01_profile_and_sample_controls.py
│   ├── ...
│   ├── 11_render_pdfs.py
│   └── verify_results.py                                   # Automated CSV & hygiene integrity verification
└── licenses/                                               # Upstream database license records
```

---

## Licenses & Attribution

- **Analysis scripts (`scripts/`):** MIT License (non-commercial research alignment recommended when redistributing derived AlphaFold outputs).
- **Derived data, figures & reports (`results/`, `figures/`, `docs/`):** **`CC BY-NC 4.0`** (non-commercial research use, honoring upstream **AlphaFold Database / AlphaFold Kinome** terms at https://alphafold.ebi.ac.uk/terms).
- **Upstream Databases Cited:** AlphaFold DB / AlphaFold Kinome (`CC BY-NC 4.0`), UniProtKB (`CC BY 4.0`, https://www.uniprot.org/help/license), EPSD (https://epsd.biocuckoo.cn/), STRING v12 (`CC BY 4.0`, https://string-db.org/cgi/access), Reactome (https://reactome.org/license), Human Protein Atlas (`CC BY-SA 3.0`, https://www.proteinatlas.org/about/licence), OpenFDA (`CC0 1.0`, https://open.fda.gov/license), PubMed (https://pubmed.ncbi.nlm.nih.gov/disclaimer/), Europe PMC (https://europepmc.org/), ClinicalTrials.gov (https://clinicaltrials.gov/).
