# `mecfs-alphafold-kinome` — Multi-Modal Preclinical Root-Cause, Endotype, Drug Design & Supplement Safety Audit for ME/CFS (v4.0)

> **Important Non-Medical & Non-Legal Disclaimer (EN):** This repository is a **strictly non-commercial, independent open-science research project** on Myalgic Encephalomyelitis / Chronic Fatigue Syndrome (ME/CFS). It presents **preclinical computational hypotheses and published trial audits ONLY**—it is **NOT** medical advice, clinical diagnosis, treatment guidance, or legal advice. No investigational drug discussed is approved for ME/CFS. Patients must consult qualified physicians before starting, stopping, or combining any medications or supplements.
>
> **Wichtiger Hinweis (DE):** Dieses Repository ist ein rein **nicht-kommerzielles, privates Open-Science-Forschungsprojekt** zu ME/CFS. Es stellt ausdrücklich **keine medizinische Beratung, Diagnose, Therapieempfehlung oder verbindliche Rechtsberatung** dar. Bitte klären Sie jede Einnahme oder Änderung von Medikamenten und Nahrungsergänzungsmitteln ärztlich ab.

---

## Plain-Language Guides for Patients, Families & Clinicians (Start Here!)

- **Deutsch (leicht verständlich):** [ME/CFS-Forschung einfach erklärt (Markdown)](docs/plain-language/MECFS_Forschung_Einfach_Erklaert_DE.md) · [**PDF herunterladen**](docs/plain-language/MECFS_Forschung_Einfach_Erklaert_DE.pdf)
- **English (plain language):** [ME/CFS Research Explained in Plain Language (Markdown)](docs/plain-language/MECFS_Research_Plain_Language_Guide_EN.md) · [**Download PDF**](docs/plain-language/MECFS_Research_Plain_Language_Guide_EN.pdf)

## Full Technical Monographs (v4.0 & v3.1)

- **v4.0 English Technical Monograph:** [Markdown](docs/MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.md) · [**PDF**](docs/MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.pdf)
- **v4.0 German Technical Monograph:** [Markdown](docs/MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.md) · [**PDF**](docs/MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.pdf)
- **v3.1 Kinome Whitepapers & Executive Summaries:** [EN Whitepaper (PDF)](docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.pdf) · [DE Whitepaper (PDF)](docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf) · [EN Summary (PDF)](docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.pdf) · [DE Summary (PDF)](docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.pdf)

---

## What's New in Release v4.0 (Building on v3.1 Kinome Foundation)

1. **Track A — Strict Legal & License Segregation:** Segregates **ChEMBL (`CC BY-SA 3.0`)** bioactivity tables into [`results/v4_cc_by_sa_chembl/`](results/v4_cc_by_sa_chembl/) (plus [`figures/Fig7_Isoform_Selectivity_Medicinal_Chemistry.png`](figures/Fig7_Isoform_Selectivity_Medicinal_Chemistry.png), with dedicated [`LICENSE_CC_BY_SA_3.0.txt`](results/v4_cc_by_sa_chembl/LICENSE_CC_BY_SA_3.0.txt)) to maintain strict legal compatibility with **AlphaFold DB/Kinome & AlphaGenome (`CC BY-NC 4.0` + AlphaGenome Terms Addendum)**. All 29 upstream database license notices in `licenses/` are clean UTF-8 (0 BOMs), with zero paywalled PDFs/XMLs or API keys committed.
2. **Track B1 — DecodeME GWAS × AlphaGenome (v1 & v2) Multi-Modal Triangulation:** Audits all 10 DecodeME genome-wide significant lead variants with `|raw_score|`-ranked AlphaGenome 1 differential tracks, AlphaGenome 2 CD14+ blood monocytes (`UBERON:0000178_CL:0001054`), UCSC hg38 ENCODE cCREs, Open Targets v4 (including all 4 indels), exact multiallelic gnomAD v4 frequencies, explicit allele polarity, and clickable [AlphaGenome Atlas](https://deepmind.google.com/science/alphagenome/atlas) deep-links:
   - **Tier A (`rs7165327`, `CCPG1`):** De novo left lung (`+0.7851`) and myocardial (`+0.5147`) `DNASE` chromatin opening (72 tracks `|raw|≥0.1`, 0 ENCODE cCREs within ±2.5 kb).
   - **Tier A (`rs58282262`, `SUDS3/TAOK3`, GWAS-2 `OR=1.111`):** 1,010 AlphaGenome 1 tracks `|raw|≥0.1` (`ZNF362 -0.5891`, spleen `POLR2AphosphoS5 +0.4413`, **`TAOK3` `SPLICE_JUNCTIONS +0.2030, q=+0.9969`**), 430 AlphaGenome 2 CD14+ monocyte tracks (`ZFX +0.5530`), and 8 Open Targets QTLs (incl. `TAOK3` single-cell eQTL).
   - **Upgraded Tier B (`rs35306732`, `OLFM4`, GWAS-Inf `OR=1.100`):** 41 AlphaGenome 1 tracks `|raw|≥0.1` led by myeloid/vascular **`MAX` E-box gain** (`K562 +0.3944`, `NB4 +0.3595`, `HUVEC +0.3200`) + AlphaGenome 2 CD14+ monocyte `METHYLATION +0.2155` & `DNASE +0.1464`.
3. **Track B2 — Foldseek Strict Human-Virus 3D Mimicry Audit:** Enforcing strict human-virus taxonomy (excluding `Murid HV-4` & `Cercopithecine HV-5`) proves **0 significant Human EBV (HHV-4) 3D GPCR homologs across all 7 proteins** (EBV autoimmunity operates via linear poly-R peptides, `PMID:41050647`), while **`AGTR1` (234 hits, `+5.21` log10 vs. `CTRL_RHO`; HCMV US28 PDB `4XT1/4XT3/7RKN` & KSHV vGPCR `E=7.2e-13`)** and **`EDNRA` (233 hits, `+2.81` log10)** show genuine 3D viral GPCR structural mimicry (`ADRB2` 75 & `CHRM3` 26 fall below `CTRL_RHO` 210; `WASF3` WHD = 0).
4. **Track C — 7-Endotype Atlas & ClinicalTrials.gov Gap Audit (`N=289`):** Integrates 14 verified PubMed studies (explicitly flagging that EpiSwitch `PMID:41057909` `n=47 vs 61` lacks disease controls) alongside all **289 interventional ME/CFS trials** (mutually exclusive phases summing to 289; 18 truly stopped excluding mislabeled `NCT07573709`; only **25/289 = 8.65%** results posted overall and **`0/38 = 0.0%`** for dietary supplements; active ME/CFS NAC Ph2 `NCT04542161` `N=95`; Long COVID `BC 007` `NCT05911009` and `Rintatolimod` `NCT05592418` **COMPLETED & FAILED** primary endpoints).
5. **Track D — 9-PDB 3D Selectivity Blueprints & Segregated ChEMBL/RDKit Audit:** Maps all 9 co-crystals (`6RCG`, `9SIX`, `4HNI`, `4EUU`, `4IM0`, `4TND`, `8UAP`, `3V5W`, `5UKL`) and identifies alert-free, same-document matched biochemical scaffolds (`CHEMBL4855324` 654× `CSNK1D`, `CHEMBL2069623`/`PF-4800567` 22× `CSNK1E` CNS MPO 5.34, `CHEMBL3915353` 12× `TBK1` CNS MPO 4.10, `CHEMBL3093260` 14× reversible `GRK5`, `CHEMBL4742990` 750× `GRK2` CNS MPO 5.41) while catching 26 Brenk structural alerts (e.g., `Michael_acceptor_1` on `CHEMBL6159900`/`6162554`).
6. **Track E — 16-Supplement Evidence, Bioavailability & DDI Audit:** Covers 16 key ME/CFS supplements including **Sulforaphane** (NRF2/DMF parallel) and **TUDCA** (ER-stress/4-PBA/WASF3 parallel, sobered by ALS Ph3 PHOENIX failure), proving **PreVitaCOV B1/B6/B12 (`p=0.85`)** and **NR (`p=0.59`)** NULL in DB-RCTs, auditing **CoQ10+NADH** duplicate-cohort/within-group & **Vitamin D** unblinded exercise confounders, and flagging critical hazards: **Quercetin + Ivabradine (`CYP3A4`/`P-gp`)**, **chronic Vitamin B6 neuropathy**, and **NAC MCAS histamine flares**.

---

## Key Figures (v4.0 & v3.1, 300 DPI)

| Figure 4 — DecodeME × AlphaGenome (v1 & v2) Tracks | Figure 5 — Foldseek Strict Human-Virus 3D Mimicry |
| :---: | :---: |
| ![Fig 4](figures/Fig4_DecodeME_AlphaGenome_Tracks.png) | ![Fig 5](figures/Fig5_Foldseek_HumanVirus_3D_Mimicry.png) |

| Figure 6 — 7-Endotype Atlas & ClinicalTrials.gov Gaps | Figure 7 — 9-PDB Selectivity & RDKit 2D Scaffolds | Figure 8 — 16-Supplement Evidence vs. DDI Risk |
| :---: | :---: | :---: |
| ![Fig 6](figures/Fig6_MECFS_Endotypes_and_Trial_Gaps.png) | ![Fig 7](figures/Fig7_Isoform_Selectivity_Medicinal_Chemistry.png) | ![Fig 8](figures/Fig8_Supplements_Evidence_vs_Risk_Matrix.png) |

*(v3.1 Kinome Foundation Figures: [Fig 1](figures/Fig1_Kinase_Enrichment_Audit.png) · [Fig 2](figures/Fig2_Kinase_x_MECFS_Pillar_Heatmap.png) · [Fig 3](figures/Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png))*

---

## Automated Integrity Verification

Run the zero-dependency automated verification suite covering BOTH v3 and v4 invariants, license segregation, UTF-8 BOM checks, and security/path hygiene:

```bash
python scripts/verify_results.py
```

---

## Multi-License Structure & Mandatory Citations

- **Original scripts (`scripts/`):** **MIT License**.
- **Derived v3 & v4 tables, figures & reports (`results/`, `results/v4/`, `figures/Fig1..Fig6,Fig8`, `docs/`):** **`CC BY-NC 4.0` + AlphaGenome Terms of Service Addendum** (non-commercial research ONLY; no ML training/distillation on AlphaGenome outputs; no clinical/medical advice; no bulk Atlas dumps — see [`LICENSE`](LICENSE)).
- **Segregated ChEMBL cheminformatics table & Figure 7 (`results/v4_cc_by_sa_chembl/`, `figures/Fig7_Isoform_Selectivity_Medicinal_Chemistry.png`):** **`CC BY-SA 3.0`** ([`LICENSE_CC_BY_SA_3.0.txt`](results/v4_cc_by_sa_chembl/LICENSE_CC_BY_SA_3.0.txt)), strictly isolated from `CC BY-NC 4.0` AlphaFold/AlphaGenome files.
- **Mandatory Upstream Citations:**
  - **AlphaGenome 1:** Avsec Ž. et al. (2026), *Nature*, `doi:10.1038/s41586-025-10014-0`
  - **AlphaGenome Atlas:** Cheng J. et al. (2026), *medRxiv*, `doi:10.64898/2026.09.16.26363192`
  - **AlphaGenome 2:** Gayoso A. et al. (2026), *bioRxiv*, `doi:10.64898/2026.11.11.765857`
  - **GENCODE v46:** © 2024 EMBL-EBI (`https://www.gencodegenes.org/`)
  - **DecodeME GWAS:** Bretherick A.D. / Ponting C.P. et al. (2025), *medRxiv*, `doi:10.1101/2025.08.06.25333109` (`CC BY 4.0`)
  - **AlphaFold DB / Kinome** (`CC BY-NC 4.0`), **ChEMBL** (`CC BY-SA 3.0`), **RDKit** (BSD-3), **Foldseek/BFVD/PDB**, **Open Targets**, **GTEx**, **UCSC/ENCODE**, **gnomAD**, **STRING v12**, **Reactome**, **OpenFDA**, **ClinicalTrials.gov**, **PubMed/PubChem** (all 29 upstream notices in [`licenses/`](licenses/)).
