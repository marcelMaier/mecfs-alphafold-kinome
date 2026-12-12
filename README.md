# `mecfs-open-discovery` (v6.0) — GPU Foundation Models (`GSE214283` × `CellGemma` × `Boltz-2` × `ADMET-AI`), AlphaGenome Fine-Mapping, Kinome, Endotypes & 0-Trial Drug Repurposing Platform for ME/CFS

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo_DOI-10.5281%2Fzenodo.25124129-0b4f6c)](https://doi.org/10.5281/zenodo.25124129)

*(Permanent archive & legacy URL alias: [`marcelMaier/mecfs-alphafold-kinome`](https://github.com/marcelMaier/mecfs-alphafold-kinome) — all v3, v4, v5, and v6 links remain permanently preserved!)*

> **Important Non-Medical & Non-Legal Disclaimer (EN):** This repository is a **strictly non-commercial, independent open-science research project** on Myalgic Encephalomyelitis / Chronic Fatigue Syndrome (ME/CFS). It presents **preclinical computational hypotheses, public scRNA-seq re-analyses, and trial audits ONLY**—it is **NOT** medical advice, clinical diagnosis, treatment guidance, or legal advice. No investigational drug discussed is approved for ME/CFS. Patients must consult qualified physicians before starting, stopping, or combining any medications or supplements.
>
> **Wichtiger Hinweis (DE):** Dieses Repository ist ein rein **nicht-kommerzielles, privates Open-Science-Forschungsprojekt** zu ME/CFS. Es stellt ausdrücklich **keine medizinische Beratung, Diagnose, Therapieempfehlung oder verbindliche Rechtsberatung** dar. Bitte klären Sie jede Einnahme oder Änderung von Medikamenten und Nahrungsergänzungsmitteln ärztlich ab.

---

## Interactive Bilingual Web Explorer (v6.0 DE / EN — Zero Trackers / Zero CDNs)

- **Open Interactive App (`docs/index.html`):** Interactive **16-Supplement & Co-Medication DDI Filter** (Ivabradine, Beta-blockers, Anticoagulants/Warfarin, MCAS/Histamine, POTS, Fexofenadine), **Unified v3–v6 Drug Repurposing Atlas**, **7-Endotype & 289-Trial Explorer**, **36 Clickable AlphaGenome Atlas Links**, **NEW Tab 5: v6 GPU Foundation Models (`GSE214283` + `CellGemma` Cytokines/CRISPR/Synergy + `Boltz-2` 3D/TAOK3 + `ADMET-AI` Safety Matrix)**, **One-Click 12-PDF Hub**, and **Zenodo DOI `10.5281/zenodo.25124129` / BibTeX Export** → [`docs/index.html`](docs/index.html) *(GitHub Pages live from `main` → `/docs`)*.

## Plain-Language Guides for Patients, Families & Clinicians (Updated to v6.0!)

- **Deutsch (leicht verständlich, v6.0):** [ME/CFS-Forschung einfach erklärt (Markdown)](docs/plain-language/MECFS_Forschung_Einfach_Erklaert_DE.md) · [**PDF herunterladen**](docs/plain-language/MECFS_Forschung_Einfach_Erklaert_DE.pdf)
- **English (plain language, v6.0):** [ME/CFS Research Explained in Plain Language (Markdown)](docs/plain-language/MECFS_Research_Plain_Language_Guide_EN.md) · [**Download PDF**](docs/plain-language/MECFS_Research_Plain_Language_Guide_EN.pdf)

## Full Technical Monographs (v6.0, v5.0, v4.0 & v3.1 — 12 Publication PDFs)

- **NEW v6.0 GPU Foundation Models Monograph (EN):** [Markdown](docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_EN.md) · [**PDF**](docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_EN.pdf)
- **NEU v6.0 GPU-Foundation-Model-Monografie (DE):** [Markdown](docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_DE.md) · [**PDF**](docs/MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_DE.pdf)
- **v5.0 Expanded Discovery Monographs:** [EN (PDF)](docs/MECFS_v5_Expanded_Discovery_TAOK3_TyrosineKinome_Repurposing_EN.pdf) · [DE (PDF)](docs/MECFS_v5_Erweiterte_Forschung_TAOK3_Tyrosinkinom_Repurposing_DE.pdf)
- **v4.0 Multi-Modal Monographs:** [EN (PDF)](docs/MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.pdf) · [DE (PDF)](docs/MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.pdf)
- **v3.1 Kinome Whitepapers & Summaries:** [EN WP (PDF)](docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.pdf) · [DE WP (PDF)](docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf) · [EN Exec (PDF)](docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.pdf) · [DE Exec (PDF)](docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.pdf)

---

## What's New in Release v6.0 (`mecfs-open-discovery`)

1. **Real Human ME/CFS scRNA-seq Anchor (`GSE214283`, Vu et al. 2024 *Cell Reports Medicine*, `PMID:38232699`):** Strict donor-level pseudobulk re-analysis across all **`116` samples** (`30` ME/CFS + `28` sedentary controls × Day 1/Day 2 post-CPET; **`479,234` QC cells**) identifies `27` nominal `p < 0.05` hits on v3–v5 targets—including **`B_Cell D2` `CD22` (`+0.0962, p=0.0034`)** and **`BTK` (`+0.0715, p=0.0036`)**, **`CD14_Mono D2` `ADRB2` (`p=0.0047`)** & **`TNF` (`+0.1053, p=0.0314`)**, **`Whole_PBMC` `S100A8` (`+0.2536, p=0.0277`)**, **`S100A9` (`p=0.0364`)**, **`CCR2` (`p=0.0219`)**, **`Platelet` `ATG13` (`p=0.0025`)** & suppressed **`HMOX1` (`-0.1135, p=0.0461`)**, and **`NK D1` `CSNK1D` (`-0.0790, p=0.0281`)**—while honestly reporting **`0` genes surviving transcriptome-wide `BH-FDR < 0.10`** at donor `n = 30 vs 28`.
2. **Google DeepMind `CellGemma` (`google/cellgemma-e4b`, Apache 2.0) Null-Calibrated Perturbation & Causal Phenocopy Audit:**
   - **Zero-Domain-Shift Primary Human PBMC Cytokines (`parse`, 54 rows):** **`CSF2` (GM-CSF)** strongly phenocopies Day-2 ME/CFS CD14+ monocytes (**`r = +0.4921, Δr = +0.3818, BH-FDR = 0.009`**), followed by **`TNFSF13B` (BAFF, `+0.2570`)** and **`OSM` (`+0.2525`, PEM `+0.2739`)**; in primary B cells, **`CD40LG`** dominates (**`+0.2681, Δr = +0.2788, p = 0.003`**), while anti-inflammatory controls **`IL10`** & **`TGFB1`** remain at/below null.
   - **Virtual CRISPRi (`k562`/`jurkat`, 36 rows) & Combinatorial Synergy (12 rows):** **`TBK1` (`+0.2139`)**, **`SYK` (`+0.2125`)**, **`TYK2` (`+0.1868`)** (`k562`, `FDR=0.012`) and **`IKBKE` (`+0.4339`)**, **`JAK1` (`+0.4148`)**, **`TBK1` (`+0.3789`)**, **`TAOK3` (`+0.2876`)** (`jurkat`, `FDR=0.003`) beat null, while protective **`NFE2L2` (NRF2) knockdown collapses to `+0.0011` and unleashes a `+0.1395` Type-I IFN storm**. Dual **`Dimethyl fumarate + Nerandomilast` (`+0.1333, Δr = +0.0163, p = 0.0195`)** is the **only dual-drug pair clearing the calibrated `tahoe` cancer-line null floor** (`+0.093` above DMF alone), alongside **`GRK5 + PDE4B` (`+0.1760`)** CRISPR synergy and **`Sodium phenylbutyrate` (`+0.3811`)**.
3. **MIT `Boltz-2` 3D Atomic Selectivity Proofs, `TAOK3` Dual-Head Screen & 5 Published `.cif` Models (`cofolding/boltz2_v6_models/`):**
   - **Crystal Validation (`6NZP`):** `TYK2_JH2 + Deucravacitinib` heavy-atom RMSD = **`0.723 Å`**, Cα RMSD = **`0.556 Å`**, `ipTM = 0.989`.
   - **Nerandomilast `PDE4B` vs `PDE4D` CR3 Closure (`+ ZN/MG`):** **`PDE4B` `Leu674 = 3.17 Å` / `Met675 = 3.51 Å`** vs **`PDE4D` `Gln730 = 7.90 Å` / `Thr731 = 4.78 Å`** (**`+4.73 Å` CR3 helix closure shift!**).
   - **BTK Modes:** `Remibrutinib` **`Cys481 = 2.76 Å`** (covalent) vs `Fenebrutinib` **`Cys481` spared (`4.88 Å`)** / H3 **`Tyr551 = 3.50 Å`**.
   - **Calibration & `TAOK3` Screen:** Across all **`n = 30` benchmarks**, **Pearson `r = 0.5849` (`p = 6.87e-4`), Spearman `ρ = 0.5004` (`p = 4.86e-3`), `MAE = 0.989` pActivity (`1.35 kcal/mol`)** (non-ChEMBL `n = 19`: `r = 0.7196, ρ = 0.7582`). `Nerandomilast`, `Deucravacitinib`, `Remibrutinib`, and `Fenebrutinib` are **clean `TAOK3` non-binders (`p_bind < 0.08`)** vs validated `Staurosporine`/`Ruboxistaurin` and moderate off-targets `Baricitinib`/`Pirtobrutinib`.
4. **MIT `ADMET-AI` Clinical Safety & Segregated `CC BY-SA 3.0` ChEMBL Selectivity Audit:** Positive controls validate accuracy (`Paroxetine CYP2D6 = 0.9747 / 99.4%`, `Trazodone hERG = 88.8%`, `Rilzabrutinib/Avacopan CYP3A4 = 98.0%/97.7%`, `Tolebrutinib DILI = 91.1%`), confirming **`DMF`**, **`MMF`**, **`Nerandomilast` (`AMES = 6.2%`)**, and **`Seladelpar`** as cleanest approved leads. In segregated `results/v6_cc_by_sa_chembl/` (`Fig15`), **`CHEMBL3718965`** (`TAOK3`) and **`CHEMBL3915353`** (`TBK1`) outperform `CHEMBL5653589`, and Boltz-2 gets `4/5` selectivity directions right (including flipping reversed `PF-4800567` `CSNK1E > CSNK1D`) with honest `ΔΔG` compression disclosure.

---

## Key Figures (v6.0 — 300 DPI)

| Figure 13 — GSE214283 (479k Cells) & CellGemma Audit | Figure 14 — Boltz-2 3D Atomic Proofs & TAOK3 Screen |
| :---: | :---: |
| ![Fig 13](figures/Fig13_GSE214283_and_CellGemma_Perturbation_Audit.png) | ![Fig 14](figures/Fig14_Boltz2_3D_Structures_Affinity_and_TAOK3_Screen.png) |

| Figure 15 — Segregated `CC BY-SA 3.0` ADMET-AI Safety & Boltz-2 ChEMBL Isoform Selectivity |
| :---: |
| ![Fig 15](figures/Fig15_ADMET_AI_Safety_and_ChEMBL_Selectivity_Audit.png) |

*(v5.0 Figures: [Fig 9](figures/Fig9_TAOK3_and_SuSiE_AlphaGenome_FineMap.png) · [Fig 10](figures/Fig10_TyrosineKinome_and_Overlooked_Repurposing_Atlas.png) · [Fig 11](figures/Fig11_GPCR_Linear_Epitope_Mimicry_Audit.png) · [Fig 12](figures/Fig12_3D_Selectivity_Pockets_and_Cofolding_Blueprints.png) · v4.0: [Fig 4](figures/Fig4_DecodeME_AlphaGenome_Tracks.png) · [Fig 5](figures/Fig5_Foldseek_HumanVirus_3D_Mimicry.png) · [Fig 6](figures/Fig6_MECFS_Endotypes_and_Trial_Gaps.png) · [Fig 7](figures/Fig7_Isoform_Selectivity_Medicinal_Chemistry.png) · [Fig 8](figures/Fig8_Supplements_Evidence_vs_Risk_Matrix.png) · v3.1: [Fig 1](figures/Fig1_Kinase_Enrichment_Audit.png) · [Fig 2](figures/Fig2_Kinase_x_MECFS_Pillar_Heatmap.png) · [Fig 3](figures/Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png))*

---

## Automated Integrity, Legal & Hygiene Verification

Run the automated verification suite covering ALL v3, v4, v5, and v6 invariants (`36` BOM-free licenses, multi-license segregation, JSON/YAML/CIF/HTML validity, PDF text hygiene, and zero private paths/RFC1918 IPs/credentials):

```bash
python scripts/verify_results.py
```

---

## Multi-License Structure & Citation

- **Original scripts (`scripts/`):** **MIT License**.
- **Derived v3–v6 non-ChEMBL tables, 5 non-ChEMBL Boltz-2 `.cif` models, web app, figures & reports (`results/`, `results/v4/`, `results/v5/`, `results/v6/`, `cofolding/boltz2_v6_models/`, `figures/Fig1..Fig6,Fig8..Fig11,Fig13..Fig14`, `docs/`):** **`CC BY-NC 4.0` + AlphaGenome Terms of Service Addendum + Apache 2.0 (`CellGemma`) + MIT (`Boltz-2` & `ADMET-AI`) + NCBI GEO `GSE214283`** (non-commercial research ONLY; no ML training/distillation on AlphaGenome outputs; see [`LICENSE`](LICENSE)).
- **Segregated ChEMBL cheminformatics tables, v5 `cofolding/` inputs & Figures 7, 12 & 15 (`results/v4_cc_by_sa_chembl/`, `results/v5_cc_by_sa_chembl/`, `results/v6_cc_by_sa_chembl/`, `cofolding/*.json`, `cofolding/*.yaml`, `figures/Fig7_*.png`, `figures/Fig12_*.png`, `figures/Fig15_*.png`):** **`CC BY-SA 3.0`** (strictly zero AlphaFold, zero AlphaGenome, and zero CellGemma outputs).
- **Upstream notices (`36` clean UTF-8 BOM-free files):** see [`licenses/`](licenses/) and machine-readable citations in [`CITATION.cff`](CITATION.cff) & [`.zenodo.json`](.zenodo.json) · Zenodo Concept DOI: [`10.5281/zenodo.25124129`](https://doi.org/10.5281/zenodo.25124129).
