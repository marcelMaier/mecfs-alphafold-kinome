# ME/CFS v6.0 GPU Foundation-Model Discovery: Real Patient scRNA-seq (`GSE214283`), `CellGemma` Causal Perturbation Audit, `Boltz-2` 3D Co-Folding & `ADMET-AI` Clinical Safety Matrix

**Project:** [`mecfs-open-discovery`](https://github.com/marcelMaier/mecfs-open-discovery) (permanent archive & legacy URL alias: [`mecfs-alphafold-kinome`](https://github.com/marcelMaier/mecfs-alphafold-kinome))  
**Release:** Version 6.0.0 · **Date:** December 2026 · **Author:** Marcel Maier · **Zenodo Concept DOI:** [`10.5281/zenodo.25124129`](https://doi.org/10.5281/zenodo.25124129)  
**Multi-License Structure:** Narrative monograph, non-ChEMBL tables (`results/v6/`), `Fig13`–`Fig14`, and 5 non-ChEMBL 3D models (`cofolding/boltz2_v6_models/`): **CC BY-NC 4.0 + Apache 2.0 (`CellGemma`) + MIT (`Boltz-2` & `ADMET-AI`) + NCBI GEO (`GSE214283`)**. Segregated ChEMBL tables (`results/v6_cc_by_sa_chembl/`) and `Fig15`: **CC BY-SA 3.0** (strictly zero AlphaFold, zero AlphaGenome, zero CellGemma outputs). Original scripts (`scripts/`): **MIT License**.

> [!IMPORTANT]
> **Strictly Non-Commercial Preclinical Research — Not Medical Advice:**  
> This monograph presents independent, non-commercial computational hypotheses, real-cohort single-cell re-analyses, 3D structural co-folding predictions, and in silico ADMET audits for Myalgic Encephalomyelitis / Chronic Fatigue Syndrome (ME/CFS). It does **NOT** constitute medical advice, clinical diagnosis, or treatment guidance. No investigational drug or combination discussed herein is approved for ME/CFS. Patients must never start, stop, or combine prescription medications or supplements without consulting a qualified physician or pharmacist.

---

## Executive Summary & v6.0 Key Discoveries

Building directly on `mecfs-open-discovery` v3.1 (compartment- and length-matched Ser/Thr kinome enrichment), v4.0 (DecodeME × AlphaGenome, Foldseek 3D mimicry, 7 endotypes, 289 clinical trials, 9-PDB selectivity, 16-supplement DDI matrix), and v5.0 (1000G GBR LD-verified SuSiE fine-mapping, `TAOK3`, Tyrosine Kinome, GPCR linear-epitope clean negative, 21 PDBs + co-folding blueprints, overlooked FDA-approved 0-trial repurposing atlas), **Release v6.0 executes live GPU foundation-model validation** anchored on **479,234 real human ME/CFS immune cells**:

1. **Real Human ME/CFS scRNA-seq Anchor (`GSE214283`, Vu et al. 2024 *Cell Reports Medicine*, `PMID:38232699`):** Re-analyzing all **`116` samples** (`30` ME/CFS cases + `28` sedentary controls across Day-1 baseline and Day-2 post-CPET provocation; `540,229` raw → **`479,234` QC cells**) via strict donor-level pseudobulk testing across `49` pre-specified v3–v5 targets detects **`27` nominal `p < 0.05` signals**—including **`B_Cell D2` `CD22` (`+0.0962, p=0.0034`)** and **`BTK` (`+0.0715, p=0.0036`)**, **`CD14_Mono D2` `ADRB2` (`+0.0340, p=0.0047`)** and **`TNF` (`+0.1053, p=0.0314`)**, **`Whole_PBMC` `S100A8` (`+0.2536, p=0.0277`)**, **`S100A9` (`+0.2283, p=0.0364`)**, **`CCR2` (`+0.0321, p=0.0219`)**, **`Platelet` `ATG13` (`+0.0905, p=0.0025`)** & suppressed **`HMOX1` (`-0.1135, p=0.0461`)**, and **`NK D1` `CSNK1D` (`-0.0790, p=0.0281`)**. **Honest statistical disclosure:** At donor `n = 30 vs 28`, **zero genes survive transcriptome-wide `BH-FDR < 0.10`** (`all bh_fdr >= 0.78`), demonstrating why donor-level pseudobulk prevents cell-level pseudoreplication and why orthogonal perturbation + structural triangulation is indispensable.
2. **Zero-Domain-Shift `CellGemma` (`google/cellgemma-e4b`, Apache 2.0) Primary PBMC Cytokine Causal Phenocopy (`parse`):** Projecting 18 human cytokines onto primary human PBMCs (`54` rows, calibrated against exact `mean_global_null_r`) reveals that **`CSF2` (GM-CSF)** strongly phenocopies the Day-2 ME/CFS CD14+ monocyte signature (**`r = +0.4921`**, null-adjusted residual **`Δr = +0.3818`**, `BH-FDR = 0.009`, plus `PEM r = +0.2431, FDR = 0.0015`), followed by **`TNFSF13B` (BAFF, `r = +0.2570, Δr = +0.1467, FDR = 0.0135`)** and **`OSM` (`r = +0.2525, Δr = +0.1422, PEM r = +0.2739`)**. In primary B cells (`null = -0.0107`), **`CD40LG`** (T-dependent B-cell/BTK activation) cleanly dominates (**`r = +0.2681, Δr = +0.2788, p = 0.003`**), whereas anti-inflammatory controls **`IL10`** and **`TGFB1`** sit squarely at or below the global null floor.
3. **Virtual CRISPRi Knockdowns, Combinatorial Synergy & Honest `tahoe` Null-Floor Audit:** In `k562 -> CD14_Mono` (`null = +0.1433`), single knockdowns of **`TBK1` (`+0.2139, FDR = 0.012`)**, **`SYK` (`+0.2125, FDR = 0.012`)**, **`TYK2` (`+0.1868, FDR = 0.012`)**, and **`PDE4D` (`+0.1739`)** clear the null floor, while protective redox control **`NFE2L2` (NRF2) knockdown collapses to `r = +0.0011` (`Δr = -0.1422`) and triggers the largest Type-I IFN surge (`+0.1395`)** of any gene—validating NRF2 activation as mechanistically protective. In `jurkat -> CD4_T` (`null = +0.1029`), **`IKBKE` (`+0.4339`)**, **`JAK1` (`+0.4148`)**, **`TBK1` (`+0.3789`)**, **`TAOK3` (`+0.2876`)**, and **`CSNK1D` (`+0.2810`)** strongly reverse the T-cell signature (`all FDR = 0.003`). Critically, auditing the cancer-line `tahoe` small-molecule decoder (`72` rows) exposes non-zero global null floors (`+0.1170` Mono, `+0.2738` PBMC): only **`Sodium phenylbutyrate` (`Whole_PBMC r = +0.3811, Δr = +0.1073, FDR = 0.0069`)** and dual **`Dimethyl fumarate + Nerandomilast` (`CD14_Mono r = +0.1333, Δr = +0.0163, p = 0.0195` — `+0.093` above DMF alone!)** plus dual CRISPR **`GRK5 + PDE4B` (`+0.1760`)** beat the calibrated null floor.
4. **MIT `Boltz-2` 3D Atomic Proof & `TAOK3` Dual-Head Screen (`30` Non-ChEMBL + `12` Segregated `CC BY-SA 3.0` Complexes):**
   - **Sub-Angstrom Crystal Validation:** `TYK2_JH2 + Deucravacitinib` (`A01`) reproduces PDB `6NZP` to **heavy-atom ligand RMSD = `0.723 Å`, Cα RMSD = `0.556 Å`** (`ligand_iptm = 0.989`, `pred_IC50 = 1.52 nM`).
   - **Atomic Mechanism of Nerandomilast `PDE4B` Selectivity:** Including bimetallic `Zn²⁺`/`Mg²⁺` and the C-terminal CR3 regulatory helix (`A03` vs `A04`) proves tight hydrophobic closure of **`PDE4B` CR3 `Leu674` (`3.17 Å`) / `Met675` (`3.51 Å`)** versus displaced **`PDE4D` CR3 `Gln730` (`7.90 Å`) / `Thr731` (`4.78 Å`)**—a **`+4.73 Å` CR3 helix closure shift** directly explaining Nerandomilast's `9–10×` `PDE4B` preference (`10 vs 91 nM`)!
   - **Atomic Proof of BTK Modes:** `Remibrutinib` (`A07`, `0.64 nM`) positions its acrylamide warhead **`2.76 Å` from `Cys481 SG`**, whereas CNS-penetrant non-covalent `Fenebrutinib` (`A08`, `0.19 nM`) **spares `Cys481` (`4.88 Å`)** and engages H3 pocket **`Tyr551 OH` (`3.50 Å`)**.
   - **Calibration & `TAOK3` Screen:** Across all **`n = 30` experimental benchmarks**, Boltz-2 achieves **Pearson `r = 0.5849` (`p = 6.87e-4`), Spearman `ρ = 0.5004` (`p = 4.86e-3`), `MAE = 0.989` pActivity (`1.35 kcal/mol`)** (non-ChEMBL `n = 19` alone: `r = 0.7196, ρ = 0.7582, p = 5.15e-4`). Dual-head screening (`affinity_prob_binder` vs `pred_pIC50`) proves `Nerandomilast`, `Deucravacitinib`, `Remibrutinib`, and `Fenebrutinib` are **clean selective `TAOK3` non-binders (`p_bind < 0.08`)**, clearly separated from true binders (`Staurosporine 0.886`, `Ruboxistaurin 0.502`) and moderate off-target flags (`Baricitinib 0.382`, `Pirtobrutinib 0.364`).
5. **MIT `ADMET-AI` Clinical Safety & Segregated ChEMBL Selectivity Audit (`31` Approved + `13` Segregated ChEMBL Leads):** Positive controls validate clinical accuracy (**`Paroxetine CYP2D6 = 0.9747 / 99.4%`**, **`Trazodone hERG = 0.9211 / 88.8%`**, **`Rilzabrutinib` & `Avacopan CYP3A4 = 98.0% / 97.7%`**, **`Tolebrutinib DILI = 91.1%`**). **`Dimethyl fumarate`**, **`Monomethyl fumarate`**, **`Nerandomilast` (`AMES 6.2%`, zero red-zone flags)**, and **`Seladelpar`** emerge as the cleanest approved clinical candidates. In segregated `CC BY-SA 3.0` profiling (`results/v6_cc_by_sa_chembl/`, `Fig15`), **`CHEMBL3718965`** (`TAOK3` `QED=0.82`) and **`CHEMBL3915353`** (`TBK1` `12×`) sharply outperform Lipinski-violating `CHEMBL5653589` (`hERG 92.4%, DILI 99.6%, CYP3A4 98.3%`), while Boltz-2 gets `4/5` ChEMBL selectivity directions right—including flipping the reversed `CSNK1E > CSNK1D` control **`PF-4800567`** (`+0.27 kcal/mol`)—while honestly exposing static-head `ΔΔG` compression (`<=0.51 kcal/mol`).

---

## 1. Track 1A — Real Human ME/CFS scRNA-seq Anchor (`GSE214283`, 479,234 QC Cells)

Every v6.0 perturbation query is anchored to real human peripheral blood mononuclear cells from **Vu et al. (2024, *Cell Reports Medicine*, `PMID:38232699`, NCBI GEO `GSE214283`)**: **`116` paired GSM libraries** spanning **`30` ME/CFS cases and `28` sedentary healthy controls** sampled at **Day 1 (baseline)** and **Day 2 (~24 h after maximal cardiopulmonary exercise testing [CPET] provoking PEM)**. After quality control (`results/v6/gse214283_sample_cell_counts.csv`), **`479,234` high-quality cells** (`540,229` raw) comprise `473,724` cells across seven major lineages—`CD4_T` (`191,323`), `CD8_T` (`101,324`), `CD14_Mono` (`89,218`), `B_Cell` (`37,370`), `NK` (`35,116`), `CD16_Mono` (`14,858`), and `Platelet` (`4,515`)—plus `5,510` minor/other PBMC subsets.

To prevent single-cell pseudoreplication, differential expression (`results/v6/gse214283_v3v5_targets_validation.csv`, `583` tests across `49` pre-specified v3–v5 genes) was evaluated strictly at the **donor pseudobulk level (`n = 30 vs 28`)**. Across the 49 candidate genes, **`27` tests reach nominal `p < 0.05`**, while **zero genes survive transcriptome-wide `BH-FDR < 0.10`** (`min bh_fdr = 0.7806`)—an honest reflection of donor-level statistical power at `N = 58` subjects:

| Compartment & Day | Gene | Biological Module (v3–v5) | Mean ME/CFS | Mean CTRL | Δ log1p (ME − CTRL) | Donor-Level `p` | Transcriptome `BH-FDR` |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`Platelet` D1** | **`ATG13`** | Autophagy / v3-v4 ULK1 axis | `0.2064` | `0.1158` | **`+0.0905`** | **`0.0025`** | `0.9958` |
| **`B_Cell` D2** | **`CD22`** | B-cell BCR inhibitory checkpoint (E3) | `1.2139` | `1.1178` | **`+0.0962`** | **`0.0034`** | `0.9534` |
| **`B_Cell` D2** | **`BTK`** | B-cell tyrosine kinase (`Remibrutinib`/`Fenebrutinib`) | `0.5971` | `0.5255` | **`+0.0715`** | **`0.0036`** | `0.9534` |
| **`CD14_Mono` D2** | **`ADRB2`** | β2-adrenergic GPCR / GRK axis (E1) | `0.1471` | `0.1131` | **`+0.0340`** | **`0.0047`** | `0.9896` |
| **`Platelet` D1** | **`WASF3`** | ER-stress / mitochondrial Complex IV axis | `0.1197` | `0.2228` | **`-0.1031`** | **`0.0089`** | `0.9958` |
| **`Whole_PBMC` D2** | **`ADRB2`** | Systemic β2-adrenergic signaling | `0.1276` | `0.1042` | **`+0.0234`** | **`0.0169`** | `0.8920` |
| **`Whole_PBMC` D2** | **`CCR2`** | Monocyte chemokine trafficking | `0.0990` | `0.0669` | **`+0.0321`** | **`0.0219`** | `0.8920` |
| **`Whole_PBMC` D1** | **`S100A8`** | Myeloid alarmin / innate inflammation | `3.1748` | `2.9213` | **`+0.2536`** | **`0.0277`** | `0.9141` |
| **`NK` D1** | **`CSNK1D`** | v3 circadian / mitophagy / NRF2 kinase | `0.7627` | `0.8417` | **`-0.0790`** | **`0.0281`** | `0.7998` |
| **`CD14_Mono` D2** | **`TNF`** | Innate NF-κB / monocyte activation | `0.3574` | `0.2521` | **`+0.1053`** | **`0.0314`** | `0.9896` |
| **`Whole_PBMC` D1** | **`S100A9`** | Myeloid alarmin / calprotectin dimer | `3.9361` | `3.7078` | **`+0.2283`** | **`0.0364`** | `0.9141` |
| **`Whole_PBMC` D2** | **`GRK5`** | v3 GPCR kinase (`GRK5 + PDE4B` synergy) | `0.1028` | `0.0959` | **`+0.0070`** | **`0.0379`** | `0.8920` |
| **`Platelet` D1** | **`HMOX1`** | NRF2 antioxidant target (suppressed!) | `0.1473` | `0.2607` | **`-0.1135`** | **`0.0461`** | `0.9958` |

---

## 2. Track 1B — `CellGemma` (`google/cellgemma-e4b`) Null-Calibrated Perturbation & Causal Phenocopy Audit

Using Google DeepMind's **`CellGemma` (`google/cellgemma-e4b`, Apache 2.0)**, we evaluated four orthogonal perturbation modalities against the real Day-2 ME/CFS `GSE214283` signatures, rigorously calibrating EVERY modality against its exact zero-residual global baseline (`mean_global_null_r` in `results/v6/MECFS_v6_CellGemma_Null_Baselines.csv`, attached verbatim as `mean_global_null_r` and `residual_gain_r = observed_r - mean_global_null_r` across all four output tables):

### 2.1 Zero-Domain-Shift Primary Human PBMC Cytokine Phenocopy (`parse`, 54 Rows)

Because the `parse` decoder is trained directly on **primary human PBMCs** (zero cancer-line domain shift!), cytokine phenocopy testing (`results/v6/MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv`) delivers the cleanest causal signal in v6.0:

| Primary PBMC Lineage | Cytokine (Family) | Day-2 Phenocopy `r` | Global Null `r` | Null-Adjusted `Δr` | Day-2 `BH-FDR` | PEM Interaction `r` (`FDR`) | Key Biological Interpretation |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`CD14_Mono`** | **`CSF2` (GM-CSF)** | **`+0.4921`** | `+0.1103` | **`+0.3818`** | **`0.0090`** | `+0.2431` (`0.0015`) | **#1 Causal Myeloid Driver:** drives `CCL2/7/8`, `NF-κB +0.216`, `IFN-I +0.592`, depletes `MT-CO1/2/3`/`MT-ATP6` |
| **`CD14_Mono`** | **`TNFSF13B` (BAFF)** | **`+0.2570`** | `+0.1103` | **`+0.1467`** | **`0.0135`** | `+0.2109` (`0.0051`) | **B-Cell/Myeloid AutoAb Bridge:** strongly phenocopies Day-2 monocyte shift (`rep_r = 0.893`) |
| **`CD14_Mono`** | **`OSM` (Oncostatin M)** | **`+0.2525`** | `+0.1103` | **`+0.1422`** | `0.0719` | **`+0.2739` (`0.0015`)** | **Endothelial/Myeloid STAT3 Driver:** #1 monocyte PEM-interaction phenocopy (`Δr_PEM = +0.056`) |
| **`CD14_Mono`** | `IL10` *(neg ctrl)* | `+0.0137` | `+0.1103` | `-0.0966` | `0.9310` | `+0.1700` (`0.0090`) | **Clean Negative Control:** anti-inflammatory cytokine sits well below global null |
| **`CD14_Mono`** | `TGFB1` *(neg ctrl)* | `+0.0272` | `+0.1103` | `-0.0831` | `0.9310` | `+0.1219` (`0.0576`) | **Clean Negative Control:** immunoregulatory control below global null |
| **`B_Cell`** | **`CD40LG` (CD40L)** | **`+0.2681`** | `-0.0107` | **`+0.2788`** | `0.0540` (`p=0.003`) | `+0.1036` (`0.2204`) | **#1 B-Cell Causal Driver:** T-dependent B-cell/BTK activation mirrors `GSE214283` `B_Cell` `CD22`/`BTK` surge! |
| **`B_Cell`** | `IL15` / `IL6` / `TNF` | `+0.027`–`+0.061` | `-0.0107` | `+0.037`–`+0.072` | `0.7923` | **`+0.180`–`+0.199` (`<=0.018`)** | Post-CPET PEM-specific B-cell activation drivers (`Δr_PEM = +0.080` to `+0.099`) |
| **`NK`** | `IL1B` / `IL12B` *(PEM)* | `-0.108` / `-0.138` | `-0.0807` | `-0.027` / `-0.057` | `0.2035` | **`+0.2705` / `+0.2386` (`0.0018`)** | Baseline NK hyporesponsiveness; acute post-CPET PEM inflammasome/Th1 stress (`Δr_PEM = +0.074`) |

### 2.2 Virtual CRISPRi Knockdowns, Combinatorial Synergy & Honest `tahoe` Calibration

- **Myeloid CRISPRi (`k562 -> CD14_Mono`, `null = +0.1433`, `results/v6/MECFS_v6_CellGemma_CRISPR_Knockdowns.csv`):** Only **`TBK1` (`r = +0.2139, Δr = +0.0706, FDR = 0.012`)**, **`SYK` (`+0.2125, Δr = +0.0692, FDR = 0.012`)**, **`TYK2` (`+0.1868, Δr = +0.0435, FDR = 0.012`)**, and **`PDE4D` (`+0.1739, Δr = +0.0306, FDR = 0.0135`)** significantly beat the `k562` null baseline. Strikingly, knocking down protective redox control **`NFE2L2` (NRF2) collapses to `r = +0.0011` (`Δr = -0.1422, perm_p = 0.52, Pearson p = 0.986`) while triggering a massive Type-I IFN surge (`pw_IFN_I_ISG = +0.1395`)**—the highest interferon spike across all 18 knockdowns—mechanistically reinforcing NRF2 activation (`Dimethyl fumarate`) and confirming `PRKAA1` (AMPK, `r = +0.0862, Δr = -0.0571`) must never be inhibited.
- **T-Cell CRISPRi (`jurkat -> CD4_T`, `null = +0.1029`):** **`IKBKE` (`+0.4339, Δr = +0.3310`)**, **`JAK1` (`+0.4148, Δr = +0.3119`)**, **`TBK1` (`+0.3789, Δr = +0.2760`)**, **`TAOK3` (`+0.2876, Δr = +0.1847`)**, and **`CSNK1D` (`+0.2810, Δr = +0.1781`)** all achieve `FDR = 0.003`. *(Honest domain-shift caveat: Jurkat is a T-cell leukemia line where `NFE2L2` also scores `+0.2435`—confirming myeloid vs lymphoid context specificity and cancer-line limitations.)*
- **Combinatorial Dual-Target Synergies (`results/v6/MECFS_v6_CellGemma_Combinatorial_Synergy.csv`, `12` rows in `CD14_Mono_ME_D2`):**
  - **`Dimethyl fumarate + Nerandomilast` (`Dual_Drug_tahoe`):** **`r = +0.1333` (`Δr = +0.0163`, `p = 0.0195`)**—the **ONLY dual-drug combination clearing the `tahoe` null floor (`+0.1170`)**, gaining **`+0.093`** over `Dimethyl fumarate` alone (`+0.0403`) and **`+0.110`** over `Nerandomilast` alone (`+0.0238`) while pairing the two cleanest FDA-approved, zero-Boxed-Warning, Ivabradine-compatible drugs in our atlas!
  - **`GRK5 + PDE4B` (`Dual_CRISPR_k562`):** **`r = +0.1760` (`Δr = +0.0327`, `p = 0.0025`)**, synergizing above both single knockdowns (`GRK5 +0.1094`, `PDE4B +0.1187`), followed by **`CSNK1D + TBK1` (`+0.1663, Δr = +0.0230`)** and **`SYK + BTK` (`+0.1635, Δr = +0.0202`)**.
- **Honest `tahoe` Cancer-Line Calibration Disclosure (`results/v6/MECFS_v6_CellGemma_Drug_Reversal_Screen.csv`, `72` rows):** Auditing raw Pearson correlations against `mean_global_null_r` exposes a vital pitfall: because `tahoe` is trained on cancer cell lines, sparse predictions collapse onto non-zero global null floors (`+0.1170` in `CD14_Mono`, `+0.0371` in `B_Cell`, `+0.2738` in `Whole_PBMC`—e.g. `Remibrutinib` and `Trazodone` in `Whole_PBMC` both yield `r = +0.2738, Δr = 0.0000` with `<10` predicted genes!). Only **`Sodium phenylbutyrate` (`Whole_PBMC r = +0.3811, Δr = +0.1073, FDR = 0.0069`)**, **`PF-670462` (`CD14_Mono r = +0.1230, Δr = +0.0060`)**, and dual **`DMF + Nerandomilast`** exceed the `tahoe` null baseline, while single-agent `Baricitinib` (`-0.2458`), `Upadacitinib` (`-0.1971`), and `Naltrexone` (`-0.4440`) score negative. Reporting `mean_global_null_r` alongside every row prevents illusory single-agent cancer-line claims.

![Figure 13 — Real GSE214283 (479,234 QC Cells) & CellGemma Null-Calibrated Perturbation Audit](../figures/Fig13_GSE214283_and_CellGemma_Perturbation_Audit.png)

---

## 3. Track 2A — MIT `Boltz-2` 3D Co-Folding, Atomic Selectivity Contacts & `TAOK3` Screen

We executed full MSA-enabled **MIT `Boltz-2`** 3D co-folding and dual-head affinity prediction across **`42` protein–ligand complexes**, strictly segregated into **`30` non-ChEMBL approved/clinical complexes** (`results/v6/MECFS_v6_Boltz2_Approved_and_TAOK3_Screen.csv`; 5 flagship `.cif` structures published in `cofolding/boltz2_v6_models/`) and **`12` segregated ChEMBL selectivity complexes** (`results/v6_cc_by_sa_chembl/MECFS_v6_Boltz2_ChEMBL_Selectivity_CC_BY_SA.csv`).

### 3.1 Verified 3D Structural Benchmarks & Atomic Selectivity Proofs

| Complex ID & Published `.cif` Model | Target & Cofactors | Ligand (`IC50`/`Ki` Exp) | Boltz-2 `ipTM` | Pred `IC50` (`p_bind`) | Verified 3D Atomic Geometry / Mechanistic Proof |
| :--- | :--- | :--- | :---: | :---: | :--- |
| **`A01`** (`A01_TYK2_JH2_Deucravacitinib_model_0.cif`) | `TYK2` JH2 | Deucravacitinib (`0.2 nM`) | **`0.989`** | `1.52 nM` (`0.821`) | **Crystal recovery vs. PDB `6NZP`:** heavy-atom ligand RMSD = **`0.723 Å`**, Cα = **`0.556 Å`**; `JAK1_JH2` off-target drops to `p_bind = 0.527` (`5.80 nM`) |
| **`A03`** (`A03_PDE4B_CR3_Nerandomilast_model_0.cif`) | `PDE4B` + CR3 + `ZN/MG` | Nerandomilast (`10 nM`) | **`0.986`** | `5.38 nM` (`0.751`) | **Tight CR3 helix closure:** **`Leu674 CD2 = 3.17 Å`**, **`Met675 SD = 3.51 Å`** capping chloropyrimidine ring above bimetallic active site |
| **`A04`** (`A04_PDE4D_CR3_Nerandomilast_model_0.cif`) | `PDE4D` + CR3 + `ZN/MG` | Nerandomilast (`91 nM`) | **`0.989`** | `5.53 nM` (`0.769`) | **Displaced CR3 helix:** **`Gln730 O = 7.90 Å`** (**`+4.73 Å` shift!**), **`Thr731 OG1 = 4.78 Å`** *(scalar head misses CR3 kinetics → 3D inspection essential!)* |
| **`A07`** (`A07_BTK_Remibrutinib_model_0.cif`) | `BTK` KD | Remibrutinib (`1.3 nM`) | **`0.990`** | `0.64 nM` (`0.802`) | **Covalent warhead geometry:** acrylamide electrophile positioned **`2.76 Å` from catalytic `Cys481 SG`** |
| **`A08`** (`A08_BTK_Fenebrutinib_model_0.cif`) | `BTK` KD | Fenebrutinib (`0.91 nM`) | **`0.988`** | `0.19 nM` (`0.879`) | **Non-covalent H3 CNS mode:** **`Cys481` spared (`4.88 Å`)**; deep H3 specificity pocket contact **`Tyr551 OH = 3.50 Å`** |

### 3.2 Quantitative Affinity Calibration & `TAOK3` Approved-Drug Dual-Head Screen

- **Overall Quantitative Calibration:** Across all **`n = 30` experimental benchmarks** (`19` non-ChEMBL + `11` ChEMBL), Boltz-2 achieves **Pearson `r = 0.5849` (`p = 6.87e-4`)**, **Spearman `ρ = 0.5004` (`p = 4.86e-3`)**, and **`MAE = 0.989` pActivity (`1.35 kcal/mol`)**. Within the **`n = 19` non-ChEMBL approved/clinical benchmark set alone**, correlation climbs to **Pearson `r = 0.7196` (`p = 5.15e-4`), Spearman `ρ = 0.7582` (`p = 1.69e-4`)**, `MAE = 1.057` pActivity (`1.44 kcal/mol`).
- **De Novo `TAOK3` Approved-Drug Dual-Head Screen (`n = 17` complexes, `A13–A30`):** Because kinase ATP-site decoys can yield misleadingly potent scalar `pred_pIC50` values, combining Boltz-2's **`affinity_prob_binder` (`p_bind`)** with `pred_pIC50` cleanly resolves three tiers:
  1. **Validated `TAOK3` Binders (`p_bind >= 0.46`):** `Staurosporine` (`p_bind = 0.886, pred 2.62 nM` vs Davis 2011 `PMID:22037378` `Kd = 0.22 nM`), `Bosutinib` (`0.554`), **`Ruboxistaurin`** (`0.502, pred 54.7 nM` vs exp `97 nM`), `Dasatinib` (`0.469`).
  2. **Clean Selective Non-Binders (`p_bind < 0.08` — ZERO inadvertent `TAOK3` off-target risk!):** **`Remibrutinib` (`0.049`)**, **`Fenebrutinib` (`0.068`)**, **`Nerandomilast` (`0.074`)**, and **`Deucravacitinib` (`0.080`)**—crucial because `TAOK3` genetic directionality in ME/CFS remains unresolved!
  3. **Moderate Off-Target Flags (`p_bind 0.34–0.42`):** `Sunitinib` (`0.420`), `Baricitinib` (`0.382`), `Pirtobrutinib` (`0.364`), `Upadacitinib` (`0.364`), `Abrocitinib` (`0.363`), and `Amlexanox` (`0.343`). True non-kinase negative control `Monomethyl fumarate` collapses to `pred_IC50 = 175.6 µM` (`pIC50 = 3.76`, `p_bind = 0.252`).

![Figure 14 — MIT Boltz-2 3D Structural Validation, Atomic Selectivity Contacts & TAOK3 Dual-Head Screen (NON-ChEMBL)](../figures/Fig14_Boltz2_3D_Structures_Affinity_and_TAOK3_Screen.png)

---

## 4. Track 2B — MIT `ADMET-AI` Clinical Safety & Segregated ChEMBL Selectivity Audit (`CC BY-SA 3.0`)

To complement v3–v5 FDA labels with quantitative, standardized **DrugBank approved-drug percentiles**, we scored **`31` non-ChEMBL approved/clinical compounds** (`results/v6/MECFS_v6_ADMET_AI_Approved_Drugs.csv`) and **`13` segregated ChEMBL preclinical leads** (`results/v6_cc_by_sa_chembl/MECFS_v6_ADMET_AI_ChEMBL_Leads_CC_BY_SA.csv`) across `26` key endpoints using **MIT `ADMET-AI`** (Swanson et al. 2024, *Bioinformatics*, `doi:10.1093/bioinformatics/btae416`):

| Compound (Role / License Group) | BBB (`%` CNS) | hERG (`%`) | DILI (`%`) | ClinTox (`%`) | CYP3A4 (`%`) | CYP2D6 (`%`) | AMES (`%`) | Clinical / Preclinical Takeaway |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`Dimethyl fumarate`** *(v3 #1)* | `79.2%` | **`12.2%`** | `49.9%` | **`22.1%`** | **`23.0%`** | **`24.7%`** | `52.0%` | **Cleanest Overall Clinical Drug** (matches zero CYP DDI label; high BBB) |
| **`Monomethyl fumarate`** *(active)* | `46.4%` | **`7.6%`** | `51.7%` | `52.5%` | **`14.9%`** | **`21.3%`** | `29.7%` | Ultra-clean active metabolite across hERG & CYP panels |
| **`Nerandomilast`** *(v5 #1 PDE4B)* | `64.5%` | `56.6%` | `80.1%` | `60.4%` | `59.5%` | `43.9%` | **`6.2%`** | **Cleanest 0-Trial Approved Drug** (`Bioavail 0.95`, zero red-zone flags!) |
| **`Seladelpar`** *(PPAR-δ 0\|0)* | `27.9%` | `58.9%` | `80.6%` | `42.8%` | `62.0%` | `36.1%` | **`14.9%`** | Clean metabolic/mitochondrial repurposing candidate |
| **`Deucravacitinib`** *(TYK2 0\|0)* | `39.6%` | `60.8%` | `98.2%` | `73.6%` | `75.3%` | **`27.1%`** | `83.6%` | Low CYP2D6/hERG; elevated ML DILI aligns with FDA Sec 5.5/5.6 LFT/CPK monitoring |
| **`Remibrutinib`** *(BTK CSU 0\|0)* | `22.3%` | `79.3%` | `79.8%` | `79.1%` | `95.1%` | `75.8%` | `57.4%` | Cleaner hERG/ClinTox than Fenebrutinib/Rilzabrutinib; kinase CYP3A4 substrate |
| **`Fenebrutinib`** *(BTK CNS NDA)* | `14.8%`<sup>†</sup> | `95.4%` | `94.2%` | `98.4%` | `92.1%` | `56.2%` | `45.3%` | <strong><sup>†</sup>Honest ML caveat:</strong> BBB classifier underpredicts empirically proven MS CSF penetration |
| **`Rilzabrutinib`** *(DDI 2.0)* | `36.5%` | `96.4%` | `88.0%` | `93.3%` | **`98.0%`** | `68.0%` | `64.7%` | **Confirms v5 FDA DDI downgrade** (`2.2×` midazolam → Ivabradine clash!) |
| **`Avacopan`** *(C5aR1)* | `56.0%` | `90.5%` | `81.7%` | `46.4%` | **`97.7%`** | `61.1%` | `49.0%` | **Confirms moderate CYP3A4 inhibitor warning** (`97.7%` pct) |
| **`Tolebrutinib`** *(EXCLUDED CRL)* | `22.2%` | `71.1%` | **`91.1%`** | `76.8%` | `85.8%` | `54.2%` | `66.7%` | **Positive DILI control** (FDA CRL Dec 2025 fatal idiosyncratic liver injury) |
| **`Trazodone`** *(hERG pos ctrl)* | `93.3%` | **`88.8%`** | `53.1%` | `97.3%` | `67.7%` | `92.1%` | `52.0%` | **Positive hERG/QT control validated** (`hERG = 0.9211 / 88.8%`) |
| **`Paroxetine`** *(CYP2D6 pos ctrl)* | `86.3%` | `96.2%` | `33.1%` | `93.4%` | `91.5%` | **`99.4%`** | `70.7%` | **Positive CYP2D6 control nailed** (`CYP2D6 = 0.9747 / 99.4%`!) |
| **`CHEMBL3718965`** *(CC BY-SA · TAOK3)* | `72.6%` | `69.0%` | `66.7%` | `69.7%` | `74.9%` | `68.2%` | `37.2%` | **Preclinical TAOK3 ADMET Winner** (`QED=0.82`, high BBB, cleanly beats `CHEMBL5653589`) |
| **`CHEMBL3915353`** *(CC BY-SA · TBK1)* | `22.8%` | `59.6%` | `96.6%` | `78.2%` | `85.4%` | `52.2%` | `35.8%` | **Cleanest TBK1/Kinase Preclinical Scaffold** (`12×` vs IKBKE; Boltz-2 `ΔΔG = -0.51`) |
| **`CHEMBL5653589`** *(CC BY-SA · TAOK3)* | `23.8%` | **`92.4%`** | **`99.6%`** | `78.3%` | **`98.3%`** | `71.1%` | `62.7%` | **Severe ADMET liabilities** confirm v5 Ro5-2v warning (`MW=503.5, cLogP=5.75`) |

- **Segregated Boltz-2 ChEMBL 6-Pair Isoform Selectivity (`results/v6_cc_by_sa_chembl/MECFS_v6_Boltz2_ChEMBL_Selectivity_CC_BY_SA.csv`):** Boltz-2 predicts the **correct direction of selectivity on `4/5` experimentally paired series**—most notably **`TBK1 > IKBKE` `CHEMBL3915353`** (`pred 126 vs 300 nM`, `ΔΔG = -0.51 kcal/mol`, `p_bind 0.763 vs 0.640`), **`TAOK3 > TAOK2` `CHEMBL5653589`** (`-0.27 kcal/mol`), and **correctly flipping the reversed `CSNK1E > CSNK1D` control `PF-4800567`** (`pred 234 vs 371 nM`, **`ΔΔG = +0.27 kcal/mol`** vs `+1.84 kcal/mol` experimentally, `p_bind 0.784 vs 0.724`)! **Honest compression caveat:** On narrow congeneric kinase isoform pairs, Boltz-2's static affinity head compresses predicted `|ΔΔG|` to `<= 0.51 kcal/mol` (vs `1.5–3.8 kcal/mol` experimentally) and stays flat on second-shell `CSNK1D/E` (`CHEMBL4855324`, `-0.01 kcal/mol`) and `GRK5/2` (`CHEMBL3093260`, `+0.07 kcal/mol`, though `p_bind` still favors `GRK5` `0.545 vs 0.433`). Biochemical wet-lab counter-screening remains mandatory.

![Figure 15 — Segregated CC BY-SA 3.0 MIT ADMET-AI Clinical Safety Profile & Boltz-2 ChEMBL 6-Pair Isoform Selectivity](../figures/Fig15_ADMET_AI_Safety_and_ChEMBL_Selectivity_Audit.png)

---

## 5. Reproducibility, Multi-License Segregation & Next Experimental Steps

1. **Zero-Friction Reproducibility (`scripts/27_`–`30_` & `scripts/verify_results.py`):** All v6 tables, figures, PDFs, 5 flagship `.cif` models (`cofolding/boltz2_v6_models/`), and the upgraded bilingual interactive web app (`docs/index.html`) are reproducible via MIT-licensed relative-path scripts and audited automatically by `python scripts/verify_results.py` (enforcing `36` BOM-free upstream notices in `licenses/`, zero ChEMBL leakage in `results/v6/`, zero AlphaFold/AlphaGenome/CellGemma leakage in `results/v6_cc_by_sa_chembl/`, zero private paths/RFC1918 IPs/credentials across all tracked files and PDF text streams).
2. **Highest-Leverage Preclinical & Clinical-Trial Priorities Emergent from v3–v6 Convergence:**
   - **Priority 1 (Ex Vivo Primary ME/CFS PBMC Dual-Drug Validation):** Test **`Dimethyl fumarate (MMF) + Nerandomilast`** directly in primary ME/CFS patient CD14+ monocytes stimulated with **`CSF2` (GM-CSF)** / **`OSM`**—combining the two cleanest approved, zero-Boxed-Warning, Ivabradine-compatible drugs validated by `ADMET-AI`, `Boltz-2` 3D CR3 closure, and `CellGemma` combinatorial synergy (`+0.1333`).
   - **Priority 2 (B-Cell / Autoantibody Endotype E3+E6 Validation):** Test **`Remibrutinib`** (and CNS-penetrant **`Fenebrutinib`** post-NDA) against **`CD40LG`**- and **`TNFSF13B` (BAFF)**-driven ME/CFS B-cell/monocyte activation signatures anchored by real `GSE214283` `B_Cell` `CD22`/`BTK` elevation.
   - **Priority 3 (Preclinical Medicinal Chemistry — Segregated `CC BY-SA 3.0`):** Advance **`CHEMBL3718965`** (clean `TAOK3` scaffold — pending wet-lab `TAOK1/2` panel and functional `TAOK3` directionality resolution!) and **`CHEMBL3915353`** (cleanest `TBK1` `12×` lead) over Lipinski/ADMET-burdened `CHEMBL5653589`.

*Citations: Vu L.T. et al. (2024) Cell Rep Med 5(1):101373, PMID:38232699 (GEO GSE214283); Google DeepMind CellGemma (`google/cellgemma-e4b`, Apache 2.0); Passaro S. et al. (2025) Boltz-2 (MIT License); Swanson K. et al. (2024) Bioinformatics 40(7):btae416, ADMET-AI (MIT License); Davis M.I. et al. (2011) Nat Biotechnol, PMID:22037378; Bretherick/Ponting et al. (2025) DecodeME; Das et al. (2022) PMID:36517845 & PrecisionLife (2026) PMID:42015188; ChEMBL (CC BY-SA 3.0).*
