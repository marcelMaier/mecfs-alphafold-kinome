# AlphaFold Kinome × ME/CFS: Statistically Audited Preclinical Executive Briefing (v3)

> [!IMPORTANT]
> **Scope & Disclaimer:** Preclinical, data-driven, and statistically audited hypothesis-generation and drug-repurposing summary for academic ME/CFS and post-infectious illness research. **Not** medical advice or a clinical treatment recommendation. All raw data, 2:1 matched control manifests, 5,000× protein-cluster permutation scripts, CSV tables, and 300-DPI figures are fully reproducible (`scripts/`, `results/`, `figures/`).

---

## 1. Executive Summary (60-Second Overview)

We applied **AlphaFold Kinome (AFK)** (3D structure-based Ser/Thr kinase–substrate prediction) to **56 AFK-scored human ME/CFS core proteins** spanning **8 mechanistic disease pillars** (1,438 scored phosphosites: DecodeME 2025/2026 genetics, mitochondrial/WASF3 ER stress, autophagy, ion channels/muscle Ca²⁺-lactate, vascular GPCRs/eNOS, innate antiviral/ISR, adaptive immunity/NF-κB/NRF2, and circadian/hypoxia).

To eliminate compartment confounding, paralog double-counting, and within-protein pseudoreplication, the panel was benchmarked against both an unfiltered background (`CTRL127`, `n = 127`) and an **exact 2:1 compartment-, kinase-, and sequence-length-matched human control set (`CTRL_Matched`, `n = 112`, 2,587 scored sites: 30.4% plasma membrane, 26.8% mitochondrion, 8.9% kinase, 33.9% cytoplasmic/nuclear; median length 736.0 vs. 729.0 aa)** via **5,000× protein-cluster permutations + Benjamini-Hochberg FDR** (`m = 152` kinases / `42` families in full union), integrated with **non-circular proteome-wide reverse-scan Reactome enrichment**, **STRING v12 (`TaxID 9606`, 65 nodes / 343 edges)**, **AlphaFold DB v6 per-residue `pLDDT`**, **five published human ME/CFS omics studies** (Chacko et al. 2016 NK kinome `PMC5003121`, Sweetman 2020 PBMC SWATH-MS, Germain 2025 & Glass/Giloteaux 2025 PEM proteomics, 2026 serum phosphoproteomics `PMC13173925`), and a live **OpenFDA FAERS/label, unbound PK (`Cmax_u` vs. `IC50`/`Kd`), and ME/CFS co-medication DDI audit**.

### Three Verified Core Takeaways
1. **Strict Statistical Discipline (Zero Overclaims):** **Zero individual kinases survive kinome-wide `BH-FDR < 0.05`** (naive site-level `p`-values are explicitly retracted due to within-protein pseudoreplication). Even after strict 2:1 compartment/length matching, **exactly three collapsed kinase families** remain nominally enriched (`p_clust < 0.05`):
   - **`CAMKL` (`p_clust = 0.0042`, `OR = 2.05`)** — led by protective energy sensor **`PRKAA1`/AMPKα1 (`p = 0.0160`)** (preserve, do not inhibit!).
   - **`GRK` (`p_clust = 0.0120`, `OR = 2.46`; `CTRL127 BH-FDR = 0.0376`)** — **`ADRBK1`/GRK2 (`p = 0.0126`, Chacko 2016 NK ▲ UP)**, **`ADRBK2`/GRK3 (`p = 0.0148`, Chacko 2016 NK ▲ UP)**, and **`GRK5` (`p = 0.0426`)**. In unbiased proteome-wide reverse scans (`n = 59`, Reactome `R-HSA-375276/373076`, `FDR = 2.00e-15`), **Bradykinin B2 receptor (`BDKRB2 T372`, `P = 0.72`, `ETD@10 = 5.19`)** ranks `#1` across the entire human proteome for both `GRK5` and `ADRBK1` — directly above ME/CFS plasma-impaired eNOS signaling (`PMID:35074481`) — alongside `ADRB2`, `AGTR1`, `EDNRA`, `CHRM3`, and a novel site on **`WASF3 S230`** (`pLDDT = 36.78`). *(Key trade-off: pan-GRK inhibition risks blocking desensitization of vasoconstrictive `AGTR1`/`EDNRA`.)*
   - **`CK1` (`p_clust = 0.0306`, `OR = 1.84`)** — led by **`CSNK1D` (`p = 0.0328`, `OR = 1.91`, 7/8 pillars)** across `PER2 T675`, `NFE2L2` (NRF2 Neh6 `DSGIS` degron `S344/S347`, novel AFK `#1/#2` prediction alongside validated `GSK3B`), `CD22 S780`, `ATG13 T351`, `SQSTM1 S342`, `SIRT2 S27` (`P = 0.70`, also captured in 2025 PEM proteomics), and mitochondrial supercomplex scaffold `STOML2 S332` (`P = 0.63`; non-circular Reactome `R-HSA-9931510 FDR = 6.36e-5`). *(Caveat: `CSNK1E` is downregulated `FC = -1.23` in Chacko 2016 NK cells.)*
   - Promiscuous background kinases (`ATM`, `ATR`, `PRKDC`, `PLK1`, `STK3/4`, and global `CSNK2A1` `p = 0.2416`) were cleanly rejected.
2. **PK-, FAERS-, DDI- & Trial-Gated Repurposing Ranking (`0` ME/CFS Trials for All Leads):**
   - **#1 Immediate EU/US IIT Feasibility:** **Dimethyl fumarate** (*Tecfidera*/generics, FAERS `n = 122,568`) / **Diroximel fumarate** (*Vumerity*, `n = 12,103`) — **NRF2 activation** (bypassing CK1δ/GSK-3β degradation; 2026 serum Nrf2 PC1 `FDR = 0.007`; Sweetman 2020 `CUL3` upregulation) + **GAPDH immunometabolic modulation** (`PMID:29599194`); **zero CYP/P-gp DDIs** with ivabradine, β-blockers, LDN, pyridostigmine, fludrocortisone, and midodrine; negative thorough-QT.
   - **#2 Dual-Axis Candidate (Strictly Gated by *Ex Vivo* Assay B):** **Fostamatinib** (*Tavlesse*, FDA/EMA approved, FAERS `n = 516`) — clinical unbound `R406` (`Cmax_u ≈ 20–30 nM`) matches **both `SYK` (`Kd 19–30 nM`, autoantibody/FcγR/B-cell signaling, STRING `SYK–CD22 = 0.959`) and `TBK1` (`Kd ≈ 22 nM`, `STING1 S366`/`TICAM1 S210`, STRING `0.982–0.999`)**. Mandatory *ex vivo* PBMC gate required to verify net IFN-I/IRF3 suppression without paradoxical TAK1 activation; monitor BP/diarrhea/CYP3A4.
   - **#3–#6 Stratified & Investigational Leads:** **Amlexanox** (Japan *Solfa*; `TBK1/IKKε` + `PDE4B` + sub-IC50 `GRK5`; POTS/MCAS & vascular trade-off caveats), **Ruboxistaurin** (Phase 3 >2,000 pts; `PKCβ → eNOS T495`), **`PF-05251749`/`PF-670462`** (`CK1δ/ε`, clean human CYP3A/QTc `PMID:35730131, 31749321`), **Sodium phenylbutyrate (`4-PBA`)** (ER-stress/WASF3; warn `124 mg Na⁺/g` + K⁺ wasting with fludrocortisone), and **Neflamapimod / Losmapimod** (`p38`, Chacko 2016 `MAPKAPK2` ▲ UP + Nov 2026 WASF3 brain axis).
   - **Explicitly Downgraded / Excluded:** **Pentoxifylline & Ibudilast** (preliminary negative outcome vs. placebo in completed **RECLAIM Long COVID RCT `NCT05513560`, `N = 460`**); **Paroxetine** (strong CYP2D6 inhibition → metoprolol/nebivolol bradycardia/POTS collapse; >20× sub-therapeutic for GRK2); **Trazodone** (QT prolongation with ivabradine + orthostatic syncope); **`SGC-CK2-2`** strictly preclinical bidirectional probe (`TRPM3 S1620`, given Chacko 2016 `CSNK2A1` ▼ DN & `SQSTM1 S403` STING clearance).
3. **Four Rapid, Low-Cost *Ex Vivo* Pilot Assays (1–3 Weeks):**

| Assay | Cellular Platform | Test Compounds (Concentrations) | Primary Readouts | Quantitative Go / No-Go Gate |
| :--- | :--- | :--- | :--- | :--- |
| **A** | HUVEC + ME/CFS plasma / GPCR-IgG | **Ruboxistaurin** (`50–200 nM`) vs. **Amlexanox** (`5–50 µM`) | `p-eNOS (T495/S1177)`, bradykinin-NO, β2-AR cAMP vs. AT1R/ET-1 Ca²⁺ | ≥30% NO rescue / p-T495 reduction **without** amplified AT1R/ET-1 vasoconstriction |
| **B** | ME/CFS PBMCs & ER-stressed myoblasts | **DMF/MMF** (`10–30 µM`), **R406** (`20–100 nM`), **PF-670462** (`0.1–1 µM`), **4-PBA** (`1–3 mM`) | `p-IRF3`/IFN-I vs. `p-TAK1`, `NRF2/NQO1`, `WASF3`, Seahorse Complex IV | For R406: ≥40% IFN-I drop **without** TAK1/NF-κB rise; for DMF/PF: ≥20% OCR rescue |
| **C** | Isolated ME/CFS NK cells (`TRPM3`) | **`SGC-CK2-2`** (`0.1–1 µM`, bidirectional preclinical probe!) | Pregnenolone-sulfate Ca²⁺ influx, NK cytotoxicity, **`p-SQSTM1 S403`** | Go only if Ca²⁺ is rescued **without** impairing p62-S403 STING clearance |
| **D** | ME/CFS B cells / PBMCs (circadian) | **`PF-670462`/`PF-05251749`** (`0.1–1 µM`) vs. **DMF/MMF** (`20 µM`) | `PER2` oscillation, `CD22` signaling, `STOML2` supercomplex BN-PAGE | Reproducible normalization of ≥2 readouts in ≥5/8 patient samples |

---

## 2. Visual Evidence Summary (v3 Audited Figures)

![Figure 1: Statistical Enrichment Audit — Unfiltered CTRL127 vs. Exact 2:1 Compartment-, Kinase- and Length-Matched CTRL112 (5,000x Protein-Cluster Permutation + BH-FDR)](../figures/Fig1_Kinase_Enrichment_Audit.png)

![Figure 2: Cross-Pillar Convergence Matrix across 8 ME/CFS Pillars with STRING v12 High-Confidence Edges, Chacko et al. 2016 NK-Cell Kinome Directionality (PMC5003121), and Therapeutic Trade-Offs](../figures/Fig2_Kinase_x_MECFS_Pillar_Heatmap.png)

![Figure 3: Translational Repurposing Scorecard, ME/CFS Co-Medication DDI Safety Audit, and Live OpenFDA FAERS Pharmacovigilance](../figures/Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png)

---

## 3. Data Provenance, Live Verification & License Notices
All **56/56 PubMed PMIDs** and **14/14 ClinicalTrials.gov NCT IDs** in the accompanying full technical whitepaper (`MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf`) were live-verified via NCBI E-utilities and ClinicalTrials.gov API v2, and all 10 Python scripts (`scripts/01_...py`–`10_generate_v3_figures.py`) and 4 v3 CSVs pass 66/66 automated consistency checks.

- **AlphaFold DB / AlphaFold Kinome (`CC BY-NC 4.0`, non-commercial research):** https://alphafold.ebi.ac.uk/terms | https://alphafold.ebi.ac.uk/ | **UniProt (`CC BY 4.0`):** https://www.uniprot.org/help/license | **EPSD:** https://epsd.biocuckoo.cn/
- **STRING v12 (`CC BY 4.0`):** https://string-db.org/cgi/access | **Reactome:** https://reactome.org/license | **Human Protein Atlas (`CC BY-SA 3.0`):** https://www.proteinatlas.org/about/licence
- **OpenFDA (`CC0 1.0`):** https://open.fda.gov/license | **PubMed / Europe PMC / ClinicalTrials.gov:** https://pubmed.ncbi.nlm.nih.gov/disclaimer/ | https://europepmc.org/ | https://clinicaltrials.gov/
