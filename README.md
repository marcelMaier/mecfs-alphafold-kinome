# `mecfs-open-discovery` (v5.0) — Multi-Modal Preclinical Kinome, AlphaGenome Fine-Mapping, 3D Structural Blueprints, Endotypes & 0-Trial Drug Repurposing Platform for ME/CFS

*(Permanent archive & legacy URL alias: [`marcelMaier/mecfs-alphafold-kinome`](https://github.com/marcelMaier/mecfs-alphafold-kinome) — all v3, v4, and v5 links remain permanently preserved!)*

> **Important Non-Medical & Non-Legal Disclaimer (EN):** This repository is a **strictly non-commercial, independent open-science research project** on Myalgic Encephalomyelitis / Chronic Fatigue Syndrome (ME/CFS). It presents **preclinical computational hypotheses and published trial audits ONLY**—it is **NOT** medical advice, clinical diagnosis, treatment guidance, or legal advice. No investigational drug discussed is approved for ME/CFS. Patients must consult qualified physicians before starting, stopping, or combining any medications or supplements.
>
> **Wichtiger Hinweis (DE):** Dieses Repository ist ein rein **nicht-kommerzielles, privates Open-Science-Forschungsprojekt** zu ME/CFS. Es stellt ausdrücklich **keine medizinische Beratung, Diagnose, Therapieempfehlung oder verbindliche Rechtsberatung** dar. Bitte klären Sie jede Einnahme oder Änderung von Medikamenten und Nahrungsergänzungsmitteln ärztlich ab.

---

## Interactive Bilingual Web Explorer (DE / EN — Zero Trackers / Zero CDNs)

- **Open Interactive App (`docs/index.html`):** Interactive **16-Supplement & Co-Medication DDI Filter** (Ivabradine, Beta-blockers, Anticoagulants/Warfarin, MCAS/Histamine, POTS, Fexofenadine), **Unified v3+v4+v5 Drug Repurposing Atlas**, **7-Endotype & 289-Trial Explorer**, **36 Clickable AlphaGenome Atlas Links**, **One-Click PDF Hub**, and **Zenodo/BibTeX Citation Export** → [`docs/index.html`](docs/index.html) *(enable GitHub Pages from `main` → `/docs` to serve live at `https://marcelmaier.github.io/mecfs-alphafold-kinome/` / `mecfs-open-discovery`)*.

## Plain-Language Guides for Patients, Families & Clinicians (Updated to v5.0!)

- **Deutsch (leicht verständlich, v5.0):** [ME/CFS-Forschung einfach erklärt (Markdown)](docs/plain-language/MECFS_Forschung_Einfach_Erklaert_DE.md) · [**PDF herunterladen**](docs/plain-language/MECFS_Forschung_Einfach_Erklaert_DE.pdf)
- **English (plain language, v5.0):** [ME/CFS Research Explained in Plain Language (Markdown)](docs/plain-language/MECFS_Research_Plain_Language_Guide_EN.md) · [**Download PDF**](docs/plain-language/MECFS_Research_Plain_Language_Guide_EN.pdf)

## Full Technical Monographs (v5.0, v4.0 & v3.1)

- **v5.0 English Technical Monograph:** [Markdown](docs/MECFS_v5_Expanded_Discovery_TAOK3_TyrosineKinome_Repurposing_EN.md) · [**PDF**](docs/MECFS_v5_Expanded_Discovery_TAOK3_TyrosineKinome_Repurposing_EN.pdf)
- **v5.0 German Technical Monograph:** [Markdown](docs/MECFS_v5_Erweiterte_Forschung_TAOK3_Tyrosinkinom_Repurposing_DE.md) · [**PDF**](docs/MECFS_v5_Erweiterte_Forschung_TAOK3_Tyrosinkinom_Repurposing_DE.pdf)
- **v4.0 Multi-Modal Monographs:** [EN (PDF)](docs/MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.pdf) · [DE (PDF)](docs/MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.pdf)
- **v3.1 Kinome Whitepapers & Summaries:** [EN Whitepaper (PDF)](docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.pdf) · [DE Whitepaper (PDF)](docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf) · [EN Summary (PDF)](docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.pdf) · [DE Summary (PDF)](docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.pdf)

---

## What's New in Release v5.0 (`mecfs-open-discovery`)

1. **Track A1 — Live 1000G Phase 3 GBR LD-Verified SuSiE × AlphaGenome Fine-Mapping & `TAOK3` Deep Audit:** Live Ensembl 1000G GBR pairwise LD confirms `r² = 1.000` (`D' = 1.000`) for `rs6019519`/`STAU1` (`DNASE -1.1201`), `rs8035778`/`RSL24D1` (`RUNX3 -0.6009`, `1,342` AG1 / `375` AG2 tracks), `rs9425755`/`GAS5`, and `rs12937096`/`CA10`, plus `r² = 0.803–0.974` for **`rs2075678`/`CSE1L` (`SPLICE_JUNCTIONS +0.5400, q=+0.9990`)**, `rs6095352`/`DDX27`, and `rs34127605`/`CA10`, and `r² = 0.652` for `rs35209552`/`STAU1` splicing (`+0.2827`). Explicitly separates AG1-null vs. AG2-active (`17_52238771_C_T` has **`135` AG2 tracks `METHYLATION -0.4065`**), flags the chr12 poly-T LD gap & `rs34175555` (`max r² <= 0.405`), maps `TAOK3` Canonical Intron 11 (`118201463:118212913`) as the primary flanking candidate junction (`SpliceJunctionScorer +0.2030, q=+0.9969`), and audits segregated ChEMBL `TAOK3` leads (`CHEMBL5653589` exact `MW = 503.5`, `cLogP = 5.75`, 2 Ro5 violations, `TAOK1` untested; `Ruboxistaurin` Davis 2011 `PMID:22037378` `Kd = 97.0 nM`, `18.6×` vs `TAOK1`, `40.2×` vs `TAOK2`, #8/115 with explicit discordant `>30 µM`, `Cmax_u`, and bidirectional biology caveats).
2. **Track A2 — Tyrosine Kinome (`JAK/TYK2/SYK/BTK`) Network & Live Pharmacovigilance:** STRING v12 confirms dense human bridging at BOTH `>=0.400` (`36` nodes / `131` edges, `p < 1e-16`) and `>=0.700` (`26` connected nodes / `73` edges / `28` cross-edges). Fixes corrupted `R406` to verified `CHEMBL475251` (`Tamatinib`/`R-406`) in `results/v5_cc_by_sa_chembl/`, corrects `Abrocitinib` (`NCT06597396`) to **`0 ME/CFS | 1 Long COVID`**, includes full live FDA Section 5 warnings for **`Deucravacitinib` (`SOTYKTU`, incl. 5.5 Rhabdomyolysis & Elevated CPK mandatory in Endotype E2)**, highlights **`Remibrutinib` (`RHAPSIDO`, FDA approved CSU)** & **`Fenebrutinib`** (NDA Priority Review PDUFA Sept 30, 2026), downgrades **`Rilzabrutinib` (`WAYRILZ`)** to **DDI `2.0/5`** (`2.2×` midazolam CYP3A4 perpetrator → Ivabradine conflict + PPI/famotidine clash + `0.8 nM` TEC off-target), and strictly **EXCLUDES `Tolebrutinib`** (FDA CRL Dec 2025 fatal DILI).
3. **Track A3 — GPCR Linear Short-Epitope Mimicry Audit (Honest CLEAN NEGATIVE):** Deduplicating identical paralog `OPN1LW == OPN1MW` (`n_ctrl = 8`) yields a **CLEAN NEGATIVE across all 5 human viruses**: `ECL2 × HCMV` two-sided `p = 0.0127` fails 10-test `BH-FDR = 0.1265`, subfamily-collapsed `p = 0.0667`, and Fisher combined `p = 0.0537` (`10-test FDR = 0.5365`; All-9 `p = 0.1124`). Strict cytoplasmic `[RK]{3,}` motifs (`4/9 vs 1/10, p = 0.1409`) are length-confounded (`427 aa` vs. `342 aa`).
4. **Track A4 — 21 Experimental PDBs, Ray-Traced PyMOL 3D Pockets & 11 Portable Co-Folding Bundles (`cofolding/`):** Compiles `21` experimental PDB mmCIFs (`9` v4 + `11` v5 kinase + `1` `1.50 Å` human **`PDE4B` `4KP6`**) + `2` AFDB v6 models, renders 6 PyMOL 3D pocket comparisons (`Fig12`, segregated `CC BY-SA 3.0`), and packages clean relative-path AF3 JSON & Boltz-2 YAML inputs for **9 primary complexes** (including **`PDE4B_NERANDOMILAST`** with `ZN`+`MG`) plus **`GRK5 15–543` RH+kinase** and **protiated `TYK2_JH2_DEUCRAVACITINIB`** controls ([`cofolding/README.md`](cofolding/README.md)).
5. **Track A5 — Overlooked FDA-Approved 0-Trial Drug-Repurposing Atlas:** Highlights **`Nerandomilast` (`JASCAYD`, PDE4B-preferential, FDA approved Oct & Dec 2025, `0|0`, ZERO Sec 5 warnings, DDI `4.5/5` — attributed to PrecisionLife combinatorial ME/CFS genetics `PMID:36517845` & `PMID:42015188`, NOT univariate DecodeME GWAS!)**, **`Elamipretide` (`FORZINITY`, `0|0`, DDI `4.5/5`)**, **`Seladelpar` (`LIVDELZI`, `0|0`)**, **`Anifrolumab` (`SAPHNELO`, `0|0`)**, and **`Avacopan` (`TAVNEOS`, `0|0`, no meningococcal Boxed Warning)**, alongside live-fixed `Iptacopan` (`BOXED=True`), `Efgartigimod` (`BOXED=False`, **FAILED** Post-COVID POTS `NCT05633407`), `VENT-03` (`NCT07260877`), `EP262`/`EVO756` (MRGPRX2 Ph2 setbacks), and `Daratumumab` (`PMID:40703261` open-label `N=10` pilot).

---

## Key Figures (v5.0, v4.0 & v3.1 — 300 DPI)

| Figure 9 — LD-Verified SuSiE AlphaGenome & TAOK3 | Figure 10 — Tyrosine Kinome & Overlooked 0-Trial Atlas |
| :---: | :---: |
| ![Fig 9](figures/Fig9_TAOK3_and_SuSiE_AlphaGenome_FineMap.png) | ![Fig 10](figures/Fig10_TyrosineKinome_and_Overlooked_Repurposing_Atlas.png) |

| Figure 11 — GPCR Linear Epitope Mimicry Clean Negative | Figure 12 — PyMOL 3D Pockets & Co-Folding Blueprints (`CC BY-SA 3.0`) |
| :---: | :---: |
| ![Fig 11](figures/Fig11_GPCR_Linear_Epitope_Mimicry_Audit.png) | ![Fig 12](figures/Fig12_3D_Selectivity_Pockets_and_Cofolding_Blueprints.png) |

*(v4.0 Figures: [Fig 4](figures/Fig4_DecodeME_AlphaGenome_Tracks.png) · [Fig 5](figures/Fig5_Foldseek_HumanVirus_3D_Mimicry.png) · [Fig 6](figures/Fig6_MECFS_Endotypes_and_Trial_Gaps.png) · [Fig 7](figures/Fig7_Isoform_Selectivity_Medicinal_Chemistry.png) · [Fig 8](figures/Fig8_Supplements_Evidence_vs_Risk_Matrix.png) · v3.1 Figures: [Fig 1](figures/Fig1_Kinase_Enrichment_Audit.png) · [Fig 2](figures/Fig2_Kinase_x_MECFS_Pillar_Heatmap.png) · [Fig 3](figures/Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png))*

---

## Automated Integrity, Legal & Hygiene Verification

Run the automated verification suite covering ALL v3, v4, and v5 invariants, license segregation, JSON/YAML/HTML validity, PDF text hygiene, and zero private path/secret checks:

```bash
python scripts/verify_results.py
```

---

## Multi-License Structure & Citation

- **Original scripts (`scripts/`):** **MIT License**.
- **Derived v3, v4 & v5 tables, web app, figures & reports (`results/`, `results/v4/`, `results/v5/`, `figures/Fig1..Fig6,Fig8..Fig11`, `docs/`):** **`CC BY-NC 4.0` + AlphaGenome Terms of Service Addendum** (non-commercial research ONLY; no ML training/distillation on AlphaGenome outputs; see [`LICENSE`](LICENSE)).
- **Segregated ChEMBL cheminformatics tables, `cofolding/` inputs & Figures 7 & 12 (`results/v4_cc_by_sa_chembl/`, `results/v5_cc_by_sa_chembl/`, `cofolding/`, `figures/Fig7_*.png`, `figures/Fig12_*.png`):** **`CC BY-SA 3.0`** (strictly zero AlphaFold/AlphaGenome prediction outputs).
- **Upstream notices (`32` clean UTF-8 BOM-free files):** see [`licenses/`](licenses/) and machine-readable citations in [`CITATION.cff`](CITATION.cff) & [`.zenodo.json`](.zenodo.json).
