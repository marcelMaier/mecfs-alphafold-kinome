# Preclinical Co-Folding Input Blueprints (v5.0 — 9 Primary Complexes + 2 Controls)

This directory contains clean, portable, preflight-validated protein-ligand co-folding input specifications in **AlphaFold 3 JSON** (`*_af3.json`), **Boltz-2 YAML** (`*_boltz2.yaml`), and **Boltz API JSON** (`*_boltz_api.json`) formats.

> **Important License & Scope Separation:**
> - **Inputs ONLY (zero predicted coordinates redistributed):** These files contain UniProtKB human protein domain sequences (`CC BY 4.0`) and canonical ligand SMILES (`PubChem / ChEMBL CC BY-SA 3.0`) with **zero AlphaFold or AlphaGenome model predictions**.
> - **Downstream Execution Engine Licenses:**
>   - **Boltz-2 (`*_boltz2.yaml`):** MIT License (`https://github.com/jwohlwend/boltz`) — open-source, permissive academic & industrial execution.
>   - **AlphaFold 3 (`*_af3.json`):** Google DeepMind AlphaFold 3 Model Parameters Terms of Use (`https://github.com/google-deepmind/alphafold3`) — **strictly non-commercial academic research only**; requires each user's own approved model weights.
> - **Preclinical Research Only:** None of these computational structural hypotheses constitute medical advice or clinical dosing guidance.

## Complex Manifest (`cofolding_manifest.json`)

| # | Bundle Name | Target Domain (aa) | Ligand / Cofactors | Purpose & Validation Benchmark |
|---|---|---|---|---|
| 1 | `GRK5_CHEMBL3093260` | GRK5 kinase (180–520, 341 aa) | `CHEMBL3093260` (14× rev GRK5) | Core kinase pocket vs `4TND`/`8UAP` |
| 1b | `GRK5_RH_KINASE_15_543_CHEMBL3093260` | GRK5 RH+kinase (15–543, 529 aa) | `CHEMBL3093260` | **Structural control:** preserves RH-domain packing onto kinase lobes |
| 2 | `GRK5_CHEMBL4742990` | GRK5 kinase (180–520, 341 aa) | `CHEMBL4742990` (750× GRK2 probe) | Counter-selectivity test vs `GRK5:Glu315/Cys474` |
| 3 | `TBK1_CHEMBL3915353` | TBK1 kinase (1–315, 315 aa) | `CHEMBL3915353` (12× TBK1 clean) | Selectivity pose near `TBK1:Cys91/Phe88/Pro90` (`4EUU`) |
| 4 | `TBK1_R406` | TBK1 kinase (1–315, 315 aa) | `R406` / Tamatinib (`CHEMBL475251`) | Dual SYK (`3FQS`) + TBK1 (`Kd=22 nM`) repositioning pose |
| 5 | `CSNK1D_CHEMBL4855324` | CSNK1D kinase (1–317, 317 aa) | `CHEMBL4855324` (654× CSNK1D) | 2nd-shell `T67/R69` selectivity test vs `6RCG`/`4HNI` |
| 6 | `TAOK3_RUBOXISTAURIN` | TAOK3 kinase (1–319, 319 aa) | Ruboxistaurin (`CHEMBL91829`) | Davis 2011 `Kd=97 nM` (18.6× T1, 40.2× T2) pose near `Ala164` (`6BDN`) |
| 7 | `TAOK3_CHEMBL5653589` | TAOK3 kinase (1–319, 319 aa) | `CHEMBL5653589` (`Kd=49.6 nM`) | 50.7× TAOK3/TAOK2 (`6BDN` vs `2GCD`); 2 Ro5 violations, TAOK1 untested |
| 8 | `TYK2_JH2_DEUCRAVACITINIB` | TYK2 JH2 (575–876, 302 aa) | Deucravacitinib (`d3` SMILES) | **Positive benchmark** against experimental PDB `6NZP` (`Ala671` pocket) |
| 8b | `TYK2_JH2_DEUCRAVACITINIB_PROTIATED` | TYK2 JH2 (575–876, 302 aa) | Deucravacitinib (protiated `CH3`) | **Isotope-stripped control** for parsers rejecting `[2H]` atoms |
| 9 | `PDE4B_NERANDOMILAST` | PDE4B cat. (324–667, 344 aa) | Nerandomilast (`JASCAYD`) + `ZN` + `MG` | **9th complex:** bimetallic `4KP6` template (`Gln615`/`Phe618`); FDA approved Oct/Dec 2025, 0 ME/CFS trials |

## Quickstart Usage

All `*_boltz2.yaml`, `*_af3.json`, and `*_boltz_api.json` inputs omit `msa: empty` by default so **full evolutionary MSAs and templates** run automatically for maximum binding-pocket accuracy (for CPU-only single-sequence tests without an MSA server, regenerate with `--msa-free` or add `msa: empty` under the `protein:` block).

```bash
# Example with Boltz-2 (MIT License, local GPU + MSA server):
boltz predict cofolding/PDE4B_NERANDOMILAST_boltz2.yaml --use_msa_server

# Benchmark recovery check against experimental PDB 6NZP (TYK2 JH2 + Deucravacitinib):
boltz predict cofolding/TYK2_JH2_DEUCRAVACITINIB_PROTIATED_boltz2.yaml --use_msa_server
```

## New in v6.0: 5 Flagship Non-ChEMBL MIT Boltz-2 3D Predicted Structures (`boltz2_v6_models/`)

Completed MIT Boltz-2 3D co-folded `.cif` structures for the 5 flagship non-ChEMBL approved/clinical complexes (`TYK2_JH2 + Deucravacitinib` [`0.723 Å` vs `6NZP`], `PDE4B_CR3` & `PDE4D_CR3 + Nerandomilast + ZN/MG` [`+4.73 Å` CR3 shift], `BTK + Remibrutinib` [`Cys481 = 2.76 Å`], and `BTK + Fenebrutinib` [`Tyr551 = 3.50 Å`]) are published separately in [`cofolding/boltz2_v6_models/`](boltz2_v6_models/README.md) with zero ChEMBL structures and zero AlphaFold 3 weights/outputs.
