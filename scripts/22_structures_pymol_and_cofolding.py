# /// script
# requires-python = ">=3.10,<3.13"
# dependencies = ["pymol-open-source-whl"]
# ///
"""
Track A4 (v5.0): Complete Experimental PDB Inventory (21 PDBs + 2 AFDB v6),
Headless PyMOL 3D Binding-Pocket Comparison Renders, and Clean Portable
AlphaFold 3 / Boltz-2 Co-Folding Input Blueprints (9+ Complexes).

Inventory breakdown:
- 9 v4 experimental kinase PDBs (CSNK1D: 6RCG, 9SIX; CSNK1E: 4HNI; TBK1: 4EUU, 4IM0;
  GRK5: 4TND, 8UAP; GRK2: 3V5W, 5UKL)
- 11 v5 experimental kinase PDBs (TAOK3: 6BDN; TAOK2: 1U5R, 2GCD; TYK2 JH2: 6NZP, 8S9A;
  JAK1 JH2: 4L00; JAK2 JH2: 8BA3; SYK: 3FQS; BTK: 6TFP, 5VFI, 7L5O)
  -> 20 experimental kinase PDBs (9 v4 + 11 v5)
- 1 v5 experimental human PDE4B catalytic domain PDB (4KP6, 1.50 A, ZN/MG + 1S1)
  -> 21 experimental PDB mmCIFs total
- 2 AFDB v6 reference models (IKBKE AF-Q14164-F1 [v4], TAOK3 AF-Q9H2K8-F1 [v5])

Co-folding inputs packaged cleanly under cofolding/ (relative paths only):
- 9 primary target-ligand complexes (GRK5+CHEMBL3093260, GRK5+CHEMBL4742990,
  TBK1+CHEMBL3915353, TBK1+R406 [CHEMBL475251], CSNK1D+CHEMBL4855324,
  TAOK3+Ruboxistaurin, TAOK3+CHEMBL5653589, TYK2_JH2+Deucravacitinib [6NZP benchmark],
  PDE4B+Nerandomilast+ZN+MG [4KP6 catalytic core])
- 2 critical controls: GRK5_RH_KINASE_15_543_CHEMBL3093260 (full RH+kinase control
  alongside 180-520) and TYK2_JH2_DEUCRAVACITINIB_PROTIATED (isotope-stripped SMILES).

License: MIT (script). See cofolding/README.md for Boltz-2 (MIT) vs AF3 (Non-Commercial)
runtime terms.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def _default_data_dir() -> Path:
    env_dir = os.environ.get("MECFS_DATA_DIR", "").strip()
    if env_dir:
        return Path(env_dir)
    return REPO_ROOT / "data"


def _read_fasta_seq(path: Path) -> str:
    return "".join(line.strip() for line in path.read_text(encoding="utf-8").splitlines() if not line.startswith(">"))


def build_pdb_inventory_csv(out_csv: Path) -> list[dict[str, str]]:
    """Build complete verified structural inventory (21 experimental PDBs + 2 AFDB v6)."""
    rows = [
        # --- 9 v4 experimental kinase PDBs ---
        ("6RCG", "v4_kinase_pdb", "Experimental_XRay", "CSNK1D", "P48730", "1.90", "K0E (SR-3029)", "100% conserved <5A; 2nd-shell T67->S67 (6.71A)", "v4 CSNK1D/E baseline"),
        ("9SIX", "v4_kinase_pdb", "Experimental_XRay", "CSNK1D", "P48730", "1.69", "A1JOB (IG130)", "100% conserved <5A; 2nd-shell T67->S67 (6.84A), R69->K69 (7.21A)", "v4 CSNK1D/E baseline"),
        ("4HNI", "v4_kinase_pdb", "Experimental_XRay", "CSNK1E", "P49674", "2.15", "16W (PF-4800567)", "100% conserved <5A; 2nd-shell S67->T67 (7.17A), K69->R69, F55->I55", "v4 CSNK1E reference"),
        ("4EUU", "v4_kinase_pdb", "Experimental_XRay", "TBK1", "Q9UHD2", "2.50", "BX7 (BX-795)", "TBK1:C91->IKBKE:S91 (4.46A), F88->Y88 (3.55A), P90->S90 (3.84A), T96->S96", "v4 TBK1/IKBKE selectivity"),
        ("4IM0", "v4_kinase_pdb", "Experimental_XRay", "TBK1", "Q9UHD2", "2.20", "1FV (MRT67307-class)", "TBK1:C91->IKBKE:S91 (4.16A), F88->Y88 (3.53A), P90->S90 (3.71A)", "v4 TBK1/IKBKE selectivity"),
        ("4TND", "v4_kinase_pdb", "Experimental_XRay", "GRK5", "P34947", "2.18", "ANP (AMP-PNP)", "GRK5:E315->GRK2:A321 (5.03A), T264->D272 (2.81A), R470->G475 (2.77A)", "v4 GRK5 ATP-analog state"),
        ("8UAP", "v4_kinase_pdb", "Experimental_XRay", "GRK5", "P34947", "2.62", "W2T (CCG273441 cov)", "GRK5:C474->GRK2:A479 (2.66A covalent handle!), E315->A321 (5.77A)", "v4 GRK5 covalent Cys474"),
        ("3V5W", "v4_kinase_pdb", "Experimental_XRay", "GRK2", "P25098", "2.07", "8PR (Paroxetine)", "GRK2:A321->GRK5:E315 (2.84A), A480->K475 (3.58A), A479->C474 (6.78A)", "v4 GRK2 selectivity counter-structure"),
        ("5UKL", "v4_kinase_pdb", "Experimental_XRay", "GRK2", "P25098", "2.35", "SIX (CCG222886)", "GRK2:A321->GRK5:E315 (2.91A), A480->K475 (3.97A), D272->T264 (2.95A)", "v4 GRK2 selectivity counter-structure"),
        # --- 11 v5 experimental kinase PDBs (3 TAOK + 8 TKI) ---
        ("6BDN", "v5_kinase_pdb", "Experimental_XRay", "TAOK3", "Q9H2K8", "1.50", "ADP + MG", "TAOK3:Ala164 (DFG-1) vs TAOK2:Gly168; active-site cleft with Mg-ADP", "v5 DecodeME chr12 TAOK3 structure"),
        ("1U5R", "v5_kinase_pdb", "Experimental_XRay", "TAOK2", "Q9UL54", "2.10", "ATP + MG", "TAOK2:Gly168 (DFG-1) vs TAOK3:Ala164; Ste20-like kinase fold", "v5 TAOK2 selectivity counter-structure"),
        ("2GCD", "v5_kinase_pdb", "Experimental_XRay", "TAOK2", "Q9UL54", "2.35", "STU (Staurosporine)", "TAOK2:Gly168 (DFG-1) + Staurosporine hinge H-bonds (105-108)", "v5 TAOK2 inhibitor complex"),
        ("6NZP", "v5_kinase_pdb", "Experimental_XRay", "TYK2_JH2", "P29597", "2.35", "LB7 (Deucravacitinib)", "TYK2 JH2:Ala671 small allosteric pocket (vs Val in JAK1/2/3) accommodates d3-methylamide", "v5 TYK2 positive co-folding benchmark"),
        ("8S9A", "v5_kinase_pdb", "Experimental_XRay", "TYK2_JH2", "P29597", "1.83", "ZSB (Zasocitinib/TAK-279)", "TYK2 JH2:Ala671 ultra-selective allosteric binding mode", "v5 TYK2 Ph3 next-gen structure"),
        ("4L00", "v5_kinase_pdb", "Experimental_XRay", "JAK1_JH2", "P23458", "1.80", "Apo", "JAK1 JH2 bulky Val651 (1:1 structural homolog of TYK2:Ala671) sterically clashes with TYK2 JH2 ligands", "v5 JAK1 selectivity counter-structure"),
        ("8BA3", "v5_kinase_pdb", "Experimental_XRay", "JAK2_JH2", "O60674", "1.40", "Q8U (Bemcentinib)", "JAK2 JH2 bulky Val610 (homolog of TYK2:Ala671) verifying TYK2 allosteric pocket selectivity", "v5 JAK2 selectivity counter-structure"),
        ("3FQS", "v5_kinase_pdb", "Experimental_XRay", "SYK", "P43405", "2.10", "585 (R406/Tamatinib)", "SYK hinge + DFG pocket with R406 (CHEMBL475251); dual SYK/TBK1 template", "v5 SYK/TBK1 dual-target reference"),
        ("6TFP", "v5_kinase_pdb", "Experimental_XRay", "BTK", "Q06187", "2.00", "N6Z (Remibrutinib/LOU064)", "BTK Cys481 covalent + H3 back-pocket (FDA approved CSU RHAPSIDO)", "v5 BTK Tier 1A Remibrutinib"),
        ("5VFI", "v5_kinase_pdb", "Experimental_XRay", "BTK", "Q06187", "1.59", "9AJ (Fenebrutinib/GDC-0853)", "BTK reversible non-covalent H3 back-pocket (spares Cys481; NDA Priority Review)", "v5 BTK Tier 1B Fenebrutinib"),
        ("7L5O", "v5_kinase_pdb", "Experimental_XRay", "BTK", "Q06187", "1.21", "R1L (Rilzabrutinib)", "BTK reversible-covalent Cys481 cyanoacrylamide (WAYRILZ; DDI 2.0/5 caveat)", "v5 BTK Rilzabrutinib reference"),
        # --- 1 v5 experimental human PDE4B PDB ---
        ("4KP6", "v5_pde4b_pdb", "Experimental_XRay", "PDE4B", "Q07343", "1.50", "1S1 + ZN + MG", "PDE4B invariant Gln443 (Q07343:Q615) purine H-bond + Phe446 (F618) clamp + Zn2+/Mg2+ catalytic dyad", "v5 PDE4B_NERANDOMILAST template"),
        # --- 2 AFDB v6 reference models ---
        ("AF-Q14164-F1", "v4_afdb_v6", "AlphaFold_DB_v6", "IKBKE", "Q14164", "NA_model", "Apo_AFDB_v6", "No human IKBKE experimental PDB; aligns Ser91/Tyr88/Ser90/Ser96 against TBK1 4EUU", "v4 IKBKE counter-model"),
        ("AF-Q9H2K8-F1", "v5_afdb_v6", "AlphaFold_DB_v6", "TAOK3", "Q9H2K8", "NA_model", "Apo_AFDB_v6", "Full-length 898 aa TAOK3 model showing coiled-coil C-terminal tail beyond 6BDN kinase core", "v5 TAOK3 full-length model"),
    ]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "structure_id", "inventory_group", "source_type", "target_gene", "uniprot_acc",
        "resolution_A", "ligand_ccd_or_state", "selectivity_pocket_handles", "v5_role",
    ]
    dict_rows = [dict(zip(fieldnames, r)) for r in rows]
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(dict_rows)
    return dict_rows


def _write_cofolding_bundle(
    out_dir: Path,
    *,
    name: str,
    desc: str,
    target: str,
    seq: str,
    smiles: str,
    metal_ccds: list[str] | None = None,
    control_note: str = "",
    msa_free: bool = False,
) -> dict[str, object]:
    metal_ccds = metal_ccds or []
    chain_letters = ["Z", "M", "X", "Y"]

    # 1. AlphaFold 3 JSON (omits empty MSA/templates by default so AF3 data pipeline runs full MSA/templates)
    prot_af3: dict[str, object] = {"id": "A", "sequence": seq}
    if msa_free:
        prot_af3["unpairedMsa"] = f">A\n{seq}\n"
        prot_af3["pairedMsa"] = ""
        prot_af3["templates"] = []
    af3_seqs: list[dict[str, object]] = [
        {"protein": prot_af3},
        {"ligand": {"id": "L", "smiles": smiles}},
    ]
    for idx, ccd in enumerate(metal_ccds):
        af3_seqs.append({"ligand": {"id": chain_letters[idx], "ccdCodes": [ccd]}})

    af3_obj = {
        "name": name,
        "modelSeeds": [42],
        "sequences": af3_seqs,
        "dialect": "alphafold3",
        "version": 1,
    }
    af3_file = out_dir / f"{name}_af3.json"
    af3_file.write_text(json.dumps(af3_obj, indent=2) + "\n", encoding="utf-8")

    # 2. Boltz-2 YAML (omits `msa: empty` by default so `--use_msa_server` generates evolutionary MSAs)
    yaml_lines = [
        "version: 1",
        "sequences:",
        "  - protein:",
        "      id: A",
        f"      sequence: {seq}",
    ]
    if msa_free:
        yaml_lines.append("      msa: empty")
    yaml_lines.extend(
        [
            "  - ligand:",
            "      id: L",
            f"      smiles: '{smiles}'",
        ]
    )
    for idx, ccd in enumerate(metal_ccds):
        yaml_lines.extend(
            [
                "  - ligand:",
                f"      id: {chain_letters[idx]}",
                f"      ccd: {ccd}",
            ]
        )
    boltz2_file = out_dir / f"{name}_boltz2.yaml"
    boltz2_file.write_text("\n".join(yaml_lines) + "\n", encoding="utf-8")

    # 3. Boltz API JSON (omits empty MSA by default so cloud boltz-2.1 computes full MSAs)
    api_prot: dict[str, object] = {"type": "protein", "value": seq, "chain_ids": ["A"]}
    if msa_free:
        api_prot["msa"] = {"type": "empty"}
    api_entities: list[dict[str, object]] = [
        api_prot,
        {"type": "ligand_smiles", "value": smiles, "chain_ids": ["L"]},
    ]
    for idx, ccd in enumerate(metal_ccds):
        api_entities.append({"type": "ligand_ccd", "value": ccd, "chain_ids": [chain_letters[idx]]})

    api_obj = {
        "entities": api_entities,
        "binding": {"type": "ligand_protein_binding", "binder_chain_id": "L"},
    }
    api_file = out_dir / f"{name}_boltz_api.json"
    api_file.write_text(json.dumps(api_obj, indent=2) + "\n", encoding="utf-8")

    return {
        "name": name,
        "target": target,
        "desc": desc,
        "seq_len": len(seq),
        "smiles": smiles,
        "metal_cofactors": metal_ccds,
        "msa_mode": "msa_free_single_seq" if msa_free else "msa_enabled_default",
        "control_note": control_note,
        "af3_json": f"cofolding/{af3_file.name}",
        "boltz2_yaml": f"cofolding/{boltz2_file.name}",
        "boltz_api_json": f"cofolding/{api_file.name}",
    }


def package_cofolding_inputs(data_dir: Path, out_dir: Path, *, msa_free: bool = False) -> list[dict[str, object]]:
    """Build clean relative-path cofolding/ directory with all 9 complexes + 2 controls."""
    v4_seqs = data_dir / "v4" / "drug_design" / "seqs"
    v5 = data_dir / "v5"
    old_manifest = json.loads(
        (v5 / "a4_structures_cofolding" / "cofolding_inputs" / "cofolding_manifest.json").read_text(encoding="utf-8")
    )
    ner_json = json.loads(
        (v5 / "a5_repurposing_levers" / "chembl" / "mol_NERANDOMILAST.json").read_text(encoding="utf-8")
    )
    ner_smiles = ner_json["molecules"][0]["molecule_structures"]["canonical_smiles"]

    grk5_full = _read_fasta_seq(v4_seqs / "GRK5_P34947.fasta")
    grk5_rh_kin = grk5_full[14:543]  # 1-based 15-543 (529 aa, RH + kinase regulatory control)
    pde4b_full = _read_fasta_seq(v5 / "a4_structures_cofolding" / "seqs" / "PDE4B_Q07343.fasta")
    pde4b_cat = pde4b_full[323:667]  # 1-based 324-667 (344 aa catalytic core spanning 4KP6 334-657 +/-10 aa)

    out_dir.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, object]] = []

    for item in old_manifest:
        old_af3 = json.loads(
            (v5 / "a4_structures_cofolding" / "cofolding_inputs" / f"{item['name']}_af3.json").read_text(
                encoding="utf-8"
            )
        )
        seq = old_af3["sequences"][0]["protein"]["sequence"]
        smi = item["smiles"]
        target = item["name"].split("_")[0]
        rec = _write_cofolding_bundle(
            out_dir,
            name=item["name"],
            desc=item["desc"],
            target=target,
            seq=seq,
            smiles=smi,
            control_note="Primary complex" if "TYK2" not in item["name"] else "Positive benchmark vs PDB 6NZP (deuterated d3)",
            msa_free=msa_free,
        )
        manifest.append(rec)

        # Add GRK5 15-543 RH+kinase structural control right beside GRK5 180-520
        if item["name"] == "GRK5_CHEMBL3093260":
            manifest.append(
                _write_cofolding_bundle(
                    out_dir,
                    name="GRK5_RH_KINASE_15_543_CHEMBL3093260",
                    desc="GRK5 RH+Kinase 15-543 + CHEMBL3093260 (full regulatory-helix + kinase control alongside 180-520)",
                    target="GRK5",
                    seq=grk5_rh_kin,
                    smiles=smi,
                    control_note="Structural control: preserves RH-domain packing onto kinase N/C-lobes (15-543 vs 180-520)",
                    msa_free=msa_free,
                )
            )

        # Add isotope-stripped (protiated) TYK2_JH2_DEUCRAVACITINIB control
        if item["name"] == "TYK2_JH2_DEUCRAVACITINIB":
            protiated_smi = smi.replace("[2H]C([2H])([2H])", "C")
            manifest.append(
                _write_cofolding_bundle(
                    out_dir,
                    name="TYK2_JH2_DEUCRAVACITINIB_PROTIATED",
                    desc="TYK2 JH2 575-876 + Deucravacitinib (isotope-stripped protiated SMILES control for AF3/Boltz parsers)",
                    target="TYK2_JH2",
                    seq=seq,
                    smiles=protiated_smi,
                    control_note="Isotope-stripped control: identical heavy-atom pose to 6NZP without [2H] deuterium atoms",
                    msa_free=msa_free,
                )
            )

    # 9th primary complex: PDE4B catalytic domain (Q07343 324-667) + ZN + MG + Nerandomilast (CHEMBL5314532)
    manifest.append(
        _write_cofolding_bundle(
            out_dir,
            name="PDE4B_NERANDOMILAST",
            desc="PDE4B catalytic domain (Q07343 324-667, 4KP6 template) + Zn2+/Mg2+ + Nerandomilast (JASCAYD, FDA approved Oct/Dec 2025)",
            target="PDE4B",
            seq=pde4b_cat,
            smiles=ner_smiles,
            metal_ccds=["ZN", "MG"],
            control_note="9th primary complex: includes catalytic bimetallic ZN + MG ions; PrecisionLife PDE4B combinatorial genetics (PMID:42015188)",
            msa_free=msa_free,
        )
    )

    (out_dir / "cofolding_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    readme_md = """# Preclinical Co-Folding Input Blueprints (v5.0 — 9 Primary Complexes + 2 Controls)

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
"""
    (out_dir / "README.md").write_text(readme_md.strip() + "\n", encoding="utf-8")
    return manifest


def render_pymol_pockets(data_dir: Path, pymol_out_dir: Path) -> list[Path]:
    """Render 6 crisp ray-traced 3D pocket comparison PNGs + .pse sessions via headless PyMOL."""
    os.environ["PYOPENGL_PLATFORM"] = "osmesa"
    import pymol

    pymol.pymol_argv = ["pymol", "-cq"]
    pymol.finish_launching()
    from pymol import cmd

    v4_pdb = data_dir / "v4" / "drug_design" / "pdb" / "structures"
    v5_t3 = data_dir / "v5" / "a1_taok3" / "pdb"
    v5_a4 = data_dir / "v5" / "a4_structures_cofolding" / "pdb"

    pymol_out_dir.mkdir(parents=True, exist_ok=True)
    rendered: list[Path] = []

    def _setup_scene() -> None:
        cmd.reinitialize()
        cmd.bg_color("white")
        cmd.set("ray_opaque_background", 1)
        cmd.set("antialias", 2)
        cmd.set("orthoscopic", 1)
        cmd.set("cartoon_fancy_helices", 1)
        cmd.set("cartoon_transparency", 0.35)
        cmd.set("stick_radius", 0.22)
        cmd.set("dash_gap", 0.25)
        cmd.set("dash_width", 2.5)
        cmd.set("label_size", 18)
        cmd.set("label_color", "black")
        cmd.set("label_outline_color", "white")

    def _finish(stem: str) -> None:
        png_p = pymol_out_dir / f"{stem}.png"
        pse_p = pymol_out_dir / f"{stem}.pse"
        cmd.png(str(png_p), width=1100, height=820, dpi=220, ray=1)
        cmd.save(str(pse_p))
        rendered.append(png_p)
        print(f"PYMOL RENDERED: {png_p.name} ({png_p.stat().st_size:,} bytes)", flush=True)

    # 1. GRK5 (8UAP, covalent Cys474 + Glu315) vs GRK2 (3V5W, Paroxetine, Ala321/Ala479/Ala480)
    _setup_scene()
    cmd.load(str(v4_pdb / "pdb_00008uap.cif.gz"), "grk5")
    cmd.load(str(v4_pdb / "pdb_00003v5w.cif.gz"), "grk2")
    assert cmd.count_atoms("grk5") > 0 and cmd.count_atoms("grk2") > 0
    cmd.remove("solvent")
    cmd.remove("not (grk5 and chain A) and grk5 and polymer")
    cmd.remove("not (grk2 and chain A) and grk2 and polymer")
    cmd.super("grk2 and chain A and polymer", "grk5 and chain A and polymer")
    cmd.hide("everything")
    cmd.show("cartoon", "polymer")
    cmd.color("marine", "grk5 and polymer")
    cmd.color("lightorange", "grk2 and polymer")
    cmd.show("sticks", "grk5 and resn W2T")
    cmd.color("cyan", "grk5 and resn W2T and elem C")
    cmd.show("sticks", "grk2 and resn 8PR")
    cmd.color("tv_yellow", "grk2 and resn 8PR and elem C")
    cmd.show("sticks", "grk5 and chain A and resi 315+474+264")
    cmd.color("deepblue", "grk5 and chain A and resi 315+474+264 and elem C")
    cmd.show("sticks", "grk2 and chain A and resi 321+479+480+272")
    cmd.color("firebrick", "grk2 and chain A and resi 321+479+480+272 and elem C")
    cmd.zoom("grk5 and (resn W2T or (chain A and resi 315+474))", buffer=5.5)
    cmd.turn("y", 25)
    cmd.turn("x", -15)
    _finish("pocket_01_GRK5_vs_GRK2")

    # 2. TBK1 experimental co-crystals (4EUU BX-795 + 4IM0 1FV, CC0 1.0) highlighting Cys91/Phe88/Pro90/Thr96
    #    (strictly experimental RCSB PDB coordinates so Fig12 remains 100% CC BY-SA 3.0 with ZERO AlphaFold DB inputs)
    _setup_scene()
    cmd.load(str(v4_pdb / "pdb_00004euu.cif.gz"), "tbk1_bx7")
    cmd.load(str(v4_pdb / "pdb_00004im0.cif.gz"), "tbk1_1fv")
    assert cmd.count_atoms("tbk1_bx7") > 0 and cmd.count_atoms("tbk1_1fv") > 0
    cmd.remove("solvent")
    cmd.remove("tbk1_bx7 and not chain A")
    cmd.remove("tbk1_1fv and not chain A")
    cmd.super("tbk1_1fv and chain A and polymer", "tbk1_bx7 and chain A and polymer")
    cmd.hide("everything")
    cmd.show("cartoon", "polymer")
    cmd.color("teal", "tbk1_bx7 and polymer")
    cmd.color("paleyellow", "tbk1_1fv and polymer")
    cmd.show("sticks", "tbk1_bx7 and resn BX7")
    cmd.color("gold", "tbk1_bx7 and resn BX7 and elem C")
    cmd.show("sticks", "tbk1_1fv and resn 1FV")
    cmd.color("salmon", "tbk1_1fv and resn 1FV and elem C")
    cmd.show("sticks", "tbk1_bx7 and chain A and resi 88+90+91+96")
    cmd.color("forest", "tbk1_bx7 and chain A and resi 88+90+91+96 and elem C")
    cmd.zoom("tbk1_bx7 and (resn BX7 or (chain A and resi 88+90+91+96))", buffer=5.0)
    cmd.turn("y", -20)
    cmd.turn("x", 15)
    _finish("pocket_02_TBK1_vs_IKBKE")

    # 3. CSNK1D (6RCG, SR-3029 K0E, Thr67/Arg69) vs CSNK1E (4HNI, PF-4800567 16W, Ser67/Lys69)
    _setup_scene()
    cmd.load(str(v4_pdb / "pdb_00006rcg.cif.gz"), "ck1d")
    cmd.load(str(v4_pdb / "pdb_00004hni.cif.gz"), "ck1e")
    assert cmd.count_atoms("ck1d") > 0 and cmd.count_atoms("ck1e") > 0
    cmd.remove("solvent")
    cmd.remove("ck1d and not (chain A or resn K0E)")
    cmd.remove("ck1e and not (chain A or resn 16W)")
    cmd.super("ck1e and chain A and polymer", "ck1d and chain A and polymer")
    cmd.hide("everything")
    cmd.show("cartoon", "polymer")
    cmd.color("slate", "ck1d and polymer")
    cmd.color("wheat", "ck1e and polymer")
    cmd.show("sticks", "ck1d and resn K0E")
    cmd.color("cyan", "ck1d and resn K0E and elem C")
    cmd.show("sticks", "ck1e and resn 16W")
    cmd.color("brightorange", "ck1e and resn 16W and elem C")
    cmd.show("sticks", "ck1d and chain A and resi 67+69+82+85")
    cmd.color("blue", "ck1d and chain A and resi 67+69+82+85 and elem C")
    cmd.show("sticks", "ck1e and chain A and resi 67+69+55")
    cmd.color("ruby", "ck1e and chain A and resi 67+69+55 and elem C")
    cmd.zoom("ck1d and (resn K0E or (chain A and resi 67+69+85))", buffer=5.0)
    cmd.turn("y", 30)
    _finish("pocket_03_CSNK1D_vs_CSNK1E")

    # 4. TAOK3 (6BDN, ADP + MG, Ala164 DFG-1) vs TAOK2 (2GCD, Staurosporine STU, Gly168 DFG-1)
    _setup_scene()
    cmd.load(str(v5_t3 / "pdb_00006bdn.cif.gz"), "taok3")
    cmd.load(str(v5_t3 / "pdb_00002gcd.cif.gz"), "taok2")
    assert cmd.count_atoms("taok3") > 0 and cmd.count_atoms("taok2") > 0
    cmd.remove("solvent")
    cmd.remove("taok3 and not chain A")
    cmd.remove("taok2 and not chain A")
    cmd.super("taok2 and chain A and polymer", "taok3 and chain A and polymer")
    cmd.hide("everything")
    cmd.show("cartoon", "polymer")
    cmd.color("tv_blue", "taok3 and polymer")
    cmd.color("paleyellow", "taok2 and polymer")
    cmd.show("sticks", "taok3 and resn ADP")
    cmd.color("aquamarine", "taok3 and resn ADP and elem C")
    cmd.show("spheres", "taok3 and resn MG")
    cmd.set("sphere_scale", 0.45, "taok3 and resn MG")
    cmd.color("lime", "taok3 and resn MG")
    cmd.show("sticks", "taok2 and resn STU")
    cmd.color("magenta", "taok2 and resn STU and elem C")
    cmd.show("sticks", "taok3 and chain A and resi 164+165+108")
    cmd.color("blue", "taok3 and chain A and resi 164+165+108 and elem C")
    cmd.show("sticks", "taok2 and chain A and resi 168+169")
    cmd.color("firebrick", "taok2 and chain A and resi 168+169 and elem C")
    cmd.zoom("taok3 and (resn ADP or (chain A and resi 164+165))", buffer=5.2)
    cmd.turn("y", -25)
    cmd.turn("x", 10)
    _finish("pocket_04_TAOK3_vs_TAOK2")

    # 5. TYK2 JH2 (6NZP, Deucravacitinib LB7, Ala671) vs JAK1 JH2 (4L00, apo, bulky Val651)
    _setup_scene()
    cmd.load(str(v5_a4 / "pdb_00006nzp.cif.gz"), "tyk2")
    cmd.load(str(v5_a4 / "pdb_00004l00.cif.gz"), "jak1")
    assert cmd.count_atoms("tyk2") > 0 and cmd.count_atoms("jak1") > 0
    cmd.remove("solvent")
    cmd.remove("tyk2 and not chain A")
    cmd.remove("jak1 and not chain A")
    cmd.super("jak1 and chain A and polymer", "tyk2 and chain A and polymer")
    cmd.hide("everything")
    cmd.show("cartoon", "polymer")
    cmd.color("deeppurple", "tyk2 and polymer")
    cmd.color("lightpink", "jak1 and polymer")
    cmd.show("sticks", "tyk2 and resn LB7")
    cmd.color("brightorange", "tyk2 and resn LB7 and elem C")
    cmd.show("sticks", "tyk2 and chain A and resi 671+670+668+694")
    cmd.color("violetpurple", "tyk2 and chain A and resi 671+670+668+694 and elem C")
    cmd.show("sticks", "jak1 and chain A and resi 651+650+648")
    cmd.color("firebrick", "jak1 and chain A and resi 651+650+648 and elem C")
    cmd.zoom("tyk2 and (resn LB7 or (chain A and resi 671))", buffer=5.0)
    cmd.turn("y", 20)
    cmd.turn("x", -10)
    _finish("pocket_05_TYK2_vs_JAK1_JH2")

    # 6. PDE4B (4KP6, 1.50 A, 1S1 + ZN + MG, Gln443/Phe446 catalytic clamp)
    _setup_scene()
    cmd.load(str(v5_a4 / "pdb_00004kp6.cif.gz"), "pde4b")
    assert cmd.count_atoms("pde4b") > 0
    cmd.remove("solvent")
    cmd.remove("pde4b and resn EDO")
    cmd.hide("everything")
    cmd.show("cartoon", "pde4b and chain A")
    cmd.color("palegreen", "pde4b and chain A")
    cmd.show("sticks", "pde4b and resn 1S1")
    cmd.color("tv_orange", "pde4b and resn 1S1 and elem C")
    cmd.show("spheres", "pde4b and (resn ZN or resn MG)")
    cmd.set("sphere_scale", 0.50, "pde4b and (resn ZN or resn MG)")
    cmd.color("slate", "pde4b and resn ZN")
    cmd.color("lime", "pde4b and resn MG")
    cmd.show("sticks", "pde4b and chain A and resi 443+446+411+233+347")
    cmd.color("forest", "pde4b and chain A and resi 443+446+411+233+347 and elem C")
    cmd.zoom("pde4b and (resn 1S1 or resn ZN or resn MG or (chain A and resi 443+446))", buffer=5.2)
    cmd.turn("y", -20)
    cmd.turn("x", 15)
    _finish("pocket_06_PDE4B_4KP6")

    cmd.quit()
    return rendered


def main() -> int:
    parser = argparse.ArgumentParser(description="v5.0 Track A4: PDB Inventory, Co-Folding Blueprints & PyMOL Renders")
    parser.add_argument("--data-dir", type=Path, default=_default_data_dir(), help="Root data directory containing v4/ and v5/")
    parser.add_argument("--render-pymol", action="store_true", help="Render 6 ray-traced 3D pocket PNGs + .pse via PyMOL")
    parser.add_argument("--pymol-out", type=Path, default=None, help="Output directory for PyMOL PNGs/.pse")
    parser.add_argument("--msa-free", action="store_true", help="Emit single-sequence msa:empty files for CPU-only runs")
    args = parser.parse_args()

    inv = build_pdb_inventory_csv(REPO_ROOT / "results/v5/MECFS_v5_Structural_PDB_Inventory_and_Pockets.csv")
    man = package_cofolding_inputs(args.data_dir, REPO_ROOT / "cofolding", msa_free=args.msa_free)
    print(f"Track A4 core complete: {len(inv)} structures (21 PDBs + 2 AFDB v6), {len(man)} cofolding bundles", flush=True)

    if args.render_pymol:
        out_dir = args.pymol_out or (args.data_dir / "v5" / "a4_structures_cofolding" / "pymol")
        render_pymol_pockets(args.data_dir, out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
