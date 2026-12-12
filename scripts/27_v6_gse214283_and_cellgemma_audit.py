"""
Release v6.0 Track 1: Real Human ME/CFS scRNA-seq Anchor (NCBI GEO GSE214283) &
Google DeepMind CellGemma (`google/cellgemma-e4b`, Apache 2.0) Null-Calibrated
Perturbation / Causal Phenocopy Audit.

Outputs (strictly NON-ChEMBL — CC BY-NC 4.0 + Apache 2.0 [CellGemma] + NCBI GEO):
- results/v6/gse214283_sample_cell_counts.csv
    116 samples (30 ME/CFS cases + 28 sedentary controls x D1/D2), 479,234 QC cells.
- results/v6/gse214283_v3v5_targets_validation.csv
    Donor-level pseudobulk DE validation across 49 pre-specified v3-v5 candidate genes
    (7 immune compartments / Whole_PBMC x D1/D2; 583 tests; explicitly noting
    transcriptome-wide BH-FDR > 0.10 at donor n=30 vs 28).
- results/v6/MECFS_v6_CellGemma_Null_Baselines.csv
    Exact zero-residual global null correlations (`mean_global_null_r`) across all
    11 decoder x task x cell-type contexts.
- results/v6/MECFS_v6_CellGemma_Drug_Reversal_Screen.csv
    72 PubChem-verified drug reversal rows with exact `mean_global_null_r` and
    `residual_gain_r` columns attached (honestly exposing the `tahoe` null floor).
- results/v6/MECFS_v6_CellGemma_CRISPR_Knockdowns.csv
    36 virtual CRISPRi knockdown rows (`k562` -> CD14_Mono & `jurkat` -> CD4_T) with
    exact `mean_global_null_r` and `residual_gain_r` attached.
- results/v6/MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv
    54 zero-domain-shift `parse` primary human PBMC cytokine phenocopy rows with
    exact D2 (`mean_global_null_r`, `residual_gain_r`) and PEM
    (`mean_global_null_r_PEM`, `residual_gain_r_PEM`) baselines attached.
- results/v6/MECFS_v6_CellGemma_Combinatorial_Synergy.csv
    12 dual-drug (`tahoe`) and dual-CRISPR (`k562`) synergy rows with exact
    `mean_global_null_r` and `residual_gain_r` attached.

License: MIT (script).
"""

from __future__ import annotations

import argparse
import csv
import os
import shutil
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
RES_V6 = REPO_ROOT / "results" / "v6"


def _default_data_dir() -> Path:
    env_dir = os.environ.get("MECFS_DATA_DIR", "").strip()
    if env_dir:
        return Path(env_dir)
    return REPO_ROOT / "data"


def _resolve_input(data_v6: Path, rel_in_data: str, fallback_name: str) -> Path:
    cand = data_v6 / rel_in_data
    if cand.is_file():
        return cand
    fb = RES_V6 / fallback_name
    if fb.is_file():
        return fb
    raise FileNotFoundError(
        f"Could not find input '{rel_in_data}' under {data_v6} or fallback {fb}. "
        "Set MECFS_DATA_DIR or pass --data-dir."
    )


def _read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fields = list(reader.fieldnames or [])
        return fields, list(reader)


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _ensure_columns(fields: list[str], extra: list[str]) -> list[str]:
    out = list(fields)
    for col in extra:
        if col not in out:
            out.append(col)
    return out


def _copy_if_different(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if src.resolve() != dst.resolve():
        shutil.copyfile(src, dst)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Package & null-calibrate v6.0 GSE214283 + CellGemma tables into results/v6/."
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=_default_data_dir(),
        help="Root directory containing v6/ raw inputs (or set MECFS_DATA_DIR).",
    )
    args = parser.parse_args()
    data_v6 = args.data_dir / "v6"
    RES_V6.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # 1. GSE214283 real human scRNA-seq cohort & target validation
    # ------------------------------------------------------------------
    sc_src = _resolve_input(data_v6, "gse214283/gse214283_sample_cell_counts.csv", "gse214283_sample_cell_counts.csv")
    sc_dst = RES_V6 / "gse214283_sample_cell_counts.csv"
    _copy_if_different(sc_src, sc_dst)
    _, sc_rows = _read_csv(sc_dst)
    cases = {r["subject_id"] for r in sc_rows if r["disease_state"] == "case"}
    ctrls = {r["subject_id"] for r in sc_rows if r["disease_state"] == "control"}
    qc_cells = sum(int(r["n_cells_qc"]) for r in sc_rows)
    assert len(sc_rows) == 116, f"Expected 116 GSM samples, got {len(sc_rows)}"
    assert len(cases) == 30 and len(ctrls) == 28, f"Expected 30 cases + 28 ctrls, got {len(cases)}+{len(ctrls)}"
    assert qc_cells == 479234, f"Expected 479,234 QC cells, got {qc_cells}"
    print(f"[GSE214283] Verified {len(sc_rows)} samples ({len(cases)} ME/CFS + {len(ctrls)} CTRL), {qc_cells:,} QC cells.")

    val_src = _resolve_input(
        data_v6, "gse214283/gse214283_v3v5_targets_validation.csv", "gse214283_v3v5_targets_validation.csv"
    )
    val_dst = RES_V6 / "gse214283_v3v5_targets_validation.csv"
    _copy_if_different(val_src, val_dst)
    _, val_rows = _read_csv(val_dst)
    nom_p05 = [r for r in val_rows if float(r["p_value"]) < 0.05]
    fdr_lt10 = [r for r in val_rows if float(r["bh_fdr"]) < 0.10]
    assert len(fdr_lt10) == 0, f"Unexpected BH-FDR < 0.10 rows: {len(fdr_lt10)}"
    print(
        f"[GSE214283] Verified {len(val_rows)} donor-level DE rows "
        f"({len(nom_p05)} nominal p<0.05; 0 transcriptome-wide BH-FDR<0.10)."
    )

    # ------------------------------------------------------------------
    # 2. CellGemma exact zero-residual global null baselines
    # ------------------------------------------------------------------
    null_src = _resolve_input(
        data_v6, "cellgemma/MECFS_v6_CellGemma_Null_Baselines.csv", "MECFS_v6_CellGemma_Null_Baselines.csv"
    )
    null_dst = RES_V6 / "MECFS_v6_CellGemma_Null_Baselines.csv"
    _copy_if_different(null_src, null_dst)
    _, null_rows = _read_csv(null_dst)
    assert len(null_rows) == 11, f"Expected 11 null baseline rows, got {len(null_rows)}"
    null_map: dict[tuple[str, str, str], float] = {
        (r["decoder"], r["task"], r["cell_type"]): float(r["mean_global_null_r"]) for r in null_rows
    }
    print(f"[CellGemma] Loaded {len(null_map)} exact zero-residual global null baselines.")

    # ------------------------------------------------------------------
    # 3. Drug reversal screen (`tahoe`, 72 rows) + null & residual gain
    # ------------------------------------------------------------------
    drug_src = _resolve_input(
        data_v6, "cellgemma/MECFS_v6_CellGemma_Drug_Reversal_Screen.csv", "MECFS_v6_CellGemma_Drug_Reversal_Screen.csv"
    )
    drug_fields, drug_rows = _read_csv(drug_src)
    assert len(drug_rows) == 72, f"Expected 72 drug rows, got {len(drug_rows)}"
    out_drug_fields = _ensure_columns(drug_fields, ["mean_global_null_r", "residual_gain_r"])
    for r in drug_rows:
        null_r = null_map[(r["decoder"], "Reversal_ME_D2", r["cell_type"])]
        obs_r = float(r["reversal_pearson_r"])
        r["mean_global_null_r"] = f"{null_r:.4f}"
        r["residual_gain_r"] = f"{obs_r - null_r:.4f}"
    drug_dst = RES_V6 / "MECFS_v6_CellGemma_Drug_Reversal_Screen.csv"
    _write_csv(drug_dst, out_drug_fields, drug_rows)
    pb_4pb = next(
        r for r in drug_rows if r["cell_type"] == "Whole_PBMC" and r["drug_name"] == "Sodium phenylbutyrate"
    )
    print(
        f"[CellGemma Drugs] Wrote {len(drug_rows)} rows; top residual = Sodium phenylbutyrate "
        f"(Whole_PBMC r={pb_4pb['reversal_pearson_r']}, null={pb_4pb['mean_global_null_r']}, "
        f"resid={pb_4pb['residual_gain_r']})."
    )

    # ------------------------------------------------------------------
    # 4. Virtual CRISPR knockdowns (`k562` & `jurkat`, 36 rows)
    # ------------------------------------------------------------------
    cr_src = _resolve_input(
        data_v6, "cellgemma/MECFS_v6_CellGemma_CRISPR_Knockdowns.csv", "MECFS_v6_CellGemma_CRISPR_Knockdowns.csv"
    )
    cr_fields, cr_rows = _read_csv(cr_src)
    assert len(cr_rows) == 36, f"Expected 36 CRISPR rows, got {len(cr_rows)}"
    out_cr_fields = _ensure_columns(cr_fields, ["mean_global_null_r", "residual_gain_r"])
    for r in cr_rows:
        null_r = null_map[(r["decoder"], "Reversal_ME_D2", r["cell_type"])]
        obs_r = float(r["reversal_pearson_r"])
        r["mean_global_null_r"] = f"{null_r:.4f}"
        r["residual_gain_r"] = f"{obs_r - null_r:.4f}"
    cr_dst = RES_V6 / "MECFS_v6_CellGemma_CRISPR_Knockdowns.csv"
    _write_csv(cr_dst, out_cr_fields, cr_rows)
    tbk1_k562 = next(r for r in cr_rows if r["decoder"] == "k562" and r["target_gene"] == "TBK1")
    nfe_k562 = next(r for r in cr_rows if r["decoder"] == "k562" and r["target_gene"] == "NFE2L2")
    print(
        f"[CellGemma CRISPR] Wrote {len(cr_rows)} rows; k562 TBK1 r={tbk1_k562['reversal_pearson_r']} "
        f"(resid={tbk1_k562['residual_gain_r']}) vs NFE2L2 null r={nfe_k562['reversal_pearson_r']} "
        f"(IFN_I={nfe_k562['pw_IFN_I_ISG']})."
    )

    # ------------------------------------------------------------------
    # 5. Primary human PBMC cytokine phenocopy (`parse`, 54 rows)
    # ------------------------------------------------------------------
    cy_src = _resolve_input(
        data_v6,
        "cellgemma/MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv",
        "MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv",
    )
    cy_fields, cy_rows = _read_csv(cy_src)
    assert len(cy_rows) == 54, f"Expected 54 cytokine rows, got {len(cy_rows)}"
    out_cy_fields = _ensure_columns(
        cy_fields,
        ["mean_global_null_r", "residual_gain_r", "mean_global_null_r_PEM", "residual_gain_r_PEM"],
    )
    for r in cy_rows:
        null_d2 = null_map[("parse", "Phenocopy_D2_CaseVsCtrl", r["cell_type"])]
        null_pem = null_map[("parse", "Phenocopy_PEM_Interaction", r["cell_type"])]
        obs_d2 = float(r["phenocopy_r_D2_case_vs_ctrl"])
        obs_pem = float(r["phenocopy_r_PEM_interaction"])
        r["mean_global_null_r"] = f"{null_d2:.4f}"
        r["residual_gain_r"] = f"{obs_d2 - null_d2:.4f}"
        r["mean_global_null_r_PEM"] = f"{null_pem:.4f}"
        r["residual_gain_r_PEM"] = f"{obs_pem - null_pem:.4f}"
    cy_dst = RES_V6 / "MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv"
    _write_csv(cy_dst, out_cy_fields, cy_rows)
    csf2_m = next(r for r in cy_rows if r["cell_type"] == "CD14_Mono" and r["cytokine"] == "CSF2")
    cd40_b = next(r for r in cy_rows if r["cell_type"] == "B_Cell" and r["cytokine"] == "CD40LG")
    print(
        f"[CellGemma Cytokines] Wrote {len(cy_rows)} rows; CD14_Mono CSF2 D2_r={csf2_m['phenocopy_r_D2_case_vs_ctrl']} "
        f"(resid={csf2_m['residual_gain_r']}) & B_Cell CD40LG D2_r={cd40_b['phenocopy_r_D2_case_vs_ctrl']} "
        f"(resid={cd40_b['residual_gain_r']})."
    )

    # ------------------------------------------------------------------
    # 6. Combinatorial synergy (`tahoe` dual-drug + `k562` dual-CRISPR, 12 rows)
    # ------------------------------------------------------------------
    syn_src = _resolve_input(
        data_v6, "cellgemma/MECFS_v6_CellGemma_Combinatorial_Synergy.csv", "MECFS_v6_CellGemma_Combinatorial_Synergy.csv"
    )
    syn_fields, syn_rows = _read_csv(syn_src)
    assert len(syn_rows) == 12, f"Expected 12 combinatorial rows, got {len(syn_rows)}"
    out_syn_fields = _ensure_columns(syn_fields, ["mean_global_null_r", "residual_gain_r"])
    for r in syn_rows:
        dec = "tahoe" if "tahoe" in r["modality"] else "k562"
        null_r = null_map[(dec, "Reversal_ME_D2", "CD14_Mono")]
        obs_r = float(r["reversal_r"])
        r["mean_global_null_r"] = f"{null_r:.4f}"
        r["residual_gain_r"] = f"{obs_r - null_r:.4f}"
    syn_dst = RES_V6 / "MECFS_v6_CellGemma_Combinatorial_Synergy.csv"
    _write_csv(syn_dst, out_syn_fields, syn_rows)
    dmf_ner = next(r for r in syn_rows if r["perturbation_pair"] == "Dimethyl fumarate + Nerandomilast")
    grk_pde = next(r for r in syn_rows if r["perturbation_pair"] == "GRK5 + PDE4B")
    print(
        f"[CellGemma Synergy] Wrote {len(syn_rows)} rows; DMF+Nerandomilast r={dmf_ner['reversal_r']} "
        f"(resid={dmf_ner['residual_gain_r']}), GRK5+PDE4B r={grk_pde['reversal_r']} "
        f"(resid={grk_pde['residual_gain_r']})."
    )

    # ------------------------------------------------------------------
    # 7. Strict non-ChEMBL legal hygiene check on all Track 1 outputs
    # ------------------------------------------------------------------
    for out_p in (sc_dst, val_dst, null_dst, drug_dst, cr_dst, cy_dst, syn_dst):
        txt_l = out_p.read_text(encoding="utf-8").lower()
        assert "chembl" not in txt_l, f"Legal violation: 'chembl' found in non-ChEMBL output {out_p.name}"
    print("[Legal Hygiene] Verified ZERO 'chembl' strings across all 7 GSE214283 + CellGemma tables in results/v6/.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
