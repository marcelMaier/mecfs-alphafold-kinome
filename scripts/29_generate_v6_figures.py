"""
Generate all 3 Publication-Grade 300-DPI Figures (Fig 13 - Fig 15) for ME/CFS v6.0.

Strict Multi-License Segregation:
- Fig13_GSE214283_and_CellGemma_Perturbation_Audit.png (NON-ChEMBL — CC BY-NC 4.0 + Apache 2.0 + NCBI GEO)
    Real GSE214283 479,234-cell target validation, zero-domain-shift `parse` primary human PBMC
    cytokine phenocopy (CSF2/TNFSF13B/OSM/CD40LG vs IL10/TGFB1), `k562`/`jurkat` virtual CRISPRi
    knockdowns + dual-CRISPR synergy vs NFE2L2 null & IFN-I storm, and honest `tahoe` cancer-line
    drug-reversal null-floor calibration (DMF + Nerandomilast synergy & Sodium phenylbutyrate).
- Fig14_Boltz2_3D_Structures_Affinity_and_TAOK3_Screen.png (NON-ChEMBL — CC BY-NC 4.0 + MIT Boltz-2)
    Three ray-traced PyMOL 3D Boltz-2 validation panels (6NZP 0.723 A overlay; PDE4B Leu674 3.17 A
    vs PDE4D Gln730 7.90 A CR3 shift + Zn/Mg; BTK Remibrutinib Cys481 2.76 A vs Fenebrutinib
    Tyr551 3.50 A) + TAOK3 approved-drug dual-head scatter (`affinity_prob_binder` vs `pred_pIC50`)
    and non-ChEMBL calibration inset (ZERO ChEMBL data points plotted).
- Fig15_ADMET_AI_Safety_and_ChEMBL_Selectivity_Audit.png (STRICTLY SEGREGATED CC BY-SA 3.0)
    MIT ADMET-AI DrugBank-percentile safety heatmap across approved clinical benchmarks and
    segregated ChEMBL leads + Boltz-2 ChEMBL 6-pair isoform selectivity comparison including
    reversed CSNK1E>CSNK1D control PF-4800567 and honest dynamic-range compression caveat
    (ZERO AlphaFold, ZERO AlphaGenome, ZERO CellGemma outputs).

License: MIT (script).
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = REPO_ROOT / "figures"
RES_V6 = REPO_ROOT / "results" / "v6"
RES_V6_SA = REPO_ROOT / "results" / "v6_cc_by_sa_chembl"

# Okabe-Ito colorblind-safe palette (consistent with v3-v5)
C_NAVY = "#0B4F6C"
C_BLUE = "#0072B2"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_VERMIL = "#D55E00"
C_RED = "#B91C1C"
C_PURPLE = "#7E22CE"
C_SLATE = "#64748B"
C_DARK = "#0F172A"
C_LIGHT = "#F1F5F9"


def set_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.6,
            "axes.titlesize": 10.0,
            "axes.labelsize": 9.0,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "legend.fontsize": 7.6,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "axes.grid": True,
            "grid.alpha": 0.24,
            "grid.linestyle": "--",
        }
    )


def clean_spines(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.9)
    ax.spines["bottom"].set_linewidth(0.9)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


# =====================================================================
# Figure 13: GSE214283 (479,234 QC cells) & CellGemma Perturbation Audit
# =====================================================================
def generate_fig13() -> Path:
    val_rows = read_csv(RES_V6 / "gse214283_v3v5_targets_validation.csv")
    cyto_rows = read_csv(RES_V6 / "MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv")
    cr_rows = read_csv(RES_V6 / "MECFS_v6_CellGemma_CRISPR_Knockdowns.csv")
    drug_rows = read_csv(RES_V6 / "MECFS_v6_CellGemma_Drug_Reversal_Screen.csv")
    syn_rows = read_csv(RES_V6 / "MECFS_v6_CellGemma_Combinatorial_Synergy.csv")

    fig = plt.figure(figsize=(16.6, 11.6), facecolor="white")
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.05, 1.05], height_ratios=[1.0, 1.04], wspace=0.42, hspace=0.35)

    # ------------------------------------------------------------------
    # Panel A: Real Human ME/CFS scRNA-seq Anchor (GSE214283, 479,234 QC cells)
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    clean_spines(ax_a)

    val_idx = {(r["cell_type"], r["day"], r["gene"]): r for r in val_rows}
    curated_a = [
        ("Whole_PBMC", "D1", "S100A8", "Whole PBMC D1: S100A8"),
        ("Whole_PBMC", "D1", "S100A9", "Whole PBMC D1: S100A9"),
        ("Platelet", "D1", "ISG15", "Platelet D1: ISG15"),
        ("CD14_Mono", "D2", "TNF", "CD14 Mono D2: TNF"),
        ("B_Cell", "D2", "CD22", "B Cell D2: CD22"),
        ("Platelet", "D1", "ATG13", "Platelet D1: ATG13"),
        ("B_Cell", "D2", "BTK", "B Cell D2: BTK"),
        ("CD14_Mono", "D2", "ADRB2", "CD14 Mono D2: ADRB2"),
        ("Whole_PBMC", "D2", "CCR2", "Whole PBMC D2: CCR2"),
        ("Whole_PBMC", "D2", "GRK5", "Whole PBMC D2: GRK5"),
        ("NK", "D1", "CSNK1D", "NK D1: CSNK1D"),
        ("Platelet", "D1", "WASF3", "Platelet D1: WASF3"),
        ("Platelet", "D1", "HMOX1", "Platelet D1: HMOX1"),
    ]
    labels_a, deltas_a, pvals_a, cols_a = [], [], [], []
    for ct, day, g, lbl in curated_a:
        r = val_idx[(ct, day, g)]
        d = float(r["delta_log1p"])
        p = float(r["p_value"])
        labels_a.append(lbl)
        deltas_a.append(d)
        pvals_a.append(p)
        cols_a.append(C_VERMIL if d > 0 else C_BLUE)

    ya = np.arange(len(labels_a))
    ax_a.barh(ya, deltas_a, color=cols_a, height=0.62, edgecolor="white", zorder=3)
    ax_a.axvline(0.0, color=C_DARK, lw=0.9, zorder=4)
    for idx_i, (d, p) in enumerate(zip(deltas_a, pvals_a)):
        if d >= 0:
            ax_a.text(d + 0.008, idx_i, f"+{d:.3f} (p={p:.4f})", va="center", ha="left", fontsize=7.2, color=C_DARK, fontweight="bold" if p < 0.005 else "normal")
        else:
            ax_a.text(d - 0.008, idx_i, f"{d:.3f} (p={p:.4f})", va="center", ha="right", fontsize=7.2, color=C_DARK)

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(labels_a, fontsize=7.6)
    ax_a.invert_yaxis()
    ax_a.set_xlim(-0.24, 0.39)
    ax_a.set_xlabel("Donor-Level Pseudobulk Δ log1p Expression (ME/CFS − CTRL)")
    ax_a.set_title("A. Real GSE214283 scRNA-seq Validation (479,234 QC Cells; 30 ME vs 28 CTRL)", fontweight="bold", pad=8)
    ax_a.text(
        0.98,
        0.04,
        "Honest Statistical Note (Vu et al. 2024, PMID:38232699):\n"
        "• 27 nominal p < 0.05 hits across 49 v3–v5 targets\n"
        "• 0 genes survive transcriptome-wide BH-FDR < 0.10\n"
        "  at donor n = 30 vs 28 (strict donor-level pseudobulk)",
        transform=ax_a.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.9,
        bbox=dict(boxstyle="round,pad=0.30", fc="#FFFBEB", ec=C_ORANGE, lw=0.8),
        zorder=5,
    )

    # ------------------------------------------------------------------
    # Panel B: Primary Human PBMC Cytokine Phenocopy (`parse`, D2)
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    clean_spines(ax_b)

    cy_idx = {(r["cell_type"], r["cytokine"]): r for r in cyto_rows}
    sel_mono = ["CSF2", "TNFSF13B", "OSM", "CD40LG", "IL1B", "IFNB1", "TGFB1", "IL10", "IFNG"]
    sel_bcell = ["CD40LG", "IFNG", "TNF", "IL6", "IL10", "TGFB1"]

    y_pos_b = []
    y_lbl_b = []
    vals_b = []
    cols_b = []
    ann_b = []

    y_cursor = 0.0
    for cy in sel_mono:
        r = cy_idx[("CD14_Mono", cy)]
        v = float(r["phenocopy_r_D2_case_vs_ctrl"])
        fdr = float(r["phenocopy_fdr_D2"])
        res = float(r["residual_gain_r"])
        y_pos_b.append(y_cursor)
        y_lbl_b.append(f"Mono: {cy}" + (" (GM-CSF)" if cy == "CSF2" else " (BAFF)" if cy == "TNFSF13B" else " [ctrl]" if cy in ("IL10", "TGFB1") else ""))
        vals_b.append(v)
        if cy in ("IL10", "TGFB1"):
            cols_b.append(C_SLATE)
        elif cy in ("CSF2", "TNFSF13B", "OSM"):
            cols_b.append(C_VERMIL if cy == "CSF2" else C_ORANGE)
        else:
            cols_b.append(C_BLUE if v >= 0 else "#94A3B8")
        star = f" FDR={fdr:.3f}" if fdr < 0.08 else ""
        ann_b.append(f"{v:+.3f} (Δ{res:+.2f}){star}")
        y_cursor += 1.0

    divider_y = y_cursor - 0.15
    y_cursor += 0.65
    for cy in sel_bcell:
        r = cy_idx[("B_Cell", cy)]
        v = float(r["phenocopy_r_D2_case_vs_ctrl"])
        p = float(r["phenocopy_p_D2_2sided"])
        res = float(r["residual_gain_r"])
        y_pos_b.append(y_cursor)
        y_lbl_b.append(f"B Cell: {cy}" + (" [ctrl]" if cy in ("IL10", "TGFB1") else ""))
        vals_b.append(v)
        if cy == "CD40LG":
            cols_b.append(C_PURPLE)
        elif cy in ("IL10", "TGFB1"):
            cols_b.append(C_SLATE)
        else:
            cols_b.append(C_TEAL)
        star = f" p={p:.3f}" if p < 0.05 else ""
        ann_b.append(f"{v:+.3f} (Δ{res:+.2f}){star}")
        y_cursor += 1.0

    ax_b.barh(y_pos_b, vals_b, color=cols_b, height=0.66, edgecolor="white", zorder=3)
    ax_b.axvline(0.0, color=C_DARK, lw=0.8, zorder=4)
    # Segment-specific global null lines
    ax_b.plot([0.1103, 0.1103], [-0.55, divider_y - 0.15], color=C_RED, ls="--", lw=1.2, zorder=5)
    ax_b.plot([-0.0107, -0.0107], [divider_y + 0.15, y_cursor - 0.45], color=C_PURPLE, ls="--", lw=1.2, zorder=5)
    ax_b.axhline(divider_y, color="#CBD5E1", lw=1.1, ls="-", zorder=2)

    for yp, v, txt in zip(y_pos_b, vals_b, ann_b):
        if v >= 0:
            needs_bg = yp < divider_y and v < 0.12
            ax_b.text(
                v + 0.012,
                yp,
                txt,
                va="center",
                ha="left",
                fontsize=7.0,
                color=C_DARK,
                fontweight="bold" if ("FDR" in txt or "p=0.003" in txt) else "normal",
                bbox=dict(fc="white", ec="none", alpha=0.82, pad=0.6) if needs_bg else None,
                zorder=6,
            )
        else:
            ax_b.text(
                v - 0.012,
                yp,
                txt,
                va="center",
                ha="right",
                fontsize=6.9,
                color=C_SLATE,
                zorder=6,
            )

    ax_b.set_yticks(y_pos_b)
    ax_b.set_yticklabels(y_lbl_b, fontsize=7.4)
    ax_b.invert_yaxis()
    ax_b.set_xlim(-0.34, 0.80)
    ax_b.set_xlabel("Primary PBMC Cytokine Phenocopy Pearson r (ME/CFS Day-2 Signature)")
    ax_b.set_title("B. Zero-Domain-Shift Primary PBMC Cytokine Phenocopy (parse)", fontweight="bold", pad=8)
    ax_b.text(
        0.98,
        0.48,
        "Null baselines (dashed):\n• Mono null = +0.110\n• B-cell null = −0.011\nIL10 & TGFB1 controls\nsit at/below null floor",
        transform=ax_b.transAxes,
        fontsize=6.9,
        color="#334155",
        ha="right",
        va="center",
        bbox=dict(boxstyle="round,pad=0.28", fc="#FAF5FF", ec=C_PURPLE, lw=0.8),
        zorder=6,
    )

    # ------------------------------------------------------------------
    # Panel C: Virtual CRISPRi Knockdowns (`k562`/`jurkat`) + Dual-CRISPR
    # ------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 0])
    clean_spines(ax_c)

    k562_idx = {r["target_gene"]: r for r in cr_rows if r["decoder"] == "k562"}
    syn_idx = {r["perturbation_pair"]: r for r in syn_rows}

    entries_c = [
        ("TBK1 (k562)", float(k562_idx["TBK1"]["reversal_pearson_r"]), float(k562_idx["TBK1"]["residual_gain_r"]), C_NAVY, "FDR=0.012"),
        ("SYK (k562)", float(k562_idx["SYK"]["reversal_pearson_r"]), float(k562_idx["SYK"]["residual_gain_r"]), C_NAVY, "FDR=0.012"),
        ("TYK2 (k562)", float(k562_idx["TYK2"]["reversal_pearson_r"]), float(k562_idx["TYK2"]["residual_gain_r"]), C_NAVY, "FDR=0.012"),
        ("GRK5 + PDE4B [Dual]", float(syn_idx["GRK5 + PDE4B"]["reversal_r"]), float(syn_idx["GRK5 + PDE4B"]["residual_gain_r"]), C_TEAL, "p=0.0025"),
        ("PDE4D (k562)", float(k562_idx["PDE4D"]["reversal_pearson_r"]), float(k562_idx["PDE4D"]["residual_gain_r"]), C_BLUE, "FDR=0.014"),
        ("CSNK1D + TBK1 [Dual]", float(syn_idx["CSNK1D + TBK1"]["reversal_r"]), float(syn_idx["CSNK1D + TBK1"]["residual_gain_r"]), C_TEAL, "p=0.0025"),
        ("SYK + BTK [Dual]", float(syn_idx["SYK + BTK"]["reversal_r"]), float(syn_idx["SYK + BTK"]["residual_gain_r"]), C_TEAL, "p=0.0050"),
        ("BTK / JAK1 (k562)", float(k562_idx["BTK"]["reversal_pearson_r"]), float(k562_idx["BTK"]["residual_gain_r"]), C_BLUE, "at null"),
        ("IKBKE (k562)", float(k562_idx["IKBKE"]["reversal_pearson_r"]), float(k562_idx["IKBKE"]["residual_gain_r"]), "#60A5FA", "jurkat +0.434!"),
        ("PDE4B (k562)", float(k562_idx["PDE4B"]["reversal_pearson_r"]), float(k562_idx["PDE4B"]["residual_gain_r"]), "#60A5FA", "single"),
        ("TAOK3 (k562)", float(k562_idx["TAOK3"]["reversal_pearson_r"]), float(k562_idx["TAOK3"]["residual_gain_r"]), "#60A5FA", "jurkat +0.288!"),
        ("GRK5 (k562)", float(k562_idx["GRK5"]["reversal_pearson_r"]), float(k562_idx["GRK5"]["residual_gain_r"]), "#60A5FA", "single"),
        ("PRKAA1 [AMPK ctrl]", float(k562_idx["PRKAA1"]["reversal_pearson_r"]), float(k562_idx["PRKAA1"]["residual_gain_r"]), C_SLATE, "protective"),
        ("NFE2L2 [NRF2 ctrl]", float(k562_idx["NFE2L2"]["reversal_pearson_r"]), float(k562_idx["NFE2L2"]["residual_gain_r"]), C_RED, "IFN +0.140!"),
    ]

    yc = np.arange(len(entries_c))
    ax_c.barh(yc, [e[1] for e in entries_c], color=[e[3] for e in entries_c], height=0.64, edgecolor="white", zorder=3)
    ax_c.axvline(0.1433, color=C_RED, ls="--", lw=1.25, zorder=4)
    ax_c.axvline(0.0, color=C_DARK, lw=0.7, zorder=4)

    for idx_i, (_, rv, res, _, tag) in enumerate(entries_c):
        ax_c.text(
            max(rv, 0.0) + 0.006,
            idx_i,
            f"{rv:+.3f} ({tag})",
            va="center",
            ha="left",
            fontsize=7.0,
            color=C_RED if "IFN" in tag else C_DARK,
            fontweight="bold" if (res > 0.015 or "IFN" in tag) else "normal",
        )

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([e[0] for e in entries_c], fontsize=7.5)
    ax_c.invert_yaxis()
    ax_c.set_xlim(-0.02, 0.42)
    ax_c.set_xlabel("CD14+ Monocyte ME/CFS Reversal Pearson r (k562 CRISPRi Decoder)")
    ax_c.set_title("C. Virtual CRISPRi Knockdowns & Dual-Target Synergy vs. NFE2L2 Control", fontweight="bold", pad=8)
    ax_c.annotate(
        "k562 null\n+0.143",
        xy=(0.1433, 13.35),
        xytext=(0.175, 13.35),
        fontsize=6.8,
        color=C_RED,
        fontweight="bold",
        ha="left",
        va="center",
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.8),
        zorder=6,
    )
    ax_c.text(
        0.98,
        0.04,
        "CD4+ T-Cell (jurkat, null=+0.103):\n"
        "• IKBKE +0.434 | JAK1 +0.415 | TBK1 +0.379\n"
        "• TAOK3 +0.288 | CSNK1D +0.281 (FDR=0.003)\n"
        "Myeloid protective control:\n"
        "• NFE2L2 KO -> +0.001 & +0.140 IFN-I storm!",
        transform=ax_c.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.6,
        bbox=dict(boxstyle="round,pad=0.28", fc="#FEF2F2", ec=C_RED, lw=0.8),
        zorder=6,
    )

    # ------------------------------------------------------------------
    # Panel D: Honest `tahoe` Drug-Reversal Calibration vs `mean_global_null_r`
    # ------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 1])
    clean_spines(ax_d)

    dr_idx = {(r["cell_type"], r["drug_name"]): r for r in drug_rows}
    entries_d = [
        ("Sodium phenylbutyrate [PBMC]", float(dr_idx[("Whole_PBMC", "Sodium phenylbutyrate")]["residual_gain_r"]), float(dr_idx[("Whole_PBMC", "Sodium phenylbutyrate")]["reversal_pearson_r"]), C_TEAL, "r=+0.381, FDR=0.007"),
        ("DMF + Nerandomilast [Mono Dual]", float(syn_idx["Dimethyl fumarate + Nerandomilast"]["residual_gain_r"]), float(syn_idx["Dimethyl fumarate + Nerandomilast"]["reversal_r"]), C_TEAL, "r=+0.133, p=0.019"),
        ("PF-670462 [Mono]", float(dr_idx[("CD14_Mono", "PF-670462")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "PF-670462")]["reversal_pearson_r"]), C_BLUE, "r=+0.123"),
        ("Sirolimus [Mono Null Floor]", 0.0, 0.117, C_SLATE, "exact 0-resid floor"),
        ("Seladelpar [Mono]", float(dr_idx[("CD14_Mono", "Seladelpar")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "Seladelpar")]["reversal_pearson_r"]), C_SLATE, "r=+0.115"),
        ("Avacopan [Mono]", float(dr_idx[("CD14_Mono", "Avacopan")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "Avacopan")]["reversal_pearson_r"]), C_SLATE, "r=+0.112"),
        ("Deucravacitinib [Mono]", float(dr_idx[("CD14_Mono", "Deucravacitinib")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "Deucravacitinib")]["reversal_pearson_r"]), C_SLATE, "r=+0.109"),
        ("DMF + Seladelpar [Mono Dual]", float(syn_idx["Dimethyl fumarate + Seladelpar"]["residual_gain_r"]), float(syn_idx["Dimethyl fumarate + Seladelpar"]["reversal_r"]), C_SLATE, "r=+0.109"),
        ("Dimethyl fumarate alone [Mono]", float(dr_idx[("CD14_Mono", "Dimethyl fumarate")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "Dimethyl fumarate")]["reversal_pearson_r"]), C_ORANGE, "r=+0.040"),
        ("Nerandomilast alone [Mono]", float(dr_idx[("CD14_Mono", "Nerandomilast")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "Nerandomilast")]["reversal_pearson_r"]), C_ORANGE, "r=+0.024"),
        ("Remibrutinib alone [Mono]", float(dr_idx[("CD14_Mono", "Remibrutinib")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "Remibrutinib")]["reversal_pearson_r"]), C_VERMIL, "r=−0.056"),
        ("Upadacitinib [Mono]", float(dr_idx[("CD14_Mono", "Upadacitinib")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "Upadacitinib")]["reversal_pearson_r"]), C_VERMIL, "r=−0.197"),
        ("Baricitinib [Mono]", float(dr_idx[("CD14_Mono", "Baricitinib")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "Baricitinib")]["reversal_pearson_r"]), C_VERMIL, "r=−0.246"),
        ("Naltrexone [Mono]", float(dr_idx[("CD14_Mono", "Naltrexone")]["residual_gain_r"]), float(dr_idx[("CD14_Mono", "Naltrexone")]["reversal_pearson_r"]), C_RED, "r=−0.444"),
    ]

    yd = np.arange(len(entries_d))
    ax_d.barh(yd, [e[1] for e in entries_d], color=[e[3] for e in entries_d], height=0.64, edgecolor="white", zorder=3)
    ax_d.axvline(0.0, color=C_DARK, ls="--", lw=1.2, zorder=4)

    for idx_i, (_, res, _, _, note) in enumerate(entries_d):
        if res >= -0.01:
            ax_d.text(max(res, 0.0) + 0.012, idx_i, f"Δ{res:+.3f} ({note})", va="center", ha="left", fontsize=6.9, color=C_DARK, fontweight="bold" if res > 0.01 else "normal")
        else:
            ax_d.text(res - 0.012, idx_i, f"Δ{res:+.3f} ({note})", va="center", ha="right", fontsize=6.9, color=C_DARK)

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([e[0] for e in entries_d], fontsize=7.4)
    ax_d.invert_yaxis()
    ax_d.set_xlim(-0.90, 0.44)
    ax_d.set_xlabel("Null-Adjusted Residual Gain Δr = (Observed r − mean_global_null_r)")
    ax_d.set_title("D. Honest tahoe Drug-Reversal Calibration vs. Cancer-Line Null Floor", fontweight="bold", pad=8)
    ax_d.text(
        0.02,
        0.95,
        "Critical Methodological Audit:\n"
        "• tahoe cancer-line decoder carries\n"
        "  non-zero null floors (+0.117 Mono;\n"
        "  +0.274 PBMC; +0.037 B cell).\n"
        "• Only 4-PBA (+0.107) & dual DMF +\n"
        "  Nerandomilast (+0.016; +0.093 over\n"
        "  DMF alone) beat the null floor!",
        transform=ax_d.transAxes,
        ha="left",
        va="top",
        fontsize=6.7,
        bbox=dict(boxstyle="round,pad=0.28", fc="#F0FDF4", ec=C_TEAL, lw=0.8),
        zorder=6,
    )

    fig.suptitle(
        "ME/CFS v6.0 Track 1 — Real Human scRNA-seq (GSE214283, 479,234 Cells) × CellGemma Null-Calibrated Perturbation Audit",
        fontsize=12.4,
        fontweight="bold",
        color=C_DARK,
        y=0.985,
    )
    fig.text(
        0.5,
        0.01,
        "NON-ChEMBL Figure (CC BY-NC 4.0 + Apache 2.0 [CellGemma google/cellgemma-e4b] + NCBI GEO GSE214283, Vu et al. 2024 PMID:38232699). Preclinical hypothesis generation only; not medical advice.",
        ha="center",
        fontsize=7.4,
        color=C_SLATE,
    )

    out = FIG_DIR / "Fig13_GSE214283_and_CellGemma_Perturbation_Audit.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


# =====================================================================
# Figure 14: Boltz-2 3D Structures, Atomic Contacts & TAOK3 Dual-Head Screen
# STRICTLY NON-ChEMBL (ZERO ChEMBL data points plotted!)
# =====================================================================
def generate_fig14(renders_dir: Path) -> Path:
    b_non = read_csv(RES_V6 / "MECFS_v6_Boltz2_Approved_and_TAOK3_Screen.csv")

    fig = plt.figure(figsize=(16.0, 11.4), facecolor="white")
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.0, 1.05], height_ratios=[1.0, 1.05], wspace=0.18, hspace=0.26)

    pymol_specs = [
        (
            gs[0, 0],
            "panel_6nzp_overlay.png",
            "A. Crystal Recovery: TYK2 JH2 + Deucravacitinib (6NZP vs. Boltz-2)",
            "Crystal 6NZP (slate/cyan) vs. Boltz-2 (teal/orange)\nHeavy-atom RMSD = 0.723 Å | Cα = 0.556 Å\nipTM = 0.989 | pred 1.52 nM (exp Ki = 0.2 nM)",
            C_NAVY,
        ),
        (
            gs[0, 1],
            "panel_pde4b_vs_4d_cr3.png",
            "B. Nerandomilast PDE4B vs. PDE4D CR3 Selectivity (+ Zn²⁺ / Mg²⁺)",
            "PDE4B CR3 (green): Leu674 = 3.17 Å, Met675 = 3.51 Å\nPDE4D CR3 (red): Gln730 = 7.90 Å, Thr731 = 4.78 Å\n→ +4.73 Å CR3 helix closure shift (10 vs 91 nM)",
            C_TEAL,
        ),
        (
            gs[1, 0],
            "panel_btk_remib_vs_feneb.png",
            "C. BTK Mechanism Separation: Remibrutinib vs. Fenebrutinib",
            "Remibrutinib (teal): Cys481 SG = 2.76 Å (covalent)\nFenebrutinib (orange): Cys481 spared = 4.88 Å\n& H3 specificity pocket Tyr551 OH = 3.50 Å (CNS)",
            C_PURPLE,
        ),
    ]

    for slot, fname, title, badge_txt, ec in pymol_specs:
        ax = fig.add_subplot(slot)
        img_p = renders_dir / fname
        if not img_p.exists():
            raise FileNotFoundError(f"Missing verified Boltz-2 PyMOL render: {img_p}")
        ax.imshow(Image.open(img_p))
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#CBD5E1")
            sp.set_linewidth(1.0)
        ax.set_title(title, fontsize=9.8, fontweight="bold", color=C_DARK, pad=6)
        ax.text(
            0.02,
            0.03,
            badge_txt,
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=7.2,
            color=C_DARK,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=ec, alpha=0.93, lw=1.0),
        )

    # ------------------------------------------------------------------
    # Panel D: TAOK3 Approved-Drug Dual-Head Scatter + Non-ChEMBL Calibration Inset
    # ------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 1])
    clean_spines(ax_d)

    taok3_rows = [r for r in b_non if r["protein"] == "TAOK3_KD"]

    # Shaded dual-head decision zones
    ax_d.axhspan(0.0, 0.12, color="#ECFDF5", alpha=0.80, zorder=1)
    ax_d.axhspan(0.45, 1.07, color="#EFF6FF", alpha=0.55, zorder=1)
    ax_d.axhline(0.12, color=C_TEAL, ls="--", lw=1.0, zorder=2)
    ax_d.axhline(0.45, color=C_NAVY, ls=":", lw=1.0, zorder=2)

    ax_d.text(3.38, 0.025, "Clean Selective Non-Binders (p_bind < 0.08 — zero TAOK3 liability!)", fontsize=7.0, color=C_TEAL, fontweight="bold")
    ax_d.text(9.20, 1.035, "Validated TAOK3 Binders (p_bind ≥ 0.45)", fontsize=7.0, color=C_NAVY, fontweight="bold", ha="right", va="top")

    # Curated non-overlapping label offsets for all 17 TAOK3 rows
    offsets_d: dict[str, tuple[int, int]] = {
        "Staurosporine": (-76, -14),
        "Bosutinib": (-48, 14),
        "Ruboxistaurin": (-76, 12),
        "Dasatinib": (-52, 2),
        "Sunitinib": (12, -2),
        "Baricitinib": (18, 4),
        "Pirtobrutinib": (18, -12),
        "Upadacitinib": (10, -16),
        "Abrocitinib": (10, -4),
        "Amlexanox": (-24, 14),
        "Tamatinib_R406": (14, -10),
        "Monomethyl fumarate": (8, -14),
        "Belumosudil": (10, -10),
        "Deucravacitinib": (-78, 18),
        "Nerandomilast": (18, 22),
        "Fenebrutinib": (16, 2),
        "Remibrutinib": (-16, -18),
    }

    for r in taok3_rows:
        lig = r["ligand"]
        x = float(r["pred_pIC50"])
        y = float(r["affinity_prob_binder"])
        blk = r["experiment_block"]
        if lig == "Monomethyl fumarate":
            col, mk, sz = C_SLATE, "X", 75
        elif y < 0.12:
            col, mk, sz = C_TEAL, "s", 78
        elif y >= 0.45:
            col, mk, sz = C_NAVY if blk == "TAOK3_Benchmark" else C_VERMIL, "D", 82
        else:
            col, mk, sz = C_ORANGE, "o", 68

        ax_d.scatter(x, y, c=col, marker=mk, s=sz, edgecolors="white", lw=0.8, zorder=4)
        dx, dy = offsets_d.get(lig, (8, 6))
        short = lig.replace("Monomethyl fumarate", "MMF (neg ctrl)").replace("Tamatinib_R406", "R406")
        if lig == "Ruboxistaurin":
            short = "Ruboxistaurin\n(exp 97 nM)"
        elif lig == "Staurosporine":
            short = "Staurosporine\n(exp 0.22 nM)"
        ax_d.annotate(
            short,
            xy=(x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=6.7,
            color=col if col != C_ORANGE else "#92400E",
            fontweight="bold" if lig in ("Staurosporine", "Ruboxistaurin", "Nerandomilast", "Deucravacitinib", "Remibrutinib", "Fenebrutinib", "Baricitinib") else "normal",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, shrinkA=0, shrinkB=3),
            zorder=5,
        )

    ax_d.set_xlim(3.25, 9.30)
    ax_d.set_ylim(-0.07, 1.07)
    ax_d.set_xlabel("Boltz-2 Affinity Head: Predicted pIC50 = −log10(IC50 [M])")
    ax_d.set_ylabel("Boltz-2 Binder Classifier: affinity_prob_binder")
    ax_d.set_title("D. TAOK3 Approved-Drug Dual-Head Screen (N = 17) & Affinity Calibration", fontweight="bold", pad=6)

    # Embedded Calibration Inset: STRICTLY NON-ChEMBL n=19 experimental points plotted!
    exp_non = [r for r in b_non if (r.get("exp_pActivity") or "").strip()]
    ex = np.array([float(r["exp_pActivity"]) for r in exp_non])
    ey = np.array([float(r["pred_pIC50"]) for r in exp_non])
    r_non = float(np.corrcoef(ex, ey)[0, 1])

    ax_in = ax_d.inset_axes([0.07, 0.58, 0.39, 0.37])
    ax_in.set_facecolor("white")
    clean_spines(ax_in)
    ax_in.plot([4.8, 10.2], [4.8, 10.2], color=C_SLATE, ls="--", lw=0.9, zorder=2)
    ax_in.fill_between([4.8, 10.2], [3.8, 9.2], [5.8, 11.2], color="#E2E8F0", alpha=0.45, zorder=1)
    ax_in.scatter(ex, ey, c=C_BLUE, s=26, edgecolors="white", lw=0.5, zorder=4)
    ax_in.set_xlim(4.8, 10.2)
    ax_in.set_ylim(5.2, 10.2)
    ax_in.tick_params(labelsize=6.4)
    ax_in.set_xlabel("Exp pActivity", fontsize=6.7, labelpad=1)
    ax_in.set_ylabel("Pred pIC50", fontsize=6.7, labelpad=1)
    ax_in.set_title("Benchmark Calibration (Non-ChEMBL n=19)", fontsize=6.8, fontweight="bold", pad=2)
    ax_in.text(
        0.97,
        0.04,
        f"Non-ChEMBL n=19:\nr = {r_non:.3f} (p=5.1e-4)\nAll n=30 (incl. Fig15):\nr = 0.585 (p=6.9e-4)\nMAE = 0.99 pAct",
        transform=ax_in.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.8,
        color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.18", fc="#F8FAFC", ec="#94A3B8", lw=0.6),
    )

    fig.suptitle(
        "ME/CFS v6.0 Track 2 — MIT Boltz-2 3D Structural Validation, Atomic Selectivity Contacts & TAOK3 Dual-Head Screen",
        fontsize=12.4,
        fontweight="bold",
        color=C_DARK,
        y=0.985,
    )
    fig.text(
        0.5,
        0.01,
        "NON-ChEMBL Figure (CC BY-NC 4.0 + MIT Boltz-2; ZERO ChEMBL data points or SMILES). 5 flagship mmCIF structures published in cofolding/boltz2_v6_models/. Preclinical research only.",
        ha="center",
        fontsize=7.4,
        color=C_SLATE,
    )

    out = FIG_DIR / "Fig14_Boltz2_3D_Structures_Affinity_and_TAOK3_Screen.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


# =====================================================================
# Figure 15: MIT ADMET-AI Clinical Safety & ChEMBL 6-Pair Selectivity Audit
# STRICTLY SEGREGATED CC BY-SA 3.0 (ZERO AlphaFold/AlphaGenome/CellGemma!)
# =====================================================================
def generate_fig15() -> Path:
    adm_app = {r["compound"]: r for r in read_csv(RES_V6 / "MECFS_v6_ADMET_AI_Approved_Drugs.csv")}
    adm_ch = {r["chembl_id"]: r for r in read_csv(RES_V6_SA / "MECFS_v6_ADMET_AI_ChEMBL_Leads_CC_BY_SA.csv")}
    b_ch = {r["complex_id"]: r for r in read_csv(RES_V6_SA / "MECFS_v6_Boltz2_ChEMBL_Selectivity_CC_BY_SA.csv")}

    fig = plt.figure(figsize=(17.0, 10.4), facecolor="white")
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.16, 1.08], wspace=0.36, top=0.84, bottom=0.11)

    # ------------------------------------------------------------------
    # Panel A: ADMET-AI DrugBank Approved-Drug Percentile Heatmap
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])

    app_order = [
        ("Dimethyl fumarate", "Dimethyl fumarate [NRF2 oral]"),
        ("Monomethyl fumarate", "Monomethyl fumarate [active]"),
        ("Nerandomilast", "Nerandomilast [PDE4B 0|0]"),
        ("Seladelpar", "Seladelpar [PPAR-δ 0|0]"),
        ("Deucravacitinib", "Deucravacitinib [TYK2 0|0]"),
        ("Remibrutinib", "Remibrutinib [BTK 0|0]"),
        ("Fenebrutinib", "Fenebrutinib [BTK CNS]"),
        ("Rilzabrutinib", "Rilzabrutinib [CYP3A4 DDI]"),
        ("Avacopan", "Avacopan [CYP3A4 mod]"),
        ("Tolebrutinib", "Tolebrutinib [FDA CRL DILI]"),
        ("Trazodone", "Trazodone [hERG pos ctrl]"),
        ("Paroxetine", "Paroxetine [CYP2D6 pos ctrl]"),
    ]
    ch_order = [
        ("CHEMBL3718965", "CHEMBL3718965 [TAOK3 clean]"),
        ("CHEMBL3718891", "CHEMBL3718891 [TAOK3 CNS]"),
        ("CHEMBL3915353", "CHEMBL3915353 [TBK1 12×]"),
        ("CHEMBL3937942", "CHEMBL3937942 [TBK1 28×]"),
        ("PF-4800567", "PF-4800567 [CSNK1E 22× ctrl]"),
        ("CHEMBL4855324", "CHEMBL4855324 [CSNK1D 654×]"),
        ("CHEMBL3093260", "CHEMBL3093260 [GRK5 14×]"),
        ("CHEMBL5653589", "CHEMBL5653589 [TAOK3 Ro5-2v]"),
    ]

    cols_keys = [
        ("BBB_Martins_drugbank_approved_percentile", "BBB\n(CNS %)"),
        ("hERG_drugbank_approved_percentile", "hERG\n(QT %)"),
        ("ClinTox_drugbank_approved_percentile", "ClinTox\n(%)"),
        ("CYP3A4_Veith_drugbank_approved_percentile", "CYP3A4\n(DDI %)"),
        ("CYP2D6_Veith_drugbank_approved_percentile", "CYP2D6\n(DDI %)"),
        ("AMES_drugbank_approved_percentile", "AMES\n(Mut %)"),
    ]

    row_labels = []
    mat = []
    for key, lbl in app_order:
        row_labels.append(lbl)
        mat.append([float(adm_app[key][ck]) for ck, _ in cols_keys])
    for key, lbl in ch_order:
        row_labels.append(lbl)
        mat.append([float(adm_ch[key][ck]) for ck, _ in cols_keys])
    mat_arr = np.array(mat)
    n_rows, n_cols = mat_arr.shape

    # Separate colormaps: cool slate-blue for BBB (higher=CNS entry, not toxicity) vs green-yellow-red for liability cols
    cmap_bbb = LinearSegmentedColormap.from_list("bbb_blue", ["#F8FAFC", "#BAE6FD", "#0284C7", "#0B4F6C"])
    cmap_tox = LinearSegmentedColormap.from_list("tox_ryg", ["#DCFCE7", "#FEF9C3", "#FDBA74", "#EF4444", "#991B1B"])

    for i in range(n_rows):
        for j in range(n_cols):
            val = mat_arr[i, j]
            rgba = cmap_bbb(val / 100.0) if j == 0 else cmap_tox(val / 100.0)
            rect = mpatches.Rectangle((j - 0.5, i - 0.5), 1.0, 1.0, facecolor=rgba, edgecolor="white", linewidth=1.2)
            ax_a.add_patch(rect)
            txt_col = "white" if (j == 0 and val >= 72) or (j > 0 and val >= 84) else C_DARK
            ax_a.text(
                j,
                i,
                f"{val:.1f}%",
                ha="center",
                va="center",
                fontsize=7.1,
                color=txt_col,
                fontweight="bold" if (j > 0 and val >= 88) or (j > 0 and val <= 25) else "normal",
            )

    # Divider between Approved Drugs and ChEMBL Preclinical Leads
    ax_a.axhline(len(app_order) - 0.5, color=C_DARK, lw=2.2, zorder=5)
    ax_a.axvline(0.5, color=C_DARK, lw=1.4, ls="--", zorder=5)

    ax_a.set_xlim(-0.5, n_cols - 0.5)
    ax_a.set_ylim(n_rows - 0.5, -0.5)
    ax_a.set_xticks(range(n_cols))
    ax_a.set_xticklabels([cl for _, cl in cols_keys], fontsize=8.0, fontweight="bold")
    ax_a.xaxis.tick_top()
    ax_a.set_yticks(range(n_rows))
    ax_a.set_yticklabels(row_labels, fontsize=7.6)
    ax_a.grid(False)
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    ax_a.set_title("A. MIT ADMET-AI DrugBank Approved-Drug Percentiles (Approved Benchmarks vs. ChEMBL Leads)", fontweight="bold", pad=22, fontsize=9.6)

    # Compact legend strip below heatmap
    ax_a.text(
        0.0,
        -0.055,
        "Color scale: BBB (blue = higher CNS penetration) | Liability columns hERG/ClinTox/CYP3A4/CYP2D6/AMES: Green <40% (clean) · Yellow 40–75% · Red >80% (high risk).\n"
        "Positive controls validated: Paroxetine CYP2D6 = 99.4%, Trazodone hERG = 88.8%, Rilzabrutinib/Avacopan CYP3A4 = 98.0%/97.7%. Above line: Approved/clinical; below: ChEMBL leads.",
        transform=ax_a.transAxes,
        ha="left",
        va="top",
        fontsize=6.8,
        color="#334155",
    )

    # ------------------------------------------------------------------
    # Panel B: Boltz-2 ChEMBL 6-Pair Isoform Selectivity Comparison (ΔΔG)
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    clean_spines(ax_b)

    pairs = [
        ("CSNK1D vs CSNK1E\nCHEMBL4855324 (654×)", "B09_CSNK1D_CHEMBL4855324", "B10_CSNK1E_CHEMBL4855324"),
        ("TAOK3 vs TAOK2\nCHEMBL5653589 (51×)", "B01_TAOK3_CHEMBL5653589", "B02_TAOK2_CHEMBL5653589"),
        ("GRK5 vs GRK2 (RH+KD)\nCHEMBL3093260 (14×)", "B05_GRK5_RH_KD_CHEMBL3093260", "B06_GRK2_RH_KD_CHEMBL3093260"),
        ("TBK1 vs IKBKE\nCHEMBL3915353 (12× Clean)", "B07_TBK1_CHEMBL3915353", "B08_IKBKE_CHEMBL3915353"),
        ("TAOK3 vs TAOK2\nCHEMBL3718965 (QED=0.82)", "B03_TAOK3_CHEMBL3718965", "B04_TAOK2_CHEMBL3718965"),
        ("CSNK1D vs CSNK1E\nPF-4800567 [22× CK1E Ctrl]", "B11_CSNK1D_PF4800567", "B12_CSNK1E_PF4800567"),
    ]

    yb = np.arange(len(pairs))
    h = 0.34
    exp_ddg = []
    pred_ddg = []
    pbind_notes = []

    for _, cid_t, cid_o in pairs:
        rt = b_ch[cid_t]
        ro = b_ch[cid_o]
        p_ddg = float(rt["pred_dG_kcal_mol"]) - float(ro["pred_dG_kcal_mol"])
        pred_ddg.append(p_ddg)
        if (rt["exp_pActivity"] or "").strip() and (ro["exp_pActivity"] or "").strip():
            e_ddg = -1.3636 * (float(rt["exp_pActivity"]) - float(ro["exp_pActivity"]))
        else:
            e_ddg = np.nan
        exp_ddg.append(e_ddg)
        pbind_notes.append(f"p_bind {float(rt['affinity_prob_binder']):.2f} vs {float(ro['affinity_prob_binder']):.2f}")

    for idx_i in range(len(pairs)):
        if not np.isnan(exp_ddg[idx_i]):
            col_e = C_PURPLE if exp_ddg[idx_i] > 0 else C_NAVY
            ax_b.barh(yb[idx_i] - h / 2, exp_ddg[idx_i], height=h, color=col_e, edgecolor="white", zorder=3)
            off = 0.08 if exp_ddg[idx_i] >= 0 else -0.08
            ax_b.text(exp_ddg[idx_i] + off, yb[idx_i] - h / 2, f"Exp {exp_ddg[idx_i]:+.2f}", va="center", ha="left" if exp_ddg[idx_i] >= 0 else "right", fontsize=7.0, color=col_e, fontweight="bold")
        else:
            ax_b.text(-0.08, yb[idx_i] - h / 2, "Exp: TAOK2 untested", va="center", ha="right", fontsize=6.8, color=C_SLATE, style="italic")

        col_p = C_VERMIL if (idx_i == 5 and pred_ddg[idx_i] > 0) else (C_TEAL if pred_ddg[idx_i] < 0 else C_ORANGE)
        ax_b.barh(yb[idx_i] + h / 2, pred_ddg[idx_i], height=h, color=col_p, edgecolor="white", zorder=3)
        if pred_ddg[idx_i] >= 0:
            ax_b.text(pred_ddg[idx_i] + 0.08, yb[idx_i] + h / 2, f"Boltz-2 {pred_ddg[idx_i]:+.2f} ({pbind_notes[idx_i]})", va="center", ha="left", fontsize=6.7, color=C_DARK, fontweight="bold" if idx_i == 5 else "normal")
        else:
            ax_b.text(pred_ddg[idx_i] - 0.08, yb[idx_i] + h / 2, f"Boltz-2 {pred_ddg[idx_i]:+.2f} ({pbind_notes[idx_i]})", va="center", ha="right", fontsize=6.7, color=C_DARK, fontweight="bold" if idx_i == 3 else "normal")

    ax_b.axvline(0.0, color=C_DARK, lw=1.0, zorder=4)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([p[0] for p in pairs], fontsize=7.6)
    ax_b.invert_yaxis()
    ax_b.set_xlim(-5.15, 4.95)
    ax_b.set_xlabel("Isoform Selectivity ΔΔG = ΔG(Primary) − ΔG(Off-Target) [kcal/mol]\n← Favors Primary Target   |   Favors Off-Target (Reversed) →")
    ax_b.set_title("B. Boltz-2 ChEMBL 6-Pair Isoform Selectivity & Compression Audit", fontweight="bold", pad=12, fontsize=9.6)

    leg_b = [
        mpatches.Patch(color=C_NAVY, label="Experimental ΔΔG (Favors Primary)"),
        mpatches.Patch(color=C_PURPLE, label="Experimental ΔΔG (Reversed Ctrl: PF-4800567)"),
        mpatches.Patch(color=C_TEAL, label="Boltz-2 Predicted ΔΔG (Favors Primary)"),
        mpatches.Patch(color=C_ORANGE, label="Boltz-2 Wrong Sign / Flat (GRK5/2 +0.07)"),
        mpatches.Patch(color=C_VERMIL, label="Boltz-2 Correctly Flips Reversed Ctrl (+0.27)"),
    ]
    ax_b.legend(handles=leg_b, loc="lower left", frameon=True, facecolor="white", framealpha=0.95, fontsize=6.6)

    ax_b.text(
        0.985,
        0.97,
        "Honest Compression Caveat:\n"
        "• Correct sign on 4/5 experimental pairs\n"
        "  (incl. PF-4800567 CK1E>CK1D flip & TBK1\n"
        "  CHEMBL3915353 −0.51 kcal/mol).\n"
        "• Static affinity head compresses narrow\n"
        "  isoform ΔΔG (|pred| ≤ 0.51 vs 1.5–3.8\n"
        "  kcal/mol exp); wet-lab assay mandatory!\n"
        "• All n=30 Boltz-2: r=0.585, ρ=0.500 (p=6.9e-4).",
        transform=ax_b.transAxes,
        ha="right",
        va="top",
        fontsize=6.5,
        bbox=dict(boxstyle="round,pad=0.28", fc="#FFFBEB", ec=C_ORANGE, lw=0.8),
        zorder=6,
    )

    fig.suptitle(
        "ME/CFS v6.0 Track 2 (Segregated CC BY-SA 3.0) — MIT ADMET-AI Clinical Safety Profile & Boltz-2 ChEMBL Isoform Selectivity",
        fontsize=12.4,
        fontweight="bold",
        color=C_DARK,
        y=0.978,
    )
    fig.text(
        0.5,
        0.008,
        "STRICTLY SEGREGATED CC BY-SA 3.0 Figure (ChEMBL CC BY-SA 3.0 ligands scored with MIT ADMET-AI & MIT Boltz-2; ZERO AlphaFold, ZERO AlphaGenome, ZERO CellGemma outputs). Preclinical research only.",
        ha="center",
        fontsize=7.3,
        color=C_SLATE,
    )

    out = FIG_DIR / "Fig15_ADMET_AI_Safety_and_ChEMBL_Selectivity_Audit.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate v6.0 Publication Figures Fig13-Fig15 (300 DPI)")
    parser.add_argument(
        "--renders-dir",
        type=Path,
        default=Path(os.environ.get("MECFS_DATA_DIR", str(REPO_ROOT / "data"))) / "v6/boltz2/renders",
        help="Directory containing verified PyMOL Boltz-2 panel PNGs.",
    )
    args = parser.parse_args()

    set_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    p13 = generate_fig13()
    print(f"GENERATED: {p13.name} ({p13.stat().st_size:,} bytes)")
    p14 = generate_fig14(args.renders_dir)
    print(f"GENERATED: {p14.name} ({p14.stat().st_size:,} bytes)")
    p15 = generate_fig15()
    print(f"GENERATED: {p15.name} ({p15.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
