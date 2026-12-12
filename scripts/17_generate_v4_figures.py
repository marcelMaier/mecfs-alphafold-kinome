"""
Generate all 5 Publication-Grade 300-DPI Figures (Fig 4 - Fig 8) for ME/CFS v4.0.

Figures generated into figures/:
- Fig4_DecodeME_AlphaGenome_Tracks.png
    Includes mandatory co-plotted RNA_SEQ alongside SPLICE_JUNCTIONS for rs58282262/TAOK3,
    plus rs7165327/CCPG1 lung & myocardium DNASE and rs35306732/OLFM4 myeloid MAX ChIP-TF.
- Fig5_Foldseek_HumanVirus_3D_Mimicry.png
    Strict human-virus taxonomy audit across 5 ME/CFS targets + 2 controls (EBV=0; AGTR1 +5.2 log10 vs CTRL_RHO).
- Fig6_MECFS_Endotypes_and_Trial_Gaps.png
    Mutually exclusive phases (N=289), transparency/attrition gaps (0/38 supplements), and 7-endotype map.
- Fig7_Isoform_Selectivity_Medicinal_Chemistry.png
    9-PDB 3D pocket blueprint + same-doc ChEMBL CNS MPO vs Fold Selectivity + RDKit ACS-1996 2D structures.
- Fig8_Supplements_Evidence_vs_Risk_Matrix.png
    16-supplement Evidence vs Safety/DDI Risk quadrant + PubChem bioavailability/TPSA profile.

License: MIT (script).
Figures 4, 5, 6, and 8 are licensed under CC BY-NC 4.0 (+ AlphaGenome Terms Addendum for Fig 4).
Figure 7 (incorporating ChEMBL bioactivity & RDKit 2D structures with RCSB PDB CC0 pocket stats,
zero AlphaFold/AlphaGenome inputs) is segregated under CC BY-SA 3.0.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D


def set_safe_plot_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linestyle": "--",
        }
    )


def apply_publication_spines(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.9)
    ax.spines["bottom"].set_linewidth(0.9)


REPO_ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = REPO_ROOT / "figures"
RES_V4 = REPO_ROOT / "results" / "v4"
RES_CHEMBL = REPO_ROOT / "results" / "v4_cc_by_sa_chembl"
DEFAULT_DATA_V4 = Path(os.environ.get("MECFS_V4_DATA_DIR", str(REPO_ROOT / "data" / "v4")))

# Okabe-Ito colorblind-safe publication palette
C_NAVY = "#0B4F6C"
C_BLUE = "#0072B2"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_VERMIL = "#D55E00"
C_RED = "#B91C1C"
C_PURPLE = "#7E22CE"
C_SLATE = "#64748B"
C_LIGHT = "#E2E8F0"


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def draw_acs1996_mol(smiles: str, width: int = 380, height: int = 260) -> Image.Image:
    """Render clean ACS-1996-style 2D structure on opaque white background using RDKit."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return Image.new("RGB", (width, height), "white")
    AllChem.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 1.8
    opts.minFontSize = 11
    opts.maxFontSize = 14
    opts.padding = 0.08
    opts.clearBackground = True
    opts.setBackgroundColour((1.0, 1.0, 1.0, 1.0))
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")


# ---------------------------------------------------------------------------
# FIGURE 4: DecodeME x AlphaGenome (v1 + v2) Regulatory & Splicing Tracks
# ---------------------------------------------------------------------------
def build_fig4(data_v4: Path) -> None:
    set_safe_plot_style()
    rows = read_csv_rows(RES_V4 / "MECFS_v4_DecodeME_AlphaGenome_Triangulation.csv")
    profiles = json.loads(
        (data_v4 / "decodeme_alphagenome" / "alphagenome" / "fig4_track_profiles.json").read_text(
            encoding="utf-8"
        )
    )

    fig = plt.figure(figsize=(15.5, 11.2), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2, figure=fig, height_ratios=[1.05, 1.15], width_ratios=[1.05, 1.15], hspace=0.34, wspace=0.26
    )

    # --- Panel A: Ranked AlphaGenome v1 Max |raw_score| across all 10 DecodeME GWAS Leads ---
    ax_a = fig.add_subplot(gs[0, 0])
    sorted_r = sorted(rows, key=lambda r: float(r["ag1_max_abs_raw"] or 0.0))
    labels = [f"{r['rsid']} ({r['prioritized_locus'].split(' ')[0]})" for r in sorted_r]
    vals = [float(r["ag1_max_abs_raw"] or 0.0) for r in sorted_r]
    n_ge01 = [int(r["ag1_n_raw_ge_01"] or 0) for r in sorted_r]
    colors = []
    for r in sorted_r:
        t = r["interpretation_tier"]
        if t.startswith("Tier A"):
            colors.append(C_VERMIL)
        elif t.startswith("Tier B"):
            colors.append(C_BLUE)
        else:
            colors.append(C_SLATE)

    y_pos = np.arange(len(labels))
    bars = ax_a.barh(y_pos, vals, color=colors, height=0.68, edgecolor="#1E293B", linewidth=0.5)
    ax_a.axvline(0.10, color=C_ORANGE, linestyle="--", linewidth=1.1, label="Threshold |raw| = 0.10")
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(labels, fontsize=8.3)
    ax_a.set_xlabel("AlphaGenome v1 Max |raw_score| (Differential Tracks)", fontweight="bold")
    ax_a.set_xlim(0, 1.03)
    ax_a.set_title("A. DecodeME GWAS Leads (n=10): Fixed |raw|-Ranked AlphaGenome Audit", fontweight="bold", loc="left", pad=8)
    for bar, val, cnt, r in zip(bars, vals, n_ge01, sorted_r, strict=True):
        mod = r["ag1_top1_modality"].replace("CHIP_TF", "TF")
        tfg = r["ag1_top1_tf_or_gene"]
        tag = f"{val:.3f} ({cnt} trks; {mod}" + (f":{tfg})" if tfg else ")")
        ax_a.text(val + 0.014, bar.get_y() + bar.get_height() / 2, tag, va="center", fontsize=7.4, color="#0F172A")

    legend_handles = [
        mpatches.Patch(color=C_VERMIL, label="Tier A (Strong regulatory/splicing)"),
        mpatches.Patch(color=C_BLUE, label="Tier B (Moderate / Myeloid TF)"),
        mpatches.Patch(color=C_SLATE, label="Tier C (Null / LD tag)"),
    ]
    ax_a.legend(handles=legend_handles, loc="lower right", frameon=True, facecolor="white", fontsize=7.5)
    ax_a.text(
        0.98, 0.27, "UCSC ENCODE cCREs:\n0/10 direct overlaps\n0 within ±2.5 kb for\nrs7165327, rs58282262,\n& rs35306732",
        transform=ax_a.transAxes, ha="right", va="bottom", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF3C7", edgecolor=C_ORANGE, linewidth=0.8),
    )
    apply_publication_spines(ax_a)

    # --- Panel B: rs58282262 (TAOK3/SUDS3) Mandatory Co-Plotted RNA_SEQ + SPLICE_JUNCTIONS ---
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[1.15, 1.0], hspace=0.14)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1], sharex=ax_b1)

    taok = profiles["rs58282262_TAOK3"]
    vpos_t = taok["variant_pos"] / 1e6
    x_rna = np.array(taok["rna_seq"]["x_bp"]) / 1e6
    r_rna = np.array(taok["rna_seq"]["ref"])
    a_rna = np.array(taok["rna_seq"]["alt"])
    ax_b1.plot(x_rna, r_rna, color=C_NAVY, linewidth=1.3, label="REF (CT13)")
    ax_b1.plot(x_rna, a_rna, color=C_VERMIL, linewidth=1.3, linestyle="--", label="ALT Risk (C, 13bp del)")
    ax_b1.fill_between(x_rna, r_rna, a_rna, where=(a_rna > r_rna), color=C_VERMIL, alpha=0.22)
    ax_b1.axvline(vpos_t, color=C_RED, linestyle=":", linewidth=1.2)
    ax_b1.set_ylim(0, max(float(a_rna.max()), float(r_rna.max())) * 1.42)
    ax_b1.set_ylabel("RNA-seq\n(K562, - strand)", fontsize=8.3, fontweight="bold")
    ax_b1.set_title(
        "B. rs58282262 (TAOK3/SUDS3, GWAS-2 OR=1.111): Co-Plotted RNA-seq + Splice Junctions",
        fontweight="bold", loc="left", pad=8,
    )
    ax_b1.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.5)
    ax_b1.text(
        0.015, 0.94,
        "AG1: 1,010 tracks |raw|>=0.1 (ZNF362 -0.589, Spleen POLR2A-S5P +0.441)\n"
        "AG2 CD14+ mono: 430 tracks (ZFX +0.553) | OT: 8 QTLs incl. TAOK3 sceQTL",
        transform=ax_b1.transAxes, fontsize=7.0, va="top",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F0F9FF", edgecolor=C_BLUE, linewidth=0.6),
    )
    plt.setp(ax_b1.get_xticklabels(), visible=False)
    apply_publication_spines(ax_b1)

    # Sashimi arcs for junctions overlapping the plotted window
    x_min_t, x_max_t = float(x_rna.min()), float(x_rna.max())
    plotted_j = [
        j for j in taok["junctions"]
        if (j["start"] / 1e6 >= x_min_t - 0.015 and j["end"] / 1e6 <= x_max_t + 0.015)
    ][:8]
    max_h = 0.0
    for idx_j, j in enumerate(plotted_j):
        s_mb = max(x_min_t, j["start"] / 1e6)
        e_mb = min(x_max_t, j["end"] / 1e6)
        if e_mb <= s_mb:
            continue
        mid = (s_mb + e_mb) / 2.0
        span = e_mb - s_mb
        dk = j["delta_k"]
        h = max(0.05, abs(dk) * 1.0)
        max_h = max(max_h, h)
        xs = np.linspace(s_mb, e_mb, 80)
        ys = h * np.sin(np.pi * (xs - s_mb) / span)
        col = C_VERMIL if dk > 0 else C_BLUE
        ax_b2.plot(xs, ys, color=col, linewidth=1.2 + min(2.0, abs(dk) * 8.0), alpha=0.85)
        if idx_j < 3:
            ax_b2.text(
                mid, h + 0.008, f"Δk={dk:+.3f}\n({j['ref_k']:.2f}→{j['alt_k']:.2f})",
                ha="center", va="bottom", fontsize=7.0, color="#7C2D12", fontweight="bold",
            )
    ax_b2.axvline(vpos_t, color=C_RED, linestyle=":", linewidth=1.2)
    ax_b2.axhline(0, color="#334155", linewidth=0.8)
    ax_b2.set_ylim(-0.01, max(0.26, max_h * 1.42))
    ax_b2.set_xlim(x_min_t, x_max_t)
    ax_b2.set_ylabel("Splice Junction\nΔk (ALT - REF)", fontsize=8.3, fontweight="bold")
    ax_b2.set_xlabel("chr12 Genomic Position (Mb, GRCh38)  |  TAOK3 SPLICE_JUNCTIONS raw = +0.2030, q = +0.9969", fontsize=8.3)
    apply_publication_spines(ax_b2)

    # --- Panel C: rs7165327 (CCPG1) Left Lung & Myocardium DNASE Gain-of-Accessibility ---
    ax_c = fig.add_subplot(gs[1, 0])
    ccpg = profiles["rs7165327_CCPG1"]
    vp_c = ccpg["variant_pos"]
    x_l = (np.array(ccpg["dnase_lung"]["x_bp"]) - vp_c) / 1000.0
    r_l = np.array(ccpg["dnase_lung"]["ref"])
    a_l = np.array(ccpg["dnase_lung"]["alt"])
    x_h = (np.array(ccpg["dnase_heart"]["x_bp"]) - vp_c) / 1000.0
    r_h = np.array(ccpg["dnase_heart"]["ref"])
    a_h = np.array(ccpg["dnase_heart"]["alt"])

    ax_c.plot(x_l, r_l, color=C_NAVY, linewidth=1.3, label="Left Lung REF (A)")
    ax_c.plot(x_l, a_l, color=C_VERMIL, linewidth=1.8, label="Left Lung ALT Risk (G)  [+0.7851, q=+0.998]")
    ax_c.fill_between(x_l, r_l, a_l, where=(a_l > r_l), color=C_VERMIL, alpha=0.22)

    ax_c.plot(x_h, r_h, color=C_SLATE, linewidth=1.1, linestyle=":", label="RV Myocardium REF (A)")
    ax_c.plot(x_h, a_h, color=C_PURPLE, linewidth=1.5, linestyle="--", label="RV Myocardium ALT Risk (G)  [+0.5147, q=+0.993]")
    ax_c.axvline(0.0, color=C_RED, linestyle=":", linewidth=1.2)
    ax_c.set_xlabel("Distance from rs7165327 (chr15:54,866,724 A>G) [kb]", fontweight="bold")
    ax_c.set_ylabel("Predicted DNase-seq Accessibility", fontweight="bold")
    ax_c.set_ylim(0, 0.34)
    ax_c.set_title("C. rs7165327 (CCPG1, OR=1.082): Lung & Cardiac Chromatin Opening", fontweight="bold", loc="left", pad=8)
    ax_c.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.4)
    ax_c.text(
        0.018, 0.95,
        "2.0x peak gain in left lung\n1.9x peak gain in RV myocardium\n72 tracks |raw|>=0.1 (spleen, psoas)\n0 ENCODE cCREs in ±2.5 kb (cryptic)",
        transform=ax_c.transAxes, va="top", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF7ED", edgecolor=C_VERMIL, linewidth=0.7),
    )
    apply_publication_spines(ax_c)

    # --- Panel D: rs35306732 (OLFM4) Upgraded Tier B Myeloid MAX E-Box Gain ---
    ax_d = fig.add_subplot(gs[1, 1])
    olfm = profiles["rs35306732_OLFM4"]
    vp_o = olfm["variant_pos"]
    x_m = (np.array(olfm["chip_tf_max_nb4"]["x_bp"]) - vp_o) / 1000.0
    r_m = np.array(olfm["chip_tf_max_nb4"]["ref"])
    a_m = np.array(olfm["chip_tf_max_nb4"]["alt"])

    ax_d.plot(x_m, r_m, color=C_NAVY, linewidth=1.6, marker="o", markersize=3.2, label="NB4 Myeloid MAX ChIP-TF — REF (GT)")
    ax_d.plot(x_m, a_m, color=C_TEAL, linewidth=2.0, marker="s", markersize=3.5, label="NB4 Myeloid MAX ChIP-TF — ALT Risk (G, 1bp del)")
    ax_d.fill_between(x_m, r_m, a_m, where=(a_m > r_m), color=C_TEAL, alpha=0.22)
    ax_d.axvline(0.0, color=C_RED, linestyle=":", linewidth=1.2)
    ax_d.set_xlabel("Distance from rs35306732 (chr13:53,194,927 GT>G) [kb]", fontweight="bold")
    ax_d.set_ylabel("Predicted MAX ChIP-TF Signal (NB4)", fontweight="bold")
    ax_d.set_ylim(0, 175)
    ax_d.set_title("D. rs35306732 (OLFM4, GWAS-Inf OR=1.100): Upgraded Tier B Myeloid MAX Gain", fontweight="bold", loc="left", pad=8)
    ax_d.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.6)
    ax_d.text(
        0.02, 0.94,
        "Previously masked by abs_q truncation bug!\n"
        "• AG1: 41 tracks |raw|>=0.1\n"
        "• MAX ChIP-TF: K562 +0.3944, NB4 +0.3595, HUVEC +0.3200\n"
        "• AG2 CD14+ Monocyte: METHYLATION +0.2155, DNASE +0.1464\n"
        "• 0 ENCODE cCREs within ±2.5 kb | 4 Open Targets L2G sets",
        transform=ax_d.transAxes, va="top", fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#ECFDF5", edgecolor=C_TEAL, linewidth=0.7),
    )
    apply_publication_spines(ax_d)

    fig.suptitle(
        "DecodeME GWAS × AlphaGenome (v1 & v2) Multi-Modal Regulatory & Splicing Triangulation (GRCh38)",
        fontsize=13.5, fontweight="bold", y=0.985, color="#0F172A",
    )
    fig.text(
        0.5, 0.008,
        "Non-commercial research visualization (AlphaGenome Terms of Service; Avsec et al. 2026 Nature; Cheng et al. 2026; Gayoso et al. 2026; DecodeME 2025). Molecular predictions only; not clinical advice.",
        ha="center", fontsize=7.6, color="#475569", style="italic",
    )
    out_p = FIG_DIR / "Fig4_DecodeME_AlphaGenome_Tracks.png"
    fig.savefig(out_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_p} ({out_p.stat().st_size:,} bytes)")


# ---------------------------------------------------------------------------
# FIGURE 5: Foldseek Strict Human-Virus 3D Structural Mimicry Controlled Audit
# ---------------------------------------------------------------------------
def build_fig5() -> None:
    set_safe_plot_style()
    rows = read_csv_rows(RES_V4 / "MECFS_v4_Foldseek_HumanVirus_Mimicry.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.2), facecolor="white", gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.28})

    genes = [r["gene"] for r in rows]
    hcmv = np.array([int(r["hcmv_hhv5_strict_n"]) for r in rows])
    hhv6 = np.array([int(r["hhv6_strict_n"]) for r in rows])
    hhv7 = np.array([int(r["hhv7_strict_n"]) for r in rows])
    kshv = np.array([int(r["kshv_hhv8_strict_n"]) for r in rows])
    excl = np.array([int(r["excluded_nonhuman_herpes_sig"]) for r in rows])
    tot = np.array([int(r["strict_human_virus_sig_n"]) for r in rows])

    x = np.arange(len(genes))
    ax1.bar(x, hcmv, color=C_NAVY, width=0.58, label="HCMV (HHV-5)")
    ax1.bar(x, hhv6, bottom=hcmv, color=C_BLUE, width=0.58, label="HHV-6A/6B")
    ax1.bar(x, hhv7, bottom=hcmv + hhv6, color=C_TEAL, width=0.58, label="HHV-7")
    ax1.bar(x, kshv, bottom=hcmv + hhv6 + hhv7, color=C_VERMIL, width=0.58, label="KSHV (HHV-8)")
    ax1.axhline(210, color=C_RED, linestyle="--", linewidth=1.3, label="CTRL_RHO GPCR Fold Baseline (210)")

    for i, (t, ex) in enumerate(zip(tot, excl, strict=True)):
        lbl = f"{t}" + (f"\n(-{ex} animal)" if ex > 0 else "")
        ax1.text(i, t + 6, lbl, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#0F172A")

    ax1.set_xticks(x)
    ax1.set_xticklabels(genes, rotation=20, ha="right", fontweight="bold")
    ax1.set_ylabel("Strict Human-Virus BFVD v3 Hits (prob ≥ 0.9, E ≤ 1e-3)", fontweight="bold")
    ax1.set_ylim(0, 295)
    ax1.set_title("A. Strict Human-Virus 3D Homolog Counts (EBV/HHV-4 = 0 Across All 7)", fontweight="bold", loc="left", pad=8)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.7)
    ax1.text(
        0.31, 0.72,
        "Strict Taxonomy Audit:\n• 0 significant Human EBV (HHV-4) hits!\n• Excluded Murid HV-4 & Cercopithecine HV-5\n• ADRB2 (75) & CHRM3 (26) < CTRL_RHO (210)",
        transform=ax1.transAxes, fontsize=7.5, va="top",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF2F2", edgecolor=C_RED, linewidth=0.8),
    )
    apply_publication_spines(ax1)

    # Panel B: Best Human-Virus Alignment Strength (-log10 E-value) + PDB100 US28 confirmation
    neglog_e = []
    bar_cols = []
    for r in rows:
        ev = r["best_human_virus_eval"]
        v = -math.log10(float(ev)) if ev else 0.0
        neglog_e.append(v)
        if r["gene"] in ("AGTR1", "EDNRA"):
            bar_cols.append(C_VERMIL)
        elif r["gene"].startswith("CTRL"):
            bar_cols.append(C_SLATE)
        elif v > 0:
            bar_cols.append(C_BLUE)
        else:
            bar_cols.append(C_LIGHT)

    y = np.arange(len(genes))
    bars2 = ax2.barh(y, neglog_e, color=bar_cols, height=0.6, edgecolor="#1E293B", linewidth=0.6)
    rho_val = -math.log10(1.171e-7)
    ax2.axvline(rho_val, color=C_RED, linestyle="--", linewidth=1.3, label=f"CTRL_RHO Baseline (-log10 E = {rho_val:.2f})")
    ax2.set_yticks(y)
    ax2.set_yticklabels(genes, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlabel("Best Strict Human-Virus Alignment Strength (-log10 E-value)", fontweight="bold")
    ax2.set_xlim(0, 16.5)
    ax2.set_title("B. Mimicry Excess Above Class-A GPCR Fold Control (CTRL_RHO)", fontweight="bold", loc="left", pad=8)

    ann_map = {
        "AGTR1": "E=7.2e-13 (+5.21 log10 vs RHO)\nKSHV vGPCR & HCMV US28 (PDB 4XT1/4XT3/7RKN)",
        "EDNRA": "E=1.8e-10 (+2.81 log10 vs RHO)\nKSHV vGPCR & HCMV US28 (4XT1)",
        "ADRB2": "E=2.1e-08 (+0.76; count < RHO)",
        "CHRM3": "E=3.2e-06 (-1.44; weaker than RHO)",
        "WASF3_WHD": "0 viral hits (clean negative)",
        "CTRL_RHO": "E=1.2e-07 (7TM fold baseline)",
        "CTRL_GAPDH": "0 human-virus hits (clean negative)",
    }
    for bar, val, g in zip(bars2, neglog_e, genes, strict=True):
        ax2.text(val + 0.22, bar.get_y() + bar.get_height() / 2, ann_map[g], va="center", fontsize=7.5, color="#0F172A")
    ax2.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.7)
    apply_publication_spines(ax2)

    fig.suptitle(
        "Foldseek 3D Viral Structural Mimicry Audit: Vascular GPCRs (AGTR1/EDNRA) vs. Fold-Matched Controls",
        fontsize=12.8, fontweight="bold", y=0.98, color="#0F172A",
    )
    out_p = FIG_DIR / "Fig5_Foldseek_HumanVirus_3D_Mimicry.png"
    fig.savefig(out_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_p} ({out_p.stat().st_size:,} bytes)")


# ---------------------------------------------------------------------------
# FIGURE 6: ME/CFS Endotype Atlas & ClinicalTrials.gov Gap Audit (N=289)
# ---------------------------------------------------------------------------
def build_fig6(data_v4: Path) -> None:
    set_safe_plot_style()
    summary = json.loads(
        (data_v4 / "endotypes_trials" / "v4_trials_verified_summary.json").read_text(encoding="utf-8")
    )

    fig = plt.figure(figsize=(15.2, 9.6), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.05], width_ratios=[1.05, 1.15], hspace=0.38, wspace=0.28)

    # Panel A: Mutually exclusive Phase counts summing to 289
    ax_a = fig.add_subplot(gs[0, 0])
    ph_order = [
        "Not Applicable / Non-Drug",
        "Phase 2",
        "Phase 3",
        "Phase 4",
        "Phase 2/3",
        "Phase 1/2",
        "Phase 1",
        "Early Phase 1",
    ]
    ph_counts = [summary["phase_buckets_mutually_exclusive"].get(k, 0) for k in ph_order]
    ph_cols = [C_SLATE if "Non-Drug" in k else (C_NAVY if "2" in k or "3" in k else C_BLUE) for k in ph_order]
    y_p = np.arange(len(ph_order))
    bars = ax_a.barh(y_p, ph_counts, color=ph_cols, height=0.65, edgecolor="#1E293B", linewidth=0.5)
    ax_a.set_yticks(y_p)
    ax_a.set_yticklabels(ph_order, fontsize=8.5)
    ax_a.invert_yaxis()
    ax_a.set_xlabel("Number of Registered Interventional Trials (Sum = 289)", fontweight="bold")
    ax_a.set_xlim(0, 232)
    ax_a.set_title("A. ClinicalTrials.gov ME/CFS Interventional Landscape (N=289)", fontweight="bold", loc="left", pad=8)
    for bar, c in zip(bars, ph_counts, strict=True):
        ax_a.text(c + 3, bar.get_y() + bar.get_height() / 2, f"{c} ({100*c/289:.1f}%)", va="center", fontsize=8.0, fontweight="bold")
    ax_a.text(
        0.97, 0.14,
        "Condition Audit:\n• 134/289 literal ME/CFS\n• 172/289 incl. MeSH 'Fatigue Syndrome, Chronic'\n• 117/289 synonym-expanded fatigue/LC trials",
        transform=ax_a.transAxes, ha="right", va="bottom", fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor=C_SLATE, linewidth=0.7),
    )
    apply_publication_spines(ax_a)

    # Panel B: Transparency Deficit & Landmark Trial Readouts
    ax_b = fig.add_subplot(gs[0, 1])
    metrics_lbl = [
        "All ME/CFS Trials\nResults Posted\n(25/289)",
        "Supplement Trials\nResults Posted\n(0/38)",
        "Truly Stopped\nTrials (18/289;\nexcl. NCT07573709)",
        "Completed\nTrials\n(152/289)",
    ]
    metrics_pct = [25 / 289 * 100, 0.0, 18 / 289 * 100, 152 / 289 * 100]
    m_cols = [C_BLUE, C_RED, C_ORANGE, C_TEAL]
    xm = np.arange(len(metrics_lbl))
    b2 = ax_b.bar(xm, metrics_pct, color=m_cols, width=0.52, edgecolor="#1E293B", linewidth=0.6)
    ax_b.set_xticks(xm)
    ax_b.set_xticklabels(metrics_lbl, fontsize=7.6)
    ax_b.set_ylabel("Percentage of Audited Cohort (%)", fontweight="bold")
    ax_b.set_ylim(0, 86)
    ax_b.set_title("B. Reporting Deficit (0% Supplements) & Landmark Trial Reality Check", fontweight="bold", loc="left", pad=8)
    for bar, pct in zip(b2, metrics_pct, strict=True):
        ax_b.text(bar.get_x() + bar.get_width() / 2, pct + 1.6, f"{pct:.1f}%", ha="center", fontweight="bold", fontsize=8.4)

    ax_b.text(
        0.02, 0.97,
        "Live-Verified Landmark Readouts (ClinicalTrials.gov APIv2):\n"
        "[FAILED] BC 007 (NCT05911009, Ph2 N=119): COMPLETED - missed primary endpoint\n"
        "[FAILED] Rintatolimod (NCT05592418, Ph2 N=80): COMPLETED - missed primary endpoint\n"
        "[NULL]   PreVitaCOV B-Vitamins (NCT05638633, Ph3 N=310): p=0.85 vs placebo\n"
        "[NEG.]   RECLAIM Pentoxifylline/Ibudilast (NCT05513560, N=460): Negative prelim.\n"
        "[ACTIVE] ME/CFS NAC Ph2 (NCT04542161, N=95, ACTIVE_NOT_RECRUITING)\n"
        "[DONE]   Awaiting full readout: Temelimab (N=203), RECOVER-AUTONOMIC (N=381)",
        transform=ax_b.transAxes, va="top", fontsize=6.8,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#FEF2F2", edgecolor=C_RED, linewidth=0.8),
    )
    apply_publication_spines(ax_b)

    # Panel C (spanning full bottom width): 7-Endotype Stratification & Biomarker Readiness Heatmap
    ax_c = fig.add_subplot(gs[1, :])
    endotypes = [
        "E1: GPCR AutoAb / Vascular",
        "E2: Muscle Na+/Ca2+ / WASF3",
        "E3: Innate / Redox / Haptoglobin",
        "E4: Cytotoxic T/NK Severity Split",
        "E5: CNS CSF-MMP / Epigenetic*",
        "E6: MCAS / Histamine / POTS",
        "E7: Multisystem Pain / PAIS Cluster",
    ]
    axes_cols = [
        "Human Biomarker\nReplication",
        "DecodeME GWAS\nConvergence",
        "AFK Kinome /\n3D Mimicry",
        "Stratified Drug\nFeasibility (v3/v4)",
        "Active / Planned\nClinical Evidence",
    ]
    # Evidence strength scores (0-3) transparently grounded in our verified v3/v4 tables
    mat = np.array(
        [
            [2.0, 2.0, 3.0, 2.5, 2.0],  # E1: GRK5/2 + AGTR1/EDNRA Foldseek + CCPG1 + Ivabradine/RECOVER-AUTO (BC007 failed)
            [2.5, 2.5, 2.5, 2.5, 2.0],  # E2: 23Na-MRI + handgrip + WASF3/FBXL4/TAOK3 + 4-PBA/Creatine/OAA
            [2.5, 3.0, 2.5, 3.0, 2.5],  # E3: Hp2-1 (2 cohorts) + OLFM4/BTN2A2 + CSNK1D/NRF2 + DMF #1 + NAC Ph2
            [2.5, 2.5, 2.5, 2.0, 1.5],  # E4: CD69/CD38 vs CD28-CD57- + TAOK3 + CAMKL/AMPK + severity split
            [1.5, 2.5, 2.0, 2.0, 1.5],  # E5: CSF-MMP (no HC CSF) + EpiSwitch* (no disease ctrls) + CA10/CSNK1D
            [2.5, 1.5, 2.0, 2.5, 1.5],  # E6: Austrian n=383+687 MCAS/OI + SYK/GRK + H1/H2/ivabradine (avoid NAC/Quercetin)
            [2.0, 2.5, 1.5, 2.0, 1.5],  # E7: n=3,925 survey + CA10 pain coloc 92.8% + LDN needs Ph3
        ]
    )
    im = ax_c.imshow(mat, cmap="YlGnBu", aspect="auto", vmin=0.5, vmax=3.2)
    ax_c.grid(False)
    for edge in np.arange(-0.5, len(axes_cols), 1):
        ax_c.axvline(edge, color="white", linewidth=1.0)
    for edge in np.arange(-0.5, len(endotypes), 1):
        ax_c.axhline(edge, color="white", linewidth=1.0)
    ax_c.set_xticks(np.arange(len(axes_cols)))
    ax_c.set_xticklabels(axes_cols, fontweight="bold", fontsize=8.8)
    ax_c.set_yticks(np.arange(len(endotypes)))
    ax_c.set_yticklabels(endotypes, fontweight="bold", fontsize=8.6)
    ax_c.set_title(
        "C. 7-Endotype Translational Stratification Matrix (14 Verified PubMed Studies; *EpiSwitch PMID:41057909 lacks disease controls)",
        fontweight="bold", loc="left", pad=8,
    )
    cell_notes = [
        ["sCD26 / AutoAbs\n(PMID:33889154)", "CCPG1 lung/heart\n(rs7165327)", "GRK5/2 + HCMV US28\nAGTR1 (+5.2 log10)", "Autonomic / GRK5\n(BC 007 FAILED)", "RECOVER-AUTO\n(N=381 comp.)"],
        ["23Na-MRI + Grip\n(PMID:36494667)", "FBXL4 + TAOK3\n(muscle eQTL)", "WASF3 S230 +\nSTOML2 S332", "4-PBA / Creatine /\nOxaloacetate", "RESTORE ME +\nCreatine RCT"],
        ["Hp2-1 (n=140)\n(PMID:40877900)", "OLFM4 + BTN2A2\n+ RABGAP1L", "CSNK1D->NRF2 +\nTBK1/IKKε", "DMF (#1 DDI-clean)\n+ Fostamatinib*", "NAC Ph2 ME/CFS\n(NCT04542161)"],
        ["Mild vs Severe T/NK\n(PMID:41373029)", "TAOK3/SUDS3\n(spleen/CD14+)", "CAMKL/AMPK +\nNK Kinome", "Severity-gated\nimmunomodulation", "Rintatolimod LC\nFAILED Ph2"],
        ["CSF MMP (n=40) +\nEpiSwitch* (n=47)", "CA10 + STAU1\n(DLPFC eQTL)", "CSNK1D->PER2\ncircadian", "CNS CSNK1D / TBK1\n(v4 Track D)", "Temelimab Ph2\n(N=203 comp.)"],
        ["MCAS ~25.3%\n(PMID:41300853)", "Immune-OI\noverlap", "SYK / GRK\ndesen.", "H1/H2 + Mast stab.\n(Avoid NAC/Querc!)", "Cohort validated\n(needs RCT)"],
        ["n=3,925 PRO\n(PMID:40627388)", "CA10 pain coloc\n(PP = 92.8%)", "TRPM3 S1620\n(probe only)", "LDN / PEA-LUT\n(Avoid high B6)", "Awaiting LDN\nPhase 3 RCT"],
    ]
    for i in range(len(endotypes)):
        for j in range(len(axes_cols)):
            tc = "white" if mat[i, j] >= 2.4 else "#0F172A"
            ax_c.text(j, i, cell_notes[i][j], ha="center", va="center", fontsize=7.4, color=tc, fontweight="normal")
    cbar = fig.colorbar(im, ax=ax_c, fraction=0.018, pad=0.015)
    cbar.set_label("Evidence / Readiness (1=Pilot, 3=High)", fontsize=8.0)

    fig.suptitle(
        "ME/CFS Clinical Trial Attrition Gaps (N=289) & Multi-Modal 7-Endotype Stratification Atlas",
        fontsize=13.2, fontweight="bold", y=0.985, color="#0F172A",
    )
    out_p = FIG_DIR / "Fig6_MECFS_Endotypes_and_Trial_Gaps.png"
    fig.savefig(out_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_p} ({out_p.stat().st_size:,} bytes)")


# ---------------------------------------------------------------------------
# FIGURE 7: 3D Isoform Selectivity & Segregated ChEMBL/RDKit Medicinal Chemistry
# ---------------------------------------------------------------------------
def build_fig7() -> None:
    set_safe_plot_style()
    pockets = read_csv_rows(RES_V4 / "MECFS_v4_PDB_Isoform_Selectivity_Pockets.csv")
    leads = read_csv_rows(RES_CHEMBL / "MECFS_v4_ChEMBL_RDKit_Selectivity_Leads.csv")

    fig = plt.figure(figsize=(15.8, 11.4), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.15], width_ratios=[1.0, 1.15], hspace=0.35, wspace=0.25)

    # Panel A: 9-PDB Pocket Divergence Blueprint (<5A first shell vs 5-8A second shell)
    ax_a = fig.add_subplot(gs[0, 0])
    p_labels = [f"{r['pdb_id']} ({r['crystal_kinase']}/{r['paralog_isoform']}, {r['ligand_ccd']})" for r in pockets]
    d5 = np.array([int(r["divergent_lt5A_count"]) for r in pockets])
    d58 = np.array([int(r["divergent_5_8A_count"]) for r in pockets])
    yp = np.arange(len(p_labels))
    ax_a.barh(yp - 0.17, d5, height=0.34, color=C_VERMIL, label="First-shell divergent (<5.0 Å)")
    ax_a.barh(yp + 0.17, d58, height=0.34, color=C_BLUE, label="Second-shell divergent (5.0–8.0 Å)")
    ax_a.set_yticks(yp)
    ax_a.set_yticklabels(p_labels, fontsize=8.2, fontweight="bold")
    ax_a.invert_yaxis()
    ax_a.set_xlabel("Count of Isoform-Divergent Pocket Residues", fontweight="bold")
    ax_a.set_xlim(0, 22)
    ax_a.set_title("A. 9-PDB 3D Co-Crystal Pocket Divergence Blueprint", fontweight="bold", loc="left", pad=8)
    key_handles = {
        "6RCG": "0 <5Å; 2nd-shell T67/S67",
        "9SIX": "0 <5Å; T67/S67, R69/K69",
        "4HNI": "0 <5Å; +F55→I55 (7.89Å)",
        "4EUU": "F88/Y88, P90/S90, C91/S91",
        "4IM0": "F88/Y88, P90/S90, T96/S96",
        "4TND": "R470/G475, T264/D272",
        "8UAP": "C474→A479 (2.66Å cov.)",
        "3V5W": "A321→E315 (2.84Å), A480→K475",
        "5UKL": "A321→E315 (2.91Å), D272→T264",
    }
    for i, r in enumerate(pockets):
        mx = max(d5[i], d58[i])
        ax_a.text(mx + 0.35, i, key_handles[r["pdb_id"]], va="center", fontsize=7.3, color="#0F172A")
    ax_a.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.5)
    apply_publication_spines(ax_a)

    # Panel B: ChEMBL Same-Document Matched Selectivity vs CNS MPO + Alert Screening
    ax_b = fig.add_subplot(gs[0, 1])
    pair_colors = {
        "CSNK1D_vs_CSNK1E": C_NAVY,
        "TBK1_vs_IKBKE": C_TEAL,
        "GRK5_vs_GRK2": C_PURPLE,
    }
    for r in leads:
        fa = float(r["fold_a_over_b"])
        fb = float(r["fold_b_over_a"])
        best_fold = max(fa, fb)
        x_val = math.log10(max(best_fold, 1.0))
        y_val = float(r["CNS_MPO"])
        clean = r["All_Alerts_Clean"] == "True"
        col = pair_colors.get(r["pair"], C_SLATE)
        if clean:
            ax_b.scatter(x_val, y_val, c=col, s=52, alpha=0.82, edgecolors="#0F172A", linewidth=0.5, marker="o", zorder=3)
        else:
            ax_b.scatter(x_val, y_val, c=C_RED, s=58, alpha=0.88, marker="X", linewidth=0.7, zorder=4)

    ax_b.axhline(4.0, color=C_TEAL, linestyle="--", linewidth=1.1, label="CNS MPO ≥ 4.0 (BBB target)")
    ax_b.axvline(1.0, color=C_ORANGE, linestyle=":", linewidth=1.1, label="≥10× Isoform Selectivity")

    # Annotate flagship leads cleanly in pure whitespace without marker/line collisions
    ann_specs = {
        "CHEMBL4855324": ("CHEMBL4855324\n(654× CSNK1D)", (-24, 24)),
        "CHEMBL3923163": ("CHEMBL3923163\n(60× CSNK1D)", (34, -18)),
        "CHEMBL2069623": ("PF-4800567\n(22× CSNK1E, MPO 5.34)", (-118, 4)),
        "CHEMBL3915353": ("CHEMBL3915353\n(12× TBK1, MPO 4.10)", (-112, 34)),
        "CHEMBL3093260": ("CHEMBL3093260\n(14× rev. GRK5)", (-118, 22)),
        "CHEMBL4742990": ("CHEMBL4742990\n(750× GRK2, MPO 5.41)", (-108, -14)),
        "CHEMBL6159900": ("CHEMBL6159900\n(Brenk: Michael acc.)", (14, -22)),
        "PDB:W2T": ("CCG273441\n(Cov. Cys474, Brenk)", (-96, 22)),
    }
    for r in leads:
        cid = r["chembl_id"]
        if cid in ann_specs:
            fa = float(r["fold_a_over_b"])
            fb = float(r["fold_b_over_a"])
            xv = math.log10(max(fa, fb, 1.0))
            yv = float(r["CNS_MPO"])
            txt, offset = ann_specs[cid]
            ax_b.annotate(
                txt, xy=(xv, yv), xytext=offset, textcoords="offset points",
                fontsize=7.2, fontweight="bold",
                color=C_RED if r["All_Alerts_Clean"] != "True" else "#0F172A",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.82),
                arrowprops=dict(arrowstyle="->", color="#64748B", lw=0.75, shrinkA=2, shrinkB=4),
                zorder=6,
            )

    n_flagged = sum(1 for r in leads if r["All_Alerts_Clean"] != "True")
    ax_b.set_xlabel("Same-Document Matched Isoform Selectivity  log10(Max Fold Ratio)", fontweight="bold")
    ax_b.set_ylabel("Pfizer CNS MPO Score (0–6)", fontweight="bold")
    ax_b.set_xlim(-0.08, 3.68)
    ax_b.set_ylim(0.5, 6.15)
    ax_b.set_title(f"B. Same-Doc ChEMBL Leads (n={len(leads)}): Selectivity vs. CNS MPO & Alert Audit", fontweight="bold", loc="left", pad=8)
    leg_b = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_NAVY, markersize=7, label="CSNK1D/E (Clean)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_TEAL, markersize=7, label="TBK1/IKBKE (Clean)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_PURPLE, markersize=7, label="GRK5/GRK2 (Clean)"),
        plt.Line2D([0], [0], marker="X", color="w", markerfacecolor=C_RED, markersize=7.5, label=f"PAINS / Brenk Flagged (n={n_flagged})"),
    ]
    ax_b.legend(handles=leg_b, loc="lower left", frameon=True, facecolor="white", fontsize=7.4)
    apply_publication_spines(ax_b)

    # Panel C: RDKit ACS-1996 2D Chemical Structures of 6 Alert-Free Flagship Leads
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 6, subplot_spec=gs[1, :], wspace=0.08)
    lead_map = {r["chembl_id"]: r for r in leads}
    flagships = [
        ("CHEMBL4855324", "CSNK1D 654× (4 nM)", C_NAVY),
        ("CHEMBL2069623", "PF-4800567: CSNK1E 22×", C_NAVY),
        ("CHEMBL3915353", "TBK1 12× | CNS MPO 4.10", C_TEAL),
        ("CHEMBL3125728", "TBK1 12× (143 nM)", C_TEAL),
        ("CHEMBL3093260", "GRK5 14× (Reversible)", C_PURPLE),
        ("CHEMBL4742990", "GRK2 750× | CNS MPO 5.41", C_PURPLE),
    ]
    for idx, (cid, subtitle, col) in enumerate(flagships):
        ax_m = fig.add_subplot(gs_c[0, idx])
        r = lead_map[cid]
        img = draw_acs1996_mol(r["smiles"], width=420, height=340)
        ax_m.imshow(img)
        ax_m.set_xticks([])
        ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_visible(True)
            sp.set_edgecolor(col)
            sp.set_linewidth(1.3)
        ax_m.set_title(f"{cid}\n{subtitle}", fontsize=8.0, fontweight="bold", color=col, pad=5)
        ax_m.set_xlabel(
            f"MW {float(r['MW']):.0f} | cLogP {float(r['cLogP']):.1f}\nMPO {float(r['CNS_MPO']):.2f} | QED {float(r['QED']):.2f} | Clean",
            fontsize=7.3, color="#1E293B", labelpad=4,
        )

    fig.text(
        0.125, 0.432, "C. Alert-Free Flagship Chemical Scaffolds (RDKit ACS-1996 2D Depictions; Segregated ChEMBL CC BY-SA 3.0 Source)",
        fontsize=10.3, fontweight="bold", color="#0F172A",
    )
    fig.suptitle(
        "ME/CFS Kinase Isoform Selectivity Blueprints: 9 PDB Co-Crystals × Same-Document ChEMBL/RDKit Audit",
        fontsize=13.2, fontweight="bold", y=0.985, color="#0F172A",
    )
    fig.text(
        0.5, 0.015,
        "License: CC BY-SA 3.0 (ChEMBL bioactivity & structures + RCSB PDB CC0 co-crystal stats + RDKit BSD-3; strictly segregated from CC BY-NC 4.0 AlphaFold/AlphaGenome figures). Preclinical research only.",
        ha="center", fontsize=7.5, color="#475569", style="italic",
    )
    out_p = FIG_DIR / "Fig7_Isoform_Selectivity_Medicinal_Chemistry.png"
    fig.savefig(out_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_p} ({out_p.stat().st_size:,} bytes)")


# ---------------------------------------------------------------------------
# FIGURE 8: 16-Supplement Clinical Evidence vs. Co-Medication DDI/Risk Matrix
# ---------------------------------------------------------------------------
def build_fig8() -> None:
    set_safe_plot_style()
    rows = read_csv_rows(RES_V4 / "MECFS_v4_Supplements_Evidence_DDI_Audit.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.9), facecolor="white", gridspec_kw={"width_ratios": [1.3, 1.0], "wspace": 0.28})

    # Panel A: Evidence Score (0-5) vs Safety & ME/CFS DDI Risk Score (0-5)
    ax1.axvspan(2.2, 4.45, ymin=0.0, ymax=0.45, color="#DCFCE7", alpha=0.45, zorder=0)
    ax1.axvspan(-0.15, 2.2, ymin=0.55, ymax=1.0, color="#FEE2E2", alpha=0.55, zorder=0)
    ax1.axvspan(-0.15, 1.3, ymin=0.0, ymax=0.55, color="#F1F5F9", alpha=0.65, zorder=0)

    short_names = {
        "Oxaloacetate (Anhydrous Enol-OAA)": "Oxaloacetate\n(RESTORE ME p=0.0039*)",
        "Creatine Monohydrate": "Creatine\n(PCC RCT + 3T MRS)",
        "Coenzyme Q10 (Ubiquinol/Ubiquinone) + NADH": "CoQ10+NADH\n(within-grp; warfarin)",
        "Vitamin D3 (Cholecalciferol)": "Vitamin D3\n(confounded; <30 ng/mL)",
        "N-Acetylcysteine (NAC)": "NAC\n(Ph2 NCT04542161;\nMCAS histamine!)",
        "Vitamin B12 (Cobalamin) + B-Complex / B6 Audit": "B12 / B-Complex\n(PreVitaCOV NULL p=0.85;\nB6 neuropathy!)",
        "Thiamine (Vitamin B1 / Sulbutiamine / TTFD)": "Thiamine B1\n(PreVitaCOV NULL)",
        "Nicotinamide Riboside (NR)": "NR\n(DB-RCT NULL p=0.59)",
        "Acetyl-L-Carnitine (ALC) / L-Carnitine": "ALC / Carnitine\n(no placebo; TMAO)",
        "Luteolin (Ultramicronized PEA + Luteolin)": "PEA + Luteolin\n(LC olfaction RCT)",
        "Quercetin": "Quercetin\n(CYP3A4/P-gp/Ivabradine\nHIGH HAZARD!)",
        "Alpha-Lipoic Acid (R-ALA / ALA)": "ALA",
        "D-Ribose": "D-Ribose (2006 pilot)",
        "Melatonin": "Melatonin (CFS NULL)",
        "Sulforaphane (Glucoraphanin + Myrosinase)": "Sulforaphane\n(NRF2/DMF parallel)",
        "TUDCA (Tauroursodeoxycholic Acid)": "TUDCA\n(ER-stress/4-PBA;\nALS Ph3 failed)",
    }

    offsets = {
        "Oxaloacetate (Anhydrous Enol-OAA)": (-24, 16),
        "Creatine Monohydrate": (-20, -26),
        "Coenzyme Q10 (Ubiquinol/Ubiquinone) + NADH": (16, -6),
        "Vitamin D3 (Cholecalciferol)": (14, -4),
        "N-Acetylcysteine (NAC)": (12, 4),
        "Vitamin B12 (Cobalamin) + B-Complex / B6 Audit": (12, 2),
        "Thiamine (Vitamin B1 / Sulbutiamine / TTFD)": (12, -16),
        "Nicotinamide Riboside (NR)": (-42, 12),
        "Acetyl-L-Carnitine (ALC) / L-Carnitine": (-10, 26),
        "Luteolin (Ultramicronized PEA + Luteolin)": (6, -24),
        "Quercetin": (12, -14),
        "Alpha-Lipoic Acid (R-ALA / ALA)": (-48, 16),
        "D-Ribose": (-46, -20),
        "Melatonin": (-92, -4),
        "Sulforaphane (Glucoraphanin + Myrosinase)": (12, -34),
        "TUDCA (Tauroursodeoxycholic Acid)": (12, 26),
    }

    # Slight deterministic jitter for visually overlapping identical coordinates
    jitter_map = {
        "Oxaloacetate (Anhydrous Enol-OAA)": (0.04, 0.08),
        "Creatine Monohydrate": (-0.04, -0.08),
        "Acetyl-L-Carnitine (ALC) / L-Carnitine": (0.06, 0.08),
        "Luteolin (Ultramicronized PEA + Luteolin)": (-0.06, -0.04),
        "Alpha-Lipoic Acid (R-ALA / ALA)": (-0.07, 0.06),
        "Melatonin": (-0.04, -0.09),
        "TUDCA (Tauroursodeoxycholic Acid)": (0.07, 0.04),
    }

    for r in rows:
        name = r["supplement"]
        ev = float(r["evidence_score_0_5"])
        rk = float(r["risk_ddi_score_0_5"])
        jx, jy = jitter_map.get(name, (0.0, 0.0))
        ev_p, rk_p = ev + jx, rk + jy

        if rk >= 3.0:
            col = C_RED
        elif ev >= 3.0:
            col = C_TEAL
        elif ev <= 0.6:
            col = C_SLATE
        elif "Sulforaphane" in name or "TUDCA" in name:
            col = C_PURPLE
        else:
            col = C_BLUE

        ax1.scatter(ev_p, rk_p, s=115, c=col, edgecolors="#0F172A", linewidth=0.9, zorder=4)
        ox, oy = offsets[name]
        ax1.annotate(
            short_names[name], xy=(ev_p, rk_p), xytext=(ox, oy), textcoords="offset points",
            fontsize=7.2, fontweight="bold" if (rk >= 3.0 or ev >= 3.0 or "Sulforaphane" in name) else "normal",
            color=C_RED if rk >= 3.0 else "#0F172A",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.6),
        )

    ax1.axhline(2.5, color="#94A3B8", linestyle="--", linewidth=0.9)
    ax1.axvline(2.2, color="#94A3B8", linestyle="--", linewidth=0.9)
    ax1.set_xlim(-0.15, 4.42)
    ax1.set_ylim(0.3, 5.1)
    ax1.set_xlabel("ME/CFS Clinical Trial Evidence Score (0 = Proven NULL RCT → 5 = Replicated Phase 3)", fontweight="bold", fontsize=9.0)
    ax1.set_ylabel("ME/CFS DDI & Subgroup Safety Risk (0 = Minimal → 5 = High Hazard)", fontweight="bold", fontsize=9.0)
    ax1.set_title("A. 16-Supplement Evidence vs. Safety/DDI Risk Quadrant", fontweight="bold", loc="left", pad=8)
    ax1.text(4.32, 2.40, "LOW-DDI / ENCOURAGING\n(Needs Indep. ME/CFS RCT)", ha="right", va="top", fontsize=7.4, color="#166534", fontweight="bold")
    ax1.text(-0.05, 4.90, "HIGH DDI / SUBGROUP HAZARD\n(Avoid w/ Ivabradine, High B6, MCAS)", ha="left", va="top", fontsize=7.4, color=C_RED, fontweight="bold")
    ax1.text(-0.05, 0.48, "PROVEN NULL RCTs / UNPROVEN PILOTS", ha="left", fontsize=7.2, color="#475569", fontweight="bold")
    apply_publication_spines(ax1)

    # Panel B: Physicochemical Bioavailability & BBB Hurdles (TPSA vs MW from PubChem)
    supps_sorted = sorted(rows, key=lambda r: float(r["TPSA"]), reverse=True)
    s_lbls = [r["supplement"].split(" (")[0].replace("Coenzyme Q10", "CoQ10 (+NADH)") for r in supps_sorted]
    tpsas = [float(r["TPSA"]) for r in supps_sorted]
    mws = [float(r["MW"]) for r in supps_sorted]
    yb = np.arange(len(s_lbls))
    b_cols = [C_RED if (t > 120 or m > 500) else (C_ORANGE if t > 90 else C_TEAL) for t, m in zip(tpsas, mws, strict=True)]

    bars_b = ax2.barh(yb, tpsas, color=b_cols, height=0.65, edgecolor="#1E293B", linewidth=0.5)
    ax2.axvline(90, color=C_TEAL, linestyle="--", linewidth=1.1, label="BBB TPSA guideline (≤90 Å²)")
    ax2.axvline(140, color=C_RED, linestyle=":", linewidth=1.1, label="Oral Veber TPSA limit (140 Å²)")
    ax2.set_yticks(yb)
    ax2.set_yticklabels(s_lbls, fontsize=8.0)
    ax2.invert_yaxis()
    ax2.set_xlabel("Topological Polar Surface Area — TPSA (Å², PubChem)", fontweight="bold")
    ax2.set_xlim(0, 560)
    ax2.set_title("B. PubChem Oral/BBB Absorption Hurdles (TPSA & MW)", fontweight="bold", loc="left", pad=8)
    for bar, t, m in zip(bars_b, tpsas, mws, strict=True):
        extra = " [XLogP=19.4!]" if m > 800 and m < 900 else ""
        ax2.text(
            t + 6, bar.get_y() + bar.get_height() / 2,
            f"{t:.0f} Å² (MW {m:.0f}){extra}",
            va="center", fontsize=7.2, color="#0F172A",
            bbox=dict(boxstyle="square,pad=0.12", facecolor="white", edgecolor="none", alpha=0.84),
        )
    ax2.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.5)
    apply_publication_spines(ax2)

    fig.suptitle(
        "ME/CFS Dietary Supplements Audit (n=16): Verified Trial Evidence, Bioavailability & Co-Medication DDI Hazards",
        fontsize=12.8, fontweight="bold", y=0.985, color="#0F172A",
    )
    fig.text(
        0.5, 0.006,
        "*Oxaloacetate RESTORE ME is an industry-funded single-center RCT awaiting independent Phase 3 replication. Research synthesis only — NOT medical advice; review all supplements & drug interactions with a physician.",
        ha="center", fontsize=7.4, color="#475569", style="italic",
    )
    out_p = FIG_DIR / "Fig8_Supplements_Evidence_vs_Risk_Matrix.png"
    fig.savefig(out_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_p} ({out_p.stat().st_size:,} bytes)")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate v4.0 ME/CFS 300-DPI Publication Figures")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_V4)
    args = parser.parse_args()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    build_fig4(args.data_dir)
    build_fig5()
    build_fig6(args.data_dir)
    build_fig7()
    build_fig8()
    print("ALL 5 v4 FIGURES GENERATED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
