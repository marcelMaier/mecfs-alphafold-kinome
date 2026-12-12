"""
Generate all 4 Publication-Grade 300-DPI Figures (Fig 9 - Fig 12) for ME/CFS v5.0.

Figures generated into figures/:
- Fig9_TAOK3_and_SuSiE_AlphaGenome_FineMap.png (CC BY-NC 4.0 + AlphaGenome Addendum)
    1000G Phase 3 GBR LD-verified SuSiE fine-mapping, AG1 vs AG2 CD14+ monocyte separation,
    and TAOK3 Exon 11 / Intron 11 (118201463:118212913) / Exon 12 locus schematic + published
    Davis 2011 (PMID:22037378) Ruboxistaurin TAOK3/1/2 profile (zero ChEMBL table derivations).
- Fig10_TyrosineKinome_and_Overlooked_Repurposing_Atlas.png (CC BY-NC 4.0)
    Overlooked FDA-approved 0-trial repurposing landscape (Nerandomilast, Elamipretide,
    Deucravacitinib, Remibrutinib, Seladelpar, Elafibranor, Anifrolumab, Dupilumab,
    Empagliflozin, Avacopan, Iptacopan, Rilzabrutinib, Fenebrutinib, VENT-03) vs clinical
    safety traps & negative benchmarks (Tolebrutinib CRL, Efgartigimod POTS miss, JAK Boxed),
    plus STRING v12 dual-threshold summary (>=0.400 & >=0.700).
- Fig11_GPCR_Linear_Epitope_Mimicry_Audit.png (CC BY-NC 4.0)
    Honest CLEAN NEGATIVE across all 5 human viruses (deduplicated n_ctrl=8 excluding identical
    paralog OPN1MW==OPN1LW; ECL2 x HCMV 2-sided p=0.0127, BH-FDR=0.1265, subfamily p=0.0667,
    Fisher perm p=0.0537 / 10-test FDR=0.5365, All-9 p=0.1124) + length-confounded intracellular
    [RK]{3,} audit (4/9 vs 1/10, p=0.1409; median 427 aa vs 342 aa).
- Fig12_3D_Selectivity_Pockets_and_Cofolding_Blueprints.png (CC BY-SA 3.0 — segregated!)
    6 ray-traced PyMOL 3D pocket comparison renders built strictly from experimental RCSB PDB
    (CC0 1.0) co-crystals (GRK5 8UAP/GRK2 3V5W, TBK1 4EUU/4IM0, CSNK1D 6RCG/CSNK1E 4HNI,
    TAOK3 6BDN/TAOK2 2GCD, TYK2 6NZP/JAK1 4L00, PDE4B 4KP6) paired with the 9+ co-folding
    blueprint specifications (ZERO AlphaFold DB or AlphaGenome prediction outputs).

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
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = REPO_ROOT / "figures"
RES_V5 = REPO_ROOT / "results" / "v5"

# Okabe-Ito colorblind-safe palette
C_NAVY = "#0B4F6C"
C_BLUE = "#0072B2"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_VERMIL = "#D55E00"
C_RED = "#B91C1C"
C_PURPLE = "#7E22CE"
C_SLATE = "#64748B"
C_LIGHT = "#E2E8F0"


def set_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.8,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.2,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
            "legend.fontsize": 7.8,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "axes.grid": True,
            "grid.alpha": 0.25,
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
# Figure 9: DecodeME SuSiE LD-Verified AlphaGenome Fine-Mapping & TAOK3
# =====================================================================
def generate_fig9() -> Path:
    fm_rows = read_csv(RES_V5 / "MECFS_v5_DecodeME_SuSiE_AlphaGenome_FineMap.csv")

    fig = plt.figure(figsize=(14.2, 8.6), facecolor="white")
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.25, 1.0], height_ratios=[1.05, 1.0], wspace=0.28, hspace=0.36)

    # Panel A: 1000G Phase 3 GBR LD (r^2) vs AlphaGenome 1 Max |raw_score|
    ax_a = fig.add_subplot(gs[:, 0])
    clean_spines(ax_a)

    # Separate variants with numeric 1000G GBR r^2 vs unindexed indels / chr12 poly-T LD gap
    for r in fm_rows:
        ag1_max = float(r["ag1_max_abs_raw"])
        status = r["ag1_vs_ag2_status"]

        if r["ld_1000g_gbr_r2"]:
            x_val = float(r["ld_1000g_gbr_r2"])
            is_gap = False
        else:
            x_val = 0.08 if "chr12" in r["locus"] else 0.16
            is_gap = True

        if status == "AG1_Null_AG2_Active":
            col, mk, sz = C_PURPLE, "D", 85
        elif "SPLICE" in r["ag1_top1_mod"]:
            col, mk, sz = C_VERMIL, "s", 95
        elif is_gap:
            col, mk, sz = C_SLATE, "^", 65
        elif x_val >= 0.999:
            col, mk, sz = C_NAVY, "o", 95
        else:
            col, mk, sz = C_BLUE, "o", 70

        ax_a.scatter(x_val, ag1_max, c=col, marker=mk, s=sz, edgecolors="white", linewidth=0.8, zorder=4)

    # Shaded regions for LD tiers
    ax_a.axvspan(0.0, 0.25, color="#F1F5F9", alpha=0.85, zorder=1)
    ax_a.axvline(0.25, color=C_SLATE, linestyle=":", linewidth=1.0, zorder=2)
    ax_a.axvline(0.80, color=C_TEAL, linestyle="--", linewidth=0.9, alpha=0.7, zorder=2)
    ax_a.axhline(0.10, color=C_SLATE, linestyle=":", linewidth=0.9, zorder=2)

    ax_a.text(0.125, 1.24, "Indels / chr12\npoly-T LD gap\n(not in 1000G GBR)", ha="center", va="top", fontsize=7.5, color="#475569", fontweight="bold")
    ax_a.text(0.91, 1.24, "High-LD Tier\n(r² ≥ 0.80)", ha="center", va="top", fontsize=7.6, color=C_TEAL, fontweight="bold")
    ax_a.text(0.27, 0.115, "AG1 threshold |raw| = 0.10", fontsize=7.3, color=C_SLATE)

    # Curated non-overlapping annotations for top LD-verified hits
    annots = [
        (1.000, 1.1201, "rs6019519 (STAU1)\nr²=1.000 | DNASE -1.12", (-145, -36), C_NAVY),
        (1.000, 0.6009, "rs8035778 (RSL24D1)\nr²=1.000 | RUNX3 -0.60\n(1,342 AG1; 375 AG2)", (-165, 22), C_NAVY),
        (0.8028, 0.5400, "rs2075678 (CSE1L)\nr²=0.803 | SPLICE +0.540\n(q=+0.999)", (-155, -16), C_VERMIL),
        (0.9259, 0.3386, "rs6095352 (DDX27)\nr²=0.926 | DNASE -0.34", (-148, 22), C_BLUE),
        (0.6519, 0.2827, "rs35209552 (STAU1)\nr²=0.652 | SPLICE +0.283", (-148, 20), C_VERMIL),
        (1.000, 0.2807, "rs9425755 (GAS5)\nr²=1.000 | DNASE -0.28", (-138, -24), C_NAVY),
        (1.000, 0.2341, "rs12937096 (CA10)\nr²=1.000 | MYC -0.23", (-138, -42), C_NAVY),
        (0.7433, 0.0965, "rs12453010 (CA10)\nr²=0.743 | AG1-null,\n135 AG2 METH -0.41!", (-125, -42), C_PURPLE),
        (0.08, 0.1838, "chr12 TAOK3 indels\n(rs761219744 / rs17512652;\nrs34175555 max r²≤0.405)", (18, 28), "#334155"),
    ]
    for x, y, txt, offset, col in annots:
        ax_a.annotate(
            txt,
            xy=(x, y),
            xytext=offset,
            textcoords="offset points",
            fontsize=7.2,
            color=col,
            fontweight="bold" if col in (C_NAVY, C_VERMIL, C_PURPLE) else "normal",
            bbox=dict(boxstyle="round,pad=0.23", fc="white", ec=col, alpha=0.94, lw=0.8),
            arrowprops=dict(arrowstyle="->", color=col, lw=0.85, shrinkA=0, shrinkB=4),
            zorder=5,
        )

    ax_a.set_xlim(-0.02, 1.08)
    ax_a.set_ylim(-0.04, 1.30)
    ax_a.set_xlabel("Live 1000G Phase 3 GBR LD (r²) vs. DecodeME Locus Lead SNP")
    ax_a.set_ylabel("AlphaGenome 1 Max |raw_score| Across All Modalities")
    ax_a.set_title("A. 1000G GBR LD-Verified SuSiE Credible-Set Fine-Mapping (N = 26)", fontweight="bold", pad=8)

    leg_handles = [
        mpatches.Patch(color=C_NAVY, label="Perfect LD (r² = 1.000)"),
        mpatches.Patch(color=C_VERMIL, label="Primary Splicing Hit (CSE1L / STAU1)"),
        mpatches.Patch(color=C_PURPLE, label="AG1-Null but AG2-Active (e.g., 135 tracks)"),
        mpatches.Patch(color=C_SLATE, label="Indel / chr12 Poly-T LD Gap"),
    ]
    ax_a.legend(handles=leg_handles, loc="upper left", bbox_to_anchor=(0.25, 0.98), frameon=True, facecolor="white", framealpha=0.95, fontsize=7.3)

    # Panel B: AG1 vs AG2 CD14+ Monocyte Separation (Addressing AG1-Null vs AG2-Active Correction)
    ax_b = fig.add_subplot(gs[0, 1])
    clean_spines(ax_b)

    status_order = [
        ("AG1_and_AG2_Active", "AG1 + AG2\nActive", C_NAVY),
        ("AG1_Active_AG2_Null", "AG1 Active,\nAG2 Null", C_BLUE),
        ("AG1_Null_AG2_Active", "AG1 Null,\nAG2 Active*", C_PURPLE),
        ("AG1_and_AG2_Null", "Both AG1 &\nAG2 Null", C_SLATE),
    ]
    counts = [sum(1 for r in fm_rows if r["ag1_vs_ag2_status"] == k) for k, _, _ in status_order]
    bars = ax_b.bar([lbl for _, lbl, _ in status_order], counts, color=[c for _, _, c in status_order], width=0.56, edgecolor="white")
    for b, cnt in zip(bars, counts):
        ax_b.text(b.get_x() + b.get_width() / 2, cnt + 0.35, str(cnt), ha="center", va="bottom", fontweight="bold", fontsize=9.5)
    ax_b.set_ylim(0, 20.5)
    ax_b.set_ylabel("Number of SuSiE Variants (Total = 26)")
    ax_b.set_title("B. AlphaGenome 1 vs. AlphaGenome 2 CD14+ Monocyte Activity", fontweight="bold", pad=8)
    ax_b.text(
        0.98,
        0.96,
        "*3 AG1-null variants ARE AG2-active:\n• 17_52238771_C_T (CA10): 135 AG2 (METH -0.4065)\n• 1_173725403_G_A (DARS2): 3 AG2 | 6_97984426: 2 AG2\nOnly 3/26 (incl. 12_118340992_A_T) are 0 in both",
        transform=ax_b.transAxes,
        ha="right",
        va="top",
        fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.30", fc="#FAF5FF", ec=C_PURPLE, lw=0.8),
    )

    # Panel C: TAOK3 Intron 11 Candidate Junction Schematic + Published Davis 2011 Ruboxistaurin Profile
    ax_c = fig.add_subplot(gs[1, 1])
    clean_spines(ax_c)

    isoforms = ["TAOK3\n(Kd = 97 nM)", "TAOK1\n(1,800 nM\n18.6× weaker)", "TAOK2\n(3,900 nM\n40.2× weaker)"]
    pkd_vals = [-np.log10(97e-9), -np.log10(1800e-9), -np.log10(3900e-9)]
    bcols = [C_TEAL, C_ORANGE, C_SLATE]
    y_pos = np.arange(len(isoforms))
    hbars = ax_c.barh(y_pos, pkd_vals, color=bcols, height=0.50, edgecolor="white")
    ax_c.set_yticks(y_pos)
    ax_c.set_yticklabels(isoforms, fontsize=7.9)
    ax_c.invert_yaxis()
    ax_c.set_xlim(4.5, 9.6)
    ax_c.set_xlabel("Published Binding Affinity pKd = −log10(Kd [M]) (Davis 2011, PMID:22037378)")
    ax_c.set_title("C. TAOK3 Locus (Intron 11) & Published Ruboxistaurin Selectivity", fontweight="bold", pad=8)
    for b, val in zip(hbars, pkd_vals):
        ax_c.text(val + 0.08, b.get_y() + b.get_height() / 2, f"pKd = {val:.2f}", va="center", fontsize=7.9, fontweight="bold")

    ax_c.text(
        0.98,
        0.06,
        "TAOK3 (ENSG00000135090.14, − strand):\n"
        "• rs58282262 (chr12:118202773:A>AT) lies in\n"
        "  Canonical Intron 11 (118201463:118212913;\n"
        "  1,310 bp to Exon 12) — flanking candidate\n"
        "  for SpliceJunction +0.203 (q=+0.9969).\n"
        "• Ruboxistaurin (#8/115 exact Kd): CAVEATS:\n"
        "  discordant >30 µM assay, free Cmax_u < 97 nM,\n"
        "  unresolved bidirectional TAOK3 biology.",
        transform=ax_c.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.6,
        bbox=dict(boxstyle="round,pad=0.28", fc="#F0FDF4", ec=C_TEAL, lw=0.8),
    )

    fig.suptitle(
        "ME/CFS v5.0 Track A1 — 1000G GBR LD-Verified DecodeME SuSiE × AlphaGenome Fine-Mapping & TAOK3 Locus Audit",
        fontsize=12.2,
        fontweight="bold",
        color="#0F172A",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        "CC BY-NC 4.0 + AlphaGenome Terms Addendum (Preclinical research only; not medical advice). Clickable AlphaGenome Atlas links in results/v5/MECFS_v5_DecodeME_SuSiE_AlphaGenome_FineMap.csv.",
        ha="center",
        fontsize=7.4,
        color=C_SLATE,
    )

    out = FIG_DIR / "Fig9_TAOK3_and_SuSiE_AlphaGenome_FineMap.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


# =====================================================================
# Figure 10: Tyrosine Kinome & Overlooked Approved 0-Trial Atlas
# =====================================================================
def generate_fig10() -> Path:
    a5_rows = read_csv(RES_V5 / "MECFS_v5_Overlooked_Repurposing_Atlas.csv")
    tki_rows = read_csv(RES_V5 / "MECFS_v5_TyrosineKinome_Clinical_Safety_Matrix.csv")

    fig = plt.figure(figsize=(14.8, 8.8), facecolor="white")
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.22, 1.0], wspace=0.30)

    # Panel A: 2D Clinical Repurposing Landscape (DDI Feasibility vs Readiness / Safety Tier)
    ax_a = fig.add_subplot(gs[0, 0])
    clean_spines(ax_a)

    # Plot curated coordinates (x = DDI Feasibility /5, y = Translational Priority Score 1-10)
    # Carefully placed with zero overlapping text callouts
    points = [
        # (name, x_ddi, y_priority, color, marker, dx, dy)
        ("Nerandomilast\n(PDE4B, 0|0, ZERO Sec 5)", 4.5, 9.5, C_TEAL, "*", -116, -4),
        ("Elamipretide\n(Cardiolipin, 0|0)", 4.5, 8.6, C_TEAL, "*", -92, -14),
        ("Deucravacitinib (TYK2, 0|0, Sec 5.5 CPK)", 4.0, 9.0, C_NAVY, "o", -192, -10),
        ("Remibrutinib (BTK CSU, 0|0)", 3.5, 8.2, C_NAVY, "o", -138, 6),
        ("Fenebrutinib\n(NDA Sept 2026)", 4.0, 8.0, C_PURPLE, "D", 12, -12),
        ("Anifrolumab (IFNAR1, 0|0)", 4.0, 7.3, C_BLUE, "o", -142, 0),
        ("Dupilumab\n(IL-4Ra, 0|0)", 4.5, 7.1, C_BLUE, "o", -26, -32),
        ("Seladelpar & Elafibranor (PPAR, 0|0)", 3.5, 6.9, C_BLUE, "o", -168, -2),
        ("Empagliflozin (SGLT2/NHE1, 0|0)", 4.0, 6.2, C_BLUE, "o", -152, -12),
        ("Avacopan (C5aR1, CYP3A4)", 2.5, 6.3, C_ORANGE, "o", -110, 12),
        ("VENT-03\n(cGAS Ph2a)", 4.0, 5.4, C_PURPLE, "D", 10, 0),
        ("Apremilast (PDE4)", 3.5, 5.5, C_ORANGE, "o", -98, 10),
        ("Omalizumab\n(IgE, BOXED)", 4.0, 4.6, C_VERMIL, "s", 10, -8),
        ("Iptacopan\n(Factor B, BOXED)", 3.5, 4.5, C_VERMIL, "s", -14, -34),
        ("Etrasimod (S1PR1, -7 bpm HR)", 2.5, 5.0, C_ORANGE, "o", -90, 14),
        ("Rilzabrutinib (DDI 2.0: 2.2× CYP3A4+PPI)", 2.0, 4.6, C_VERMIL, "^", -70, -24),
        ("Baricitinib / Upadacitinib / Abrocitinib\n(JAK BOXED; 0 ME/CFS | 1–2 LC)", 2.5, 3.6, C_VERMIL, "s", 14, -18),
        ("Ranolazine (DDI 2.0: QTc/CYP3A4)", 2.0, 3.2, C_ORANGE, "^", -72, -26),
        ("Efgartigimod\n(FAILED Post-COVID POTS)", 3.5, 2.5, C_SLATE, "X", 12, -10),
        ("Tolebrutinib (EXCLUDED: Dec 2025 CRL DILI)", 1.0, 1.3, C_RED, "X", 12, 6),
    ]

    ax_a.axvspan(3.3, 5.15, ymin=0.58, ymax=0.99, color="#ECFDF5", alpha=0.75, zorder=1)
    ax_a.text(4.22, 10.45, "HIGH-FEASIBILITY 0-TRIAL ZONE\n(No Boxed Warning, Low DDI Risk)", ha="center", va="top", fontsize=7.5, color="#065F46", fontweight="bold")
    ax_a.axvspan(0.70, 2.25, ymin=0.0, ymax=0.56, color="#FEF2F2", alpha=0.72, zorder=1)
    ax_a.text(1.48, 5.95, "HIGH DDI / TOXICITY\nEXCLUSION ZONE", ha="center", va="top", fontsize=7.3, color=C_RED, fontweight="bold")

    for lbl, x, y, col, mk, dx, dy in points:
        sz = 185 if mk == "*" else (105 if mk == "X" else 80)
        ax_a.scatter(x, y, c=col, marker=mk, s=sz, edgecolors="white", linewidth=0.9, zorder=4)
        ax_a.annotate(
            lbl,
            xy=(x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=6.7,
            color="#0F172A" if col not in (C_RED, C_SLATE) else col,
            fontweight="bold" if col in (C_TEAL, C_NAVY, C_RED) else "normal",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, alpha=0.94, lw=0.72),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.72, shrinkA=0, shrinkB=4),
            zorder=5,
        )

    ax_a.set_xlim(0.70, 5.25)
    ax_a.set_ylim(0.6, 10.65)
    ax_a.set_xlabel("ME/CFS Co-Medication & DDI Feasibility Score (1 = Unsuitable, 5 = Cleanest)")
    ax_a.set_ylabel("v5.0 Preclinical Translational & Safety Readiness Index (1–10)")
    ax_a.set_title("A. Overlooked Approved 0-Trial & Tyrosine Kinome Landscape", fontweight="bold", pad=8)

    leg_a = [
        mpatches.Patch(color=C_TEAL, label="Tier 1A Flagship 0-Trial"),
        mpatches.Patch(color=C_NAVY, label="Tier 1A Immune/TKI 0-Trial"),
        mpatches.Patch(color=C_BLUE, label="Tier 1B Approved 0-Trial"),
        mpatches.Patch(color=C_PURPLE, label="Tier 1B Pipeline (NDA/Ph2a)"),
        mpatches.Patch(color=C_VERMIL, label="Boxed / DDI-Downgraded"),
        mpatches.Patch(color=C_RED, label="Excluded / Failed Benchmark"),
    ]
    ax_a.legend(handles=leg_a, loc="upper left", bbox_to_anchor=(0.01, 0.99), frameon=True, facecolor="white", framealpha=0.95, fontsize=6.5)

    # Panel B: Trial Gap & FDA Safety Audit Bars for Key v5.0 Candidates + STRING v12 Inset
    ax_b = fig.add_subplot(gs[0, 1])
    clean_spines(ax_b)

    summary_drugs = [
        ("Nerandomilast (PDE4B*)", 0, 0, "FDA 2025 | ZERO Sec 5 | DDI 4.5", C_TEAL),
        ("Elamipretide (Cardiolipin)", 0, 0, "FDA 2025 | Adult Sec 5 clean | DDI 4.5", C_TEAL),
        ("Deucravacitinib (TYK2)", 0, 0, "FDA 2022 | Sec 5.5 CPK! | DDI 4.0", C_NAVY),
        ("Remibrutinib (BTK CSU)", 0, 0, "FDA 2025 | Sec 5.1 Bleed | DDI 3.5", C_NAVY),
        ("Seladelpar (PPARδ)", 0, 0, "FDA 2024 | Fractures/LFT | DDI 3.5", C_BLUE),
        ("Anifrolumab (IFNAR1)", 0, 0, "FDA 2021 | Zoster/Inf | DDI 4.0", C_BLUE),
        ("Avacopan (C5aR1)", 0, 0, "FDA 2021 | No Boxed; CYP3A4 | 2.5", C_ORANGE),
        ("Iptacopan (Factor B)", 0, 0, "FDA 2023 | BOXED Encaps. Bact.", C_VERMIL),
        ("Rilzabrutinib (BTK ITP)", 0, 0, "FDA 2025 | DDI 2.0 (2.2×+PPI)", C_VERMIL),
        ("Fenebrutinib (BTK CNS)", 0, 0, "NDA PDUFA Sept 30 2026 | Rev.", C_PURPLE),
        ("Daratumumab (CD38)", 0, 0, "Pilot N=10 PMID:40703261 (no RCT)", C_SLATE),
        ("Abrocitinib (JAK1)", 0, 1, "BOXED | Fixed: 0 ME/CFS | 1 LC", C_VERMIL),
        ("Upadacitinib (JAK1)", 0, 1, "BOXED | 0 ME/CFS | 1 LC (NCT06928272)", C_VERMIL),
        ("Baricitinib (JAK1/2)", 0, 2, "BOXED | 0 ME/CFS | 2 LC (1 w/drawn)", C_VERMIL),
        ("Efgartigimod (FcRn)", 0, 2, "No Boxed | FAILED LC-POTS Ph2", C_SLATE),
        ("Tolebrutinib (BTK CNS)", 0, 0, "EXCLUDED — FDA CRL Dec 2025 DILI", C_RED),
    ]

    y = np.arange(len(summary_drugs))
    lc_counts = [d[2] for d in summary_drugs]
    colors = [d[4] for d in summary_drugs]
    ax_b.barh(y, lc_counts, color=colors, height=0.62, alpha=0.85)
    # Plot tiny zero markers for ME/CFS = 0 across all 16 rows
    ax_b.scatter([0.04] * len(y), y, color="#0F172A", s=16, zorder=4)
    for idx, (name, mn, lcn, badge, col) in enumerate(summary_drugs):
        x_txt = max(lcn, 0.12) + 0.14
        ax_b.text(x_txt, idx, badge, va="center", ha="left", fontsize=7.1, color=col, fontweight="bold")

    ax_b.set_yticks(y)
    ax_b.set_yticklabels([d[0] for d in summary_drugs], fontsize=7.9)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 7.6)
    ax_b.set_xticks([0, 1, 2])
    ax_b.set_xlabel("ClinicalTrials.gov Active/Completed Trial Count (ME/CFS = 0 across all 16 rows)")
    ax_b.set_title("B. Clinical Trial Gap & Live OpenFDA Safety / DDI Audit", fontweight="bold", pad=8)
    leg_b = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#0F172A", markersize=5.5, label="ME/CFS Trials = 0 (all 16!)"),
        mpatches.Patch(color=C_VERMIL, alpha=0.85, label="Long COVID Trials — JAK Boxed"),
        mpatches.Patch(color=C_SLATE, alpha=0.85, label="Long COVID Trials — Failed FcRn"),
    ]
    ax_b.legend(handles=leg_b, loc="lower right", frameon=True, facecolor="white", fontsize=7.0)

    ax_b.text(
        0.99,
        0.54,
        "STRING v12 Tyrosine Kinome + ME/CFS:\n"
        "• ≥0.400: 36 nodes, 131 edges (p < 1e-16)\n"
        "• ≥0.700: 26 nodes, 73 edges, 28 cross\n"
        "*PDE4B link: PrecisionLife combinatorial\n"
        " (PMID:36517845; PMID:42015188) —\n"
        " NOT univariate DecodeME GWAS.",
        transform=ax_b.transAxes,
        ha="right",
        va="center",
        fontsize=6.7,
        bbox=dict(boxstyle="round,pad=0.30", fc="#F8FAFC", ec=C_NAVY, lw=0.8),
    )

    fig.suptitle(
        "ME/CFS v5.0 Tracks A2 & A5 — Tyrosine Kinome & Overlooked FDA-Approved 0-Trial Drug-Repurposing Atlas",
        fontsize=12.0,
        fontweight="bold",
        color="#0F172A",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        f"Audited {len(tki_rows)} TKIs & {len(a5_rows)} repurposing levers via OpenFDA labels/FAERS & ClinicalTrials.gov v2. CC BY-NC 4.0 — Strictly preclinical hypotheses; NOT medical advice.",
        ha="center",
        fontsize=7.4,
        color=C_SLATE,
    )

    out = FIG_DIR / "Fig10_TyrosineKinome_and_Overlooked_Repurposing_Atlas.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


# =====================================================================
# Figure 11: GPCR Linear Epitope Mimicry — Honest Clean Negative Audit
# =====================================================================
def generate_fig11() -> Path:
    ctrl_rows = read_csv(RES_V5 / "MECFS_v5_GPCR_Epitope_Mimicry_Controlled.csv")
    stat_rows = read_csv(RES_V5 / "MECFS_v5_GPCR_Epitope_Summary_Stats.csv")
    stat_ecl2 = {r["virus"]: r for r in stat_rows if r["loop"] == "ECL2"}

    fig = plt.figure(figsize=(14.8, 8.4), facecolor="white")
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.28, 1.0], height_ratios=[1.0, 1.05], wspace=0.36, hspace=0.40)

    # Panel A: ECL2 z_vs_1000p across all 5 viruses (ME/CFS Core 6 vs All 9 vs Dedup CTRL 8)
    ax_a = fig.add_subplot(gs[:, 0])
    clean_spines(ax_a)

    viruses = [
        ("HCMV_HHV5", "HCMV\n(HHV-5)"),
        ("EBV_HHV4", "EBV\n(HHV-4)"),
        ("HHV6AB", "HHV-6A/B"),
        ("CoxsackievirusB_EVB", "Coxsackie B\n(EVB)"),
        ("SARS_CoV_2", "SARS-CoV-2"),
    ]
    rng = np.random.default_rng(7)
    x_centers = np.arange(len(viruses))

    for i, (vk, _vlbl) in enumerate(viruses):
        sub = [r for r in ctrl_rows if r["loop"] == "ECL2" and r["virus"] == vk]
        m_core = [float(r["z_vs_1000p"]) for r in sub if r["group"] == "MECFS_Core"]
        m_ext = [float(r["z_vs_1000p"]) for r in sub if r["group"] == "MECFS_Ext"]
        c_dedup = [
            float(r["z_vs_1000p"])
            for r in sub
            if r["group"] == "CTRL_ClassA" and r["excluded_identical_paralog_dedup"] == "False"
        ]
        m_all = m_core + m_ext

        bp1 = ax_a.boxplot(
            [m_all],
            positions=[i - 0.18],
            widths=0.28,
            patch_artist=True,
            showfliers=False,
            medianprops=dict(color=C_NAVY, lw=1.8),
            boxprops=dict(facecolor="#DBEAFE", edgecolor=C_NAVY, lw=1.0),
            whiskerprops=dict(color=C_NAVY, lw=0.9),
            capprops=dict(color=C_NAVY, lw=0.9),
        )
        bp2 = ax_a.boxplot(
            [c_dedup],
            positions=[i + 0.18],
            widths=0.28,
            patch_artist=True,
            showfliers=False,
            medianprops=dict(color="#475569", lw=1.8),
            boxprops=dict(facecolor="#F1F5F9", edgecolor=C_SLATE, lw=1.0),
            whiskerprops=dict(color=C_SLATE, lw=0.9),
            capprops=dict(color=C_SLATE, lw=0.9),
        )
        _ = (bp1, bp2)
        ax_a.scatter(
            np.full(len(m_core), i - 0.18) + rng.uniform(-0.07, 0.07, len(m_core)),
            m_core,
            c=C_NAVY,
            s=42,
            edgecolors="white",
            lw=0.6,
            zorder=4,
            label="ME/CFS Core GPCRs (n=6)" if i == 0 else None,
        )
        ax_a.scatter(
            np.full(len(m_ext), i - 0.18) + rng.uniform(-0.07, 0.07, len(m_ext)),
            m_ext,
            c=C_BLUE,
            marker="^",
            s=44,
            edgecolors="white",
            lw=0.6,
            zorder=4,
            label="ME/CFS Ext GPCRs (n=3)" if i == 0 else None,
        )
        ax_a.scatter(
            np.full(len(c_dedup), i + 0.18) + rng.uniform(-0.07, 0.07, len(c_dedup)),
            c_dedup,
            c=C_SLATE,
            marker="s",
            s=36,
            edgecolors="white",
            lw=0.6,
            zorder=4,
            label="Dedup Class-A CTRL (n=8, OPN1MW excl.)" if i == 0 else None,
        )

        st = stat_ecl2[vk]
        p_c = float(st["p_mwu_2sided_core"])
        bh_c = float(st["bh_fdr_10test_core"])
        tag = f"p={p_c:.4f}\nFDR={bh_c:.4f}"
        ax_a.text(
            i,
            2.62,
            tag,
            ha="center",
            va="bottom",
            fontsize=7.3,
            color=C_VERMIL if p_c < 0.05 else "#475569",
            fontweight="bold" if p_c < 0.05 else "normal",
            bbox=dict(boxstyle="round,pad=0.2", fc="#FFF7ED" if p_c < 0.05 else "#F8FAFC", ec=C_VERMIL if p_c < 0.05 else "#CBD5E1", lw=0.7),
        )

    ax_a.axhline(0.0, color=C_SLATE, linestyle=":", lw=0.9)
    ax_a.set_xticks(x_centers)
    ax_a.set_xticklabels([v[1] for v in viruses], fontsize=8.5, fontweight="bold")
    ax_a.set_ylim(-1.6, 3.25)
    ax_a.set_ylabel("ECL2 12-mer BLOSUM62 Permutation Z-Score (vs. 1,000 Shuffles)")
    ax_a.set_title("A. GPCR ECL2 Linear Epitope Mimicry (5 Human Viruses)", fontweight="bold", pad=8)
    ax_a.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.5)

    # Panel B: Statistical Collapse Waterfall for ECL2 x HCMV
    ax_b = fig.add_subplot(gs[0, 1])
    clean_spines(ax_b)

    checks = [
        ("Dedup 2-sided MWU\n(Core 6 vs 8)", 0.0127, C_ORANGE),
        ("Fisher Combined\nvs Null (Core 6)", 0.0537, C_SLATE),
        ("Subfamily-Collapsed\nMWU (6 vs 4)", 0.0667, C_SLATE),
        ("Fisher Combined\n(All 9 ME/CFS)", 0.1124, C_SLATE),
        ("10-Test BH-FDR\n(MWU Core)", 0.1265, C_RED),
        ("10-Test BH-FDR\n(Fisher Core)", 0.5365, C_RED),
    ]
    yb = np.arange(len(checks))
    bars = ax_b.barh(yb, [c[1] for c in checks], color=[c[2] for c in checks], height=0.58)
    ax_b.axvline(0.05, color=C_RED, linestyle="--", lw=1.2, label="α = 0.05 significance threshold")
    for b, (_, pv, _) in zip(bars, checks):
        ax_b.text(pv + 0.012, b.get_y() + b.get_height() / 2, f"{pv:.4f}", va="center", fontsize=8.0, fontweight="bold")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([c[0] for c in checks], fontsize=7.8)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 0.65)
    ax_b.set_xlabel("p-value / Benjamini–Hochberg FDR")
    ax_b.set_title("B. HCMV ECL2 Control Waterfall (Fails FDR & Subfamily)", fontweight="bold", pad=8)
    ax_b.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.4)

    # Panel C: Length-Confounded Intracellular [RK]{3,} Audit
    ax_c = fig.add_subplot(gs[1, 1])
    clean_spines(ax_c)

    # Exact verified lengths and IC [RK]{3,} status from UniProt topology
    gpcr_data = [
        ("CHRM3", 590, True, "MECFS"),
        ("CHRM4", 479, True, "MECFS"),
        ("ADRB1", 477, True, "MECFS"),
        ("ADRA1A", 466, False, "MECFS"),
        ("EDNRA", 427, False, "MECFS"),
        ("ADRB2", 413, False, "MECFS"),
        ("BDKRB2", 391, True, "MECFS"),
        ("S1PR1", 382, False, "MECFS"),
        ("AGTR1", 359, False, "MECFS"),
        ("FSHR", 695, False, "CTRL"),
        ("OPN1LW", 364, False, "CTRL"),
        ("OPN1MW", 364, False, "CTRL"),
        ("RHO", 348, False, "CTRL"),
        ("OPN1SW", 345, False, "CTRL"),
        ("TAAR1", 339, False, "CTRL"),
        ("OR51E2", 320, False, "CTRL"),
        ("MC1R", 317, False, "CTRL"),
        ("OR2AG1", 316, True, "CTRL"),
        ("OR1A1", 309, False, "CTRL"),
    ]
    # Deterministic non-overlapping vertical offsets & clean label placements
    y_offsets = {
        "CHRM3": 0.00, "CHRM4": 0.13, "ADRB1": -0.15, "ADRA1A": -0.02, "EDNRA": -0.14,
        "ADRB2": 0.08, "BDKRB2": 0.14, "S1PR1": -0.08, "AGTR1": 0.05,
        "FSHR": 0.00, "OPN1LW": 0.12, "OPN1MW": -0.04, "RHO": -0.14, "OPN1SW": 0.06,
        "TAAR1": -0.08, "OR51E2": 0.14, "MC1R": -0.12, "OR2AG1": -0.02, "OR1A1": 0.09,
    }
    label_offsets = {
        "OR2AG1": (0, 26),
        "FSHR": (-8, -16),
        "BDKRB2": (10, 10),
        "EDNRA": (-26, -20),
        "ADRB1": (12, -12),
        "CHRM4": (12, 12),
        "CHRM3": (10, 0),
    }
    for g, length, has_rk, grp in gpcr_data:
        y_row = (0.0 if grp == "MECFS" else 1.0) + y_offsets[g]
        col = C_VERMIL if has_rk else (C_NAVY if grp == "MECFS" else C_SLATE)
        mk = "D" if has_rk else "o"
        ax_c.scatter(length, y_row, c=col, marker=mk, s=72 if has_rk else 46, edgecolors="white", lw=0.7, zorder=4)
        if g in label_offsets:
            dx, dy = label_offsets[g]
            ax_c.annotate(
                g,
                xy=(length, y_row),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=7.1,
                ha="left" if dx >= 0 else "right",
                va="center",
                color=col,
                fontweight="bold" if has_rk else "normal",
                arrowprops=dict(arrowstyle="-", color=col, lw=0.65, shrinkA=0, shrinkB=3) if abs(dy) >= 10 else None,
                zorder=5,
            )

    ax_c.axvline(427, color=C_NAVY, linestyle="--", lw=1.0, alpha=0.7)
    ax_c.axvline(342, color=C_SLATE, linestyle=":", lw=1.0, alpha=0.8)
    ax_c.set_yticks([0.0, 1.0])
    ax_c.set_yticklabels(["ME/CFS GPCRs\n(4/9 IC [RK]3+\nmed = 427 aa)", "Class-A CTRL\n(1/10 IC [RK]3+\nmed = 342 aa)"], fontsize=8.0, fontweight="bold")
    ax_c.set_xlim(280, 765)
    ax_c.set_ylim(-0.48, 1.95)
    ax_c.set_xlabel("Full-Length Receptor Size (Amino Acids)")
    ax_c.set_title("C. Cytoplasmic [RK]{3,} Audit: p = 0.1409 (Length-Confounded)", fontweight="bold", pad=8)
    ax_c.text(
        0.98,
        0.96,
        "Strict UniProt topology:\n• Extracellular [RK]{3,}: 0/9 vs 0/10\n• Cytoplasmic [RK]{3,}: 4/9 vs 1/10 (p=0.1409)\n• Length-confounded (427 vs 342 aa) -> CLEAN NEGATIVE",
        transform=ax_c.transAxes,
        ha="right",
        va="top",
        fontsize=6.9,
        bbox=dict(boxstyle="round,pad=0.26", fc="#FEF2F2", ec=C_RED, lw=0.75),
    )

    fig.suptitle(
        "ME/CFS v5.0 Track A3 — Controlled GPCR Linear Short-Epitope Mimicry Audit (Honest CLEAN NEGATIVE)",
        fontsize=12.0,
        fontweight="bold",
        color="#0F172A",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        "CC BY-NC 4.0 — Honest negative reporting: GPCR autoantibodies in ME/CFS are NOT explained by linear 12-mer ECL1/ECL2 mimicry or poly-R/K motifs (contrast 3D Foldseek AGTR1/EDNRA in Fig 5).",
        ha="center",
        fontsize=7.4,
        color=C_SLATE,
    )

    out = FIG_DIR / "Fig11_GPCR_Linear_Epitope_Mimicry_Audit.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


# =====================================================================
# Figure 12: 3D PyMOL Pocket Comparison Renders + Co-Folding Blueprints
# Strictly CC BY-SA 3.0 (experimental RCSB PDB CC0 + ChEMBL IDs, ZERO AF/AG)
# =====================================================================
def generate_fig12(pymol_dir: Path) -> Path:
    panels = [
        (
            "pocket_01_GRK5_vs_GRK2.png",
            "A. GRK5 (8UAP, blue) vs. GRK2 (3V5W, orange)",
            "Handles: GRK5:Glu315/Cys474 vs. GRK2:Ala321/Ala479-480\nCo-fold: CHEMBL3093260 (180–520 & RH+Kin 15–543) & CHEMBL4742990",
        ),
        (
            "pocket_02_TBK1_vs_IKBKE.png",
            "B. TBK1 (4EUU BX-795, teal) + 4IM0 (gold)",
            "Handles: TBK1:Cys91/Phe88/Pro90/Thr96 → IKBKE:Ser91/Tyr88/Ser90/Ser96\nCo-fold: CHEMBL3915353 (12× clean) & R406 (CHEMBL475251, Kd=22 nM)",
        ),
        (
            "pocket_03_CSNK1D_vs_CSNK1E.png",
            "C. CSNK1D (6RCG, slate) vs. CSNK1E (4HNI, wheat)",
            "Handles: 100% conserved <5Å; 2nd-shell Thr67/Arg69 vs. Ser67/Lys69\nCo-fold: CHEMBL4855324 (654× CSNK1D-selective clean lead)",
        ),
        (
            "pocket_04_TAOK3_vs_TAOK2.png",
            "D. TAOK3 (6BDN, ADP/Mg) vs. TAOK2 (2GCD, STU)",
            "Handles: TAOK3:Ala164 (DFG-1) vs. TAOK2:Gly168 steric gate\nCo-fold: Ruboxistaurin (Kd=97 nM) & CHEMBL5653589 (50.7× vs T2)",
        ),
        (
            "pocket_05_TYK2_vs_JAK1_JH2.png",
            "E. TYK2 JH2 (6NZP, Deucra) vs. JAK1 JH2 (4L00)",
            "Handles: TYK2:Ala671 small allosteric pocket vs. bulky JAK1:Val651\nCo-fold: Deucravacitinib (d3 & protiated positive benchmark vs 6NZP)",
        ),
        (
            "pocket_06_PDE4B_4KP6.png",
            "F. PDE4B Catalytic Core (4KP6, 1.50 Å, ZN/MG)",
            "Handles: Invariant Gln443 (Q615) + Phe446 (F618) + bimetallic Zn²⁺/Mg²⁺\nCo-fold (#9): PDE4B (324–667) + ZN + MG + Nerandomilast (CHEMBL5314532)",
        ),
    ]

    fig = plt.figure(figsize=(15.4, 10.4), facecolor="white")
    gs = gridspec.GridSpec(2, 3, wspace=0.14, hspace=0.24)

    for idx, (fname, title, subtitle) in enumerate(panels):
        ax = fig.add_subplot(gs[idx // 3, idx % 3])
        img_path = pymol_dir / fname
        if not img_path.exists():
            raise FileNotFoundError(f"Missing PyMOL pocket render: {img_path}")
        img = Image.open(img_path)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#CBD5E1")
            sp.set_linewidth(1.0)
        ax.set_title(title, fontsize=9.4, fontweight="bold", color="#0F172A", pad=5)
        ax.set_xlabel(subtitle, fontsize=7.5, color="#334155", labelpad=5)

    fig.suptitle(
        "ME/CFS v5.0 Track A4 — PyMOL 3D Binding-Pocket Selectivity Comparisons & 9+ Co-Folding Blueprints (21 Experimental PDBs)",
        fontsize=12.2,
        fontweight="bold",
        color="#0F172A",
        y=0.985,
    )
    fig.text(
        0.5,
        0.012,
        "Segregated CC BY-SA 3.0 Figure (RCSB PDB CC0 experimental co-crystals rendered in PyMOL Open-Source + ChEMBL ligand blueprint IDs; ZERO AlphaFold DB or AlphaGenome prediction outputs). Ready-to-run AF3 JSON & Boltz-2 YAML files in cofolding/.",
        ha="center",
        fontsize=7.5,
        color=C_SLATE,
    )

    out = FIG_DIR / "Fig12_3D_Selectivity_Pockets_and_Cofolding_Blueprints.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate v5.0 Publication Figures Fig9-Fig12 (300 DPI)")
    parser.add_argument(
        "--pymol-dir",
        type=Path,
        default=Path(os.environ.get("MECFS_DATA_DIR", str(REPO_ROOT / "data"))) / "v5/a4_structures_cofolding/pymol",
        help="Directory containing rendered PyMOL pocket PNGs",
    )
    args = parser.parse_args()

    set_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for fn in (generate_fig9, generate_fig10, generate_fig11):
        p = fn()
        print(f"GENERATED: {p.name} ({p.stat().st_size:,} bytes)")
    p12 = generate_fig12(args.pymol_dir)
    print(f"GENERATED: {p12.name} ({p12.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
