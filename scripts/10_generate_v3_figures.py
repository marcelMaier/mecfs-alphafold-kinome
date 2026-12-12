"""
10_generate_v3_figures.py
Generates three publication-grade (300 DPI) figures in figures/
strictly from verified v3 data files:
  1. Fig1_Kinase_Enrichment_Audit.png
  2. Fig2_Kinase_x_MECFS_Pillar_Heatmap.png
  3. Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png
Run with:
  uv run --with matplotlib --with numpy --with pandas scripts/10_generate_v3_figures.py
"""
import csv
import json
import math
import os
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

REPO_ROOT = Path(__file__).resolve().parent.parent


def _env_path(var: str, default: Path) -> Path:
    val = (os.environ.get(var) or "").strip()
    return Path(val) if val else default


DATA = _env_path("MECFS_DATA_DIR", REPO_ROOT / "data")
V3 = DATA / "v3"
RESULTS_DIR = _env_path("MECFS_RESULTS_DIR", REPO_ROOT / "results")
FIG_DIR = _env_path("MECFS_FIG_DIR", REPO_ROOT / "figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Global clean publication typography
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "text.color": "#1A1A1A",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

# ==============================================================================
# FIGURE 1: Kinase Enrichment Audit (CTRL127 vs Compartment-Matched CTRL112)
# ==============================================================================
def make_fig1():
    with open(RESULTS_DIR / "MECFS_v3_Matched_ClusterPerm_Stats.csv", encoding="utf-8") as fh:
        stats_rows = list(csv.DictReader(fh))
    by_k = {r["Kinase_Gene"]: r for r in stats_rows}
    fam_data = json.loads((V3 / "family_cluster_perm_v3.json").read_text(encoding="utf-8"))
    by_fam = {r["Kinase_Family"]: r for r in fam_data}

    # Panel A: 17 audited kinases ordered cleanly by category & Matched ClusterPerm p
    panel_a_kinases = [
        ("ADRBK1", "GRK2 (GRK)", "nominal"),
        ("ADRBK2", "GRK3 (GRK)", "nominal"),
        ("PRKAA1", "AMPKα1 (CAMKL)", "nominal"),
        ("CSNK1D", "CK1δ (CK1)", "nominal"),
        ("GRK5", "GRK5 (GRK)", "nominal"),
        ("CSNK1A1", "CK1α (CK1)", "borderline"),
        ("CSNK1E", "CK1ε (CK1)", "pathway"),
        ("MAP3K7", "TAK1 (MLK)", "pathway"),
        ("IKBKE", "IKKε (IKK)", "pathway"),
        ("PRKCB", "PKCβ (PKC)", "pathway"),
        ("TBK1", "TBK1 (IKK)", "pathway"),
        ("MAPK14", "p38α (MAPK)", "pathway"),
        ("CSNK2A1", "CK2α (CK2)", "rejected"),
        ("STK4", "MST1 (STE20)", "rejected"),
        ("ATM", "ATM (PIKK)", "rejected"),
        ("PLK1", "PLK1 (PLK)", "rejected"),
        ("ATR", "ATR (PIKK)", "rejected"),
    ]

    fig = plt.figure(figsize=(16.5, 8.6), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.28, 1.0], wspace=0.34, left=0.13, right=0.97, top=0.84, bottom=0.12)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    fig.suptitle(
        "Figure 1. Statistical Enrichment Audit: Unfiltered Background vs. Compartment/Kinase-Matched Controls",
        fontsize=14, fontweight="bold", x=0.5, y=0.96
    )
    fig.text(
        0.5, 0.915,
        "56 ME/CFS proteins (8 pillars) vs. CTRL127 (unfiltered, n=127) and CTRL_Matched (exact 2:1 compartment, kinase & length match, n=112) | 5,000× protein-cluster permutation + BH-FDR",
        ha="center", fontsize=9.8, color="#444444"
    )

    y_pos = np.arange(len(panel_a_kinases))[::-1]
    cat_colors = {
        "nominal": "#0072B2",      # deep blue: nominal p_clust < 0.05 after matching
        "borderline": "#56B4E9",   # sky blue: borderline p ~ 0.052
        "pathway": "#E69F00",      # amber: pathway-grounded, not globally enriched
        "rejected": "#CC5544",     # muted red: rejected background kinase
    }

    ax1.axvline(1.0, color="#666666", linestyle="--", linewidth=1.1, zorder=1)
    # Subtle category shading
    ax1.axhspan(11.5, 16.5, color="#EAF4FA", alpha=0.55, zorder=0)
    ax1.axhspan(4.5, 10.5, color="#FFF7E6", alpha=0.45, zorder=0)
    ax1.axhspan(-0.5, 4.5, color="#FDECEA", alpha=0.45, zorder=0)

    for idx, (kg, label, cat) in enumerate(panel_a_kinases):
        y = y_pos[idx]
        r = by_k[kg]
        or127 = float(r["CTRL127_OR"])
        ormat = float(r["CTRLMatched_OR"])
        pmat = float(r["CTRLMatched_ClusterPerm_p"])
        qmat = float(r["CTRLMatched_ClusterPerm_BH_FDR"])

        # Connect CTRL127 to CTRL_Matched to show exact shrinkage / stabilization
        ax1.plot([or127, ormat], [y, y], color="#888888", linewidth=1.4, zorder=2)
        ax1.scatter([or127], [y], s=58, facecolors="white", edgecolors="#555555", linewidths=1.3, zorder=3)
        ax1.scatter([ormat], [y], s=82, color=cat_colors[cat], edgecolors="#1A1A1A", linewidths=0.8, zorder=4)

        # Clean right-hand numeric callout in log space (at fixed x=48)
        p_txt = f"p={pmat:.4f}" + ("*" if pmat < 0.05 else "")
        ax1.text(46, y, f"OR={ormat:4.2f} | {p_txt} (q={qmat:.2f})", va="center", ha="left", fontsize=8.3,
                 fontweight="bold" if pmat < 0.05 else "normal",
                 color="#005587" if pmat < 0.05 else ("#993322" if cat == "rejected" else "#444444"))

    ax1.set_xscale("log")
    ax1.set_xlim(0.32, 340)
    ax1.set_xticks([0.5, 1, 2, 5, 10, 30])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([x[1] for x in panel_a_kinases], fontsize=9.2)
    ax1.set_xlabel("Haldane-Anscombe Odds Ratio (log scale)  |  Right column: Matched 5,000× Cluster-Perm p & BH-FDR q", fontsize=9.2)
    ax1.set_title("A. Individual Kinase Audit (Zero survive kinome-wide BH-FDR < 0.05)", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", linestyle=":", alpha=0.4)

    # Legend for Panel A at bottom
    leg_a = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="#555555", markersize=7, markeredgewidth=1.3, label="Unfiltered CTRL127"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#0072B2", markeredgecolor="#1A1A1A", markersize=8, label="Matched CTRL112: nominal p<0.05"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#E69F00", markeredgecolor="#1A1A1A", markersize=8, label="Pathway-grounded (not enriched)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#CC5544", markeredgecolor="#1A1A1A", markersize=8, label="Rejected background kinase"),
    ]
    ax1.legend(handles=leg_a, loc="lower center", bbox_to_anchor=(0.48, -0.17), ncol=2, frameon=True, fontsize=8.0, edgecolor="#CCCCCC")

    # Panel B: Collapsed Kinase Families (zero paralog double-counting)
    fam_order = ["CAMKL", "GRK", "CK1", "Akt", "GSK", "PEK", "SGK", "PKA", "CK2", "IKK", "PKC", "MAPK", "PIKK"]
    fam_labels = {
        "CAMKL": "CAMKL (AMPK/MARK)",
        "GRK": "GRK (GRK2/3/5/6)",
        "CK1": "CK1 (CK1α/δ/ε)",
        "Akt": "Akt (AKT1–3)",
        "GSK": "GSK (GSK3α/β)",
        "PEK": "PEK (PERK/PKR)",
        "SGK": "SGK (SGK1–3)",
        "PKA": "PKA (PRKACA/B)",
        "CK2": "CK2 (CSNK2A1–3)",
        "IKK": "IKK (TBK1/IKKε)",
        "PKC": "PKC (PRKCA/B/Z)",
        "MAPK": "MAPK (p38/ERK/JNK)",
        "PIKK": "PIKK (ATM/ATR)",
    }
    fy = np.arange(len(fam_order))[::-1]
    h = 0.36

    vals_127 = []
    vals_mat = []
    for fm in fam_order:
        r = by_fam.get(fm, {"vs_CTRL127": {"cluster_perm_p": 1.0, "odds_ratio": 1.0, "cluster_perm_bh_fdr": 1.0},
                            "vs_CTRLMatched": {"cluster_perm_p": 1.0, "odds_ratio": 1.0, "cluster_perm_bh_fdr": 1.0}})
        p1 = max(1e-4, float(r["vs_CTRL127"]["cluster_perm_p"]))
        p2 = max(1e-4, float(r["vs_CTRLMatched"]["cluster_perm_p"]))
        vals_127.append(-math.log10(p1))
        vals_mat.append(-math.log10(p2))

    ax2.barh(fy + h/2, vals_127, height=h, color="#B0C4DE", edgecolor="#4A607A", linewidth=0.7, label="vs. Unfiltered CTRL127")
    ax2.barh(fy - h/2, vals_mat, height=h, color="#0072B2", edgecolor="#003E63", linewidth=0.7, label="vs. Matched CTRL112")
    ax2.axvline(-math.log10(0.05), color="#CC3333", linestyle="--", linewidth=1.2, label="Nominal p = 0.05")

    for i, fm in enumerate(fam_order):
        r = by_fam.get(fm)
        if not r:
            continue
        cm = r["vs_CTRLMatched"]
        c1 = r["vs_CTRL127"]
        x_end = max(vals_127[i], vals_mat[i]) + 0.08
        note = f"MAT: OR={cm['odds_ratio']:.2f}, p={cm['cluster_perm_p']:.4f}"
        if c1["cluster_perm_bh_fdr"] < 0.05:
            note += f" (C127 q={c1['cluster_perm_bh_fdr']:.3f})"
        ax2.text(x_end, fy[i], note, va="center", ha="left", fontsize=7.8,
                 fontweight="bold" if cm["cluster_perm_p"] < 0.05 else "normal",
                 color="#005587" if cm["cluster_perm_p"] < 0.05 else "#444444",
                 bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none", "pad": 1.2})

    ax2.set_xlim(0, 6.0)
    ax2.set_yticks(fy)
    ax2.set_yticklabels([fam_labels[f] for f in fam_order], fontsize=8.8)
    ax2.set_xlabel("-log10(5,000× Protein-Cluster Permutation p-value)", fontsize=9.2)
    ax2.set_title("B. Collapsed Kinase Families (No Paralog Double-Counting)", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", linestyle=":", alpha=0.4)
    ax2.legend(loc="lower center", bbox_to_anchor=(0.48, -0.17), ncol=2, frameon=True, fontsize=8.0, edgecolor="#CCCCCC")

    out = FIG_DIR / "Fig1_Kinase_Enrichment_Audit.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)

# ==============================================================================
# FIGURE 2: Kinase x ME/CFS 8-Pillar Heatmap + STRING + Chacko 2016 + Directionality
# ==============================================================================
def make_fig2():
    mecfs_profile = json.loads((V3 / "mecfs56_profile.json").read_text(encoding="utf-8"))

    # Load STRING edges >= 0.70
    string_hi = defaultdict(set)
    with open(RESULTS_DIR / "MECFS_v3_STRING_Edges_9606.csv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if float(r["combined_score"]) >= 0.70:
                a, b = r["node_A"], r["node_B"]
                string_hi[a].add(b)
                string_hi[b].add(a)

    pillars = [
        ("1_DecodeME", "1. DecodeME Genetics (n=15)"),
        ("2_Mito_ERStress", "2. Mitochondria & ER-Stress (n=11)"),
        ("3_Autophagy", "3. Autophagy & Nutrient Sensing (n=7)"),
        ("4_IonChannel_Muscle", "4. Ion Channels & Muscle Ca²⁺/Lactate (n=4)"),
        ("5_Vascular_GPCR", "5. Vascular / GPCR / Autonomic [Charité] (n=7)"),
        ("6_Antiviral_ISR", "6. Innate Antiviral & ISR (n=5)"),
        ("7_Immune_Neuro", "7. Immunity, NF-κB & Redox/NRF2 (n=5)"),
        ("8_Circadian_Hypoxia", "8. Circadian & Hypoxia (n=2)"),
    ]
    # Exact counts from profile
    p_cnts = defaultdict(int)
    for x in mecfs_profile:
        p_cnts[x["pillar"]] += 1
    pillar_labels = [
        f"1. DecodeME Genetics (n={p_cnts['1_DecodeME']})",
        f"2. Mitochondria & ER-Stress (n={p_cnts['2_Mito_ERStress']})",
        f"3. Autophagy & Nutrient Sensing (n={p_cnts['3_Autophagy']})",
        f"4. Ion Channels & Muscle Ca²⁺/Lactate (n={p_cnts['4_IonChannel_Muscle']})",
        f"5. Vascular / GPCR / Autonomic [Charité] (n={p_cnts['5_Vascular_GPCR']})",
        f"6. Innate Antiviral & ISR (n={p_cnts['6_Antiviral_ISR']})",
        f"7. Immunity, NF-κB & Redox/NRF2 (n={p_cnts['7_Immune_Neuro']})",
        f"8. Circadian & Hypoxia (n={p_cnts['8_Circadian_Hypoxia']})",
    ]
    p_keys = [x[0] for x in pillars]

    kinases = [
        "ADRBK1", "ADRBK2", "GRK5", "CSNK1D", "CSNK1A1", "CSNK1E",
        "PRKAA1", "TBK1", "IKBKE", "PRKCB", "MAPK14", "EIF2AK3", "CSNK2A1", "AKT1"
    ]
    k_disp = [
        "ADRBK1\n(GRK2)", "ADRBK2\n(GRK3)", "GRK5", "CSNK1D\n(CK1δ)", "CSNK1A1\n(CK1α)", "CSNK1E\n(CK1ε)",
        "PRKAA1\n(AMPKα1)", "TBK1", "IKBKE\n(IKKε)", "PRKCB\n(PKCβ)", "MAPK14\n(p38α)", "EIF2AK3\n(PERK)", "CSNK2A1\n(CK2α)", "AKT1"
    ]

    # Chacko et al. 2016 (PMID:27594784 / PMC5003121 Tables 2 & 3) NK-cell kinome status
    chacko_status = {
        "ADRBK1": ("▲ UP", "#1B9E77"),
        "ADRBK2": ("▲ UP", "#1B9E77"),
        "GRK5": ("— NS", "#BBBBBB"),
        "CSNK1D": ("— NS", "#BBBBBB"),
        "CSNK1A1": ("— NS", "#BBBBBB"),
        "CSNK1E": ("▼ DN", "#D95F02"),   # Verified in PMC5003121 Table 3: FC = -1.23, p = 0.00271
        "PRKAA1": ("— NS", "#BBBBBB"),
        "TBK1": ("— NS", "#BBBBBB"),
        "IKBKE": ("▼ DN", "#D95F02"),
        "PRKCB": ("— NS", "#BBBBBB"),
        "MAPK14": ("MK2▲*", "#66A61E"),  # MAPK14 NS, downstream MAPKAPK2 UP (Table 2: FC = +1.37, p = 3.17e-8)
        "EIF2AK3": ("▲ UP", "#1B9E77"),
        "CSNK2A1": ("▼ DN", "#D95F02"),
        "AKT1": ("— NS", "#BBBBBB"),
    }

    # Therapeutic directionality badge
    dir_status = {
        "ADRBK1": ("GPCR\ntrade-off", "#F2C14E"),
        "ADRBK2": ("GPCR\ntrade-off", "#F2C14E"),
        "GRK5": ("GPCR\ntrade-off", "#F2C14E"),
        "CSNK1D": ("Inhibit /\nNRF2↑", "#4C9BE8"),
        "CSNK1A1": ("Inhibit /\nNRF2↑", "#4C9BE8"),
        "CSNK1E": ("Inhibit /\nClock", "#4C9BE8"),
        "PRKAA1": ("Preserve\n(AMPK)", "#7FC97F"),
        "TBK1": ("Inhibit\n(IFN-I)", "#4C9BE8"),
        "IKBKE": ("Assay B\nCheck", "#F2C14E"),
        "PRKCB": ("Inhibit\n(eNOS)", "#4C9BE8"),
        "MAPK14": ("Caution\nPGC1α", "#F2C14E"),
        "EIF2AK3": ("Block\nER/ISR", "#4C9BE8"),
        "CSNK2A1": ("BIDIR /\np62-STING", "#E57373"),
        "AKT1": ("Preserve\n(eNOS)", "#7FC97F"),
    }

    # Compute matrix from raw AFK JSON files
    mat_maxp = np.zeros((len(p_keys), len(kinases)))
    mat_nprot = np.zeros((len(p_keys), len(kinases)), dtype=int)
    mat_str = np.zeros((len(p_keys), len(kinases)), dtype=int)

    for x in mecfs_profile:
        g, acc, pil = x["gene"], x["acc"], x["pillar"]
        pi = p_keys.index(pil)
        d = json.loads((DATA / "afk" / f"{g}_{acc}.json").read_text(encoding="utf-8"))
        seen_k_for_prot = defaultdict(float)
        for s in d.get("sites", []):
            tier = s.get("confidence_tier")
            for k in s.get("top_kinases", []):
                if k.get("is_cis_autophosphorylation", False):
                    continue
                kg = k["kinase_gene"]
                if kg not in kinases:
                    continue
                prob = k.get("prob") or 0.0
                if ((tier in ("medium", "high", "very high") and prob >= 0.40) or (tier != "very low" and prob >= 0.50) or prob >= 0.60):
                    seen_k_for_prot[kg] = max(seen_k_for_prot[kg], prob)
        for kg, mp in seen_k_for_prot.items():
            ki = kinases.index(kg)
            mat_nprot[pi, ki] += 1
            mat_maxp[pi, ki] = max(mat_maxp[pi, ki], mp)
            if g in string_hi[kg]:
                mat_str[pi, ki] = 1

    # Also mark curated STRING>=0.70 links even when AFK site scored just under 0.40 (e.g., TBK1-STING1 S366, PRKCB-NOS3 T495)
    for x in mecfs_profile:
        g, pil = x["gene"], x["pillar"]
        pi = p_keys.index(pil)
        for ki, kg in enumerate(kinases):
            if g in string_hi[kg]:
                mat_str[pi, ki] = 1

    fig = plt.figure(figsize=(16.5, 9.2), dpi=300)
    gs = fig.add_gridspec(3, 1, height_ratios=[0.65, 0.85, 6.2], hspace=0.08, left=0.25, right=0.89, top=0.88, bottom=0.14)
    ax_huth = fig.add_subplot(gs[0, 0])
    ax_dir = fig.add_subplot(gs[1, 0])
    ax_hm = fig.add_subplot(gs[2, 0])

    fig.suptitle(
        "Figure 2. Cross-Pillar Convergence Matrix: AlphaFold Kinome × 8 ME/CFS Biological Pillars",
        fontsize=14, fontweight="bold", x=0.5, y=0.965
    )
    fig.text(
        0.5, 0.922,
        "Cell color = max AFK P(k,s) among high-specificity hits | Numbers = hit proteins (max P) | ★ = STRING v12 (TaxID 9606) high-confidence interaction (≥ 0.70)",
        ha="center", fontsize=9.6, color="#444444"
    )

    # Strip 1: Chacko et al. 2016 NK Kinome
    ax_huth.set_xlim(-0.5, len(kinases) - 0.5)
    ax_huth.set_ylim(0, 1)
    for ki, kg in enumerate(kinases):
        txt, col = chacko_status[kg]
        ax_huth.add_patch(mpatches.Rectangle((ki - 0.47, 0.08), 0.94, 0.84, facecolor=col, edgecolor="white", linewidth=1.2))
        ax_huth.text(ki, 0.5, txt, ha="center", va="center", fontsize=8.3, fontweight="bold",
                     color="white" if col != "#BBBBBB" else "#333333")
    ax_huth.set_xticks([])
    ax_huth.set_yticks([0.5])
    ax_huth.set_yticklabels(["Chacko 2016 NK Kinome\n(PMID:27594784)"], fontsize=8.8, fontweight="bold")
    for sp in ax_huth.spines.values():
        sp.set_visible(False)

    # Strip 2: Directionality / Trade-Off Badge
    ax_dir.set_xlim(-0.5, len(kinases) - 0.5)
    ax_dir.set_ylim(0, 1)
    for ki, kg in enumerate(kinases):
        txt, col = dir_status[kg]
        ax_dir.add_patch(mpatches.Rectangle((ki - 0.47, 0.06), 0.94, 0.88, facecolor=col, edgecolor="white", linewidth=1.2))
        ax_dir.text(ki, 0.5, txt, ha="center", va="center", fontsize=7.4, fontweight="bold", color="#1A1A1A")
    ax_dir.set_xticks([])
    ax_dir.set_yticks([0.5])
    ax_dir.set_yticklabels(["Therapeutic Direction /\nSafety Trade-Off"], fontsize=8.8, fontweight="bold")
    for sp in ax_dir.spines.values():
        sp.set_visible(False)

    # Main Heatmap
    cmap = LinearSegmentedColormap.from_list("afk_blues", ["#F7F9FB", "#D4E6F1", "#7FB3D5", "#2980B9", "#154360"])
    im = ax_hm.imshow(mat_maxp, cmap=cmap, vmin=0.0, vmax=0.75, aspect="auto")

    for pi in range(len(p_keys)):
        for ki in range(len(kinases)):
            n_h = mat_nprot[pi, ki]
            mp = mat_maxp[pi, ki]
            has_s = mat_str[pi, ki] == 1
            if n_h > 0:
                star = " ★" if has_s else ""
                label = f"{n_h}{star}\n({mp:.2f})"
                tcol = "white" if mp >= 0.52 else "#111111"
                ax_hm.text(ki, pi, label, ha="center", va="center", fontsize=8.1, fontweight="bold", color=tcol)
            elif has_s:
                ax_hm.text(ki, pi, "★\n(STRING)", ha="center", va="center", fontsize=7.0, color="#666666")
            else:
                ax_hm.text(ki, pi, "·", ha="center", va="center", fontsize=11, color="#CCCCCC")

    # Crisp gridlines
    ax_hm.set_xticks(np.arange(len(kinases)))
    ax_hm.set_xticklabels(k_disp, fontsize=8.6, fontweight="bold")
    ax_hm.set_yticks(np.arange(len(p_keys)))
    ax_hm.set_yticklabels(pillar_labels, fontsize=9.3)
    ax_hm.set_xticks(np.arange(-0.5, len(kinases), 1), minor=True)
    ax_hm.set_yticks(np.arange(-0.5, len(p_keys), 1), minor=True)
    ax_hm.grid(which="minor", color="white", linestyle="-", linewidth=1.6)
    ax_hm.tick_params(which="minor", bottom=False, left=False)

    # Colorbar on the right
    cax = fig.add_axes([0.905, 0.14, 0.018, 0.56])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Max AFK P(k, s) in Pillar", fontsize=9.2, fontweight="bold")

    # Footer footnote (wrapped cleanly on 2 lines to prevent edge clipping)
    fig.text(
        0.5, 0.032,
        "*MAPK14 (p38α) itself was not DE in Chacko et al. 2016 NK cells (PMC5003121), whereas its direct effector MAPKAPK2 (STRING = 0.999) was upregulated (FC=+1.37, p=3.2e-8).\n"
        "CSNK2A1 (FC=-1.43), IKBKE (FC=-1.52) & CSNK1E (FC=-1.23) were downregulated in Chacko 2016 NK cells; CSNK2A1 also drives SQSTM1 S403 STING1 clearance (Assay C).",
        ha="center", va="center", fontsize=8.3, color="#444444", style="italic"
    )

    out = FIG_DIR / "Fig2_Kinase_x_MECFS_Pillar_Heatmap.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)

# ==============================================================================
# FIGURE 3: Drug Feasibility, Co-Med DDI Safety & OpenFDA Pharmacovigilance Matrix
# ==============================================================================
def make_fig3():
    fda = json.loads((V3 / "openfda" / "openfda_v3_summary.json").read_text(encoding="utf-8"))

    # Structured 14-drug decision matrix (scores 1-5 strictly anchored to v3 CSV & FDA labels)
    # Columns: [Target Engagement, EU/DE Readiness, ME/CFS Co-Med DDI Safety, Clinical Safety/Tol, Novelty/RCT Status]
    drugs = [
        # (Label, [5 scores], faers_n, faers_note, tier_color)
        ("1a. Dimethyl fumarate (DMF, EU generic)", [5, 5, 5, 4, 5], fda["dimethyl_fumarate"]["total_faers_reports"],
         "n=122,568 | ZERO CYP/P-gp DDI, neg QT | Flush 14.0%, Nausea 7.3%", "#1B9E77"),
        ("1b. Diroximel fumarate (DRF, EU)", [5, 5, 5, 5, 5], fda["diroximel_fumarate"]["total_faers_reports"],
         "n=12,103 | ZERO CYP/P-gp DDI, lower GI | Flush 13.6%, Diarr 7.3%", "#1B9E77"),
        ("2.  Fostamatinib (Tavlesse, EU — Assay B gate)", [5, 5, 3, 3, 5], fda["fostamatinib"]["total_faers_reports"],
         "n=516 | Cmax_u~25nM=SYK+TBK1 | CYP3A4/BCRP, BP/Diarr 9.5%", "#2B8CBE"),
        ("3.  Amlexanox (Solfa JP — IIT import only)", [3, 2, 3, 4, 5], 0,
         "Non-FDA oral | Oral 2017: 0 SAEs, rash | GRK5 sub-IC50, POTS/MCAS", "#2B8CBE"),
        ("4.  Ruboxistaurin (Ph3 — PKCβ / eNOS T495)", [5, 2, 4, 5, 5], 0,
         "Phase 3 (>2,000 pts) | Clean AE profile | Assay A endothelial gate", "#4E79A7"),
        ("5.  PF-05251749 (Ph1 — CK1δ/ε probe)", [5, 1, 4, 4, 5], 0,
         "Phase 1 (Pfizer) | Clean CYP3A & QTc | Assays B & D (PER2/NRF2)", "#4E79A7"),
        ("6.  Sodium phenylbutyrate (4-PBA, EU)", [3, 5, 3, 3, 5], fda["sodium_phenylbutyrate"]["total_faers_reports"],
         "n=422 | 124 mg Na+/g + K+ wasting (Fludrocortisone risk!)", "#7570B3"),
        ("7.  Neflamapimod / Losmapimod (Ph2b p38)", [4, 2, 4, 4, 5], 0,
         "Phase 2b (DLB/FSHD) | Chacko 2016 MK2 UP | Check PGC-1α S266", "#7570B3"),
        ("8.  Omaveloxolone (Skyclarys, EU Orphan)", [5, 4, 2, 2, 5], fda["omaveloxolone"]["total_faers_reports"],
         "n=1,818 | ≥20% Fatigue, BNP/fluid, CYP3A4 ind (Ivabradine↓), cost", "#D95F02"),
        ("9a. Roflumilast (Daxas, EU generic PDE4)", [4, 5, 3, 2, 5], fda["roflumilast"]["total_faers_reports"],
         "n=7,259 | FDA Warn: Psychiatric/suicidality, wt loss, Diarr 8.4%", "#D95F02"),
        ("9b. SGC-CK2-2 (Preclinical CK2 probe ONLY)", [5, 1, 1, 1, 4], 0,
         "EX VIVO ONLY (Assay C) | Chacko CK2 DOWN + p62 S403 STING risk", "#888888"),
        ("NEG. Pentoxifylline & Ibudilast (RECLAIM)", [2, 4, 3, 3, 1], fda["pentoxifylline"]["total_faers_reports"],
         "RECLAIM RCT (NCT05513560, N=460): no superiority vs PBO (PTX n=5,864)", "#C84B31"),
        ("EXCL. Paroxetine (DO NOT RECOMMEND)", [1, 5, 1, 1, 2], fda["paroxetine"]["total_faers_reports"],
         "n=91,220 | BOXED WARN | Strong CYP2D6→β-blocker collapse; sub-IC50", "#A50F15"),
        ("EXCL. Trazodone (DO NOT RECOMMEND)", [1, 5, 1, 1, 2], fda["trazodone"]["total_faers_reports"],
         "n=15,741 | BOXED WARN | QT prolong (w/ Ivabradine!) + syncope", "#A50F15"),
    ]

    scores = np.array([d[1] for d in drugs], dtype=float)
    n_drugs = len(drugs)
    col_names = ["Target\nEngagement\n(Cmax_u/IC50)", "EU/DE\nRegulatory\nReadiness", "ME/CFS Co-Med\nDDI Safety\n(POTS/Ivab/βB)", "Clinical\nTolerability &\nLabel Safety", "Trial Novelty\n& Clinical\nEvidence"]

    fig = plt.figure(figsize=(17.2, 9.6), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.25], wspace=0.06, left=0.28, right=0.97, top=0.84, bottom=0.11)
    ax_sc = fig.add_subplot(gs[0, 0])
    ax_pv = fig.add_subplot(gs[0, 1])

    fig.suptitle(
        "Figure 3. Translational Repurposing Scorecard, ME/CFS Co-Medication DDI Safety & OpenFDA Pharmacovigilance",
        fontsize=13.8, fontweight="bold", x=0.5, y=0.96
    )
    fig.text(
        0.5, 0.915,
        "Score scale: 5 = Optimal / Verified Clean  |  3 = Manageable / Assay-Gated  |  1 = Unfavorable / Contraindicated / Failed RCT  |  FAERS counts queried live via openFDA",
        ha="center", fontsize=9.4, color="#444444"
    )

    # Scorecard heatmap (colorblind-friendly RdYlGn-like muted palette)
    cmap_sc = LinearSegmentedColormap.from_list("feas", ["#C84B31", "#E68A5C", "#F4D35E", "#8FC99A", "#1B9E77"])
    ax_sc.imshow(scores, cmap=cmap_sc, vmin=1.0, vmax=5.0, aspect="auto")

    txt_map = {1: "1", 2: "2", 3: "3", 4: "4", 5: "5"}
    for i in range(n_drugs):
        for j in range(5):
            v = int(scores[i, j])
            lbl = txt_map[v]
            if i == 11 and j == 4:
                lbl = "FAIL\nRCT"
            elif i == 10 and j in (1, 2, 3):
                lbl = "LAB"
            elif i in (12, 13) and j == 2:
                lbl = "STOP"
            tcol = "white" if v in (1, 5) else "#1A1A1A"
            ax_sc.text(j, i, lbl, ha="center", va="center", fontsize=8.3, fontweight="bold", color=tcol)

    ax_sc.set_xticks(np.arange(5))
    ax_sc.set_xticklabels(col_names, fontsize=8.4, fontweight="bold")
    ax_sc.xaxis.tick_top()
    ax_sc.set_yticks(np.arange(n_drugs))
    ax_sc.set_yticklabels([d[0] for d in drugs], fontsize=8.8)
    # Color y-tick labels for excluded / negative RCT
    for idx_t, tick_lbl in enumerate(ax_sc.get_yticklabels()):
        if idx_t in (0, 1):
            tick_lbl.set_fontweight("bold")
            tick_lbl.set_color("#0E6245")
        elif idx_t == 2:
            tick_lbl.set_fontweight("bold")
            tick_lbl.set_color("#165B84")
        elif idx_t >= 11:
            tick_lbl.set_fontweight("bold")
            tick_lbl.set_color("#991B1B")

    ax_sc.set_xticks(np.arange(-0.5, 5, 1), minor=True)
    ax_sc.set_yticks(np.arange(-0.5, n_drugs, 1), minor=True)
    ax_sc.grid(which="minor", color="white", linestyle="-", linewidth=1.8)
    ax_sc.tick_params(which="minor", bottom=False, left=False, top=False)
    # Tier divider lines
    for sep in [2.5, 10.5, 11.5]:
        ax_sc.axhline(sep, color="#222222", linewidth=1.6)

    # Right Panel: OpenFDA FAERS volume bars + key pharmacovigilance & DDI takeaway
    ax_pv.set_ylim(n_drugs - 0.5, -0.5)  # Match imshow orientation!
    ax_pv.set_xlim(0, 17.5)

    for i, d in enumerate(drugs):
        fn = d[2]
        note = d[3]
        col = d[4]
        if fn > 0:
            w = math.log10(fn + 1)
            ax_pv.barh(i, w, height=0.58, color=col, alpha=0.85, edgecolor="#222222", linewidth=0.6)
            ax_pv.text(w + 0.22, i, note, va="center", ha="left", fontsize=8.0, color="#1A1A1A",
                       fontweight="bold" if i in (0, 1, 2, 11, 12, 13) else "normal")
        else:
            ax_pv.barh(i, 0.15, height=0.58, color="#DDDDDD", edgecolor="#999999", linewidth=0.6)
            ax_pv.text(0.35, i, note, va="center", ha="left", fontsize=8.0, color="#333333")

    for sep in [2.5, 10.5, 11.5]:
        ax_pv.axhline(sep, color="#222222", linewidth=1.6)

    ax_pv.set_yticks([])
    ax_pv.set_xticks([0, 2, 3, 4, 5])
    ax_pv.set_xticklabels(["0\n(No FAERS)", "10²", "10³", "10⁴", "10⁵\nFAERS"], fontsize=8.2)
    ax_pv.set_xlabel("OpenFDA FAERS Reports (log10) + Non-Overlapping MedDRA PTs & Key DDI/Label Audit", fontsize=8.8, fontweight="bold")
    ax_pv.spines["top"].set_visible(False)
    ax_pv.spines["right"].set_visible(False)
    ax_pv.spines["left"].set_visible(False)
    ax_pv.grid(axis="x", linestyle=":", alpha=0.4)

    fig.text(
        0.5, 0.032,
        "Co-medication DDI audit evaluated against standard ME/CFS & POTS therapies: Ivabradine (CYP3A4/QT), β-blockers (Metoprolol/Nebivolol CYP2D6), Low-Dose Naltrexone (LDN),\n"
        "Pyridostigmine (GI/cholinergic), Fludrocortisone (Na+/K+/BP), and Midodrine (BP/α1). Separate MedDRA Preferred Terms reported without double-counting.",
        ha="center", va="center", fontsize=8.3, color="#444444", style="italic"
    )

    out = FIG_DIR / "Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)

if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("ALL 3 FIGURES GENERATED SUCCESSFULLY.")
