"""
02_fetch_controls_and_cluster_perm.py
1. Fetches AlphaFold Kinome (AFK) protein predictions via official af_kinome_cli.py
   (with POLITE_HTTP_USER_AGENT) for:
   - Compartment-, kinase-, and length-matched control candidates (target ~112-120 scored proteins)
   - Unfiltered background control expansion (29 existing CTRL + ~98 new -> target 127 scored proteins)
2. Performs rigorous 5,000x protein-cluster permutation tests + Benjamini-Hochberg FDR
   correction across BOTH individual kinases AND collapsed kinase families, comparing:
   - 56 ME/CFS vs CTRL29 (original v2 baseline)
   - 56 ME/CFS vs CTRL127 (unfiltered background control)
   - 56 ME/CFS vs CTRL_Matched (strict compartment-, kinase-, and length-matched control)
3. Audits within-protein pseudoreplication & paralog double-counting transparently.
4. Outputs results/MECFS_v3_Matched_ClusterPerm_Stats.csv and JSON audit logs.
"""
import csv
import json
import math
import os
import random
import shutil
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def _env_path(var: str, default: Path) -> Path:
    val = (os.environ.get(var) or "").strip()
    return Path(val) if val else default


def _require_cli(env_var: str, default_name: str) -> str:
    raw = (os.environ.get(env_var) or "").strip() or default_name
    p = Path(raw)
    if p.is_file():
        return str(p)
    found = shutil.which(raw)
    if found and Path(found).is_file():
        return found
    raise FileNotFoundError(
        f"{env_var} not found ({raw!r}). Set {env_var} to {default_name}."
    )


DATA = _env_path("MECFS_DATA_DIR", REPO_ROOT / "data")
V3 = DATA / "v3"
RESULTS_DIR = _env_path("MECFS_RESULTS_DIR", REPO_ROOT / "results")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

PYTHON_EXE = (os.environ.get("MECFS_PYTHON") or "").strip() or sys.executable
UV_PY = ["uv", "run", "--python", PYTHON_EXE] if shutil.which("uv") else [PYTHON_EXE]

AFK_MECFS = DATA / "afk"
AFK_CTRL29 = DATA / "afk_ctrl"
AFK_BG = V3 / "afk_ctrl_bg"
AFK_MATCHED = V3 / "afk_ctrl_matched"
AFK_BG.mkdir(parents=True, exist_ok=True)
AFK_MATCHED.mkdir(parents=True, exist_ok=True)

ENV = os.environ.copy()
ENV["POLITE_HTTP_USER_AGENT"] = "AntigravityScienceResearch/1.0 (https://alphafold.ebi.ac.uk; academic-research)"

def fetch_one(gene, acc, outdir):
    outfile = outdir / f"{gene}_{acc}.json"
    if outfile.exists():
        try:
            d = json.loads(outfile.read_text(encoding="utf-8"))
            return (gene, acc, "cached_ok" if d.get("sites") else "cached_empty")
        except (json.JSONDecodeError, OSError):
            outfile.unlink(missing_ok=True)
    afk_cli = _require_cli("AFK_CLI", "af_kinome_cli.py")
    cmd = [*UV_PY, afk_cli, "protein", "--uniprot", acc, "--top-k", "10", "-o", str(outfile)]
    p = subprocess.run(cmd, check=False, capture_output=True, text=True, env=ENV)
    if p.returncode != 0 or not outfile.exists():
        return (gene, acc, "missing")
    try:
        d = json.loads(outfile.read_text(encoding="utf-8"))
        return (gene, acc, "fetched_ok" if d.get("sites") else "fetched_empty")
    except (json.JSONDecodeError, OSError):
        return (gene, acc, "err")

# Load candidates
with open(V3 / "ctrl_matched_candidates.csv", encoding="utf-8") as fh:
    matched_cands = list(csv.DictReader(fh))
with open(V3 / "ctrl_bg_candidates.csv", encoding="utf-8") as fh:
    bg_cands = list(csv.DictReader(fh))

print(f"Fetching AFK predictions for {len(matched_cands)} matched and {len(bg_cands)} background candidates...")
jobs = [(r["gene"], r["acc"], AFK_MATCHED) for r in matched_cands] + [(r["gene"], r["acc"], AFK_BG) for r in bg_cands]

st_counts = defaultdict(int)
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(fetch_one, g, a, od) for g, a, od in jobs]
    for fut in as_completed(futs):
        g, a, st = fut.result()
        st_counts[st] += 1
print("AFK Fetch Summary:", dict(st_counts))

# Build final scored sets
mecfs_profile = json.loads((V3 / "mecfs56_profile.json").read_text(encoding="utf-8"))
mecfs_items = [(x["pillar"], x["gene"], x["acc"], AFK_MECFS / f"{x['gene']}_{x['acc']}.json") for x in mecfs_profile]

ctrl29_items = []
for f in sorted(AFK_CTRL29.glob("*.json")):
    g, a = f.stem.split("_", 1)
    d = json.loads(f.read_text(encoding="utf-8"))
    if d.get("sites"):
        ctrl29_items.append(("CTRL29", g, a, f))

# Unfiltered background CTRL127 = 29 existing + up to 98 scored new background controls
bg_scored = []
for r in bg_cands:
    f = AFK_BG / f"{r['gene']}_{r['acc']}.json"
    if f.exists():
        d = json.loads(f.read_text(encoding="utf-8"))
        if d.get("sites"):
            bg_scored.append(("CTRL_BG", r["gene"], r["acc"], f, int(r["length"])))
ctrl127_items = list(ctrl29_items) + [(x[0], x[1], x[2], x[3]) for x in bg_scored[:max(0, 127 - len(ctrl29_items))]]

# Strictly stratum-matched CTRL_Matched (exact 2:1 ratio per stratum where available -> ~112 proteins)
mecfs_strata_counts = defaultdict(int)
for x in mecfs_profile:
    mecfs_strata_counts[x["stratum"]] += 1

matched_by_stratum = defaultdict(list)
for r in matched_cands:
    f = AFK_MATCHED / f"{r['gene']}_{r['acc']}.json"
    if f.exists():
        d = json.loads(f.read_text(encoding="utf-8"))
        if d.get("sites"):
            matched_by_stratum[r["stratum"]].append((r["stratum"], r["gene"], r["acc"], f, int(r["length"])))

ctrl_matched_items = []
matched_manifest = []
for st, m_cnt in sorted(mecfs_strata_counts.items()):
    target_n = m_cnt * 2
    avail = matched_by_stratum[st][:target_n]
    for row in avail:
        ctrl_matched_items.append((row[0], row[1], row[2], row[3]))
        matched_manifest.append({"stratum": row[0], "gene": row[1], "acc": row[2], "length": row[4]})
    print(f"  Matched stratum {st:14s}: ME/CFS={m_cnt:2d} ({m_cnt/56*100:4.1f}%) | CTRL_Matched={len(avail):2d}")

n_m_tot = len(ctrl_matched_items)
for st in sorted(mecfs_strata_counts.keys()):
    c_st = sum(1 for x in matched_manifest if x["stratum"] == st)
    print(f"    Final % {st:14s}: ME/CFS={mecfs_strata_counts[st]/56*100:5.1f}% vs CTRL_Matched={c_st/n_m_tot*100:5.1f}%")
m_lens = sorted(x["length"] for x in matched_manifest)
print(f"Final panel sizes: ME/CFS={len(mecfs_items)}, CTRL29={len(ctrl29_items)}, CTRL127={len(ctrl127_items)}, CTRL_Matched={n_m_tot} (median len={m_lens[len(m_lens)//2]})")
(V3 / "ctrl_matched_final_manifest.json").write_text(json.dumps(matched_manifest, indent=2), encoding="utf-8")

# High-specificity hit extraction per protein (preserving site counts & collapsing family per site)
def parse_panel(items):
    # Returns list of protein dicts: {gene, pillar, kinase_sites: {k: n_sites}, family_sites: {fam: n_sites}, kinase_meta: ...}
    proteins = []
    k_meta = {}
    k_details = defaultdict(list)
    for pillar, gene, acc, fpath in items:
        d = json.loads(fpath.read_text(encoding="utf-8"))
        sites = d.get("sites", [])
        k_counts = defaultdict(int)
        fam_counts = defaultdict(int)
        for s in sites:
            tier = s.get("confidence_tier")
            etd = s.get("etd10") or 0.0
            sid = s.get("site_1idx") or str(s.get("pos_1idx"))
            fams_on_site = set()
            for k in s.get("top_kinases", []):
                if k.get("is_cis_autophosphorylation", False):
                    continue
                prob = k.get("prob") or 0.0
                rank = k.get("rank_1idx", 99)
                if (tier in ("medium", "high", "very high") and prob >= 0.40) or (tier != "very low" and prob >= 0.50) or prob >= 0.60:
                    kg = k["kinase_gene"]
                    kf = k.get("kinase_family") or kg
                    kgrp = k.get("kinase_group") or ""
                    ku = k.get("kinase_uniprot") or ""
                    k_meta[kg] = (kf, kgrp, ku)
                    k_counts[kg] += 1
                    fams_on_site.add(kf)
                    k_details[kg].append({
                        "pillar": pillar, "gene": gene, "acc": acc, "site": sid,
                        "prob": prob, "etd10": etd, "tier": tier, "rank": rank
                    })
            for kf in fams_on_site:
                fam_counts[kf] += 1
        proteins.append({
            "pillar": pillar, "gene": gene, "acc": acc, "n_sites": len(sites),
            "k_counts": dict(k_counts), "fam_counts": dict(fam_counts)
        })
    return proteins, k_meta, k_details

p_mecfs, km_m, kd_m = parse_panel(mecfs_items)
p_ctrl29, km_c29, _ = parse_panel(ctrl29_items)
p_ctrl127, km_c127, _ = parse_panel(ctrl127_items)
p_matched, km_mat, _ = parse_panel(ctrl_matched_items)

all_k_meta = {**km_c29, **km_c127, **km_mat, **km_m}

def fisher_greater(a, b, c, d):
    n1, n2 = a + b, c + d
    k = a + c
    N = n1 + n2
    denom = math.comb(N, k)
    pval = 0.0
    for x in range(a, min(n1, k) + 1):
        y = k - x
        if 0 <= y <= n2:
            pval += (math.comb(n1, x) * math.comb(n2, y)) / denom
    return min(1.0, pval)

def bh_fdr(pvals):
    m = len(pvals)
    if m == 0:
        return []
    indexed = sorted(enumerate(pvals), key=lambda x: x[1])
    qvals = [1.0] * m
    prev = 1.0
    for rank_rev in range(m, 0, -1):
        orig_i, p = indexed[rank_rev - 1]
        q = min(prev, p * m / rank_rev)
        qvals[orig_i] = min(1.0, q)
        prev = q
    return qvals

def run_cluster_perm(mecfs_prots, ctrl_prots, key_field="k_counts", n_perm=5000, seed=42):
    """
    Exact protein-cluster permutation test (5,000 permutations):
    Permutes protein-level labels (ME/CFS vs CTRL), keeping all sites within each protein
    intact (eliminating within-protein pseudoreplication!).
    Test statistic: difference in mean hit-sites per protein (site-burden cluster statistic)
    AND exact protein-level Fisher exact test (binary hit/miss per protein) + Haldane OR.
    Also records naive site-level Fisher p for transparent pseudoreplication audit!
    """
    n1 = len(mecfs_prots)
    n2 = len(ctrl_prots)
    N = n1 + n2
    combined = mecfs_prots + ctrl_prots
    # Collect all features present in ME/CFS or CTRL
    feats = sorted({k for p in combined for k in p[key_field]})
    # Build integer array per feature of length N
    feat_vecs = {f: [p[key_field].get(f, 0) for p in combined] for f in feats}
    obs_sum1 = {f: sum(v[:n1]) for f, v in feat_vecs.items()}
    obs_hits1 = {f: sum(1 for x in v[:n1] if x > 0) for f, v in feat_vecs.items()}
    obs_sum2 = {f: sum(v[n1:]) for f, v in feat_vecs.items()}
    obs_hits2 = {f: sum(1 for x in v[n1:] if x > 0) for f, v in feat_vecs.items()}

    # 5,000 permutations of indices
    rng = random.Random(seed)
    idx = list(range(N))
    ge_counts = {f: 0 for f in feats}
    # Pre-filter to features with at least 1 hit in ME/CFS (others have p=1)
    active_feats = [f for f in feats if obs_sum1[f] > 0]
    # Note: since total sum S = sum1 + sum2 is invariant under permutation,
    # mean1 - mean2 >= obs_mean1 - obs_mean2 is strictly equivalent to sum1_perm >= obs_sum1!
    for _ in range(n_perm):
        rng.shuffle(idx)
        sel = idx[:n1]
        for f in active_feats:
            v = feat_vecs[f]
            s1 = 0
            for i in sel:
                s1 += v[i]
            if s1 >= obs_sum1[f]:
                ge_counts[f] += 1

    # Total sites in panels for naive site-level audit
    tot_sites_m = sum(p["n_sites"] for p in mecfs_prots)
    tot_sites_c = sum(p["n_sites"] for p in ctrl_prots)

    out = {}
    p_clust_list = []
    p_fish_list = []
    for f in feats:
        a = obs_hits1[f]
        b = n1 - a
        c = obs_hits2[f]
        d = n2 - c
        or_val = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        p_fish = fisher_greater(a, b, c, d)
        p_clust = (ge_counts[f] + 1) / (n_perm + 1) if obs_sum1[f] > 0 else 1.0
        # Naive site-level Fisher (pseudoreplicated - for audit contrast only)
        sa = obs_sum1[f]
        sc = obs_sum2[f]
        p_naive_site = fisher_greater(sa, max(0, tot_sites_m - sa), sc, max(0, tot_sites_c - sc))
        out[f] = {
            "mecfs_proteins": a, "mecfs_n": n1, "mecfs_pct": round(a / n1 * 100, 1),
            "ctrl_proteins": c, "ctrl_n": n2, "ctrl_pct": round(c / n2 * 100, 1),
            "mecfs_sites": sa, "ctrl_sites": sc,
            "odds_ratio": round(or_val, 2),
            "fisher_p": round(p_fish, 5),
            "cluster_perm_p": round(p_clust, 5),
            "naive_site_p": round(p_naive_site, 6),
        }
        p_clust_list.append(p_clust)
        p_fish_list.append(p_fish)

    q_clust = bh_fdr(p_clust_list)
    q_fish = bh_fdr(p_fish_list)
    for i, f in enumerate(feats):
        out[f]["cluster_perm_bh_fdr"] = round(q_clust[i], 4)
        out[f]["fisher_bh_fdr"] = round(q_fish[i], 4)
    return out

print("Running 5,000x protein-cluster permutations across CTRL29, CTRL127 (unfiltered), and CTRL_Matched...")
k_vs_c29 = run_cluster_perm(p_mecfs, p_ctrl29, "k_counts", n_perm=5000, seed=42)
k_vs_c127 = run_cluster_perm(p_mecfs, p_ctrl127, "k_counts", n_perm=5000, seed=42)
k_vs_mat = run_cluster_perm(p_mecfs, p_matched, "k_counts", n_perm=5000, seed=42)

fam_vs_c127 = run_cluster_perm(p_mecfs, p_ctrl127, "fam_counts", n_perm=5000, seed=42)
fam_vs_mat = run_cluster_perm(p_mecfs, p_matched, "fam_counts", n_perm=5000, seed=42)

# Save comprehensive individual-kinase CSV
rows = []
for kg in sorted(kd_m.keys()):
    kf, kgrp, ku = all_k_meta.get(kg, ("", "", ""))
    r29 = k_vs_c29.get(kg, {})
    r127 = k_vs_c127.get(kg, {})
    rmat = k_vs_mat.get(kg, {})
    hits = kd_m[kg]
    pillars = sorted({h["pillar"] for h in hits})
    n_r1 = sum(1 for h in hits if h["rank"] == 1)
    best_per_gene = {}
    for h in hits:
        g = h["gene"]
        if g not in best_per_gene or (h["prob"], h["etd10"]) > (best_per_gene[g]["prob"], best_per_gene[g]["etd10"]):
            best_per_gene[g] = h
    top_subs = "; ".join(
        f"{b['gene']}:{b['site']}(P={b['prob']:.2f},r{b['rank']},{b['tier']})"
        for b in sorted(best_per_gene.values(), key=lambda z: (-z["prob"], -z["etd10"]))[:6]
    )
    rows.append({
        "Kinase_Gene": kg,
        "Kinase_Family": kf,
        "Kinase_Group": kgrp,
        "Kinase_UniProt": ku,
        "Pillars_of_8": len(pillars),
        "MECFS_Proteins_of_56": rmat.get("mecfs_proteins", 0),
        "MECFS_Pct": rmat.get("mecfs_pct", 0.0),
        "MECFS_Hit_Sites": rmat.get("mecfs_sites", 0),
        "Rank1_Sites": n_r1,
        # CTRL29 (v2 legacy)
        "CTRL29_Proteins": r29.get("ctrl_proteins", 0),
        "CTRL29_OR": r29.get("odds_ratio", 1.0),
        "CTRL29_Fisher_p": r29.get("fisher_p", 1.0),
        # CTRL127 (unfiltered background)
        "CTRL127_Proteins": r127.get("ctrl_proteins", 0),
        "CTRL127_Pct": r127.get("ctrl_pct", 0.0),
        "CTRL127_OR": r127.get("odds_ratio", 1.0),
        "CTRL127_ClusterPerm_p": r127.get("cluster_perm_p", 1.0),
        "CTRL127_ClusterPerm_BH_FDR": r127.get("cluster_perm_bh_fdr", 1.0),
        # CTRL_Matched (compartment + kinase + length matched)
        "CTRLMatched_N": rmat.get("ctrl_n", n_m_tot),
        "CTRLMatched_Proteins": rmat.get("ctrl_proteins", 0),
        "CTRLMatched_Pct": rmat.get("ctrl_pct", 0.0),
        "CTRLMatched_Hit_Sites": rmat.get("ctrl_sites", 0),
        "CTRLMatched_OR": rmat.get("odds_ratio", 1.0),
        "CTRLMatched_Fisher_p": rmat.get("fisher_p", 1.0),
        "CTRLMatched_Fisher_BH_FDR": rmat.get("fisher_bh_fdr", 1.0),
        "CTRLMatched_ClusterPerm_p": rmat.get("cluster_perm_p", 1.0),
        "CTRLMatched_ClusterPerm_BH_FDR": rmat.get("cluster_perm_bh_fdr", 1.0),
        "CTRLMatched_NaiveSite_p_AUDIT_ONLY": rmat.get("naive_site_p", 1.0),
        "Top_MECFS_Substrates": top_subs,
    })

rows.sort(key=lambda x: (x["CTRLMatched_ClusterPerm_p"], -x["CTRLMatched_OR"], -x["Pillars_of_8"]))
out_csv = RESULTS_DIR / "MECFS_v3_Matched_ClusterPerm_Stats.csv"
with open(out_csv, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

# Also save family-level collapsed cluster permutation JSON
fam_rows = []
for fam in sorted(fam_vs_mat.keys()):
    if fam_vs_mat[fam]["mecfs_proteins"] == 0:
        continue
    fam_rows.append({
        "Kinase_Family": fam,
        "vs_CTRL127": fam_vs_c127.get(fam, {}),
        "vs_CTRLMatched": fam_vs_mat.get(fam, {}),
    })
fam_rows.sort(key=lambda x: x["vs_CTRLMatched"]["cluster_perm_p"])
(V3 / "family_cluster_perm_v3.json").write_text(json.dumps(fam_rows, indent=2), encoding="utf-8")

print(f"\nSaved {len(rows)} kinases to {out_csv}")
print("\n=== SUMMARY: INDIVIDUAL KINASES (56 ME/CFS vs CTRL127 vs CTRL_Matched) ===")
sig_c127_fdr = sum(1 for r in rows if r["CTRL127_ClusterPerm_BH_FDR"] < 0.05)
sig_mat_fdr = sum(1 for r in rows if r["CTRLMatched_ClusterPerm_BH_FDR"] < 0.05)
print(f"Kinases surviving BH-FDR < 0.05: vs CTRL127 = {sig_c127_fdr}, vs CTRL_Matched = {sig_mat_fdr}")
print("\nTop 20 by CTRL_Matched ClusterPerm_p:")
for r in rows[:20]:
    print(f"  {r['Kinase_Gene']:10s} [{r['Kinase_Family']:7s}] | ME={r['MECFS_Proteins_of_56']:2d}/56 ({r['MECFS_Pct']:4.1f}%) | "
          f"C127={r['CTRL127_Proteins']:2d}/{len(ctrl127_items)} OR={r['CTRL127_OR']:5.2f} p_cl={r['CTRL127_ClusterPerm_p']:.4f} q={r['CTRL127_ClusterPerm_BH_FDR']:.3f} | "
          f"MAT={r['CTRLMatched_Proteins']:2d}/{n_m_tot} OR={r['CTRLMatched_OR']:5.2f} p_cl={r['CTRLMatched_ClusterPerm_p']:.4f} q={r['CTRLMatched_ClusterPerm_BH_FDR']:.3f}")

print("\nKey Audited Kinases (GRK5, ADRBK1, ADRBK2, CSNK1D, CSNK1A1, CSNK1E, CSNK2A1, TBK1, IKBKE, PRKCB, MAPK14, EIF2AK3, ATM, ATR, STK3, STK4, PLK1):")
audit_set = {"GRK5", "ADRBK1", "ADRBK2", "CSNK1D", "CSNK1A1", "CSNK1E", "CSNK2A1", "TBK1", "IKBKE", "PRKCB", "MAPK14", "EIF2AK3", "ATM", "ATR", "STK3", "STK4", "PLK1", "MAP3K7"}
for r in rows:
    if r["Kinase_Gene"] in audit_set:
        print(f"  {r['Kinase_Gene']:10s} [{r['Kinase_Family']:7s}] | ME={r['MECFS_Proteins_of_56']:2d}/56 ({r['MECFS_Pct']:4.1f}%) | "
              f"C127={r['CTRL127_Proteins']:2d}/{len(ctrl127_items)} OR={r['CTRL127_OR']:5.2f} p_cl={r['CTRL127_ClusterPerm_p']:.4f} q={r['CTRL127_ClusterPerm_BH_FDR']:.3f} | "
              f"MAT={r['CTRLMatched_Proteins']:2d}/{n_m_tot} OR={r['CTRLMatched_OR']:5.2f} p_cl={r['CTRLMatched_ClusterPerm_p']:.4f} q={r['CTRLMatched_ClusterPerm_BH_FDR']:.3f}")

print("\n=== TOP 12 COLLAPSED KINASE FAMILIES (NO PARALOG DOUBLE-COUNTING) ===")
for fr in fam_rows[:12]:
    c1 = fr["vs_CTRL127"]
    cm = fr["vs_CTRLMatched"]
    print(f"  {fr['Kinase_Family']:10s} | ME={cm['mecfs_proteins']:2d}/56 ({cm['mecfs_pct']:4.1f}%, {cm['mecfs_sites']:3d} sites) | "
          f"C127: OR={c1['odds_ratio']:5.2f} p_cl={c1['cluster_perm_p']:.4f} q={c1['cluster_perm_bh_fdr']:.3f} | "
          f"MAT: OR={cm['odds_ratio']:5.2f} p_cl={cm['cluster_perm_p']:.4f} q={cm['cluster_perm_bh_fdr']:.3f}")
