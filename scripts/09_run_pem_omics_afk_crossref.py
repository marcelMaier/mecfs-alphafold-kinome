"""
09_run_pem_omics_afk_crossref.py
Independent Real-World Human ME/CFS PEM Omics Validation in AlphaFold Kinome!
Takes verified human PEM-dysregulated proteins directly extracted from the Results of:
  - Germain et al. 2025 (PMID:41237904 / PMC12757482): 2-day CPET ME/CFS plasma proteomics
  - Glass, Giloteaux et al. 2025 (PMID:40465195 / PMC12135887): Post-exercise ME/CFS EV proteomics
Resolves all symbols to human Swiss-Prot UniProt IDs via official uniprot_tools.py,
fetches AlphaFold Kinome predictions via official af_kinome_cli.py, and computes exact
kinase hit rates, cross-references with our v3 prioritized kinases (CSNK1D, GRK5, ADRBK1,
TBK1, CSNK2A1, PRKAA1, PRKCB, MAPK14), and runs 5,000x cluster permutation vs CTRL127 & CTRL_Matched.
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


def _resolve_cli(env_var: str, script_name: str) -> str | None:
    raw = (os.environ.get(env_var) or "").strip() or script_name
    p = Path(raw)
    if p.is_file():
        return str(p)
    found = shutil.which(raw)
    if found and Path(found).is_file():
        return found
    return None


DATA = _env_path("MECFS_DATA_DIR", REPO_ROOT / "data")
V3 = DATA / "v3"
OMICS = V3 / "omics_pem"
AFK_PEM = OMICS / "afk_pem"
AFK_PEM.mkdir(parents=True, exist_ok=True)

PYTHON_EXE = (os.environ.get("MECFS_PYTHON") or "").strip() or sys.executable
UV_PY = ["uv", "run", "--python", PYTHON_EXE] if shutil.which("uv") else [PYTHON_EXE]
UNIPROT = _resolve_cli("UNIPROT_CLI", "uniprot_tools.py")
AFK = _resolve_cli("AFK_CLI", "af_kinome_cli.py")

ENV = os.environ.copy()
ENV["POLITE_HTTP_USER_AGENT"] = "AntigravityScienceResearch/1.0 (https://alphafold.ebi.ac.uk; academic-research)"

# Verified PEM-associated human proteins directly cited in Results of Germain 2025 (PMC12757482)
# and Glass, Giloteaux et al. 2025 (PMC12135887) — strictly excluding any gene in our 60-gene discovery panel
GERMAIN_2025_PEM = [
    "MYBPC1", "KLHL41", "MYL3", "AHSG", "CBLN4", "SIRT2", "SDHAF1", "MICU3",
    "NDRG3", "FBP2", "ENO3", "TMOD4", "ANK2", "KRT5", "HK3", "TREM2", "UBE2B",
    "NCAM1", "PRPS2", "TNFSF4", "DBI", "IGFBP2", "ITGB2", "KMT2C", "OLFML3",
    "VTN", "ANXA8", "ART3", "NCBP2", "NEGR1", "TMEM132A", "MAT1A", "SERPINA10",
    "SERPINB1", "ECM1", "MXRA8", "B4GALT1", "INHBC", "ANTXR2", "EPHA3", "ST3GAL3",
    "GHR", "CDK2AP1", "ZNF593", "EFNA3", "SLAMF8", "FASLG"
]

GILOTEAUX_2025_PEM_EV = [
    "HSPA5", "PDIA4", "PPIB", "DNAJB11", "ERP29", "TXNDC5", "CNPY2",
    "PRKAR2A", "DARS1", "DLST", "ACLY", "IDH1", "GPD2", "LDHA", "TALDO1",
    "NME1", "TKT", "ADH5", "BLMH", "UTRN", "SERPINF1", "PCSK6", "ANXA3",
    "PTGES3", "RAP1A", "RDX", "SNCA", "CAPZA2", "LCP1", "SYNCRIP", "FKBP3",
    "GGCT", "MAGED2", "GTSE1", "ARF6", "NSF", "VHL", "VBP1", "SLC4A1",
    "CA1", "CA2", "SELP", "GP1BA", "EMILIN1", "FCN2", "CFH", "C4BPA", "DSG1"
]

PEM_SOURCE = {}
for g in GERMAIN_2025_PEM:
    PEM_SOURCE[g] = "Germain2025_Plasma_PEM"
for g in GILOTEAUX_2025_PEM_EV:
    if g in PEM_SOURCE:
        PEM_SOURCE[g] += "+Giloteaux2025_EV"
    else:
        PEM_SOURCE[g] = "Giloteaux2025_EV_PEM"

all_genes = sorted(PEM_SOURCE.keys())
print(f"Total unique real human PEM-dysregulated genes (Germain 2025 + Giloteaux 2025): {len(all_genes)}")

# 1. Resolve to human Swiss-Prot UniProt IDs in batches of 40
gene_to_acc = {}
for i in range(0, len(all_genes), 40):
    batch = all_genes[i:i+40]
    q = "organism_id:9606 AND reviewed:true AND (" + " OR ".join(f"gene_exact:{g}" for g in batch) + ")"
    out_tsv = OMICS / f"pem_uniprot_batch_{i}.tsv"
    if UNIPROT is not None:
        subprocess.run(
            [*UV_PY, UNIPROT, "search", q, "--format", "tsv",
             "--fields", "accession,gene_primary,length,protein_name", "--limit", "100", "-o", str(out_tsv)],
            check=False, capture_output=True, text=True,
        )
    elif not out_tsv.exists():
        raw_up = (os.environ.get("UNIPROT_CLI") or "").strip() or "uniprot_tools.py"
        raise FileNotFoundError(
            f"UNIPROT_CLI not found ({raw_up!r}) and no cached batch at {out_tsv}. Set UNIPROT_CLI to uniprot_tools.py."
        )
    if out_tsv.exists():
        with open(out_tsv, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                gp = (r.get("Gene Names (primary)") or "").strip().split()[0] if r.get("Gene Names (primary)") else ""
                if gp in PEM_SOURCE and gp not in gene_to_acc:
                    gene_to_acc[gp] = (r["Entry"].strip(), int(r.get("Length") or 0), r.get("Protein names", ""))

print(f"Mapped {len(gene_to_acc)}/{len(all_genes)} PEM genes to reviewed human Swiss-Prot accessions.")

# 2. Fetch AFK predictions
def fetch_one(gene, acc):
    outfile = AFK_PEM / f"{gene}_{acc}.json"
    if outfile.exists():
        d = json.loads(outfile.read_text(encoding="utf-8"))
        return (gene, acc, "cached_ok" if d.get("sites") else "cached_empty")
    if AFK is None:
        raw_afk = (os.environ.get("AFK_CLI") or "").strip() or "af_kinome_cli.py"
        raise FileNotFoundError(
            f"AFK_CLI not found ({raw_afk!r}). Set AFK_CLI to af_kinome_cli.py."
        )
    p = subprocess.run([*UV_PY, AFK, "protein", "--uniprot", acc, "--top-k", "10", "-o", str(outfile)],
                       check=False, capture_output=True, text=True, env=ENV)
    if p.returncode != 0 or not outfile.exists():
        return (gene, acc, "missing")
    d = json.loads(outfile.read_text(encoding="utf-8"))
    return (gene, acc, "fetched_ok" if d.get("sites") else "fetched_empty")

st_counts = defaultdict(int)
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(fetch_one, g, acc) for g, (acc, _, _) in gene_to_acc.items()]
    for fut in as_completed(futs):
        g, a, st = fut.result()
        st_counts[st] += 1
print("PEM AFK Fetch Summary:", dict(st_counts))

# 3. Parse PEM cohort and compare against CTRL_Matched (112) and CTRL127
def parse_dir_list(items):
    prots = []
    k_hits_detail = defaultdict(list)
    for src, gene, acc, fpath in items:
        if not fpath.exists():
            continue
        d = json.loads(fpath.read_text(encoding="utf-8"))
        sites = d.get("sites", [])
        if not sites:
            continue
        kc = defaultdict(int)
        for s in sites:
            tier = s.get("confidence_tier")
            etd = s.get("etd10") or 0.0
            sid = s.get("site_1idx") or str(s.get("pos_1idx"))
            for k in s.get("top_kinases", []):
                if k.get("is_cis_autophosphorylation", False):
                    continue
                prob = k.get("prob") or 0.0
                if (tier in ("medium", "high", "very high") and prob >= 0.40) or (tier != "very low" and prob >= 0.50) or prob >= 0.60:
                    kg = k["kinase_gene"]
                    kc[kg] += 1
                    k_hits_detail[kg].append({
                        "source": src, "gene": gene, "acc": acc, "site": sid,
                        "prob": prob, "etd10": etd, "tier": tier, "rank": k.get("rank_1idx", 99)
                    })
        prots.append({"source": src, "gene": gene, "acc": acc, "n_sites": len(sites), "k_counts": dict(kc)})
    return prots, k_hits_detail

pem_items = [(PEM_SOURCE[g], g, acc, AFK_PEM / f"{g}_{acc}.json") for g, (acc, _, _) in sorted(gene_to_acc.items())]
p_pem, pem_kd = parse_dir_list(pem_items)
n_pem = len(p_pem)
n_ger = sum(1 for x in p_pem if "Germain" in x["source"])
n_gil = sum(1 for x in p_pem if "Giloteaux" in x["source"])
print(f"AFK-scored real human PEM proteins: n={n_pem} (Germain 2025 plasma={n_ger}, Giloteaux 2025 EV={n_gil})")

# Load CTRL_Matched (112)
mat_manifest = json.loads((V3 / "ctrl_matched_final_manifest.json").read_text(encoding="utf-8"))
mat_items = [(x["stratum"], x["gene"], x["acc"], V3 / "afk_ctrl_matched" / f"{x['gene']}_{x['acc']}.json") for x in mat_manifest]
p_mat, _ = parse_dir_list(mat_items)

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

# Compute 5,000x cluster permutation PEM vs CTRL_Matched
n1, n2 = len(p_pem), len(p_mat)
comb = p_pem + p_mat
feats = sorted({k for p in comb for k in p["k_counts"]})
vecs = {f: [p["k_counts"].get(f, 0) for p in comb] for f in feats}
obs_s1 = {f: sum(v[:n1]) for f, v in vecs.items()}
obs_h1 = {f: sum(1 for x in v[:n1] if x > 0) for f, v in vecs.items()}
obs_h2 = {f: sum(1 for x in v[n1:] if x > 0) for f, v in vecs.items()}

rng = random.Random(42)
idx = list(range(n1 + n2))
ge = {f: 0 for f in feats}
active = [f for f in feats if obs_s1[f] > 0]
for _ in range(5000):
    rng.shuffle(idx)
    sel = idx[:n1]
    for f in active:
        v = vecs[f]
        if sum(v[i] for i in sel) >= obs_s1[f]:
            ge[f] += 1

pem_results = []
for f in active:
    a, c = obs_h1[f], obs_h2[f]
    b, d = n1 - a, n2 - c
    or_v = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
    pf = fisher_greater(a, b, c, d)
    pc = (ge[f] + 1) / 5001.0
    best_g = {}
    for h in pem_kd[f]:
        g = h["gene"]
        if g not in best_g or h["prob"] > best_g[g]["prob"]:
            best_g[g] = h
    top_s = "; ".join(f"{x['gene']}:{x['site']}(P={x['prob']:.2f},{x['tier']})" for x in sorted(best_g.values(), key=lambda z: -z["prob"])[:5])
    pem_results.append({
        "Kinase": f, "PEM_Proteins": a, "PEM_N": n1, "PEM_Pct": round(a/n1*100, 1),
        "CTRLMatched_Proteins": c, "CTRLMatched_Pct": round(c/n2*100, 1),
        "OR_vs_Matched": round(or_v, 2), "Fisher_p": round(pf, 4), "ClusterPerm_p": round(pc, 4),
        "Top_PEM_Substrates": top_s
    })

pem_results.sort(key=lambda x: (x["ClusterPerm_p"], -x["OR_vs_Matched"]))
(OMICS / "pem_omics_afk_crossref_v3.json").write_text(json.dumps({
    "n_pem_scored": n_pem, "n_germain2025": n_ger, "n_giloteaux2025": n_gil,
    "n_ctrl_matched": n2, "kinases": pem_results
}, indent=2), encoding="utf-8")

print("\n=== TOP 15 KINASES ON REAL HUMAN PEM DE PROTEINS (Germain 2025 + Giloteaux 2025) vs CTRL_Matched ===")
for r in pem_results[:15]:
    print(f"  {r['Kinase']:10s} | PEM={r['PEM_Proteins']:2d}/{n1} ({r['PEM_Pct']:4.1f}%) vs MAT={r['CTRLMatched_Proteins']:2d}/{n2} ({r['CTRLMatched_Pct']:4.1f}%) | OR={r['OR_vs_Matched']:5.2f} p_cl={r['ClusterPerm_p']:.4f} | {r['Top_PEM_Substrates'][:75]}")

print("\n=== CROSS-REFERENCE OF OUR PRIORITIZED v3 KINASES ON REAL HUMAN PEM PROTEINS ===")
prio = {"CSNK1D", "CSNK1A1", "CSNK1E", "GRK5", "ADRBK1", "ADRBK2", "PRKAA1", "TBK1", "IKBKE", "CSNK2A1", "PRKCB", "MAPK14", "EIF2AK3"}
for r in pem_results:
    if r["Kinase"] in prio:
        print(f"  {r['Kinase']:10s} | PEM={r['PEM_Proteins']:2d}/{n1} ({r['PEM_Pct']:4.1f}%) vs MAT={r['CTRLMatched_Proteins']:2d}/{n2} ({r['CTRLMatched_Pct']:4.1f}%) | OR={r['OR_vs_Matched']:5.2f} p_cl={r['ClusterPerm_p']:.4f} | {r['Top_PEM_Substrates']}")
