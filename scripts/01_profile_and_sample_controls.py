"""
01_profile_and_sample_controls.py
Profiles the 56 scored ME/CFS proteins (subcellular compartment, kinase status, length)
via official uniprot_tools.py, and constructs:
  1. Unfiltered background control panel (CTRL127: 29 original + ~98 diverse human Swiss-Prot)
  2. Strict compartment-, kinase-, and length-matched human control panel (~112-120 proteins)
Deterministic random seed (42) for full reproducibility.
"""
import csv
import json
import os
import random
import shutil
import subprocess
import sys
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
V3.mkdir(parents=True, exist_ok=True)

PYTHON_EXE = (os.environ.get("MECFS_PYTHON") or "").strip() or sys.executable
UV_PY = ["uv", "run", "--python", PYTHON_EXE] if shutil.which("uv") else [PYTHON_EXE]

PILLAR_MAP = {
    "RABGAP1L": "1_DecodeME", "BTN2A2": "1_DecodeME", "FBXL4": "1_DecodeME", "ARFGEF2": "1_DecodeME",
    "CSE1L": "1_DecodeME", "CA10": "1_DecodeME", "OLFM4": "1_DecodeME", "PKM": "1_DecodeME",
    "TLR3": "1_DecodeME", "PDE4B": "1_DecodeME", "PDE4D": "1_DecodeME", "IGF1R": "1_DecodeME",
    "NLGN1": "1_DecodeME", "PTPRD": "1_DecodeME", "CD22": "1_DecodeME", "TBC1D5": "1_DecodeME",
    "CLOCK": "1_DecodeME", "ABCA1": "1_DecodeME",
    "WASF3": "2_Mito_ERStress", "ATAD3A": "2_Mito_ERStress", "ATP5IF1": "2_Mito_ERStress",
    "PDHA1": "2_Mito_ERStress", "ATP5F1A": "2_Mito_ERStress", "ATP5F1B": "2_Mito_ERStress",
    "PRKAA1": "2_Mito_ERStress", "DNM1L": "2_Mito_ERStress", "MFN2": "2_Mito_ERStress",
    "PPARGC1A": "2_Mito_ERStress", "PINK1": "2_Mito_ERStress",
    "ATG13": "3_Autophagy", "ULK1": "3_Autophagy", "BECN1": "3_Autophagy", "DENND3": "3_Autophagy",
    "SQSTM1": "3_Autophagy", "TSC2": "3_Autophagy", "RPTOR": "3_Autophagy",
    "TRPM3": "4_IonChannel_Muscle", "TRPM7": "4_IonChannel_Muscle", "RYR1": "4_IonChannel_Muscle",
    "ATP2A1": "4_IonChannel_Muscle", "SLC16A3": "4_IonChannel_Muscle",
    "NOS3": "5_Vascular_GPCR", "HSP90AA1": "5_Vascular_GPCR", "ADRB2": "5_Vascular_GPCR",
    "CHRM3": "5_Vascular_GPCR", "AGTR1": "5_Vascular_GPCR", "EDNRA": "5_Vascular_GPCR",
    "S1PR1": "5_Vascular_GPCR",
    "EIF2S1": "6_Antiviral_ISR", "STING1": "6_Antiviral_ISR", "IRF3": "6_Antiviral_ISR",
    "NLRP3": "6_Antiviral_ISR", "TICAM1": "6_Antiviral_ISR",
    "STAT1": "7_Immune_Neuro", "STAT3": "7_Immune_Neuro", "RELA": "7_Immune_Neuro",
    "MAPT": "7_Immune_Neuro", "NFE2L2": "7_Immune_Neuro",
    "PER2": "8_Circadian_Hypoxia", "HIF1A": "8_Circadian_Hypoxia",
}

# 1. Identify exact 56 scored ME/CFS proteins in data/afk
scored_mecfs = []
for f in sorted((DATA / "afk").glob("*.json")):
    gene, acc = f.stem.split("_", 1)
    if gene not in PILLAR_MAP:
        continue
    d = json.loads(f.read_text(encoding="utf-8"))
    if d.get("sites"):
        scored_mecfs.append((PILLAR_MAP[gene], gene, acc, len(d["sites"])))

print(f"Scored ME/CFS proteins: {len(scored_mecfs)}")
assert len(scored_mecfs) == 56, f"Expected 56, got {len(scored_mecfs)}"

# Also check existing 29 CTRL
scored_ctrl29 = []
for f in sorted((DATA / "afk_ctrl").glob("*.json")):
    gene, acc = f.stem.split("_", 1)
    d = json.loads(f.read_text(encoding="utf-8"))
    if d.get("sites"):
        scored_ctrl29.append((gene, acc, len(d["sites"])))
print(f"Existing scored CTRL29: {len(scored_ctrl29)}")

def run_uniprot_search(query, outpath, limit=300):
    uniprot_cli = _require_cli("UNIPROT_CLI", "uniprot_tools.py")
    cmd = [
        *UV_PY, uniprot_cli, "search", query,
        "--format", "tsv",
        "--fields", "accession,gene_primary,length,cc_subcellular_location,keyword,protein_families",
        "--limit", str(limit),
        "-o", str(outpath),
    ]
    p = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"UniProt search failed: {p.stderr}")
    with open(outpath, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

# Fetch UniProt metadata for the 56 ME/CFS proteins
accs_q = " OR ".join(f"accession:{acc}" for _, _, acc, _ in scored_mecfs)
mecfs_meta = run_uniprot_search(f"({accs_q})", V3 / "mecfs56_uniprot_meta.tsv", limit=100)
meta_by_acc = {r["Entry"]: r for r in mecfs_meta}

def classify_protein(row):
    kw = (row.get("Keywords") or "").lower()
    sub = (row.get("Subcellular location [CC]") or "").lower()
    fam = (row.get("Protein families") or "").lower()
    # Precise kinase check: UniProt keyword "Kinase" + protein kinase family or Ser/Thr/Tyr kinase
    is_pkin = ("serine/threonine-protein kinase" in kw) or ("tyrosine-protein kinase" in kw) or ("protein kinase superfamily" in fam) or ("alpha-type protein kinase" in fam)
    is_mito = ("mitochondrion" in kw) or ("mitochondrion" in sub)
    is_mem = ("cell membrane" in sub) or ("plasma membrane" in sub) or ("transmembrane" in kw and not is_mito)
    length = int(row.get("Length") or 0)
    if is_pkin:
        stratum = "Kinase"
    elif is_mito:
        stratum = "Mitochondrion"
    elif is_mem:
        stratum = "CellMembrane"
    else:
        stratum = "CytoNucOther"
    return {
        "is_protein_kinase": is_pkin,
        "is_mitochondrion": is_mito,
        "is_membrane": is_mem,
        "stratum": stratum,
        "length": length,
    }

mecfs_profile = []
strata_counts = {}
for pillar, gene, acc, nsites in scored_mecfs:
    r = meta_by_acc.get(acc, {})
    c = classify_protein(r)
    strata_counts[c["stratum"]] = strata_counts.get(c["stratum"], 0) + 1
    mecfs_profile.append({
        "pillar": pillar, "gene": gene, "acc": acc, "afk_sites": nsites, **c
    })

n_kin = sum(1 for x in mecfs_profile if x["is_protein_kinase"])
n_mem = sum(1 for x in mecfs_profile if x["is_membrane"])
n_mito = sum(1 for x in mecfs_profile if x["is_mitochondrion"])
lengths = sorted(x["length"] for x in mecfs_profile)
med_len = lengths[len(lengths)//2]
print(f"ME/CFS 56 profile: Kinases={n_kin} ({n_kin/56*100:.1f}%), Membrane={n_mem} ({n_mem/56*100:.1f}%), Mito={n_mito} ({n_mito/56*100:.1f}%), Median len={med_len}, IQR=({lengths[14]}, {lengths[42]})")
print("ME/CFS 56 mutually exclusive strata:", strata_counts)
(V3 / "mecfs56_profile.json").write_text(json.dumps(mecfs_profile, indent=2), encoding="utf-8")

# Exclude set: all 60 ME/CFS genes + existing 29 CTRL
exclude_genes = set(PILLAR_MAP.keys())
exclude_accs = {acc for _, _, acc, _ in scored_mecfs}
ctrl29_genes = {g for g, _, _ in scored_ctrl29}
ctrl29_accs = {a for _, a, _ in scored_ctrl29}

# 2. Query UniProt pools for our 4 matched strata (human, reviewed, phosphoprotein to ensure high AFK hit yield, length 150-2600)
# Note: using keyword:KW-0597 (Phosphoprotein) ensures sampled proteins are actually phosphorylated human proteins (fair baseline for AFK!)
pools = {
    "Kinase": run_uniprot_search(
        'organism_id:9606 AND reviewed:true AND keyword:KW-0597 AND (keyword:KW-0723 OR keyword:KW-0829) AND length:[250 TO 2500]',
        V3 / "pool_kinases.tsv", limit=200
    ),
    "Mitochondrion": run_uniprot_search(
        'organism_id:9606 AND reviewed:true AND keyword:KW-0597 AND keyword:KW-0496 AND NOT keyword:KW-0723 AND NOT keyword:KW-0829 AND length:[150 TO 2000]',
        V3 / "pool_mito.tsv", limit=300
    ),
    "CellMembrane": run_uniprot_search(
        'organism_id:9606 AND reviewed:true AND keyword:KW-0597 AND keyword:KW-1003 AND NOT keyword:KW-0496 AND NOT keyword:KW-0723 AND NOT keyword:KW-0829 AND length:[200 TO 2500]',
        V3 / "pool_membrane.tsv", limit=400
    ),
    "CytoNucOther": run_uniprot_search(
        'organism_id:9606 AND reviewed:true AND keyword:KW-0597 AND (keyword:KW-0963 OR keyword:KW-0539) AND NOT keyword:KW-1003 AND NOT keyword:KW-0496 AND NOT keyword:KW-0723 AND NOT keyword:KW-0829 AND length:[200 TO 2500]',
        V3 / "pool_cytonuc.tsv", limit=400
    ),
    # Unfiltered diverse background pool (non-kinase housekeeping/general phosphoproteins, mirroring CTRL127)
    "Background": run_uniprot_search(
        'organism_id:9606 AND reviewed:true AND keyword:KW-0597 AND NOT keyword:KW-0723 AND NOT keyword:KW-0829 AND NOT keyword:KW-1003 AND NOT keyword:KW-0496 AND length:[150 TO 1800]',
        V3 / "pool_background.tsv", limit=350
    ),
}

rng = random.Random(42)

def sample_length_matched(pool, target_lengths, n_needed, used_genes, used_accs):
    # Filter valid candidates
    cands = []
    for r in pool:
        g = (r.get("Gene Names (primary)") or "").strip().split()[0] if r.get("Gene Names (primary)") else ""
        a = (r.get("Entry") or "").strip()
        if not g or not a or g in used_genes or a in used_accs:
            continue
        L = int(r.get("Length") or 0)
        if L < 100 or L > 2600:
            continue
        cands.append((g, a, L, r))
    rng.shuffle(cands)
    chosen = []
    # Match each target length greedily to closest available candidate (with small jitter)
    t_expanded = []
    while len(t_expanded) < n_needed:
        t_expanded.extend(target_lengths)
    t_expanded = t_expanded[:n_needed]
    avail = list(cands)
    for tl in t_expanded:
        if not avail:
            break
        # Pick among top 15 closest in length randomly for diversity
        avail.sort(key=lambda x: abs(x[2] - tl))
        top_k = avail[:min(15, len(avail))]
        pick = rng.choice(top_k)
        chosen.append(pick)
        avail.remove(pick)
        used_genes.add(pick[0])
        used_accs.add(pick[1])
    return chosen

# Target 2.5x oversample to guarantee ~115-120 AFK-scored matched controls after any AFK API misses
used_g = set(exclude_genes) | set(ctrl29_genes)
used_a = set(exclude_accs) | set(ctrl29_accs)

matched_targets = {}
for st in ["Kinase", "Mitochondrion", "CellMembrane", "CytoNucOther"]:
    st_lens = [x["length"] for x in mecfs_profile if x["stratum"] == st]
    # Aim for ~2.4x oversample so after ~85% AFK coverage we have ~2.0x exact matched (112-120 scored)
    n_want = max(12, round(len(st_lens) * 2.4))
    picks = sample_length_matched(pools[st], st_lens, n_want, used_g, used_a)
    matched_targets[st] = picks
    print(f"Sampled {st}: ME/CFS={len(st_lens)} -> sampled {len(picks)} candidates (median len ME/CFS={sorted(st_lens)[len(st_lens)//2]} vs sample={sorted(p[2] for p in picks)[len(picks)//2]})")

matched_rows = []
for st, picks in matched_targets.items():
    for g, a, L, r in picks:
        matched_rows.append({"stratum": st, "gene": g, "acc": a, "length": L})

with open(V3 / "ctrl_matched_candidates.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["stratum", "gene", "acc", "length"])
    w.writeheader()
    w.writerows(matched_rows)

# Also sample unfiltered background expansion (29 existing + ~115 new -> target 127 scored)
bg_used_g = set(exclude_genes) | set(ctrl29_genes)
bg_used_a = set(exclude_accs) | set(ctrl29_accs)
bg_cands = []
for r in pools["Background"]:
    g = (r.get("Gene Names (primary)") or "").strip().split()[0] if r.get("Gene Names (primary)") else ""
    a = (r.get("Entry") or "").strip()
    L = int(r.get("Length") or 0)
    if not g or not a or g in bg_used_g or a in bg_used_a:
        continue
    bg_used_g.add(g)
    bg_used_a.add(a)
    bg_cands.append({"gene": g, "acc": a, "length": L})
rng.shuffle(bg_cands)
bg_picks = bg_cands[:120]
with open(V3 / "ctrl_bg_candidates.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["gene", "acc", "length"])
    w.writeheader()
    w.writerows(bg_picks)

print(f"Saved {len(matched_rows)} matched candidates and {len(bg_picks)} background candidates.")
