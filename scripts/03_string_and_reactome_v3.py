"""
03_string_and_reactome_v3.py
1. Complete STRING (TaxID 9606) mapping & network retrieval via official string_cli.py,
   explicitly including SYK, AKT1, CDK9, MAPKAPK2 alongside all prioritized kinases & substrates.
   Saves full edges to results/MECFS_v3_STRING_Edges_9606.csv.
2. Non-circular Reactome Pathway Enrichment via official reactome_analysis.py:
   - Substrates-only check (proving v2 circularity)
   - Unbiased GRK5 reverse-scan substrates (n=59)
   - Unbiased CSNK1D reverse-scan substrates (n=61)
   - Unbiased ADRBK1 (GRK2) reverse-scan substrates (n=58)
   - Unbiased TBK1 reverse-scan substrates (n=98)
"""
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def _env_path(var: str, default: Path) -> Path:
    val = (os.environ.get(var) or "").strip()
    return Path(val) if val else default


def _require_cli(env_var: str, script_name: str) -> str:
    raw = (os.environ.get(env_var) or "").strip() or script_name
    p = Path(raw)
    if p.is_file():
        return str(p)
    found = shutil.which(raw)
    if found and Path(found).is_file():
        return found
    raise FileNotFoundError(
        f"{env_var} not found ({raw!r}). Set {env_var} to {script_name}."
    )


DATA = _env_path("MECFS_DATA_DIR", REPO_ROOT / "data")
V3 = DATA / "v3"
RESULTS_DIR = _env_path("MECFS_RESULTS_DIR", REPO_ROOT / "results")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

PYTHON_EXE = (os.environ.get("MECFS_PYTHON") or "").strip() or sys.executable
UV_PY = ["uv", "run", "--python", PYTHON_EXE] if shutil.which("uv") else [PYTHON_EXE]

S_DIR = V3 / "string"
R_DIR = V3 / "reactome"
S_DIR.mkdir(parents=True, exist_ok=True)
R_DIR.mkdir(parents=True, exist_ok=True)

# 1. STRING TaxID 9606 Network
NODES = [
    # Prioritized & audited kinases (explicitly adding SYK, AKT1, CDK9, MAPKAPK2!)
    "CSNK1D", "CSNK1A1", "CSNK1E", "GRK5", "ADRBK1", "ADRBK2",
    "TBK1", "IKBKE", "CSNK2A1", "CSNK2A2", "PRKCB", "MAPK14", "MAPK13",
    "EIF2AK3", "EIF2AK2", "MAP3K7", "DYRK2", "PRKAA1", "GSK3B",
    "SYK", "AKT1", "CDK9", "MAPKAPK2",
    # Key ME/CFS substrates across 8 pillars + reverse-scan hits (BDKRB2, STOML2)
    "WASF3", "TRPM3", "TRPM7", "NOS3", "ADRB2", "BDKRB2", "CHRM3",
    "AGTR1", "EDNRA", "S1PR1", "PER2", "NFE2L2", "SQSTM1", "ATG13",
    "STING1", "TICAM1", "IRF3", "RELA", "STAT1", "STAT3", "EIF2S1",
    "SLC16A3", "CD22", "PDE4B", "PDE4D", "RABGAP1L", "ARFGEF2", "CSE1L",
    "HSP90AA1", "STOML2", "PPARGC1A", "PDHA1", "ULK1", "BECN1", "TSC2",
    "RPTOR", "MAPT", "DENND3", "TBC1D5", "TLR3", "NLRP3", "CUL3"
]

map_out = S_DIR / "string_map_9606.tsv"
string_cli = _require_cli("STRING_CLI", "string_cli.py")
p1 = subprocess.run(
    [*UV_PY, string_cli, "map", "--identifiers", *NODES, "--species", "9606", "--output", str(map_out)],
    check=False, capture_output=True, text=True,
)
print("STRING map rc:", p1.returncode, p1.stdout.strip()[:200], p1.stderr.strip()[:200])

mapped_ids = []
id_to_name = {}
with open(map_out, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        sid = r.get("stringId")
        pname = r.get("preferredName")
        if sid and sid not in id_to_name:
            mapped_ids.append(sid)
            id_to_name[sid] = pname
print(f"Mapped {len(mapped_ids)}/{len(NODES)} nodes to STRING 9606.")
for req in ["SYK", "AKT1", "CDK9", "MAPKAPK2"]:
    found = req in id_to_name.values()
    print(f"  Check added node {req}: {'OK' if found else 'MISSING'}")

net_out = S_DIR / "string_network_9606.tsv"
p2 = subprocess.run(
    [*UV_PY, string_cli, "network", "--identifiers", *mapped_ids,
     "--species", "9606", "--required_score", "400", "--network_type", "functional",
     "--output", str(net_out)],
    check=False, capture_output=True, text=True,
)
print("STRING network rc:", p2.returncode, p2.stdout.strip()[:200], p2.stderr.strip()[:200])

# Convert to clean CSV with deduplicated undirected edges sorted by score desc
edges = {}
with open(net_out, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        a = r.get("preferredName_A", "")
        b = r.get("preferredName_B", "")
        if not a or not b or a == b:
            continue
        pair = tuple(sorted([a, b]))
        sc = float(r.get("score") or 0)
        if pair not in edges or sc > edges[pair]["combined_score"]:
            edges[pair] = {
                "node_A": pair[0],
                "node_B": pair[1],
                "stringId_A": r.get("stringId_A", ""),
                "stringId_B": r.get("stringId_B", ""),
                "combined_score": round(sc, 3),
                "experimental_escore": round(float(r.get("escore") or 0), 3),
                "database_dscore": round(float(r.get("dscore") or 0), 3),
                "textmining_tscore": round(float(r.get("tscore") or 0), 3),
                "coexpression_ascore": round(float(r.get("ascore") or 0), 3),
            }

sorted_edges = sorted(edges.values(), key=lambda x: (-x["combined_score"], x["node_A"], x["node_B"]))
csv_out = RESULTS_DIR / "MECFS_v3_STRING_Edges_9606.csv"
with open(csv_out, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(sorted_edges[0].keys()))
    w.writeheader()
    w.writerows(sorted_edges)
print(f"Saved {len(sorted_edges)} unique STRING 9606 edges (>=0.400) to {csv_out}")

# Print key kinase-substrate & new node edges
key_pairs = [
    ("TBK1", "STING1"), ("TBK1", "TICAM1"), ("TBK1", "IRF3"), ("TBK1", "SQSTM1"),
    ("IKBKE", "STING1"), ("IKBKE", "TICAM1"), ("IKBKE", "IRF3"),
    ("CSNK1D", "PER2"), ("CSNK1E", "PER2"), ("CSNK1D", "NFE2L2"),
    ("GRK5", "ADRB2"), ("GRK5", "AGTR1"), ("ADRBK1", "ADRB2"), ("ADRBK1", "BDKRB2"),
    ("PRKCB", "NOS3"), ("AKT1", "NOS3"), ("MAPK14", "MAPKAPK2"),
    ("SYK", "CD22"), ("SYK", "TLR3"), ("CDK9", "RELA"), ("CDK9", "STAT3"),
    ("GSK3B", "NFE2L2"), ("CSNK2A1", "SQSTM1"), ("CSNK2A1", "HSP90AA1"),
    ("EIF2AK3", "EIF2S1"), ("MAP3K7", "RELA"), ("MAP3K7", "MAPK14"),
]
print("\nKey STRING 9606 edges:")
for a, b in key_pairs:
    pair = tuple(sorted([a, b]))
    e = edges.get(pair)
    if e:
        print(f"  {a}-{b}: score={e['combined_score']:.3f} (exp={e['experimental_escore']:.3f}, db={e['database_dscore']:.3f}, txt={e['textmining_tscore']:.3f})")
    else:
        print(f"  {a}-{b}: <0.400 / absent")

# 2. Non-circular Reactome Pathway Enrichment
def run_reactome(label, id_list):
    outf = R_DIR / f"reactome_{label}.json"
    data_str = ",".join(sorted(set(id_list)))
    react_cli = _require_cli("REACTOME_CLI", "reactome_analysis.py")
    p = subprocess.run(
        [*UV_PY, react_cli, "analyze", "--data", data_str, "--fdr", "0.05", "--limit", "30", "--output", str(outf)],
        check=False, capture_output=True, text=True,
    )
    if p.returncode != 0 or not outf.exists():
        print(f"Reactome {label} failed: {p.stderr[:200]}")
        return []
    rd = json.loads(outf.read_text(encoding="utf-8"))
    pws = rd.get("pathways", [])
    print(f"\nReactome [{label}] (n_input={len(set(id_list))}): {len(pws)} significant pathways (FDR<0.05)")
    for pw in pws[:10]:
        ent = pw.get("entities", {})
        print(f"  {pw.get('stId')} | {pw.get('name')} | {ent.get('found')}/{ent.get('total')} | p={ent.get('pValue'):.2e} | FDR={ent.get('fdr'):.2e}")
    return pws

# 2a. Substrates-only audit (exact 30 substrates from v2 script WITHOUT the 14 kinases!)
v2_substrates_only = [
    "WASF3", "TRPM3", "NOS3", "ADRB2", "CHRM3", "AGTR1", "EDNRA", "S1PR1",
    "ATG13", "SQSTM1", "PER2", "NFE2L2", "CD22", "RABGAP1L", "ARFGEF2", "CSE1L",
    "PDE4B", "PDE4D", "PKM", "FBXL4", "HSP90AA1", "STAT1", "STAT3", "RELA",
    "EIF2S1", "STING1", "TICAM1", "IRF3", "DENND3", "TBC1D5"
]
run_reactome("v2_substrates_only_audit", v2_substrates_only)

# 2b. Unbiased reverse-scan Reactome (using UniProt accessions directly from reverse_afk JSONs!)
rev_files = {
    "GRK5_rev59": DATA / "reverse_afk" / "rev_GRK5_P34947.json",
    "CSNK1D_rev61": DATA / "reverse_afk" / "rev_CSNK1D_P48730.json",
    "ADRBK1_rev58": DATA / "reverse_afk" / "rev_ADRBK1_GRK2_P25098.json",
    "TBK1_rev98": DATA / "reverse_afk" / "rev_TBK1_Q9UHD2.json",
}
summary = {}
for lbl, fpath in rev_files.items():
    d = json.loads(fpath.read_text(encoding="utf-8"))
    uids = sorted({s.get("uniprot_id", "").split("-")[0] for s in d.get("substrates", []) if s.get("uniprot_id")})
    pws = run_reactome(lbl, uids)
    summary[lbl] = {
        "n_unique_proteins": len(uids),
        "n_sig_fdr05": len(pws),
        "top_pathways": [
            {
                "stId": pw.get("stId"),
                "name": pw.get("name"),
                "found": pw.get("entities", {}).get("found"),
                "total": pw.get("entities", {}).get("total"),
                "pValue": pw.get("entities", {}).get("pValue"),
                "fdr": pw.get("entities", {}).get("fdr"),
            }
            for pw in pws[:15]
        ],
    }

(R_DIR / "reactome_v3_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print("\nDONE 03_string_and_reactome_v3.py")
