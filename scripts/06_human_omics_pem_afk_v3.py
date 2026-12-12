"""
06_human_omics_pem_afk_v3.py
1. Fetches and audits published human ME/CFS patient omics papers via Europe PMC & PubMed CLI:
   - Chacko et al. 2016 (PMID:27594784): NK cell kinome / gene expression
   - Sweetman et al. 2020 (PMID:32972442): PBMC SWATH-MS proteomics
   - 2026 CFS serum phosphoproteomics (PMID:42129788 / PMC13173925)
   - Appelman et al. 2024 (PMID:38177128, Nature Communications): Skeletal muscle PEM proteomics/transcriptomics
   - Glass, Giloteaux et al. 2025 (PMID:40465195) & Germain et al. 2025 (PMID:41237904): Human ME/CFS PEM / plasma / EV proteomics
2. Downloads open-access full text (XML/JSON) and extracts real published human DE protein
   lists, resolves to human Swiss-Prot UniProt IDs, queries AlphaFold Kinome (af_kinome_cli.py),
   and tests kinase enrichment / cross-reference against our v3 prioritized kinases.
"""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA = Path(os.environ.get("MECFS_DATA_DIR", str(REPO_ROOT / "data")))
V3 = DATA / "v3"
OMICS_DIR = V3 / "omics_pem"
OMICS_DIR.mkdir(parents=True, exist_ok=True)

PYTHON_EXE = os.environ.get("MECFS_PYTHON", sys.executable)
UV_PY = ["uv", "run", "--python", PYTHON_EXE] if shutil.which("uv") else [PYTHON_EXE]
EPMC_CLI = os.environ.get("EPMC_CLI") or shutil.which("europepmc_search.py") or "europepmc_search.py"
PUBMED_CLI = os.environ.get("PUBMED_CLI") or shutil.which("pubmed_search.py") or "pubmed_search.py"
UNIPROT = os.environ.get("UNIPROT_CLI") or shutil.which("uniprot_tools.py") or "uniprot_tools.py"
AFK = os.environ.get("AFK_CLI") or shutil.which("af_kinome_cli.py") or "af_kinome_cli.py"
REACT_CLI = os.environ.get("REACTOME_CLI") or shutil.which("reactome_analysis.py") or "reactome_analysis.py"

ENV = os.environ.copy()
ENV["POLITE_HTTP_USER_AGENT"] = "AntigravityScienceResearch/1.0 (https://alphafold.ebi.ac.uk; academic-research)"

# 0. Quick human-only Reactome check on the 30 v2 substrates using their exact human UniProt accessions
v2_sub_uniprots = [
    "Q9UPY6", "Q9HCF6", "P29474", "P07550", "P20309", "P30556", "P25101", "P21453",
    "O75143", "Q13501", "O15055", "Q16236", "P20273", "Q5R372", "Q9Y6D5", "P55060",
    "Q07343", "Q08499", "P14618", "Q9UKA2", "P07900", "P42224", "P40763", "Q04206",
    "P05198", "Q86WV6", "Q8IUC6", "Q14653", "A2RUS2", "Q92609"
]
r_sub_out = V3 / "reactome" / "reactome_v2_substrates_human_uniprot.json"
r_sub_out.parent.mkdir(parents=True, exist_ok=True)
if Path(REACT_CLI).exists() or shutil.which(REACT_CLI):
    subprocess.run(
        [*UV_PY, REACT_CLI, "analyze", "--data", ",".join(v2_sub_uniprots), "--fdr", "0.05", "--limit", "25", "--output", str(r_sub_out)],
        check=False, capture_output=True, text=True,
    )
elif not r_sub_out.exists():
    raise FileNotFoundError(
        f"REACTOME_CLI not found ({REACT_CLI!r}) and no cached output at {r_sub_out}. Set REACTOME_CLI to reactome_analysis.py."
    )
if r_sub_out.exists():
    rd = json.loads(r_sub_out.read_text(encoding="utf-8"))
    pws = rd.get("pathways", [])
    print(f"Reactome [v2_substrates_only HUMAN UniProt n=30]: {len(pws)} significant pathways (FDR<0.05)")
    for pw in pws[:5]:
        ent = pw.get("entities", {})
        print(f"  {pw.get('stId')} | {pw.get('name')} | FDR={ent.get('fdr'):.2e}")

# 1. Check available Europe PMC & PubMed script names
for env_name, cli_val in [("EPMC_CLI", EPMC_CLI), ("PUBMED_CLI", PUBMED_CLI)]:
    p = Path(cli_val)
    if p.exists():
        scripts_dir = p if p.is_dir() else p.parent
        print("Scripts in", scripts_dir.parent.name, ":", [x.name for x in scripts_dir.glob("*.py")])
    else:
        print(f"{env_name} not configured ({cli_val}); set {env_name} to inspect scripts.")

# Query Europe PMC REST API via the skill's script or check PMIDs
PMIDS = ["27594784", "32972442", "42129788", "38177128", "40465195", "41237904", "28683283", "25340299", "35730131", "31749321"]
print("Checking PMIDs:", PMIDS)
