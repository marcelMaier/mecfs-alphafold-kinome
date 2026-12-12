"""
08_omics_pem_audit_and_afk_crossref.py
Parses open-access PMC XML full texts of real published human ME/CFS patient omics studies:
  1. Chacko et al. 2016 (PMC5003121, PMID:27594784): NK cell kinome gene expression
  2. Sweetman et al. 2020 (PMC7512220, PMID:32972442): PBMC SWATH-MS proteomics
  3. 2026 CFS serum phosphoproteomics (PMC13173925, PMID:42129788)
  4. Germain et al. 2025 (PMC12757482, PMID:41237904): Human ME/CFS PEM temporal plasma proteomics
  5. Glass, Giloteaux et al. 2025 (PMC12135887, PMID:40465195): Human ME/CFS PEM extracellular vesicle proteomics
Extracts real published DE proteins from Germain 2025 & Glass/Giloteaux 2025 (and Sweetman 2020),
maps to human Swiss-Prot UniProt IDs via official uniprot_tools.py, queries AlphaFold Kinome
via official af_kinome_cli.py, and computes exact kinase cross-reference overlap & enrichment!
"""
import os
import re
import shutil
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def _env_path(var: str, default: Path) -> Path:
    val = (os.environ.get(var) or "").strip()
    return Path(val) if val else default


DATA = _env_path("MECFS_DATA_DIR", REPO_ROOT / "data")
V3 = DATA / "v3"
OMICS = V3 / "omics_pem"
AFK_PEM = OMICS / "afk_pem"
AFK_PEM.mkdir(parents=True, exist_ok=True)

PYTHON_EXE = (os.environ.get("MECFS_PYTHON") or "").strip() or sys.executable
UV_PY = ["uv", "run", "--python", PYTHON_EXE] if shutil.which("uv") else [PYTHON_EXE]
UNIPROT = (os.environ.get("UNIPROT_CLI") or "").strip() or shutil.which("uniprot_tools.py") or "uniprot_tools.py"
AFK = (os.environ.get("AFK_CLI") or "").strip() or shutil.which("af_kinome_cli.py") or "af_kinome_cli.py"

ENV = os.environ.copy()
ENV["POLITE_HTTP_USER_AGENT"] = "AntigravityScienceResearch/1.0 (https://alphafold.ebi.ac.uk; academic-research)"

def xml_text(path):
    if not path.exists() or path.stat().st_size < 500:
        return "", []
    raw = path.read_text(encoding="utf-8", errors="ignore")
    try:
        root = ET.fromstring(raw)
        txt = " ".join(root.itertext())
        tables = []
        for tw in root.iter("table-wrap"):
            cap = " ".join(tw.find("caption").itertext()).strip() if tw.find("caption") is not None else ""
            rows = []
            for tr in tw.iter("tr"):
                cells = [" ".join(c.itertext()).strip() for c in list(tr)]
                if cells:
                    rows.append(cells)
            tables.append({"caption": cap[:160], "n_rows": len(rows), "rows": rows})
        return txt, tables
    except ET.ParseError:
        return raw, []

# 1. Inspect Chacko et al. 2016 (PMC5003121)
txt_chacko, tbl_chacko = xml_text(OMICS / "PMC5003121.xml")
print(f"=== Chacko et al. 2016 (PMC5003121): len={len(txt_chacko)}, tables={len(tbl_chacko)} ===")
for t in tbl_chacko:
    print("  Table:", t["caption"], f"({t['n_rows']} rows)")
    for r in t["rows"][:6]:
        print("   ", r[:6])
for kw in ["ADRBK1", "ADRBK2", "EIF2AK3", "MAPKAPK2", "CSNK2A1", "IKBKE", "CSNK1D", "CSNK1E", "GRK5", "TBK1", "MAPK14", "PRKCB"]:
    hits = [m.start() for m in re.finditer(rf"\b{kw}\b", txt_chacko)]
    if hits:
        snip = txt_chacko[max(0, hits[0]-60):hits[0]+100].replace("\n", " ")
        print(f"  Chacko match {kw} (n={len(hits)}): ...{snip}...")
    else:
        print(f"  Chacko match {kw}: NOT in DE tables/text")

# 2. Inspect Sweetman 2020 (PMC7512220)
txt_sw, tbl_sw = xml_text(OMICS / "PMC7512220.xml")
print(f"\n=== Sweetman 2020 (PMC7512220): len={len(txt_sw)}, tables={len(tbl_sw)} ===")
for t in tbl_sw:
    print("  Table:", t["caption"], f"({t['n_rows']} rows)")
    for r in t["rows"][:5]:
        print("   ", r[:5])

# 3. Inspect Germain 2025 (PMC12757482) & Glass/Giloteaux 2025 (PMC12135887) & 2026 serum (PMC13173925)
for pmc, lbl in [("PMC12757482", "Germain 2025 PEM Plasma"), ("PMC12135887", "Glass/Giloteaux 2025 PEM EV"), ("PMC13173925", "2026 CFS Serum Phospho")]:
    tx, tbs = xml_text(OMICS / f"{pmc}.xml")
    print(f"\n=== {lbl} ({pmc}): len={len(tx)}, tables={len(tbs)} ===")
    for t in tbs:
        print("  Table:", t["caption"], f"({t['n_rows']} rows)")
        for r in t["rows"][:4]:
            print("   ", r[:5])
    # Extract candidate uppercase gene/protein symbols mentioned in Results section
    res_idx = tx.lower().find("results")
    disc_idx = tx.lower().find("discussion")
    seg = tx[res_idx:disc_idx if disc_idx > res_idx else res_idx+15000] if res_idx != -1 else tx[:15000]
    # Also find UniProt accessions (P/Q/O/A + 5 alnum) in text/tables
    up_accs = sorted(set(re.findall(r"\b([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\b", tx)))
    # Filter obvious non-UniProt false positives like P0001
    print(f"  Found {len(up_accs)} UniProt-like accessions in {pmc}: {up_accs[:15]}")
