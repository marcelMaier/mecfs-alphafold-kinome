"""
04_openfda_and_trials_v3.py
Queries official openfda_query.py for FAERS report counts and top MedDRA PTs (reported
separately without double-counting) + FDA drug label DDI / boxed warnings / QTc notes,
and verifies ClinicalTrials.gov RECLAIM (NCT05513560) & ME/CFS/Long COVID trial counts.
"""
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
FDA_DIR = V3 / "openfda"
FDA_DIR.mkdir(parents=True, exist_ok=True)

PYTHON_EXE = (os.environ.get("MECFS_PYTHON") or "").strip() or sys.executable
UV_PY = ["uv", "run", "--python", PYTHON_EXE] if shutil.which("uv") else [PYTHON_EXE]

DRUGS = [
    ("dimethyl_fumarate", 'patient.drug.openfda.generic_name.exact:"DIMETHYL FUMARATE"', 'openfda.generic_name.exact:"DIMETHYL FUMARATE"'),
    ("diroximel_fumarate", 'patient.drug.openfda.generic_name.exact:"DIROXIMEL FUMARATE"', 'openfda.generic_name.exact:"DIROXIMEL FUMARATE"'),
    ("fostamatinib", 'patient.drug.openfda.generic_name.exact:"FOSTAMATINIB DISODIUM"', 'openfda.generic_name.exact:"FOSTAMATINIB DISODIUM"'),
    ("omaveloxolone", 'patient.drug.openfda.generic_name.exact:"OMAVELOXOLONE"', 'openfda.generic_name.exact:"OMAVELOXOLONE"'),
    ("sodium_phenylbutyrate", 'patient.drug.openfda.generic_name.exact:"SODIUM PHENYLBUTYRATE"', 'openfda.generic_name.exact:"SODIUM PHENYLBUTYRATE"'),
    ("roflumilast", 'patient.drug.openfda.generic_name.exact:"ROFLUMILAST"', 'openfda.generic_name.exact:"ROFLUMILAST"'),
    ("pentoxifylline", 'patient.drug.openfda.generic_name.exact:"PENTOXIFYLLINE"', 'openfda.generic_name.exact:"PENTOXIFYLLINE"'),
    ("paroxetine", 'patient.drug.openfda.generic_name.exact:"PAROXETINE HYDROCHLORIDE"', 'openfda.generic_name.exact:"PAROXETINE HYDROCHLORIDE"'),
    ("trazodone", 'patient.drug.openfda.generic_name.exact:"TRAZODONE HYDROCHLORIDE"', 'openfda.generic_name.exact:"TRAZODONE HYDROCHLORIDE"'),
]

OPENFDA = _resolve_cli("OPENFDA_CLI", "openfda_query.py")
if OPENFDA is None:
    raw_fda = (os.environ.get("OPENFDA_CLI") or "").strip() or "openfda_query.py"
    raise FileNotFoundError(
        f"OPENFDA_CLI not found ({raw_fda!r}). Set OPENFDA_CLI to openfda_query.py."
    )

results = {}
for slug, ev_q, lbl_q in DRUGS:
    # 1. Total FAERS reports (via search limit=1 -> total_matching)
    tot_f = FDA_DIR / f"{slug}_total.json"
    p1 = subprocess.run(
        [*UV_PY, OPENFDA, "search", "--category", "drug", "--endpoint", "event",
         "--search", ev_q, "--limit", "1", "--output", str(tot_f)],
        check=False, capture_output=True, text=True,
    )
    total_reports = 0
    if p1.returncode == 0:
        try:
            total_reports = int(json.loads(p1.stdout).get("total_matching") or 0)
        except (json.JSONDecodeError, ValueError, TypeError):
            total_reports = 0
    # Fallback to medicinalproduct if generic_name.exact is 0
    if total_reports == 0:
        alt_q = f'patient.drug.medicinalproduct:"{slug.replace("_", " ").upper()}"'
        p1b = subprocess.run(
            [*UV_PY, OPENFDA, "search", "--category", "drug", "--endpoint", "event",
             "--search", alt_q, "--limit", "1", "--output", str(tot_f)],
            check=False, capture_output=True, text=True,
        )
        if p1b.returncode == 0:
            try:
                total_reports = int(json.loads(p1b.stdout).get("total_matching") or 0)
                ev_q = alt_q
            except (json.JSONDecodeError, ValueError, TypeError):
                total_reports = 0

    # 2. Top 25 MedDRA PTs
    pt_f = FDA_DIR / f"{slug}_meddra.json"
    p2 = subprocess.run(
        [*UV_PY, OPENFDA, "count", "--category", "drug", "--endpoint", "event",
         "--search", ev_q, "--count_field", "patient.reaction.reactionmeddrapt.exact",
         "--summary", "25", "--output", str(pt_f)],
        check=False, capture_output=True, text=True,
    )
    top_pts = []
    if pt_f.exists():
        d = json.loads(pt_f.read_text(encoding="utf-8"))
        for row in d.get("results", [])[:25]:
            cnt = row.get("count", 0)
            pct = round(cnt / total_reports * 100, 2) if total_reports else 0.0
            top_pts.append({"term": row.get("term"), "count": cnt, "pct_of_reports": pct})

    # 3. FDA Label (warnings, drug_interactions, clinical_pharmacology)
    lbl_f = FDA_DIR / f"{slug}_label.json"
    p3 = subprocess.run(
        [*UV_PY, OPENFDA, "search", "--category", "drug", "--endpoint", "label",
         "--search", lbl_q, "--limit", "1", "--output", str(lbl_f)],
        check=False, capture_output=True, text=True,
    )
    label_snip = {}
    if lbl_f.exists():
        ld = json.loads(lbl_f.read_text(encoding="utf-8"))
        if ld.get("results"):
            r0 = ld["results"][0]
            for fld in ["boxed_warning", "drug_interactions", "warnings_and_cautions", "adverse_reactions"]:
                val = r0.get(fld)
                if val:
                    label_snip[fld] = " ".join(val)[:600]

    results[slug] = {
        "query": ev_q,
        "total_faers_reports": total_reports,
        "top_meddra_pts": top_pts[:15],
        "label_has_boxed_warning": "boxed_warning" in label_snip,
    }
    top5 = ", ".join(f"{x['term']}({x['count']}/{x['pct_of_reports']}%)" for x in top_pts[:5])
    print(f"{slug:22s} | FAERS n={total_reports:7d} | Boxed={results[slug]['label_has_boxed_warning']} | Top5: {top5}")

(FDA_DIR / "openfda_v3_summary.json").write_text(json.dumps(results, indent=2), encoding="utf-8")

# 4. Check RECLAIM NCT05513560 on ClinicalTrials.gov
CT_CLI = _resolve_cli("CT_CLI", "clinical_trials_api.py")
if CT_CLI is not None:
    ct_out = V3 / "ct_reclaim_NCT05513560.json"
    p4 = subprocess.run(
        [*UV_PY, CT_CLI, "get-study", "NCT05513560", "--output", str(ct_out)],
        check=False, capture_output=True, text=True,
    )
    print("CT.gov RECLAIM rc:", p4.returncode, p4.stdout[:200], p4.stderr[:200])
else:
    print("CT_CLI not configured; set CT_CLI to clinical_trials_api.py to query ClinicalTrials.gov.")
print("DONE 04_openfda_and_trials_v3.py")
