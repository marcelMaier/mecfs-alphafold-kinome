"""
05_site_plddt_and_uniprot_v3.py
Retrieves exact AlphaFold DB v6 per-residue pLDDT coordinates (from mmCIF B-factor column)
and UniProt PTM/region/domain annotations via official skill CLI wrappers for all prioritized
ME/CFS phosphosites, verifies AFK exact scores, and generates:
  results/MECFS_v3_Site_Directionality_pLDDT_Table.csv
"""
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA = Path(os.environ.get("MECFS_DATA_DIR", str(REPO_ROOT / "data")))
V3 = DATA / "v3"
RESULTS_DIR = Path(os.environ.get("MECFS_RESULTS_DIR", str(REPO_ROOT / "results")))
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

PYTHON_EXE = os.environ.get("MECFS_PYTHON", sys.executable)
UV_PY = ["uv", "run", "--python", PYTHON_EXE] if shutil.which("uv") else [PYTHON_EXE]
AFDB_FETCH = os.environ.get("AFDB_FETCH_CLI") or shutil.which("fetch_structure.py") or "fetch_structure.py"
UNIPROT = os.environ.get("UNIPROT_CLI") or shutil.which("uniprot_tools.py") or "uniprot_tools.py"
AFK = os.environ.get("AFK_CLI") or shutil.which("af_kinome_cli.py") or "af_kinome_cli.py"

AFDB_DIR = V3 / "afdb"
UP_DIR = V3 / "uniprot"
AFDB_DIR.mkdir(parents=True, exist_ok=True)
UP_DIR.mkdir(parents=True, exist_ok=True)


def _require_cli(cli_path: str, env_var: str, script_name: str) -> str:
    if not (Path(cli_path).exists() or shutil.which(cli_path)):
        raise FileNotFoundError(
            f"{env_var} not found ({cli_path!r}). Set {env_var} to {script_name}."
        )
    return cli_path

ENV = os.environ.copy()
ENV["POLITE_HTTP_USER_AGENT"] = "AntigravityScienceResearch/1.0 (https://alphafold.ebi.ac.uk; academic-research)"

# Prioritized ME/CFS phosphosites (gene, uniprot, site_pos, res, pillar, functional_directionality, validation_status, key_pmids)
SITES = [
    ("WASF3", "Q9UPY6", 230, "S", "2_Mito_ERStress", "Hypothesized stabilizing/regulatory site in disordered proline-rich loop (unknown direction -> Assay B)", "Novel AFK prediction", "PMID:37579159;42945241"),
    ("WASF3", "Q9UPY6", 233, "S", "2_Mito_ERStress", "Hypothesized CK1d/GRK5 cluster adjacent to S230 in disordered IDR (unknown direction -> Assay B)", "Novel AFK prediction", "PMID:37579159"),
    ("WASF3", "Q9UPY6", 438, "S", "2_Mito_ERStress", "2 aa N-terminal to WH2 actin/complex-IV-axis motif (unknown direction -> Assay B)", "Novel AFK prediction", "PMID:37579159"),
    ("WASF3", "Q9UPY6", 221, "S", "2_Mito_ERStress", "CAMK2A/PAK1 site in central IDR (unknown direction -> Assay B)", "Novel AFK prediction", "PMID:37579159"),
    ("TRPM3", "Q9HCF6", 1620, "S", "4_IonChannel_Muscle", "BIDIRECTIONAL HYPOTHESIS: Cytoplasmic C-terminal tail; CK2 inhibition could either rescue or impair Ca2+ flux -> Assay C mandatory (Chacko et al. 2016 NK CSNK2A1 DOWN)", "Novel AFK prediction", "PMID:27594784;30134818;31014226"),
    ("SLC16A3", "O15427", 463, "T", "4_IonChannel_Muscle", "Inside C-terminal basolateral sorting signal (aa 441-465); regulates MCT4 lactate exporter trafficking", "Novel AFK prediction (T463) / adjacent curated S464", "PMID:18669648;20068231"),
    ("SLC16A3", "O15427", 464, "S", "4_IonChannel_Muscle", "Inside C-terminal basolateral sorting signal (aa 441-465); curated Phosphoserine regulating MCT4 trafficking", "Curated UniProt Phosphoserine + AFK LATS1/ADRBK1", "PMID:18669648;20068231"),
    ("NFE2L2", "Q16236", 344, "S", "7_Immune_Neuro", "DSGIS phosphodegron: phosphorylation promotes beta-TrCP/CUL1 degradation of NRF2 (inhibition rescues NRF2; GSK3B validated, CSNK1A1/D novel AFK #1-#3)", "Published GSK3B site; novel AFK CK1a/d #1-#3", "PMID:21245377;22964642"),
    ("NFE2L2", "Q16236", 347, "S", "7_Immune_Neuro", "DSGIS phosphodegron: phosphorylation promotes beta-TrCP degradation of NRF2 (inhibition rescues NRF2; GSK3B validated, CSNK1D/E novel AFK #1-#2)", "Published GSK3B site; novel AFK CK1d/e #1-#2", "PMID:21245377;22964642"),
    ("NFE2L2", "Q16236", 374, "S", "7_Immune_Neuro", "Neh6/C-terminal acidic motif; CK2 phosphorylation modulates NRF2 activity/stability", "Curated/MS site + AFK CK2 #1", "PMID:22964642"),
    ("SQSTM1", "Q13501", 342, "S", "3_Autophagy", "Near LIR motif (aa 335-341); CK1d/a predicted site modulating LC3/autophagy cargo recognition", "Novel AFK prediction", "PMID:29496741"),
    ("SQSTM1", "Q13501", 403, "S", "3_Autophagy", "UBA domain: CK2/TBK1 phosphorylation ENHANCES ubiquitin binding & autophagic clearance of STING1 (CAUTION: inhibiting CK2/TBK1 may impair STING clearance!)", "Validated CK2/TBK1 protective site", "PMID:29496741"),
    ("NOS3", "P29474", 495, "T", "5_Vascular_GPCR", "INHIBITORY site in CaM-binding domain: phosphorylation by PKCalpha/beta or AMPK inhibits eNOS NO synthesis -> PKCbeta inhibition (Ruboxistaurin) expected to RESCUE NO (Assay A)", "Validated inhibitory site (PKC/AMPK)", "PMID:11292821;11397791;16126727;35074481"),
    ("NOS3", "P29474", 1177, "S", "5_Vascular_GPCR", "ACTIVATING site: phosphorylation by AKT1/SGK1/AMPK increases eNOS NO output (preserve/increase)", "Validated activating site (AKT1/AMPK)", "PMID:10376602;16126727;35074481"),
    ("ADRB2", "P07550", 355, "S", "5_Vascular_GPCR", "C-terminal GRK5/GRK2 desensitization barcode -> beta-arrestin recruitment & beta2-AR internalization (GRK inhibition prevents desensitization; note GPCR trade-off)", "Validated GRK2/GRK5 desensitization site", "PMID:25340299;32247028"),
    ("ADRB2", "P07550", 356, "S", "5_Vascular_GPCR", "C-terminal GRK2/GRK5 desensitization barcode -> beta-arrestin recruitment & internalization", "Validated GRK2/GRK5 desensitization site", "PMID:25340299;32247028"),
    ("BDKRB2", "P30411", 372, "T", "5_Vascular_GPCR", "AFK #1 proteome-wide GRK5/GRK2 substrate; C-terminal desensitization site on Bradykinin B2R (upstream of eNOS impaired by ME/CFS plasma)", "Validated GRK desensitization cluster + AFK #1", "PMID:35074481"),
    ("AGTR1", "P30556", 342, "S", "5_Vascular_GPCR", "OPPOSING TRADE-OFF WARNING: GRK5/GRK2 desensitizes vasoconstrictive AT1R -> pan-GRK inhibition could ENHANCE AT1R vasoconstriction/hypertension!", "Validated GRK desensitization site (vasoconstrictor)", "PMID:32247028"),
    ("EDNRA", "P25101", 396, "T", "5_Vascular_GPCR", "OPPOSING TRADE-OFF WARNING: GRK desensitizes vasoconstrictive Endothelin-A receptor -> pan-GRK inhibition could amplify ET-1 vasoconstriction!", "AFK GRK cluster (vasoconstrictor trade-off)", "PMID:32247028"),
    ("CHRM3", "P20309", 291, "S", "5_Vascular_GPCR", "IC3 loop GRK2/GRK5 phosphorylation site modulating M3-mAChR desensitization & endothelial/autonomic tone", "Validated GRK2 site", "PMID:32247028"),
    ("S1PR1", "P21453", 355, "S", "5_Vascular_GPCR", "C-terminal GRK2/GRK5 site driving S1PR1 internalization & lymphocyte/endothelial barrier egress", "Validated GRK2 site", "PMID:25340299"),
    ("PER2", "O15055", 675, "T", "8_Circadian_Hypoxia", "Canonical CK1d/e (CSNK1D/E) FASP circadian switch region; controls PER2 stability & circadian period length", "Validated CK1d/e circadian site", "PMID:31749321;35730131"),
    ("STOML2", "Q9UJZ1", 332, "S", "2_Mito_ERStress", "Mitochondrial respiratory supercomplex scaffold; top-150 (#106) proteome-wide CSNK1D reverse-scan hit (novel AFK hypothesis -> Assay D)", "Novel AFK reverse-scan prediction", "PMID:37579159"),
    ("ATG13", "O75143", 351, "T", "3_Autophagy", "Disordered autophagy regulatory region; CSNK1A1/D predicted site (modulating ULK1-ATG13 initiation complex -> Assay B)", "Novel AFK prediction", "PMID:32972442"),
    ("ATG13", "O75143", 389, "S", "3_Autophagy", "IKBKE/TBK1 predicted site in disordered region (autophagy-innate immunity crosstalk -> Assay B)", "Novel AFK prediction", "PMID:29496741"),
    ("STING1", "Q86WV6", 366, "S", "6_Antiviral_ISR", "Canonical TBK1 activating phosphorylation site licensing IRF3 recruitment & Type-I IFN induction (TBK1 inhibition blocks chronic IFN)", "Validated canonical TBK1 site (STRING 0.999)", "PMID:25636800"),
    ("TICAM1", "Q8IUC6", 210, "S", "6_Antiviral_ISR", "Canonical TLR3-TRIF pLxIS/innate-signaling interface; TBK1/IKKe phosphorylation recruits IRF3", "Validated canonical TBK1/IKKe axis (STRING 0.982)", "PMID:25636800"),
    ("TICAM1", "Q8IUC6", 219, "S", "6_Antiviral_ISR", "AFK #1 TBK1 / #2 IKBKE high-confidence site in disordered TLR3-TRIF signaling loop", "Novel AFK high-confidence site on validated axis", "PMID:42015188"),
    ("EIF2S1", "P05198", 52, "S", "6_Antiviral_ISR", "Canonical ISR phosphorylation site (UniProt S52 = lit S51) by EIF2AK3 (PERK) / EIF2AK1-4 -> arrests global translation & induces ATF4/WASF3", "Validated canonical PERK/ISR site", "PMID:37579159;27594784"),
    ("CD22", "P20273", 780, "S", "1_DecodeME", "Cytoplasmic ITIM-proximal tail (DecodeME/B-cell inhibitory co-receptor); CSNK1D #1 predicted site -> Assay D", "Novel AFK prediction", "PMID:42015188"),
    ("PDE4D", "Q08499", 746, "S", "1_DecodeME", "C-terminal disordered tail of DecodeME PDE4D; CSNK2A1/2 #1-#2 predicted site", "Novel AFK prediction", "PMID:42015188"),
    ("PDE4D", "Q08499", 752, "S", "1_DecodeME", "C-terminal disordered tail of DecodeME PDE4D; CSNK1A1/D #1-#2 predicted site", "Novel AFK prediction", "PMID:42015188"),
    ("DENND3", "A2RUS2", 472, "S", "3_Autophagy", "2026 CFS serum phosphoproteomics hit (PMID:42129788); AFK #1 PRKAA1 (AMPK) / ULK1 autophagy axis", "Observed 2026 CFS serum phosphosite + AFK AMPK", "PMID:42129788"),
    ("PPARGC1A", "Q9UBK2", 266, "S", "2_Mito_ERStress", "Canonical p38 MAPK (MAPK14) activating/stabilizing site on PGC-1alpha (UniProt S266 = mouse S265; CAUTION: p38 inhibition may reduce PGC-1a activity if not careful)", "Validated MAPK14 site", "PMID:11741533"),
]

# Helper to extract per-residue pLDDT from AFDB mmCIF file (CA atoms)
def extract_plddt_from_cif(cif_path, target_pos):
    if not cif_path or not cif_path.is_file():
        return None
    # Parse _atom_site loop headers dynamically
    headers = []
    in_loop = False
    atom_col = seq_col = b_col = group_col = None
    with open(cif_path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.strip()
            if s == "loop_":
                headers = []
                in_loop = True
                continue
            if in_loop and s.startswith("_atom_site."):
                headers.append(s)
                continue
            if in_loop and headers and not s.startswith("_"):
                if atom_col is None:
                    try:
                        group_col = headers.index("_atom_site.group_PDB")
                        atom_col = headers.index("_atom_site.label_atom_id")
                        seq_col = headers.index("_atom_site.label_seq_id")
                        b_col = headers.index("_atom_site.B_iso_or_equiv")
                    except ValueError:
                        return None
                if not s or s.startswith("#"):
                    if atom_col is not None:
                        break
                    continue
                parts = s.split()
                if len(parts) <= max(group_col, atom_col, seq_col, b_col):
                    continue
                if parts[group_col] == "ATOM" and parts[atom_col] == "CA":
                    try:
                        if int(parts[seq_col]) == target_pos:
                            return round(float(parts[b_col]), 2)
                    except ValueError:
                        pass
    return None

# Unique proteins to fetch from AFDB v6 and UniProt
uniq_prots = sorted({(g, u) for g, u, *_ in SITES})
print(f"Fetching AFDB v6 structures & UniProt JSON for {len(uniq_prots)} unique proteins...")

afdb_cif_map = {}
afdb_meta_map = {}
up_json_map = {}

for g, u in uniq_prots:
    # 1. AFDB v6 structure
    existing_cifs = list(AFDB_DIR.glob(f"AF-{u}-F1-model_*.cif"))
    if not existing_cifs:
        _require_cli(AFDB_FETCH, "AFDB_FETCH_CLI", "fetch_structure.py")
        p = subprocess.run([*UV_PY, AFDB_FETCH, "-o", str(AFDB_DIR), u], check=False, capture_output=True, text=True, env=ENV)
        existing_cifs = list(AFDB_DIR.glob(f"AF-{u}-F1-model_*.cif"))
    if existing_cifs:
        afdb_cif_map[u] = existing_cifs[0]
    meta_f = AFDB_DIR / f"AF-{u}-F1-metadata.json"
    if meta_f.exists():
        afdb_meta_map[u] = json.loads(meta_f.read_text(encoding="utf-8"))

    # 2. UniProt JSON (check existing data/uniprot_details first, else fetch)
    existing_up = DATA / "uniprot_details" / f"{g}_{u}.json"
    up_f = UP_DIR / f"{g}_{u}.json"
    if existing_up.exists():
        up_json_map[u] = json.loads(existing_up.read_text(encoding="utf-8"))
    elif up_f.exists():
        up_json_map[u] = json.loads(up_f.read_text(encoding="utf-8"))
    else:
        _require_cli(UNIPROT, "UNIPROT_CLI", "uniprot_tools.py")
        p = subprocess.run([*UV_PY, UNIPROT, "get", u, "--format", "json", "-o", str(up_f)], check=False, capture_output=True, text=True)
        if up_f.exists():
            up_json_map[u] = json.loads(up_f.read_text(encoding="utf-8"))

# Also load AFK data for proteins (local data/afk or query site for BDKRB2/STOML2)
afk_cache = {}
for f in (DATA / "afk").glob("*.json"):
    g, u = f.stem.split("_", 1)
    afk_cache[u] = json.loads(f.read_text(encoding="utf-8"))

def get_afk_site_info(gene, acc, pos):
    if acc in afk_cache:
        for s in afk_cache[acc].get("sites", []):
            if s.get("pos_1idx") == pos:
                tks = s.get("top_kinases", [])
                top3 = "; ".join(f"{k['kinase_gene']}(P={k['prob']:.2f},r{k['rank_1idx']})" for k in tks[:3])
                return s.get("etd10"), s.get("confidence_tier"), tks[0]["kinase_gene"] if tks else "", tks[0]["prob"] if tks else 0.0, top3
    # Query AFK site directly for reverse-scan proteins (BDKRB2, STOML2) or missed sites
    out_s = V3 / f"afk_site_{gene}_{acc}_{pos}.json"
    if not out_s.exists():
        _require_cli(AFK, "AFK_CLI", "af_kinome_cli.py")
        subprocess.run([*UV_PY, AFK, "site", "--uniprot", acc, "--site", str(pos), "--top-k", "5", "-o", str(out_s)],
                       check=False, capture_output=True, text=True, env=ENV)
    if out_s.exists():
        try:
            s = json.loads(out_s.read_text(encoding="utf-8"))
            if s.get("sites"):
                s = s["sites"][0]
            tks = s.get("top_kinases", [])
            top3 = "; ".join(f"{k['kinase_gene']}(P={k['prob']:.2f},r{k['rank_1idx']})" for k in tks[:3])
            return s.get("etd10"), s.get("confidence_tier"), tks[0]["kinase_gene"] if tks else "", tks[0]["prob"] if tks else 0.0, top3
        except (json.JSONDecodeError, OSError, KeyError, TypeError):
            return None, "not_in_afk", "", 0.0, ""
    return None, "not_in_afk", "", 0.0, ""

def get_uniprot_site_notes(acc, pos):
    ud = up_json_map.get(acc, {})
    ptm_notes = []
    region_notes = []
    for ft in ud.get("features", []):
        ftype = ft.get("type", "")
        loc = ft.get("location", {})
        st = loc.get("start", {}).get("value")
        en = loc.get("end", {}).get("value")
        if st is None or en is None:
            continue
        if st <= pos <= en:
            desc = ft.get("description", "")
            if ftype == "Modified residue":
                pmids = [ev.get("id") for ev in ft.get("evidences", []) if ev.get("source") == "PubMed"]
                ptm_notes.append(f"{desc}" + (f" (PMID:{','.join(pmids[:3])})" if pmids else ""))
            elif ftype in ("Region", "Domain", "Motif", "Topological domain", "Transmembrane", "Compositional bias"):
                region_notes.append(f"{ftype}:{desc} ({st}-{en})")
    return "; ".join(ptm_notes) if ptm_notes else "None curated at exact pos", "; ".join(region_notes[:3]) if region_notes else "Unannotated loop/region"

rows = []
for gene, acc, pos, res, pillar, direction, val_status, pmids in SITES:
    etd, tier, top1_k, top1_p, top3 = get_afk_site_info(gene, acc, pos)
    plddt = extract_plddt_from_cif(afdb_cif_map.get(acc), pos)
    g_plddt = afdb_meta_map.get(acc, {}).get("globalMetricValue")
    afdb_ver = afdb_meta_map.get(acc, {}).get("latestVersion")
    ptm_note, reg_note = get_uniprot_site_notes(acc, pos)
    rows.append({
        "Gene": gene,
        "UniProt": acc,
        "Site_1idx": f"{res}{pos}",
        "Pillar": pillar,
        "AFK_Top1_Kinase": top1_k,
        "AFK_Top1_Prob": top1_p,
        "AFK_ETD10": etd,
        "AFK_Confidence_Tier": tier,
        "AFK_Top3_Kinases": top3,
        "AFDB_Version": f"v{afdb_ver}" if afdb_ver else "N/A",
        "Residue_pLDDT": plddt if plddt is not None else "N/A",
        "Protein_Global_pLDDT": round(g_plddt, 2) if g_plddt is not None else "N/A",
        "Structural_Context": "Disordered/Accessible Loop (pLDDT<70)" if (isinstance(plddt, (int, float)) and plddt < 70) else ("Ordered/Folded (pLDDT>=70)" if isinstance(plddt, (int, float)) else "N/A"),
        "UniProt_PTM_Annotation": ptm_note,
        "UniProt_Domain_Topology": reg_note,
        "Validation_Status": val_status,
        "Functional_Directionality_and_Tradeoff": direction,
        "Key_PMIDs": pmids,
    })

out_csv = RESULTS_DIR / "MECFS_v3_Site_Directionality_pLDDT_Table.csv"
with open(out_csv, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

print(f"\nSaved {len(rows)} prioritized sites to {out_csv}")
for r in rows:
    print(f"  {r['Gene']:9s} {r['Site_1idx']:5s} | AFK={r['AFK_Top1_Kinase']:8s}({r['AFK_Top1_Prob']}) ETD={r['AFK_ETD10']} [{r['AFK_Confidence_Tier']:9s}] | pLDDT={r['Residue_pLDDT']!s:6s} ({r['AFDB_Version']}) | PTM={r['UniProt_PTM_Annotation'][:45]}")
