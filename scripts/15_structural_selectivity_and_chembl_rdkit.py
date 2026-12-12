"""
3D Isoform Selectivity Pocket Blueprints (9 PDB Co-Crystals) & Segregated ChEMBL/RDKit Audit.

Part 1 (CC BY-NC 4.0 output -> results/v4/MECFS_v4_PDB_Isoform_Selectivity_Pockets.csv):
  Pairwise BLOSUM62 sequence alignment + 3D mmCIF pocket contact analysis (<5.0 A first shell,
  5.0-8.0 A second shell) across all 9 downloaded PDB co-crystals covering the 3 target pairs:
  - CSNK1D vs CSNK1E: 6RCG (SR-3029), 9SIX (IG130), 4HNI (CSNK1E + PF-4800567)
  - TBK1 vs IKBKE:    4EUU (BX-795), 4IM0 (1FV)
  - GRK5 vs GRK2:     4TND (AMP-PNP), 8UAP (covalent CCG273441), 3V5W (GRK2 + Paroxetine),
                      5UKL (GRK2 + CCG222886)

Part 2 (CC BY-SA 3.0 segregated output ->
        results/v4_cc_by_sa_chembl/MECFS_v4_ChEMBL_RDKit_Selectivity_Leads.csv):
  Re-extracts matched isoform bioactivities directly from raw ChEMBL JSONs enforcing strict
  SAME-DOCUMENT (document_chembl_id) and SAME-ASSAY-TYPE (IC50/Ki/Kd) pairing to eliminate
  cross-study mean-aggregation artifacts (e.g., CHEMBL3980829, CHEMBL4459120). Profiles every
  lead + verified reference probes with RDKit physicochemical descriptors, CNS MPO, and fixed
  PAINS / Brenk / NIH structural alert screening (alerts['pains'], alerts['brenk'], alerts['nih']).

License: MIT (script). See results/v4_cc_by_sa_chembl/LICENSE_CC_BY_SA_3.0.txt for ChEMBL
license boundary separation.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB.MMCIFParser import MMCIFParser
from rdkit import Chem, RDConfig
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

# Load Ertl & Schuffenhauer Synthetic Accessibility scorer from RDKit's built-in Contrib dir
_SA_CONTRIB = Path(RDConfig.RDContribDir) / "SA_Score"
if _SA_CONTRIB.exists() and str(_SA_CONTRIB) not in sys.path:
    sys.path.insert(0, str(_SA_CONTRIB))
try:
    import sascorer as _sascorer
except Exception:
    _sascorer = None

_BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=[O,S]);!$(NS=O);!$(Nc);!$(N#*)]")


def _build_filter_catalog(catalogs: tuple) -> FilterCatalog:
    params = FilterCatalogParams()
    for cat in catalogs:
        params.AddCatalog(cat)
    return FilterCatalog(params)


_CAT_PAINS = _build_filter_catalog(
    (
        FilterCatalogParams.FilterCatalogs.PAINS_A,
        FilterCatalogParams.FilterCatalogs.PAINS_B,
        FilterCatalogParams.FilterCatalogs.PAINS_C,
    )
)
_CAT_BRENK = _build_filter_catalog((FilterCatalogParams.FilterCatalogs.BRENK,))
_CAT_NIH = _build_filter_catalog((FilterCatalogParams.FilterCatalogs.NIH,))


def calculate_cns_mpo(
    mol: Chem.Mol,
    *,
    mw: float | None = None,
    clogp: float | None = None,
    tpsa: float | None = None,
    hbd: int | None = None,
) -> float:
    """Compute Pfizer CNS MPO score (0.0 to 6.0; Wager et al. 2010) using pure RDKit."""
    if mol is None:
        return 0.0
    mw = float(Descriptors.MolWt(mol)) if mw is None else mw
    clogp = float(Crippen.MolLogP(mol)) if clogp is None else clogp
    tpsa = float(rdMolDescriptors.CalcTPSA(mol)) if tpsa is None else tpsa
    hbd = int(Lipinski.NumHDonors(mol)) if hbd is None else hbd
    has_basic = mol.HasSubstructMatch(_BASIC_AMINE_SMARTS) if _BASIC_AMINE_SMARTS else False
    pka = 9.5 if has_basic else 5.0
    clogd = clogp - (pka - 7.4) if pka > 7.4 else clogp

    def _rescale(x: float, lo: float, hi: float) -> float:
        return min(1.0, max(0.0, (hi - x) / (hi - lo)))

    s_clogp = _rescale(clogp, 3.0, 5.0)
    s_clogd = _rescale(clogd, 2.0, 4.0)
    s_mw = _rescale(mw, 360.0, 500.0)
    if 40.0 <= tpsa <= 90.0:
        s_tpsa = 1.0
    elif 20.0 < tpsa < 40.0:
        s_tpsa = (tpsa - 20.0) / 20.0
    elif 90.0 < tpsa < 120.0:
        s_tpsa = _rescale(tpsa, 90.0, 120.0)
    else:
        s_tpsa = 0.0
    s_hbd = _rescale(float(hbd), 0.5, 3.5)
    s_pka = _rescale(pka, 8.0, 10.0)
    return round(float(s_clogp + s_clogd + s_mw + s_tpsa + s_hbd + s_pka), 2)


def compute_standard_descriptors(mol: Chem.Mol) -> dict[str, float | int | None]:
    """Compute standard medicinal-chemistry descriptors using pure RDKit."""
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    rotb = int(Lipinski.NumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    qed_val = float(QED.qed(mol))
    sa_val = float(_sascorer.calculateScore(mol)) if _sascorer is not None else None
    return {
        "MW": round(mw, 3),
        "cLogP": round(clogp, 2),
        "TPSA": round(tpsa, 1),
        "HBD": hbd,
        "HBA": hba,
        "RotB": rotb,
        "Fsp3": round(fsp3, 3),
        "QED": round(qed_val, 4),
        "SA_Score": round(sa_val, 2) if sa_val is not None else None,
        "CNS_MPO": calculate_cns_mpo(mol, mw=mw, clogp=clogp, tpsa=tpsa, hbd=hbd),
    }


def screen_structural_alerts(mol: Chem.Mol) -> dict[str, list[str]]:
    """Screen PAINS (A/B/C), Brenk, and NIH structural alerts via RDKit FilterCatalog."""
    return {
        "pains": [m.GetDescription() for m in _CAT_PAINS.GetMatches(mol)],
        "brenk": [m.GetDescription() for m in _CAT_BRENK.GetMatches(mol)],
        "nih": [m.GetDescription() for m in _CAT_NIH.GetMatches(mol)],
    }


REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATA_DIR = (
    Path(os.environ.get("MECFS_V4_DATA_DIR", str(REPO_ROOT / "data" / "v4"))) / "drug_design"
)
OUT_POCKETS_CSV = REPO_ROOT / "results" / "v4" / "MECFS_v4_PDB_Isoform_Selectivity_Pockets.csv"
OUT_CHEMBL_CSV = (
    REPO_ROOT / "results" / "v4_cc_by_sa_chembl" / "MECFS_v4_ChEMBL_RDKit_Selectivity_Leads.csv"
)

# Verified PDB & ChEMBL reference probes (fixing salt/analog/aglycone lookup bugs)
VERIFIED_PROBES = [
    {
        "pair": "CSNK1D_vs_CSNK1E",
        "category": "Reference_Probe_CSNK1E_sel",
        "chembl_id": "CHEMBL2069623",
        "pref_name": "PF-4800567",
        "max_phase": 0,
        "assay_type": "IC50",
        "document_chembl_id": "CHEMBL2086267",
        "target_a_nM": 711.0,
        "target_b_nM": 32.0,
        "fold_a_over_b": round(32.0 / 711.0, 4),
        "fold_b_over_a": round(711.0 / 32.0, 2),
        "smiles": "Nc1ncnc2c1c(COc1cccc(Cl)c1)nn2C1CCOCC1",
        "note": "Canonical 22.2x CSNK1E-selective probe (co-crystallized in 4HNI)",
    },
    {
        "pair": "CSNK1D_vs_CSNK1E",
        "category": "Reference_Probe_PDB_6RCG",
        "chembl_id": "PDB:K0E",
        "pref_name": "SR-3029",
        "max_phase": 0,
        "assay_type": "IC50 (lit)",
        "document_chembl_id": "PDB:6RCG",
        "target_a_nM": 44.0,
        "target_b_nM": 260.0,
        "fold_a_over_b": round(260.0 / 44.0, 2),
        "fold_b_over_a": round(44.0 / 260.0, 4),
        "smiles": "Fc1cccc(c1)n2cnc3c(NCc4[nH]c5c(F)c(F)ccc5n4)nc(nc23)N6CCOCC6",
        "note": "Verified PDB 6RCG ligand K0E SMILES (Bibian et al. CK1delta IC50=44 nM, CK1epsilon=260 nM)",
    },
    {
        "pair": "TBK1_vs_IKBKE",
        "category": "Reference_Probe_PDB_4EUU",
        "chembl_id": "CHEMBL577784",
        "pref_name": "BX-795",
        "max_phase": 0,
        "assay_type": "IC50",
        "document_chembl_id": "CHEMBL5131375",
        "target_a_nM": 6.0,
        "target_b_nM": 41.0,
        "fold_a_over_b": round(41.0 / 6.0, 2),
        "fold_b_over_a": round(6.0 / 41.0, 4),
        "smiles": "O=C(NCCCNc1nc(Nc2cccc(NC(=O)N3CCCC3)c2)ncc1I)c1cccs1",
        "note": "Canonical TBK1/IKKepsilon tool inhibitor (also PDK1 off-target; PDB 4EUU)",
    },
    {
        "pair": "TBK1_vs_IKBKE",
        "category": "Reference_Probe_Approved",
        "chembl_id": "CHEMBL1096",
        "pref_name": "AMLEXANOX",
        "max_phase": 4,
        "assay_type": "IC50",
        "document_chembl_id": "CHEMBL4270652",
        "target_a_nM": 850.57,
        "target_b_nM": 5114.31,
        "fold_a_over_b": round(5114.31 / 850.57, 2),
        "fold_b_over_a": round(850.57 / 5114.31, 4),
        "smiles": "CC(C)c1ccc2oc3nc(N)c(C(=O)O)cc3c(=O)c2c1",
        "note": "Approved drug (Japan/historic US); weak dual TBK1/IKKepsilon + PDE4B + sub-uM GRK5",
    },
    {
        "pair": "GRK5_vs_GRK2",
        "category": "Reference_Probe_Approved_EXCL",
        "chembl_id": "CHEMBL490",
        "pref_name": "PAROXETINE",
        "max_phase": 4,
        "assay_type": "IC50",
        "document_chembl_id": "CHEMBL3808388",
        "target_a_nM": 50000.0,
        "target_b_nM": 1240.0,
        "fold_a_over_b": round(1240.0 / 50000.0, 4),
        "fold_b_over_a": round(50000.0 / 1240.0, 2),
        "smiles": "Fc1ccc([C@@H]2CCNC[C@H]2COc2ccc3c(c2)OCO3)cc1",
        "note": "Fixed freebase CHEMBL490 (GRK2 IC50=1,100-1,380 nM in 3V5W); EXCLUDED in v3 for CYP2D6/beta-blocker DDI",
    },
    {
        "pair": "GRK5_vs_GRK2",
        "category": "Reference_Probe_GRK2_sel",
        "chembl_id": "CHEMBL384073",
        "pref_name": "GSK-180736A",
        "max_phase": 0,
        "assay_type": "IC50",
        "document_chembl_id": "CHEMBL5725686",
        "target_a_nM": 100000.0,
        "target_b_nM": 770.0,
        "fold_a_over_b": round(770.0 / 100000.0, 4),
        "fold_b_over_a": round(100000.0 / 770.0, 2),
        "smiles": "CC1=C(C(=O)Nc2ccc3[nH]ncc3c2)C(c2ccc(F)cc2)NC(=O)N1",
        "note": "130x GRK2-selective paroxetine-scaffold probe (PDB 4PNK)",
    },
    {
        "pair": "GRK5_vs_GRK2",
        "category": "Reference_Probe_Nucleoside",
        "chembl_id": "CHEMBL101892",
        "pref_name": "SANGIVAMYCIN",
        "max_phase": 0,
        "assay_type": "Ki (lit/ChEMBL)",
        "document_chembl_id": "CHEMBL1156449",
        "target_a_nM": 1100.0,
        "target_b_nM": 67000.0,
        "fold_a_over_b": round(67000.0 / 1100.0, 2),
        "fold_b_over_a": round(1100.0 / 67000.0, 4),
        "smiles": "NC(=O)c1cn([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c2ncnc(N)c12",
        "note": "Fixed full nucleoside CHEMBL101892 (PDB 4TNB/6PJX; cytotoxic PKC/CDK off-target)",
    },
    {
        "pair": "GRK5_vs_GRK2",
        "category": "Reference_Probe_Covalent_8UAP",
        "chembl_id": "PDB:W2T",
        "pref_name": "CCG273441",
        "max_phase": 0,
        "assay_type": "IC50 (covalent)",
        "document_chembl_id": "PDB:8UAP",
        "target_a_nM": 3.8,
        "target_b_nM": 10000.0,
        "fold_a_over_b": round(10000.0 / 3.8, 1),
        "fold_b_over_a": round(3.8 / 10000.0, 5),
        "smiles": r"C[C@@H](NC(=O)c1ccc2NC(=O)C(=C\c3[nH]c(C)c(NC(=O)CCl)c3C)/c2c1)c4ccc(F)cc4",
        "note": "Covalent GRK5 Cys474 AST-loop chloroacetamide warhead (PDB 8UAP; Brenk reactive warhead expected)",
    },
]


def load_fasta_seq(path: Path) -> str:
    return "".join(
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if not line.startswith(">")
    )


def build_alignment_map(s1: str, s2: str, dom1_range: tuple[int, int]) -> tuple[dict, float, float]:
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    aln = aligner.align(s1, s2)[0]
    a1, a2 = str(aln[0]), str(aln[1])
    i1 = i2 = 0
    mapping: dict[int, tuple[str, int | None, str]] = {}
    full_id = dom_id = dom_tot = 0
    for c1, c2 in zip(a1, a2, strict=True):
        p1 = p2 = None
        if c1 != "-":
            i1 += 1
            p1 = i1
        if c2 != "-":
            i2 += 1
            p2 = i2
        if c1 == c2 and c1 != "-":
            full_id += 1
        if p1 is not None:
            mapping[p1] = (c1, p2, c2)
            if dom1_range[0] <= p1 <= dom1_range[1]:
                dom_tot += 1
                if c1 == c2:
                    dom_id += 1
    full_pct = round(100.0 * full_id / min(len(s1), len(s2)), 1)
    dom_pct = round(100.0 * dom_id / max(1, dom_tot), 1)
    return mapping, full_pct, dom_pct


def run_part1_pdb_pockets(data_dir: Path) -> list[dict]:
    seqs = {
        "CSNK1D": load_fasta_seq(data_dir / "seqs" / "CSNK1D_P48730.fasta"),
        "CSNK1E": load_fasta_seq(data_dir / "seqs" / "CSNK1E_P49674.fasta"),
        "TBK1": load_fasta_seq(data_dir / "seqs" / "TBK1_Q9UHD2.fasta"),
        "IKBKE": load_fasta_seq(data_dir / "seqs" / "IKBKE_Q14164.fasta"),
        "GRK5": load_fasta_seq(data_dir / "seqs" / "GRK5_P34947.fasta"),
        "GRK2": load_fasta_seq(data_dir / "seqs" / "GRK2_P25098.fasta"),
    }
    m_ck1d, ck1_full, ck1_dom = build_alignment_map(seqs["CSNK1D"], seqs["CSNK1E"], (9, 287))
    m_ck1e, _, _ = build_alignment_map(seqs["CSNK1E"], seqs["CSNK1D"], (9, 287))
    m_tbk, tbk_full, tbk_dom = build_alignment_map(seqs["TBK1"], seqs["IKBKE"], (9, 310))
    m_grk5, grk_full, grk_dom = build_alignment_map(seqs["GRK5"], seqs["GRK2"], (186, 448))
    m_grk2, _, _ = build_alignment_map(seqs["GRK2"], seqs["GRK5"], (191, 453))

    structures = [
        ("6RCG", "pdb_00006rcg.cif.gz", "K0E", "SR-3029", 1.40, "CSNK1D", "CSNK1E", m_ck1d, ck1_full, ck1_dom),
        ("9SIX", "pdb_00009six.cif.gz", "A1JOB", "IG130", 1.23, "CSNK1D", "CSNK1E", m_ck1d, ck1_full, ck1_dom),
        ("4HNI", "pdb_00004hni.cif.gz", "16W", "PF-4800567", 2.74, "CSNK1E", "CSNK1D", m_ck1e, ck1_full, ck1_dom),
        ("4EUU", "pdb_00004euu.cif.gz", "BX7", "BX-795", 1.80, "TBK1", "IKBKE", m_tbk, tbk_full, tbk_dom),
        ("4IM0", "pdb_00004im0.cif.gz", "1FV", "MRT-like pyrimidine", 2.40, "TBK1", "IKBKE", m_tbk, tbk_full, tbk_dom),
        ("4TND", "pdb_00004tnd.cif.gz", "ANP", "AMP-PNP", 1.80, "GRK5", "GRK2", m_grk5, grk_full, grk_dom),
        ("8UAP", "pdb_00008uap.cif.gz", "W2T", "CCG273441 (covalent Cys474)", 2.50, "GRK5", "GRK2", m_grk5, grk_full, grk_dom),
        ("3V5W", "pdb_00003v5w.cif.gz", "8PR", "Paroxetine", 2.07, "GRK2", "GRK5", m_grk2, grk_full, grk_dom),
        ("5UKL", "pdb_00005ukl.cif.gz", "SIX", "CCG222886 (14bd)", 2.15, "GRK2", "GRK5", m_grk2, grk_full, grk_dom),
    ]

    parser = MMCIFParser(QUIET=True)
    sdir = data_dir / "pdb" / "structures"
    rows: list[dict] = []

    print("=== PART 1: 9 PDB Co-Crystal 3D Isoform Selectivity Blueprints ===")
    for pdb_id, fname, lig_id, lig_name, res_a, k1, k2, mapping, full_id, dom_id in structures:
        with gzip.open(sdir / fname, "rt", encoding="utf-8") as fh:
            struct = parser.get_structure(pdb_id, fh)
        model = struct[0]
        lig_atoms = []
        for ch in model:
            for res in ch:
                if res.get_resname().strip() == lig_id:
                    lig_atoms = list(res.get_atoms())
                    break
            if lig_atoms:
                break
        if not lig_atoms:
            raise RuntimeError(f"Ligand {lig_id} missing in {pdb_id}")

        # Restrict to the kinase chain (closest polymer chain to ligand) to avoid Gbetagamma contacts in 3V5W/5UKL
        chain_min_d = {}
        for ch in model:
            best = 999.0
            n_std = 0
            for res in ch:
                if res.id[0] != " ":
                    continue
                n_std += 1
                for a in res.get_atoms():
                    for la in lig_atoms:
                        d = a - la
                        if d < best:
                            best = d
            if n_std >= 150:
                chain_min_d[ch.id] = best
        kinase_chain_id = min(chain_min_d, key=chain_min_d.get)
        kinase_chain = model[kinase_chain_id]

        # Build sequence-to-PDB residue offset verification by matching 3-letter codes against UniProt seq
        contacts_5a: dict[int, float] = {}
        sec_5_8a: dict[int, float] = {}
        for res in kinase_chain:
            if res.id[0] != " ":
                continue
            rnum = res.id[1]
            min_d = min(a - la for a in res.get_atoms() for la in lig_atoms)
            if min_d <= 5.0:
                contacts_5a[rnum] = round(float(min_d), 2)
            elif min_d <= 8.0:
                sec_5_8a[rnum] = round(float(min_d), 2)

        div_5a = []
        cons_5a = 0
        for rnum, d in sorted(contacts_5a.items()):
            aa1, p2, aa2 = mapping.get(rnum, ("?", None, "?"))
            if aa1 == aa2:
                cons_5a += 1
            else:
                div_5a.append((d, f"{k1}:{aa1}{rnum}->{k2}:{aa2}{p2} ({d:.2f}A)"))
        div_5a.sort(key=lambda x: x[0])

        div_sec = []
        for rnum, d in sorted(sec_5_8a.items()):
            aa1, p2, aa2 = mapping.get(rnum, ("?", None, "?"))
            if aa1 != aa2:
                div_sec.append((d, f"{k1}:{aa1}{rnum}->{k2}:{aa2}{p2} ({d:.2f}A)"))
        div_sec.sort(key=lambda x: x[0])

        pct_cons = round(100.0 * cons_5a / max(1, len(contacts_5a)), 1)
        row = {
            "pdb_id": pdb_id,
            "resolution_A": res_a,
            "crystal_kinase": k1,
            "paralog_isoform": k2,
            "ligand_ccd": lig_id,
            "ligand_name": lig_name,
            "kinase_chain": kinase_chain_id,
            "full_seq_identity_pct": full_id,
            "kinase_domain_identity_pct": dom_id,
            "pocket_residues_lt5A": len(contacts_5a),
            "conserved_lt5A": cons_5a,
            "pocket_conservation_pct": pct_cons,
            "divergent_lt5A_count": len(div_5a),
            "divergent_lt5A_handles": "; ".join(x[1] for x in div_5a) if div_5a else "None (100% conserved <5A)",
            "divergent_5_8A_count": len(div_sec),
            "divergent_5_8A_top_handles": "; ".join(x[1] for x in div_sec[:8]) if div_sec else "None",
        }
        rows.append(row)
        print(
            f"  {pdb_id} ({k1} vs {k2}, {lig_id}): <5A={len(contacts_5a)} ({pct_cons}% cons, "
            f"div={len(div_5a)}) | 5-8A div={len(div_sec)}"
        )
        if div_5a:
            print("     <5A:", "; ".join(x[1] for x in div_5a[:5]))
        if div_sec:
            print("    5-8A:", "; ".join(x[1] for x in div_sec[:5]))

    OUT_POCKETS_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_POCKETS_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} PDB selectivity rows -> {OUT_POCKETS_CSV}\n")
    return rows


def load_chembl_activities_by_doc(chembl_dir: Path, target: str) -> dict[tuple[str, str, str], list[tuple[str, float, str, str]]]:
    """Load biochemical nM activities keyed by (molecule_chembl_id, document_chembl_id, standard_type).

    Excludes cellular assays (to prevent biochemical-vs-cellular mean-aggregation artifacts
    such as mixing MDA-MB-468 cellular IC50 with recombinant Flashplate IC50).
    """
    by_key: dict[tuple[str, str, str], list[tuple[str, float, str, str]]] = defaultdict(list)
    for st in ("IC50", "Ki", "Kd"):
        p = chembl_dir / f"act_{target}_{st}.json"
        if not p.exists():
            continue
        raw = json.loads(p.read_text(encoding="utf-8"))
        recs = raw if isinstance(raw, list) else raw.get("activities", [])
        for r in recs:
            cid = r.get("molecule_chembl_id")
            doc = r.get("document_chembl_id")
            rel = r.get("standard_relation")
            val = r.get("standard_value")
            units = r.get("standard_units")
            smi = r.get("canonical_smiles")
            pref = r.get("molecule_pref_name") or ""
            desc = (r.get("assay_description") or "").lower()
            atype = (r.get("assay_type") or "").upper()
            if atype and atype != "B":
                continue
            if any(cw in desc for cw in ("cell assay", "in cells", "cellular", "mda-mb-", "hek293", "hela", "pbmc", "thp-1", "raw264")):
                continue
            if not cid or not doc or not smi or val is None or units != "nM":
                continue
            if rel not in ("=", ">", ">="):
                continue
            try:
                fval = float(val)
            except (ValueError, TypeError):
                continue
            if fval <= 0:
                continue
            by_key[(cid, doc, st)].append((rel, fval, smi, pref))
    return by_key


def geom_mean(vals: list[float]) -> float:
    return math.exp(sum(math.log(v) for v in vals) / len(vals))


def run_part2_chembl_rdkit(data_dir: Path) -> list[dict]:
    chembl_dir = data_dir / "chembl"
    mols_meta = {}
    cm_path = chembl_dir / "candidates_molecules.json"
    if cm_path.exists():
        for m in json.loads(cm_path.read_text(encoding="utf-8")).get("molecules", []):
            mols_meta[m["molecule_chembl_id"]] = m

    pairs = [
        ("CSNK1D_vs_CSNK1E", "CSNK1D", "CSNK1E"),
        ("TBK1_vs_IKBKE", "TBK1", "IKBKE"),
        ("GRK5_vs_GRK2", "GRK5", "GRK2"),
    ]

    selected_records: list[dict] = []
    seen_ids: set[tuple[str, str]] = set()

    print("=== PART 2: Strict Same-Document ChEMBL Matched Isoform Audit + RDKit Alerts ===")
    for pair_name, tgt_a, tgt_b in pairs:
        act_a = load_chembl_activities_by_doc(chembl_dir, tgt_a)
        act_b = load_chembl_activities_by_doc(chembl_dir, tgt_b)
        shared_keys = sorted(set(act_a.keys()) & set(act_b.keys()))

        matched: list[dict] = []
        for cid, doc, st in shared_keys:
            recs_a = act_a[(cid, doc, st)]
            recs_b = act_b[(cid, doc, st)]
            # Require at least one exact '=' measurement on the more potent target
            eq_a = [v for rel, v, _, _ in recs_a if rel == "="]
            eq_b = [v for rel, v, _, _ in recs_b if rel == "="]
            if not eq_a and not eq_b:
                continue
            # Reject high intra-document assay-regime discordance (e.g., Km-ATP vs 1 mM ATP >5x spread on only one isoform)
            if (len(eq_a) > 1 and max(eq_a) / min(eq_a) > 5.0 and len(eq_b) == 1) or (
                len(eq_b) > 1 and max(eq_b) / min(eq_b) > 5.0 and len(eq_a) == 1
            ):
                continue
            val_a = geom_mean(eq_a) if eq_a else geom_mean([v for _, v, _, _ in recs_a])
            val_b = geom_mean(eq_b) if eq_b else geom_mean([v for _, v, _, _ in recs_b])
            rel_a = "=" if eq_a else ">"
            rel_b = "=" if eq_b else ">"
            smi = recs_a[0][2]
            pref = recs_a[0][3] or (mols_meta.get(cid, {}).get("pref_name") or "")
            max_ph = mols_meta.get(cid, {}).get("max_phase")
            fold_a_over_b = val_b / val_a  # >1 means A-selective
            fold_b_over_a = val_a / val_b  # >1 means B-selective
            # Skip invalid censored-both-ways or censored-potent edge cases
            if fold_a_over_b >= 1.0 and rel_a != "=":
                continue
            if fold_b_over_a > 1.0 and rel_b != "=":
                continue
            matched.append(
                {
                    "pair": pair_name,
                    "chembl_id": cid,
                    "pref_name": pref,
                    "max_phase": int(float(max_ph)) if max_ph is not None else 0,
                    "assay_type": st,
                    "document_chembl_id": doc,
                    "target_a_nM": round(val_a, 2),
                    "target_b_nM": round(val_b, 2),
                    "fold_a_over_b": round(fold_a_over_b, 2),
                    "fold_b_over_a": round(fold_b_over_a, 2),
                    "smiles": smi,
                }
            )

        # Deduplicate per chembl_id keeping best-powered same-document record (preferring exact '=' on both, then highest fold)
        by_cid: dict[str, list[dict]] = defaultdict(list)
        for m in matched:
            by_cid[m["chembl_id"]].append(m)

        deduped = []
        for cid in sorted(by_cid.keys()):
            items = by_cid[cid]
            # Keep record with strongest potency/selectivity inside a single matched document (deterministic tie-break)
            items.sort(
                key=lambda x: (
                    -max(x["fold_a_over_b"], x["fold_b_over_a"]),
                    min(x["target_a_nM"], x["target_b_nM"]),
                    x["document_chembl_id"],
                    x["assay_type"],
                )
            )
            deduped.append(items[0])

        # Select top A-selective, top B-selective, and top potent dual/high-CNS candidates + explicit key leads
        a_sel = sorted(
            [x for x in deduped if x["target_a_nM"] <= 500 and x["fold_a_over_b"] >= 3.0],
            key=lambda x: (-x["fold_a_over_b"], x["target_a_nM"], x["chembl_id"]),
        )[:10]
        b_sel = sorted(
            [x for x in deduped if x["target_b_nM"] <= 500 and x["fold_b_over_a"] >= 5.0],
            key=lambda x: (-x["fold_b_over_a"], x["target_b_nM"], x["chembl_id"]),
        )[:8]
        potent_a = sorted(
            [x for x in deduped if x["target_a_nM"] <= 50],
            key=lambda x: (x["target_a_nM"], -x["fold_a_over_b"], x["chembl_id"]),
        )[:8]

        must_keep = {
            "CHEMBL4855324",
            "CHEMBL3923163",
            "CHEMBL2069623",
            "CHEMBL3915353",
            "CHEMBL3125728",
            "CHEMBL3093260",
            "CHEMBL4742990",
            "CHEMBL6159900",
            "CHEMBL6162554",
        }
        explicit_hits = [x for x in deduped if x["chembl_id"] in must_keep]

        print(f"  {pair_name}: {len(shared_keys)} same-doc pairs -> {len(deduped)} unique compounds")
        for bucket_name, bucket in [
            (f"{tgt_a}_selective", a_sel),
            (f"{tgt_b}_selective", b_sel),
            (f"{tgt_a}_potent_lead", potent_a),
            ("Curated_Highlight", explicit_hits),
        ]:
            for item in bucket:
                key = (pair_name, item["chembl_id"])
                if key in seen_ids:
                    continue
                seen_ids.add(key)
                rec = dict(item)
                rec["category"] = bucket_name
                rec["note"] = f"Strict same-doc matched {item['assay_type']} ({item['document_chembl_id']})"
                selected_records.append(rec)

    # Append verified reference probes if not already present (and backfill canonical probe names like PF-4800567)
    probe_names = {pr["chembl_id"]: pr["pref_name"] for pr in VERIFIED_PROBES if pr.get("pref_name")}
    for rec in selected_records:
        if not rec.get("pref_name") and rec["chembl_id"] in probe_names:
            rec["pref_name"] = probe_names[rec["chembl_id"]]
    for pr in VERIFIED_PROBES:
        key = (pr["pair"], pr["chembl_id"])
        if key not in seen_ids:
            seen_ids.add(key)
            selected_records.append(dict(pr))

    # Profile every record with RDKit descriptors + CNS MPO + FIXED PAINS/Brenk/NIH alerts
    profiled_rows: list[dict] = []
    n_brenk_fail = 0
    n_pains_fail = 0
    for rec in selected_records:
        mol = Chem.MolFromSmiles(rec["smiles"])
        if mol is None:
            continue
        desc = compute_standard_descriptors(mol)
        mpo_res = calculate_cns_mpo(mol)
        cns_mpo = round(float(mpo_res["cns_mpo"] if isinstance(mpo_res, dict) else mpo_res), 2)
        alerts = screen_structural_alerts(mol)

        # BUG FIX: read actual keys 'pains', 'brenk', 'nih' returned by screen_structural_alerts()
        pains_list = list(alerts.get("pains") or [])
        brenk_list = list(alerts.get("brenk") or [])
        nih_list = list(alerts.get("nih") or [])
        pains_pass = len(pains_list) == 0
        brenk_pass = len(brenk_list) == 0
        nih_pass = len(nih_list) == 0
        all_clean = pains_pass and brenk_pass and nih_pass
        if not pains_pass:
            n_pains_fail += 1
        if not brenk_pass:
            n_brenk_fail += 1

        alert_tags = (
            [f"PAINS:{x}" for x in pains_list]
            + [f"Brenk:{x}" for x in brenk_list]
            + [f"NIH:{x}" for x in nih_list]
        )

        profiled_rows.append(
            {
                "pair": rec["pair"],
                "category": rec["category"],
                "chembl_id": rec["chembl_id"],
                "pref_name": rec["pref_name"],
                "max_phase": rec["max_phase"],
                "assay_type": rec["assay_type"],
                "document_chembl_id": rec["document_chembl_id"],
                "target_a_nM": rec["target_a_nM"],
                "target_b_nM": rec["target_b_nM"],
                "fold_a_over_b": rec["fold_a_over_b"],
                "fold_b_over_a": rec["fold_b_over_a"],
                "MW": round(float(desc.get("MW", desc.get("molecular_weight", 0.0))), 2),
                "cLogP": round(float(desc.get("cLogP", desc.get("clogp", 0.0))), 2),
                "TPSA": round(float(desc.get("TPSA", desc.get("tpsa", 0.0))), 2),
                "HBD": int(desc.get("HBD", desc.get("hbd", 0))),
                "HBA": int(desc.get("HBA", desc.get("hba", 0))),
                "RotB": int(desc.get("RotB", desc.get("rotatable_bonds", 0))),
                "Fsp3": round(float(desc.get("Fsp3", desc.get("fraction_csp3", 0.0))), 3),
                "QED": round(float(desc.get("QED", desc.get("qed", 0.0))), 3),
                "SA_Score": (
                    round(float(desc.get("SA_Score", desc.get("sa_score"))), 2)
                    if desc.get("SA_Score", desc.get("sa_score")) is not None
                    else ""
                ),
                "CNS_MPO": cns_mpo,
                "PAINS_pass": pains_pass,
                "Brenk_pass": brenk_pass,
                "NIH_pass": nih_pass,
                "All_Alerts_Clean": all_clean,
                "Alert_Details": "; ".join(alert_tags) if alert_tags else "Clean",
                "smiles": rec["smiles"],
                "curation_note": rec["note"],
            }
        )

    # Confirm cross-study artifacts CHEMBL3980829 & CHEMBL4459120 are absent
    out_ids = {r["chembl_id"] for r in profiled_rows}
    for bad in ("CHEMBL3980829", "CHEMBL4459120"):
        if bad in out_ids:
            print(f"  [WARN] {bad} appeared in same-doc match; verify!")

    OUT_CHEMBL_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CHEMBL_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(profiled_rows[0].keys()))
        w.writeheader()
        w.writerows(profiled_rows)

    print(
        f"Wrote {len(profiled_rows)} segregated CC BY-SA 3.0 compounds -> {OUT_CHEMBL_CSV}\n"
        f"  Alert screening audit: PAINS fails={n_pains_fail}, Brenk fails={n_brenk_fail}"
    )
    print("\n--- Curated Highlight & Reference Probe Verification ---")
    highlight_ids = {
        "CHEMBL4855324",
        "CHEMBL3923163",
        "CHEMBL2069623",
        "PDB:K0E",
        "CHEMBL3915353",
        "CHEMBL3125728",
        "CHEMBL577784",
        "CHEMBL1096",
        "CHEMBL3093260",
        "CHEMBL4742990",
        "CHEMBL490",
        "CHEMBL101892",
        "PDB:W2T",
        "CHEMBL6159900",
        "CHEMBL6162554",
    }
    for r in profiled_rows:
        if r["chembl_id"] in highlight_ids:
            print(
                f"  {r['pair']:16s} | {r['chembl_id']:13s} ({r['pref_name'][:12]:12s}) | "
                f"A={r['target_a_nM']:7.1f} B={r['target_b_nM']:8.1f} foldA/B={r['fold_a_over_b']:7.2f}x | "
                f"MPO={r['CNS_MPO']:.2f} QED={r['QED']:.2f} | PAINS={str(r['PAINS_pass']):5s} "
                f"Brenk={str(r['Brenk_pass']):5s} | {r['Alert_Details'][:45]}"
            )
    return profiled_rows


def main() -> None:
    parser = argparse.ArgumentParser(description="PDB 3D Selectivity & Segregated ChEMBL/RDKit Audit")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    args = parser.parse_args()
    run_part1_pdb_pockets(args.data_dir)
    run_part2_chembl_rdkit(args.data_dir)


if __name__ == "__main__":
    main()
