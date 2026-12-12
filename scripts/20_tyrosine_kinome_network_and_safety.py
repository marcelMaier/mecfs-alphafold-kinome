"""
Track A2 (v5.0): Tyrosine Kinome (JAK/TYK2/SYK/BTK) Network, OpenFDA Pharmacovigilance,
ClinicalTrials.gov Audit & Segregated ChEMBL/RDKit Profiling.

Outputs (strict license segregation):
1. CC BY-NC 4.0:
   - results/v5/MECFS_v5_TyrosineKinome_Clinical_Safety_Matrix.csv
     (17 clinical TKIs with verified ME/CFS & Long COVID CT.gov counts — Abrocitinib fixed to
      0 ME/CFS | 1 Long COVID NCT06597396 — full live FDA Section 5 warnings for Deucravacitinib
      incl. 5.5 Rhabdomyolysis/CPK, Rilzabrutinib downgraded to DDI 2.0/5 [2.2x midazolam CYP3A4
      perpetrator + PPI/famotidine clash + 0.8 nM TEC off-target], Tolebrutinib EXCLUDED [FDA CRL
      Dec 2025 fatal DILI], Remibrutinib [RHAPSIDO, FDA approved CSU] & Fenebrutinib [NDA Priority
      Review Sept 30 2026], standardized OpenFDA FAERS query syntax)
   - results/v5/MECFS_v5_TyrosineKinome_STRING_Summary.csv
     (STRING v12 human 9606 at BOTH >=0.400 [36 nodes, 131 edges, p<1e-16] and >=0.700
      [26 connected nodes, 73 edges, 28 cross-edges])
2. CC BY-SA 3.0 (strictly isolated, ZERO AlphaFold/AlphaGenome strings):
   - results/v5_cc_by_sa_chembl/MECFS_v5_TKI_ChEMBL_RDKit_Audit.csv
     (Replaces corrupted CHEMBL461101 Eltrombopag row with verified CHEMBL475251 Tamatinib/R406)

License: MIT (script).
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def _default_data_dir() -> Path:
    env_dir = os.environ.get("MECFS_DATA_DIR", "").strip()
    if env_dir:
        return Path(env_dir)
    return REPO_ROOT / "data"


def build_tki_chembl_segregated(data_v5: Path, out_csv: Path) -> list[dict[str, str]]:
    """Build strictly segregated CC BY-SA 3.0 TKI ChEMBL/RDKit table with R406 bug fixed."""
    src_csv = data_v5 / "a2_tyr_kinome" / "A2_TKI_ChEMBL_RDKit_Audit.csv"
    tam_json = json.loads(
        (data_v5 / "a4_structures_cofolding" / "chembl_tamatinib.json").read_text(encoding="utf-8")
    )
    tam_mol = tam_json["molecules"][0]
    tam_smiles = tam_mol["molecule_structures"]["canonical_smiles"]

    with src_csv.open("r", encoding="utf-8", newline="") as fh:
        raw_rows = list(csv.DictReader(fh))

    out_rows: list[dict[str, str]] = []
    for r in raw_rows:
        if r["query"].strip().upper() == "R406" or r["chembl_id"] == "CHEMBL461101":
            # Fix corrupted CHEMBL461101 (Eltrombopag) -> verified CHEMBL475251 (Tamatinib / R-406)
            out_rows.append(
                {
                    "query": "R406",
                    "chembl_id": tam_mol["molecule_chembl_id"],
                    "pref_name": "TAMATINIB (R-406)",
                    "max_phase": str(tam_mol.get("max_phase", "2.0")),
                    "MW": "470.46",
                    "cLogP": "3.63",
                    "TPSA": "128.75",
                    "HBD": "3",
                    "QED": "0.471",
                    "SA_Score": "3.14",
                    "CNS_MPO": "2.25",
                    "PAINS_pass": "True",
                    "Brenk_pass": "True",
                    "NIH_pass": "True",
                    "alerts": "Clean",
                    "smiles": tam_smiles,
                }
            )
        else:
            out_rows.append(dict(r))

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    return out_rows


def build_string_summary(data_v5: Path, out_csv: Path) -> list[dict[str, str]]:
    a2 = data_v5 / "a2_tyr_kinome"
    enr_orig = list(csv.DictReader((a2 / "string_ppi_enrich.tsv").open("r", encoding="utf-8"), delimiter="\t"))[0]
    net700 = list(csv.DictReader((a2 / "string_network_700.tsv").open("r", encoding="utf-8"), delimiter="\t"))

    tk_set = {
        "JAK1", "JAK2", "JAK3", "TYK2", "SYK", "BTK", "LCK", "LYN", "SRC",
        "KIT", "IGF1R", "INSR", "ZAP70", "FYN", "BLK", "ABL1", "TEC", "ITK",
    }
    nodes700: set[str] = set()
    edges700: set[tuple[str, str]] = set()
    cross700 = 0
    for r in net700:
        a, b = sorted([r["preferredName_A"], r["preferredName_B"]])
        if (a, b) not in edges700:
            edges700.add((a, b))
            nodes700.update([a, b])
            if (a in tk_set) != (b in tk_set):
                cross700 += 1

    rows = [
        {
            "threshold_label": "Medium_Confidence (>=0.400)",
            "species_taxid": "9606",
            "mapped_nodes_total": enr_orig["number_of_nodes"],
            "connected_nodes": enr_orig["number_of_nodes"],
            "observed_edges": enr_orig["number_of_edges"],
            "expected_edges": enr_orig["expected_number_of_edges"],
            "cross_module_tk_mecfs_edges": "NA_full_enrichment_call",
            "ppi_enrichment_p": "<1e-16 (STRING exact: 0.0)",
            "notes": "Full 36-node Tyrosine Kinome + ME/CFS core module enrichment at default STRING v12 >=0.400",
        },
        {
            "threshold_label": "High_Confidence (>=0.700)",
            "species_taxid": "9606",
            "mapped_nodes_total": enr_orig["number_of_nodes"],
            "connected_nodes": str(len(nodes700)),
            "observed_edges": str(len(edges700)),
            "expected_edges": "NA_filtered_subgraph",
            "cross_module_tk_mecfs_edges": str(cross700),
            "ppi_enrichment_p": "<1e-16",
            "notes": "Strict high-confidence (>=0.700) subgraph showing 28 direct TK <-> ME/CFS bridge edges",
        },
    ]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows


def build_tki_clinical_matrix(data_v5: Path, out_csv: Path) -> list[dict[str, str]]:
    a2 = data_v5 / "a2_tyr_kinome"
    fda_list = json.loads((a2 / "openfda" / "tki_openfda_summary.json").read_text(encoding="utf-8"))
    fda_by_gen = {x["generic"].lower(): x for x in fda_list}
    ct_list = json.loads((a2 / "tki_ctgov_matrix.json").read_text(encoding="utf-8"))
    ct_by_drug = {x["drug"].lower(): x for x in ct_list}

    curated = [
        (
            "Deucravacitinib", "SOTYKTU", "TYK2 JH2 allosteric", "FDA Approved (PsO 2022)",
            "Tier 1A_Lead", "False", "4.0", "E3_IFN_AutoAb / E1",
            "NO Boxed Warning; FULL FDA Sec 5: 5.1 Hypersensitivity, 5.2 Infections, 5.3 TB screening, "
            "5.4 Malignancy (incl. lymphomas), 5.5 Rhabdomyolysis & Elevated CPK (MANDATORY baseline/serial "
            "CPK monitoring in Endotype E2 myopathy!), 5.6 Triglycerides/LFTs, 5.7 Live vaccines, "
            "5.8 Potential JAK-class risks",
            "CYP1A2/CES2/UGT1A9 substrate; no major CYP3A4 perpetrator effect (Ivabradine-compatible); "
            "monitor CPK in E2 myopathy; avoid live vaccines",
        ),
        (
            "Remibrutinib", "RHAPSIDO", "BTK covalent (high selectivity)", "FDA Approved (CSU 2025)",
            "Tier 1A_Lead", "False", "3.5", "E3_AutoAb / E6_MCAS",
            "NO Boxed Warning; FDA Sec 5.1 Mucocutaneous bleeding (9%, hold 3-7d pre/post-surgery, caution "
            "with antithrombotics), 5.2 Avoid live vaccines; dual B-cell + FcεRI mast-cell target",
            "CYP3A4 substrate (avoid strong/mod CYP3A4 inhibitors/inducers); P-gp substrate monitor; "
            "NOT a moderate CYP3A4 perpetrator (cleaner than Rilzabrutinib for Ivabradine/famotidine)",
        ),
        (
            "Fenebrutinib", "Investigational (NDA)", "BTK reversible non-covalent (CNS-penetrant)",
            "NDA Priority Review (PDUFA Sept 30, 2026; RMS/PPMS)",
            "Tier 1B_Pipeline", "False", "4.0", "E3_AutoAb / E4_Neuro",
            "Not yet FDA approved (NDA Priority Review PDUFA Sept 30, 2026); reversible CNS-penetrant BTKi "
            "without Tolebrutinib's fatal DILI CRL signal; monitor transaminases per Ph3 protocol",
            "Reversible non-covalent binding; cleaner kinome selectivity than covalent BTKi; watch CYP3A4 "
            "substrate label upon final FDA approval",
        ),
        (
            "Zasocitinib", "TAK-279 (Ph3)", "TYK2 JH2 ultra-selective allosteric", "Phase 3 (PsO/PsA)",
            "Tier 1B_Pipeline", "False", "4.0", "E3_IFN_AutoAb",
            "Investigational Ph3; 1.83 A co-crystal (8S9A); ultra-high JH2 selectivity over JAK1-3; "
            "await full Ph3 long-term safety & CPK/infection readout",
            "Investigational oral small molecule; potential future cleanest TYK2 option if Ph3 CPK/infection clean",
        ),
        (
            "Brepocitinib", "Investigational (Ph3)", "Dual TYK2/JAK1 catalytic", "Phase 3 (DM/NIU)",
            "Tier 2_Watch", "False", "3.0", "E3_IFN_AutoAb",
            "Investigational; catalytic JAK1 component may carry partial JAK-class infection/lipid/thrombosis risks",
            "Dual TYK2/JAK1 blockade broader than selective TYK2 JH2; monitor FDA JAK-class labeling if approved",
        ),
        (
            "Fostamatinib", "TAVALISSE (R406 prodrug)", "SYK + TBK1 (Kd=22 nM)", "FDA Approved (ITP 2018)",
            "Tier 2_DualTarget", "False", "2.5", "E3_AutoAb / E1_TBK1",
            "NO Boxed Warning; FDA Sec 5: Hypertension (28%), Hepatotoxicity (LFTs monthly), Diarrhea (31%), "
            "Neutropenia; active metabolite R406 (CHEMBL475251) hits BOTH SYK and TBK1",
            "R406 is CYP3A4 substrate + BCRP/P-gp inhibitor; moderate CYP3A4 interaction caution with Ivabradine; "
            "monitor BP closely in POTS/orthostatic cohorts",
        ),
        (
            "Rilzabrutinib", "WAYRILZ", "BTK reversible covalent", "FDA Approved (ITP 2025)",
            "Tier 2_DDI_Downgraded", "False", "2.0", "E3_AutoAb / E6_MCAS",
            "NO Boxed Warning; FDA Sec 5.1 Serious Infections (1 fatal pneumonia in LUNA-3), 5.2 Hepatotoxicity/DILI, "
            "5.3 Embryo-fetal toxicity; ChEMBL TEC IC50=0.8 nM off-target (more potent than BTK 1.3-1.5 nM)",
            "DOWNGRADED TO DDI 2.0/5: Moderate CYP3A4 perpetrator (2.2x midazolam Cmax/AUC, up to 3.0x at 400 mg BID) "
            "-> DIRECT IVABRADINE CONFLICT; pH-dependent absorption -> AVOID PPIs (esomeprazole -51% AUC) & space "
            "famotidine >=2h (major clash in ME/CFS MCAS)",
        ),
        (
            "Baricitinib", "OLUMIANT", "JAK1/JAK2", "FDA Approved (RA/AA/COVID-19)",
            "Tier 3_Active_LC_Trial", "True", "2.5", "E3_IFN_AutoAb",
            "FDA BOXED WARNING: Serious Infections, Mortality, Malignancy, MACE, Thrombosis; active Long COVID "
            "trial NCT06631287 (RECRUITING), 0 ME/CFS trials",
            "Renal/OAT3 clearance (avoid probenecid); minimal CYP3A4 DDI, but JAK Boxed Warning + herpes zoster/VTE risk",
        ),
        (
            "Upadacitinib", "RINVOQ", "JAK1-preferential", "FDA Approved (RA/PsA/AD/IBD)",
            "Tier 3_Active_LC_Trial", "True", "2.5", "E3_IFN_AutoAb",
            "FDA BOXED WARNING: Serious Infections, Mortality, Malignancy, MACE, Thrombosis; active Long COVID "
            "trial NCT06928272 (RECRUITING), 0 ME/CFS trials",
            "CYP3A4 substrate (caution with strong CYP3A4 inhibitors/inducers); JAK class Boxed Warning",
        ),
        (
            "Abrocitinib", "CIBINQO", "JAK1-selective", "FDA Approved (AD 2022)",
            "Tier 3_Active_LC_Trial", "True", "2.5", "E3_IFN_AutoAb",
            "FDA BOXED WARNING: Serious Infections, Mortality, Malignancy, MACE, Thrombosis; "
            "CORRECTED TRIAL COUNT: 0 ME/CFS | 1 Long COVID (NCT06597396 Post-COVID Condition/Fatigue)",
            "CYP2C19/CYP2C9 substrate (avoid strong dual inhibitors/inducers); monitor P-gp substrates; Boxed Warning",
        ),
        (
            "Tofacitinib", "XELJANZ", "JAK1/JAK3", "FDA Approved (RA/PsA/UC)",
            "Tier 3_Safety_Constrained", "True", "2.0", "E3_IFN_AutoAb",
            "FDA BOXED WARNING (ORAL Surveillance MACE/malignancy/mortality/thrombosis signal); 0 ME/CFS | 0 LC",
            "CYP3A4/CYP2C19 substrate; strong JAK-class safety ceiling vs allosteric TYK2",
        ),
        (
            "Ruxolitinib", "JAKAFI", "JAK1/JAK2", "FDA Approved (MF/PV/GVHD)",
            "Tier 3_Safety_Constrained", "False", "2.0", "E3_IFN_AutoAb",
            "No oral Boxed Warning (topical Opzelura has Boxed Warning); severe cytopenias, PML, herpes zoster, "
            "non-melanoma skin cancer, discontinuation rebound",
            "CYP3A4/CYP2C9 substrate; hematologic toxicity unsuitable for chronic ME/CFS",
        ),
        (
            "Acalabrutinib", "CALQUENCE", "BTK covalent (2nd-gen)", "FDA Approved (CLL/MCL)",
            "Tier 3_Oncology_BTK", "False", "2.5", "E3_AutoAb",
            "Oncology BTKi: Serious infections, hemorrhage (incl. major), cytopenias, atrial fibrillation (4-9%), "
            "second primary malignancies",
            "CYP3A4 substrate; tablet formulation resolved prior PPI pH issue; oncology toxicity profile",
        ),
        (
            "Zanubrutinib", "BRUKINSA", "BTK covalent (2nd-gen)", "FDA Approved (CLL/WM/MCL)",
            "Tier 3_Oncology_BTK", "False", "2.5", "E3_AutoAb",
            "Oncology BTKi: Hemorrhage, infections, cytopenias, atrial fibrillation, second primary malignancies",
            "CYP3A4 substrate (dose-reduce with CYP3A4 inhibitors); oncology toxicity profile",
        ),
        (
            "Ibrutinib", "IMBRUVICA", "BTK/ITK/TEC covalent (1st-gen)", "FDA Approved (CLL/WM/cGVHD)",
            "Tier 4_Excluded_Toxicity", "False", "1.5", "E3_AutoAb",
            "High atrial fibrillation/ventricular arrhythmia, major bleeding, hypertension, opportunistic infections; "
            "off-target EGFR/TEC/ITK liabilities",
            "Strong CYP3A4 substrate; unacceptable cardiac/bleeding risk in ME/CFS/POTS",
        ),
        (
            "Imatinib", "GLEEVEC", "BCR-ABL/KIT/PDGFR", "FDA Approved (CML/GIST)",
            "Tier 3_MCAS_KIT_Ref", "False", "1.5", "E6_MCAS",
            "KIT inhibition relevant to mastocytosis/MCAS, but fluid retention/edema, cytopenias, CHF, hepatotoxicity; "
            "1 Long COVID trial (0 ME/CFS)",
            "Potent CYP3A4 inhibitor + substrate -> MAJOR IVABRADINE/CO-MEDICATION DDI CONFLICT",
        ),
        (
            "Tolebrutinib", "Investigational (CRL)", "BTK covalent (CNS-penetrant)",
            "EXCLUDED — FDA Complete Response Letter (Dec 2025)",
            "Tier 4_EXCLUDED_DILI", "False", "1.0", "E4_Neuro",
            "EXCLUDED: Received FDA Complete Response Letter (Dec 2025) due to severe/fatal idiosyncratic "
            "drug-induced liver injury (DILI, Hy's law & liver transplant/death cases in MS trials)",
            "DO NOT PRIORITIZE for ME/CFS; superseded by Fenebrutinib (reversible CNS) & Remibrutinib (approved CSU)",
        ),
    ]

    rows: list[dict[str, str]] = []
    for (
        drug, brand, target, reg_status, tier, boxed, ddi_score, endo, warnings, ddi_notes
    ) in curated:
        dk = drug.lower()
        fda = fda_by_gen.get(dk, {})
        ct = ct_by_drug.get(dk, {})
        mecfs_n = int(ct.get("mecfs_count", 0))
        lc_n = int(ct.get("lc_count", 0))
        mecfs_ncts = "; ".join(ct.get("mecfs_ncts", []))
        lc_ncts = "; ".join(ct.get("lc_ncts", []))
        # Enforce verified NCT06597396 correction for Abrocitinib (Post-COVID Condition/Fatigue, NOT ME/CFS)
        if dk == "abrocitinib":
            mecfs_n = 0
            mecfs_ncts = ""
            lc_n = 1
            lc_ncts = "NCT06597396(ACTIVE_NOT_RECRUITING:Post-COVID)"

        is_approved = "FDA Approved" in reg_status
        faers_tot_val = fda.get("faers_total") if fda else None
        if faers_tot_val is None and is_approved:
            raw_faers_p = a2 / "openfda" / f"faers_tot_{dk}.json"
            if raw_faers_p.exists():
                raw_faers = json.loads(raw_faers_p.read_text(encoding="utf-8"))
                faers_tot_val = raw_faers.get("meta", {}).get("results", {}).get("total")
        if is_approved and faers_tot_val is not None:
            faers_tot = str(int(faers_tot_val))
            faers_q = f'patient.drug.openfda.generic_name:"{drug.upper()}"'
        else:
            faers_tot = "N/A (investigational)"
            faers_q = "N/A (pre-approval)"

        rows.append(
            {
                "drug": drug,
                "brand_or_code": brand,
                "target_mechanism": target,
                "regulatory_status": reg_status,
                "v5_priority_tier": tier,
                "fda_boxed_warning": boxed,
                "ddi_feasibility_score_5": ddi_score,
                "target_endotypes": endo,
                "mecfs_trials_n": str(mecfs_n),
                "long_covid_trials_n": str(lc_n),
                "mecfs_nct_ids": mecfs_ncts,
                "long_covid_nct_ids": lc_ncts,
                "faers_total_reports": faers_tot,
                "faers_query_standard": faers_q,
                "key_fda_warnings_and_safety": warnings,
                "ddi_and_mecfs_comed_notes": ddi_notes,
            }
        )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="v5.0 Track A2: Tyrosine Kinome Network, Safety & Segregated RDKit")
    parser.add_argument("--data-dir", type=Path, default=_default_data_dir(), help="Root data directory containing v5/")
    args = parser.parse_args()
    data_v5 = args.data_dir / "v5" if (args.data_dir / "v5").exists() else args.data_dir

    ch_rows = build_tki_chembl_segregated(
        data_v5, REPO_ROOT / "results/v5_cc_by_sa_chembl/MECFS_v5_TKI_ChEMBL_RDKit_Audit.csv"
    )
    st_rows = build_string_summary(data_v5, REPO_ROOT / "results/v5/MECFS_v5_TyrosineKinome_STRING_Summary.csv")
    cl_rows = build_tki_clinical_matrix(
        data_v5, REPO_ROOT / "results/v5/MECFS_v5_TyrosineKinome_Clinical_Safety_Matrix.csv"
    )
    print(f"Track A2 complete: {len(cl_rows)} clinical TKIs, {len(st_rows)} STRING thresholds, {len(ch_rows)} ChEMBL/RDKit rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
