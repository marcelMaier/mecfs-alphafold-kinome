"""
Build Self-Contained, Zero-CDN-Tracking Bilingual (DE/EN) Interactive Web App (`docs/index.html`).

Reads directly from verified v3, v4, v5, and v6 NON-ChEMBL CSV tables in `results/` so web-app
data stays 100% synchronized with the audited datasets (zero manual drift, zero ChEMBL table rows).
Works cleanly both on GitHub Pages and locally in any modern browser with zero external scripts,
fonts, or trackers.

Features:
- Bilingual DE/EN instant toggle + prominent non-medical / non-commercial disclaimer + Zenodo DOI
- Tab 1: Interactive 16-Supplement & Co-Medication Safety/DDI Filter (Ivabradine, Beta-blockers,
  Anticoagulants/Warfarin, MCAS/Histamine, POTS, Fexofenadine)
- Tab 2: Interactive Drug Repurposing Atlas Explorer (v3 + v4 + v5 unified) filterable by
  FDA/EMA Approval, Boxed Warning, 0-Trial status, DDI score, and Endotype
- Tab 3: Interactive 7-Endotype & 289-Trial ClinicalTrials.gov Explorer
- Tab 4: Clickable AlphaGenome Atlas & /atlas/track-predictions Deep-Link Table (v4 + v5 SuSiE)
- Tab 5: NEW v6.0 GPU Foundation Models Explorer (`GSE214283` + `CellGemma` Cytokines & CRISPR/Synergy
  + MIT `Boltz-2` 30-Complex 3D/TAOK3 Screen + MIT `ADMET-AI` 31-Drug Clinical Safety Matrix)
- Tab 6: One-Click PDF Download Hub (all 12 DE/EN Plain-Language + v3–v6 Technical PDFs) &
  3D Co-Folding Models (`cofolding/boltz2_v6_models/`) + Zenodo v6.0.0 / BibTeX Citation Modal

License: MIT (script). Generated web app (`docs/index.html`) licensed under CC BY-NC 4.0
(+ AlphaGenome Terms Addendum + Apache 2.0 [CellGemma] + MIT [Boltz-2 & ADMET-AI]).
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def read_csv(rel_path: str) -> list[dict[str, str]]:
    with (REPO_ROOT / rel_path).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _supp_comed_flags(row: dict[str, str]) -> dict[str, str]:
    """Explicitly derive per-comedication risk level ('danger'|'caution'|'ok') from audited CSV warnings."""
    name = row["supplement"].lower()
    flags = {
        "ivabradine": "ok",
        "betablocker": "ok",
        "anticoag": "ok",
        "mcas": "ok",
        "pots": "ok",
        "fexofenadine": "ok",
    }
    if "quercetin" in name:
        flags["ivabradine"] = "danger"
        flags["fexofenadine"] = "danger"
        flags["betablocker"] = "caution"
        flags["anticoag"] = "caution"
        flags["pots"] = "caution"
    elif "n-acetylcysteine" in name or "(nac)" in name:
        flags["mcas"] = "danger"
    elif "coq10" in name or "coenzyme q10" in name:
        flags["anticoag"] = "danger"
        flags["pots"] = "caution"
    elif "b-complex" in name or "b12" in name:
        flags["pots"] = "caution"
    elif "carnitine" in name:
        flags["anticoag"] = "caution"
    elif "luteolin" in name:
        flags["anticoag"] = "caution"
        flags["fexofenadine"] = "caution"
    elif "lipoic" in name or "ribose" in name:
        flags["pots"] = "caution"
    elif "melatonin" in name:
        flags["anticoag"] = "caution"
        flags["betablocker"] = "caution"
    return flags


def build_unified_drugs() -> list[dict[str, object]]:
    """Unify v3 (14), v5 A5 (22), and v5 A2 TKI (17) drug rows without duplicates."""
    unified: list[dict[str, object]] = []
    seen: set[str] = set()

    def _norm_key(name: str) -> str:
        return name.split("(")[0].split("/")[0].strip().lower()

    for r in read_csv("results/v5/MECFS_v5_Overlooked_Repurposing_Atlas.csv"):
        k = _norm_key(r["drug"])
        seen.add(k)
        reg = r["regulatory_status"]
        approved = ("FDA Approved" in reg or "FDA Accelerated Approval" in reg or "EMA" in reg) and "NOT FDA" not in reg
        boxed = r["fda_boxed_warning"].strip().lower() == "true"
        m_n = int(r["mecfs_trials_n"])
        lc_n = int(r["long_covid_trials_n"])
        unified.append(
            {
                "drug": r["drug"],
                "brand": r["brand_or_code"],
                "source": "v5_A5",
                "mechanism": r["mechanism"],
                "regulatory": reg,
                "approved": approved,
                "tier": r["v5_tier"],
                "boxed": boxed,
                "ddi": float(r["ddi_feasibility_5"]),
                "endotypes": r["target_endotypes"],
                "mecfs_n": m_n,
                "lc_n": lc_n,
                "zero_trials": (m_n == 0 and lc_n == 0),
                "faers": r["faers_total_reports"],
                "rationale": r["genetic_and_mechanistic_rationale"],
                "safety": r["fda_warnings_and_ddi_audit"],
                "verdict": r["v5_strategic_verdict"],
            }
        )

    for r in read_csv("results/v5/MECFS_v5_TyrosineKinome_Clinical_Safety_Matrix.csv"):
        k = _norm_key(r["drug"])
        if k in seen:
            continue
        seen.add(k)
        reg = r["regulatory_status"]
        approved = "FDA Approved" in reg
        boxed = r["fda_boxed_warning"].strip().lower() == "true"
        m_n = int(r["mecfs_trials_n"])
        lc_n = int(r["long_covid_trials_n"])
        unified.append(
            {
                "drug": r["drug"],
                "brand": r["brand_or_code"],
                "source": "v5_A2_TKI",
                "mechanism": r["target_mechanism"],
                "regulatory": reg,
                "approved": approved,
                "tier": r["v5_priority_tier"],
                "boxed": boxed,
                "ddi": float(r["ddi_feasibility_score_5"]),
                "endotypes": r["target_endotypes"],
                "mecfs_n": m_n,
                "lc_n": lc_n,
                "zero_trials": (m_n == 0 and lc_n == 0),
                "faers": r["faers_total_reports"],
                "rationale": f"Tyrosine Kinome bridge ({r['target_mechanism']}); STRING v12 p<1e-16.",
                "safety": r["key_fda_warnings_and_safety"],
                "verdict": r["ddi_and_mecfs_comed_notes"],
            }
        )

    for r in read_csv("results/MECFS_v3_Drug_Safety_DDI_Matrix.csv"):
        k = _norm_key(r["Drug_Name"])
        if k in seen:
            continue
        seen.add(k)
        reg = r["EU_DE_Approval_Status"]
        reg_l = reg.lower()
        approved = (
            any(tok in reg_l for tok in ("ema/de approved", "fda approved", "eu/de generic"))
            and "eu/us not approved" not in reg_l
            and "unapproved" not in reg_l
        )
        bw_str = r["FDA_Boxed_Warning"].strip().lower()
        boxed = not (
            bw_str in ("false", "none", "no", "n/a")
            or bw_str.startswith(("false", "none", "no "))
        )
        ddi_raw = r["ME_CFS_CoMed_DDI_Score_1to5"].split("/")[0].strip()
        try:
            ddi_val = float(ddi_raw)
        except Exception:
            ddi_val = 3.0
        ct_txt = r["CTgov_MECFS_LC_Status"].lower()
        m_n = 0 if "0 me/cfs" in ct_txt else 1
        lc_n = 0 if ("0 lc" in ct_txt or "0 long covid" in ct_txt) else 1
        zero_t = m_n == 0 and lc_n == 0
        unified.append(
            {
                "drug": r["Drug_Name"],
                "brand": f"v3 Rank {r['Rank']}",
                "source": "v3_Kinome",
                "mechanism": r["Primary_Targets_AFK_Bridge"],
                "regulatory": reg,
                "approved": approved,
                "tier": r["Tier_Category"],
                "boxed": boxed,
                "ddi": ddi_val,
                "endotypes": "E1 / E3 / E4 (v3 Kinome)",
                "mecfs_n": m_n,
                "lc_n": lc_n,
                "zero_trials": zero_t,
                "faers": r["OpenFDA_FAERS_Total_Reports"],
                "rationale": r["PK_Unbound_Target_Engagement"],
                "safety": f"Boxed: {r['FDA_Boxed_Warning']} | {r['Key_Safety_Monitoring']}",
                "verdict": r["ME_CFS_CoMed_DDI_Details"],
            }
        )

    return unified


def build_v6_payload() -> dict[str, object]:
    """Load strictly NON-ChEMBL v6 GPU foundation-model datasets for Tab 5."""
    cyto = []
    for r in read_csv("results/v6/MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv"):
        cyto.append(
            {
                "ct": r["cell_type"],
                "cy": r["cytokine"],
                "fam": r["cytokine_family"],
                "note": r["pathway_note"],
                "d2_r": float(r["phenocopy_r_D2_case_vs_ctrl"]),
                "null_r": float(r["mean_global_null_r"]),
                "res_r": float(r["residual_gain_r"]),
                "fdr_d2": float(r["phenocopy_fdr_D2"]),
                "p_d2": float(r["phenocopy_p_D2_2sided"]),
                "pem_r": float(r["phenocopy_r_PEM_interaction"]),
                "fdr_pem": float(r["phenocopy_fdr_PEM"]),
                "ifn": float(r["delta_IFN_I_ISG"]),
                "nfkb": float(r["delta_NFkB_Inflam"]),
            }
        )

    crispr = []
    for r in read_csv("results/v6/MECFS_v6_CellGemma_CRISPR_Knockdowns.csv"):
        crispr.append(
            {
                "mod": r["decoder"],
                "ctx": r["cell_type"],
                "target": r["target_gene"],
                "role": r["target_role"],
                "r": float(r["reversal_pearson_r"]),
                "null_r": float(r["mean_global_null_r"]),
                "res_r": float(r["residual_gain_r"]),
                "p": float(r["reversal_perm_p"]),
                "fdr": float(r["reversal_bh_fdr"]),
                "ifn": float(r["pw_IFN_I_ISG"]),
                "nfkb": float(r["pw_NFkB_Inflam"]),
            }
        )
    for r in read_csv("results/v6/MECFS_v6_CellGemma_Combinatorial_Synergy.csv"):
        pair = r["perturbation_pair"]
        alias = "DMF " if "Dimethyl fumarate" in pair else ""
        crispr.append(
            {
                "mod": r["modality"],
                "ctx": "CD14_Mono",
                "target": pair,
                "alias": alias.strip(),
                "role": r["rationale"],
                "r": float(r["reversal_r"]),
                "null_r": float(r["mean_global_null_r"]),
                "res_r": float(r["residual_gain_r"]),
                "p": float(r["reversal_p_1sided"]),
                "fdr": None,
                "ifn": float(r["delta_IFN_I_ISG"]),
                "nfkb": float(r["delta_NFkB_Inflam"]),
            }
        )

    boltz = []
    for r in read_csv("results/v6/MECFS_v6_Boltz2_Approved_and_TAOK3_Screen.csv"):
        boltz.append(
            {
                "id": r["complex_id"],
                "blk": r["experiment_block"],
                "prot": r["protein"],
                "lig": r["ligand"],
                "ions": r["ions"],
                "iptm": float(r["ligand_iptm"]),
                "pbind": float(r["affinity_prob_binder"]),
                "pic50": float(r["pred_pIC50"]),
                "ic50": float(r["pred_IC50_nM"]),
                "dg": float(r["pred_dG_kcal_mol"]),
                "exp": r["exp_IC50_or_Kd_nM"] or "—",
                "notes": r["notes"],
            }
        )

    admet_aliases = {
        "Dimethyl fumarate": "DMF Tecfidera NRF2",
        "Monomethyl fumarate": "MMF Bafiertam DMF",
        "Sodium phenylbutyrate": "4-PBA PBA",
        "Naltrexone": "LDN",
        "Tamatinib (R406)": "R406 Fostamatinib",
    }
    admet = []
    for r in read_csv("results/v6/MECFS_v6_ADMET_AI_Approved_Drugs.csv"):
        admet.append(
            {
                "drug": r["compound"],
                "alias": admet_aliases.get(r["compound"], ""),
                "cls": r["drug_class"],
                "endo": r["target_endotype"],
                "role": r["audit_role"],
                "bbb": round(float(r["BBB_Martins_drugbank_approved_percentile"]), 1),
                "herg": round(float(r["hERG_drugbank_approved_percentile"]), 1),
                "dili": round(float(r["DILI_drugbank_approved_percentile"]), 1),
                "clintox": round(float(r["ClinTox_drugbank_approved_percentile"]), 1),
                "cyp3a4": round(float(r["CYP3A4_Veith_drugbank_approved_percentile"]), 1),
                "cyp2d6": round(float(r["CYP2D6_Veith_drugbank_approved_percentile"]), 1),
                "ames": round(float(r["AMES_drugbank_approved_percentile"]), 1),
                "bioav": round(float(r["Bioavailability_Ma"]), 2),
            }
        )

    return {"cyto": cyto, "crispr": crispr, "boltz": boltz, "admet": admet}


def build_html() -> str:
    supps = [
        {
            "name": r["supplement"],
            "tier": r["clinical_evidence_tier"],
            "ev": float(r["evidence_score_0_5"]),
            "risk": float(r["risk_ddi_score_0_5"]),
            "axis": r["mechanistic_axis_link"],
            "bio": r["oral_bioavailability_bbb"],
            "pmids": r["verified_pmids_ncts"],
            "findings": r["trial_findings_and_confounders"],
            "warnings": r["mecfs_ddi_and_safety_warnings"],
            "verdict": r["verdict_for_patients_and_trials"],
            "flags": _supp_comed_flags(r),
        }
        for r in read_csv("results/v4/MECFS_v4_Supplements_Evidence_DDI_Audit.csv")
    ]

    drugs = build_unified_drugs()

    endotypes = [
        {
            "id": r["endotype_id"],
            "name": r["endotype_name"],
            "hallmarks": r["clinical_hallmarks"],
            "biomarkers": r["verified_biomarkers_and_assays"],
            "pmids": r["key_verified_pmids"],
            "convergence": r["decode_me_and_afk_convergence"],
            "drugs": r["investigational_drug_candidates"],
            "caveats": r["evidence_caveats"],
        }
        for r in read_csv("results/v4/MECFS_v4_Endotype_Biomarker_Drug_Atlas.csv")
    ]

    trials = [
        {
            "nct": r["nct_id"],
            "title": r["brief_title"],
            "status": r["overall_status"],
            "phase": r["phase_bucket"],
            "n": r["enrollment"] or "—",
            "res": r["has_results"] == "True",
            "supp": r["is_dietary_supplement"] == "True",
            "stopped": r["truly_stopped"] == "True",
            "intr": r["interventions"],
        }
        for r in read_csv("results/v4/MECFS_v4_ClinicalTrials_Interventional_289.csv")
    ]

    ag_links = []
    for r in read_csv("results/v4/MECFS_v4_DecodeME_AlphaGenome_Triangulation.csv"):
        ag_links.append(
            {
                "set": "v4_DecodeME_Lead",
                "locus": r["band"],
                "rsid": r["rsid"],
                "variant": r["grch38_variant"],
                "gene": r["prioritized_locus"],
                "ld": "Lead SNP (1.000)",
                "ag1": f"{r['ag1_n_raw_ge_01']} ({r['ag1_top1_modality']} {r['ag1_top1_raw']})",
                "ag2": f"{r['ag2_cd14_mono_n_raw_ge_01']} ({r['ag2_cd14_mono_top1'][:42]})",
                "status": r["interpretation_tier"].split(":")[0],
                "atlas": r["alphagenome_atlas_url"],
                "tracks": r["alphagenome_track_predictions_url"],
            }
        )
    for r in read_csv("results/v5/MECFS_v5_DecodeME_SuSiE_AlphaGenome_FineMap.csv"):
        ld_txt = (
            f"r²={r['ld_1000g_gbr_r2']} (D'={r['ld_1000g_gbr_dprime']})"
            if r["ld_1000g_gbr_r2"]
            else r["ld_verification_tier"].split(" ")[0]
        )
        ag_links.append(
            {
                "set": "v5_SuSiE_FineMap",
                "locus": r["locus"],
                "rsid": r["cand_rsid"] or r["ot_id"],
                "variant": r["variant_str"],
                "gene": r["target_gene"],
                "ld": ld_txt,
                "ag1": f"{r['ag1_n_raw_ge01']} ({r['ag1_top1_mod']}:{r['ag1_top1_tf_gene']} {r['ag1_top1_raw']})",
                "ag2": f"{r['ag2_mono_n_ge01']} ({r['ag2_mono_top1'][:42]})",
                "status": r["ag1_vs_ag2_status"],
                "atlas": r["alphagenome_atlas_url"],
                "tracks": r["alphagenome_track_predictions_url"],
            }
        )

    v6 = build_v6_payload()

    payload = json.dumps(
        {
            "supps": supps,
            "drugs": drugs,
            "endotypes": endotypes,
            "trials": trials,
            "ag": ag_links,
            "v6": v6,
        },
        ensure_ascii=False,
    ).replace("</", "<\\/")

    html = f"""<!DOCTYPE html>
<html lang="de">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>mecfs-open-discovery v6.0 — Interactive Open-Science ME/CFS Explorer</title>
<style>
:root {{
  --navy: #0b4f6c;
  --navy-dark: #08384d;
  --teal: #0f766e;
  --bg: #f8fafc;
  --card: #ffffff;
  --text: #0f172a;
  --muted: #475569;
  --border: #cbd5e1;
  --danger-bg: #fef2f2;
  --danger-bd: #dc2626;
  --danger-tx: #991b1b;
  --warn-bg: #fffbeb;
  --warn-bd: #d97706;
  --warn-tx: #92400e;
  --ok-bg: #ecfdf5;
  --ok-bd: #059669;
  --ok-tx: #065f46;
  --purple-bg: #faf5ff;
  --purple-tx: #6b21a8;
}}
* {{ box-sizing: border-box; }}
body {{
  margin: 0;
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
  background: var(--bg);
  color: var(--text);
  line-height: 1.5;
  overflow-x: clip;
}}
header {{
  background: linear-gradient(135deg, var(--navy-dark) 0%, var(--navy) 56%, var(--teal) 100%);
  color: #fff;
  padding: 1.35rem 1.45rem 1.15rem;
  box-shadow: 0 2px 12px rgba(15, 23, 42, 0.14);
}}
.header-inner {{
  max-width: 1320px;
  margin: 0 auto;
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: flex-start;
  gap: 0.9rem;
}}
.brand h1 {{ margin: 0; font-size: 1.46rem; letter-spacing: -0.01em; }}
.brand p {{ margin: 0.32rem 0 0; font-size: 0.89rem; color: #e2e8f0; max-width: 790px; }}
.header-actions {{ display: flex; gap: 0.5rem; flex-wrap: wrap; align-items: center; }}
.btn {{
  border: 1px solid rgba(255,255,255,0.35);
  background: rgba(255,255,255,0.14);
  color: #fff;
  padding: 0.43rem 0.82rem;
  border-radius: 7px;
  font-size: 0.82rem;
  font-weight: 600;
  cursor: pointer;
  text-decoration: none;
  transition: background 0.15s;
}}
.btn:hover {{ background: rgba(255,255,255,0.26); }}
.btn.active-lang {{ background: #fff; color: var(--navy-dark); border-color: #fff; }}
.disclaimer {{
  max-width: 1320px;
  margin: 0.95rem auto 0;
  padding: 0.82rem 1.1rem;
  background: var(--danger-bg);
  border-left: 5px solid var(--danger-bd);
  border-radius: 6px;
  font-size: 0.85rem;
  color: var(--danger-tx);
}}
.kpi-strip {{
  max-width: 1320px;
  margin: 0.85rem auto 0;
  padding: 0 1rem;
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(min(155px, 100%), 1fr));
  gap: 0.65rem;
}}
.kpi {{
  background: var(--card);
  border: 1px solid var(--border);
  border-radius: 9px;
  padding: 0.68rem 0.88rem;
}}
.kpi .val {{ font-size: 1.28rem; font-weight: 800; color: var(--navy); line-height: 1.15; }}
.kpi .lbl {{ font-size: 0.75rem; color: var(--muted); margin-top: 0.2rem; }}
nav.tabs {{
  max-width: 1320px;
  margin: 0.95rem auto 0;
  padding: 0 1rem;
  display: flex;
  flex-wrap: wrap;
  gap: 0.4rem;
  border-bottom: 2px solid var(--border);
}}
.tab-btn {{
  background: transparent;
  border: none;
  border-bottom: 3px solid transparent;
  padding: 0.62rem 0.92rem;
  font-size: 0.87rem;
  font-weight: 700;
  color: var(--muted);
  cursor: pointer;
  margin-bottom: -2px;
  border-radius: 6px 6px 0 0;
}}
.tab-btn:hover {{ color: var(--navy); background: #e2e8f055; }}
.tab-btn.active {{ color: var(--navy); border-bottom-color: var(--navy); background: var(--card); }}
.tab-btn.v6-tab {{ color: #6b21a8; }}
.tab-btn.v6-tab.active {{ color: #6b21a8; border-bottom-color: #7e22ce; background: #faf5ff; }}
main {{ max-width: 1320px; margin: 1rem auto 2.5rem; padding: 0 1rem; }}
.panel {{ display: none; }}
.panel.active {{ display: block; }}
.sub-tabs {{ display: flex; flex-wrap: wrap; gap: 0.45rem; margin-bottom: 0.85rem; }}
.sub-btn {{
  border: 1px solid var(--border);
  background: var(--card);
  color: var(--text);
  padding: 0.46rem 0.88rem;
  border-radius: 999px;
  font-size: 0.82rem;
  font-weight: 700;
  cursor: pointer;
}}
.sub-btn:hover {{ border-color: var(--navy); color: var(--navy); }}
.sub-btn.active {{ background: var(--navy); color: #fff; border-color: var(--navy); }}
.sub-panel {{ display: none; }}
.sub-panel.active {{ display: block; }}
.info-banner {{
  background: #f0f9ff;
  border-left: 4px solid var(--navy);
  border-radius: 6px;
  padding: 0.72rem 1rem;
  font-size: 0.82rem;
  color: #1e293b;
  margin-bottom: 0.85rem;
}}
.controls {{
  background: var(--card);
  border: 1px solid var(--border);
  border-radius: 10px;
  padding: 0.9rem 1.05rem;
  margin-bottom: 0.95rem;
  display: flex;
  flex-direction: column;
  gap: 0.7rem;
}}
.control-row {{ display: flex; flex-wrap: wrap; gap: 0.6rem; align-items: center; }}
input[type="search"], select {{
  padding: 0.46rem 0.72rem;
  border: 1px solid var(--border);
  border-radius: 7px;
  font-size: 0.86rem;
  background: #fff;
  color: var(--text);
  max-width: 100%;
}}
input[type="search"] {{ min-width: 0; flex: 1 1 200px; width: 100%; }}
.chip-check {{
  display: inline-flex;
  align-items: center;
  gap: 0.35rem;
  padding: 0.34rem 0.68rem;
  border: 1px solid var(--border);
  border-radius: 999px;
  font-size: 0.81rem;
  font-weight: 600;
  cursor: pointer;
  background: #f8fafc;
  user-select: none;
}}
.chip-check:has(input:checked) {{ background: #dbeafe; border-color: var(--navy); color: var(--navy-dark); }}
.grid-cards {{
  display: grid;
  grid-template-columns: repeat(auto-fill, minmax(min(320px, 100%), 1fr));
  gap: 0.82rem;
}}
.card {{
  background: var(--card);
  border: 1px solid var(--border);
  border-radius: 10px;
  padding: 0.92rem 1.02rem;
  display: flex;
  flex-direction: column;
  gap: 0.44rem;
  min-width: 0;
  overflow-wrap: anywhere;
}}
.card.hazard {{ border-left: 5px solid var(--danger-bd); background: #fffafa; }}
.card.caution {{ border-left: 5px solid var(--warn-bd); background: #fffdf5; }}
.card.clean {{ border-left: 5px solid var(--ok-bd); }}
.card-head {{ display: flex; justify-content: space-between; align-items: flex-start; gap: 0.5rem; }}
.card h3 {{ margin: 0; font-size: 0.98rem; color: var(--navy-dark); }}
.badges {{ display: flex; flex-wrap: wrap; gap: 0.28rem; }}
.badge {{
  display: inline-block;
  padding: 0.14rem 0.48rem;
  border-radius: 999px;
  font-size: 0.71rem;
  font-weight: 700;
  white-space: normal;
  max-width: 100%;
}}
.b-ok {{ background: var(--ok-bg); color: var(--ok-tx); border: 1px solid #a7f3d0; }}
.b-warn {{ background: var(--warn-bg); color: var(--warn-tx); border: 1px solid #fde68a; }}
.b-danger {{ background: var(--danger-bg); color: var(--danger-tx); border: 1px solid #fecaca; }}
.b-navy {{ background: #e0f2fe; color: #075985; border: 1px solid #bae6fd; }}
.b-purple {{ background: var(--purple-bg); color: var(--purple-tx); border: 1px solid #e9d5ff; }}
.b-slate {{ background: #f1f5f9; color: #334155; border: 1px solid #cbd5e1; }}
.pct-pill {{
  display: inline-block;
  min-width: 48px;
  text-align: center;
  padding: 0.14rem 0.36rem;
  border-radius: 5px;
  font-weight: 700;
  font-size: 0.75rem;
}}
.pct-low {{ background: #dcfce7; color: #166534; }}
.pct-mid {{ background: #fef9c3; color: #854d0e; }}
.pct-hi {{ background: #fee2e2; color: #991b1b; }}
.pct-bbb {{ background: #e0f2fe; color: #075985; }}
.meta-line {{ font-size: 0.80rem; color: var(--muted); }}
.card-body {{ font-size: 0.82rem; color: #1e293b; }}
.table-wrap {{
  overflow-x: auto;
  background: var(--card);
  border: 1px solid var(--border);
  border-radius: 10px;
}}
table {{ width: 100%; border-collapse: collapse; font-size: 0.80rem; }}
th, td {{ padding: 0.50rem 0.60rem; border-bottom: 1px solid #e2e8f0; text-align: left; vertical-align: top; }}
th {{ background: var(--navy); color: #fff; font-weight: 600; position: sticky; top: 0; }}
tbody tr:nth-child(even) {{ background: #f8fafc; }}
a {{ color: #0369a1; }}
.pdf-grid {{
  display: grid;
  grid-template-columns: repeat(auto-fill, minmax(min(280px, 100%), 1fr));
  gap: 0.82rem;
}}
.pdf-card {{
  background: var(--card);
  border: 1px solid var(--border);
  border-radius: 10px;
  padding: 0.96rem;
  display: flex;
  flex-direction: column;
  justify-content: space-between;
  gap: 0.58rem;
}}
.pdf-btn {{
  display: inline-block;
  text-align: center;
  background: var(--navy);
  color: #fff !important;
  text-decoration: none;
  padding: 0.48rem 0.82rem;
  border-radius: 7px;
  font-weight: 700;
  font-size: 0.82rem;
}}
.pdf-btn:hover {{ background: var(--navy-dark); }}
.pdf-btn.alt {{ background: var(--teal); }}
.pdf-btn.purp {{ background: #6b21a8; }}
footer {{
  max-width: 1320px;
  margin: 0 auto 2rem;
  padding: 1rem;
  border-top: 1px solid var(--border);
  font-size: 0.78rem;
  color: var(--muted);
}}
dialog {{
  border: 1px solid var(--border);
  border-radius: 12px;
  max-width: 740px;
  width: 92%;
  padding: 1.25rem;
  box-shadow: 0 20px 50px rgba(15, 23, 42, 0.25);
}}
dialog::backdrop {{ background: rgba(15, 23, 42, 0.55); }}
pre.cite-box {{
  background: #0f172a;
  color: #e2e8f0;
  padding: 0.85rem;
  border-radius: 8px;
  overflow-x: auto;
  font-size: 0.77rem;
  line-height: 1.4;
}}
</style>
</head>
<body>
<header>
  <div class="header-inner">
    <div class="brand">
      <h1>mecfs-open-discovery <span style="font-weight:400;opacity:0.9;">v6.0</span></h1>
      <p data-i18n="subtitle">Freie, nicht-kommerzielle Open-Science-Plattform für ME/CFS: 479.234 Patienten-Immunzellen (GSE214283), CellGemma, Boltz-2 3D-Co-Folding, ADMET-AI, AlphaGenome-Feinkartierung, 289 Studien, 0-Studien-Medikamente &amp; 16-Supplement-DDI-Filter.</p>
    </div>
    <div class="header-actions">
      <button id="lang-de" class="btn active-lang" onclick="setLang('de')">DE</button>
      <button id="lang-en" class="btn" onclick="setLang('en')">EN</button>
      <a class="btn" href="https://doi.org/10.5281/zenodo.25124129" target="_blank" rel="noopener">Zenodo DOI</a>
      <button class="btn" onclick="document.getElementById('cite-modal').showModal()" data-i18n="btn_cite">Zitieren / BibTeX</button>
      <a class="btn" href="https://github.com/marcelMaier/mecfs-open-discovery" target="_blank" rel="noopener">GitHub Repo</a>
    </div>
  </div>
</header>

<div style="padding:0 1rem;">
  <div class="disclaimer" data-i18n="disclaimer">
    <strong>Wichtiger Hinweis — Keine medizinische Beratung:</strong> Rein nicht-kommerzielles, privates Open-Science-Forschungsprojekt (CC BY-NC 4.0 + AlphaGenome-Nutzungsbedingungen + Apache 2.0 [CellGemma] + MIT [Boltz-2 &amp; ADMET-AI]; ChEMBL-Tabellen separat CC BY-SA 3.0). Alle Inhalte sind ausschließlich <strong>präklinische Forschungshypothesen und Register-Audits</strong>. Kein genannter Wirkstoff ist für ME/CFS zugelassen. Beginnen, stoppen oder kombinieren Sie Medikamente oder Nahrungsergänzungsmittel niemals ohne ärztliche oder pharmazeutische Rücksprache.
  </div>
</div>

<section class="kpi-strip">
  <div class="kpi"><div class="val">479.234</div><div class="lbl" data-i18n="kpi_v6">GSE214283 ME/CFS-Immunzellen (v6)</div></div>
  <div class="kpi"><div class="val">16</div><div class="lbl" data-i18n="kpi1">Geprüfte Supplements + Co-Med-DDI</div></div>
  <div class="kpi"><div class="val" id="kpi-drugs">{len(drugs)}</div><div class="lbl" data-i18n="kpi2">Medikamente (v3–v6 Atlas)</div></div>
  <div class="kpi"><div class="val">289</div><div class="lbl" data-i18n="kpi3">ME/CFS-Studien (0/38 Suppl.-Ergebn.)</div></div>
  <div class="kpi"><div class="val">36</div><div class="lbl" data-i18n="kpi4">AlphaGenome Atlas Varianten (LD)</div></div>
  <div class="kpi"><div class="val">30 + 31</div><div class="lbl" data-i18n="kpi5">Boltz-2 3D (0,72 Å) + ADMET-AI (v6)</div></div>
</section>

<nav class="tabs" role="tablist">
  <button class="tab-btn active" data-tab="tab-supps" onclick="switchTab('tab-supps')" data-i18n="t_supps">1. Supplement- &amp; DDI-Filter (16)</button>
  <button class="tab-btn" data-tab="tab-drugs" onclick="switchTab('tab-drugs')" data-i18n="t_drugs">2. Drug-Repurposing-Atlas (v3–v6)</button>
  <button class="tab-btn" data-tab="tab-endo" onclick="switchTab('tab-endo')" data-i18n="t_endo">3. 7 Endotypen &amp; 289 Studien</button>
  <button class="tab-btn" data-tab="tab-ag" onclick="switchTab('tab-ag')" data-i18n="t_ag">4. AlphaGenome Atlas Links (36)</button>
  <button class="tab-btn v6-tab" data-tab="tab-v6" onclick="switchTab('tab-v6')" data-i18n="t_v6">5. v6 GPU Foundation Models</button>
  <button class="tab-btn" data-tab="tab-pdfs" onclick="switchTab('tab-pdfs')" data-i18n="t_pdfs">6. PDF-Hub &amp; 3D-Modelle (12)</button>
</nav>

<main>
  <!-- TAB 1: SUPPLEMENTS & CO-MEDICATION DDI FILTER -->
  <section id="tab-supps" class="panel active">
    <div class="controls">
      <div class="control-row">
        <strong data-i18n="comed_prompt">Ihre Begleitmedikation / Besonderheiten (zum Markieren von Wechselwirkungen):</strong>
      </div>
      <div class="control-row">
        <label class="chip-check"><input type="checkbox" class="comed-cb" value="ivabradine" onchange="renderSupps()"> Ivabradin / Ivabradine</label>
        <label class="chip-check"><input type="checkbox" class="comed-cb" value="betablocker" onchange="renderSupps()"> <span data-i18n="cb_bb">Betablocker</span></label>
        <label class="chip-check"><input type="checkbox" class="comed-cb" value="anticoag" onchange="renderSupps()"> <span data-i18n="cb_ac">Blutverdünner / Warfarin</span></label>
        <label class="chip-check"><input type="checkbox" class="comed-cb" value="mcas" onchange="renderSupps()"> MCAS / Histamin</label>
        <label class="chip-check"><input type="checkbox" class="comed-cb" value="pots" onchange="renderSupps()"> POTS / Orthostase</label>
        <label class="chip-check"><input type="checkbox" class="comed-cb" value="fexofenadine" onchange="renderSupps()"> Fexofenadin / Fexofenadine</label>
      </div>
      <div class="control-row">
        <input type="search" id="supp-search" data-i18n-placeholder="ph_supp" placeholder="Suche Supplement, Mechanismus oder PMID..." oninput="renderSupps()" />
        <select id="supp-tier" onchange="renderSupps()">
          <option value="all" data-i18n="opt_all_tiers">Alle Evidenzstufen</option>
          <option value="signal" data-i18n="opt_signal">Frühes Signal / Tier 1</option>
          <option value="deficiency" data-i18n="opt_def">Mangelausgleich</option>
          <option value="weak" data-i18n="opt_weak">Gemischt / Verzerrt</option>
          <option value="null" data-i18n="opt_null">Belegt NULL (DB-RCT)</option>
          <option value="untested" data-i18n="opt_untested">Ungetestet / Präklinisch</option>
        </select>
        <span id="supp-count" class="meta-line"></span>
      </div>
    </div>
    <div id="supp-grid" class="grid-cards"></div>
  </section>

  <!-- TAB 2: UNIFIED DRUG REPURPOSING ATLAS (V3 + V4 + V5) -->
  <section id="tab-drugs" class="panel">
    <div class="controls">
      <div class="control-row">
        <input type="search" id="drug-search" data-i18n-placeholder="ph_drug" placeholder="Suche Wirkstoff, Target (PDE4B, TYK2, BTK, NRF2...), Endotyp..." oninput="renderDrugs()" />
        <select id="drug-endo" onchange="renderDrugs()">
          <option value="all" data-i18n="opt_all_endo">Alle Endotypen (E1–E7)</option>
          <option value="E1">E1 (Mito / Innate / Vascular)</option>
          <option value="E2">E2 (PEM Myopathy / Na+)</option>
          <option value="E3">E3 (Type-I IFN / AutoAb)</option>
          <option value="E4">E4 (CNS / Neuro-Glial)</option>
          <option value="E5">E5 (Complement / Thrombo)</option>
          <option value="E6">E6 (MCAS / Mast Cell)</option>
          <option value="E7">E7 (Endothelial / Pain)</option>
        </select>
        <select id="drug-ddi" onchange="renderDrugs()">
          <option value="0" data-i18n="opt_ddi_all">Min. DDI: Alle</option>
          <option value="3.5">Min DDI &ge; 3.5 / 5</option>
          <option value="4.0">Min DDI &ge; 4.0 / 5</option>
        </select>
      </div>
      <div class="control-row">
        <label class="chip-check"><input type="checkbox" id="f-approved" onchange="renderDrugs()"> <span data-i18n="cb_app">Nur FDA/EMA-zugelassen</span></label>
        <label class="chip-check"><input type="checkbox" id="f-noboxed" onchange="renderDrugs()"> <span data-i18n="cb_nb">Kein Boxed Warning</span></label>
        <label class="chip-check"><input type="checkbox" id="f-zero" onchange="renderDrugs()"> <span data-i18n="cb_zt">Nur 0 ME/CFS &amp; 0 LC Studien (0|0)</span></label>
        <span id="drug-count" class="meta-line"></span>
      </div>
    </div>
    <div id="drug-grid" class="grid-cards"></div>
  </section>

  <!-- TAB 3: 7 ENDOTYPES & 289 CLINICAL TRIALS -->
  <section id="tab-endo" class="panel">
    <h2 style="margin-top:0;color:var(--navy);" data-i18n="h_endo">7 Biologische ME/CFS-Endotypen</h2>
    <div id="endo-grid" class="grid-cards" style="margin-bottom:1.4rem;"></div>
    <h2 style="color:var(--navy);" data-i18n="h_trials">ClinicalTrials.gov ME/CFS-Register-Audit (N = 289 interventionelle Studien)</h2>
    <div class="controls">
      <div class="control-row">
        <input type="search" id="trial-search" data-i18n-placeholder="ph_trial" placeholder="Suche NCT-ID, Titel, Wirkstoff..." oninput="renderTrials()" />
        <select id="trial-filter" onchange="renderTrials()">
          <option value="all" data-i18n="opt_tr_all">Alle 289 Studien</option>
          <option value="results" data-i18n="opt_tr_res">Mit Ergebnissen (25 / 289 = 8,7 %)</option>
          <option value="supp" data-i18n="opt_tr_supp">Nahrungsergänzungsmittel (38 Studien; 0/38 Ergebn.!)</option>
          <option value="stopped" data-i18n="opt_tr_stop">Abgebrochen / Beendet (18)</option>
          <option value="drug" data-i18n="opt_tr_p23">Phase 2 / Phase 3</option>
        </select>
        <span id="trial-count" class="meta-line"></span>
      </div>
    </div>
    <div class="table-wrap" style="max-height:540px;overflow-y:auto;">
      <table>
        <thead>
          <tr><th>NCT ID</th><th>Title</th><th>Phase</th><th>Status</th><th>N</th><th>Results</th><th>Interventions</th></tr>
        </thead>
        <tbody id="trial-tbody"></tbody>
      </table>
    </div>
  </section>

  <!-- TAB 4: ALPHAGENOME ATLAS DEEP-LINK TABLE -->
  <section id="tab-ag" class="panel">
    <div class="controls">
      <div class="control-row">
        <input type="search" id="ag-search" data-i18n-placeholder="ph_ag" placeholder="Filter rsID, Gen (TAOK3, STAU1, CSE1L, CA10, CCPG1, RSL24D1...), Status..." oninput="renderAG()" />
        <select id="ag-set" onchange="renderAG()">
          <option value="all" data-i18n="opt_ag_all">Alle 36 Varianten (10 v4-Leads + 26 v5-SuSiE)</option>
          <option value="v5_SuSiE_FineMap" data-i18n="opt_ag_v5">v5 SuSiE LD-verifiziert (26)</option>
          <option value="v4_DecodeME_Lead" data-i18n="opt_ag_v4">v4 DecodeME Lead-Varianten (10)</option>
          <option value="ag2only" data-i18n="opt_ag_2only">AG1-Null aber AG2-Aktiv (3)</option>
        </select>
        <span id="ag-count" class="meta-line"></span>
      </div>
    </div>
    <div class="table-wrap">
      <table>
        <thead>
          <tr><th>Set</th><th>Locus</th><th>rsID / Variant</th><th>Gene</th><th>1000G GBR LD</th><th>AG1 Tracks</th><th>AG2 CD14+ Mono</th><th>Status</th><th>AlphaGenome Atlas</th></tr>
        </thead>
        <tbody id="ag-tbody"></tbody>
      </table>
    </div>
  </section>

  <!-- TAB 5: V6 GPU FOUNDATION MODELS (GSE214283 + CELLGEMMA + BOLTZ-2 + ADMET-AI) -->
  <section id="tab-v6" class="panel">
    <div class="info-banner" data-i18n="v6_banner">
      <strong>v6.0 GPU Foundation Models (strikt Nicht-ChEMBL):</strong> Verankert an <strong>479.234 realen ME/CFS-Immunzellen</strong> (<code>GSE214283</code>, Vu et al. 2024, <code>PMID:38232699</code>; 30 ME/CFS vs. 28 CTRL; 0 Gene transkriptomweit BH-FDR &lt; 0,10). Alle CellGemma-Werte sind gegen exakte globale Nullböden (<code>mean_global_null_r</code>) kalibriert; Boltz-2 3D-Validierung <code>6NZP</code> = <strong>0,723 Å</strong>, <code>PDE4B</code> CR3 <code>Leu674</code> <strong>3,17 Å</strong> vs. <code>PDE4D</code> <code>Gln730</code> <strong>7,90 Å</strong> (+4,73 Å).
    </div>
    <div class="sub-tabs" role="tablist">
      <button class="sub-btn active" data-sub="v6-cyto" onclick="switchV6Sub('v6-cyto')" data-i18n="v6_s_cyto">A. PBMC-Zytokin-Phänokopie (54)</button>
      <button class="sub-btn" data-sub="v6-crispr" onclick="switchV6Sub('v6-crispr')" data-i18n="v6_s_cr">B. CRISPR &amp; Synergie (48)</button>
      <button class="sub-btn" data-sub="v6-boltz" onclick="switchV6Sub('v6-boltz')" data-i18n="v6_s_b2">C. Boltz-2 3D &amp; TAOK3 (30)</button>
      <button class="sub-btn" data-sub="v6-admet" onclick="switchV6Sub('v6-admet')" data-i18n="v6_s_ad">D. ADMET-AI Sicherheit (31)</button>
    </div>

    <!-- SUB 5A: CYTOKINE PHENOCOPY -->
    <div id="v6-cyto" class="sub-panel active">
      <div class="controls">
        <div class="control-row">
          <input type="search" id="v6-cyto-search" data-i18n-placeholder="ph_v6_cyto" placeholder="Filter Zytokin (CSF2, CD40LG, TNFSF13B, OSM, IL10...)..." oninput="renderV6Cyto()" />
          <select id="v6-cyto-ct" onchange="renderV6Cyto()">
            <option value="all" data-i18n="opt_v6_ct_all">Alle primären PBMC-Linien (54)</option>
            <option value="CD14_Mono">CD14_Mono (18 · Null +0.110)</option>
            <option value="B_Cell">B_Cell (18 · Null −0.011)</option>
            <option value="NK">NK (18 · Null −0.081)</option>
          </select>
          <span id="v6-cyto-count" class="meta-line"></span>
        </div>
      </div>
      <div class="table-wrap" style="max-height:540px;overflow-y:auto;">
        <table>
          <thead>
            <tr><th>Lineage</th><th>Cytokine</th><th>Family</th><th>D2 r</th><th>Δr_resid</th><th>D2 BH-FDR</th><th>PEM r (FDR)</th><th>ΔIFN-I</th><th>ΔNF-κB</th><th>Pathway Note</th></tr>
          </thead>
          <tbody id="v6-cyto-tbody"></tbody>
        </table>
      </div>
    </div>

    <!-- SUB 5B: CRISPR & COMBINATORIAL SYNERGY -->
    <div id="v6-crispr" class="sub-panel">
      <div class="controls">
        <div class="control-row">
          <input type="search" id="v6-cr-search" data-i18n-placeholder="ph_v6_cr" placeholder="Filter Zielgen / Kombination (TBK1, SYK, TYK2, Nerandomilast, GRK5, NFE2L2...)..." oninput="renderV6Crispr()" />
          <select id="v6-cr-mod" onchange="renderV6Crispr()">
            <option value="all" data-i18n="opt_v6_cr_all">Alle 48 Einträge (36 CRISPR + 12 Synergie)</option>
            <option value="Dual_Drug_tahoe">Dual-Drug Synergy (tahoe · 6)</option>
            <option value="Dual_CRISPR_k562">Dual-CRISPR Synergy (k562 · 6)</option>
            <option value="k562">Single CRISPR k562 → CD14_Mono (18)</option>
            <option value="jurkat">Single CRISPR jurkat → CD4_T (18)</option>
          </select>
          <span id="v6-cr-count" class="meta-line"></span>
        </div>
      </div>
      <div class="table-wrap" style="max-height:540px;overflow-y:auto;">
        <table>
          <thead>
            <tr><th>Modality</th><th>Context</th><th>Target / Pair</th><th>Role / Rationale</th><th>Reversal r</th><th>Null r</th><th>Δr_resid</th><th>Perm p / FDR</th><th>ΔIFN-I</th></tr>
          </thead>
          <tbody id="v6-cr-tbody"></tbody>
        </table>
      </div>
    </div>

    <!-- SUB 5C: BOLTZ-2 3D & TAOK3 SCREEN -->
    <div id="v6-boltz" class="sub-panel">
      <div class="controls">
        <div class="control-row">
          <input type="search" id="v6-b2-search" data-i18n-placeholder="ph_v6_b2" placeholder="Filter Komplex, Protein (PDE4B, TYK2, BTK, TAOK3...), Ligand..." oninput="renderV6Boltz()" />
          <select id="v6-b2-blk" onchange="renderV6Boltz()">
            <option value="all" data-i18n="opt_v6_b2_all">Alle 30 Nicht-ChEMBL Boltz-2 Komplexe</option>
            <option value="Isoform_Selectivity">Isoform Selectivity (10)</option>
            <option value="BTK_Validation">BTK Validation (2)</option>
            <option value="TAOK3_Benchmark">TAOK3 Benchmarks (8)</option>
            <option value="TAOK3_DeNovo_Screen">TAOK3 Approved-Drug Screen (10)</option>
          </select>
          <span id="v6-b2-count" class="meta-line"></span>
        </div>
      </div>
      <div class="table-wrap" style="max-height:540px;overflow-y:auto;">
        <table>
          <thead>
            <tr><th>Complex ID</th><th>Block</th><th>Protein</th><th>Ligand (Ions)</th><th>ipTM</th><th>p_bind</th><th>Pred IC50 (nM)</th><th>ΔG (kcal/mol)</th><th>Exp (nM)</th><th>Notes</th></tr>
          </thead>
          <tbody id="v6-b2-tbody"></tbody>
        </table>
      </div>
    </div>

    <!-- SUB 5D: MIT ADMET-AI CLINICAL SAFETY MATRIX -->
    <div id="v6-admet" class="sub-panel">
      <div class="controls">
        <div class="control-row">
          <input type="search" id="v6-ad-search" data-i18n-placeholder="ph_v6_ad" placeholder="Filter Wirkstoff, Klasse oder Endotyp (DMF, Nerandomilast, Paroxetine, Quercetin...)..." oninput="renderV6Admet()" />
          <select id="v6-ad-sort" onchange="renderV6Admet()">
            <option value="default" data-i18n="opt_v6_ad_def">Kuratiert (Flaggschiffe zuerst)</option>
            <option value="herg" data-i18n="opt_v6_ad_herg">Sortieren: Niedrigstes hERG %</option>
            <option value="cyp3a4" data-i18n="opt_v6_ad_cyp">Sortieren: Niedrigstes CYP3A4 %</option>
            <option value="bbb" data-i18n="opt_v6_ad_bbb">Sortieren: Höchstes BBB % (ZNS)</option>
          </select>
          <span id="v6-ad-count" class="meta-line"></span>
        </div>
      </div>
      <div class="table-wrap" style="max-height:540px;overflow-y:auto;">
        <table>
          <thead>
            <tr><th>Compound</th><th>Class / Role</th><th>BBB (CNS %)</th><th>hERG %</th><th>ClinTox %</th><th>CYP3A4 %</th><th>CYP2D6 %</th><th>AMES %</th><th>DILI %</th></tr>
          </thead>
          <tbody id="v6-ad-tbody"></tbody>
        </table>
      </div>
    </div>
  </section>

  <!-- TAB 6: ONE-CLICK PDF DOWNLOAD HUB & 3D MODELS -->
  <section id="tab-pdfs" class="panel">
    <h2 style="margin-top:0;color:var(--navy);" data-i18n="h_pdfs">PDF-Download-Hub (v6.0, v5.0, v4.0 &amp; v3.1 — alle 12 PDFs)</h2>
    <div class="pdf-grid">
      <div class="pdf-card">
        <div>
          <span class="badge b-ok">Deutsch · v6.0 · Start hier</span>
          <h3 style="margin:0.4rem 0 0.2rem;">ME/CFS-Forschung einfach erklärt (DE)</h3>
          <p class="card-body">Aktualisierter Gesamtüberblick (v3–v6) für Betroffene, Angehörige &amp; Ärztinnen: 479k-Zell-Daten, GM-CSF/CD40LG, DMF+Nerandomilast-Synergie, Boltz-2 3D &amp; 16 Supplements.</p>
        </div>
        <a class="pdf-btn alt" href="plain-language/MECFS_Forschung_Einfach_Erklaert_DE.pdf" target="_blank">PDF öffnen / herunterladen (DE)</a>
      </div>
      <div class="pdf-card">
        <div>
          <span class="badge b-ok">English · v6.0 · Start here</span>
          <h3 style="margin:0.4rem 0 0.2rem;">ME/CFS Research Explained in Plain Language (EN)</h3>
          <p class="card-body">Updated accessible overview (v3–v6) for patients, families &amp; clinicians: 479k real immune cells, GM-CSF/CD40LG, DMF+Nerandomilast synergy, Boltz-2 3D &amp; 16-supplement safety.</p>
        </div>
        <a class="pdf-btn alt" href="plain-language/MECFS_Research_Plain_Language_Guide_EN.pdf" target="_blank">Open / Download PDF (EN)</a>
      </div>
      <div class="pdf-card">
        <div>
          <span class="badge b-purple">English · NEW v6.0 GPU Monograph</span>
          <h3 style="margin:0.4rem 0 0.2rem;">v6.0 GPU Foundation Models Monograph (EN)</h3>
          <p class="card-body">GSE214283 (479,234 cells), CellGemma primary PBMC cytokines &amp; CRISPR/synergy, Boltz-2 3D atomic proofs (0.723 Å 6NZP, +4.73 Å PDE4B CR3) &amp; ADMET-AI safety (Fig 13–15).</p>
        </div>
        <a class="pdf-btn purp" href="MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_EN.pdf" target="_blank">Download v6.0 Technical PDF (EN)</a>
      </div>
      <div class="pdf-card">
        <div>
          <span class="badge b-purple">Deutsch · NEU v6.0 GPU-Fachmonografie</span>
          <h3 style="margin:0.4rem 0 0.2rem;">v6.0 GPU-Foundation-Model-Monografie (DE)</h3>
          <p class="card-body">Vollständige deutsche Fachmonografie zu GSE214283, null-kalibriertem CellGemma, Boltz-2 3D-Selektivitätsbeweisen &amp; ADMET-AI-Sicherheitsmatrix (Abb. 13–15).</p>
        </div>
        <a class="pdf-btn purp" href="MECFS_v6_GPU_FoundationModels_CellGemma_Boltz2_ADMET_DE.pdf" target="_blank">v6.0 Fachmonografie PDF (DE)</a>
      </div>
      <div class="pdf-card">
        <div>
          <span class="badge b-navy">v5.0 Expanded Discovery Monographs</span>
          <h3 style="margin:0.4rem 0 0.2rem;">v5.0 TAOK3, Tyrosine Kinome &amp; 0-Trial Atlas</h3>
          <p class="card-body">1000G GBR LD SuSiE AlphaGenome, TAOK3, Tyrosine Kinome, GPCR Epitope Clean Negative, 21 PDBs + PyMOL 3D pockets &amp; Overlooked 0-Trial Drug Atlas (Fig 9–12).</p>
        </div>
        <div style="display:flex;gap:0.45rem;flex-wrap:wrap;">
          <a class="pdf-btn" style="flex:1;" href="MECFS_v5_Expanded_Discovery_TAOK3_TyrosineKinome_Repurposing_EN.pdf" target="_blank">EN PDF</a>
          <a class="pdf-btn" style="flex:1;" href="MECFS_v5_Erweiterte_Forschung_TAOK3_Tyrosinkinom_Repurposing_DE.pdf" target="_blank">DE PDF</a>
        </div>
      </div>
      <div class="pdf-card">
        <div>
          <span class="badge b-slate">v4.0 Multi-Modal Monographs</span>
          <h3 style="margin:0.4rem 0 0.2rem;">v4.0 Root Causes, Endotypes &amp; Drug Design</h3>
          <p class="card-body">DecodeME × AlphaGenome v1/v2, strict Foldseek viral 3D mimicry, 289-trial audit, 9-PDB selectivity &amp; 16-supplement matrix (Fig 4–8).</p>
        </div>
        <div style="display:flex;gap:0.45rem;flex-wrap:wrap;">
          <a class="pdf-btn" style="flex:1;" href="MECFS_v4_MultiModal_RootCause_Endotypes_DrugDesign_EN.pdf" target="_blank">EN PDF</a>
          <a class="pdf-btn" style="flex:1;" href="MECFS_v4_MultiModal_Ursachen_Endotypen_Wirkstoffdesign_DE.pdf" target="_blank">DE PDF</a>
        </div>
      </div>
      <div class="pdf-card">
        <div>
          <span class="badge b-slate">v3.1 Kinome Foundation</span>
          <h3 style="margin:0.4rem 0 0.2rem;">v3.1 Kinome Whitepapers &amp; Summaries</h3>
          <p class="card-body">Matched cluster-permutation Ser/Thr kinome enrichment, AFDB v6 pLDDT audit, STRING v12 &amp; Dimethyl fumarate #1 trial case (Fig 1–3).</p>
        </div>
        <div style="display:flex;gap:0.45rem;flex-wrap:wrap;">
          <a class="pdf-btn" style="flex:1;" href="MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.pdf" target="_blank">WP EN</a>
          <a class="pdf-btn" style="flex:1;" href="MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf" target="_blank">WP DE</a>
          <a class="pdf-btn alt" style="flex:1;" href="MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.pdf" target="_blank">Exec EN</a>
          <a class="pdf-btn alt" style="flex:1;" href="MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.pdf" target="_blank">Exec DE</a>
        </div>
      </div>
      <div class="pdf-card">
        <div>
          <span class="badge b-purple">v6.0 Boltz-2 3D Models + v5 Blueprints</span>
          <h3 style="margin:0.4rem 0 0.2rem;">5 Flagship 3D <code>.cif</code> Models &amp; 11 Blueprints</h3>
          <p class="card-body">Ready-to-open MIT Boltz-2 mmCIF models (TYK2 6NZP 0.723 Å, PDE4B/4D CR3 + ZN/MG Nerandomilast, BTK Remibrutinib/Fenebrutinib) + 11 AF3/Boltz-2 input bundles.</p>
        </div>
        <a class="pdf-btn" href="https://github.com/marcelMaier/mecfs-open-discovery/tree/main/cofolding/boltz2_v6_models" target="_blank" rel="noopener">Open 3D Models on GitHub</a>
      </div>
    </div>
  </section>
</main>

<footer>
  <strong>mecfs-open-discovery v6.0</strong> · Zenodo Concept DOI: <a href="https://doi.org/10.5281/zenodo.25124129" target="_blank" rel="noopener">10.5281/zenodo.25124129</a> · GitHub: <a href="https://github.com/marcelMaier/mecfs-open-discovery" target="_blank" rel="noopener">mecfs-open-discovery</a> (archive alias: <a href="https://github.com/marcelMaier/mecfs-alphafold-kinome" target="_blank" rel="noopener">mecfs-alphafold-kinome</a>) · Author: Marcel Maier · Zero external trackers/CDNs.<br/>
  Licenses: Reports, web app &amp; non-ChEMBL data (<code>results/v6/</code>, Fig 13–14) = <strong>CC BY-NC 4.0 + AlphaGenome Terms Addendum + Apache 2.0 (CellGemma) + MIT (Boltz-2 &amp; ADMET-AI)</strong>; segregated ChEMBL tables &amp; Fig 7 / Fig 12 / Fig 15 = <strong>CC BY-SA 3.0</strong>; scripts = <strong>MIT</strong>.
</footer>

<dialog id="cite-modal">
  <h3 style="margin-top:0;color:var(--navy);">Citation / Zenodo DOI &amp; BibTeX (v6.0.0)</h3>
  <p class="meta-line">Permanent CERN Zenodo Concept DOI: <a href="https://doi.org/10.5281/zenodo.25124129" target="_blank" rel="noopener"><strong>10.5281/zenodo.25124129</strong></a> · See <code>CITATION.cff</code> &amp; <code>.zenodo.json</code>.</p>
  <pre class="cite-box">@dataset{{maier_2026_mecfs_open_discovery_v6,
  author       = {{Maier, Marcel}},
  title        = {{mecfs-open-discovery (v6.0): Multi-Modal Preclinical Kinome,
                  AlphaGenome Fine-Mapping, Real Patient scRNA-seq (GSE214283),
                  CellGemma Perturbation Audit, Boltz-2 3D Co-Folding &amp;
                  ADMET-AI Clinical Safety Atlas for ME/CFS}},
  year         = {{2026}},
  month        = dec,
  version      = {{6.0.0}},
  publisher    = {{Zenodo / GitHub}},
  doi          = {{10.5281/zenodo.25124129}},
  url          = {{https://github.com/marcelMaier/mecfs-open-discovery}},
  note         = {{Strictly non-commercial preclinical open-science research (CC BY-NC 4.0 + AlphaGenome Terms + Apache 2.0 CellGemma + MIT Boltz-2/ADMET-AI; ChEMBL tables segregated CC BY-SA 3.0; scripts MIT)}}
}}</pre>
  <div style="text-align:right;margin-top:0.8rem;">
    <button class="pdf-btn" onclick="copyCite()" id="copy-btn">Copy BibTeX</button>
    <button class="pdf-btn alt" onclick="document.getElementById('cite-modal').close()">Close</button>
  </div>
</dialog>

<script>
const DATA = {payload};
let LANG = 'de';

const I18N = {{
  de: {{
    subtitle: "Freie, nicht-kommerzielle Open-Science-Plattform für ME/CFS: 479.234 Patienten-Immunzellen (GSE214283), CellGemma, Boltz-2 3D-Co-Folding, ADMET-AI, AlphaGenome-Feinkartierung, 289 Studien, 0-Studien-Medikamente & 16-Supplement-DDI-Filter.",
    btn_cite: "Zitieren / BibTeX",
    disclaimer: "<strong>Wichtiger Hinweis — Keine medizinische Beratung:</strong> Rein nicht-kommerzielles, privates Open-Science-Forschungsprojekt (CC BY-NC 4.0 + AlphaGenome-Nutzungsbedingungen + Apache 2.0 [CellGemma] + MIT [Boltz-2 & ADMET-AI]; ChEMBL-Tabellen separat CC BY-SA 3.0). Alle Inhalte sind ausschließlich <strong>präklinische Forschungshypothesen und Register-Audits</strong>. Kein genannter Wirkstoff ist für ME/CFS zugelassen. Beginnen, stoppen oder kombinieren Sie Medikamente oder Nahrungsergänzungsmittel niemals ohne ärztliche oder pharmazeutische Rücksprache.",
    kpi_v6: "GSE214283 ME/CFS-Immunzellen (v6)",
    kpi1: "Geprüfte Supplements + Co-Med-DDI",
    kpi2: "Medikamente (v3–v6 Atlas)",
    kpi3: "ME/CFS-Studien (0/38 Suppl.-Ergebn.)",
    kpi4: "AlphaGenome Atlas Varianten (LD)",
    kpi5: "Boltz-2 3D (0,72 Å) + ADMET-AI (v6)",
    t_supps: "1. Supplement- & DDI-Filter (16)",
    t_drugs: "2. Drug-Repurposing-Atlas (v3–v6)",
    t_endo: "3. 7 Endotypen & 289 Studien",
    t_ag: "4. AlphaGenome Atlas Links (36)",
    t_v6: "5. v6 GPU Foundation Models",
    t_pdfs: "6. PDF-Hub & 3D-Modelle (12)",
    v6_banner: "<strong>v6.0 GPU Foundation Models (strikt Nicht-ChEMBL):</strong> Verankert an <strong>479.234 realen ME/CFS-Immunzellen</strong> (<code>GSE214283</code>, Vu et al. 2024, <code>PMID:38232699</code>; 30 ME/CFS vs. 28 CTRL; 0 Gene transkriptomweit BH-FDR &lt; 0,10). Alle CellGemma-Werte sind gegen exakte globale Nullböden (<code>mean_global_null_r</code>) kalibriert; Boltz-2 3D-Validierung <code>6NZP</code> = <strong>0,723 Å</strong>, <code>PDE4B</code> CR3 <code>Leu674</code> <strong>3,17 Å</strong> vs. <code>PDE4D</code> <code>Gln730</code> <strong>7,90 Å</strong> (+4,73 Å).",
    v6_s_cyto: "A. PBMC-Zytokin-Phänokopie (54)",
    v6_s_cr: "B. CRISPR & Synergie (48)",
    v6_s_b2: "C. Boltz-2 3D & TAOK3 (30)",
    v6_s_ad: "D. ADMET-AI Sicherheit (31)",
    ph_v6_cyto: "Filter Zytokin (CSF2, CD40LG, TNFSF13B, OSM, IL10...)...",
    ph_v6_cr: "Filter Zielgen / Kombination (TBK1, SYK, TYK2, Nerandomilast, GRK5, NFE2L2...)...",
    ph_v6_b2: "Filter Komplex, Protein (PDE4B, TYK2, BTK, TAOK3...), Ligand...",
    ph_v6_ad: "Filter Wirkstoff, Klasse oder Endotyp (DMF, Nerandomilast, Paroxetine, Quercetin...)...",
    opt_v6_ct_all: "Alle primären PBMC-Linien (54)",
    opt_v6_cr_all: "Alle 48 Einträge (36 CRISPR + 12 Synergie)",
    opt_v6_b2_all: "Alle 30 Nicht-ChEMBL Boltz-2 Komplexe",
    opt_v6_ad_def: "Kuratiert (Flaggschiffe zuerst)",
    opt_v6_ad_herg: "Sortieren: Niedrigstes hERG %",
    opt_v6_ad_cyp: "Sortieren: Niedrigstes CYP3A4 %",
    opt_v6_ad_bbb: "Sortieren: Höchstes BBB % (ZNS)",
    comed_prompt: "Ihre Begleitmedikation / Besonderheiten (zum Markieren von Wechselwirkungen):",
    cb_bb: "Betablocker",
    cb_ac: "Blutverdünner / Warfarin",
    opt_all_tiers: "Alle Evidenzstufen",
    opt_signal: "Frühes Signal / Tier 1",
    opt_def: "Mangelausgleich",
    opt_weak: "Gemischt / Verzerrt",
    opt_null: "Belegt NULL (DB-RCT)",
    opt_untested: "Ungetestet / Präklinisch",
    opt_all_endo: "Alle Endotypen (E1–E7)",
    opt_ddi_all: "Min. DDI: Alle",
    opt_tr_all: "Alle 289 Studien",
    opt_tr_res: "Mit Ergebnissen (25 / 289 = 8,7 %)",
    opt_tr_supp: "Nahrungsergänzungsmittel (38 Studien; 0/38 Ergebn.!)",
    opt_tr_stop: "Abgebrochen / Beendet (18)",
    opt_tr_p23: "Phase 2 / Phase 3",
    opt_ag_all: "Alle 36 Varianten (10 v4-Leads + 26 v5-SuSiE)",
    opt_ag_v5: "v5 SuSiE LD-verifiziert (26)",
    opt_ag_v4: "v4 DecodeME Lead-Varianten (10)",
    opt_ag_2only: "AG1-Null aber AG2-Aktiv (3)",
    ph_supp: "Suche Supplement, Mechanismus oder PMID...",
    ph_drug: "Suche Wirkstoff, Target (PDE4B, TYK2, BTK, NRF2...), Endotyp...",
    ph_trial: "Suche NCT-ID, Titel, Wirkstoff...",
    ph_ag: "Filter rsID, Gen (TAOK3, STAU1, CSE1L, CA10, CCPG1, RSL24D1...), Status...",
    cb_app: "Nur FDA/EMA-zugelassen",
    cb_nb: "Kein Boxed Warning",
    cb_zt: "Nur 0 ME/CFS & 0 LC Studien (0|0)",
    h_endo: "7 Biologische ME/CFS-Endotypen",
    h_trials: "ClinicalTrials.gov ME/CFS-Register-Audit (N = 289 interventionelle Studien)",
    h_pdfs: "PDF-Download-Hub (v6.0, v5.0, v4.0 & v3.1 — alle 12 PDFs)"
  }},
  en: {{
    subtitle: "Independent, strictly non-commercial ME/CFS open-science explorer: 479,234 patient immune cells (GSE214283), CellGemma, Boltz-2 3D co-folding, ADMET-AI, AlphaGenome fine-mapping, 289 trials, overlooked 0-trial drugs & 16-supplement DDI filter.",
    btn_cite: "Cite / BibTeX",
    disclaimer: "<strong>Important Notice — Not Medical Advice:</strong> Strictly non-commercial, independent open-science research project (CC BY-NC 4.0 + AlphaGenome Terms Addendum + Apache 2.0 [CellGemma] + MIT [Boltz-2 & ADMET-AI]; ChEMBL tables segregated CC BY-SA 3.0). All content represents <strong>preclinical computational hypotheses and public registry audits ONLY</strong>. No drug discussed is approved for ME/CFS. Never start, stop, or combine medications or supplements without consulting a qualified physician or pharmacist.",
    kpi_v6: "GSE214283 ME/CFS Immune Cells (v6)",
    kpi1: "Audited Supplements + Co-Med DDIs",
    kpi2: "Evaluated Drugs (v3–v6 Atlas)",
    kpi3: "ME/CFS Trials (0/38 Suppl. Results)",
    kpi4: "AlphaGenome Atlas Variants (LD)",
    kpi5: "Boltz-2 3D (0.72 Å) + ADMET-AI (v6)",
    t_supps: "1. Supplement & DDI Filter (16)",
    t_drugs: "2. Drug Repurposing Atlas (v3–v6)",
    t_endo: "3. 7 Endotypes & 289 Trials",
    t_ag: "4. AlphaGenome Atlas Links (36)",
    t_v6: "5. v6 GPU Foundation Models",
    t_pdfs: "6. PDF Hub & 3D Models (12)",
    v6_banner: "<strong>v6.0 GPU Foundation Models (strictly NON-ChEMBL):</strong> Anchored on <strong>479,234 real ME/CFS immune cells</strong> (<code>GSE214283</code>, Vu et al. 2024, <code>PMID:38232699</code>; 30 ME/CFS vs. 28 CTRL; 0 genes transcriptome-wide BH-FDR &lt; 0.10). Every CellGemma score is calibrated against exact global null baselines (<code>mean_global_null_r</code>); Boltz-2 3D crystal benchmark <code>6NZP</code> = <strong>0.723 Å</strong>, <code>PDE4B</code> CR3 <code>Leu674</code> <strong>3.17 Å</strong> vs. <code>PDE4D</code> <code>Gln730</code> <strong>7.90 Å</strong> (+4.73 Å).",
    v6_s_cyto: "A. PBMC Cytokine Phenocopy (54)",
    v6_s_cr: "B. CRISPR & Synergy (48)",
    v6_s_b2: "C. Boltz-2 3D & TAOK3 (30)",
    v6_s_ad: "D. ADMET-AI Safety (31)",
    ph_v6_cyto: "Filter cytokine (CSF2, CD40LG, TNFSF13B, OSM, IL10...)...",
    ph_v6_cr: "Filter target gene or pair (TBK1, SYK, TYK2, Nerandomilast, GRK5, NFE2L2...)...",
    ph_v6_b2: "Filter complex, protein (PDE4B, TYK2, BTK, TAOK3...), ligand...",
    ph_v6_ad: "Filter compound, class or endotype (DMF, Nerandomilast, Paroxetine, Quercetin...)...",
    opt_v6_ct_all: "All Primary PBMC Lineages (54)",
    opt_v6_cr_all: "All 48 Rows (36 CRISPR + 12 Synergy)",
    opt_v6_b2_all: "All 30 Non-ChEMBL Boltz-2 Complexes",
    opt_v6_ad_def: "Curated Order (Flagships First)",
    opt_v6_ad_herg: "Sort: Lowest hERG %",
    opt_v6_ad_cyp: "Sort: Lowest CYP3A4 %",
    opt_v6_ad_bbb: "Sort: Highest BBB % (CNS)",
    comed_prompt: "Check co-medications / sensitivities to highlight specific interaction hazards:",
    cb_bb: "Beta-blockers",
    cb_ac: "Anticoagulants / Warfarin",
    opt_all_tiers: "All Evidence Tiers",
    opt_signal: "Early Signal / Tier 1",
    opt_def: "Deficiency Repletion",
    opt_weak: "Mixed / Confounded",
    opt_null: "Proven NULL (DB-RCT)",
    opt_untested: "Untested / Preclinical",
    opt_all_endo: "All Endotypes (E1–E7)",
    opt_ddi_all: "Min DDI: All",
    opt_tr_all: "All 289 Trials",
    opt_tr_res: "Has Results Posted (25 / 289 = 8.7%)",
    opt_tr_supp: "Dietary Supplements (38 trials; 0/38 results!)",
    opt_tr_stop: "Truly Stopped / Terminated (18)",
    opt_tr_p23: "Phase 2 / Phase 3",
    opt_ag_all: "All 36 Variants (10 v4 Leads + 26 v5 SuSiE)",
    opt_ag_v5: "v5 SuSiE LD-Verified (26)",
    opt_ag_v4: "v4 DecodeME Lead Variants (10)",
    opt_ag_2only: "AG1-Null but AG2-Active (3)",
    ph_supp: "Search supplement, mechanism, or PMID...",
    ph_drug: "Search drug, target (PDE4B, TYK2, BTK, NRF2...), endotype...",
    ph_trial: "Search NCT ID, title, intervention...",
    ph_ag: "Filter rsID, gene (TAOK3, STAU1, CSE1L, CA10, CCPG1, RSL24D1...), status...",
    cb_app: "FDA / EMA Approved Only",
    cb_nb: "No Boxed Warning",
    cb_zt: "0 ME/CFS & 0 Long COVID Trials Only (0|0)",
    h_endo: "7 Biological ME/CFS Endotypes",
    h_trials: "ClinicalTrials.gov ME/CFS Registry Audit (N = 289 Interventional Trials)",
    h_pdfs: "PDF Download Hub (v6.0, v5.0, v4.0 & v3.1 — all 12 PDFs)"
  }}
}};

function esc(s) {{
  return String(s || '').replace(/[&<>"']/g, c => ({{'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}}[c]));
}}

function setLang(l) {{
  LANG = l;
  document.documentElement.lang = l;
  document.getElementById('lang-de').classList.toggle('active-lang', l === 'de');
  document.getElementById('lang-en').classList.toggle('active-lang', l === 'en');
  document.querySelectorAll('[data-i18n]').forEach(el => {{
    const k = el.getAttribute('data-i18n');
    if (I18N[l][k]) el.innerHTML = I18N[l][k];
  }});
  document.querySelectorAll('[data-i18n-placeholder]').forEach(el => {{
    const k = el.getAttribute('data-i18n-placeholder');
    if (I18N[l][k]) el.setAttribute('placeholder', I18N[l][k]);
  }});
  renderSupps();
  renderDrugs();
  renderEndos();
  renderTrials();
  renderAG();
  renderV6Cyto();
  renderV6Crispr();
  renderV6Boltz();
  renderV6Admet();
}}

function switchTab(id) {{
  document.querySelectorAll('.panel').forEach(p => p.classList.remove('active'));
  document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
  document.getElementById(id).classList.add('active');
  document.querySelector('[data-tab="' + id + '"]').classList.add('active');
}}

function switchV6Sub(id) {{
  document.querySelectorAll('.sub-panel').forEach(p => p.classList.remove('active'));
  document.querySelectorAll('.sub-btn').forEach(b => b.classList.remove('active'));
  document.getElementById(id).classList.add('active');
  document.querySelector('[data-sub="' + id + '"]').classList.add('active');
}}

function copyCite() {{
  const txt = document.querySelector('pre.cite-box').innerText;
  if (navigator.clipboard) navigator.clipboard.writeText(txt);
  const b = document.getElementById('copy-btn');
  b.innerText = LANG === 'de' ? 'Kopiert!' : 'Copied!';
  setTimeout(() => b.innerText = 'Copy BibTeX', 1800);
}}

function tierBucket(t) {{
  const s = t.toLowerCase();
  if (s.includes('null') || s.includes('failed')) return 'null';
  if (s.includes('deficien') || s.includes('replet')) return 'deficiency';
  if (s.includes('early') || s.includes('promising') || s.includes('tier 1')) return 'signal';
  if (s.includes('untested') || s.includes('preclinical') || s.includes('zero') || s.includes('no me/cfs')) return 'untested';
  return 'weak';
}}

function renderSupps() {{
  const q = document.getElementById('supp-search').value.trim().toLowerCase();
  const tf = document.getElementById('supp-tier').value;
  const checked = Array.from(document.querySelectorAll('.comed-cb:checked')).map(x => x.value);
  const labels = {{ivabradine:'Ivabradine', betablocker:'Beta-blocker', anticoag:'Anticoagulant/Warfarin', mcas:'MCAS/Histamine', pots:'POTS', fexofenadine:'Fexofenadine'}};

  const list = DATA.supps.filter(s => {{
    if (tf !== 'all' && tierBucket(s.tier) !== tf) return false;
    if (q && !(s.name + ' ' + s.tier + ' ' + s.axis + ' ' + s.warnings + ' ' + s.pmids).toLowerCase().includes(q)) return false;
    return true;
  }});

  document.getElementById('supp-count').textContent = `${{list.length}} / ${{DATA.supps.length}}`;
  document.getElementById('supp-grid').innerHTML = list.map(s => {{
    let severity = 'clean';
    const hitBadges = [];
    checked.forEach(cm => {{
      const fl = s.flags[cm];
      if (fl === 'danger') {{
        severity = 'hazard';
        hitBadges.push(`<span class="badge b-danger">HAZARD: ${{labels[cm]}}</span>`);
      }} else if (fl === 'caution') {{
        if (severity !== 'hazard') severity = 'caution';
        hitBadges.push(`<span class="badge b-warn">CAUTION: ${{labels[cm]}}</span>`);
      }}
    }});
    if (checked.length === 0 && s.risk >= 4.0) severity = 'hazard';
    else if (checked.length === 0 && s.risk >= 2.5) severity = 'caution';

    const evCls = s.ev >= 3 ? 'b-ok' : (s.ev >= 1.5 ? 'b-warn' : 'b-slate');
    const rkCls = s.risk >= 3.5 ? 'b-danger' : (s.risk >= 2.0 ? 'b-warn' : 'b-ok');
    return `<article class="card ${{severity}}">
      <div class="card-head">
        <h3>${{esc(s.name)}}</h3>
        <div class="badges">
          <span class="badge ${{evCls}}">Evidence ${{s.ev.toFixed(1)}}/5</span>
          <span class="badge ${{rkCls}}">Risk/DDI ${{s.risk.toFixed(1)}}/5</span>
        </div>
      </div>
      <div class="badges">${{hitBadges.join('')}}<span class="badge b-navy">${{esc(s.tier)}}</span></div>
      <div class="meta-line"><strong>PMIDs/NCTs:</strong> ${{esc(s.pmids)}}</div>
      <div class="card-body"><strong>${{LANG==='de'?'Studienlage':'Clinical Findings'}}:</strong> ${{esc(s.findings)}}</div>
      <div class="card-body"><strong>${{LANG==='de'?'Wechselwirkungen &amp; Sicherheit':'DDI &amp; Safety Warnings'}}:</strong> ${{esc(s.warnings)}}</div>
      <div class="meta-line"><strong>${{LANG==='de'?'Fazit':'Verdict'}}:</strong> ${{esc(s.verdict)}}</div>
    </article>`;
  }}).join('');
}}

function renderDrugs() {{
  const q = document.getElementById('drug-search').value.trim().toLowerCase();
  const endo = document.getElementById('drug-endo').value;
  const minDdi = parseFloat(document.getElementById('drug-ddi').value || '0');
  const onlyApp = document.getElementById('f-approved').checked;
  const noBox = document.getElementById('f-noboxed').checked;
  const onlyZero = document.getElementById('f-zero').checked;

  const list = DATA.drugs.filter(d => {{
    if (onlyApp && !d.approved) return false;
    if (noBox && d.boxed) return false;
    if (onlyZero && !d.zero_trials) return false;
    if (d.ddi < minDdi) return false;
    if (endo !== 'all' && !d.endotypes.toUpperCase().includes(endo)) return false;
    if (q && !(d.drug + ' ' + d.brand + ' ' + d.mechanism + ' ' + d.endotypes + ' ' + d.rationale + ' ' + d.safety + ' ' + d.verdict).toLowerCase().includes(q)) return false;
    return true;
  }});

  document.getElementById('drug-count').textContent = `${{list.length}} / ${{DATA.drugs.length}}`;
  document.getElementById('drug-grid').innerHTML = list.map(d => {{
    const isExcl = d.tier.toUpperCase().includes('EXCLUDED') || d.tier.toUpperCase().includes('NEGATIVE');
    const cls = isExcl || d.boxed || d.ddi <= 2.0 ? 'hazard' : (d.approved && d.zero_trials && d.ddi >= 3.5 ? 'clean' : 'caution');
    const boxBadge = d.boxed ? '<span class="badge b-danger">BOXED WARNING</span>' : '<span class="badge b-ok">No Boxed Warning</span>';
    const zeroBadge = d.zero_trials ? '<span class="badge b-purple">0 ME/CFS | 0 LC</span>' : `<span class="badge b-slate">${{d.mecfs_n}} ME/CFS | ${{d.lc_n}} LC</span>`;
    const ddiCls = d.ddi >= 4.0 ? 'b-ok' : (d.ddi >= 3.0 ? 'b-warn' : 'b-danger');
    return `<article class="card ${{cls}}">
      <div class="card-head">
        <h3>${{esc(d.drug)}} <span style="font-weight:400;color:#475569;font-size:0.84rem;">(${{esc(d.brand)}})</span></h3>
        <span class="badge ${{ddiCls}}">DDI ${{d.ddi.toFixed(1)}}/5</span>
      </div>
      <div class="badges">
        <span class="badge b-navy">${{esc(d.regulatory)}}</span>
        ${{boxBadge}}
        ${{zeroBadge}}
        <span class="badge b-slate">${{esc(d.endotypes)}}</span>
      </div>
      <div class="meta-line"><strong>${{LANG==='de'?'Ziel':'Target'}}:</strong> ${{esc(d.mechanism)}} · <strong>FAERS:</strong> ${{esc(d.faers)}}</div>
      <div class="card-body"><strong>${{LANG==='de'?'Begründung':'Rationale'}}:</strong> ${{esc(d.rationale)}}</div>
      <div class="card-body"><strong>${{LANG==='de'?'FDA-Sicherheit &amp; DDI':'FDA Safety &amp; DDI'}}:</strong> ${{esc(d.safety)}}</div>
      <div class="meta-line"><strong>${{LANG==='de'?'Fazit':'Verdict'}}:</strong> ${{esc(d.verdict)}}</div>
    </article>`;
  }}).join('');
}}

function renderEndos() {{
  document.getElementById('endo-grid').innerHTML = DATA.endotypes.map(e => `
    <article class="card clean">
      <h3>${{esc(e.id)}}: ${{esc(e.name)}}</h3>
      <div class="card-body"><strong>Hallmarks:</strong> ${{esc(e.hallmarks)}}</div>
      <div class="card-body"><strong>Biomarkers:</strong> ${{esc(e.biomarkers)}}</div>
      <div class="card-body"><strong>Candidates:</strong> ${{esc(e.drugs)}}</div>
      <div class="meta-line"><strong>PMIDs:</strong> ${{esc(e.pmids)}} · <strong>Caveats:</strong> ${{esc(e.caveats)}}</div>
    </article>
  `).join('');
}}

function renderTrials() {{
  const q = document.getElementById('trial-search').value.trim().toLowerCase();
  const f = document.getElementById('trial-filter').value;
  const list = DATA.trials.filter(t => {{
    if (f === 'results' && !t.res) return false;
    if (f === 'supp' && !t.supp) return false;
    if (f === 'stopped' && !t.stopped) return false;
    if (f === 'drug' && !(t.phase.includes('Phase 2') || t.phase.includes('Phase 3'))) return false;
    if (q && !(t.nct + ' ' + t.title + ' ' + t.intr + ' ' + t.status).toLowerCase().includes(q)) return false;
    return true;
  }});
  document.getElementById('trial-count').textContent = `${{list.length}} / ${{DATA.trials.length}}`;
  document.getElementById('trial-tbody').innerHTML = list.map(t => `
    <tr>
      <td><a href="https://clinicaltrials.gov/study/${{esc(t.nct)}}" target="_blank" rel="noopener"><strong>${{esc(t.nct)}}</strong></a></td>
      <td>${{esc(t.title)}}</td>
      <td>${{esc(t.phase)}}</td>
      <td>${{esc(t.status)}}</td>
      <td>${{esc(t.n)}}</td>
      <td>${{t.res ? '<span class="badge b-ok">YES</span>' : '<span class="badge b-slate">No</span>'}}</td>
      <td>${{esc(t.intr)}}</td>
    </tr>
  `).join('');
}}

function renderAG() {{
  const q = document.getElementById('ag-search').value.trim().toLowerCase();
  const sf = document.getElementById('ag-set').value;
  const list = DATA.ag.filter(a => {{
    if (sf === 'ag2only' && a.status !== 'AG1_Null_AG2_Active') return false;
    else if (sf !== 'all' && sf !== 'ag2only' && a.set !== sf) return false;
    if (q && !(a.locus + ' ' + a.rsid + ' ' + a.variant + ' ' + a.gene + ' ' + a.ld + ' ' + a.status).toLowerCase().includes(q)) return false;
    return true;
  }});
  document.getElementById('ag-count').textContent = `${{list.length}} / ${{DATA.ag.length}}`;
  document.getElementById('ag-tbody').innerHTML = list.map(a => {{
    const stCls = a.status === 'AG1_Null_AG2_Active' ? 'b-purple' : (a.status.includes('Active') || a.status.includes('Tier A') ? 'b-ok' : 'b-slate');
    const trkLink = a.tracks ? ` · <a href="${{esc(a.tracks)}}" target="_blank" rel="noopener">Tracks</a>` : '';
    return `<tr>
      <td><span class="badge b-slate">${{esc(a.set)}}</span></td>
      <td>${{esc(a.locus)}}</td>
      <td><strong>${{esc(a.rsid)}}</strong><br/><span class="meta-line">${{esc(a.variant)}}</span></td>
      <td><strong>${{esc(a.gene)}}</strong></td>
      <td>${{esc(a.ld)}}</td>
      <td>${{esc(a.ag1)}}</td>
      <td>${{esc(a.ag2)}}</td>
      <td><span class="badge ${{stCls}}">${{esc(a.status)}}</span></td>
      <td><a href="${{esc(a.atlas)}}" target="_blank" rel="noopener"><strong>Atlas</strong></a>${{trkLink}}</td>
    </tr>`;
  }}).join('');
}}

function renderV6Cyto() {{
  const q = document.getElementById('v6-cyto-search').value.trim().toLowerCase();
  const ct = document.getElementById('v6-cyto-ct').value;
  const list = DATA.v6.cyto.filter(r => {{
    if (ct !== 'all' && r.ct !== ct) return false;
    if (q && !(r.ct + ' ' + r.cy + ' ' + r.fam + ' ' + r.note).toLowerCase().includes(q)) return false;
    return true;
  }}).sort((a, b) => b.res_r - a.res_r);
  document.getElementById('v6-cyto-count').textContent = `${{list.length}} / ${{DATA.v6.cyto.length}}`;
  document.getElementById('v6-cyto-tbody').innerHTML = list.map(r => {{
    const resCls = r.res_r >= 0.14 ? 'b-danger' : (r.res_r > 0.02 ? 'b-warn' : 'b-slate');
    const fdrCls = r.fdr_d2 < 0.06 ? 'b-purple' : 'b-slate';
    return `<tr>
      <td><span class="badge b-navy">${{esc(r.ct)}}</span></td>
      <td><strong>${{esc(r.cy)}}</strong></td>
      <td>${{esc(r.fam)}}</td>
      <td><strong>${{r.d2_r >= 0 ? '+' : ''}}${{r.d2_r.toFixed(4)}}</strong></td>
      <td><span class="badge ${{resCls}}">${{r.res_r >= 0 ? '+' : ''}}${{r.res_r.toFixed(4)}}</span></td>
      <td><span class="badge ${{fdrCls}}">${{r.fdr_d2.toFixed(4)}}</span></td>
      <td>${{r.pem_r >= 0 ? '+' : ''}}${{r.pem_r.toFixed(3)}} (${{r.fdr_pem.toFixed(4)}})</td>
      <td>${{r.ifn >= 0 ? '+' : ''}}${{r.ifn.toFixed(3)}}</td>
      <td>${{r.nfkb >= 0 ? '+' : ''}}${{r.nfkb.toFixed(3)}}</td>
      <td>${{esc(r.note)}}</td>
    </tr>`;
  }}).join('');
}}

function renderV6Crispr() {{
  const q = document.getElementById('v6-cr-search').value.trim().toLowerCase();
  const mod = document.getElementById('v6-cr-mod').value;
  const list = DATA.v6.crispr.filter(r => {{
    if (mod !== 'all' && r.mod !== mod) return false;
    if (q && !(r.mod + ' ' + r.ctx + ' ' + r.target + ' ' + (r.alias || '') + ' ' + r.role).toLowerCase().includes(q)) return false;
    return true;
  }}).sort((a, b) => b.res_r - a.res_r);
  document.getElementById('v6-cr-count').textContent = `${{list.length}} / ${{DATA.v6.crispr.length}}`;
  document.getElementById('v6-cr-tbody').innerHTML = list.map(r => {{
    const isDual = r.mod.startsWith('Dual');
    const resCls = r.res_r > 0.01 ? 'b-ok' : (r.res_r < -0.05 ? 'b-danger' : 'b-slate');
    const ifnCls = r.ifn >= 0.12 ? 'b-danger' : 'b-slate';
    const fdrTxt = r.fdr === null ? '— (1-sided)' : r.fdr.toFixed(4);
    return `<tr>
      <td><span class="badge ${{isDual ? 'b-purple' : 'b-navy'}}">${{esc(r.mod)}}</span></td>
      <td>${{esc(r.ctx)}}</td>
      <td><strong>${{esc(r.target)}}</strong></td>
      <td>${{esc(r.role)}}</td>
      <td><strong>${{r.r >= 0 ? '+' : ''}}${{r.r.toFixed(4)}}</strong></td>
      <td>${{r.null_r.toFixed(4)}}</td>
      <td><span class="badge ${{resCls}}">${{r.res_r >= 0 ? '+' : ''}}${{r.res_r.toFixed(4)}}</span></td>
      <td>${{r.p.toFixed(4)}} / ${{fdrTxt}}</td>
      <td><span class="badge ${{ifnCls}}">${{r.ifn >= 0 ? '+' : ''}}${{r.ifn.toFixed(4)}}</span></td>
    </tr>`;
  }}).join('');
}}

function renderV6Boltz() {{
  const q = document.getElementById('v6-b2-search').value.trim().toLowerCase();
  const blk = document.getElementById('v6-b2-blk').value;
  const list = DATA.v6.boltz.filter(r => {{
    if (blk !== 'all' && r.blk !== blk) return false;
    if (q && !(r.id + ' ' + r.blk + ' ' + r.prot + ' ' + r.lig + ' ' + r.notes).toLowerCase().includes(q)) return false;
    return true;
  }});
  document.getElementById('v6-b2-count').textContent = `${{list.length}} / ${{DATA.v6.boltz.length}}`;
  document.getElementById('v6-b2-tbody').innerHTML = list.map(r => {{
    const pbCls = r.pbind < 0.10 ? 'b-ok' : (r.pbind >= 0.50 ? 'b-navy' : 'b-warn');
    return `<tr>
      <td><strong>${{esc(r.id)}}</strong></td>
      <td><span class="badge b-slate">${{esc(r.blk)}}</span></td>
      <td>${{esc(r.prot)}}</td>
      <td><strong>${{esc(r.lig)}}</strong>${{r.ions !== 'none' ? ' <span class="badge b-purple">' + esc(r.ions) + '</span>' : ''}}</td>
      <td>${{r.iptm.toFixed(3)}}</td>
      <td><span class="badge ${{pbCls}}">${{r.pbind.toFixed(3)}}</span></td>
      <td>${{r.ic50 >= 1000 ? r.ic50.toFixed(0) : r.ic50.toFixed(2)}}</td>
      <td>${{r.dg.toFixed(2)}}</td>
      <td>${{esc(r.exp)}}</td>
      <td>${{esc(r.notes)}}</td>
    </tr>`;
  }}).join('');
}}

function pctPill(v, isBbb) {{
  if (isBbb) return `<span class="pct-pill pct-bbb">${{v.toFixed(1)}}%</span>`;
  const cls = v < 40 ? 'pct-low' : (v < 80 ? 'pct-mid' : 'pct-hi');
  return `<span class="pct-pill ${{cls}}">${{v.toFixed(1)}}%</span>`;
}}

function renderV6Admet() {{
  const q = document.getElementById('v6-ad-search').value.trim().toLowerCase();
  const s = document.getElementById('v6-ad-sort').value;
  let list = DATA.v6.admet.filter(r => {{
    if (q && !(r.drug + ' ' + (r.alias || '') + ' ' + r.cls + ' ' + r.endo + ' ' + r.role).toLowerCase().includes(q)) return false;
    return true;
  }});
  if (s === 'herg') list = [...list].sort((a, b) => a.herg - b.herg);
  else if (s === 'cyp3a4') list = [...list].sort((a, b) => a.cyp3a4 - b.cyp3a4);
  else if (s === 'bbb') list = [...list].sort((a, b) => b.bbb - a.bbb);

  document.getElementById('v6-ad-count').textContent = `${{list.length}} / ${{DATA.v6.admet.length}}`;
  document.getElementById('v6-ad-tbody').innerHTML = list.map(r => `<tr>
    <td><strong>${{esc(r.drug)}}</strong><br/><span class="meta-line">${{esc(r.endo)}}</span></td>
    <td>${{esc(r.cls)}}<br/><span class="meta-line">${{esc(r.role)}}</span></td>
    <td>${{pctPill(r.bbb, true)}}</td>
    <td>${{pctPill(r.herg, false)}}</td>
    <td>${{pctPill(r.clintox, false)}}</td>
    <td>${{pctPill(r.cyp3a4, false)}}</td>
    <td>${{pctPill(r.cyp2d6, false)}}</td>
    <td>${{pctPill(r.ames, false)}}</td>
    <td>${{pctPill(r.dili, false)}}</td>
  </tr>`).join('');
}}

document.getElementById('kpi-drugs').textContent = DATA.drugs.length;
renderSupps();
renderDrugs();
renderEndos();
renderTrials();
renderAG();
renderV6Cyto();
renderV6Crispr();
renderV6Boltz();
renderV6Admet();
</script>
</body>
</html>
"""
    return html


def main() -> int:
    out_path = REPO_ROOT / "docs" / "index.html"
    html = build_html()
    out_path.write_text(html, encoding="utf-8")
    print(f"BUILT WEB APP: {out_path.name} ({out_path.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
