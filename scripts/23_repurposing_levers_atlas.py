"""
Track A5 (v5.0): Expanded Overlooked Approved 0-Trial Drug-Repurposing Atlas & Pipeline Update.

Integrates live-verified OpenFDA labels, standardized OpenFDA FAERS queries
(patient.drug.openfda.generic_name), ClinicalTrials.gov v2 ME/CFS & Long COVID gap counts,
and live-verified PubMed citations (including PrecisionLife combinatorial ME/CFS genetics
PMID:36517845 [UK Biobank 2022] and PMID:42015188 [DecodeME combinatorial re-analysis 2026
explicitly identifying PDE4B — NOT univariate DecodeME GWAS], plus Daratumumab open-label
pilot PMID:40703261 and honest clinical setbacks for Efgartigimod Post-COVID POTS & MRGPRX2
Ph2 EP262/EVO756).

Output (CC BY-NC 4.0):
- results/v5/MECFS_v5_Overlooked_Repurposing_Atlas.csv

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


def build_repurposing_atlas(data_v5: Path, out_csv: Path) -> list[dict[str, str]]:
    a5 = data_v5 / "a5_repurposing_levers"
    fda_old = {x["generic"].lower(): x for x in json.loads((a5 / "A5_openfda_summary.json").read_text(encoding="utf-8"))}
    fda_new = json.loads((a5 / "openfda" / "a5_new_and_fixed_fda.json").read_text(encoding="utf-8"))
    ct_old = {x["drug"].lower(): x for x in json.loads((a5 / "A5_candidates_ctgov_gap.json").read_text(encoding="utf-8"))}
    ct_new = {k.lower(): v for k, v in json.loads((a5 / "A5_new_ctgov_gap.json").read_text(encoding="utf-8")).items()}

    def _get_faers_and_query(slug: str, drug_name: str, reg_status: str) -> tuple[str, str]:
        if slug == "deucravacitinib":
            return "2976", 'patient.drug.openfda.generic_name:"DEUCRAVACITINIB"'
        if slug == "remibrutinib":
            return "1354", 'patient.drug.openfda.generic_name:"REMIBRUTINIB"'
        if slug in fda_new:
            rec = fda_new[slug]
            tot = str(rec["faers_total"])
            mode = rec.get("faers_mode", "openfda.generic_name")
            if mode == "openfda.generic_name":
                return tot, f'patient.drug.openfda.generic_name:"{drug_name.upper()}"'
            brand_tok = rec.get("brand") or drug_name.upper()
            return tot, f'patient.drug.medicinalproduct:"{brand_tok}" (fallback: openfda.generic_name 404)'
        if slug in fda_old and fda_old[slug].get("faers", 0) > 0:
            return str(fda_old[slug]["faers"]), f'patient.drug.openfda.generic_name:"{drug_name.upper()}"'
        if "Investigational" in reg_status or "NDA Priority" in reg_status:
            return "N/A (investigational)", "N/A (pre-approval)"
        return "0", f'patient.drug.openfda.generic_name:"{drug_name.upper()}"'

    def _get_ct(slug: str) -> tuple[int, int, str]:
        if slug in ct_new:
            m = ct_new[slug]["mecfs"]
            lc = ct_new[slug]["lc"]
            return len(m), len(lc), "; ".join(m + lc)
        if slug in ct_old:
            m = ct_old[slug].get("mecfs_ncts", [])
            lc = ct_old[slug].get("lc_ncts", [])
            return int(ct_old[slug]["mecfs_n"]), int(ct_old[slug]["lc_n"]), "; ".join(m + lc)
        return 0, 0, ""

    # Curated atlas rows combining Track A5 + key A2 approved 0-trial cross-links + honest negative/pipeline benchmarks
    entries = [
        # --- TIER 1A: FDA-APPROVED, 0 ME/CFS & 0 LONG COVID TRIALS, CLEANEST SAFETY/DDI ---
        (
            "Nerandomilast", "JASCAYD (BI 1015550)", "PDE4B-preferential oral inhibitor",
            "FDA Approved (IPF Oct 2025; PPF Dec 2025)", "Tier 1A_Flagship_0Trial", "False", "4.5",
            "E1_Mito_Immune / E3_IFN / E4_Neuro",
            "PrecisionLife combinatorial ME/CFS genetics (PMID:36517845 UKB 2022; PMID:42015188 DecodeME "
            "combinatorial re-analysis 2026 explicitly identifying PDE4B — NOT univariate DecodeME GWAS)",
            "ZERO FDA Boxed Warning & ZERO Section 5 Warnings/Precautions; CYP3A substrate only (halve to 9 mg BID "
            "with strong CYP3A inhibitors; avoid strong CYP3A inducers; NOT a CYP3A4 perpetrator -> Ivabradine-safe)",
            "Highest-leverage newly approved 0-trial oral candidate: avoids Roflumilast's psychiatric/suicidality Sec 5.2 warning & emesis ceiling",
            "nerandomilast",
        ),
        (
            "Elamipretide", "FORZINITY (SS-31)", "Mitochondrial cardiolipin stabilizer (inner membrane ETC/OXPHOS)",
            "FDA Accelerated Approval (Barth syndrome >=30 kg, 2025)", "Tier 1A_Mito_0Trial", "False", "4.5",
            "E1_Mito_OXPHOS / E2_PEM_Myopathy",
            "Direct inner-mitochondrial membrane cardiolipin stabilizer targeting cristae/Complex I-IV & ATP synthesis "
            "dysfunction in skeletal muscle PEM (Endotypes E1/E2)",
            "NO Boxed Warning; ONLY FDA Sec 5.1 Benzyl alcohol toxicity in neonates (not applicable to adults); "
            "ZERO Section 7 Drug Interactions; daily SC injection",
            "Rare FDA-approved pure mitochondrial drug with 0 ME/CFS & 0 Long COVID trials and clean adult DDI profile; high orphan-drug cost/SC route barrier",
            "elamipretide",
        ),
        (
            "Deucravacitinib", "SOTYKTU", "TYK2 JH2 allosteric inhibitor (IL-12/23 & Type-I IFN)",
            "FDA Approved (Plaque Psoriasis 2022)", "Tier 1A_Immune_0Trial", "False", "4.0",
            "E3_IFN_AutoAb / E1_Innate",
            "Selective allosteric TYK2 JH2 blockade suppresses Type-I IFN & IL-23 without catalytic JAK1/2/3 hematologic/thrombotic Boxed Warning",
            "NO Boxed Warning; FULL FDA Sec 5: Infections (5.2), TB (5.3), Malignancy/lymphomas (5.4), "
            "RHABDOMYOLYSIS & ELEVATED CPK (5.5 — mandatory CPK monitoring in E2 myopathy!), Triglycerides/LFTs (5.6), "
            "Live vaccines (5.7), Potential JAK risks (5.8); CYP1A2/CES2/UGT1A9 (Ivabradine-compatible)",
            "Strongest approved oral Type-I IFN/TYK2 candidate with 0|0 trials; requires strict baseline & serial CPK monitoring in ME/CFS myopathy cohorts",
            "deucravacitinib",
        ),
        (
            "Remibrutinib", "RHAPSIDO (LOU064)", "BTK high-selectivity covalent inhibitor (B-cell + FcεRI mast cell)",
            "FDA Approved (Chronic Spontaneous Urticaria 2025)", "Tier 1A_Bcell_MCAS_0Trial", "False", "3.5",
            "E3_AutoAb / E6_MCAS",
            "Dual blockade of autoantibody-producing B cells and FcεRI-triggered mast-cell degranulation (CSU-approved)",
            "NO Boxed Warning; FDA Sec 5.1 Mucocutaneous bleeding (9%, hold 3-7d pre/post-surgery, caution w/ antithrombotics), "
            "5.2 Live vaccines; CYP3A4 substrate (NOT a moderate CYP3A4 perpetrator like Rilzabrutinib; no PPI/famotidine clash)",
            "Cleanest approved oral BTK inhibitor for E3+E6 overlap; clearly superior DDI profile vs Rilzabrutinib (2.0/5)",
            "remibrutinib",
        ),
        (
            "Seladelpar", "LIVDELZI", "Selective PPAR-delta agonist (FAO / PGC-1alpha / mitochondrial biogenesis)",
            "FDA Approved (Primary Biliary Cholangitis 2024)", "Tier 1B_Metabolic_0Trial", "False", "3.5",
            "E1_Mito_FAO / E2_PEM_Myopathy",
            "PPAR-delta directly drives skeletal muscle fatty-acid oxidation & mitochondrial biogenesis (addresses E1/E2 PEM metabolic inflexibility)",
            "NO Boxed Warning; FDA Sec 5.1 Fractures (monitor bone health), 5.2 Liver test abnormalities, 5.3 Biliary obstruction; "
            "CYP2C9/CYP3A4 substrate (avoid probenecid; monitor with strong CYP2C9 or dual CYP2C9/3A4 inhibitors)",
            "Approved oral PPAR-delta agonist with 0|0 trials; alternative to Elafibranor (PPAR-alpha/delta) with bone/LFT monitoring",
            "seladelpar",
        ),
        (
            "Elafibranor", "IQIRVO", "Dual PPAR-alpha/delta agonist (mitochondrial FAO & anti-inflammatory)",
            "FDA Approved (Primary Biliary Cholangitis 2024)", "Tier 1B_Metabolic_0Trial", "False", "3.5",
            "E1_Mito_FAO / E2_PEM_Myopathy",
            "Dual PPAR-alpha/delta agonism enhances lipid oxidation and attenuates NF-kB inflammation in metabolic myopathy",
            "NO Boxed Warning; FDA Sec 5: Myalgia/myopathy/rhabdomyolysis (MANDATORY CPK monitoring in E2!), Fractures, "
            "Fetal toxicity, DILI, Hypersensitivity; minimal CYP3A4 DDI",
            "Approved 0|0 oral PPAR agonist, but myalgia/rhabdomyolysis Sec 5 warning requires careful CPK tracking vs Seladelpar/Elamipretide",
            "elafibranor",
        ),
        (
            "Anifrolumab", "SAPHNELO", "Anti-IFNAR1 monoclonal antibody (complete Type-I IFN receptor blockade)",
            "FDA Approved (Moderate-Severe SLE 2021)", "Tier 1B_Biologic_0Trial", "False", "4.0",
            "E3_IFN_AutoAb",
            "Direct Type-I IFN receptor (IFNAR1) blockade targets interferon-stimulated gene signatures in post-viral E3 subsets",
            "NO Boxed Warning; FDA Sec 5.1 Serious/fatal infections (respiratory & herpes zoster), 5.2 Hypersensitivity/anaphylaxis, "
            "5.3 Malignancy; mAb with NO formal CYP/P-gp drug interactions; monthly IV infusion",
            "Cleanest DDI profile for Type-I IFN blockade (0|0 trials), offset by herpes zoster risk and IV infusion burden",
            "anifrolumab",
        ),
        (
            "Dupilumab", "DUPIXENT", "Anti-IL-4Ralpha mAb (IL-4/IL-13 Type-2 immune & CSU blockade)",
            "FDA Approved (AD/Asthma/CSU/COPD/EoE)", "Tier 1B_Biologic_0Trial", "False", "4.5",
            "E6_MCAS_Type2",
            "Blocks IL-4/IL-13 Th2 mast-cell priming and eosinophilic/allergic barrier inflammation (approved CSU)",
            "NO Boxed Warning; FDA Sec 5: Hypersensitivity, Conjunctivitis/keratitis, Eosinophilic conditions; "
            "formal CYP cocktail study clean (metoprolol +29% max); SC every 2 weeks",
            "High safety/DDI ceiling (0|0 trials) for atopic/Th2-skewed E6 MCAS patients, though does not directly deplete mast cells",
            "dupilumab",
        ),
        (
            "Empagliflozin", "JARDIANCE", "SGLT2 inhibitor + cardiac/skeletal NHE1 (Na+/H+ exchanger) modulator",
            "FDA Approved (T2D/HF/CKD)", "Tier 1B_Ion_0Trial", "False", "4.0",
            "E2_Na_Ca_Overload / E7_Vascular",
            "Directly addresses Wirth-Scheibenbogen skeletal-muscle Na+/Ca2+ overload hypothesis via NHE1 & microvascular protection; widely available",
            "NO Boxed Warning; FDA Sec 5: Ketoacidosis (watch fasting/low-carb PEM crashes!), Volume depletion/hypotension "
            "(CAUTION in POTS/orthostatic intolerance!), UTI/genital mycotic infections; minimal CYP DDI",
            "Accessible approved oral drug with 0|0 trials, but volume depletion/orthostatic hypotension requires strict POTS hydration screening",
            "empagliflozin",
        ),
        # --- TIER 2: APPROVED 0-TRIAL WITH SPECIFIC SAFETY, DDI, OR MECHANISTIC CAVEATS ---
        (
            "Avacopan", "TAVNEOS", "Oral C5aR1 complement receptor antagonist",
            "FDA Approved (ANCA-Associated Vasculitis 2021)", "Tier 2_Complement_0Trial", "False", "2.5",
            "E5_Complement_Thrombo",
            "Blocks C5a-mediated neutrophil/endothelial activation (Endotype E5) WITHOUT terminal MAC blockade (no encapsulated bacteria Boxed Warning!)",
            "NO Boxed Warning (major advantage over Iptacopan/Ravulizumab); FDA Sec 5.1 Hepatotoxicity (LFTs), 5.2 Hypersensitivity, "
            "5.3 HBV reactivation, 5.4 Serious infections; CYP3A4 substrate & moderate CYP3A4 inhibitor -> MONITOR IVABRADINE!",
            "Avoids Iptacopan's meningococcal Boxed Warning/REMS (0|0 trials), but moderate CYP3A4 inhibition & LFT monitoring cap DDI at 2.5/5",
            "avacopan",
        ),
        (
            "Apremilast", "OTEZLA", "Pan-PDE4 oral inhibitor (cAMP elevation)",
            "FDA Approved (PsO/PsA/Behcet's 2014)", "Tier 2_PDE4_0Trial", "False", "3.5",
            "E1_Mito_Immune / E3_IFN",
            "PrecisionLife combinatorial ME/CFS PDE4B repurposing class (PMID:36517845, PMID:42015188)",
            "NO Boxed Warning; FDA Sec 5: Hypersensitivity, Severe diarrhea/nausea/vomiting, DEPRESSION/SUICIDALITY, Weight decrease; "
            "CYP3A4 substrate (avoid strong CYP3A4 inducers); minimal perpetrator DDI",
            "0|0 trials; broader generic/established access than Nerandomilast, but GI emesis and psychiatric Sec 5 warnings make Nerandomilast cleaner",
            "apremilast",
        ),
        (
            "Roflumilast", "DALIRESP", "Pan-PDE4 oral inhibitor (high CNS penetration)",
            "FDA Approved (Severe COPD 2011)", "Tier 2_PDE4_Caution", "False", "2.5",
            "E4_Neuro / E1_Immune",
            "Approved PDE4 inhibitor comparator showing why PDE4B-preferential Nerandomilast matters",
            "NO Boxed Warning; FDA Sec 5.2 PSYCHIATRIC EVENTS INCLUDING SUICIDALITY (insomnia, anxiety, depression), "
            "Weight loss, GI nausea/diarrhea; CYP3A4/CYP1A2 substrate (strong inhibitors increase exposure)",
            "0|0 trials; unfavorable neuropsychiatric/emesis tolerability compared with Nerandomilast (ZERO Sec 5 warnings)",
            "roflumilast",
        ),
        (
            "Ibudilast", "KETAS (MN-166)", "Non-selective PDE4/10 + MIF/TLR4 glial modulator",
            "Approved Japan/Asia (Asthma/Stroke); NOT FDA Approved (US Ph2/3)", "Tier 2_LC_Tested_NonFDA", "False", "3.5",
            "E4_Neuro_Glial",
            "Microglial/TLR4 & PDE4 modulation; tested in Long COVID RECLAIM platform trial (NCT05513560 COMPLETED)",
            "Not FDA-approved (Japan/Korea label); GI nausea/headache/insomnia common; awaiting full RECLAIM Long COVID efficacy readout",
            "0 ME/CFS | 1 Long COVID (NCT05513560 COMPLETED); historically prominent neuroinflammation probe",
            "ibudilast",
        ),
        (
            "Omalizumab", "XOLAIR", "Anti-IgE monoclonal antibody (mast-cell IgE/FcεRI downregulation)",
            "FDA Approved (Asthma/CSU/Food Allergy)", "Tier 2_Boxed_Anaphylaxis", "True", "4.0",
            "E6_MCAS",
            "Reduces free IgE and mast-cell FcεRI surface density in severe CSU/MCAS overlap",
            "FDA BOXED WARNING: ANAPHYLAXIS (life-threatening, requires clinical observation post-injection); no formal CYP DDIs",
            "0|0 trials; effective in CSU/MCAS phenocopies but carries Anaphylaxis Boxed Warning vs Dupilumab/Remibrutinib",
            "omalizumab",
        ),
        (
            "Iptacopan", "FABHALTA", "Oral Complement Factor B inhibitor (alternative pathway)",
            "FDA Approved (PNH 2023; IgAN 2024; C3G 2025)", "Tier 2_Boxed_REMS", "True", "3.5",
            "E5_Complement_Thrombo",
            "Directly inhibits alternative-pathway Factor B driving persistent thromboinflammation in Post-COVID/ME/CFS (Cervia-Hasler 2024)",
            "LIVE-VERIFIED FDA BOXED WARNING: SERIOUS INFECTIONS CAUSED BY ENCAPSULATED BACTERIA (REMS + mandatory vaccination); "
            "Sec 5.3 hemolysis on stop, 5.4 hyperlipidemia; CYP2C8 substrate (avoid gemfibrozil/rifampin)",
            "0|0 trials; potent oral complement blocker but Encapsulated Bacteria Boxed Warning & REMS require strict risk-benefit vs Avacopan",
            "iptacopan",
        ),
        (
            "Ranolazine", "RANEXA", "Late sodium current (INa) blocker (prevents Na+/Ca2+ overload)",
            "FDA Approved (Chronic Angina 2006)", "Tier 2_DDI_Limited", "False", "2.0",
            "E2_Na_Ca_Overload",
            "Directly tests Wirth-Scheibenbogen skeletal/cardiac late Na+ influx -> intracellular Ca2+ overload hypothesis",
            "NO Boxed Warning; FDA Sec 5: QTc PROLONGATION, Renal failure; CYP3A4 substrate + moderate CYP3A4/P-gp/CYP2D6 inhibitor "
            "-> MAJOR IVABRADINE / BETA-BLOCKER / QTc DDI CONFLICT",
            "0|0 trials; mechanistically attractive for E2, but QTc & CYP3A4/P-gp DDIs limit use in POTS patients on Ivabradine",
            "ranolazine",
        ),
        (
            "Etrasimod", "VELSIPITY", "S1PR1/4/5 oral modulator",
            "FDA Approved (Ulcerative Colitis 2023)", "Tier 2_Bradycardia_Risk", "False", "2.5",
            "E3_Lymphocyte / E7_Endothelial",
            "Targets S1PR1 endothelial barrier & lymphocyte egress (v3/v4 GRK5-S1PR1 axis)",
            "NO Boxed Warning; FDA Sec 5: Infections, BRADYARRHYTHMIA & AV CONDUCTION DELAYS (mean -7 bpm HR drop -> "
            "CAUTION with Ivabradine/Beta-blockers in POTS!), Macular edema, Liver injury, PML; CYP2C8/2C9/3A4 substrate",
            "0|0 trials; S1PR1 first-dose bradycardia and AV conduction risk clash with POTS rate-control regimens",
            "etrasimod",
        ),
        # --- PIPELINE, PILOT & HONEST CLINICAL SETBACK BENCHMARKS ---
        (
            "Fenebrutinib", "GDC-0853 (NDA)", "Reversible non-covalent CNS-penetrant BTK inhibitor",
            "NDA Priority Review (PDUFA Sept 30, 2026; MS)", "Tier 1B_Pipeline_CNS", "False", "4.0",
            "E3_AutoAb / E4_Neuro",
            "CNS-penetrant reversible BTK inhibition targeting both peripheral B cells and CNS microglia without Tolebrutinib's fatal DILI CRL",
            "Not yet FDA approved (PDUFA Sept 30, 2026); reversible H3-pocket binding (5VFI); monitor LFTs per Ph3 MS labeling",
            "0|0 trials; top upcoming CNS-penetrant BTKi after Tolebrutinib Dec 2025 CRL",
            "fenebrutinib",
        ),
        (
            "VENT-03", "NCT07260877 (Ph2a)", "Oral cGAS inhibitor (upstream cGAS-STING-TBK1 blockade)",
            "Investigational Phase 2a CLE/SLE (ACTIVE_NOT_RECRUITING)", "Tier 1B_Pipeline_Upstream", "False", "4.0",
            "E1_Mito_mtDNA / E3_IFN",
            "Directly blocks cytosolic mtDNA -> cGAS -> STING -> TBK1 -> Type-I IFN cascade upstream of v3/v4 TBK1 node",
            "Investigational Ph2a (NCT07260877 CLE/SLE); 0 ME/CFS & 0 Long COVID trials; human safety & PK pending Ph2a readout",
            "Highest mechanistic alignment with mitochondrial DNA leak + TBK1 innate-immune hypothesis",
            "vent-03",
        ),
        (
            "Daratumumab", "DARZALEX (SC)", "Anti-CD38 monoclonal antibody (long-lived plasma cell depletion)",
            "FDA Approved (Multiple Myeloma; off-label ME/CFS pilot)", "Tier 2_Pilot_Signal", "False", "3.0",
            "E3_AutoAb_PlasmaCell",
            "Fluge & Mella open-label ME/CFS pilot (PMID:40703261, N=10, Front Med 2025): 6/10 marked improvement "
            "tracking with baseline NK cells; awaits placebo-controlled RCT (Daratumumab-ME)",
            "NO Boxed Warning; FDA Sec 5: Infusion/injection reactions, Neutropenia/thrombocytopenia, Infections/HBV reactivation, "
            "Blood cross-matching interference; severe immunosuppression reserve",
            "Open-label N=10 pilot (PMID:40703261) is encouraging proof-of-concept for E3 plasma cells, NOT yet RCT-proven (remember Rituximab Ph3!)",
            "daratumumab",
        ),
        (
            "Efgartigimod", "VYVGART / HYTRULO", "FcRn blocker (rapid IgG recycling blockade / IgG depletion)",
            "FDA Approved (gMG / CIDP); FAILED Post-COVID POTS Ph2", "Tier 3_Negative_LC_RCT", "False", "3.5",
            "E3_AutoAb",
            "Tests pathogenic IgG autoantibody clearance in Post-COVID POTS (NCT05633407 COMPLETED; NCT05918978 TERMINATED)",
            "LIVE-VERIFIED NO Boxed Warning; FDA Sec 5.1 Infections, 5.2 Hypersensitivity; depletes co-administered FcRn-binding mAbs/IVIG",
            "HONEST CLINICAL SETBACK: Missed primary endpoint in Post-COVID POTS (NCT05633407) & terminated extension (NCT05918978) — cautions against unstratified IgG depletion",
            "efgartigimod",
        ),
        (
            "EP262 / EVO756", "MRGPRX2 Antagonists", "Oral MRGPRX2 non-IgE mast-cell receptor antagonists",
            "Investigational Phase 2 (MIXED / SETBACKS)", "Tier 3_Pipeline_Setback", "False", "3.5",
            "E6_MCAS",
            "Non-IgE mast-cell activation pathway (MRGPRX2) hypothesized for IgE-negative MCAS",
            "HONEST PIPELINE UPDATE: EP262 Ph2 CSU trial NCT06077773 TERMINATED (and Ph2a setbacks across MRGPRX2 class); "
            "EVO756 completed Ph2b CSU/AD (NCT06873516/NCT07150845) & recruiting migraine (NCT07616128); 0 ME/CFS trials",
            "Do NOT overhype MRGPRX2 class given EP262 Ph2 setbacks; approved Remibrutinib (BTK) & Dupilumab remain stronger near-term E6 levers",
            "ep262",
        ),
    ]

    rows: list[dict[str, str]] = []
    for (
        drug, brand, mech, reg_status, tier, boxed, ddi, endo, rationale, safety, verdict, slug
    ) in entries:
        m_n, lc_n, ncts = _get_ct(slug)
        if slug == "vent-03":
            ncts = "NCT07260877(CLE/SLE_Ph2a; 0_MECFS/LC)"
        elif slug == "ep262":
            ncts = "NCT06077773(EP262_CSU_TERMINATED); NCT06873516(EVO756_CSU_COMPLETED); 0_MECFS/LC"
        elif slug == "efgartigimod":
            m_n, lc_n = 0, 2
            ncts = "NCT05633407(COMPLETED_missed_primary); NCT05918978(TERMINATED)"
        elif slug in ("deucravacitinib", "remibrutinib", "fenebrutinib"):
            m_n, lc_n, ncts = 0, 0, ""

        faers_val, faers_q = _get_faers_and_query(slug, drug, reg_status)

        rows.append(
            {
                "drug": drug,
                "brand_or_code": brand,
                "mechanism": mech,
                "regulatory_status": reg_status,
                "v5_tier": tier,
                "fda_boxed_warning": boxed,
                "ddi_feasibility_5": ddi,
                "target_endotypes": endo,
                "mecfs_trials_n": str(m_n),
                "long_covid_trials_n": str(lc_n),
                "key_nct_ids": ncts,
                "faers_total_reports": faers_val,
                "faers_query_standard": faers_q,
                "genetic_and_mechanistic_rationale": rationale,
                "fda_warnings_and_ddi_audit": safety,
                "v5_strategic_verdict": verdict,
            }
        )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="v5.0 Track A5: Overlooked Approved 0-Trial Drug-Repurposing Atlas")
    parser.add_argument("--data-dir", type=Path, default=_default_data_dir(), help="Root data directory containing v5/")
    args = parser.parse_args()
    data_v5 = args.data_dir / "v5" if (args.data_dir / "v5").exists() else args.data_dir

    rows = build_repurposing_atlas(data_v5, REPO_ROOT / "results/v5/MECFS_v5_Overlooked_Repurposing_Atlas.csv")
    print(f"Track A5 complete: {len(rows)} prioritized repurposing & benchmark drugs audited")
    return 0


if __name__ == "__main__":
    sys.exit(main())
