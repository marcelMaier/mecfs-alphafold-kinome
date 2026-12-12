"""
Complete 16-Supplement ME/CFS Evidence, Bioavailability & Co-Medication DDI Audit.

Synthesizes verified PubChem physicochemical properties (MW, XLogP, TPSA, HBD, HBA),
real clinical trial evidence (ME/CFS & Long COVID RCTs, explicitly documenting statistical
confounders, null Phase 3 results, and duplicate cohorts), pharmacokinetic/BBB barriers,
and ME/CFS/POTS/MCAS safety & co-medication DDI hazards (especially ivabradine CYP3A4,
beta-blockers, warfarin, MCAS histamine/DAO triggers, and Vitamin B6 sensory neuropathy).

Includes live-verified entries for Sulforaphane (KEAP1/NRF2 parallel to Dimethyl fumarate)
and TUDCA (ER-stress/UPR chemical chaperone parallel to 4-PBA/WASF3 axis).

License: MIT (script). Output CSV under CC BY-NC 4.0. Not medical advice.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_PUBCHEM_JSON = (
    Path(os.environ.get("MECFS_V4_DATA_DIR", str(REPO_ROOT / "data" / "v4")))
    / "supplements"
    / "pubchem"
    / "supplements_pubchem_props.json"
)
OUT_CSV = REPO_ROOT / "results" / "v4" / "MECFS_v4_Supplements_Evidence_DDI_Audit.csv"

# 16 ME/CFS supplements with verified PubChem CIDs, PMIDs, NCTs, confounders, DDIs & scores
# evidence_score (0-5): 5=Replicated multi-center DB-RCT, 4=Single positive DB-RCT (needs indep. repl.),
#   3=Small/single-blind/biomarker-backed RCT or active Phase 2, 2=Open-label/within-group-only/confounded,
#   1=Preclinical/mechanistic/uncontrolled pilot only, 0=High-quality NULL RCT (no efficacy vs placebo)
# risk_ddi_score (0-5): 0=Minimal risk/no CYP DDI, 1=Mild GI/minor caution, 2=Moderate formulation/mineral/MCAS caution,
#   3=Notable subgroup hazard (MCAS/neuropathy/TMAO/anticoagulant), 4=High DDI or toxicity hazard (e.g. CYP3A4/P-gp/ivabradine or chronic B6 neuropathy)
SUPPLEMENTS_16 = [
    {
        "supplement": "Oxaloacetate (Anhydrous Enol-OAA)",
        "pubchem_key": "Oxaloacetate",
        "cid": 970,
        "MW": 132.07,
        "XLogP": -0.6,
        "TPSA": 91.7,
        "HBD": 2,
        "HBA": 5,
        "mechanistic_axis_link": "TCA cycle anaplerosis / cytosolic NADH->NAD+ redox shuttle (E2 Bioenergetic endotype)",
        "oral_bioavailability_bbb": "Hydrophilic keto-acid (MW 132); rapidly metabolized in GI/liver unless stabilized as anhydrous enol-OAA; high dose (2,000 mg/d) required; high cost",
        "clinical_evidence_tier": "Tier 2 - Single Positive ME/CFS DB-RCT (Needs Independent Replication)",
        "evidence_score_0_5": 3.5,
        "risk_ddi_score_0_5": 1.0,
        "verified_pmids_ncts": "PMID:39664752 (RESTORE ME, NCT05273372, n=82); PMID:35764955 (open-label); PMID:41132887",
        "trial_findings_and_confounders": "RESTORE ME DB-RCT (n=82, 2,000 mg/d, 3 mo): >25% fatigue reduction vs ~10% control (p=0.0039); 40.5% enhanced responders (~63% drop). CAVEAT: industry-funded/proprietary formulation (Terra Biological), single center; independent multi-center replication still pending.",
        "mecfs_ddi_and_safety_warnings": "Well tolerated in 3-mo RCT (mild GI discomfort); no major CYP450/P-gp DDIs known with ivabradine, beta-blockers, or LDN; major practical barrier is high out-of-pocket cost.",
        "verdict_for_patients_and_trials": "Most encouraging preliminary ME/CFS RCT signal to date, but awaits independent non-commercial Phase 3 replication before broad clinical endorsement.",
    },
    {
        "supplement": "Creatine Monohydrate",
        "pubchem_key": "Creatine",
        "cid": 586,
        "MW": 131.13,
        "XLogP": -1.2,
        "TPSA": 90.4,
        "HBD": 3,
        "HBA": 3,
        "mechanistic_axis_link": "Phosphocreatine ATP buffer in skeletal muscle & brain (E2 Skeletal Muscle Na+/Bioenergetic endotype)",
        "oral_bioavailability_bbb": "High oral absorption via SLC6A8 transporter; slow BBB uptake (high doses 16 g/d or prolonged 5-6 g/d raise brain Cr on 3T MRS)",
        "clinical_evidence_tier": "Tier 2 - Positive PCC Pilot RCT + Objective ME/CFS 3T Brain MRS",
        "evidence_score_0_5": 3.5,
        "risk_ddi_score_0_5": 1.0,
        "verified_pmids_ncts": "PMID:41958909 (PCC RCT, n=67); PMID:39408275 (ME/CFS 3T MRS, n=14); PMID:37970399 (6-mo PCC)",
        "trial_findings_and_confounders": "2026 PCC RCT (n=67): 6 g/d improved fatigue (DiD -2.05, p=0.005) & handgrip (+4.40 kgf, p=0.037) — CAVEAT: combined with 3x/wk exercise (risky for PEM-prone ME/CFS!). 2024 ME/CFS open-label 3T MRS (16 g/d, n=14): raised brain pgACC (p=0.004) & DLPFC (p=0.012) Cr and handgrip (p=0.0004). Needs standalone placebo-controlled ME/CFS RCT without forced exercise.",
        "mecfs_ddi_and_safety_warnings": "Excellent safety profile & zero CYP/P-gp DDIs with ME/CFS/POTS drugs; raises serum creatinine artifactually (does NOT equal kidney injury — check cystatin C); mild water retention/GI bloating; caution in preexisting chronic kidney disease.",
        "verdict_for_patients_and_trials": "Low-cost, DDI-clean, biomarker-supported candidate (3-5 g/d standard dose); needs blinded ME/CFS RCT without exercise confounder.",
    },
    {
        "supplement": "Coenzyme Q10 (Ubiquinol/Ubiquinone) + NADH",
        "pubchem_key": "CoQ10",
        "cid": 5281915,
        "MW": 863.3,
        "XLogP": 19.4,
        "TPSA": 52.6,
        "HBD": 0,
        "HBA": 4,
        "mechanistic_axis_link": "Mitochondrial electron transport chain Complex I/III & redox cofactor (E2/E3 Bioenergetic-Redox)",
        "oral_bioavailability_bbb": "EXTREME lipophilicity for CoQ10 (MW 863, XLogP 19.4 -> <5% dry-powder absorption; ubiquinol/lipid softgel essential); NADH (MW 665, XLogP -5.7, TPSA 318) degrades in gastric acid unless enteric-coated",
        "clinical_evidence_tier": "Tier 2B - DB-RCTs with Within-Group Reporting & Duplicate-Cohort Caveats",
        "evidence_score_0_5": 2.5,
        "risk_ddi_score_0_5": 2.0,
        "verified_pmids_ncts": "PMID:34444817 (n=207 DB-RCT); PMID:25386668 & PMID:26212172 (SAME cohort NCT02063126, n=73)",
        "trial_findings_and_confounders": "CRITICAL AUDIT: (1) PMID:25386668 (2015) and PMID:26212172 (2016) report the SAME single Spanish cohort (NCT02063126, n=73) — must NOT be double-counted as 2 independent RCTs! (2) PMID:34444817 (n=207, 200 mg CoQ10 + 20 mg NADH) reported significant WITHIN-GROUP pre-vs-post reductions (cognitive fatigue p<0.001, FIS-40 p=0.022, SF-36 p<0.05) rather than clean between-group ANCOVA superiority vs placebo.",
        "mecfs_ddi_and_safety_warnings": "Generally well tolerated (mild insomnia/GI); CoQ10 is structurally similar to Vitamin K2 -> CAN ANTAGONIZE WARFARIN/COUMARINS (monitor INR closely!); may mildly lower blood pressure (caution in orthostatic hypotension).",
        "verdict_for_patients_and_trials": "Widely tried and relatively safe (except warfarin INR interaction), but clinical evidence is weaker than often advertised due to within-group-only statistics and duplicate cohort publications.",
    },
    {
        "supplement": "Vitamin D3 (Cholecalciferol)",
        "pubchem_key": "Cholecalciferol",
        "cid": 5280795,
        "MW": 384.6,
        "XLogP": 7.9,
        "TPSA": 20.2,
        "HBD": 1,
        "HBA": 1,
        "mechanistic_axis_link": "VDR immunomodulation, antimicrobial peptides, bone/muscle health (housebound deficiency prevention)",
        "oral_bioavailability_bbb": "Lipophilic (XLogP 7.9); well absorbed with fat-containing meal; reliably measured via serum 25(OH)D",
        "clinical_evidence_tier": "Tier 2B - Deficiency Repletion Supported; 2026 RCT Heavily Confounded",
        "evidence_score_0_5": 2.0,
        "risk_ddi_score_0_5": 1.5,
        "verified_pmids_ncts": "PMID:41683343 (2026 open-label RCT, n=91); PMID:25455721 (2015 DB-RCT NULL); PMID:40090177",
        "trial_findings_and_confounders": "CRITICAL CONFOUNDER AUDIT: 2026 open-label RCT (PMID:41683343, n=91, baseline 25(OH)D <30 ng/mL) reported -6.7 vs -1.2 symptoms (p<0.001), BUT randomized patients to unblinded multimodal 'replacement guidance' bundling 25 ug/d D3 + diet counseling + sun exposure + EXERCISE vs control! By contrast, earlier double-blind RCT (PMID:25455721) showed no vascular/fatigue benefit.",
        "mecfs_ddi_and_safety_warnings": "Safe & medically appropriate to correct lab-verified deficiency (<30 ng/mL) under serum 25(OH)D monitoring; AVOID unmonitored megadoses (>4,000-10,000 IU/d chronic -> hypercalcemia, nephrocalcinosis, arrhythmia); caution with thiazide diuretics or digoxin.",
        "verdict_for_patients_and_trials": "Test serum 25(OH)D and correct documented deficiency (especially in housebound/bedbound patients), but do NOT mistake the confounded 2026 open-label trial for a standalone ME/CFS cure.",
    },
    {
        "supplement": "N-Acetylcysteine (NAC)",
        "pubchem_key": "N-Acetylcysteine",
        "cid": 12035,
        "MW": 163.20,
        "XLogP": 0.4,
        "TPSA": 67.4,
        "HBD": 3,
        "HBA": 4,
        "mechanistic_axis_link": "Glutathione (GSH) precursor / brain oxidative stress (E3 Innate-Redox endotype; complements DMF/NRF2)",
        "oral_bioavailability_bbb": "Low oral bioavailability (~6-10%) due to extensive first-pass deacetylation to cysteine; crosses BBB slowly to replenish cortical GSH on 1H-MRS",
        "clinical_evidence_tier": "Tier 2 - Active Phase 2 ME/CFS RCT Underway (NCT04542161, n=95)",
        "evidence_score_0_5": 2.5,
        "risk_ddi_score_0_5": 3.0,
        "verified_pmids_ncts": "NCT04542161 (Phase 2 ME/CFS NAC, n=95, ACTIVE_NOT_RECRUITING); PMID:39944180; PMID:24769125",
        "trial_findings_and_confounders": "Brain cortical GSH deficit documented on 1H-MRS by Shungu group; ongoing Phase 2 ME/CFS RCT NCT04542161 (n=95, active/not recruiting) will provide definitive efficacy readout. Currently no completed large ME/CFS DB-RCT readout.",
        "mecfs_ddi_and_safety_warnings": "CRITICAL MCAS HAZARD: NAC can liberate histamine from mast cells and inhibit diamine oxidase (DAO) -> frequent flushing, headaches, bronchospasm, or flares in the ~25% ME/CFS+MCAS subgroup (PMID:41300853)! Also potentiates nitroglycerin hypotension/headache and can irritate gastric mucosa/reflux.",
        "verdict_for_patients_and_trials": "Mechanistically strong redox candidate awaiting NCT04542161 readout, BUT strictly screen for MCAS/histamine intolerance before any physician-supervised trial.",
    },
    {
        "supplement": "Vitamin B12 (Cobalamin) + B-Complex / B6 Audit",
        "pubchem_key": "Methylcobalamin",
        "cid": 10898559,
        "MW": 1344.4,
        "XLogP": None,
        "TPSA": 452.0,
        "HBD": 9,
        "HBA": 20,
        "mechanistic_axis_link": "One-carbon methylation, myelin synthesis, homocysteine clearance (deficiency exclusion)",
        "oral_bioavailability_bbb": "Macrocycle (MW 1344, TPSA 452): requires intrinsic factor (IF) for active ileal uptake (~1-2% passive diffusion at high oral doses); injectable IM/SC bypasses GI malabsorption",
        "clinical_evidence_tier": "Tier 0 (Oral B-Complex NULL Phase 3 PreVitaCOV p=0.85) / Deficiency Repletion Only",
        "evidence_score_0_5": 0.5,
        "risk_ddi_score_0_5": 3.5,
        "verified_pmids_ncts": "PMID:42964321 (PreVitaCOV Phase 3 DB-RCT, NCT05638633, n=310: NULL p=0.85); PMID:25902009 (uncontrolled B12 survey n=38)",
        "trial_findings_and_confounders": "DEFINITIVE NULL PHASE 3: German PreVitaCOV 2x2 factorial DB-RCT (PMID:42964321, n=310) tested B1 100mg + B6 50mg + B12 500ug/d -> ZERO benefit over placebo (PROMIS MD -0.1, 95% CI -1.2 to +1.0, p=0.85). Earlier Regland B12 injection survey (PMID:25902009, n=38) was uncontrolled/retrospective.",
        "mecfs_ddi_and_safety_warnings": "CRITICAL VITAMIN B6 NEUROPATHY HAZARD: B12 itself is very safe, BUT OTC 'B-complex' products frequently contain 25-100 mg/d pyridoxine (Vitamin B6) — exceeding the EFSA Tolerable Upper Limit (12 mg/d)! Chronic excess B6 causes axonal sensory peripheral neuropathy (tingling, burning, ataxia) that mimics or worsens ME/CFS small-fiber neuropathy!",
        "verdict_for_patients_and_trials": "Oral B1/B6/B12 complex is PROVEN NULL in Phase 3 (PreVitaCOV p=0.85). Correct lab-confirmed B12 deficiency (holoTC/MMA) with standalone B12, and AVOID high-dose chronic Vitamin B6!",
    },
    {
        "supplement": "Thiamine (Vitamin B1 / Sulbutiamine / TTFD)",
        "pubchem_key": "Thiamine",
        "cid": 1130,
        "MW": 265.36,
        "XLogP": 1.0,
        "TPSA": 104.0,
        "HBD": 2,
        "HBA": 5,
        "mechanistic_axis_link": "Pyruvate dehydrogenase (PDH) & alpha-ketoglutarate dehydrogenase cofactor (E2 Bioenergetic)",
        "oral_bioavailability_bbb": "Thiamine HCl/nitrate has saturable intestinal transport (SLC19A2/3, <5% absorption above 50 mg); lipophilic derivatives (benfotiamine, TTFD) raise tissue levels higher",
        "clinical_evidence_tier": "Tier 0 - Oral B1 (100 mg/d in PreVitaCOV) NULL (p=0.85); No Standalone ME/CFS RCT",
        "evidence_score_0_5": 0.5,
        "risk_ddi_score_0_5": 1.0,
        "verified_pmids_ncts": "PMID:42964321 (PreVitaCOV Phase 3, 100 mg B1 in B-complex: NULL p=0.85)",
        "trial_findings_and_confounders": "PreVitaCOV Phase 3 tested 100 mg/d thiamine nitrate (in B1/B6/B12 arm, n=310) with completely null efficacy (p=0.85). Anecdotal 'high-dose TTFD/megadose B1' protocols have ZERO controlled ME/CFS RCTs.",
        "mecfs_ddi_and_safety_warnings": "Oral thiamine has very low toxicity and no major CYP450 DDIs; high-dose lipophilic TTFD can cause paradoxical fatigue/headache/insomnia or sulfur intolerance in sensitive patients; ensure adequate magnesium & potassium cofactors if supplementing.",
        "verdict_for_patients_and_trials": "No controlled efficacy signal beyond correcting true B1 deficiency; standard oral B1 failed in PreVitaCOV Phase 3.",
    },
    {
        "supplement": "Nicotinamide Riboside (NR)",
        "pubchem_key": "Nicotinamide_Riboside",
        "cid": 439924,
        "MW": 255.25,
        "XLogP": -1.8,
        "TPSA": 117.0,
        "HBD": 4,
        "HBA": 5,
        "mechanistic_axis_link": "NAD+ salvage pathway precursor (SIRT1/PARP/mitochondrial bioenergetics)",
        "oral_bioavailability_bbb": "Confirmed target engagement in humans: 2,000 mg/d raises whole-blood NAD+ 2.6-3.1x within 5-10 weeks (PMID:41357333), though CNS penetration remains uncertain",
        "clinical_evidence_tier": "Tier 0 - NULL Double-Blind RCT vs Placebo Despite 3x NAD+ Elevation",
        "evidence_score_0_5": 0.5,
        "risk_ddi_score_0_5": 1.5,
        "verified_pmids_ncts": "PMID:41357333 (2025 Long COVID DB-RCT, NCT04809974, n=58, 2,000 mg/d: NULL vs placebo)",
        "trial_findings_and_confounders": "LANDMARK NEGATIVE DB-RCT (PMID:41357333, n=58, 24 wks): Despite raising blood NAD+ 2.6-3.1x, NR produced ZERO between-group benefit over placebo on cognition (p=0.47-0.74), fatigue (p=0.59), sleep (p=0.69), anxiety (p=0.84), or depression (p=0.20), AND had high dropout (32.4% at 10w, 51.4% at 20w vs 14.3% placebo)! Post-hoc pooled within-group claims do not override null primary RCT.",
        "mecfs_ddi_and_safety_warnings": "Generally safe biochemically (no major CYP DDIs), but 51.4% dropout & GI/flushing/cost burden without proven clinical superiority over placebo; theoretical caution in active malignancy.",
        "verdict_for_patients_and_trials": "Clean proof that raising peripheral blood NAD+ 3x does NOT automatically relieve post-viral fatigue or brain fog — low value for money based on current RCT data.",
    },
    {
        "supplement": "Acetyl-L-Carnitine (ALC) / L-Carnitine",
        "pubchem_key": "Acetyl-L-Carnitine",
        "cid": 7045767,
        "MW": 203.24,
        "XLogP": 0.4,
        "TPSA": 66.4,
        "HBD": 0,
        "HBA": 4,
        "mechanistic_axis_link": "Mitochondrial fatty-acid beta-oxidation shuttle (CPT1/CPT2; E2/E3 metabolomic acylcarnitine deficit)",
        "oral_bioavailability_bbb": "Moderate oral absorption (~15-20% via OCTN2); ALC crosses BBB more readily than free L-carnitine",
        "clinical_evidence_tier": "Tier 2B - Open-Label Comparative Study Only (No Placebo Arm)",
        "evidence_score_0_5": 2.0,
        "risk_ddi_score_0_5": 2.0,
        "verified_pmids_ncts": "PMID:15039515 (2004 open-label n=90, no placebo); PMID:21205027 (acylcarnitine deficit); PMID:38674921",
        "trial_findings_and_confounders": "2004 Dutch study (PMID:15039515, n=90, 24 wks) compared 2 g/d ALC vs 2 g/d propionyl-L-carnitine vs combo with NO placebo control arm (ALC improved mental fatigue, PLC general fatigue — vulnerable to unblinded expectation bias). Still lacks modern placebo-controlled ME/CFS RCT.",
        "mecfs_ddi_and_safety_warnings": "Gut microbiota convert unabsorbed oral L-carnitine into TMAO (cardiovascular risk marker); can antagonize cellular thyroid hormone uptake (monitor TSH/fT4 in hypothyroidism on levothyroxine); rare agitation/insomnia or lowered seizure threshold; may potentiate warfarin.",
        "verdict_for_patients_and_trials": "Plausible mitochondrial fatty-acid shuttle support, but unproven in placebo-controlled ME/CFS RCTs; monitor thyroid status & TMAO risk if used long-term.",
    },
    {
        "supplement": "Luteolin (Ultramicronized PEA + Luteolin)",
        "pubchem_key": "Luteolin",
        "cid": 5280445,
        "MW": 286.24,
        "XLogP": 1.4,
        "TPSA": 107.0,
        "HBD": 4,
        "HBA": 6,
        "mechanistic_axis_link": "Mast-cell stabilization & microglial/neuroinflammation suppression (E5 Neuroimmune & E6 MCAS)",
        "oral_bioavailability_bbb": "Native luteolin has very poor oral bioavailability (<5%, TPSA 107, rapid glucuronidation); clinical trials use co-ultramicronized PEA-LUT (700/70 mg) or liposomal formulations",
        "clinical_evidence_tier": "Tier 2B - Long COVID Olfaction/Memory RCTs (Co-Formulated PEA-LUT); 0 ME/CFS RCTs",
        "evidence_score_0_5": 2.0,
        "risk_ddi_score_0_5": 2.0,
        "verified_pmids_ncts": "PMID:36010630 (Long COVID PEA-LUT RCT); PMID:35450527; PMID:37189728; PMID:33847020",
        "trial_findings_and_confounders": "Italian RCTs of co-ultramicronized PEA+Luteolin (PMID:36010630, 35450527) showed improved olfactory recovery and exploratory memory in Long COVID, but ZERO placebo-controlled RCTs exist in classic ME/CFS or for PEM/fatigue endpoints.",
        "mecfs_ddi_and_safety_warnings": "Generally well tolerated; milder CYP/P-gp interaction profile than quercetin, but concentrated flavonoid extracts still inhibit CYP1A2/CYP2C9/UGTs in vitro — separate from narrow-therapeutic-index drugs and review with physician.",
        "verdict_for_patients_and_trials": "Reasonable exploratory research candidate for MCAS/neuroinflammation subgroups (especially ultramicronized PEA+LUT), but unproven for ME/CFS fatigue or PEM.",
    },
    {
        "supplement": "Quercetin",
        "pubchem_key": "Quercetin",
        "cid": 5280343,
        "MW": 302.23,
        "XLogP": 1.5,
        "TPSA": 127.0,
        "HBD": 5,
        "HBA": 7,
        "mechanistic_axis_link": "Mast-cell stabilization, weak senolytic/antioxidant (E6 MCAS — frequently self-prescribed)",
        "oral_bioavailability_bbb": "Very poor oral bioavailability (<2-5% aglycone; TPSA 127, 5 HBD, rapid first-pass sulfation/glucuronidation); phytosome increases plasma exposure ~10-20x (also increasing DDI risk!)",
        "clinical_evidence_tier": "Tier 1 - Pragmatic Unblinded Long COVID Study Only; ZERO ME/CFS RCTs",
        "evidence_score_0_5": 1.0,
        "risk_ddi_score_0_5": 4.5,
        "verified_pmids_ncts": "PMID:42653699 (2026 pragmatic unblinded LC quercetin+curcumin); PMID:29127724 (safety); PMID:26343418 & PMID:39078118 (CYP/P-gp DDIs)",
        "trial_findings_and_confounders": "ZERO blinded ME/CFS RCTs. Only a 2026 unblinded real-world Long COVID study combined with curcumin (PMID:42653699). High mismatch between widespread patient use and lack of ME/CFS clinical proof.",
        "mecfs_ddi_and_safety_warnings": "HIGH-PRIORITY ME/CFS/POTS DDI HAZARD: Quercetin inhibits CYP3A4, CYP2C8, OATP, and P-glycoprotein (PMID:29127724, 39078118)! STRICTLY AVOID WITH IVABRADINE (exclusively CYP3A4-cleared -> risk of severe symptomatic bradycardia, QT prolongation & arrhythmia)! Also alters beta-blocker (propranolol/metoprolol/bisoprolol), fludrocortisone, midodrine, cyclosporine, and DOAC levels; potential nephrotoxicity at megadoses (>1 g/d).",
        "verdict_for_patients_and_trials": "UNFAVORABLE RISK-BENEFIT IN POLYPHARMACY: Unproven in ME/CFS while posing a serious, under-recognized CYP3A4/P-gp DDI hazard for POTS/ME/CFS patients on ivabradine or beta-blockers!",
    },
    {
        "supplement": "Alpha-Lipoic Acid (R-ALA / ALA)",
        "pubchem_key": "Alpha-Lipoic_Acid",
        "cid": 864,
        "MW": 206.3,
        "XLogP": 1.7,
        "TPSA": 87.9,
        "HBD": 1,
        "HBA": 4,
        "mechanistic_axis_link": "Mitochondrial PDH/KGDH disulfide cofactor & mild NRF2 activator (E2/E3 Bioenergetic-Redox)",
        "oral_bioavailability_bbb": "Moderate oral absorption (~30%, reduced by food; take fasting); amphipathic, crosses BBB",
        "clinical_evidence_tier": "Tier 1 - Unblinded Observational CoQ10+ALA Long COVID Only; 0 ME/CFS RCTs",
        "evidence_score_0_5": 1.0,
        "risk_ddi_score_0_5": 2.0,
        "verified_pmids_ncts": "PMID:35994177 (2023 observational CoQ10+ALA in Long COVID, unblinded)",
        "trial_findings_and_confounders": "Only an unblinded prospective observational Long COVID study combined with CoQ10 (PMID:35994177); zero randomized placebo-controlled ME/CFS trials.",
        "mecfs_ddi_and_safety_warnings": "Chelates divalent minerals & impairs levothyroxine absorption (separate by >=4h); can lower blood glucose (hypoglycemia with insulin/sulfonylureas); rare Insulin Autoimmune Syndrome (Hirata disease) in HLA-DRB1*04:06 carriers; GI reflux/heartburn.",
        "verdict_for_patients_and_trials": "Unproven in ME/CFS RCTs; if trialed for neuropathic symptoms, monitor glucose and separate from thyroid medication.",
    },
    {
        "supplement": "D-Ribose",
        "pubchem_key": "D-Ribose",
        "cid": 10975657,
        "MW": 150.13,
        "XLogP": -2.5,
        "TPSA": 90.2,
        "HBD": 4,
        "HBA": 5,
        "mechanistic_axis_link": "Pentose-phosphate purine nucleotide/ATP resynthesis precursor (E2 Bioenergetic)",
        "oral_bioavailability_bbb": "High oral absorption (~88-100%) as a 5-carbon sugar; rapidly phosphorylated in peripheral tissues",
        "clinical_evidence_tier": "Tier 1 - Uncontrolled 2006 Pilot Only (ZERO Placebo RCTs in 20 Years)",
        "evidence_score_0_5": 1.0,
        "risk_ddi_score_0_5": 1.5,
        "verified_pmids_ncts": "PMID:17109576 (2006 open-label uncontrolled pilot, n=41, 5 g t.i.d.)",
        "trial_findings_and_confounders": "Single 2006 uncontrolled open-label pilot (PMID:17109576, n=41 mixed FM/CFS, no placebo group). Remarkably, ZERO randomized placebo-controlled ME/CFS trials have verified this signal in 20 years.",
        "mecfs_ddi_and_safety_warnings": "No CYP450 DDIs, but causes transient post-dose HYPOGLYCEMIA (take with food/meals; caution in diabetics), can elevate serum uric acid (gout risk), and causes diarrhea/nausea at 15 g/d.",
        "verdict_for_patients_and_trials": "Historically popular but remains unvalidated by any placebo-controlled ME/CFS trial after two decades.",
    },
    {
        "supplement": "Melatonin",
        "pubchem_key": "Melatonin",
        "cid": 896,
        "MW": 232.28,
        "XLogP": 0.8,
        "TPSA": 54.1,
        "HBD": 2,
        "HBA": 2,
        "mechanistic_axis_link": "Circadian phase-shifting (MT1/MT2) — intersects AFK CSNK1D -> PER2 circadian axis (E5)",
        "oral_bioavailability_bbb": "Low/variable oral bioavailability (~15% high first-pass CYP1A2 metabolism), but rapid lipophilic BBB crossing (MW 232, TPSA 54)",
        "clinical_evidence_tier": "Tier 0 (Core ME/CFS Fatigue NULL) / Symptomatic Circadian Sleep Aid Only",
        "evidence_score_0_5": 1.0,
        "risk_ddi_score_0_5": 2.0,
        "verified_pmids_ncts": "PMID:12423324 (2002 controlled crossover trial, n=30, 5 mg evening: NO CFS symptom improvement)",
        "trial_findings_and_confounders": "Controlled crossover study (PMID:12423324, n=30, 5 mg melatonin + phototherapy) showed ZERO improvement in core CFS fatigue/pain symptoms. Useful only as a low-dose (0.3-1 mg) circadian timing aid for comorbid delayed sleep phase, NOT disease modification.",
        "mecfs_ddi_and_safety_warnings": "CYP1A2 substrate: fluvoxamine increases melatonin exposure ~17-fold (severe next-day grogginess); additive sedation with CNS depressants/trazodone; mild blood-pressure/anticoagulant interactions; OTC supplement doses often deviate widely from label.",
        "verdict_for_patients_and_trials": "Proven null for core ME/CFS fatigue; restrict to low-dose physician-guided circadian sleep-onset support while checking CYP1A2 interactions.",
    },
    {
        "supplement": "Sulforaphane (Glucoraphanin + Myrosinase)",
        "pubchem_key": "Sulforaphane",
        "cid": 5350,
        "MW": 177.3,
        "XLogP": 1.4,
        "TPSA": 80.7,
        "HBD": 0,
        "HBA": 4,
        "mechanistic_axis_link": "DIRECT NRF2/KEAP1 Cys151 PARALLEL TO #1 v3 REPURPOSING CANDIDATE DIMETHYL FUMARATE (E3 Innate-Redox)",
        "oral_bioavailability_bbb": "Small, drug-like electrophile (MW 177, XLogP 1.4, TPSA 80.7, 0 HBD); ~70% oral absorption when active myrosinase converts glucoraphanin (drops to <10% without myrosinase); crosses BBB",
        "clinical_evidence_tier": "Tier 1 - Strong Mechanistic NRF2/DMF Parallel; 0 Completed ME/CFS RCTs",
        "evidence_score_0_5": 1.5,
        "risk_ddi_score_0_5": 1.5,
        "verified_pmids_ncts": "PMID:29242678 (KEAP1/NRF2); PMID:41754227 (2026 DB-RCT muscle recovery); PMID:42654231 (2026 LC PEM redox); PMID:39028412 (SFX-01 RCT)",
        "trial_findings_and_confounders": "Live PubMed audit confirms ZERO completed ME/CFS RCTs, though a 2026 DB-RCT showed broccoli glucoraphanin improved recovery from eccentric muscle damage (PMID:41754227) and a 2026 Nutrients review highlights NRF2 redox targeting for Long COVID PEM (PMID:42654231). Directly mirrors our v3 #1 repurposing lead Dimethyl fumarate (KEAP1->NRF2) at lower potency.",
        "mecfs_ddi_and_safety_warnings": "Generally well tolerated at standardized 10-40 mg sulforaphane-yield doses (mild GI/bloating); induces Phase II enzymes & mildly modulates CYP1A2; theoretical goitrogenic effect only with massive raw crucifer intake + severe iodine deficiency; quality varies wildly across OTC brands (requires active myrosinase).",
        "verdict_for_patients_and_trials": "High-priority preclinical/nutraceutical bridge to our v3 DMF/NRF2 hypothesis — warrants a biomarker-stratified ME/CFS pilot RCT (measuring NQO1/HO-1/GSH), not yet clinically proven.",
    },
    {
        "supplement": "TUDCA (Tauroursodeoxycholic Acid)",
        "pubchem_key": "TUDCA",
        "cid": 9848818,
        "MW": 499.7,
        "XLogP": 3.6,
        "TPSA": 132.0,
        "HBD": 4,
        "HBA": 6,
        "mechanistic_axis_link": "DIRECT ER-STRESS / UPR CHEMICAL CHAPERONE PARALLEL TO 4-PBA / WASF3 AXIS (E2 Skeletal Muscle)",
        "oral_bioavailability_bbb": "Conjugated bile acid (MW 499.7, TPSA 132); absorbed via ileal ASBT enterohepatic transport (~50-70%); measurable CSF penetration in human ALS trials",
        "clinical_evidence_tier": "Tier 1 - Strong ER-Stress/WASF3 Parallel; 0 ME/CFS RCTs (ALS Phase 3 Failed!)",
        "evidence_score_0_5": 1.0,
        "risk_ddi_score_0_5": 2.0,
        "verified_pmids_ncts": "PMID:38909349 (2024 4-PBA+TUDCA ALS Phase 3 PHOENIX failure); PMID:35659112 (ER-stress review); PMID:38053196",
        "trial_findings_and_confounders": "Live PubMed audit confirms ZERO ME/CFS or Long COVID clinical trials. Mechanistically parallels 4-PBA (which reduced WASF3 & improved exercise tolerance in preclinical mice, Hwang et al. PNAS 2023). CRITICAL REALITY CHECK: the FDA-approved 4-PBA + TUDCA combo (AMX0035/Relyvrio) FAILED its confirmatory Phase 3 PHOENIX trial in ALS and was withdrawn (PMID:38909349) — a stark reminder that ER-stress plausibility never guarantees clinical efficacy.",
        "mecfs_ddi_and_safety_warnings": "Common GI loose stools/diarrhea (bile-acid effect); alters enterohepatic bile pool -> may modify absorption of fat-soluble vitamins, cyclosporine, or lipophilic drugs; avoid combining with alcohol (liver stress) or cholestyramine/bile-acid binders; OTC purity/dosing unregulated.",
        "verdict_for_patients_and_trials": "Mechanistically intriguing ER-stress/WASF3 research parallel, but completely untested in ME/CFS and sobered by Phase 3 failure of 4-PBA+TUDCA in ALS — strictly preclinical/investigational.",
    },
]


def build_supplements_audit(pubchem_json: Path) -> list[dict]:
    # Cross-check local PubChem JSON values against our curated 16-row table for zero drift
    if pubchem_json.exists():
        pc_list = json.loads(pubchem_json.read_text(encoding="utf-8"))
        pc_map = {item["supplement"]: item for item in pc_list}
        for row in SUPPLEMENTS_16:
            key = row["pubchem_key"]
            if key in pc_map:
                assert int(pc_map[key]["cid"]) == int(row["cid"]), f"CID mismatch for {key}"
                row["MW"] = float(pc_map[key]["MW"])
                row["XLogP"] = pc_map[key]["XLogP"] if pc_map[key]["XLogP"] is not None else ""
                row["TPSA"] = float(pc_map[key]["TPSA"])
                row["HBD"] = int(pc_map[key]["HBD"])
                row["HBA"] = int(pc_map[key]["HBA"])

    out_rows = []
    for r in SUPPLEMENTS_16:
        rec = {k: v for k, v in r.items() if k != "pubchem_key"}
        if rec["XLogP"] is None:
            rec["XLogP"] = ""
        out_rows.append(rec)

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    print(f"Wrote {len(out_rows)} verified supplements -> {OUT_CSV}")
    for r in out_rows:
        print(
            f"  {r['supplement'][:38]:38s} | CID={r['cid']:8d} | Ev={r['evidence_score_0_5']:.1f}/5 "
            f"| Risk/DDI={r['risk_ddi_score_0_5']:.1f}/5 | {r['clinical_evidence_tier'][:42]}"
        )
    return out_rows


def main() -> None:
    parser = argparse.ArgumentParser(description="16-Supplement ME/CFS Evidence & DDI Audit")
    parser.add_argument("--pubchem-json", type=Path, default=DEFAULT_PUBCHEM_JSON)
    args = parser.parse_args()
    build_supplements_audit(args.pubchem_json)


if __name__ == "__main__":
    main()
