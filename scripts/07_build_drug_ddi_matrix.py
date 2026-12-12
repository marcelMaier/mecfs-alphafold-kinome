"""
07_build_drug_ddi_matrix.py
Synthesizes live OpenFDA FAERS counts (separate MedDRA PTs, zero double-counting),
FDA label DDI/QT/warning audits, ClinicalTrials.gov RECLAIM (NCT05513560) status,
target engagement (unbound Cmax_u vs IC50/Kd), ME/CFS co-medication DDI safety
(ivabradine, beta-blockers, LDN, pyridostigmine, fludrocortisone, midodrine),
and clearly separated community anecdotal reports into:
  results/MECFS_v3_Drug_Safety_DDI_Matrix.csv
"""
import csv
import json
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def _env_path(var: str, default: Path) -> Path:
    val = (os.environ.get(var) or "").strip()
    return Path(val) if val else default


DATA = _env_path("MECFS_DATA_DIR", REPO_ROOT / "data")
V3 = DATA / "v3"
RESULTS_DIR = _env_path("MECFS_RESULTS_DIR", REPO_ROOT / "results")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FDA = json.loads((V3 / "openfda" / "openfda_v3_summary.json").read_text(encoding="utf-8"))

def get_faers(slug):
    d = FDA.get(slug)
    if not d:
        return "N/A (not FDA-approved)", "N/A", False
    n = d.get("total_faers_reports", 0)
    pts = d.get("top_meddra_pts", [])
    top_str = "; ".join(f"{x['term']} {x['pct_of_reports']}%" for x in pts[:4])
    return str(n), top_str, d.get("label_has_boxed_warning", False)

dmf_n, dmf_pts, dmf_bw = get_faers("dimethyl_fumarate")
drf_n, drf_pts, drf_bw = get_faers("diroximel_fumarate")
fos_n, fos_pts, fos_bw = get_faers("fostamatinib")
oma_n, oma_pts, oma_bw = get_faers("omaveloxolone")
pba_n, pba_pts, pba_bw = get_faers("sodium_phenylbutyrate")
rof_n, rof_pts, rof_bw = get_faers("roflumilast")
ptx_n, ptx_pts, ptx_bw = get_faers("pentoxifylline")
par_n, par_pts, par_bw = get_faers("paroxetine")
trz_n, trz_pts, trz_bw = get_faers("trazodone")

ROWS = [
    {
        "Rank": "1a",
        "Tier_Category": "Top EU/DE IIT Feasibility (Immediate)",
        "Drug_Name": "Dimethyl fumarate (Tecfidera / generics)",
        "Primary_Targets_AFK_Bridge": "NRF2 (NFE2L2) activator bypassing CSNK1D/GSK3B DSGIS degron + GAPDH immunometabolic reprogramming",
        "EU_DE_Approval_Status": "EMA/DE approved (MS, low-cost generics)",
        "PK_Unbound_Target_Engagement": "MMF Cmax ~1.8-2.4 mg/L (~14-18 uM); robust human PBMC NRF2 target engagement (NQO1/HMOX1) at 240 mg BID",
        "ME_CFS_CoMed_DDI_Score_1to5": 5,
        "ME_CFS_CoMed_DDI_Details": "ZERO CYP/P-gp/BCRP DDI with ivabradine, beta-blockers, LDN, pyridostigmine, fludrocortisone, midodrine; negative thorough-QT study",
        "OpenFDA_FAERS_Total_Reports": dmf_n,
        "OpenFDA_Top_Separate_MedDRA_PTs": dmf_pts,
        "FDA_Boxed_Warning": dmf_bw,
        "Key_Safety_Monitoring": "CBC/lymphocytes q3-6mo (PML/lymphopenia threshold <500/uL), LFTs, flushing/GI titration",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Direct EU IIT / Assay B+D biomarker confirmation (NRF2/NQO1/mitochondria)",
        "Community_Anecdotes_Uncontrolled": "Rare theoretical discussion on r/cfs; virtually no self-use outside MS+ME/CFS comorbidity",
    },
    {
        "Rank": "1b",
        "Tier_Category": "Top EU/DE IIT Feasibility (GI-Tolerability Alt)",
        "Drug_Name": "Diroximel fumarate (Vumerity)",
        "Primary_Targets_AFK_Bridge": "Same active metabolite (MMF) -> NRF2 (NFE2L2) activation + GAPDH modulation with lower GI methanol load",
        "EU_DE_Approval_Status": "EMA/DE approved (MS, originator)",
        "PK_Unbound_Target_Engagement": "Bioequivalent MMF exposure to DMF 240 mg BID at 462 mg BID; verified NRF2 activation",
        "ME_CFS_CoMed_DDI_Score_1to5": 5,
        "ME_CFS_CoMed_DDI_Details": "ZERO CYP/P-gp DDI with all standard ME/CFS/POTS co-medications; negative thorough-QT; contraindicated only with concurrent DMF",
        "OpenFDA_FAERS_Total_Reports": drf_n,
        "OpenFDA_Top_Separate_MedDRA_PTs": drf_pts,
        "FDA_Boxed_Warning": drf_bw,
        "Key_Safety_Monitoring": "Same lymphocyte/LFT monitoring as DMF; fewer GI discontinuation days in EVOLVE-MS-2",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Direct EU IIT (GI-sensitive ME/CFS subgroup)",
        "Community_Anecdotes_Uncontrolled": "None documented in ME/CFS patient forums",
    },
    {
        "Rank": "2",
        "Tier_Category": "Dual-Axis EU IIT (Post-Assay-B Gate Mandatory)",
        "Drug_Name": "Fostamatinib (Tavlesse / R406)",
        "Primary_Targets_AFK_Bridge": "SYK (Kd 19-30 nM; FcgammaR/B-cell autoAb axis, STRING SYK-CD22=0.959) + TBK1 (Kd ~22 nM; STING1 S366/TICAM1 S210, STRING 0.982-0.999)",
        "EU_DE_Approval_Status": "EMA/DE approved (chronic ITP, oral)",
        "PK_Unbound_Target_Engagement": "R406 total Cmax ~550-700 ng/mL (~1.2-1.5 uM), PPB ~98% -> unbound Cmax_u ~20-30 nM, matching BOTH SYK and TBK1 Kd!",
        "ME_CFS_CoMed_DDI_Score_1to5": 3,
        "ME_CFS_CoMed_DDI_Details": "CYP3A4 substrate + BCRP/P-gp inhibitor (rosuvastatin AUC +95%): avoid strong CYP3A4 inhibitors, monitor ivabradine/simvastatin; BP check w/ midodrine & fludrocortisone; additive diarrhea w/ pyridostigmine; negative QTc",
        "OpenFDA_FAERS_Total_Reports": fos_n,
        "OpenFDA_Top_Separate_MedDRA_PTs": fos_pts,
        "FDA_Boxed_Warning": fos_bw,
        "Key_Safety_Monitoring": "Mandatory Assay B gate (net IRF3/NF-kB suppression vs paradoxical TAK1 activation); BP q2w, LFTs monthly, CBC/ANC, diarrhea",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC (acute COVID-19 Phase 3 only)",
        "Target_Assay_Gate": "MANDATORY Assay B (PBMC p-IRF3/IFN-I vs TAK1 check) before IIT",
        "Community_Anecdotes_Uncontrolled": "None documented in ME/CFS forums",
    },
    {
        "Rank": "3",
        "Tier_Category": "Multi-Target Probe / Stratified IIT (Non-EU Approved)",
        "Drug_Name": "Amlexanox (Solfa - Japan)",
        "Primary_Targets_AFK_Bridge": "TBK1/IKKepsilon (IC50 1-2 uM) + GRK5 (IC50 8.86 uM, PMID:25340299) + PDE4B (DecodeME)",
        "EU_DE_Approval_Status": "Japan approved (oral 25/50 mg); EU/DE = IIT/GMP import only",
        "PK_Unbound_Target_Engagement": "Oral 50 mg TID Cmax ~1-3 ug/mL (~3-10 uM total); high PPB -> free plasma Cmax_u likely sub-IC50 for GRK5 (8.86 uM), borderline for TBK1/IKKe",
        "ME_CFS_CoMed_DDI_Score_1to5": 3,
        "ME_CFS_CoMed_DDI_Details": "Low CYP liability, BUT physiological caution in hyperadrenergic POTS / MCAS (transient IL-6 bump & increased catecholamine sensitivity); pan-GRK vascular trade-off (ADRB2/BDKRB2 vs AGTR1/EDNRA vasoconstriction)",
        "OpenFDA_FAERS_Total_Reports": "N/A (oral not FDA-approved)",
        "OpenFDA_Top_Separate_MedDRA_PTs": "Oral et al. 2017 (PMID:28683283): 0 SAEs; rash in 2/6 pilot & 7 events in 42-pt RCT",
        "FDA_Boxed_Warning": False,
        "Key_Safety_Monitoring": "Dermatologic rash monitoring, orthostatic BP/HR (hyperadrenergic POTS), MCAS flare watch, PK free-fraction verification",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Assays A (HUVEC GPCR/eNOS) + B (PBMC/myoblast WASF3/IFN/Seahorse)",
        "Community_Anecdotes_Uncontrolled": "Sparse mixed US compounding anecdotes (r/cfs, r/covidlonghaulers) mainly in MCAS-ME/CFS; some report brain-fog/fatigue relief, others rash/flares/no effect",
    },
    {
        "Rank": "4",
        "Tier_Category": "Phase-3 Repurposing Candidate (Endothelial Axis)",
        "Drug_Name": "Ruboxistaurin (LY333531)",
        "Primary_Targets_AFK_Bridge": "Selective PKCbeta (PRKCB IC50 ~5 nM) -> prevents inhibitory eNOS T495 phosphorylation (validated PMID:16126727; Charite plasma NO impairment PMID:35074481)",
        "EU_DE_Approval_Status": "Investigational (Phase 3 completed >2,000 pts, unapproved commercially)",
        "PK_Unbound_Target_Engagement": "32 mg/day oral achieves nanomolar PKCbeta inhibition with multi-year human safety database",
        "ME_CFS_CoMed_DDI_Score_1to5": 4,
        "ME_CFS_CoMed_DDI_Details": "CYP3A4 metabolism (monitor strong CYP3A4 inhibitors); clean hemodynamic safety in diabetic microvascular trials; favorable synergy hypothesis with Charite Vericiguat axis",
        "OpenFDA_FAERS_Total_Reports": "N/A (investigational)",
        "OpenFDA_Top_Separate_MedDRA_PTs": "Phase 3 (>2,000 pts, NCT00297401/NCT00044408): placebo-comparable AE profile",
        "FDA_Boxed_Warning": False,
        "Key_Safety_Monitoring": "Standard Phase 2 safety labs & endothelial function (FMD/PAT)",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Assay A (HUVEC + ME/CFS plasma -> p-eNOS T495/S1177 & NO rescue)",
        "Community_Anecdotes_Uncontrolled": "None documented",
    },
    {
        "Rank": "5",
        "Tier_Category": "Preclinical/Phase-1 Targeted Probe (CK1delta/epsilon)",
        "Drug_Name": "PF-05251749 / PF-670462",
        "Primary_Targets_AFK_Bridge": "Dual CK1delta/epsilon (CSNK1D/E: matched p_cl=0.0328, OR=1.91; PER2 T675, NFE2L2 S347, CD22 S780, ATG13 T351, STOML2 S332)",
        "EU_DE_Approval_Status": "Investigational (PF-05251749 Phase 1 Pfizer; PF-670462 lab tool)",
        "PK_Unbound_Target_Engagement": "Brain-penetrant nanomolar CK1d/e inhibition with established human Phase 1 PK/PD (NCT02443740, NCT02691702)",
        "ME_CFS_CoMed_DDI_Score_1to5": 4,
        "ME_CFS_CoMed_DDI_Details": "Human clinical studies verified NO clinically meaningful CYP3A induction at therapeutic doses (PMID:35730131) and clean circadian-adjusted QTc (PMID:31749321)",
        "OpenFDA_FAERS_Total_Reports": "N/A (Phase 1 investigational)",
        "OpenFDA_Top_Separate_MedDRA_PTs": "Phase 1 healthy volunteers: well-tolerated, circadian phase-shift PD observed",
        "FDA_Boxed_Warning": False,
        "Key_Safety_Monitoring": "Circadian phase/sleep timing, standard Phase 1b ECG/liver labs",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Assays B (NRF2/ATG13/WASF3) & D (circadian PER2, CD22, STOML2)",
        "Community_Anecdotes_Uncontrolled": "None documented (completely unexplored in ME/CFS)",
    },
    {
        "Rank": "6",
        "Tier_Category": "EU-Approved ER-Stress Blocker (Electrolyte Caveat)",
        "Drug_Name": "Sodium phenylbutyrate (4-PBA / Pheburane / Ammonaps)",
        "Primary_Targets_AFK_Bridge": "Chemical chaperone blocking ER stress upstream of PERK (EIF2AK3, Chacko 2016 NK UP) -> EIF2S1 S52 -> WASF3 induction",
        "EU_DE_Approval_Status": "EMA/DE approved (urea cycle disorders; taste-masked Pheburane)",
        "PK_Unbound_Target_Engagement": "High oral doses (3-15 g/d) achieve mM phenylbutyrate/phenylacetate; NIH preclinical rescue of WASF3/Complex IV",
        "ME_CFS_CoMed_DDI_Score_1to5": 3,
        "ME_CFS_CoMed_DDI_Details": "MAJOR ELECTROLYTE WARNING: 124 mg Na+ per gram (high sodium load) + renal K+ wasting (hypokalemia risk when combined with FLUDROCORTISONE!); avoid valproate/probenecid",
        "OpenFDA_FAERS_Total_Reports": pba_n,
        "OpenFDA_Top_Separate_MedDRA_PTs": pba_pts,
        "FDA_Boxed_Warning": pba_bw,
        "Key_Safety_Monitoring": "Serum K+/Na+ monitoring (especially with fludrocortisone), fluid/BP status, neurotoxicity/somnolence",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Assay B (ER-stressed myoblasts/PBMCs: WASF3 & Complex IV rescue)",
        "Community_Anecdotes_Uncontrolled": "No 4-PBA ME/CFS self-use; related OTC chaperone TUDCA frequently discussed on r/cfs",
    },
    {
        "Rank": "7",
        "Tier_Category": "Phase-2b Clinical Asset (Neuroinflammation / Muscle p38)",
        "Drug_Name": "Neflamapimod (VX-745) / Losmapimod",
        "Primary_Targets_AFK_Bridge": "p38alpha/beta (MAPK14/11) -> downstream MAPKAPK2 (UP in Chacko et al. 2016 NK kinome; STRING MAPK14-MAPKAPK2=0.999) + neuroinflammation",
        "EU_DE_Approval_Status": "Investigational (Phase 2b DLB / Phase 2b-3 FSHD)",
        "PK_Unbound_Target_Engagement": "CNS-penetrant (Neflamapimod 40 mg TID) & muscle-tested (Losmapimod 15 mg BID) with human target engagement",
        "ME_CFS_CoMed_DDI_Score_1to5": 4,
        "ME_CFS_CoMed_DDI_Details": "Moderate CYP3A4 substrate profiles; caution on PPARGC1A (PGC-1alpha S266) phosphorylation inhibition in skeletal muscle bioenergetics",
        "OpenFDA_FAERS_Total_Reports": "N/A (Phase 2b investigational)",
        "OpenFDA_Top_Separate_MedDRA_PTs": "Phase 2b (DLB NCT05869669 / FSHD NCT04003974): favorable chronic tolerability",
        "FDA_Boxed_Warning": False,
        "Key_Safety_Monitoring": "LFTs, muscle PGC-1a/oxidative capacity monitoring (check Assay B)",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Assay B (verify net anti-inflammatory gain without blunting PGC-1alpha)",
        "Community_Anecdotes_Uncontrolled": "None documented",
    },
    {
        "Rank": "8",
        "Tier_Category": "EU-Approved Orphan NRF2 Activator (High Cost/Caveats)",
        "Drug_Name": "Omaveloxolone (Skyclarys)",
        "Primary_Targets_AFK_Bridge": "Potent brain-penetrant NRF2 (NFE2L2) activator bypassing CSNK1D/GSK3B degron; EMA-approved for mitochondrial Friedreich ataxia",
        "EU_DE_Approval_Status": "EMA/DE approved (2024, orphan drug - very high cost)",
        "PK_Unbound_Target_Engagement": "150 mg/d QD achieves robust CNS & peripheral NRF2 activation and OXPHOS benefit in MOXIe trial",
        "ME_CFS_CoMed_DDI_Score_1to5": 2,
        "ME_CFS_CoMed_DDI_Details": "CYP3A4 substrate + WEAK CYP3A4/2C8 INDUCER (reduces IVABRADINE & hormonal contraceptive exposure!) + BCRP/OATP1B1; negative QTc",
        "OpenFDA_FAERS_Total_Reports": oma_n,
        "OpenFDA_Top_Separate_MedDRA_PTs": oma_pts,
        "FDA_Boxed_Warning": oma_bw,
        "Key_Safety_Monitoring": "LABEL WARNING: >=20% clinical trial FATIGUE, ALT/AST monthly x3mo, BNP elevation & fluid overload, lipids; orphan cost requires Biogen partnership",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Secondary benchmark behind DMF/DRF in Assay B",
        "Community_Anecdotes_Uncontrolled": "None documented",
    },
    {
        "Rank": "9a",
        "Tier_Category": "EU-Approved Generic (Psychiatric/GI Caution)",
        "Drug_Name": "Roflumilast (Daxas / generics)",
        "Primary_Targets_AFK_Bridge": "Brain-penetrant PDE4 inhibitor targeting DecodeME genetic hits PDE4B & PDE4D (PDE4D S746/S752)",
        "EU_DE_Approval_Status": "EMA/DE approved (COPD, generics available)",
        "PK_Unbound_Target_Engagement": "500 ug/d (or low-dose 250 ug titration) achieves potent PDE4B/D inhibition via active N-oxide metabolite",
        "ME_CFS_CoMed_DDI_Score_1to5": 3,
        "ME_CFS_CoMed_DDI_Details": "CYP3A4 & CYP1A2 substrate (avoid strong inhibitors/inducers); no direct QTc/beta-blocker block, but CNS stimulation/insomnia conflicts with ME/CFS sleep fragility",
        "OpenFDA_FAERS_Total_Reports": rof_n,
        "OpenFDA_Top_Separate_MedDRA_PTs": rof_pts,
        "FDA_Boxed_Warning": rof_bw,
        "Key_Safety_Monitoring": "FDA WARNING: Psychiatric events including SUICIDALITY, insomnia, anxiety, weight loss (8.4% FAERS diarrhea); screen depression rigorously",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Only low-dose (250 ug) consideration after strict neuropsychiatric screening",
        "Community_Anecdotes_Uncontrolled": "Very sparse; patients avoid due to nausea/mood side-effect reputation",
    },
    {
        "Rank": "9b",
        "Tier_Category": "Strictly Preclinical Bidirectional Tool (CK2)",
        "Drug_Name": "SGC-CK2-2 (preclinical probe; NOT Silmitasertib for IIT)",
        "Primary_Targets_AFK_Bridge": "Ultra-selective CK2 (CSNK2A1/2) probe for TRPM3 S1620 (P=0.63, +0.50 cliff); NOTE: CSNK2A1 is NOT enriched (MAT p=0.24) & DOWN in Chacko 2016 NK!",
        "EU_DE_Approval_Status": "Preclinical chemical probe ONLY (not for human use)",
        "PK_Unbound_Target_Engagement": "Selective nanomolar cellular CK2 probe (PMID:41155301); avoids off-target CLK/DYRK effects of CX-4945",
        "ME_CFS_CoMed_DDI_Score_1to5": 0,
        "ME_CFS_CoMed_DDI_Details": "N/A (Ex vivo only) - CRITICAL BIOLOGICAL CAUTION: CK2 phosphorylates SQSTM1 S403 for STING1 autophagic clearance (PMID:29496741); inhibiting CK2 could worsen STING/IFN!",
        "OpenFDA_FAERS_Total_Reports": "N/A (preclinical tool)",
        "OpenFDA_Top_Separate_MedDRA_PTs": "N/A (preclinical tool only)",
        "FDA_Boxed_Warning": False,
        "Key_Safety_Monitoring": "Strictly ex vivo bidirectional testing (Assay C) on ME/CFS NK-cell TRPM3 Ca2+ flux",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "Assay C (bidirectional NK TRPM3 Ca2+ flux: rescue vs impairment)",
        "Community_Anecdotes_Uncontrolled": "None",
    },
    {
        "Rank": "NEG-RCT",
        "Tier_Category": "Downgraded: Negative-RCT Comparator (RECLAIM)",
        "Drug_Name": "Pentoxifylline & Ibudilast (RECLAIM NCT05513560)",
        "Primary_Targets_AFK_Bridge": "Non-selective PDE / MIF / TLR4 / microcirculation modulators previously proposed in v2",
        "EU_DE_Approval_Status": "Pentoxifylline: EU/DE generic; Ibudilast: Japan approved",
        "PK_Unbound_Target_Engagement": "Tested clinically at 400 mg TID (Pentoxifylline) and 20 mg BID (Ibudilast) for 2 months in RECLAIM (N=460)",
        "ME_CFS_CoMed_DDI_Score_1to5": 3,
        "ME_CFS_CoMed_DDI_Details": "NO SUPERIORITY vs placebo in preliminary/participant-shared results of RECLAIM Long COVID RCT (NCT05513560, COMPLETED, N=460; primary SF-36 PCS at 2 mo; peer-reviewed full publication pending)",
        "OpenFDA_FAERS_Total_Reports": f"{ptx_n} (PTX)",
        "OpenFDA_Top_Separate_MedDRA_PTs": ptx_pts,
        "FDA_Boxed_Warning": ptx_bw,
        "Key_Safety_Monitoring": "Retained ONLY as negative-RCT benchmark showing non-selective PDE/hemorheologic monotherapy is insufficient",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | COMPLETED NEGATIVE LC RCT (NCT05513560)",
        "Target_Assay_Gate": "DO NOT PRIORITIZE for IIT (negative RCT comparator)",
        "Community_Anecdotes_Uncontrolled": "Mixed older anecdotes (Phoenix Rising / r/cfs) NOT corroborated by randomized placebo-controlled trial",
    },
    {
        "Rank": "EXCL-1",
        "Tier_Category": "EXPLICITLY EXCLUDED (Do Not Recommend)",
        "Drug_Name": "Paroxetine (SSRI - rejected GRK2 proxy)",
        "Primary_Targets_AFK_Bridge": "Weak off-target GRK2 (ADRBK1 IC50 ~1-14 uM) far above therapeutic SSRI free plasma concentration (<50 nM)",
        "EU_DE_Approval_Status": "EMA/DE approved (SSRI)",
        "PK_Unbound_Target_Engagement": "SUB-THERAPEUTIC for GRK2 (>20x below IC50 at clinical SSRI doses)",
        "ME_CFS_CoMed_DDI_Score_1to5": 1,
        "ME_CFS_CoMed_DDI_Details": "CONTRAINDICATED / HIGH RISK: STRONG CYP2D6 INHIBITOR -> elevates metoprolol/nebivolol 3-5x causing severe bradycardia, hypotension & POTS collapse; severe discontinuation syndrome",
        "OpenFDA_FAERS_Total_Reports": par_n,
        "OpenFDA_Top_Separate_MedDRA_PTs": par_pts,
        "FDA_Boxed_Warning": par_bw,
        "Key_Safety_Monitoring": "DO NOT RECOMMEND for ME/CFS GRK2 repurposing; FDA Boxed Warning (suicidality)",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "EXCLUDED (pharmacologically untenable & unsafe DDI)",
        "Community_Anecdotes_Uncontrolled": "Poorly tolerated in ME/CFS/POTS patient surveys (withdrawal/orthostatic worsening)",
    },
    {
        "Rank": "EXCL-2",
        "Tier_Category": "EXPLICITLY EXCLUDED (Do Not Recommend)",
        "Drug_Name": "Trazodone (rejected ISR proxy)",
        "Primary_Targets_AFK_Bridge": "Indirect ISR/eIF2B modulation only at high preclinical exposure; previously listed in v2",
        "EU_DE_Approval_Status": "EMA/DE approved (antidepressant)",
        "PK_Unbound_Target_Engagement": "Clinical sleep/antidepressant doses do not establish validated human peripheral ISR/eIF2alpha-P blockade",
        "ME_CFS_CoMed_DDI_Score_1to5": 1,
        "ME_CFS_CoMed_DDI_Details": "CONTRAINDICATED / HIGH RISK: QT PROLONGATION (additive torsades risk with IVABRADINE!) + alpha1-blockade causing ORTHOSTATIC HYPOTENSION & SYNCOPE in POTS/ME/CFS",
        "OpenFDA_FAERS_Total_Reports": trz_n,
        "OpenFDA_Top_Separate_MedDRA_PTs": trz_pts,
        "FDA_Boxed_Warning": trz_bw,
        "Key_Safety_Monitoring": "DO NOT RECOMMEND as ME/CFS ISR candidate; FDA Boxed Warning + cardiac arrhythmia/QT warning",
        "CTgov_MECFS_LC_Status": "0 ME/CFS | 0 LC",
        "Target_Assay_Gate": "EXCLUDED (QT/orthostatic hazard + weak ISR specificity)",
        "Community_Anecdotes_Uncontrolled": "Mixed off-label sleep anecdotes; frequent morning grogginess/orthostatic dizziness reports",
    },
]

out_csv = RESULTS_DIR / "MECFS_v3_Drug_Safety_DDI_Matrix.csv"
with open(out_csv, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(ROWS[0].keys()))
    w.writeheader()
    w.writerows(ROWS)
print(f"Saved {len(ROWS)} evaluated drugs to {out_csv}")
