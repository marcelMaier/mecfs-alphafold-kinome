# ME/CFS Research Explained in Plain Language — What New Genetic, Structural & Drug Audits Really Show

**Updated:** December 2026 (Open-Science Project `mecfs-alphafold-kinome`, Version 4.0)  
**Who is this guide for?** People living with ME/CFS or Long COVID, their families and caregivers, and healthcare professionals looking for a clear, honest, jargon-free summary of our v3 & v4 research findings.

> [!IMPORTANT]
> **Please Read First — Not Medical Advice:**  
> This guide summarizes a strictly non-commercial, independent open-science research project based on computational modeling and published clinical evidence. It is **NOT** medical advice, clinical diagnosis, or a treatment recommendation. None of the investigational drugs discussed are approved for ME/CFS. Please **never** start, stop, or combine prescription medications or dietary supplements without consulting a qualified physician or pharmacist.

---

## 1. Why We Built This Project — And the Most Important Takeaway First

For decades, people with ME/CFS have been told that "standard blood tests look normal," while serious drug development remained severely underfunded. In the absence of approved therapies, patients often spend thousands of dollars on supplements without clear, unbiased guidance on which ones actually have clinical evidence—and which ones can silently cause dangerous drug interactions.

Our open-science project uses modern computational biology tools (**AlphaFold Kinome**, **AlphaGenome**, **Foldseek**, global trial registries, and drug-safety databases) with zero commercial interest to ask four practical questions:

1. **Which biological switches are genuinely disrupted in ME/CFS** (and which popular theories do *not* hold up under strict controls)?
2. **Why doesn't one single treatment help everyone?** (Mapping the 7 biological subgroups/endotypes.)
3. **Which existing medicines and next-generation drug blueprints** deserve urgent clinical trials—especially without dangerous interactions with common ME/CFS and POTS medications?
4. **Which dietary supplements** have real clinical evidence, which ones failed rigorous trials, and **which ones pose serious safety hazards**?

> [!TIP]
> **The Core Takeaway for Patients & Families:**  
> Independent lines of evidence—human genetics, specialized muscle MRI, immune cell profiling, and 3D protein analysis—all point to the same truth: **ME/CFS is an unmistakably biological, multisystem physical illness.** Routine lab panels miss it because they do not measure cellular signaling switches, muscle sodium overload, or immune cell subtypes.

---

## 2. What Modern Tools Reveal About Biological Root Causes

Think of the human body as a finely tuned power and communication grid. Combining our v3 and v4 analyses illuminates three concrete biological layers:

### A. Genetics & Hidden DNA "Dimmer Switches" (DecodeME × AlphaGenome)
The landmark **DecodeME** study (the largest genetic study of ME/CFS, with >15,500 patients) identified eight regions of the human genome linked to slightly higher ME/CFS risk. Using **AlphaGenome** (a deep-learning model predicting how DNA changes alter gene regulation; all ten variants are openly inspectable in the [AlphaGenome Atlas](https://deepmind.google.com/science/alphagenome/atlas)), we audited all ten lead variants to see *what they actually do inside cells*:
- **A hidden lung & heart switch (`CCPG1`, variant `rs7165327`, [explore on AlphaGenome Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr15:54866724:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)):** Doubles DNA openness in lung and heart muscle cells near a gene that helps cells clear damaged internal membranes during infections.
- **An immune & splicing switch (`TAOK3/SUDS3`, variant `rs58282262`, [locus](https://deepmind.google.com/science/alphagenome/atlas?q=chr12:118201773-118203773&m=locus&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS) · [Ref/Alt RNA + splicing view on Atlas](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr12:118202773:CTTTTTTTTTTTTT%3EC&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr12:118202773:CTTTTTTTTTTTTT%3EC:SPLICE_JUNCTIONS:junction_EFO:0002067%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:118201463:118212913,chr12:118202773:CTTTTTTTTTTTTT%3EC:RNA_SEQ:EFO:0002067%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000240342.3:0:0,chr12:118202773:CTTTTTTTTTTTTT%3EC:RNA_SEQ:EFO:0002067%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:0:0&i=chr12:118149800-118372907)):** A 13-letter DNA deletion alters more than 1,000 regulatory signals across immune tissues (spleen and CD14+ white blood cells called monocytes) and shifts how the `TAOK3` gene is assembled ("spliced").
- **An infection-response switch in white blood cells (`OLFM4`, variant `rs35306732`, [explore on AlphaGenome Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:53193927-53195927&m=locus&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)):** Linked especially to infection-triggered ME/CFS, this single-letter deletion amplifies a regulatory binding switch (`MAX`) in myeloid immune cells and blood vessel cells.

**Important perspective:** These common genetic variants are **not** a diagnostic genetic test—each shifts risk by only ~8–11%. Their huge value is showing scientists *which exact cell types* (immune cells, blood vessels, lung/heart, muscle) are involved.

### B. Cellular "Light Switches" (Kinase Enzymes from Study v3)
Cells use hundreds of enzymes called **kinases** to turn other proteins on or off. When we compared ME/CFS proteins against strictly matched control proteins, **no single kinase** explained everything on its own—honesty matters—but **three kinase families** stood out:
1. **`AMPK` (`CAMKL` family):** The cell's master energy protector—**do NOT block it**; protect it!
2. **`GRK2 / GRK5`:** The "brake pedals" that turn down adrenaline and blood-vessel receptors. Overactivity here aligns with orthostatic intolerance (POTS) and poor blood flow.
3. **`CK1δ` (`CSNK1D`):** Controls the body's internal circadian clock, cellular cleanup (autophagy), and the master antioxidant switch **NRF2**.

### C. 3D Viral "Look-Alikes" (Foldseek) — Separating EBV from HCMV
Many researchers ask whether viruses resemble human blood-vessel receptors closely enough to confuse the immune system into making self-attacking autoantibodies ("molecular mimicry"). Using strict negative controls and removing animal-virus database noise gave a remarkably clear answer:
- **Epstein-Barr Virus (EBV):** Human EBV shows **zero** true 3D structural look-alikes to the autonomic receptors tested. Instead, recent human blood studies (2025) show EBV triggers antibodies against *short linear protein ribbons* (arginine-rich repeats).
- **Cytomegalovirus (HCMV) & KSHV:** By contrast, viral receptors from HCMV (`US28`) and KSHV show **strikingly strong 3D structural mimicry** of two blood-vessel constricting receptors (**`AGTR1`** and **`EDNRA`**)—far stronger than our neutral control receptor (`RHO`). Meanwhile, `ADRB2`, `CHRM3`, and the muscle stress protein `WASF3` showed no 3D mimicry excess.

---

## 3. Why One Drug Won't Fit Everyone: 7 Biological Subgroups (Endotypes)

A major reason clinical trials keep failing in ME/CFS and Long COVID is that **biologically different patients are lumped into one group**. Published human studies already distinguish seven overlapping biological profiles:

| Subgroup (Endotype) | Key Symptoms & Measured Research Findings | What It Means for Research & Care |
| :--- | :--- | :--- |
| **1. Vascular / Autonomic (POTS & AutoAbs)** | Racing heart when standing, dizziness, poor circulation, weak handgrip; autoantibodies against vessel receptors | Focus on targeted autonomic care & next-gen `GRK` probes. *(Note: BC 007 failed its Phase 2 primary endpoint in unstratified Long COVID.)* |
| **2. Muscle Sodium & Energy (Severe PEM)** | Crashes after minimal effort (PEM), muscle pain; **3T Sodium MRI** shows excess muscle sodium before & after brief exertion | Focus on muscle energy & ER stress (`WASF3`); **never force graded exercise in PEM-prone ME/CFS!** |
| **3. Innate Immunity, Redox & Haptoglobin** | Flu-like PEM flares, brain fog, infection onset; altered blood **haptoglobin (Hp2-1)** proteins after exertion | **Our #1 clinical-trial repurposing lead: Dimethyl fumarate (NRF2 protection, zero CYP DDIs)**; active NAC Phase 2 trial (`NCT04542161`). |
| **4. Immune Severity Split (Mild vs. Severe)** | Flow cytometry shows mild/moderate patients carry "exhausted" T/NK cells (`CD28-CD57-`), whereas severe patients show **chronically over-activated** cells (`CD69+/CD38+`) | Blanket immune suppression could harm the exhausted group—trials must stratify by immune state! |
| **5. Brain / Spinal Fluid & Epigenetic** | Severe brain fog, sensory overload, sleep-cycle disruption; two distinct spinal-fluid immune clusters | **Caution on the EpiSwitch blood test (2025):** That study was small (47 patients vs. 61 healthy controls) with **zero sick control groups** (e.g., MS, lupus, depression)—it is NOT yet a proven diagnostic test. |
| **6. Mast Cell Activation (MCAS) & POTS** | Up to **~25%** of ME/CFS patients show clinically relevant mast cell activation (flushing, reactions to meds/foods, POTS overlap) | Physician-guided mast-cell therapy significantly helps this subgroup. **Extra caution with NAC and Quercetin!** |
| **7. Chronic Pain & Cross-PAIS Cluster** | Widespread pain, fibromyalgia/Long COVID overlap (survey of 3,925 patients; pain gene `CA10`) | Low-dose naltrexone (LDN) urgently needs a definitive Phase 3 RCT. **Avoid excess Vitamin B6 (nerve toxicity)!** |

---

## 4. An Honest Reality Check on Clinical Trials

Auditing all **289 interventional ME/CFS-indexed studies** on ClinicalTrials.gov revealed why progress has felt painfully slow:
- **Too few real drug trials:** Two-thirds (**194 of 289**) test non-drug approaches, devices, or supplements rather than targeted medications.
- **A major transparency gap:** Only **25 of 289 trials (8.7%)** have posted results on ClinicalTrials.gov—and among **38 dietary supplement trials**, **0 of 38 (0.0%)** posted results!
- **High-profile trials that unfortunately FAILED:**
  - **BC 007** (`NCT05911009`) and **Rintatolimod / Ampligen** (`NCT05592418`): both completed in Long COVID and **missed their primary endpoints**.
  - **Oral B-Vitamins (B1 + B6 + B12, German PreVitaCOV Phase 3 trial, 2026, 310 patients):** **No better than placebo (`p = 0.85`)**.
  - **Pentoxifylline & Ibudilast (RECLAIM trial, 460 patients):** Negative preliminary readout.
- **Where realistic scientific hope lies next:**
  - **Dimethyl fumarate / Diroximel fumarate** (already approved for Multiple Sclerosis; activates cellular NRF2 antioxidant defense with **zero major interactions** with ivabradine, β-blockers, or LDN—our #1 candidate for an academic clinical trial).
  - **Active ME/CFS Phase 2 trial of N-Acetylcysteine (NAC)** (`NCT04542161`, 95 patients, awaiting readout).
  - **Next-generation kinase drug blueprints (Track D):** Using 9 experimental 3D crystal structures, we mapped alert-free chemical starting points for selective `CK1δ`, `TBK1`, `GRK5`, and `GRK2` inhibitors—laying the groundwork for future medicines without the serious drug-interaction liabilities of older drugs like paroxetine.

---

## 5. Dietary Supplements Audited: What Has Evidence, What Failed — And What Can Harm You

Our audit of **16 widely used ME/CFS supplements** separates early clinical signals from unproven hype and highlights critical medication interactions.

> [!WARNING]
> **Three High-Priority Patient Safety Warnings (Always Check With Your Doctor/Pharmacist!):**
> 1. **QUERCETIN + IVABRADINE (or Beta-Blockers) — HIGH HAZARD:** Quercetin blocks key drug-clearing enzymes (`CYP3A4` and `P-gp`). In POTS/ME/CFS patients taking **ivabradine** (which relies exclusively on CYP3A4 for clearance), quercetin can dangerously spike ivabradine blood levels, risking severe slow heart rate and heart rhythm problems—while having **zero** completed ME/CFS clinical trials!
> 2. **HIGH-DOSE VITAMIN B6 IN "B-COMPLEX" PILLS — NERVE DAMAGE:** The rigorous 2026 German Phase 3 PreVitaCOV trial proved oral B1/B6/B12 complex performed **no better than placebo (`p = 0.85`)**. Meanwhile, many OTC B-complexes pack 25–100 mg/day of Vitamin B6—well above the European safe upper limit of **12 mg/day**—risking painful sensory nerve damage (peripheral neuropathy)! If blood tests confirm B12 deficiency, replace standalone B12.
> 3. **NAC (N-Acetylcysteine) IN MCAS / HISTAMINE INTOLERANCE:** Although NAC is in an active ME/CFS Phase 2 trial, it can release histamine from mast cells and block histamine breakdown (DAO), triggering flares in the ~25% of ME/CFS patients with MCAS.

### Quick-Reference Summary of All 16 Audited Supplements

| Category | Supplements | Honest Evidence & Safety Summary |
| :--- | :--- | :--- |
| **Encouraging Early Data, Low DDI Risk** *(still need independent Phase 3 confirmation)* | **Oxaloacetate**, **Creatine Monohydrate** | **Oxaloacetate** showed a >25% fatigue drop in one DB-RCT (`n=82`, `p=0.0039`), though it is costly and industry-funded (needs independent replication). **Creatine** (3–6 g/day) improved fatigue & handgrip in a 2026 Post-COVID RCT (caveat: paired with exercise!) and raised brain creatine on 3T MRI; inexpensive and DDI-clean *(note: harmlessly raises lab creatinine—use cystatin C to check kidneys)*. |
| **Correct Verified Deficiencies — Not Standalone Cures** | **Vitamin D3**, **Vitamin B12 (standalone)** | Housebound patients frequently have low Vitamin D (`<30 ng/mL`)—correcting deficiency under blood monitoring is smart, though the 2026 open-label trial bundled D3 with sun exposure and **exercise** (not proof of a standalone cure). Replace B12 when blood tests (holoTC/MMA) show deficiency, avoiding high-dose B6. |
| **Weaker Clinical Proof Than Often Marketed** | **CoQ10 + NADH**, **Acetyl-L-Carnitine**, **PEA + Luteolin**, **NAC** | Two widely cited **CoQ10+NADH** papers come from the **exact same 73-patient cohort**, and the larger study (`n=207`) reported within-group changes rather than clean placebo superiority; **CoQ10 can weaken warfarin/coumarin blood thinners!** **Carnitine** lacked a placebo arm and can affect thyroid meds. **PEA+Luteolin** was mainly tested for Long COVID smell loss. **NAC** awaits `NCT04542161` results (caution in MCAS). |
| **Proven NO Better Than Placebo in Rigorous Trials** | **B-Complex (B1+B6+B12)**, **Thiamine (Vitamin B1 / TTFD)**, **Nicotinamide Riboside (NR)**, **Melatonin** *(for core fatigue)* | **B-Complex & Thiamine (B1):** PreVitaCOV Phase 3 NULL (`p=0.85` for 100 mg B1 + B6 + B12; zero ME/CFS RCTs for high-dose TTFD). **NR (2,000 mg/day):** Tripled blood NAD+ in a 2025 DB-RCT (`n=58`), yet produced **zero benefit** over placebo for brain fog, fatigue, or sleep—with 32–51% dropout! **Melatonin** failed to improve core ME/CFS fatigue (only a low-dose sleep-timing aid under medical guidance). |
| **Untested in ME/CFS Trials / Preclinical Parallels** | **Sulforaphane**, **TUDCA**, **Alpha-Lipoic Acid**, **D-Ribose**, **Quercetin** | **Sulforaphane** targets the same NRF2 pathway as Dimethyl fumarate, and **TUDCA** mirrors the 4-PBA/WASF3 ER-stress pathway—both have **0 ME/CFS trials** (and 4-PBA+TUDCA failed Phase 3 in ALS in 2024). **D-Ribose** has had zero placebo trials since 2006 (watch for low blood sugar). **Quercetin:** high ivabradine DDI hazard! |

![Figure 8 — 16-Supplement Evidence vs. Safety & Drug-Interaction Matrix](../../figures/Fig8_Supplements_Evidence_vs_Risk_Matrix.png)

---

## 6. Looking Ahead — Open Science for Patients and Researchers

If you live with ME/CFS or care for someone who does: **your illness is real, physical, and increasingly mappable.** All code, tables, figures, and citations from this project are freely published for non-commercial research at [github.com/marcelMaier/mecfs-alphafold-kinome](https://github.com/marcelMaier/mecfs-alphafold-kinome) so academic teams worldwide can test the sharpest biological leads quickly, safely, and transparently.

*License: CC BY-NC 4.0 + AlphaGenome Terms of Service Addendum (non-commercial research & education only; no ML training/distillation on AlphaGenome outputs; not medical advice). Sources: DecodeME (2025), AlphaGenome 1/2/Atlas (Google DeepMind, 2026), GENCODE v46 (© 2024 EMBL-EBI), AlphaFold Kinome/DB, ClinicalTrials.gov, PubMed & PubChem.*
