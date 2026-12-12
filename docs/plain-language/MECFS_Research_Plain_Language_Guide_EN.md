# ME/CFS Research Explained in Plain Language — What New Genetic, Structural & Drug Audits Really Show

**Updated:** December 2026 (Open-Science Project `mecfs-open-discovery`, Version 6.0 · Zenodo DOI: [`10.5281/zenodo.25124129`](https://doi.org/10.5281/zenodo.25124129) · permanent archive: `mecfs-alphafold-kinome`)  
**Who is this guide for?** People living with ME/CFS or Long COVID, their families and caregivers, and healthcare professionals looking for a clear, honest, jargon-free summary of our v3, v4, v5, and v6 findings.

> [!IMPORTANT]
> **Please Read First — Not Medical Advice:**  
> This guide summarizes a strictly non-commercial, independent open-science research project based on computational modeling and published clinical evidence. It is **NOT** medical advice, clinical diagnosis, or a treatment recommendation. None of the investigational drugs discussed are approved for ME/CFS. Please **never** start, stop, or combine prescription medications or dietary supplements without consulting a qualified physician or pharmacist.

---

## 1. Why We Built This Project — And the Most Important Takeaway First

For decades, people with ME/CFS have been told that "standard blood tests look normal," while serious drug development remained severely underfunded. Meanwhile, patients often spend thousands of dollars on supplements without unbiased guidance on which ones actually have clinical evidence—and which ones can silently trigger dangerous drug interactions.

Our open-science project uses modern computational biology tools (**AlphaFold Kinome**, **AlphaGenome**, **Foldseek**, **PyMOL 3D structural biology**, global trial registries, and **FDA drug-safety labels**) with zero commercial interest to ask four practical questions:

1. **Which biological switches are genuinely disrupted in ME/CFS** (and which popular theories fail strict controls)?
2. **Why doesn't one single treatment help everyone?** (Mapping the 7 biological subgroups/endotypes.)
3. **Which already FDA-approved, completely overlooked medicines (0 ME/CFS trials!) and next-generation drug blueprints** deserve urgent clinical trials—especially without dangerous interactions with common ME/CFS and POTS medications?
4. **Which dietary supplements** have real clinical evidence, which ones failed rigorous trials, and **which ones pose serious safety hazards**?

> [!TIP]
> **The Core Takeaway for Patients & Families:**  
> Independent lines of evidence—human genetics, specialized muscle MRI, immune cell profiling, and 3D protein analysis—all point to the same truth: **ME/CFS is an unmistakably biological, multisystem physical illness.** Routine lab panels miss it because they do not measure cellular signaling switches, muscle sodium overload, or immune cell subtypes.

---

## 2. What Modern Tools Reveal About Biological Root Causes (v3–v5 Summary)

### A. Genetics & Hidden DNA "Dimmer Switches" (DecodeME × AlphaGenome + v5 Fine-Mapping)
The landmark **DecodeME** study (>15,500 ME/CFS patients) identified eight genome regions linked to ME/CFS risk. Using **AlphaGenome** (interactively inspectable in the [AlphaGenome Atlas](https://deepmind.google.com/science/alphagenome/atlas)) and our new **v5 1000G UK (GBR) LD-verified fine-mapping**, concrete cellular mechanisms emerge:
- **Lung, heart & immune switch (`CCPG1` / `RSL24D1`, `rs7165327` & perfectly linked `rs8035778`, `r² = 1.000`, [explore on Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr15:54873376:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)):** Alters DNA openness in lung and heart muscle cells and shifts over 1,300 regulatory tracks in immune cells.
- **Immune & splicing switch (`TAOK3`, variant `rs58282262`, [Ref/Alt RNA + splicing view on Atlas](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr12:118202773:A%3EAT&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr12:118202773:A%3EAT:SPLICE_JUNCTIONS:junction_UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:118201463:118212913,chr12:118202773:A%3EAT:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:0:0&i=chr12:118149800-118372907)):** Sits inside Intron 11 of the immune kinase `TAOK3` (1,310 bp from Exon 12) and shifts >1,000 immune regulatory signals. *Crucial caveat:* Scientists must first confirm in human cells whether `TAOK3` is overactive or underactive before testing inhibitors!
- **New v5 Chromosome 20 hits (`STAU1`/`CSE1L`):** Perfectly linked `rs6019519` (`r² = 1.000`, [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr20:48915069:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)) and `rs2075678` (`r² = 0.803`, strong `CSE1L` splicing signal, [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr20:49084802:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)) alongside `OLFM4` (`rs35306732`, [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:53193927-53195927&m=locus&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)) pinpoint immune and RNA-processing regulation.
- **Combinatorial genetics (PrecisionLife 2022 & 2026):** While single risk variants shift risk by only ~8–11% (not a diagnostic genetic test), multi-gene combinatorial analyses (UK Biobank 2022 & DecodeME combinatorial re-analysis 2026) independently flagged **`PDE4B`**, an inflammatory signaling enzyme—pointing directly toward modern `PDE4B` medicines.

### B. Cellular "Light Switches" (Ser/Thr Kinome v3 & Tyrosine Kinome v5)
- **From v3 (Ser/Thr Kinases):** **`AMPK`** (energy protector—never block it!), **`GRK2 / GRK5`** (blood-vessel/POTS receptor brakes), and **`CK1δ` (`CSNK1D`)** (circadian clock, cellular cleanup, and NRF2 antioxidant defense).
- **New in v5 (Tyrosine Kinome):** Immune kinases **`TYK2`**, **`BTK`**, and **`SYK`** form a remarkably dense bridge to core ME/CFS proteins (`p < 1e-16`), and modern selective `TYK2` and `BTK` drugs now exist **without** the severe Boxed Warnings carried by older JAK inhibitors.

### C. Viral Look-Alikes: 3D Shape Yes (HCMV), Linear Short Loops NO (Honest v5 Clean Negative!)
- **3D structural shape (v4 Foldseek):** Human **EBV** has **zero** 3D receptor look-alikes, whereas **HCMV (`US28`)** and **KSHV** genuinely mimic the 3D fold of blood-vessel receptors **`AGTR1`** and **`EDNRA`**.
- **New in v5 — Linear Short-Loop Mimicry (Honest CLEAN NEGATIVE):** Testing outer receptor loops (`ECL1`/`ECL2`) of 9 ME/CFS GPCRs against 5 human viruses (EBV, HCMV, HHV-6, Coxsackie B, SARS-CoV-2) with deduplicated controls yielded a **CLEAN NEGATIVE** across all 5 viruses (`BH-FDR = 0.13–0.54`), and basic `[RK]{3,}` stretches were purely confounded by receptor length (`p = 0.14`). Reporting clean negative findings saves precious research time and funding!

---

## 3. Why One Drug Won't Fit Everyone: 7 Biological Subgroups (Endotypes)

| Subgroup (Endotype) | Key Symptoms & Measured Findings | What It Means for Upcoming Trials |
| :--- | :--- | :--- |
| **1. Vascular / Autonomic (POTS & AutoAbs)** | Racing heart when standing, dizziness, poor circulation, weak handgrip | Targeted autonomic care & selective `GRK` blueprints. *(BC 007 failed unstratified Phase 2.)* |
| **2. Muscle Sodium & Energy (Severe PEM)** | Post-exertional crashes (PEM), muscle pain; **3T Sodium MRI** shows excess muscle sodium | New v5 leads: **Elamipretide** (mitochondria), **Seladelpar** (PPAR-δ), **Empagliflozin** (`NHE1`). **Never force graded exercise in PEM!** |
| **3. Innate Immunity, Type-I IFN & Redox** | Flu-like PEM flares, brain fog, infection onset | **Dimethyl fumarate** (v3 #1), new v5 leads: **Nerandomilast** (`PDE4B`), **Deucravacitinib** (`TYK2`, with CPK monitoring!), **Anifrolumab** (`IFNAR1`), active NAC Phase 2 (`NCT04542161`). |
| **4. Immune Severity Split (Mild vs. Severe)** | Mild/moderate: "exhausted" T/NK cells (`CD28-CD57-`); severe: **chronically over-activated** (`CD69+/CD38+`) | Blanket immunosuppression risks harming exhausted patients—trials must stratify by immune state! |
| **5. Complement, Spinal Fluid & CNS** | Severe brain fog, thromboinflammation/complement, sleep-cycle disruption | New v5 leads: **Avacopan** (`C5aR1`, no meningococcal Boxed Warning), upcoming **Fenebrutinib** (CNS-penetrant). *(EpiSwitch 2025 blood test had 0 sick controls—not a proven test!)* |
| **6. Mast Cell Activation (MCAS) & POTS** | Up to **~25%** of ME/CFS patients: flushing, med/food reactions, POTS overlap | New v5 leads: **Remibrutinib** (`BTK`, CSU-approved) & **Dupilumab** (`IL-4Rα`). **Extra caution with NAC, Quercetin, and Rilzabrutinib (famotidine/ivabradine clash)!** |
| **7. Chronic Pain & Cross-PAIS Cluster** | Widespread pain, fibromyalgia/Long COVID overlap (`CA10` pain gene) | Low-dose naltrexone (LDN) needs a Phase 3 RCT. **Avoid excess Vitamin B6 (nerve toxicity)!** |

---

## 4. New in v5.0: Overlooked Already-Approved Medicines (0 ME/CFS Trials!) & Honest Setbacks

Auditing all **289 interventional ME/CFS trials** (only **8.7%** posted results; **0 of 38 = 0.0%** for dietary supplements!) exposed massive gaps. In **v5.0**, we systematically hunted for **recently FDA-approved drugs with ZERO ME/CFS and ZERO Long COVID trials**, balanced against full live FDA warnings and recent trial failures:

| High-Priority 0-Trial Repurposing Lead (For Future Clinical Trials!) | Current Approval & Mechanism | Live OpenFDA Safety & Drug-Interaction Check |
| :--- | :--- | :--- |
| **1. Nerandomilast (`JASCAYD`)** *(v5 #1 New Discovery)* | **FDA approved Oct/Dec 2025** (pulmonary fibrosis); **`PDE4B`-preferential inhibitor** (linked to PrecisionLife combinatorial ME/CFS genetics 2022/2026) | **Standout safety label:** NO Boxed Warning, **ZERO FDA Section 5 Warnings/Precautions**, Ivabradine-compatible (DDI `4.5/5`)—avoids the nausea & psychiatric warnings of older PDE4 drugs (`Roflumilast`, `Apremilast`). |
| **2. Dimethyl Fumarate** *(v3/v4 #1 Classic)* | Approved for Multiple Sclerosis; activates cellular **NRF2** antioxidant protection | NO Boxed Warning, **zero** CYP interactions with Ivabradine, β-blockers, or LDN; requires routine blood lymphocyte monitoring. |
| **3. Elamipretide (`FORZINITY`)** | **FDA approved 2025** (Barth syndrome); stabilizes inner-mitochondrial **cardiolipin** for ATP production | NO Boxed Warning; clean adult Sec 5 & ZERO Sec 7 drug interactions (DDI `4.5/5`). Barriers: daily SC injection & orphan-drug cost. |
| **4. Deucravacitinib (`SOTYKTU`)** | **FDA approved 2022** (psoriasis); selective allosteric **`TYK2` inhibitor** (Type-I IFN blockade) | NO JAK Boxed Warning, Ivabradine-compatible (DDI `4.0/5`). **CRITICAL:** FDA Section **5.5 warns of rhabdomyolysis/elevated CPK**—future ME/CFS trials MUST monitor muscle CPK! |
| **5. Remibrutinib (`RHAPSIDO`)** | **FDA approved 2025** (chronic spontaneous urticaria); highly selective **`BTK` inhibitor** (B cells + mast cells) | NO Boxed Warning (9% mild mucocutaneous bleeding); far cleaner DDI profile than `Rilzabrutinib` (which clashes with Ivabradine, PPIs, and famotidine!). |
| **6. Additional Approved 0-Trial Options** | **Seladelpar** (PPAR-δ muscle FAO), **Anifrolumab** (anti-IFNAR1), **Dupilumab** (MCAS/Th2), **Empagliflozin** (`NHE1`, watch POTS hydration!), **Avacopan** (`C5aR1`, avoids meningococcal Boxed Warning) | All have `0 ME/CFS & 0 Long COVID` trials! Top upcoming pipeline watches: **Fenebrutinib** (reversible CNS BTKi, FDA review Sept 30, 2026) & **VENT-03** (`cGAS` inhibitor, Phase 2a). |

- **Honest Clinical Setbacks & Exclusions (What Failed or Proved Unsafe):**
  - **Tolebrutinib:** Received an FDA Complete Response Letter (Dec 2025) for fatal liver toxicity (DILI)—**strictly excluded!**
  - **Efgartigimod (`VYVGART`):** Missed its primary endpoint in a Post-COVID POTS trial (`NCT05633407`).
  - **BC 007** (`NCT05911009`), **Rintatolimod** (`NCT05592418`), **Oral B-Complex** (PreVitaCOV `p = 0.85`), and **Pentoxifylline/Ibudilast** (RECLAIM): all missed primary endpoints.
  - **Daratumumab (open-label pilot, 10 patients, 2025):** 6/10 improved markedly—an exciting signal for Endotype 3, but NOT yet proven without a placebo-controlled RCT (remember Rituximab Phase 3!).
  - **MRGPRX2 blockers (`EP262`):** Phase 2 trial (`NCT06077773`) terminated early—do not overhype this class yet.

---

## 5. Dietary Supplements Audited: 16 Supplements & 3 High-Priority Safety Warnings

> [!WARNING]
> **Three High-Priority Patient Safety Warnings (Always Check With Your Doctor/Pharmacist!):**
> 1. **QUERCETIN + IVABRADINE (or Beta-Blockers) — HIGH HAZARD:** Quercetin inhibits `CYP3A4` and `P-gp` and can dangerously spike **ivabradine** levels (severe slow heart rate, arrhythmia)—while having **zero** completed ME/CFS trials!
> 2. **HIGH-DOSE VITAMIN B6 IN "B-COMPLEX" PILLS — NERVE DAMAGE:** The German Phase 3 PreVitaCOV trial (2026, `n=310`) proved oral B1/B6/B12 complex performed **no better than placebo (`p = 0.85`)**. Many OTC B-complexes contain 25–100 mg/day of Vitamin B6—well above the European safe limit (**12 mg/day**)—risking painful sensory nerve damage (neuropathy)! Replace standalone B12 when blood tests confirm deficiency.
> 3. **NAC (N-Acetylcysteine) IN MCAS / HISTAMINE INTOLERANCE:** Although NAC is in an active ME/CFS Phase 2 trial (`NCT04542161`, `n=95`), it can release histamine and trigger flares in the ~25% of ME/CFS patients with MCAS.

| Category | Supplements (All 16 Audited) | Honest Evidence & Safety Summary |
| :--- | :--- | :--- |
| **Encouraging Early Data, Low DDI Risk** | **Oxaloacetate**, **Creatine Monohydrate** | **Oxaloacetate:** >25% fatigue drop in one DB-RCT (`n=82`), but costly and industry-funded (needs independent replication). **Creatine** (3–6 g/day): Inexpensive, DDI-clean, raised brain creatine on 3T MRI (Post-COVID RCT paired with exercise; harmlessly elevates lab creatinine). |
| **Correct Verified Deficiencies** | **Vitamin D3**, **Vitamin B12 (standalone)** | Deficiencies are common when housebound—replete under blood monitoring, not as standalone cures (2026 D3 study was unblinded + paired with exercise). |
| **Weaker Proof Than Marketed** | **CoQ10 + NADH**, **Acetyl-L-Carnitine**, **PEA + Luteolin**, **NAC** | **CoQ10+NADH:** Duplicate 73-patient cohort; **CoQ10 weakens warfarin/coumarin blood thinners!** **Carnitine:** no placebo arm, thyroid med caution. **PEA+Luteolin:** mainly Long COVID smell loss. **NAC:** await `NCT04542161` (MCAS caution). |
| **Proven NO Better Than Placebo** | **B-Complex (B1+B6+B12)**, **Thiamine (Vitamin B1 / TTFD)**, **Nicotinamide Riboside (NR)**, **Melatonin** *(fatigue)* | **B-Complex & Thiamine (B1):** PreVitaCOV Phase 3 NULL (`p=0.85`; 0 ME/CFS RCTs for TTFD). **NR (2,000 mg/day):** Tripled blood NAD+ yet gave **zero** fatigue/brain-fog benefit (`p=0.59`, high dropout). **Melatonin:** does not relieve core ME/CFS fatigue. |
| **Untested / Preclinical Parallels** | **Sulforaphane**, **TUDCA**, **Alpha-Lipoic Acid**, **D-Ribose**, **Quercetin** | **Sulforaphane** (NRF2) & **TUDCA** (ER-stress/`WASF3`, failed ALS Ph3 in 2024): **0 ME/CFS trials**. **D-Ribose:** 0 placebo trials since 2006 (hypoglycemia!). **Quercetin:** high ivabradine hazard! |

![Figure 8 — 16-Supplement Evidence vs. Safety & Drug-Interaction Matrix](../../figures/Fig8_Supplements_Evidence_vs_Risk_Matrix.png)

---

## 6. New in v6.0: What GPU AI Cell, 3D-Structure & Safety Models Reveal on 479,234 Real ME/CFS Blood Cells

In **Version 6.0**, we stress-tested our earlier hypotheses directly against real single-cell blood data from ME/CFS patients using three open-source GPU foundation models (**`CellGemma`**, **`Boltz-2`**, and **`ADMET-AI`**):

1. **Real Patient Immune-Cell Dataset (`GSE214283`, 479,234 QC cells from 30 ME/CFS patients vs. 28 controls before & after exercise):** Strict donor-level comparisons surfaced nominal signals directly on several of our core v3–v5 targets—including elevated B-cell activation genes (**`CD22` `p = 0.0034`** and **`BTK` `p = 0.0036`**) the day after exercise, altered monocyte signaling (**`ADRB2`**, **`TNF`**) and whole-blood myeloid alarmins (**`S100A8`/`S100A9`**, **`CCR2`**), and suppressed antioxidant defense (**`HMOX1`**) in platelets. *Crucial honesty:* At 30 vs. 28 donors, **zero single genes survive strict transcriptome-wide correction (`BH-FDR > 0.10`)**—showing why rigorous studies must combine donor-level data with independent causal and structural evidence!
2. **Which Immune Signals Trigger the ME/CFS Cellular State? (`CellGemma` in Primary Human PBMCs):** Testing 18 human cytokines directly in primary human blood cells (zero cancer-cell distortion!) uncovered two standout causal drivers:
   - In **CD14+ monocytes** (innate immune cells), **`GM-CSF` (`CSF2`, `r = +0.492`, `FDR = 0.009`)** dramatically phenocopied the Day-2 ME/CFS signature—followed by **`BAFF` (`TNFSF13B`, `+0.257`)** and **`OSM` (`+0.253`)**—while anti-inflammatory controls (`IL10`, `TGFB1`) sat cleanly at or below baseline.
   - In **B cells** (antibody-producing cells), **`CD40LG` (`+0.268`, `p = 0.003`)** stood out sharply—the exact T-cell signal that activates B cells through **`BTK`**!
3. **Antioxidant Protection Proof & Dual-Drug Synergy (`Dimethyl Fumarate + Nerandomilast`):**
   - Virtually knocking down the protective antioxidant switch **`NRF2` (`NFE2L2`)** collapsed cellular rescue to zero (`r = +0.001`) while unleashing the largest **Type-I Interferon storm (`+0.140`)** of any gene—strongly explaining why activating NRF2 (`Dimethyl fumarate`) is protective!
   - Even more compelling: combining our two cleanest FDA-approved, zero-Boxed-Warning, 0-trial drugs—**`Dimethyl fumarate + Nerandomilast`**—was the **only drug combination** to beat the strict statistical null baseline (`r = +0.133`, far stronger than either drug alone), making it a prime candidate for laboratory testing in patient cells!
4. **3D Atomic Proof (`Boltz-2`) & Drug Safety Audit (`ADMET-AI`):**
   - **Why `Nerandomilast` is so well tolerated:** 3D structural co-folding with both catalytic metal ions (`Zn²⁺`/`Mg²⁺`) revealed to a tenth of an Ångström how **`PDE4B`'s** mobile CR3 lid snaps tightly onto Nerandomilast (**`3.17 Å`**), whereas **`PDE4D`'s** lid stays pushed far open (**`7.90 Å`**—a **`+4.73 Å`** shift!), explaining its clean tolerability vs. older nausea-prone PDE4 drugs.
   - **Clean `TAOK3` & `ADMET-AI` profiles:** `Nerandomilast`, `Deucravacitinib`, `Remibrutinib`, and `Fenebrutinib` do **not** accidentally bind the unresolved gene `TAOK3` (`p_bind < 0.08`). Independent `ADMET-AI` safety checks nailed real-world warning controls (`Paroxetine` `CYP2D6 = 99.4%`, `Trazodone` `hERG = 88.8%`, `Rilzabrutinib` `CYP3A4 = 98.0%`) while confirming **`Dimethyl fumarate`**, **`Nerandomilast`** (`AMES = 6.2%`), and **`Seladelpar`** as the cleanest clinical profiles.
5. **Honest Limits & Negative Findings in v6.0:** We transparently show that CellGemma's cancer-line drug module (`tahoe`) carries elevated statistical null floors where many single drugs (including `Baricitinib` and `Naltrexone`) scored negative, and that `Boltz-2` compresses subtle isoform differences. **Bottom line:** AI cell and 3D models sharpen where scientists should run real lab and clinical trials next—they never replace real patient testing!

---

## 7. Interactive Web Explorer (v6.0) & Open Science for Everyone

All data tables, the **interactive 16-supplement co-medication filter** (Ivabradine, MCAS, POTS), our new **v6 GPU Foundation-Model Explorer** (`CellGemma`, `Boltz-2`, `ADMET-AI`), 5 ready-to-view 3D `.cif` models (`cofolding/boltz2_v6_models/`), and downloadable PDFs are published openly and free of charge at [github.com/marcelMaier/mecfs-open-discovery](https://github.com/marcelMaier/mecfs-open-discovery) (archive alias: [mecfs-alphafold-kinome](https://github.com/marcelMaier/mecfs-alphafold-kinome) · Zenodo Concept DOI: [`10.5281/zenodo.25124129`](https://doi.org/10.5281/zenodo.25124129)).

*License: CC BY-NC 4.0 + AlphaGenome Terms of Service Addendum + Apache 2.0 (`CellGemma`) + MIT (`Boltz-2` & `ADMET-AI`) (non-commercial research & education only; no ML training/distillation on AlphaGenome outputs; not medical advice). Sources: Vu et al. (2024, PMID:38232699, GEO GSE214283), DecodeME (2025), PrecisionLife (2022/2026), AlphaGenome 1/2/Atlas & CellGemma (Google DeepMind), Boltz-2 (MIT/Recursion), ADMET-AI (Stanford, 2024), GENCODE v46 (© 2024 EMBL-EBI), AlphaFold Kinome/DB, RCSB PDB, OpenFDA, ClinicalTrials.gov, PubMed & PubChem.*
