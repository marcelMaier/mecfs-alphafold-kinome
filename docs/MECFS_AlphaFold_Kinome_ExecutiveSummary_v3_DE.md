# AlphaFold Kinome × ME/CFS: Kompaktes Executive Summary (v3)

> **Einordnung:** Präklinische, statistisch auditierte Hypothesen- und Repurposing-Analyse für die akademische ME/CFS-Forschung. **Keine Therapieempfehlung** zur Selbstanwendung. Alle Rohdaten, Kontrollpanels, 5.000×-Permutationsskripte und 300-DPI-Abbildungen sind vollständig reproduzierbar unter `https://github.com/marcelMaier/mecfs-alphafold-kinome` hinterlegt.

---

## 1. Kernbotschaft in 60 Sekunden

Durch die systematische Anwendung von **AlphaFold Kinome (AFK)** (3D-strukturbasierte Ser/Thr-Kinase-Substrat-Vorhersage) auf **56 humane ME/CFS-Schlüsselproteine aus 8 biologischen Säulen** — kontrolliert gegen **zwei strenge Negativkontrollen** (`CTRL127` ungefiltert sowie ein **exakt 2:1 nach Kompartiment, Kinase-Anteil und Sequenzlänge gematchtes humanes Kontrollset `CTRL_Matched`, `n = 112`**) mittels **5.000× Protein-Cluster-Permutation + Benjamini-Hochberg-FDR**, ergänzt durch **nicht-zirkuläre Reverse-Scan-Reactome-Analysen**, **STRING v12 (`TaxID 9606`, 65 Knoten / 343 Kanten)**, **AlphaFold DB v6 pLDDT-Strukturkoordinaten**, **reale humane ME/CFS-Patienten-Omics** (Chacko et al. 2016, Sweetman 2020, Germain 2025 & Glass/Giloteaux 2025 PEM-Proteomik, 2026 Serum-Phosphoproteomik) sowie ein **OpenFDA-FAERS- und Co-Medikations-DDI-Audit** — ergeben sich **drei belastbare, unmittelbar im Labor prüfbare Erkenntnisse**:

1. **Methodische Ehrlichkeit (Null Übertreibung):** Nach Beseitigung von Paralog-Doppelzählungen und Inner-Protein-Pseudoreplikation überlebt **keine einzelne Kinase kinomweit `BH-FDR < 0,05`** (frühere naive Site-Level-Ansprüche wurden explizit verworfen). Selbst unter strengem Kompartiment- und Längen-Matching (`30,4 %` Membran, `26,8 %` Mitochondrien, `8,9 %` Kinasen; Medianlänge `736 vs. 729 aa`) bleiben jedoch genau **drei Achsen nominal signifikant (`p_clust < 0,05`)**:
   - **`GRK`-Familie (`p_clust = 0,0120`, `OR = 2,46` gematcht; `C127 BH-FDR = 0,038`)** — mit **`ADRBK1`/GRK2 (`p = 0,0126`, Chacko-2016-NK ▲ UP)**, **`ADRBK2`/GRK3 (`p = 0,0148`, Chacko-2016-NK ▲ UP)** und **`GRK5` (`p = 0,0426`)**. Im unvoreingenommenen proteomweiten Reverse-Scan (`n = 59`, Reactome `R-HSA-375276/373076`, `FDR = 2,00e-15`) ist der **Bradykinin-B2-Rezeptor (`BDKRB2 T372`, `P = 0,72`)** das #1-Substrat von `GRK5` im gesamten menschlichen Proteom — exakt jene Achse, deren eNOS-Aktivierung durch ME/CFS-Plasma blockiert wird (`PMID:35074481`), ergänzt durch `ADRB2 S355/S356`, `AGTR1`, `EDNRA`, `CHRM3` und das neue Ziel **`WASF3 S230`** (`pLDDT = 36,78`).
   - **`CK1`-Familie (`p_clust = 0,0306`, `OR = 1,84`)** — insbesondere **`CSNK1D` (CK1δ, `p = 0,0328`, `OR = 1,91`)** über 7/8 Säulen auf `PER2 T675`, `NFE2L2` (NRF2 `DSGIS`-Degron `S344/S347`, neuartige AFK-#1/#2-Vorhersage neben validiertem GSK-3β), `CD22 S780`, `ATG13 T351`, `SQSTM1 S342`, `STOML2 S332` (Reverse-Scan `R-HSA-9931510 FDR = 6,36e-5`) sowie **`SIRT2 S27` (`P = 0,70`)** & **`PDIA4 S468`** in realen humanen PEM-Proteomen (Germain / Glass-Giloteaux 2025).
   - **`CAMKL` / `PRKAA1` (AMPKα1, `p_clust = 0,0160`, `OR = 2,29`)** — protektive Energiesensor-Kinase (nicht hemmen, sondern erhalten!). Promiskuitive Hintergrundkinasen (`ATM`, `ATR`, `PLK1`, `STK3/4`, `CSNK2A1` `p = 0,24`) wurden sauber verworfen.
2. **Strenges Pharmakokinetik-, FAERS- & ME/CFS-Co-Medikations-DDI-Ranking (inkl. RECLAIM-Korrektur):**
   - **#1 EU/DE-IIT-Machbarkeit (sofort prüfbar):** **Dimethylfumarat** (*Tecfidera*/Generika, FAERS `n = 122.568`) / **Diroximelfumarat** (*Vumerity*, `n = 12.103`) — **NRF2-Aktivierung** (umgeht CK1δ/GSK-3β-Degron; 2026 Serum-Phosphoproteomik Nrf2-PC1 `FDR = 0,007`) + GAPDH-Immunmodulation; **0 CYP/P-gp-DDIs** mit Ivabradin, β-Blockern, LDN, Pyridostigmin, Fludrocortison und Midodrin; negative Thorough-QT-Studie; >10 Jahre klinische Neurologie-Erfahrung; `0` ME/CFS-/LC-Studien.
   - **#2 Dual-Axis EU-IIT (nach obligatorischem Assay-B-Gate):** **Fostamatinib** (*Tavlesse*, EMA/DE zugelassen, FAERS `n = 516`) — klinisch freies `R406` (`Cmax_u ≈ 20–30 nM`) trifft *sowohl* **`SYK` (`Kd 19–30 nM`, Autoantikörper/FcγR/B-Zelle, STRING `SYK–CD22 = 0,959`)** *als auch* **`TBK1` (`Kd ≈ 22 nM`, `STING1 S366`/`TICAM1 S210`, STRING `0,982–0,999`)**. Zwingender *Ex-vivo*-Vortest nötig (Netto-IRF3/IFN-Suppression vs. paradoxe TAK1-Aktivierung; CYP3A4/BCRP/Hypertonie-Monitoring).
   - **#3–#5 Stratifizierte / präklinische Achsen:** **Amlexanox** (Japan *Solfa*, EU nur IIT-Import; `TBK1/IKKε` + `GRK5` [Sub-IC50 frei] + `PDE4B`; POTS/MCAS- & pan-GRK-Vasokonstriktions-Vorbehalt), **Ruboxistaurin** (Phase 3, `PKCβ → eNOS T495`), **`PF-05251749`/`PF-670462`** (Phase 1, `CK1δ/ε`, saubere CYP3A/QTc-Humanstudien).
   - **Aktiv verworfen / herabgestuft:** **Pentoxifyllin & Ibudilast** (*RECLAIM* Long-COVID-RCT `NCT05513560`, `N = 460`, keine Überlegenheit vs. Placebo); **Paroxetin** (starker CYP2D6-Hemmer → Metoprolol/Nebivolol-Bradykardie/POTS-Kollaps, sub-therapeutisch für GRK2) und **Trazodon** (QT-Verlängerung mit Ivabradin + orthostatische Synkope).
3. **Komplementär zu laufenden klinischen Studien (`0 %` Überschneidung):** Während aktuelle akademische Programme (u. a. Vericiguat, Immunadsorption, Inebilizumab, HBOT) extrazelluläre Autoantikörper oder distale sGC-Effektoren adressieren, schließen intrazelluläre Ser/Thr-Kinase- und NRF2-Modulatoren die mechanistische Lücke dazwischen.

---

## 2. Vorschlag für vier kostengünstige *Ex-vivo*-Pilotassays (1–3 Wochen)

| Assay | Labor-Plattform | Testsubstanzen (Konzentration) | Primärer Readout | Klares Go / No-Go-Kriterium |
| :--- | :--- | :--- | :--- | :--- |
| **A** | HUVEC + ME/CFS-Plasma / IgG | **Ruboxistaurin** (`50–200 nM`) vs. **Amlexanox** (`5–50 µM`) | `p-eNOS (T495/S1177)`, Bradykinin-NO, β2-AR-cAMP vs. AT1R/ET-1-Ca²⁺ | ≥30 % NO-Rescue / p-T495-Senkung **ohne** verstärkte AT1R/ET-1-Vasokonstriktion |
| **B** | ME/CFS-PBMCs & ER-gestresste Myoblasten | **DMF/MMF** (`10–30 µM`), **R406** (`20–100 nM`), **PF-670462** (`0,1–1 µM`), **4-PBA** (`1–3 mM`) | `p-IRF3/IFN-I` (vs. `p-TAK1`), `NRF2/NQO1`, `WASF3`, Seahorse Komplex-IV | Für R406: ≥40 % IFN-I-Senkung **ohne** TAK1/NF-κB-Anstieg; für DMF/PF: ≥20 % OCR-Rescue |
| **C** | Isolierte ME/CFS-NK-Zellen (`TRPM3`) | **`SGC-CK2-2`** (`0,1–1 µM`, streng präklinisch, bidirektional!) | Pregnenolonsulfat-Ca²⁺-Flux, NK-Zytotoxizität, **`p-SQSTM1 S403`** | Go nur bei Ca²⁺-Rescue **ohne** Verlust von p62-S403-STING-Clearance |
| **D** | ME/CFS-B-Zellen / PBMCs (Zirkadianik) | **`PF-670462`/`PF-05251749`** (`0,1–1 µM`) vs. **DMF/MMF** (`20 µM`) | `PER2`-Oszillation, `CD22`-Signaling, `STOML2`/Superkomplex-BN-PAGE | Reproduzierbare Normalisierung von ≥2 Readouts in ≥5/8 Patientenproben |

---

## 3. Vollständiges Daten- & Dokumentenpaket (Open Science)

- **Öffentliches GitHub-Repository:** `https://github.com/marcelMaier/mecfs-alphafold-kinome`
- **Vollständiges Whitepaper (v3):** `docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf` (inkl. engl. Abstract, Methodik, 3× 300-DPI-Abbildungen, Literatur- & Lizenzliste)
- **Auditierbare CSV-Datensätze & Skripte:** `results/MECFS_v3_*.csv` sowie reproduzierbare Python-Pipeline `scripts/01_...py` bis `scripts/11_render_pdfs.py`
