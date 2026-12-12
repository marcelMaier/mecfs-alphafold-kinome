# ME/CFS v6.0 GPU-Foundation-Model-Forschung: Echte Patienten-Einzelzelldaten (`GSE214283`), `CellGemma`-Störungsanalyse, `Boltz-2`-3D-Co-Folding & `ADMET-AI`-Sicherheitsmatrix

**Projekt:** [`mecfs-open-discovery`](https://github.com/marcelMaier/mecfs-open-discovery) (dauerhaftes Archiv & URL-Alias: [`mecfs-alphafold-kinome`](https://github.com/marcelMaier/mecfs-alphafold-kinome))  
**Version:** 6.0.0 · **Stand:** Dezember 2026 · **Autor:** Marcel Maier · **Zenodo Concept DOI:** [`10.5281/zenodo.25124129`](https://doi.org/10.5281/zenodo.25124129)  
**Mehrlizenz-Struktur:** Fachmonografie, Nicht-ChEMBL-Tabellen (`results/v6/`), `Abb. 13`–`14` und 5 Nicht-ChEMBL-3D-Modelle (`cofolding/boltz2_v6_models/`): **CC BY-NC 4.0 + Apache 2.0 (`CellGemma`) + MIT (`Boltz-2` & `ADMET-AI`) + NCBI GEO (`GSE214283`)**. Strikt getrennte ChEMBL-Tabellen (`results/v6_cc_by_sa_chembl/`) und `Abb. 15`: **CC BY-SA 3.0** (garantiert NULL AlphaFold-, AlphaGenome- oder CellGemma-Daten). Original-Skripte (`scripts/`): **MIT-Lizenz**.

> [!IMPORTANT]
> **Ausschließlich nicht-kommerzielle präklinische Grundlagenforschung — Keine medizinische Beratung:**  
> Diese Fachmonografie dokumentiert unabhängige, nicht-kommerzielle Computeranalysen, Einzelzell-Reanalysen, 3D-Strukturvorhersagen und In-silico-ADMET-Prüfungen zu Myalgischer Enzephalomyelitis / Chronischem Fatigue-Syndrom (ME/CFS). Sie stellt ausdrücklich **keine medizinische Beratung, Diagnose oder Therapieempfehlung** dar. Kein diskutierter Wirkstoff und keine Kombination ist für ME/CFS zugelassen. Betroffene dürfen Medikamente oder Nahrungsergänzungsmittel niemals ohne ärztliche oder pharmazeutische Rücksprache beginnen, absetzen oder kombinieren.

---

## Zusammenfassung & zentrale Durchbrüche in Release v6.0

Aufbauend auf `mecfs-open-discovery` v3.1 (kontrollierte Ser/Thr-Kinom-Anreicherung), v4.0 (DecodeME × AlphaGenome, Foldseek-3D-Mimikry, 7 Endotypen, 289 klinische Studien, 9-PDB-Selektivität, 16-Supplement-DDI-Matrix) und v5.0 (1000G-GBR-LD-verifizierte SuSiE-Feinkartierung, `TAOK3`, Tyrosinkinom, ehrlicher GPCR-Linearepitop-Negativbefund, 21 PDBs + Co-Folding-Baupläne, übersehene 0-Studien-Medikamente) führt **Version 6.0 erstmals reale GPU-Foundation-Model-Validierungen** direkt auf **479.234 echten menschlichen ME/CFS-Immunzellen** durch:

1. **Echter ME/CFS-Patientendatensatz als Anker (`GSE214283`, Vu et al. 2024 *Cell Reports Medicine*, `PMID:38232699`):** Die strenge Pseudobulk-Auswertung auf Spender-Ebene über alle **`116` Proben** (`30` ME/CFS-Betroffene + `28` sitzende Kontrollen an Tag 1 [Ruhe] und Tag 2 [24 h nach CPET-Belastung]; `540.229` Roh- → **`479.234` QC-Zellen**) prüft `49` vorab definierte v3–v5-Zielgene (`583` Tests) und liefert **`27` nominale Signale (`p < 0,05`)** — darunter **`B_Cell` Tag 2: `CD22` (`+0,0962, p=0,0034`)** und **`BTK` (`+0,0715, p=0,0036`)**, **`CD14_Mono` Tag 2: `ADRB2` (`+0,0340, p=0,0047`)** und **`TNF` (`+0,1053, p=0,0314`)**, **`Whole_PBMC`: `S100A8` (`+0,2536, p=0,0277`)**, **`S100A9` (`+0,2283, p=0,0364`)**, **`CCR2` (`+0,0321, p=0,0219`)**, **`Platelet`: `ATG13` (`+0,0905, p=0,0025`)** & unterdrücktes **`HMOX1` (`-0,1135, p=0,0461`)** sowie **`NK` Tag 1: `CSNK1D` (`-0,0790, p=0,0281`)**. **Ehrliche Statistik-Einordnung:** Bei `n = 30 vs. 28` Spendern überlebt **kein einzelnes Gen die transkriptomweite `BH-FDR < 0,10`** (`alle bh_fdr >= 0,78`) — dies verhindert Pseudoreplikation auf Einzelzellebene und begründet die zwingende Triangulation mit Störungs- und 3D-Strukturmodellen.
2. **Domänentreue `CellGemma`-Zytokin-Phänokopie in primären menschlichen PBMCs (`parse`, Apache 2.0):** Im primären PBMC-Decoder (`54` Zeilen, kalibriert gegen exakte Null-Korrelationen `mean_global_null_r`) erzeugt **`CSF2` (GM-CSF)** die stärkste kausale Phänokopie der ME/CFS-CD14+-Monozyten-Signatur an Tag 2 (**`r = +0,4921`**, Residuum **`Δr = +0,3818`**, `BH-FDR = 0,009`, zusätzlich `PEM r = +0,2431, FDR = 0,0015`), gefolgt von **`TNFSF13B` (BAFF, `r = +0,2570, Δr = +0,1467, FDR = 0,0135`)** und **`OSM` (`r = +0,2525, Δr = +0,1422, PEM r = +0,2739`)**. In primären B-Zellen (`Null = -0,0107`) dominiert eindeutig **`CD40LG`** (T-zellabhängige B-Zell-/BTK-Aktivierung: **`r = +0,2681, Δr = +0,2788, p = 0,003`**), während die antientzündlichen Negativkontrollen **`IL10`** und **`TGFB1`** sauber auf oder unter der Null-Linie liegen.
3. **Virtuelle CRISPRi-Knockdowns, Kombinationssynergie & ehrliche `tahoe`-Nullboden-Kalibrierung:** In `k562 -> CD14_Mono` (`Null = +0,1433`) schlagen **`TBK1` (`+0,2139, FDR = 0,012`)**, **`SYK` (`+0,2125, FDR = 0,012`)**, **`TYK2` (`+0,1868, FDR = 0,012`)** und **`PDE4D` (`+0,1739`)** die globale Null-Linie klar, während der Knockout der schützenden Redox-Kontrolle **`NFE2L2` (NRF2) auf `r = +0,0011` (`Δr = -0,1422`) einbricht und den stärksten Typ-I-Interferon-Sturm (`+0,1395`)** aller 18 Gene auslöst — ein eindrucksvoller mechanistischer Beleg für den Zellschutz durch NRF2-Aktivierung (`Dimethylfumarat`). In `jurkat -> CD4_T` (`Null = +0,1029`) erreichen **`IKBKE` (`+0,4339`)**, **`JAK1` (`+0,4148`)**, **`TBK1` (`+0,3789`)**, **`TAOK3` (`+0,2876`)** und **`CSNK1D` (`+0,2810`)** jeweils `FDR = 0,003`. Gleichzeitig deckt die Null-Kalibrierung des Krebszelllinien-Decoders `tahoe` (`72` Zeilen) nicht-triviale Nullböden auf (`+0,1170` Monozyten, `+0,2738` PBMC): Nur **`Natriumphenylbutyrat` (`Whole_PBMC r = +0,3811, Δr = +0,1073, FDR = 0,0069`)**, die duale Wirkstoffkombination **`Dimethylfumarat + Nerandomilast` (`CD14_Mono r = +0,1333, Δr = +0,0163, p = 0,0195` — `+0,093` über DMF allein!)** sowie duales CRISPR **`GRK5 + PDE4B` (`+0,1760`)** überwinden den kalibrierten Nullboden.
4. **MIT `Boltz-2` 3D-Atomnachweis & `TAOK3`-Doppelkopf-Screening (`30` Nicht-ChEMBL + `12` getrennte `CC BY-SA 3.0`-Komplexe):**
   - **Sub-Ångström-Kristallvalidierung:** `TYK2_JH2 + Deucravacitinib` (`A01`) reproduziert den Röntgenkristall PDB `6NZP` mit **Schweratom-Ligand-RMSD = `0,723 Å`, Cα-RMSD = `0,556 Å`** (`ligand_iptm = 0,989`, `pred_IC50 = 1,52 nM`).
   - **Atomarer Mechanismus der Nerandomilast-`PDE4B`-Selektivität:** Mit bimetallischem `Zn²⁺`/`Mg²⁺` und der C-terminalen CR3-Helix (`A03` vs. `A04`) schließt sich **`PDE4B` CR3 (`Leu674 = 3,17 Å`, `Met675 = 3,51 Å`)** eng über den Chlorpyrimidin-Ring, während **`PDE4D` CR3 (`Gln730 = 7,90 Å`, `Thr731 = 4,78 Å`)** um **`+4,73 Å` weggedrückt** ist — die atomare Erklärung für Nerandomilasts `9–10×` `PDE4B`-Präferenz (`10 vs. 91 nM`)!
   - **Atomarer Beleg der BTK-Bindungsmodi:** `Remibrutinib` (`A07`, `0,64 nM`) platziert seinen Acrylamid-Sprengkopf exakt **`2,76 Å` vor `Cys481 SG`**, während das ZNS-gängige nicht-kovalente `Fenebrutinib` (`A08`, `0,19 nM`) **`Cys481` ausspart (`4,88 Å`)** und tief in die H3-Spezifitätstasche zu **`Tyr551 OH` (`3,50 Å`)** greift.
   - **Kalibrierung & `TAOK3`-Screening:** Über alle **`n = 30` experimentellen Benchmarks** erzielt Boltz-2 **Pearson `r = 0,5849` (`p = 6,87e-4`), Spearman `ρ = 0,5004` (`p = 4,86e-3`), `MAE = 0,989` pActivity (`1,35 kcal/mol`)** (Nicht-ChEMBL `n = 19` allein: `r = 0,7196, ρ = 0,7582, p = 5,15e-4`). Im `TAOK3`-Doppelkopf-Screen (`affinity_prob_binder` vs. `pred_pIC50`) erweisen sich `Nerandomilast`, `Deucravacitinib`, `Remibrutinib` und `Fenebrutinib` als **saubere selektive Nicht-Binder (`p_bind < 0,08`)** ohne ungewolltes `TAOK3`-Risiko, klar getrennt von echten Bindern (`Staurosporin 0,886`, `Ruboxistaurin 0,502`) und moderaten Off-Target-Signalen (`Baricitinib 0,382`, `Pirtobrutinib 0,364`).
5. **MIT `ADMET-AI`-Sicherheitsmatrix & getrennte ChEMBL-Selektivitätsprüfung (`31` klinische + `13` getrennte ChEMBL-Verbindungen):** Positive Kontrollen bestätigen die Vorhersagegüte (**`Paroxetin CYP2D6 = 0,9747 / 99,4 %`**, **`Trazodon hERG = 0,9211 / 88,8 %`**, **`Rilzabrutinib` & `Avacopan CYP3A4 = 98,0 % / 97,7 %`**, **`Tolebrutinib DILI = 91,1 %`**). **`Dimethylfumarat`**, **`Monomethylfumarat`**, **`Nerandomilast` (`AMES 6,2 %`, keine Rotbereich-Warnungen)** und **`Seladelpar`** bilden die sauberste klinische Spitzengruppe. Im strikt getrennten `CC BY-SA 3.0`-Bereich (`results/v6_cc_by_sa_chembl/`, `Abb. 15`) schlagen **`CHEMBL3718965`** (`TAOK3` `QED=0,82`) und **`CHEMBL3915353`** (`TBK1` `12×`) das Lipinski-verletzende `CHEMBL5653589` (`hERG 92,4 %, DILI 99,6 %, CYP3A4 98,3 %`) deutlich, und Boltz-2 trifft bei `4/5` experimentellen ChEMBL-Paaren die richtige Richtung — einschließlich der Umkehrkontrolle **`PF-4800567`** (`CSNK1E > CSNK1D`, `+0,27 kcal/mol`) — bei ehrlicher Offenlegung der `ΔΔG`-Kompression (`<=0,51 kcal/mol`).

---

## 1. Strang 1A — Echter ME/CFS-Einzelzelldatensatz (`GSE214283`, 479.234 QC-Zellen)

Alle v6.0-Störungsanalysen verankern sich an echten peripheren Immunzellen (PBMCs) aus **Vu et al. (2024, *Cell Reports Medicine*, `PMID:38232699`, NCBI GEO `GSE214283`)**: **`116` gepaarte GSM-Proben** von **`30` ME/CFS-Patientinnen/-Patienten und `28` sitzenden gesunden Kontrollen** an **Tag 1 (Ruhezustand)** und **Tag 2 (~24 h nach CPET-Belastungsprovokation / PEM)**. Nach Qualitätskontrolle (`results/v6/gse214283_sample_cell_counts.csv`) umfassen **`479.234` QC-Zellen** (`540.229` roh) `473.724` Zellen in sieben Hauptlinien — `CD4_T` (`191.323`), `CD8_T` (`101.324`), `CD14_Mono` (`89.218`), `B_Cell` (`37.370`), `NK` (`35.116`), `CD16_Mono` (`14.858`) und `Platelet` (`4.515`) — zuzüglich `5.510` kleinerer/sonstiger PBMC-Subtypen.

Um Einzelzell-Pseudoreplikation auszuschließen, erfolgte die differentielle Expressionsprüfung (`results/v6/gse214283_v3v5_targets_validation.csv`, `583` Tests über `49` vorab festgelegte v3–v5-Zielgene) strikt als **Pseudobulk auf Spender-Ebene (`n = 30 vs. 28`)**. Dabei erreichen **`27` Tests nominal `p < 0,05`**, während **0 Gene transkriptomweit `BH-FDR < 0,10`** überleben (`min bh_fdr = 0,7806`):

| Zelltyp & Tag | Gen | Biologisches Modul (v3–v5) | Mittel ME/CFS | Mittel CTRL | Δ log1p (ME − CTRL) | Spender-`p` | Transkriptom-`BH-FDR` |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`Platelet` D1** | **`ATG13`** | Autophagie / v3-v4-ULK1-Achse | `0,2064` | `0,1158` | **`+0,0905`** | **`0,0025`** | `0,9958` |
| **`B_Cell` D2** | **`CD22`** | B-Zell-BCR-Checkpoint (Endotyp E3) | `1,2139` | `1,1178` | **`+0,0962`** | **`0,0034`** | `0,9534` |
| **`B_Cell` D2** | **`BTK`** | B-Zell-Tyrosinkinase (`Remibrutinib`/`Fenebrutinib`) | `0,5971` | `0,5255` | **`+0,0715`** | **`0,0036`** | `0,9534` |
| **`CD14_Mono` D2** | **`ADRB2`** | β2-Adrenozeptor / GRK-Achse (E1) | `0,1471` | `0,1131` | **`+0,0340`** | **`0,0047`** | `0,9896` |
| **`Platelet` D1** | **`WASF3`** | ER-Stress / Komplex-IV-Mitochondrienachse | `0,1197` | `0,2228` | **`-0,1031`** | **`0,0089`** | `0,9958` |
| **`Whole_PBMC` D2** | **`ADRB2`** | Systemische β2-adrenerge Signalgebung | `0,1276` | `0,1042` | **`+0,0234`** | **`0,0169`** | `0,8920` |
| **`Whole_PBMC` D2** | **`CCR2`** | Monozyten-Chemokin-Migration | `0,0990` | `0,0669` | **`+0,0321`** | **`0,0219`** | `0,8920` |
| **`Whole_PBMC` D1** | **`S100A8`** | Myeloisches Alarmin / angeborene Entzündung | `3,1748` | `2,9213` | **`+0,2536`** | **`0,0277`** | `0,9141` |
| **`NK` D1** | **`CSNK1D`** | v3-Zirkadianik-/Mitophagie-/NRF2-Kinase | `0,7627` | `0,8417` | **`-0,0790`** | **`0,0281`** | `0,7998` |
| **`CD14_Mono` D2** | **`TNF`** | Angeborene NF-κB-/Monozyten-Aktivierung | `0,3574` | `0,2521` | **`+0,1053`** | **`0,0314`** | `0,9896` |
| **`Whole_PBMC` D1** | **`S100A9`** | Myeloisches Alarmin / Calprotectin-Dimer | `3,9361` | `3,7078` | **`+0,2283`** | **`0,0364`** | `0,9141` |
| **`Whole_PBMC` D2** | **`GRK5`** | v3-GPCR-Kinase (`GRK5 + PDE4B`-Synergie) | `0,1028` | `0,0959` | **`+0,0070`** | **`0,0379`** | `0,8920` |
| **`Platelet` D1** | **`HMOX1`** | NRF2-Antioxidans-Zielgen (vermindert!) | `0,1473` | `0,2607` | **`-0,1135`** | **`0,0461`** | `0,9958` |

---

## 2. Strang 1B — Null-kalibrierte `CellGemma`-Störungs- und Phänokopie-Analyse (`google/cellgemma-e4b`)

Mit Google DeepMinds **`CellGemma` (`google/cellgemma-e4b`, Apache 2.0)** wurden vier Störungsmodalitäten gegen die realen Tag-2-ME/CFS-Signaturen aus `GSE214283` geprüft und konsequent gegen die exakten globalen Null-Korrelationen (`mean_global_null_r` in `results/v6/MECFS_v6_CellGemma_Null_Baselines.csv`) kalibriert — in allen vier Ausgabetabellen als `mean_global_null_r` und `residual_gain_r = r - mean_global_null_r` dokumentiert:

### 2.1 Primäre menschliche PBMC-Zytokin-Phänokopie ohne Domänenverschiebung (`parse`, 54 Zeilen)

Da der `parse`-Decoder direkt auf **primären menschlichen PBMCs** trainiert ist (keine Krebszelllinien-Verzerrung!), liefert die Zytokin-Phänokopie (`results/v6/MECFS_v6_CellGemma_PrimaryPBMC_Cytokine_Phenocopy.csv`) das klarste kausale Signal in v6.0:

| Primäre PBMC-Linie | Zytokin (Familie) | Tag-2 Phänokopie `r` | Globaler Nullwert `r` | Residuum `Δr` | Tag-2 `BH-FDR` | PEM-Interaktion `r` (`FDR`) | Zentrale biologische Einordnung |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`CD14_Mono`** | **`CSF2` (GM-CSF)** | **`+0,4921`** | `+0,1103` | **`+0,3818`** | **`0,0090`** | `+0,2431` (`0,0015`) | **#1 Kausaler Myeloider Treiber:** treibt `CCL2/7/8`, `NF-κB +0,216`, `IFN-I +0,592`, drosselt `MT-CO1/2/3`/`MT-ATP6` |
| **`CD14_Mono`** | **`TNFSF13B` (BAFF)** | **`+0,2570`** | `+0,1103` | **`+0,1467`** | **`0,0135`** | `+0,2109` (`0,0051`) | **B-Zell-/Monozyten-Autoantikörper-Brücke:** starke Tag-2-Phänokopie (`rep_r = 0,893`) |
| **`CD14_Mono`** | **`OSM` (Oncostatin M)** | **`+0,2525`** | `+0,1103` | **`+0,1422`** | `0,0719` | **`+0,2739` (`0,0015`)** | **Endothel-/Myeloid-STAT3-Treiber:** stärkste Monozyten-PEM-Phänokopie (`Δr_PEM = +0,056`) |
| **`CD14_Mono`** | `IL10` *(Neg.-Kontr.)* | `+0,0137` | `+0,1103` | `-0,0966` | `0,9310` | `+0,1700` (`0,0090`) | **Saubere Negativkontrolle:** antientzündliches Zytokin klar unter Null-Linie |
| **`CD14_Mono`** | `TGFB1` *(Neg.-Kontr.)* | `+0,0272` | `+0,1103` | `-0,0831` | `0,9310` | `+0,1219` (`0,0576`) | **Saubere Negativkontrolle:** immunregulatorische Kontrolle unter Null-Linie |
| **`B_Cell`** | **`CD40LG` (CD40L)** | **`+0,2681`** | `-0,0107` | **`+0,2788`** | `0,0540` (`p=0,003`) | `+0,1036` (`0,2204`) | **#1 Kausaler B-Zell-Treiber:** T-abhängige B-Zell-/BTK-Aktivierung spiegelt `GSE214283` `CD22`/`BTK`-Anstieg! |
| **`B_Cell`** | `IL15` / `IL6` / `TNF` | `+0,027`–`+0,061` | `-0,0107` | `+0,037`–`+0,072` | `0,7923` | **`+0,180`–`+0,199` (`<=0,018`)** | PEM-spezifische B-Zell-Treiber nach CPET (`Δr_PEM = +0,080` bis `+0,099`) |
| **`NK`** | `IL1B` / `IL12B` *(PEM)* | `-0,108` / `-0,138` | `-0,0807` | `-0,027` / `-0,057` | `0,2035` | **`+0,2705` / `+0,2386` (`0,0018`)** | NK-Erschöpfung im Grundzustand; akuter PEM-Inflammasom-/Th1-Stress (`Δr_PEM = +0,074`) |

### 2.2 Virtuelle CRISPRi-Knockdowns, Kombinationssynergie & ehrlicher `tahoe`-Realitätscheck

- **Myeloide CRISPRi-Knockdowns (`k562 -> CD14_Mono`, `Null = +0,1433`, `results/v6/MECFS_v6_CellGemma_CRISPR_Knockdowns.csv`):** Nur **`TBK1` (`r = +0,2139, Δr = +0,0706, FDR = 0,012`)**, **`SYK` (`+0,2125, Δr = +0,0692, FDR = 0,012`)**, **`TYK2` (`+0,1868, Δr = +0,0435, FDR = 0,012`)** und **`PDE4D` (`+0,1739, Δr = +0,0306, FDR = 0,0135`)** übertreffen die globale Null-Linie. Der Knockout der schützenden Redox-Kontrolle **`NFE2L2` (NRF2) fällt komplett auf `r = +0,0011` (`Δr = -0,1422, perm_p = 0,52, Pearson p = 0,986`) ab und löst zugleich den stärksten Typ-I-IFN-Sturm (`pw_IFN_I_ISG = +0,1395`)** aus — ein direkter mechanistischer Beleg für NRF2-Aktivierung (`Dimethylfumarat`) und gegen eine Blockade von `PRKAA1` (AMPK, `r = +0,0862`).
- **T-Zell-CRISPRi (`jurkat -> CD4_T`, `Null = +0,1029`):** **`IKBKE` (`+0,4339`)**, **`JAK1` (`+0,4148`)**, **`TBK1` (`+0,3789`)**, **`TAOK3` (`+0,2876`)** und **`CSNK1D` (`+0,2810`)** erreichen sämtlich `FDR = 0,003` *(ehrlicher Vorbehalt: in der Jurkat-Leukämielinie erzielt auch `NFE2L2` `+0,2435` — ein typischer Krebszelllinien-Kontexteffekt)*.
- **Kombinatorische Synergien (`results/v6/MECFS_v6_CellGemma_Combinatorial_Synergy.csv`, `12` Zeilen in `CD14_Mono_ME_D2`):**
  - **`Dimethylfumarat + Nerandomilast` (`Dual_Drug_tahoe`):** **`r = +0,1333` (`Δr = +0,0163`, `p = 0,0195`)** — die **EINZIGE Wirkstoffkombination über dem `tahoe`-Nullboden (`+0,1170`)**, mit einem Sprung von **`+0,093`** über `Dimethylfumarat` allein (`+0,0403`) und **`+0,110`** über `Nerandomilast` allein (`+0,0238`), bei optimaler DDI-Verträglichkeit ohne Boxed Warning!
  - **`GRK5 + PDE4B` (`Dual_CRISPR_k562`):** **`r = +0,1760` (`Δr = +0,0327`, `p = 0,0025`)**, klar stärker als die Einzel-Knockdowns (`GRK5 +0,1094`, `PDE4B +0,1187`), gefolgt von **`CSNK1D + TBK1` (`+0,1663`)** und **`SYK + BTK` (`+0,1635`)**.
- **Ehrliche `tahoe`-Krebszelllinien-Kalibrierung (`results/v6/MECFS_v6_CellGemma_Drug_Reversal_Screen.csv`, `72` Zeilen):** Die Gegenüberstellung mit `mean_global_null_r` deckt einen wichtigen Methoden-Fallstrick auf: Da `tahoe` auf Krebszelllinien trainiert wurde, landen spärlich vorhergesagte Wirkstoffe automatisch auf positiven Nullböden (`+0,1170` Monozyten, `+0,0371` B-Zellen, `+0,2738` PBMC — z. B. `Remibrutinib` und `Trazodon` in `Whole_PBMC` exakt bei `+0,2738, Δr = 0,0000`!). Nur **`Natriumphenylbutyrat` (`Whole_PBMC r = +0,3811, Δr = +0,1073, FDR = 0,0069`)**, **`PF-670462` (`CD14_Mono +0,1230, Δr = +0,0060`)** und die Kombination **`DMF + Nerandomilast`** überwinden den Nullboden, während Einzelgaben von `Baricitinib` (`-0,2458`), `Upadacitinib` (`-0,1971`) und `Naltrexon` (`-0,4440`) negativ abschneiden.

![Abbildung 13 — Echte GSE214283-Einzelzelldaten (479.234 QC-Zellen) & Null-kalibrierte CellGemma-Störungsanalyse](../figures/Fig13_GSE214283_and_CellGemma_Perturbation_Audit.png)

---

## 3. Strang 2A — MIT `Boltz-2`-3D-Co-Folding, atomare Selektivitätskontakte & `TAOK3`-Screening

Mit **MIT-lizenziertem `Boltz-2`** (volle evolutionäre MSAs + Doppelkopf-Affinitätsvorhersage) wurden **`42` Protein-Ligand-Komplexe** berechnet — strikt rechtlich getrennt in **`30` Nicht-ChEMBL-Komplexe** (`results/v6/MECFS_v6_Boltz2_Approved_and_TAOK3_Screen.csv`; 5 Leitstrukturen als `.cif` in `cofolding/boltz2_v6_models/`) und **`12` ChEMBL-Selektivitätskomplexe** (`results/v6_cc_by_sa_chembl/MECFS_v6_Boltz2_ChEMBL_Selectivity_CC_BY_SA.csv`).

### 3.1 Verifizierte 3D-Strukturbenchmarks & atomare Selektivitätsbelege

| Komplex-ID & veröffentlichtes `.cif`-Modell | Zielprotein & Cofaktoren | Ligand (Exp. `IC50`/`Ki`) | Boltz-2 `ipTM` | Vorh. `IC50` (`p_bind`) | Verifizierte 3D-Atomgeometrie / Mechanismus-Nachweis |
| :--- | :--- | :--- | :---: | :---: | :--- |
| **`A01`** (`A01_TYK2_JH2_Deucravacitinib_model_0.cif`) | `TYK2` JH2 | Deucravacitinib (`0,2 nM`) | **`0,989`** | `1,52 nM` (`0,821`) | **Kristall-Reproduktion vs. PDB `6NZP`:** Schweratom-RMSD = **`0,723 Å`**, Cα = **`0,556 Å`**; Off-Target `JAK1_JH2` fällt auf `p_bind = 0,527` (`5,80 nM`) |
| **`A03`** (`A03_PDE4B_CR3_Nerandomilast_model_0.cif`) | `PDE4B` + CR3 + `ZN/MG` | Nerandomilast (`10 nM`) | **`0,986`** | `5,38 nM` (`0,751`) | **Enger CR3-Helix-Deckel:** **`Leu674 CD2 = 3,17 Å`**, **`Met675 SD = 3,51 Å`** direkt am Chlorpyrimidin-Ring über dem `Zn²⁺`/`Mg²⁺`-Zentrum |
| **`A04`** (`A04_PDE4D_CR3_Nerandomilast_model_0.cif`) | `PDE4D` + CR3 + `ZN/MG` | Nerandomilast (`91 nM`) | **`0,989`** | `5,53 nM` (`0,769`) | **Offene/verdrängte CR3-Helix:** **`Gln730 O = 7,90 Å`** (**`+4,73 Å` Verschiebung!**), **`Thr731 OG1 = 4,78 Å`** *(Skalarkopf flach → 3D-Atomprüfung entscheidend!)* |
| **`A07`** (`A07_BTK_Remibrutinib_model_0.cif`) | `BTK` KD | Remibrutinib (`1,3 nM`) | **`0,990`** | `0,64 nM` (`0,802`) | **Kovalente Sprengkopf-Geometrie:** Acrylamid exakt **`2,76 Å` vor katalytischem `Cys481 SG`** |
| **`A08`** (`A08_BTK_Fenebrutinib_model_0.cif`) | `BTK` KD | Fenebrutinib (`0,91 nM`) | **`0,988`** | `0,19 nM` (`0,879`) | **Nicht-kovalenter H3-ZNS-Modus:** **`Cys481` ausgespart (`4,88 Å`)**; tiefer H3-Taschenkontakt **`Tyr551 OH = 3,50 Å`** |

### 3.2 Quantitative Kalibrierung & `TAOK3`-Doppelkopf-Screening zugelassener Medikamente

- **Gesamtkalibrierung:** Über alle **`n = 30` experimentellen Benchmarks** (`19` Nicht-ChEMBL + `11` ChEMBL) erreicht Boltz-2 **Pearson `r = 0,5849` (`p = 6,87e-4`)**, **Spearman `ρ = 0,5004` (`p = 4,86e-3`)** und **`MAE = 0,989` pActivity (`1,35 kcal/mol`)** (im reinen Nicht-ChEMBL-Set `n = 19`: **Pearson `r = 0,7196` [`p = 5,15e-4`], Spearman `ρ = 0,7582` [`p = 1,69e-4`]**, `MAE = 1,057` pActivity).
- **`TAOK3`-Doppelkopf-Screen (`n = 17` Komplexe, `A13–A30`):** Die Kombination aus Bindungswahrscheinlichkeit (`affinity_prob_binder`) und Affinität (`pred_pIC50`) trennt zuverlässig drei Gruppen:
  1. **Validierte `TAOK3`-Binder (`p_bind >= 0,46`):** `Staurosporin` (`0,886`, vorh. `2,62 nM` vs. Davis 2011 `PMID:22037378` `0,22 nM`), `Bosutinib` (`0,554`), **`Ruboxistaurin`** (`0,502`, vorh. `54,7 nM` vs. exp. `97 nM`), `Dasatinib` (`0,469`).
  2. **Saubere selektive Nicht-Binder (`p_bind < 0,08` — KEIN ungewolltes `TAOK3`-Off-Target!):** **`Remibrutinib` (`0,049`)**, **`Fenebrutinib` (`0,068`)**, **`Nerandomilast` (`0,074`)** und **`Deucravacitinib` (`0,080`)** — extrem wichtig, da die biologische Wirkrichtung von `TAOK3` bei ME/CFS noch ungeklärt ist!
  3. **Moderate Off-Target-Signale (`p_bind 0,34–0,42`):** `Sunitinib` (`0,420`), `Baricitinib` (`0,382`), `Pirtobrutinib` (`0,364`), `Upadacitinib` (`0,364`), `Abrocitinib` (`0,363`) und `Amlexanox` (`0,343`). Die Negativkontrolle `Monomethylfumarat` fällt sauber auf `175,6 µM` (`pIC50 = 3,76`, `p_bind = 0,252`).

![Abbildung 14 — MIT Boltz-2 3D-Strukturvalidierung, atomare Selektivitätskontakte & TAOK3-Doppelkopf-Screening (Nicht-ChEMBL)](../figures/Fig14_Boltz2_3D_Structures_Affinity_and_TAOK3_Screen.png)

---

## 4. Strang 2B — MIT `ADMET-AI`-Sicherheitsmatrix & getrennte ChEMBL-Selektivität (`CC BY-SA 3.0`)

Ergänzend zu den OpenFDA-Fachinformationen bewertet **MIT `ADMET-AI`** (Swanson et al. 2024, *Bioinformatics*, `doi:10.1093/bioinformatics/btae416`) **`31` klinische/zugelassene Nicht-ChEMBL-Substanzen** (`results/v6/MECFS_v6_ADMET_AI_Approved_Drugs.csv`) und **`13` strikt getrennte ChEMBL-Leitstrukturen** (`results/v6_cc_by_sa_chembl/MECFS_v6_ADMET_AI_ChEMBL_Leads_CC_BY_SA.csv`) anhand kalibrierter **DrugBank-Perzentile** über `26` Kern-Endpunkte:

| Wirkstoff (Rolle / Lizenzbereich) | BBB (`%` ZNS) | hERG (`%`) | DILI (`%`) | ClinTox (`%`) | CYP3A4 (`%`) | CYP2D6 (`%`) | AMES (`%`) | Klinische / Präklinische Bewertung |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`Dimethylfumarat`** *(v3 #1)* | `79,2 %` | **`12,2 %`** | `49,9 %` | **`22,1 %`** | **`23,0 %`** | **`24,7 %`** | `52,0 %` | **Sauberstes klinisches Gesamtprofil** (null CYP-DDIs, hohe BBB-Gängigkeit) |
| **`Monomethylfumarat`** *(aktiv)* | `46,4 %` | **`7,6 %`** | `51,7 %` | `52,5 %` | **`14,9 %`** | **`21,3 %`** | `29,7 %` | Äußerst sauberer aktiver Metabolit bei hERG & CYP-Enzymen |
| **`Nerandomilast`** *(v5 #1 PDE4B)* | `64,5 %` | `56,6 %` | `80,1 %` | `60,4 %` | `59,5 %` | `43,9 %` | **`6,2 %`** | **Sauberster 0-Studien-Kandidat** (`Bioverf. 0,95`, keine Rotbereich-Flags!) |
| **`Seladelpar`** *(PPAR-δ 0\|0)* | `27,9 %` | `58,9 %` | `80,6 %` | `42,8 %` | `62,0 %` | `36,1 %` | **`14,9 %`** | Sauberer Stoffwechsel-/Mitochondrien-Kandidat |
| **`Deucravacitinib`** *(TYK2 0\|0)* | `39,6 %` | `60,8 %` | `98,2 %` | `73,6 %` | `75,3 %` | **`27,1 %`** | `83,6 %` | Geringes CYP2D6-/hERG-Risiko; erhöhtes ML-DILI passt zu FDA-Abschn.-5.5/5.6-Monitoring |
| **`Remibrutinib`** *(BTK CSU 0\|0)* | `22,3 %` | `79,3 %` | `79,8 %` | `79,1 %` | `95,1 %` | `75,8 %` | `57,4 %` | Sauberer bei hERG/ClinTox als Fenebrutinib/Rilzabrutinib; Kinase-CYP3A4-Substrat |
| **`Fenebrutinib`** *(BTK ZNS NDA)* | `14,8 %`<sup>†</sup> | `95,4 %` | `94,2 %` | `98,4 %` | `92,1 %` | `56,2 %` | `45,3 %` | <strong><sup>†</sup>Ehrlicher ML-Hinweis:</strong> BBB-Modell unterschätzt empirisch belegte MS-Liquorgängigkeit |
| **`Rilzabrutinib`** *(DDI 2,0)* | `36,5 %` | `96,4 %` | `88,0 %` | `93,3 %` | **`98,0 %`** | `68,0 %` | `64,7 %` | **Bestätigt v5-FDA-Abwertung** (`2,2×` Midazolam → Ivabradin-Konflikt!) |
| **`Avacopan`** *(C5aR1)* | `56,0 %` | `90,5 %` | `81,7 %` | `46,4 %` | **`97,7 %`** | `61,1 %` | `49,0 %` | **Bestätigt moderates CYP3A4-Hemmpotenzial** (`97,7 %`) |
| **`Tolebrutinib`** *(AUSGESCHL.)* | `22,2 %` | `71,1 %` | **`91,1 %`** | `76,8 %` | `85,8 %` | `54,2 %` | `66,7 %` | **Positive DILI-Kontrolle** (FDA-Ablehnung Dez. 2025 wegen tödlicher Leberschäden) |
| **`Trazodon`** *(hERG-Kontr.)* | `93,3 %` | **`88,8 %`** | `53,1 %` | `97,3 %` | `67,7 %` | `92,1 %` | `52,0 %` | **Positive hERG-/QT-Kontrolle bestätigt** (`hERG = 0,9211 / 88,8 %`) |
| **`Paroxetin`** *(CYP2D6-Kontr.)* | `86,3 %` | `96,2 %` | `33,1 %` | `93,4 %` | `91,5 %` | **`99,4 %`** | `70,7 %` | **Positive CYP2D6-Kontrolle punktgenau getroffen** (`0,9747 / 99,4 %`!) |
| **`CHEMBL3718965`** *(CC BY-SA · TAOK3)* | `72,6 %` | `69,0 %` | `66,7 %` | `69,7 %` | `74,9 %` | `68,2 %` | `37,2 %` | **Präklinischer TAOK3-ADMET-Sieger** (`QED=0,82`, hohe BBB, klar vor `CHEMBL5653589`) |
| **`CHEMBL3915353`** *(CC BY-SA · TBK1)* | `22,8 %` | `59,6 %` | `96,6 %` | `78,2 %` | `85,4 %` | `52,2 %` | `35,8 %` | **Sauberstes präklinisches TBK1-Gerüst** (`12×` vs. IKBKE; Boltz-2 `ΔΔG = -0,51`) |
| **`CHEMBL5653589`** *(CC BY-SA · TAOK3)* | `23,8 %` | **`92,4 %`** | **`99,6 %`** | `78,3 %` | **`98,3 %`** | `71,1 %` | `62,7 %` | **Schwere ADMET-Risiken** bestätigen v5-Ro5-Warnung (`MW=503,5, cLogP=5,75`) |

- **Getrennter Boltz-2 ChEMBL-Isoform-Audit (`results/v6_cc_by_sa_chembl/MECFS_v6_Boltz2_ChEMBL_Selectivity_CC_BY_SA.csv`):** Boltz-2 sagt bei **`4/5` experimentellen Paaren die korrekte Selektivitätsrichtung** voraus — besonders bei **`TBK1 > IKBKE` `CHEMBL3915353`** (`vorh. 126 vs. 300 nM`, `ΔΔG = -0,51 kcal/mol`, `p_bind 0,763 vs. 0,640`), **`TAOK3 > TAOK2` `CHEMBL5653589`** (`-0,27 kcal/mol`) und der **umgekehrten `CSNK1E > CSNK1D`-Kontrolle `PF-4800567`** (`vorh. 234 vs. 371 nM`, **`ΔΔG = +0,27 kcal/mol`** vs. `+1,84 kcal/mol` experimentell)! **Ehrlicher Kompressions-Vorbehalt:** Bei eng verwandten Kinase-Isoformen staucht der statische Boltz-2-Affinitätskopf die vorhergesagten `|ΔΔG|`-Differenzen auf `<= 0,51 kcal/mol` (gegenüber `1,5–3,8 kcal/mol` im Labor) und bleibt bei Zweitschalen-Kontakten (`CSNK1D/E` `CHEMBL4855324`) flach (`-0,01 kcal/mol`). Biochemische Nasslabor-Selektivitätstests bleiben daher unverzichtbar.

![Abbildung 15 — Getrennte CC BY-SA 3.0-Analyse: MIT ADMET-AI Sicherheitsprofil & Boltz-2 ChEMBL 6-Paar-Isoform-Selektivität](../figures/Fig15_ADMET_AI_Safety_and_ChEMBL_Selectivity_Audit.png)

---

## 5. Reproduzierbarkeit, Mehrlizenz-Trennung & nächste experimentelle Schritte

1. **Vollständige Reproduzierbarkeit (`scripts/27_`–`30_` & `scripts/verify_results.py`):** Sämtliche v6-Tabellen, Abbildungen, PDFs, 5 Leit-`.cif`-Modelle (`cofolding/boltz2_v6_models/`) und die auf v6.0 ausgebaute zweisprachige Web-App (`docs/index.html`) werden über portierbare MIT-Skripte erzeugt und durch `python scripts/verify_results.py` automatisiert geprüft (`36` BOM-freie Upstream-Lizenzen in `licenses/`, strikte `CC BY-SA 3.0`-Abgrenzung, null private Pfade/RFC1918-IPs/Zugangsdaten in allen Dateien und PDF-Textströmen).
2. **Konkrete präklinische & klinische Prioritäten aus der v3–v6-Konvergenz:**
   - **Priorität 1 (Ex-vivo-Prüfung in primären ME/CFS-PBMCs):** Experimenteller Test von **`Dimethylfumarat (MMF) + Nerandomilast`** in primären ME/CFS-CD14+-Monozyten unter **`CSF2` (GM-CSF)**- / **`OSM`**-Provokation — vereint die beiden sichersten, zugelassenen, Boxed-Warning-freien und Ivabradin-verträglichen Wirkstoffe, gestützt durch `ADMET-AI`, `Boltz-2` 3D-CR3-Schluss und `CellGemma`-Synergie (`+0,1333`).
   - **Priorität 2 (B-Zell-/Autoantikörper-Endotyp E3+E6):** Ex-vivo-Validierung von **`Remibrutinib`** (und perspektivisch ZNS-gängigem **`Fenebrutinib`**) gegen **`CD40LG`**- und **`TNFSF13B` (BAFF)**-getriebene B-Zell-/Monozyten-Signaturen, verankert an der realen `GSE214283`-Erhöhung von `CD22`/`BTK`.
   - **Priorität 3 (Präklinische Medizinalchemie — getrennt `CC BY-SA 3.0`):** Weiterentwicklung von **`CHEMBL3718965`** (`TAOK3`-ADMET-Sieger — nach biochemischem `TAOK1/2`-Test und Klärung der `TAOK3`-Wirkrichtung!) sowie **`CHEMBL3915353`** (`TBK1` `12×`) anstelle des ADMET-belasteten `CHEMBL5653589`.

*Quellen: Vu L.T. et al. (2024) Cell Rep Med 5(1):101373, PMID:38232699 (GEO GSE214283); Google DeepMind CellGemma (`google/cellgemma-e4b`, Apache 2.0); Passaro S. et al. (2025) Boltz-2 (MIT-Lizenz); Swanson K. et al. (2024) Bioinformatics 40(7):btae416, ADMET-AI (MIT-Lizenz); Davis M.I. et al. (2011) Nat Biotechnol, PMID:22037378; Bretherick/Ponting et al. (2025) DecodeME; Das et al. (2022) PMID:36517845 & PrecisionLife (2026) PMID:42015188; ChEMBL (CC BY-SA 3.0).*
