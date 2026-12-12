# ME/CFS-Forschung einfach erklärt — Was neue Gen-, Struktur- und Medikamentenanalysen zeigen (und was nicht)

**Stand:** Dezember 2026 (Open-Science-Projekt `mecfs-open-discovery`, Version 5.0 · dauerhaftes Archiv: `mecfs-alphafold-kinome`)  
**Für wen ist dieser Leitfaden gedacht?** Für Menschen mit ME/CFS oder Post-COVID, für Angehörige, Freundinnen und Freunde sowie für Ärztinnen und Ärzte, die einen ehrlichen, verständlichen Überblick über alle Ergebnisse der Versionen 3, 4 und 5 ohne Fachchinesisch suchen.

> [!IMPORTANT]
> **Bitte zuerst lesen — Keine medizinische Beratung:**  
> Dieser Text stammt aus einem privaten, rein nicht-kommerziellen Forschungsprojekt. Es geht um **Grundlagenforschung am Computer und die Auswertung veröffentlichter Studien** — **nicht** um ärztliche Beratung, Diagnosen oder Therapieempfehlungen. Kein hier genannter Wirkstoff ist bisher für ME/CFS zugelassen. Bitte starten, stoppen oder kombinieren Sie **niemals** Medikamente oder Nahrungsergänzungsmittel auf eigene Faust, ohne vorher mit Ihrer behandelnden Ärztin oder Ihrem Arzt zu sprechen.

---

## 1. Warum dieses Forschungsprojekt existiert — und die wichtigste Botschaft vorweg

Viele Menschen mit ME/CFS erleben über Jahre hinweg Zweifel, Fehldiagnosen und den schmerzhaften Satz, „alle Standard-Blutwerte seien doch normal“. Gleichzeitig fehlt es weltweit an großen, gut finanzierten Medikamentenstudien — und Betroffene geben oft viel Geld für Nahrungsergänzungsmittel aus, über deren tatsächliche Wirkung oder Risiken kaum jemand ehrlich aufklärt.

Dieses freie, offene Forschungsprojekt verfolgt ein einfaches Ziel: **mit den modernsten biologischen Analysewerkzeugen unserer Zeit (AlphaFold Kinome, AlphaGenome, Foldseek, PyMOL-3D-Strukturbiologie, weltweiten Studiendatenbanken und FDA-Arzneimittelsicherheitsdaten) sachlich, ehrlich und nachprüfbar herauszufinden:**

1. **Welche biologischen Schalter bei ME/CFS wirklich verändert sind** (und welche populären Theorien einer strengen Kontrolle *nicht* standhalten).
2. **Warum ME/CFS nicht „eine einzige Krankheit“ ist**, sondern aus mehreren biologischen Untergruppen besteht.
3. **Welche bereits zugelassenen, bisher völlig übersehenen Medikamente (0 ME/CFS-Studien!) und neuen Wirkstoff-Baupläne** als Nächstes in seriösen Studien getestet werden sollten — unter strenger Prüfung von Nebenwirkungen und Wechselwirkungen mit typischen ME/CFS- und POTS-Medikamenten.
4. **Welche Nahrungsergänzungsmittel** echte Studiendaten haben, welche nachweislich wirkungslos waren — und **welche gefährliche Wechselwirkungen** auslösen können.

> [!TIP]
> **Die wichtigste Botschaft für Betroffene und Angehörige:**  
> Moderne Genetik, Muskel-MRT-Messungen, Immunzell-Profile und Strukturbiologie zeigen übereinstimmend: **ME/CFS ist eine messbare, körperlich-biologische Multisystem-Erkrankung.** Wenn Standard-Blutwerte unauffällig sind, liegt das nicht daran, dass „nichts da ist“ — sondern daran, dass Routine-Labore weder Zell-Schalter noch Muskel-Natrium oder feine Immun-Untergruppen messen.

---

## 2. Was wir über die biologischen Ursachen herausgefunden haben (v3–v5 einfach erklärt)

### A. Genetik & verborgene „Dimmer-Schalter“ in der DNA (DecodeME × AlphaGenome + v5-Feinkartierung)
Die britische **DecodeME-Studie** (die größte Genstudie zu ME/CFS mit über 15.500 Betroffenen) fand acht Regionen im Erbgut, die das Risiko für ME/CFS leicht erhöhen. Mithilfe von **AlphaGenome** (alle Varianten sind interaktiv im [AlphaGenome Atlas](https://deepmind.google.com/science/alphagenome/atlas) einsehbar) und einer neuen **v5-Feinkartierung (mit britischer 1000G-GBR-Kopplungsprüfung)** zeigen sich konkrete zelluläre Mechanismen:
- **Lungen-, Herz- & Immun-Schalter (`CCPG1` / `RSL24D1`, `rs7165327` & gekoppeltes `rs8035778`, `r² = 1,000`, [im Atlas ansehen](https://deepmind.google.com/science/alphagenome/atlas?q=chr15:54873376:C%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)):** Öffnet DNA in Lungen- und Herzmuskelzellen und verändert über 1.300 Regulationssignale in Immunzellen.
- **Immun- und Spleiß-Schalter (`TAOK3`, Variante `rs58282262`, [Spleiß- & RNA-Vergleich im Atlas](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr12:118202773:A%3EAT&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr12:118202773:A%3EAT:SPLICE_JUNCTIONS:junction_UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:118201463:118212913,chr12:118202773:A%3EAT:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:0:0&i=chr12:118149800-118372907)):** Sitzt direkt in Intron 11 des Immun-Enzyms `TAOK3` (1.310 Bausteine vor Exon 12) und verändert über 1.000 Signale in Milz und weißen Blutkörperchen. *Wichtig:* Ob `TAOK3` bei ME/CFS zu aktiv oder zu schwach ist, muss im Labor noch geklärt werden, bevor man Hemmstoffe testet!
- **Neue v5-Spleiß- & Chromatin-Treffer auf Chromosom 20 (`STAU1`/`CSE1L`):** `rs6019519` (`r² = 1,000`, [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr20:48915069:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)) und `rs2075678` (`r² = 0,803`, starkes `CSE1L`-Spleißsignal, [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr20:49084802:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)) sowie `OLFM4` (`rs35306732`, [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:53193927-53195927&m=locus&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)) zeigen, wie eng Gen-Steuerung und Immunzellen verknüpft sind.
- **Kombinationseffekte (PrecisionLife-Studien 2022 & 2026):** Während einzelne Genvarianten das Risiko jeweils nur um ~8–11 % verschieben (kein Gentest!), identifizierten kombinatorische Genanalysen (PrecisionLife UK Biobank 2022 & DecodeME-Reanalyse 2026) auch das Entzündungs-Enzym **`PDE4B`** in einer großen Betroffenen-Untergruppe — ein wichtiger Wegweiser zu modernen PDE4B-Medikamenten.

### B. Zelluläre „Schalt-Enzyme“ (Ser/Thr-Kinom v3 & Tyrosinkinom v5)
In jeder Zelle regulieren Hunderte von Enzymen (**Kinasen**) Energie, Gefäße und Immunabwehr:
- **Aus v3 (Ser/Thr-Kinasen):** **`AMPK`** (Energieschutz — niemals blockieren!), **`GRK2 / GRK5`** (Gefäß-/POTS-Rezeptorbremsen) und **`CK1δ` (`CSNK1D`)** (innere Uhr, Zellreinigung & NRF2-Zellschutz).
- **Neu in v5 (Tyrosinkinom):** Die Immunkinasen **`TYK2`**, **`BTK`** und **`SYK`** bilden ein extrem dichtes Netzwerk mit ME/CFS-Kernproteinen (`p < 1e-16`) — und genau für `TYK2` und `BTK` gibt es inzwischen moderne, hochselektive Medikamente **ohne** das schwere „Boxed Warning“ älterer JAK-Hemmer!

### C. Virus-Doppelgänger: 3D-Struktur ja (HCMV), aber lineare Kurzkette NEIN (Ehrlicher v5-Negativbefund!)
- **3D-Form (v4 Foldseek):** Humanes Epstein-Barr-Virus (**EBV**) hat **keine** 3D-Doppelgänger zu den geprüften Gefäßrezeptoren; dagegen zeigen Cytomegalievirus (**HCMV `US28`**) und **KSHV** echte 3D-Ähnlichkeit zu den Gefäßrezeptoren **`AGTR1`** und **`EDNRA`**.
- **Neu in v5 — Kurze lineare Peptid-Abschnitte (Ehrlicher Negativbefund!):** Wir haben streng kontrolliert geprüft, ob äußere Rezeptor-Schleifen (`ECL1`/`ECL2`) von 9 ME/CFS-Rezeptoren kurze lineare Ähnlichkeiten zu 5 Viren (EBV, HCMV, HHV-6, Coxsackie B, SARS-CoV-2) zeigen. **Ergebnis: SAUBERER NEGATIVBEFUND!** Nach Korrektur für identische Kontroll-Proteine und Mehrfachtests blieb **kein einziges** Signal signifikant (`BH-FDR = 0,13–0,54`). Auch positiv geladene Poly-R/K-Abschnitte waren rein durch die Proteingröße verzerrt (`p = 0,14`). Ehrliche Negativbefunde verhindern, dass Forschungsgelder in Sackgassen versickern!

---

## 3. Warum nicht allen das Gleiche hilft: Die 7 biologischen Untergruppen (Endotypen)

Ein Hauptgrund, warum frühere ME/CFS-Studien oft scheiterten, ist einfach: **Biologisch verschiedene Betroffene wurden zusammengeworfen.** Mindestens **sieben überlappende Schwerpunkte** sind heute unterscheidbar:

| Untergruppe (Endotyp) | Typische Beschwerden & Forschungsbefunde | Was das für zukünftige Studien bedeutet |
| :--- | :--- | :--- |
| **1. Gefäß- & Kreislauf-Typ (POTS / Autoantikörper)** | Herzrasen im Stehen, Schwindel, schlechte Durchblutung, schwache Handkraft | Kreislauf-Therapien gezielt prüfen; neue selektive `GRK`-Baupläne. *(BC 007 scheiterte in unstratifizierter Phase-2-Studie.)* |
| **2. Muskel-Salz- & Energie-Typ (starke PEM)** | Schwere Zustandsverschlechterung nach kleiner Belastung (PEM), Muskelschmerz; **3T-Natrium-MRT** zeigt erhöhtes Natrium im Muskel | Neu im v5-Fokus: **Elamipretid** (Mitochondrien), **Seladelpar** (Fettstoffwechsel), **Empagliflozin** (`NHE1`). **Kein forciertes Ausdauertraining bei PEM!** |
| **3. Angeborenes Immunsystem, Typ-I-IFN & Oxidativer Stress** | Grippiges Gefühl bei PEM, „Brain Fog“, nach Infektion begonnen | **Dimethylfumarat** (v3 #1), neu in v5: **Nerandomilast** (`PDE4B`), **Deucravacitinib** (`TYK2`, mit CPK-Kontrolle!), **Anifrolumab** (`IFNAR1`), laufende NAC-Studie (`NCT04542161`). |
| **4. Immunzell-Schweregrad-Spaltung (leicht vs. schwer)** | Leicht/moderat: eher „erschöpfte“ Abwehrzellen (`CD28-CD57-`); schwer: **dauerhaft überaktivierte** Zellen (`CD69+/CD38+`) | Pauschale Immunsuppression wäre bei erschöpften Zellen riskant — Studien müssen nach Immunstatus trennen! |
| **5. Komplement-, Nervenwasser- & ZNS-Typ** | Starke Reizempfindlichkeit, Thromboinflammation/Komplement, gestörter Schlaf-Wach-Rhythmus | Neu in v5: **Avacopan** (`C5aR1`, ohne Meningokokken-Boxed-Warning); künftig **Fenebrutinib** (ZNS-gängig). *(Hinweis: EpiSwitch-Bluttest 2025 hatte 0 Krankheitskontrollen — kein geprüfter Arzt-Test!)* |
| **6. Mastzell- & Histamin-Typ (MCAS + POTS)** | Etwa **1 von 4 Betroffenen** (~25 %): Flush, Medikamenten-/Nahrungsmittel-Reaktionen, oft mit POTS | Neu in v5: **Remibrutinib** (`BTK`, CSU-zugelassen) & **Dupilumab** (`IL-4Rα`). **Vorsicht bei NAC, Quercetin und Rilzabrutinib (Famotidin-/Ivabradin-Konflikt)!** |
| **7. Schmerz- & Reizverarbeitungs-Typ** | Muskel-/Nervenschmerzen, Überschneidung mit Fibromyalgie & Long COVID (Schmerz-Gen `CA10`) | Niedrig dosiertes Naltrexon (LDN) braucht Phase-3-Studien. **Vorsicht vor zu viel Vitamin B6 (Nervenschaden)!** |

---

## 4. Neu in v5.0: Übersehene, bereits zugelassene Medikamente (0 ME/CFS-Studien!) & ehrlicher Realitätscheck

Unsere Analyse aller **289 ME/CFS-Interventionsstudien** (nur **8,7 %** veröffentlichten Ergebnisse; bei **38 Supplement-Studien** exakt **0 von 38 = 0,0 %**!) zeigte eine riesige Lücke. In **Version 5.0** haben wir gezielt nach **modernen, bereits FDA-zugelassenen Medikamenten gesucht, die bisher in 0 ME/CFS- und 0 Long-COVID-Studien getestet wurden** — und gleichzeitig jedes Risiko ehrlich offengelegt:

| Vielversprechender 0-Studien-Kandidat (für künftige klinische Studien!) | Wofür bereits zugelassen & Wirkprinzip | Sicherheits- & Wechselwirkungs-Check (OpenFDA Live-Audit) |
| :--- | :--- | :--- |
| **1. Nerandomilast (`JASCAYD`)** *(v5 #1 Neu-Entdeckung)* | **FDA-zugelassen Okt./Dez. 2025** (Lungenfibrose); gezielter **`PDE4B`-Hemmer** (verknüpft mit PrecisionLife-ME/CFS-Genetik 2022/2026) | **Herausragendes Sicherheitsprofil:** Kein Boxed Warning, **NULL FDA-Abschnitt-5-Warnhinweise**, verträgt sich mit Ivabradin (DDI `4,5/5`) — vermeidet die Übelkeit/Psyche-Warnungen älterer PDE4-Hemmer (`Roflumilast`, `Apremilast`). |
| **2. Dimethylfumarat** *(v3/v4 #1 Klassiker)* | Seit Jahren zugelassen (Multiple Sklerose); aktiviert den körpereigenen Zellschutz **NRF2** | Kein Boxed Warning, **keine** CYP-Wechselwirkungen mit Ivabradin, Betablockern oder LDN; regelmäßige Blutbildkontrolle (Lymphozyten) erforderlich. |
| **3. Elamipretid (`FORZINITY`)** | **FDA-zugelassen 2025** (Barth-Syndrom); stabilisiert das Mitochondrien-Fett **Cardiolipin** direkt in der Atmungskette | Kein Boxed Warning, bei Erwachsenen frei von Abschn.-5- & DDI-Warnungen (DDI `4,5/5`). Hürden: tägliche s.c.-Injektion & hohe Orphan-Drug-Kosten. |
| **4. Deucravacitinib (`SOTYKTU`)** | **FDA-zugelassen 2022** (Psoriasis); hochselektiver allosterischer **`TYK2`-Hemmer** (dämpft Typ-I-Interferon) | Kein JAK-Boxed-Warning, Ivabradin-kompatibel (DDI `4,0/5`). **WICHTIG:** FDA-Abschnitt **5.5 warnt vor Muskelschäden/erhöhter CPK** — in künftigen ME/CFS-Studien sind zwingende CPK-Blutkontrollen nötig! |
| **5. Remibrutinib (`RHAPSIDO`)** | **FDA-zugelassen 2025** (Chronische Urtikaria); hochselektiver **`BTK`-Hemmer** (B-Zellen + Mastzellen) | Kein Boxed Warning (9 % leichte Schleimhautblutungen), deutlich sauberer als `Rilzabrutinib` (das mit Ivabradin, PPIs und Famotidin kollidiert!). |
| **6. Weitere geprüfte 0-Studien-Optionen** | **Seladelpar** (PPAR-δ, Muskel-Fettstoffwechsel), **Anifrolumab** (Anti-IFNAR1), **Dupilumab** (MCAS/Th2), **Empagliflozin** (`NHE1`, Vorsicht bei POTS-Kreislauf!), **Avacopan** (`C5aR1`, ohne Meningokokken-Boxed-Warning) | Alle mit `0 ME/CFS & 0 Long COVID`-Studien! Zukünftige Pipeline-Beobachtung: **Fenebrutinib** (ZNS-BTK, FDA-Entscheidung Sept. 2026) & **VENT-03** (`cGAS`-Hemmer, Phase 2a). |

- **Ehrliche Rückschläge & Ausschlüsse (was leider NICHT funktionierte oder zu riskant ist):**
  - **Tolebrutinib:** Im Dezember 2025 von der FDA wegen schwerer/tödlicher Leberschäden (DILI) abgelehnt — **strikt ausgeschlossen!**
  - **Efgartigimod (`VYVGART`):** Verfehlte in einer kontrollierten Studie bei Post-COVID-POTS (`NCT05633407`) das Hauptziel.
  - **BC 007** (`NCT05911009`), **Rintatolimod** (`NCT05592418`), **B-Komplex** (PreVitaCOV `p = 0,85`) und **Pentoxifyllin/Ibudilast** (RECLAIM): alle verfehlten ihre Hauptziele.
  - **Daratumumab (offene Pilotstudie, 10 Patienten, 2025):** 6 von 10 besserten sich deutlich — ein spannendes Signal für Endotyp 3, aber noch **kein** Beweis ohne Placebo-Kontrollgruppe (Erinnerung an Rituximab!).
  - **MRGPRX2-Blocker (`EP262`):** Phase-2-Studie (`NCT06077773`) vorzeitig abgebrochen — daher nicht überbewerten!

---

## 5. Nahrungsergänzungsmittel im Härtetest: 16 Präparate & 3 kritische Sicherheitswarnungen

> [!WARNING]
> **Drei besonders wichtige Sicherheitswarnungen (bitte unbedingt mit Arzt/Apotheke prüfen!):**
> 1. **QUERCETIN + IVABRADIN (oder Betablocker) — HOHE GEFAHR:** Quercetin blockiert `CYP3A4` und `P-gp` und kann den **Ivabradin**-Spiegel gefährlich in die Höhe treiben (starker Pulsabfall, Herzrhythmusstörungen) — bei **0** ME/CFS-Studien!
> 2. **HOCHDOSIERTES VITAMIN B6 IN B-KOMPLEXEN — NERVENSCHADEN:** Die deutsche Phase-3-Studie PreVitaCOV (2026, `n=310`) zeigte: Orales B1+B6+B12 wirkt nicht besser als Placebo (`p = 0,85`). Viele frei verkäufliche Präparate enthalten 25–100 mg B6/Tag (EU-Limit: **12 mg/Tag**) und können schmerzhafte **Polyneuropathien** auslösen! Bei B12-Mangel lieber reines B12 ersetzen.
> 3. **NAC (N-Acetylcystein) BEI MCAS / HISTAMININTOLERANZ:** Obwohl NAC in einer seriösen ME/CFS-Phase-2-Studie (`NCT04542161`, `n=95`) geprüft wird, kann es bei ~25 % Betroffenen mit MCAS Histaminschübe auslösen.

| Einordnung | Präparate (alle 16 geprüft) | Ehrliche Zusammenfassung der Datenlage & Hinweise |
| :--- | :--- | :--- |
| **Erste ermutigende Studiendaten, wenig Wechselwirkungen** | **Oxalacetat**, **Kreatin-Monohydrat** | **Oxalacetat:** Signifikante Fatigue-Senkung (`n=82`), aber sehr teuer & bisher nur herstellerfinanziert. **Kreatin** (3–6 g/Tag): Günstig, DDI-sauber, erhöhte Gehirn-Kreatin im 3T-MRT (Post-COVID-Studie jedoch mit Training gekoppelt; hebt harmlos Labor-Kreatinin). |
| **Gezielter Mangelausgleich sinnvoll** | **Vitamin D3**, **Vitamin B12 (einzeln)** | Bei Bettlägerigkeit häufiger Mangel — nach Blutwert auffüllen sinnvoll, aber kein alleiniges ME/CFS-Heilmittel (D3-Studie 2026 war unverblindet mit Sport gekoppelt). |
| **Schwächer belegt als beworben** | **CoQ10 + NADH**, **Acetyl-L-Carnitin**, **PEA + Luteolin**, **NAC** | **CoQ10+NADH:** Doppelpublikation derselben 73 Patienten; **CoQ10 schwächt Marcumar/Warfarin!** **Carnitin:** kein Placebo-Arm, Schilddrüsen-Wechselwirkung. **PEA+Luteolin:** primär Riechstörung. **NAC:** Ergebnisse `NCT04542161` abwarten (MCAS-Warnung). |
| **In guten Studien NICHT besser als Placebo** | **B-Komplex (B1+B6+B12)**, **Thiamin (Vitamin B1 / TTFD)**, **Nicotinamid-Ribosid (NR)**, **Melatonin** *(Fatigue)* | **B-Komplex & Thiamin (B1):** PreVitaCOV Phase 3 NULL (`p = 0,85`; 0 ME/CFS-RCTs für TTFD). **NR (2.000 mg/Tag):** 3× NAD+ im Blut, aber **0 Vorteil** bei Fatigue/Brain Fog (`p = 0,59`, hohe Abbruchrate). **Melatonin:** hilft nicht gegen ME/CFS-Fatigue. |
| **Ungeprüft / reine Labor-Ideen** | **Sulforaphan**, **TUDCA**, **Alpha-Liponsäure**, **D-Ribose**, **Quercetin** | **Sulforaphan** (NRF2) & **TUDCA** (ER-Stress/`WASF3`, 2024 in ALS-Phase-3 gescheitert): **0 ME/CFS-Studien**. **D-Ribose:** seit 2006 keine Placebo-Studie (Unterzuckerung!). **Quercetin:** hohes Ivabradin-Risiko! |

![Abbildung 8 — Übersicht der 16 geprüften Nahrungsergänzungsmittel: Studienbelege vs. Wechselwirkungsrisiko](../../figures/Fig8_Supplements_Evidence_vs_Risk_Matrix.png)

---

## 6. Neu in v5.0: Interaktive Web-App & offene Forschung für alle

Alle Tabellen, interaktiven Wechselwirkungsfilter (inkl. **Ivabradin-**, **MCAS-** und **POTS-Filter**), 3D-Struktur-Baupläne (`cofolding/`) und PDFs stehen kostenlos und offen zur Verfügung — dauerhaft erreichbar unter [github.com/marcelMaier/mecfs-alphafold-kinome](https://github.com/marcelMaier/mecfs-alphafold-kinome) sowie unter dem erweiterten Projektnamen **`mecfs-open-discovery`**.

*Lizenz: CC BY-NC 4.0 + AlphaGenome-Nutzungsbedingungen (ausschließlich nicht-kommerzielle Forschung & Bildung; kein ML-Training auf AlphaGenome-Daten; keine medizinische Beratung). Quellen: DecodeME (2025), PrecisionLife (2022/2026), AlphaGenome 1/2/Atlas (Google DeepMind, 2026), GENCODE v46 (© 2024 EMBL-EBI), AlphaFold Kinome/DB, RCSB PDB, OpenFDA, ClinicalTrials.gov, PubMed & PubChem.*
