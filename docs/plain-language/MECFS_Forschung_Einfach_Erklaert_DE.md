# ME/CFS-Forschung einfach erklärt — Was neue Gen-, Struktur- und Medikamentenanalysen zeigen (und was nicht)

**Stand:** Dezember 2026 (Open-Science-Projekt `mecfs-alphafold-kinome`, Version 4.0)  
**Für wen ist dieser Leitfaden gedacht?** Für Menschen mit ME/CFS oder Post-COVID, für Angehörige, Freundinnen und Freunde sowie für Ärztinnen und Ärzte, die einen ehrlichen, verständlichen Überblick ohne Fachchinesisch suchen.

> [!IMPORTANT]
> **Bitte zuerst lesen — Keine medizinische Beratung:**  
> Dieser Text stammt aus einem privaten, rein nicht-kommerziellen Forschungsprojekt. Es geht um **Grundlagenforschung am Computer und die Auswertung veröffentlichter Studien** — **nicht** um ärztliche Beratung, Diagnosen oder Therapieempfehlungen. Kein hier genannter Wirkstoff ist bisher für ME/CFS zugelassen. Bitte starten, stoppen oder kombinieren Sie **niemals** Medikamente oder Nahrungsergänzungsmittel auf eigene Faust, ohne vorher mit Ihrer behandelnden Ärztin oder Ihrem Arzt zu sprechen.

---

## 1. Warum dieses Forschungsprojekt existiert — und die wichtigste Botschaft vorweg

Viele Menschen mit ME/CFS erleben über Jahre hinweg Zweifel, Fehldiagnosen und den schmerzhaften Satz, „alle Standard-Blutwerte seien doch normal“. Gleichzeitig fehlt es weltweit an großen, gut finanzierten Medikamentenstudien — und Betroffene geben oft viel Geld für Nahrungsergänzungsmittel aus, über deren tatsächliche Wirkung oder Risiken kaum jemand ehrlich aufklärt.

Dieses freie, offene Forschungsprojekt verfolgt ein einfaches Ziel: **mit den modernsten biologischen Analysewerkzeugen unserer Zeit (AlphaFold Kinome, AlphaGenome, Foldseek, weltweite Studiendatenbanken und Arzneimittel-Sicherheitsdaten) sachlich, ehrlich und nachprüfbar herauszufinden:**

1. **Welche biologischen Schalter bei ME/CFS wirklich verändert sind** (und welche populären Theorien einer strengen Kontrolle *nicht* standhalten).
2. **Warum ME/CFS nicht „eine einzige Krankheit“ ist**, sondern aus mehreren biologischen Untergruppen besteht.
3. **Welche bereits zugelassenen Medikamente und neuen Wirkstoff-Baupläne** als Nächstes in seriösen Studien getestet werden sollten — besonders unter Berücksichtigung von Wechselwirkungen mit typischen ME/CFS- und POTS-Medikamenten.
4. **Welche Nahrungsergänzungsmittel** echte Studiendaten haben, welche nachweislich wirkungslos waren — und **welche gefährliche Wechselwirkungen** auslösen können.

> [!TIP]
> **Die wichtigste Botschaft für Betroffene und Angehörige:**  
> Moderne Genetik, Muskel-MRT-Messungen, Immunzell-Profile und Strukturbiologie zeigen übereinstimmend: **ME/CFS ist eine messbare, körperlich-biologische Multisystem-Erkrankung.** Wenn Standard-Blutwerte unauffällig sind, liegt das nicht daran, dass „nichts da ist“ — sondern daran, dass Routine-Labore weder Zell-Schalter noch Muskel-Natrium oder feine Immun-Untergruppen messen.

---

## 2. Was wir über die biologischen Ursachen herausgefunden haben (einfach erklärt)

Stellen Sie sich den menschlichen Körper wie ein großes Strom- und Kommunikationsnetz vor. Unsere Analysen der Versionen 3 und 4 haben fünf verschiedene Blickwinkel auf dieses Netz zusammengeführt:

### A. Genetik & verborgene „Dimmer-Schalter“ in der DNA (DecodeME × AlphaGenome)
Die britische **DecodeME-Studie** (die größte Genstudie zu ME/CFS mit über 15.500 Betroffenen) fand acht Regionen im Erbgut, die das Risiko für ME/CFS leicht erhöhen. Die entscheidende Frage lautete bisher: *Was genau machen diese winzigen DNA-Veränderungen in der Zelle?*

Mithilfe von **AlphaGenome** (einem modernen KI-Modell für Genregulation; alle zehn Varianten sind interaktiv im [AlphaGenome Atlas](https://deepmind.google.com/science/alphagenome/atlas) einsehbar) haben wir alle zehn Leitvarianten untersucht — und die Ergebnisse zeigen erstmals konkrete zelluläre Mechanismen:
- **Ein versteckter Lungen- und Herz-Schalter (`CCPG1`, Variante `rs7165327`, [im AlphaGenome Atlas ansehen](https://deepmind.google.com/science/alphagenome/atlas?q=chr15:54866724:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)):** Diese kleine DNA-Änderung öffnet die DNA-Verpackung in Lungen- und Herzmuskelzellen etwa doppelt so stark wie normal — genau an einem Gen, das bei Infektionen hilft, geschädigte Zellstrukturen aufzuräumen.
- **Ein Immun- und Spleiß-Schalter (`TAOK3/SUDS3`, Variante `rs58282262`, [Locus](https://deepmind.google.com/science/alphagenome/atlas?q=chr12:118201773-118203773&m=locus&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS) · [RNA- & Spleiß-Vergleich im Atlas](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr12:118202773:CTTTTTTTTTTTTT%3EC&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr12:118202773:CTTTTTTTTTTTTT%3EC:SPLICE_JUNCTIONS:junction_EFO:0002067%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:118201463:118212913,chr12:118202773:CTTTTTTTTTTTTT%3EC:RNA_SEQ:EFO:0002067%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000240342.3:0:0,chr12:118202773:CTTTTTTTTTTTTT%3EC:RNA_SEQ:EFO:0002067%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:0:0&i=chr12:118149800-118372907)):** Hier fehlen 13 winzige Bausteine in der DNA. Das verändert über 1.000 Regulationssignale in Immunzellen (Milz und bestimmte weiße Blutkörperchen, sogenannte CD14+-Monozyten) und beeinflusst, wie das Gen `TAOK3` zusammengesetzt („gespleißt“) wird.
- **Ein Infektions-Schalter in Fresszellen (`OLFM4`, Variante `rs35306732`, [im AlphaGenome Atlas ansehen](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:53193927-53195927&m=locus&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS)):** Besonders bei ME/CFS nach einer Infektion verstärkt diese Variante einen bestimmten Steuerschalter (`MAX`) in Abwehrzellen des Blutes.

**Wichtig zum Einordnen:** Diese Genvarianten sind **kein Schicksal und kein Gentest**. Jede einzelne erhöht das Risiko nur um etwa 8–11 %. Sie helfen der Forschung aber enorm, weil sie wie Wegweiser auf genau jene Zellen zeigen (Immunzellen, Gefäße, Muskel, Lunge/Herz), in denen etwas aus dem Takt gerät.

### B. Zelluläre „Schalt-Enzyme“ (Kinasen — aus unserer Studie v3)
In jeder Zelle gibt es Hunderte winziger Enzyme, sogenannte **Kinasen**. Sie funktionieren wie Lichtschalter, die andere Eiweiße an- oder ausschalten. Unser streng kontrollierter Vergleich (gegen exakt passende Kontrollproteine) zeigte ehrlicherweise, dass **kein einzelnes Enzym allein** die ganze Krankheit erklärt — aber **drei Enzym-Familien** stechen konsistent heraus:
1. **`AMPK` (`CAMKL`-Familie):** Der „Energiespar- und Schutzschalter“ der Zelle. **Wichtig:** Diesen Schalter sollte man bei ME/CFS *nicht* blockieren, sondern schützen!
2. **`GRK2 / GRK5`:** Die „Brems-Schalter“ für Stress- und Gefäßrezeptoren (Adrenalin-, Angiotensin- und Endothelin-Rezeptoren). Wenn sie überreagieren, stumpfen Gefäß- und Kreislaufrezeptoren ab — was zu Kreislaufproblemen (POTS) und schlechter Durchblutung passen kann.
3. **`CK1δ` (`CSNK1D`):** Ein Taktgeber für innere Uhr (Schlaf-Wach-Rhythmus), zelluläre Müllabfuhr (Autophagie) und den wichtigen Zellschutz-Schalter **NRF2**.

### C. Virus-Doppelgänger in 3D (Foldseek) — ein wichtiger Unterschied zwischen EBV und HCMV
Oft wird vermutet, dass Viren menschlichen Gefäßrezeptoren so ähnlich sehen, dass das Immunsystem nach einer Infektion versehentlich die eigenen Rezeptoren angreift („molekulare Mimikry“). Unsere 3D-Strukturprüfung mit strengen Negativkontrollen ergab ein überraschend klares, differenziertes Bild:
- **Epstein-Barr-Virus (EBV):** In der 3D-Struktur hat humanes EBV **keine einzige** echte Ähnlichkeit zu den getesteten Gefäßrezeptoren (frühere Treffer stammten fälschlich von einem Maus-Virus!). Stattdessen zeigen aktuelle Laborstudien (2025), dass EBV über *kurze, gerade Eiweiß-Abschnitte* (Poly-Arginin-Ketten) Autoantikörper auslösen kann.
- **Cytomegalievirus (HCMV) & KSHV:** Hier fanden wir dagegen eine **echte, extrem starke 3D-Ähnlichkeit** zu den gefäßverengenden Rezeptoren **`AGTR1`** und **`EDNRA`** — weit stärker als bei unserer neutralen GPCR-Kontrolle. Für den Beta-2-Rezeptor (`ADRB2`) und den Muskel-Stressfaktor `WASF3` fand sich hingegen **kein** 3D-Virus-Doppelgänger.

---

## 3. Warum nicht allen das Gleiche hilft: Die 7 biologischen Untergruppen (Endotypen)

Ein Hauptgrund, warum viele bisherige ME/CFS- und Long-COVID-Studien gescheitert sind, ist simpel: **Alle Betroffenen wurden in denselben Topf geworfen.** Aktuelle Humanstudien zeigen jedoch mindestens **sieben biologische Schwerpunkte**, die sich überschneiden können:

| Untergruppe (Endotyp) | Typische Beschwerden & messbare Forschungsbefunde | Was das für die Forschung bedeutet |
| :--- | :--- | :--- |
| **1. Gefäß- & Kreislauf-Typ (POTS / Autoantikörper)** | Herzrasen im Stehen, Schwindel, schlechte Durchblutung, schwache Handkraft; Autoantikörper gegen Gefäßrezeptoren | Kreislauf-Therapien gezielt prüfen; neue selektive `GRK`-Forschungsansätze. *(Hinweis: BC 007 scheiterte in unstratifizierter Phase-2-Studie.)* |
| **2. Muskel-Salz- & Energie-Typ (starke PEM)** | Schwere Zustandsverschlechterung nach kleiner Belastung (PEM), Muskelschmerz; **3T-Natrium-MRT** zeigt erhöhtes Natrium im Muskel nach kurzer Belastung | Muskel-Stoffwechsel & Zellstress (`WASF3`) im Fokus; **kein forciertes Ausdauertraining bei PEM!** |
| **3. Angeborenes Immunsystem & Oxidativer Stress** | Grippiges Gefühl bei PEM, „Brain Fog“, nach Infektion begonnen; verändertes Bluteiweiß **Haptoglobin (Hp2-1)** nach Belastung | **Unser #1-Forschungskandidat für Studien: Dimethylfumarat (NRF2-Schutzweg)**; laufende NAC-Studie (`NCT04542161`). |
| **4. Immunzell-Schweregrad-Spaltung (leicht vs. schwer)** | Blutuntersuchungen zeigen: Leicht/moderat Betroffene haben eher „erschöpfte“ Abwehrzellen (`CD28-CD57-`); schwer Betroffene dagegen **dauerhaft überaktivierte** Zellen (`CD69+/CD38+`) | Eine pauschale Immun-Unterdrückung wäre bei erschöpften Zellen riskant — Studien müssen nach Schweregrad trennen! |
| **5. Nervenwasser- & Schlaf-/ZNS-Typ** | Starke Reizempfindlichkeit, Konzentrationsstörungen, gestörter Schlaf-Wach-Rhythmus; 2 verschiedene Entzündungsmuster im Nervenwasser | **Wichtig zum EpiSwitch-Bluttest (2025):** Die Studie war klein (47 Patienten vs. 61 Gesunde) und hatte **keine Vergleichsgruppe mit anderen Krankheiten** — es ist noch kein geprüfter Arzt-Test! |
| **6. Mastzell- & Histamin-Typ (MCAS + POTS)** | Etwa **1 von 4 Betroffenen** (bis ~25 %) zeigt Mastzell-Überaktivität: Hitze-Flush, Hautreaktionen, Unverträglichkeit vieler Medikamente/Lebensmittel, oft zusammen mit POTS | Mastzell-gerichtete ärztliche Behandlung hilft dieser Untergruppe deutlich öfter. **Vorsicht bei NAC und Quercetin!** |
| **7. Schmerz- & Reizverarbeitungs-Typ** | Ausgeprägte Muskel-/Nervenschmerzen, Überschneidung mit Fibromyalgie & Long COVID (große Umfrage mit 3.925 Betroffenen; Schmerz-Gen `CA10`) | Niedrig dosiertes Naltrexon (LDN) braucht endlich große Phase-3-Studien. **Vorsicht vor zu viel Vitamin B6 (Nervenschaden)!** |

---

## 4. Ehrlicher Realitätscheck zu Medikamentenstudien

Wir haben alle **289 interventionellen Studien** im weltweiten US-Studienregister (ClinicalTrials.gov) zu ME/CFS ausgewertet — das Ergebnis ist ernüchternd, aber wichtig zu wissen:
- **Zu wenig echte Arzneimittelstudien:** Über **zwei Drittel (194 von 289)** testen gar keine neuen Medikamente, sondern Verhalten, Geräte oder Nahrungsergänzungsmittel.
- **Massives Transparenzproblem:** Nur **25 von 289 Studien (8,7 %)** haben jemals Ergebnisse im Register veröffentlicht. Bei den **38 Studien zu Nahrungsergänzungsmitteln** liegt die Quote bei exakt **0 von 38 (0,0 %)**!
- **Was in aktuellen Long-COVID-Studien leider NICHT funktioniert hat:**
  - **BC 007** (`NCT05911009`) und **Rintatolimod / Ampligen** (`NCT05592418`): beide abgeschlossen, **beide haben ihr Hauptziel verfehlt**.
  - **Vitamin B1 + B6 + B12 (deutsche PreVitaCOV-Phase-3-Studie, 2026, 310 Teilnehmende):** **Kein Unterschied zu Placebo (`p = 0,85`)**.
  - **Pentoxifyllin & Ibudilast (RECLAIM-Studie, 460 Teilnehmende):** Vorläufig negativ.
- **Wo derzeit die seriöseste Hoffnung für zukünftige Studien liegt:**
  - **Dimethylfumarat / Diroximelfumarat** (bereits für Multiple Sklerose zugelassen; aktiviert den körpereigenen Zellschutz NRF2 und hat **keine problematischen Wechselwirkungen** mit Ivabradin, Betablockern oder LDN — idealer Kandidat für unabhängige klinische Studien bei ME/CFS!).
  - **Laufende ME/CFS-Studie zu N-Acetylcystein (NAC)** (`NCT04542161`, 95 Teilnehmende, Ergebnisse werden erwartet).
  - **Neue Wirkstoff-Baupläne für die Zukunft (Strang D):** Mithilfe von 9 dreidimensionalen Kristallstrukturen haben wir saubere, chemisch überprüfte Startmoleküle für selektive `CK1δ`-, `TBK1`- und `GRK5`/`GRK2`-Hemmer identifiziert — als Grundlage für echte Medikamente ohne die gefährlichen Wechselwirkungen älterer Stoffe wie Paroxetin.

---

## 5. Nahrungsergänzungsmittel im Härtetest: Was hilft, was kostet nur Geld — und was gefährlich sein kann

Viele Betroffene probieren aus verständlicher Verzweiflung Dutzende Präparate aus. Unsere Prüfung von **16 häufig genutzten Substanzen** soll helfen, **Geld zu sparen und ernsthafte Schäden zu vermeiden**.

> [!WARNING]
> **Drei besonders wichtige Sicherheitswarnungen (bitte unbedingt mit Arzt/Apotheke prüfen!):**
> 1. **QUERCETIN + IVABRADIN (oder Betablocker) — HOHE GEFAHR:** Quercetin hemmt wichtige Abbau-Enzyme in Leber und Darm (`CYP3A4` und `P-gp`). Wenn Sie wegen POTS **Ivabradin** einnehmen, kann Quercetin den Ivabradin-Spiegel gefährlich in die Höhe treiben (starker Pulsabfall, Herzrhythmusstörungen!). Gleichzeitig gibt es **keine einzige** belegte ME/CFS-Studie für Quercetin.
> 2. **HOCHDOSIERTES VITAMIN B6 IN B-KOMPLEXEN — NERVENSCHADEN:** Hochwertige deutsche Phase-3-Daten (PreVitaCOV 2026) zeigen, dass orale B-Komplexe nicht besser als Placebo wirken. Gleichzeitig enthalten viele frei verkäufliche Präparate 25–100 mg Vitamin B6 pro Tag — weit über dem sicheren europäischen Tageslimit von **12 mg**! Dauerhaft zu viel B6 kann schmerzhafte **Nervenschäden (Polyneuropathie)** verursachen. Bei nachgewiesenem B12-Mangel lieber gezielt reines B12 nach Blutwert ersetzen.
> 3. **NAC (N-Acetylcystein) BEI MCAS / HISTAMININTOLERANZ:** Obwohl NAC gerade seriös in einer ME/CFS-Studie untersucht wird, kann es bei den rund 25 % Betroffenen mit Mastzellaktivierung (MCAS) Histamin freisetzen und Schübe (Flush, Kopfschmerzen, Atemnot) auslösen.

### Kurz-Übersicht über alle 16 geprüften Nahrungsergänzungsmittel

| Einordnung | Präparate | Ehrliche Zusammenfassung der Datenlage & Hinweise |
| :--- | :--- | :--- |
| **Erste ermutigende Studiendaten, wenig Wechselwirkungen** *(brauchen noch unabhängige Bestätigung)* | **Oxalacetat**, **Kreatin-Monohydrat** | **Oxalacetat** zeigte in einer kontrollierten Studie (82 Patienten) spürbar weniger Fatigue, ist aber sehr teuer und bisher nur vom Hersteller getestet. **Kreatin** (3–6 g/Tag) verbesserte Muskelkraft/Fatigue in einer Post-COVID-Studie (allerdings gekoppelt an Training!) und erhöhte Kreatin im Gehirn (3T-MRT); günstig & kaum Wechselwirkungen *(Achtung: lässt Laborwert „Kreatinin“ harmlos ansteigen — kein Nierenschaden)*. |
| **Gezielter Mangelausgleich sinnvoll — aber kein Heilmittel** | **Vitamin D3**, **Vitamin B12 (einzeln)** | Bei Bettlägerigkeit ist ein Vitamin-D-Mangel (<30 ng/mL) sehr häufig — gezieltes Auffüllen nach Bluttest ist sinnvoll. Die 2026er Vitamin-D-Studie kombinierte Vitamin D jedoch unverblindet mit Sonnenlicht und **Sport**, beweist also keine alleinige ME/CFS-Heilung. B12 nur bei nachgewiesenem Mangel (Holo-TC/MMA) ergänzen — ohne unnötiges Hochdosis-B6! |
| **Wissenschaftlich schwächer als oft beworben** | **CoQ10 + NADH**, **Acetyl-L-Carnitin**, **PEA + Luteolin**, **NAC** | Bei **CoQ10+NADH** stammen zwei bekannte Studien aus **derselben** kleinen Gruppe (73 Patienten), und die größere Studie (207 Patienten) berichtete primär Vorher-Nachher-Werte statt sauberer Placebodifferenz; **CoQ10 schwächt Blutverdünner (Marcumar/Warfarin)!** **Carnitin** hatte keinen Placebo-Arm und kann Schilddrüsenhormone beeinflussen. **PEA+Luteolin** wurde bisher nur bei Long-COVID-Riechstörungen getestet. **NAC** läuft derzeit in Phase 2 (`NCT04542161`), aber Vorsicht bei MCAS! |
| **In guten Studien NACHWEISLICH NICHT besser als Placebo** | **B-Komplex (B1+B6+B12)**, **Thiamin (Vitamin B1 / TTFD)**, **Nicotinamid-Ribosid (NR)**, **Melatonin** *(gegen Fatigue)* | **B-Komplex & Thiamin (B1):** PreVitaCOV Phase 3 (`p = 0,85`, 100 mg B1 + B6 + B12 komplett wirkungslos; für hochdosiertes TTFD gibt es 0 ME/CFS-RCTs). **NR (2.000 mg/Tag):** Hob zwar NAD+ im Blut auf das Dreifache an, brachte aber in einer sauberen US-Studie (2025) **keinerlei Vorteil** bei Brain Fog, Fatigue oder Schlaf — bei hoher Abbruchrate. **Melatonin** lindert keine ME/CFS-Fatigue (höchstens sehr niedrig dosiert ärztlich als Einschlaf-Taktgeber). |
| **Ungeprüft / reine Labor-Ideen** | **Sulforaphan**, **TUDCA**, **Alpha-Liponsäure**, **D-Ribose**, **Quercetin** | **Sulforaphan** (Brokkoli-Wirkstoff) spricht denselben NRF2-Schutzschalter an wie Dimethylfumarat, und **TUDCA** zielt auf Zellstress (`WASF3`) — für beide gibt es **0 ME/CFS-Studien** (und eine TUDCA+4-PBA-Kombination scheiterte 2024 in einer großen ALS-Studie). **D-Ribose** hat seit 2006 keine einzige Placebo-Studie (Achtung: Unterzuckerung!). **Quercetin:** hohes Ivabradin-Risiko! |

![Abbildung 8 — Übersicht der 16 geprüften Nahrungsergänzungsmittel: Studienbelege vs. Wechselwirkungsrisiko](../../figures/Fig8_Supplements_Evidence_vs_Risk_Matrix.png)

---

## 6. Wie es weitergeht — Gemeinsam für echte, sichere Fortschritte

Wenn Sie selbst betroffen sind oder jemanden mit ME/CFS begleiten: **Sie bilden sich nichts ein, und die Forschung bewegt sich endlich in Richtung präziser, überprüfbarer Biologie.** Alle Daten, Tabellen, Grafiken und Rechenprogramme dieses Projekts stehen der weltweiten Forschung kostenlos und offen zur Verfügung ([github.com/marcelMaier/mecfs-alphafold-kinome](https://github.com/marcelMaier/mecfs-alphafold-kinome)), damit Universitätskliniken und Labore sofort auf den saubersten Signalen aufbauen können — ohne kommerzielle Interessen, mit größtmöglicher wissenschaftlicher Ehrlichkeit.

*Lizenz: CC BY-NC 4.0 + AlphaGenome-Nutzungsbedingungen (ausschließlich nicht-kommerzielle Forschung & Bildung; kein ML-Training auf AlphaGenome-Daten; keine medizinische Beratung). Quellen: DecodeME (2025), AlphaGenome 1/2/Atlas (Google DeepMind, 2026), GENCODE v46 (© 2024 EMBL-EBI), AlphaFold Kinome/DB, ClinicalTrials.gov, PubMed & PubChem.*
