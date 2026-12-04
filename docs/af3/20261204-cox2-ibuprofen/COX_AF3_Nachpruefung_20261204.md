# COX-LAB: Prüfung des AlphaFold-Server-Laufs vom 4.12.2026

## Ergebnis und Auswahl

Der zurückgegebene Lauf ist für eine **optionale, gekennzeichnete geometrische Fallstudie** verwendbar. Alle fünf Modelle behalten die S-Konfiguration von Ibuprofen. Angezeigt wird **Modell 0**, also die erste ausgelieferte Modelldatei. Diese Auswahl ist unabhängig von der Nähe zur bekannten experimentellen Struktur. Alle fünf ausgegebenen `ranking_score`-Werte sind auf 0,96 gerundet, und alle fünf mmCIF-Dateien tragen denselben generischen Namen „Top ranked model“. Eine ungerundete interne Rangfolge lässt sich aus diesen Angaben nicht unabhängig rekonstruieren.

Die Eingabe enthält exakt dieselbe 551-AS-COX-2-Kette der Maus wie der Boltz-Lauf, einmal IBP und einmal HEM. Der Serverauftrag hat Dialekt `alphafoldserver`, Version 3, und Seed `1588235009`. Damit ist die frühere Einschränkung auf eine kleine Ligandenauswahlliste für diese tatsächlich ausgeführte Serverversion widerlegt.

## Gemeinsamer räumlicher Vergleich

Wie bei den Boltz-Läufen werden die vorab festgelegten 549 Cα-Atome des Proteins an 4PH9-A angepasst. Die beiden Expressionsreste bleiben aus der Anpassung ausgeschlossen. Genau dieselbe eigentliche Drehung und Verschiebung wird auf **alle** 4531 ausgegebenen Atome angewendet. Das zusätzliche Proteinatom gegenüber Boltz ist das terminale OXT. Es wird beibehalten. Es gibt keine Spiegelung, Skalierung, Ligandenanpassung oder nachträgliche Geometrieoptimierung.

### Warum zwei RMSD-Werte?

Die AF3-Eingabe und der ausgegebene chemische Wörterbucheintrag beschreiben **neutrales S-Ibuprofen, –COOH**. Boltz wurde dagegen **S-Ibuprofen-Carboxylat, –COO⁻** vorgegeben. Im Röntgenmodell sind die Wasserstoffatome und damit die Protonierung der Carboxylgruppe nicht unmittelbar bestimmt.

Für den gemeinsamen Vergleich der räumlichen Lage schwerer Atome werden ausschließlich **temporäre Graphkopien** beider Strukturen zu Carboxylat normalisiert. So können die beiden Sauerstoffpositionen unter Beibehaltung der S-Konfiguration äquivalent zugeordnet werden. Diese Zuordnung ergibt für Modell 0 **0,291 Å**. Sie ist eine bewusst vereinheitlichte Geometriekennzahl; die ursprüngliche AF3-Moleküldefinition bleibt neutral, und keine Koordinate wird verändert.

Bei strikter Beibehaltung des neutralen COOH-Graphen sind Carbonyl- und Hydroxylsauerstoff verschieden. Dann ergibt sich für Modell 0 **0,850 Å**. Beide Werte werden veröffentlicht, damit die günstigere Geometriekennzahl nicht als Beleg für vollständig identische chemische Eingaben missverstanden wird.

Die Sauerstoffzuordnung wird für den gesamten Liganden einmal festgelegt. Bei Modell 0 entspricht Referenz-O2 dem AF3-Atom O1. Dieselbe Zuordnung wird für beide Kontaktabstände verwendet; es wird nicht für jeden Kontakt der kürzeste Abstand herausgesucht.

## Alle fünf Ergebnisse

Alle Zahlen in Å. „Geometrie“ verwendet die ausdrücklich beschriebene Sauerstoffnormalisierung; „COOH“ hält den neutralen Säuregraphen strikt fest.

| Modell | Chiralität | Ligand: Geometrie | Ligand: COOH | Protein-Cα | Arg120 NH2–O | Tyr355 OH–O | Häm-Fe–His NE2 |
|---|---|---:|---:|---:|---:|---:|---:|
| 0 | S | 0.291 | 0.850 | 0.183 | 2.779 | 2.557 | 2.094 |
| 1 | S | 0.288 | 0.288 | 0.205 | 2.714 | 2.630 | 2.539 |
| 2 | S | 0.262 | 0.839 | 0.214 | 2.763 | 2.598 | 2.131 |
| 3 | S | 0.257 | 0.257 | 0.220 | 2.748 | 2.591 | 2.624 |
| 4 | S | 0.280 | 0.280 | 0.211 | 2.730 | 2.588 | 2.155 |

Zum Vergleich: Das experimentelle Strukturmodell hat für die ausgewählten Kontakte **3,007 Å** (Arg120), **2,424 Å** (Tyr355) und **2,119 Å** (Häm–Histidin). Der geprüfte zweite Boltz-Lauf hat eine Ligandenlageabweichung von **0,715 Å** sowie die Kontakte **2,700 Å**, **2,644 Å** und **2,869 Å**. Diese Zahlen sind geometrische Beobachtungen und keine Bindungsenergien.

## Vorlagen und unterschiedliche Ausgangsbedingungen

`useStructureTemplate` war im AF3-Auftrag aktiviert. Der Rücklauf enthält vier Proteinvorlagen: **1DDX, 3KRK, 6OFY und 4RRX**. Keine der vier ausgegebenen Vorlagen heißt 4PH9; in den exportierten Vorlagendateien sind keine IBP- oder HEM-Atome enthalten. Daraus folgt nicht, dass die KI den Zielkomplex nicht aus Trainingsdaten kennen kann. Die Vorlagen- und MSA-Pipeline unterscheidet sich zudem vom Boltz-Lauf.

Der Versuch ist deshalb ein Vergleich zweier praktischer Arbeitsabläufe an einem bekannten Beispiel. Er ist **kein blinder Benchmark, kein allgemeiner Ranglistenbeweis und kein Nachweis, dass experimentelle Strukturbestimmung ersetzt werden kann**. Die fünf Modelle sind Varianten eines Auftrags mit einem Seed, keine fünf unabhängigen experimentellen Bestätigungen.

## Geometrie und Vertrauenswerte

Die Originalkoordinaten wurden mit zwei RDKit-Zuordnungswegen auf S-Konfiguration geprüft. Alle fünf Modelle zeigen keine grob auffälligen C/C- oder C/O-Bindungslängen nach der dokumentierten breiten Prüfschwelle, keine nichtpolaren IBP–Protein-Überlappungskandidaten über 0,4 Å und keine unexkludierten IBP/HEM–Protein-Paare unter 2 Å. Der Bericht enthält die einzelnen schweren Bindungslängen, die Ebenheit des aromatischen Rings und sämtliche markierten Abstände. Kurze polare Kontakte werden nicht automatisch als Kollisionen interpretiert; die erwartete Häm–Histidin-Koordination wird aus den allgemeinen Überlappungszählungen herausgenommen.

Die lokalen AF3-pLDDT- und PAE-Werte werden separat dokumentiert. Für Modell 0 beträgt der Mittelwert des atomweisen Ibuprofen-pLDDT **90,80**, die mittlere PAE von den vorab bestimmten Taschenresten zum Liganden **1,504 Å**. Die Protein-Rückgratatome zeigen zwischen `full_data` und mmCIF kleine pLDDT-Unterschiede bis **0,10 Punkte**; Liganden- und Hämwerte stimmen innerhalb der Ausgabepräzision überein. Beide Quellen bleiben unverändert, die Mittelwerte stammen aus `full_data`. Solche Vertrauenswerte dürfen nicht als gemeinsamer Boltz/AF3-Punktestand verwendet werden. Die App soll die räumliche Übereinstimmung, die chemische Eingabe und die Grenzen der Aussage zeigen.

## Reproduktion und Quellen

Die Datei `scientific-review.json` enthält die vollständigen Zahlen und Atomzuordnungen. `review-provenance.json` verknüpft Skript, Review und Darstellungsdaten mit SHA-256. Die fünf unveränderten mmCIF-Dateien, die fünf Zusammenfassungen, die Auftragseingabe und die mitgelieferten Bedingungen liegen in `source/`. Große MSA-/PAE-Dateien verbleiben im Original-ZIP; ihre vollständigen Hashes stehen im Inventar.

```bash
.venv/bin/python scripts/review_af3_20261204.py --archive /absoluter/pfad/fold_cox_2_hem_ibuprofen.zip
```

Originalarchiv SHA-256: `8312beffad280ad4109076271cc0b2bcc2917a0ec6892d42bae620abcc4262e7`.

Proteinreferenz: [RCSB 4PH9](https://www.rcsb.org/structure/4PH9). Ligandendefinition: [RCSB IBP](https://www.rcsb.org/ligand/IBP). Methodenpublikation: [Abramson et al., Nature 2024](https://www.nature.com/articles/s41586-024-07487-w).

## Nutzungsbedingungen und Änderungen

**This information is subject to AlphaFold Server Output Terms of Use found at [alphafoldserver.com/output-terms](https://alphafoldserver.com/output-terms).** Die im Rücklauf enthaltene Fassung bleibt unverändert unter `source/terms_of_use.md` erhalten. Die AF3-Daten unterliegen eigenen Bedingungen; sie sind nicht durch eine allgemeine Softwarelizenz der App ersetzt.

Für die Anzeige wurde ausschließlich die dokumentierte eigentliche Drehung/Verschiebung des gesamten Komplexes angewendet. Der Viewer zeigt vorberechnete Ergebnisse; er verwendet AF3-Ausgaben nicht als Eingabe für eine neue automatische Bindungsvorhersage.

Die Freigabe zur optionalen geometrischen Einbindung ist eine technische und fachliche Prüfung. Die Sichtprüfung und endgültige Abnahme durch den Autor bleiben gesondert offen.
