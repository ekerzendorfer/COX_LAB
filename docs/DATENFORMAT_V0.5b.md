# COX-LAB V0.5b – Datenformat und wissenschaftliche Herkunft

## Zweck und Geltungsbereich

`data/matrix-comparison/v0.5b/matrix.json` enthält vier vorbereitete Lernvergleiche mit jeweils einer experimentellen Untereinheit und einer bereits fachlich geprüften Boltz-2-Vorhersage. Die Fälle sind COX-2/S-Ibuprofen, COX-2/Celecoxib, COX-1/S-Ibuprofen und COX-1/Celecoxib. Alle acht Datensätze enthalten die vollständigen ausgewählten Protein-Schweratome, den Wirkstoff und Häm. Wasser, weitere Kristallpartner und nicht beobachtete Atome werden nicht ergänzt.

Der erste Pilotlauf mit R-Geometrie gehört weiterhin ausschließlich zum gesonderten Fehlerbeispiel V0.4d. Er ist kein Datensatz der Vierermatrix. Die Datenpakete, Eingaben und Fachprüfungen früherer Versionen werden nicht verändert.

Die Matrix schafft eine gemeinsame Ansicht für den Unterricht. Sie erzeugt keine neue Vorhersage, optimiert keine Geometrie und erweitert die fachliche Freigabe nicht auf Hemmstärke, Selektivität, Affinität oder klinische Wirksamkeit. Die experimentellen Referenzen sind selbst Strukturmodelle mit Unsicherheiten. COX-1 vergleicht Mausvorhersagen mit Schafstrukturen; deshalb ist eine Genauigkeitsrangliste zwischen den Fällen nicht begründet.

## Feste Quellen und unveränderte Prüfergebnisse

| Fall | Boltz-Rücklauf | Referenz, Untereinheit | Proteinatome im ursprünglichen Cα-Fit | Geprüfter Liganden-RMSD / Å |
|---|---|---|---:|---:|
| COX-2/S-Ibuprofen | 20261203T080559Z-02e182a1 | 4PH9-A, Maus | 549 | 0.714752161518816 |
| COX-2/Celecoxib | 20261203T091200Z-4c7eb3dd | 3LN1-A, Maus | 549 | 0.5233632031944572 |
| COX-1/S-Ibuprofen | 20261203T105057Z-73451450 | 1EQG-A, Schaf | 548 | 0.6240298484197552 |
| COX-1/Celecoxib | 20261203T154242Z-18c5c05e | 3KK6-A, Schaf | 548 | 0.8102406264867875 |

Maßgeblich bleiben die Originalberichte:

- [COX-2/S-Ibuprofen](pilots/20261203T080559Z-02e182a1/scientific-review.json), [deutsche Erläuterung](pilots/20261203T080559Z-02e182a1/COX_Pilot_Nachpruefung_V0.4c.md).
- [COX-2/Celecoxib](matrix-runs/20261203T091200Z-4c7eb3dd/scientific-review.json), [deutsche Erläuterung](matrix-runs/20261203T091200Z-4c7eb3dd/COX2_Celecoxib_Nachpruefung_V0.5a.md).
- [COX-1/S-Ibuprofen](matrix-runs/20261203T105057Z-73451450/scientific-review.json), [deutsche Erläuterung](matrix-runs/20261203T105057Z-73451450/COX1_Ibuprofen_Nachpruefung_V0.5a.md).
- [COX-1/Celecoxib](matrix-runs/20261203T154242Z-18c5c05e/scientific-review.json), [deutsche Erläuterung](matrix-runs/20261203T154242Z-18c5c05e/COX1_Celecoxib_Nachpruefung_V0.5a.md).

Der Builder prüft die fest hinterlegten Hashes dieser Berichte, die darin belegten Originalkoordinaten und die Graphdateien gegen die ursprünglichen Laufmanifeste. Die prüfungsrelevanten kleinen Quellen befinden sich vollständig im Repository. Komprimierte Referenzen werden mit ihren ursprünglichen Bytes gelesen; die vorhandenen Referenzleser prüfen außerdem den SHA-256 der dekomprimierten mmCIF-Datei.

## Gemeinsamer Koordinatenrahmen

Der gemeinsame Rahmen ist `4ph9:deposited`, Untereinheit A, Einheit Ångström. 4PH9-A bleibt unverändert. Die übrigen Referenzen werden durch eine reine Proteinausrichtung in diesen Rahmen gebracht. Wirkstoff und Häm nehmen weder an diesem Fit noch an einer zusätzlichen Optimierung teil.

Für die Referenzausrichtung dient das natürliche Maus-COX-2-Segment Q05769 20–568 mit 549 Aminosäuren. Die beiden HH-Expressionsreste des KI-Konstrukts sind ausgeschlossen. Die Zuordnung zur vollständigen hinterlegten Referenzsequenz erfolgt mit BLOSUM62, globalem Sequenzalignment, interner Lückenstrafe −10/−0,5 und freien terminalen Lücken. Die Atomkoordinaten entscheiden nicht über die Sequenzzuordnung.

| Referenz → 4PH9-A | Gleich gute Sequenzalignments | Für die gemeinsame Ansicht verwendete Cα-Paare |
|---|---:|---:|
| 4PH9-A | Identität | 549 |
| 3LN1-A | 1 | 549 |
| 1EQG-A | 2 | 547 |
| 3KK6-A | 2 | 547 |

Bei beiden COX-1-Referenzen ist eine Lücke nahe dem N-Terminus nicht eindeutig zwischen benachbarten Asparaginpositionen zu platzieren. Deshalb verwendet der gemeinsame Ansichtsfit ausschließlich die Schnittmenge der Paare aller gleich guten Sequenzalignments. Die zwei möglichen Paare werden ausdrücklich gespeichert und ausgeschlossen. Dies betrifft keinen dargestellten Kontakt und keine der Vergleichspositionen 513 und 523. Die 547 Ansichts-Cα-Paare ersetzen die 548 Paare der ursprünglichen Maus-COX-1/Schaf-COX-1-Fachprüfung nicht.

`frame.reference_fits` speichert für jede Referenz die vollständige Paarliste mit originalen Cα-Atom-IDs, Referenz- und Rahmenposition, Sequenzmethode, Mehrdeutigkeit, Rotation, Verschiebung und Ansichts-RMSD. Dieser Proteinkennwert dient der Registrierung der Ansicht; er ist keine neue Bewertung der Wirkstoffpose.

Für jeden Datensatz gilt die Zeilenvektorkonvention:

```text
display_xyz = original_xyz @ rotation + translation_angstrom
```

Bei Vorhersagen werden zwei bereits bestimmte Transformationen zusammengesetzt:

```text
R_total = R_review @ R_display
t_total = t_review @ R_display + t_display
```

`R_review` und `t_review` stammen unverändert aus der ursprünglichen Fachprüfung. Der Builder berechnet diesen Proteinfit zur Kontrolle aus der veröffentlichten Korrespondenz nach, verwendet für die Komposition aber die hinterlegten Werte. Die Gesamttransformation wird auf jedes Protein-, Wirkstoff- und Hämatom desselben Datensatzes angewendet. Alle Rotationen haben Determinante +1. Es gibt keine Spiegelung, Skalierung, Ligandenanpassung, Ausreißerentfernung, Rundung oder Koordinatenreparatur. Die ursprünglichen Liganden-RMSDs werden nach der gemeinsamen Transformation nochmals aus ihren unveränderten Atomzuordnungen bestätigt.

## Datensatzschema

Das Oberobjekt trägt `schema_version: "cox-matrix-v05b"` und `dataset_version: "0.5b"` sowie `frame`, `cases`, `datasets`, `sources` und die interpretativen Grenzen.

Ein Fall enthält `id`, `enzyme`, `ligand`, `label`, `ligand_component_id`, `prediction_id`, `experiment_id`, `pdb_id`, beide Spezies, den ursprünglichen `pose_rmsd_angstrom`, die gehashte `scientific_review`, `review_document`, den ursprünglichen Proteinfitumfang und `ligand_atom_mapping`. Die IDs lauten beispielsweise `cox1-celecoxib-experiment` und `cox1-celecoxib-prediction`.

Ein Datensatz enthält:

- `role`: `experiment` oder `prediction`; `review_status` bezeichnet die experimentelle Referenz beziehungsweise den begrenzten geprüften Lernvergleich.
- `source`: Originaldatei mit SHA-256, PDB-ID/Kette/URL oder Lauf-ID, Spezies, Bericht und bei Vorhersagen Parsergraph und sichere typisierte Strukturarrays.
- `structure`: gepackte vollständige Atomtabelle mit dem gleichen Spaltenschema wie V0.4d.
- `topology.instances`: exakt eine Wirkstoffinstanz und eine HEM-Instanz mit expliziten Atomen und Kanten.
- `mapping.hotspots`: Vergleichspositionen 523 und 513 sowie die beiden festen Kontaktreste.
- `contacts`: quelleneigene feste Atompaare, geometrische Abstände und knappe deutsche Interpretation beziehungsweise Warnhinweise.
- `chirality`: S-Geometrie bei Ibuprofen, `achiral` bei Celecoxib; bei Ibuprofen mit tatsächlicher Zentrum-Atom-ID und Prioritätsnachbarn.
- `ligand_chemistry`: graphische formale Ladung und klare Trennung zwischen Eingabeannahme und CCD-Darstellung.
- `inventory`, `alignment`, `heme_review` und `limitations`.

Die Atomspalten sind `source_atom_id`, `label_atom_id`, `label_comp_id`, `label_asym_id`, `label_seq_id`, `auth_asym_id`, `auth_seq_id`, `element`, `group`, `alt_id`, `occupancy`, `b_factor` und `xyz`. Modell 1 und ein fehlender Insertionscode stehen in `atom_defaults`. `atom_id_prefix` ist datensatzspezifisch; daran wird die echte ursprüngliche `_atom_site.id` angehängt. Eine ID kann dadurch nicht versehentlich auf ein Atom eines anderen Falls verweisen. Die verbleibenden Quellennamen und Originalnummern werden bewahrt.

Die variable Größe ist beabsichtigt:

| Datensatz | Protein | Wirkstoff | Häm | Gesamt |
|---|---:|---:|---:|---:|
| COX-2/S-Ibuprofen Experiment | 4472 | 15 | 43 | 4530 |
| COX-2/S-Ibuprofen KI | 4472 | 15 | 43 | 4530 |
| COX-2/Celecoxib Experiment | 4474 | 26 | 43 | 4543 |
| COX-2/Celecoxib KI | 4472 | 26 | 43 | 4541 |
| COX-1/S-Ibuprofen Experiment | 4477 | 15 | 43 | 4535 |
| COX-1/S-Ibuprofen KI | 4461 | 15 | 43 | 4519 |
| COX-1/Celecoxib Experiment | 4371 | 26 | 43 | 4440 |
| COX-1/Celecoxib KI | 4461 | 26 | 43 | 4530 |

Proteinatomzahlen unterscheiden sich durch Konstrukte, Spezies und beobachtete Atome. Der Renderer darf weder eine einheitliche Zahl von 4530 Atomen noch eine identische Proteinatomreihenfolge voraussetzen.

## Nummerierung und die 1EQG-Korrektur

Die stabile Marker-ID `site523` bezeichnet die historische Vergleichsposition 523. `historical_id`, `historical_position`, `label_seq_id`, `auth_seq_id` und `uniprot_position` bleiben getrennte Felder. `display_label` enthält nur den deutschen Restnamen; `comparison_label` benennt ausdrücklich die Vergleichsposition. So kann die Oberfläche die Originalnummer daneben anzeigen, ohne sie mit der Vergleichsnummer zu verwechseln.

| Quelle | Rest an Vergleichsposition 523 | label_seq_id | auth_seq_id | Aktuelle, gespeicherte UniProt-Position |
|---|---|---:|---:|---|
| 4PH9-A | VAL | 492 | 524 | Q05769 509 |
| 3LN1-A | VAL | 492 | 509 | Q05769 509 |
| Maus-COX-2-Vorhersagen | VAL | 492 | 492 | Q05769 509 |
| 1EQG-A | ILE | 503 | 523 | P05979 523 |
| 3KK6-A | ILE | 492 | 523 | P05979 523 |
| Maus-COX-1-Vorhersagen | ILE | 489 | 489 | P22437 525 |

**Nachprüfung gegenüber der gespeicherten aktuellen P05979-Sequenz:** 1EQG enthält in `_struct_ref_seq` eine ältere Datenbankzuordnung, die bei Datenbankposition 20 beginnt. Die vollständige, eindeutige Sequenzausrichtung gegen die bereits gespeicherte aktuelle P05979-FASTA ergibt dagegen Position 21 als Anfang. Deshalb ist aktuell `UniProt = label_seq_id + 20`, während die ältere Metadatenzuordnung und der frühere Prüfbericht `+19` nannten. An der Vergleichsposition 523 ergibt das aktuell 523 und historisch in dieser Datenbankzuordnung 522.

V0.5b korrigiert die aktuelle UniProt-Anzeige für **alle** 1EQG-Hotspots und dokumentiert beide Zuordnungen in `source.uniprot_mapping` und `case.reference_uniprot_mapping`. In der neu verpackten Korrespondenztabelle heißen die Werte ausdrücklich `legacy_review_ovine_P05979_position` und `current_ovine_P05979_position`. Die ursprüngliche Fachprüfung, Atomidentitäten, Autorennummern, Proteinpaare, Koordinaten und Abweichungen werden nicht verändert. Dies ist eine nachvollziehbare Metadatenkorrektur, keine neue Strukturrechnung.

Die gespeicherte P05979-FASTA und beide vollständigen Referenzsequenzen ergeben außerdem dieselben beiden Sequenzunterschiede: Referenz-Gly gegenüber aktuellem UniProt-Asp164 und -Ser193. Daraus wird keine unbelegte Aussage über gezielte Mutationen abgeleitet. 3KK6 verwendet bereits die aktuelle Zuordnung `label_seq_id + 31`.

Der zweite Marker `site513` macht die Speziesgrenze sichtbar: Die Maus-COX-1-Vorhersage trägt Glutamin, aktuelle Position P22437 515, an der Vergleichsposition 513. Die Schafreferenzen tragen dort Histidin. Der Datensatz benennt deshalb bei Maus-COX-1 `Gln513` ausdrücklich als Vergleichskennung und `GLN` als tatsächlichen Rest; er schreibt dem Mausmodell kein Histidin zu.

## Feste Kontaktpaare und chemische Grenzen

| Fall | Proteinatom an der Vergleichsposition | Wirkstoffatom Experiment → KI |
|---|---|---|
| COX-2/S-Ibuprofen | Arg120 NH2; Tyr355 OH | O2 → O19 |
| COX-1/S-Ibuprofen | Arg120 NH2; Tyr355 OH | O1 → O19 |
| COX-2/Celecoxib | Ser353 Backbone-O; His90 NE2 | N3 → N36; O2 → O16 |
| COX-1/Celecoxib | Leu352 Backbone-O; Gln192 OE1 | N3 → N36; N3 → N36 |

Die Ligandenatomzuordnungen stammen aus den jeweiligen bereits geprüften Graphzuordnungen einschließlich Chiralitäts- und Resonanzbehandlung. Jeder Abstand verwendet zwei Atome desselben Datensatzes. Beim Quellenwechsel wird nicht das nächstgelegene Atom gesucht. Backbone-Sauerstoff wird nicht als Seitenkettensauerstoff ausgegeben. Ein Abstand ist weder eine Bindungsenergie noch alleiniger Nachweis einer Wasserstoffbrücke.

Die Originalvorhersagen behalten die Komponente `LIG1`; `component_id` ordnet sie dem Lerngegenstand IBP oder CEL zu. Die Original-Parsergraphen werden nicht durch die experimentellen CCD-Graphen ersetzt. Ibuprofen ist in den KI-Eingaben das S-Carboxylat mit Gesamtladung −1. Celecoxib ist das neutrale, achirale Eingabemolekül. Der experimentelle IBP-CCD-Graph stellt die neutrale Wörterbuchform dar; das beweist keine Protonierung im Kristall. `experimental_protonation_assigned` bleibt deshalb false. Die formalen Graphladungen der Atome sind mit ihrer Herkunft verfügbar.

Häm wird mit 43 Original-Schweratomen und dem belegten CCD-Anzeigegraphen gezeigt. Die Kanten des ursprünglichen Häm-Modellgraphen werden mit den typisierten, ohne Pickle geladenen NPZ-Arrays abgeglichen. Die vier Metallkoordinationskanten sind gesondert markiert. Weder Metalloxidationszustand noch vollständige katalytische Geometrie werden aus dem Posevergleich abgeleitet.

## Referenzpolitik und besondere Grenzen von 3KK6

Für 4PH9 bleibt die bereits abgenommene Auswahl ohne Alternativkennung beziehungsweise mit Alternativkennung A unverändert erhalten. Auch an den beiden Resten, deren B-Konformer eine geringfügig höhere Belegung besitzt, findet keine neue Auswahl statt. 1EQG und 3LN1 besitzen in den verwendeten Quelldateien keine Alternativkonformationen. Die ursprüngliche Referenzpolitik ist damit für jeden Fall explizit dokumentiert; sie wird nicht durch eine neue einheitliche Regel ersetzt.

Die vorhandene 3KK6-Lesefunktion wird unverändert verwendet: H/D-Atome und Schweratome mit Belegung null werden ausgeschlossen; für jeden Rest wird eine gesamte Alternativkonformation nach höchster mittlerer positiver Schweratombelegung ausgewählt, bei Gleichstand alphabetisch nach Alternativ-ID. Gemeinsam genutzte Atome bleiben enthalten. Die Auswahl bezieht keine KI-Koordinaten ein und mischt keine einzelnen Atome konkurrierender Konformere. Das Auswahlprotokoll bleibt im Datensatz verfügbar. Celecoxib in der verwendeten Untereinheit A hat Belegung 1,0; die andere Untereinheit ist kein Ersatzdatensatz dieser Matrix.

Die beiden experimentellen Kontaktpaare N3–Leu352-O und N3–Gln192-OE1 sind mit etwa 2,23 und 2,33 Å ungewöhnlich kurz und im gespeicherten wwPDB-Bericht als Überlappungen markiert. Beide Linien erhalten einen sichtbaren Warnhinweis. Sie werden nicht als ideale besonders starke Wasserstoffbrücken gelehrt.

Auch die KI-Pose besitzt lokale Grenzen: O16–Leucin-Backbone-O liegt bei etwa 2,48 Å, obwohl beide Sauerstoffe Akzeptoren sind; O15–Isoleucin-CD1 an Vergleichsposition 523 liegt bei etwa 2,65 Å. Die daraus folgenden Warnhinweise werden beim Vergleich nicht entfernt. Die Referenz selbst hat einen langen Häm–Histidin-Abstand von etwa 3,88 Å gegenüber etwa 2,85 Å in der KI-Pose. Ein kleinerer Abstand oder Übereinstimmung mit dieser Referenz validiert die Metallkoordination nicht.

## Reproduktion und Prüfungen

Der Build benötigt keine GPU, keinen Download, kein Notebook und keine ungesicherte Pickle-Auswertung:

```bash
.venv/bin/python scripts/build_matrix_comparison_data.py
.venv/bin/python -m unittest discover -s tests -p test_matrix_comparison_data.py -v
```

`manifest.json` verzeichnet SHA-256 und Größe des Pakets, die Builder-Identität und alle verwendeten Datenquellen. Ein zweiter Build aus dem eingecheckten Stand muss dieselben Paketbytes ergeben. Die wissenschaftlichen Tests lesen die Original-mmCIFs unabhängig, bestätigen jede Atomidentität und die gemeinsame eigentliche Transformation, prüfen explizite Graphen und Chiralität, rechnen die unveränderten RMSDs nach und kontrollieren die Schnittmenge der Sequenzalignments. Sie prüfen außerdem die Auswahl vollständiger Originalkomplexe, 3KK6-Belegung/Alternativlagen, aktuelle UniProt-Nummern einschließlich der 1EQG-Korrektur, quelleneigene feste Kontakte und den unveränderten SHA-256 des früheren V0.4d-Pakets.

Diese Kontrollen sichern die Herkunft und Darstellung der vorbereiteten Lernbeispiele. Die didaktische Sichtprüfung im Browser bleibt eine eigene Abnahme.
