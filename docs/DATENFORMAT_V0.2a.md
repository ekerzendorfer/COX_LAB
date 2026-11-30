# Datenformat COX-LAB V0.2a

## Einstieg und Dateistruktur

Einstieg ist [manifest.json](../data/4ph9/0.2a/manifest.json) im Verzeichnis `data/4ph9/0.2a/`. Das Manifest nennt Datenversion, Methode, Organismus, Koordinatenrahmen, ausgewählte Moleküle, Prüfstatus und Prüfsummen. Dateien werden gemeinsam als versionierter Bestand verwendet.

| Datei | Inhalt |
|---|---|
| `source/4PH9.cif` | Unveränderte experimentelle mmCIF-Quelldatei |
| `source/P35354.fasta`, `source/Q05769.fasta` | Kanonische Referenzsequenzen von Mensch bzw. Maus |
| `source/IBP.cif`, `source/HEM.cif` | Unveränderte CCD-Chemiedefinitionen |
| `source/4ph9_validation.xml.gz` | Originalbericht der wwPDB-Validierung |
| `source/*manifest.json` | Quellen-URLs, Abrufstände, Dateigrößen und SHA-256 |
| `structure.json` | Sämtliche Originalatome, Untereinheiten, Assemblierung und Anzeigeauswahl |
| `residue-mapping.json` | Restidentitäten, Sequenzzuordnungen, Konstrukthinweise und 14 Hotspots |
| `ligand-topology.json` | Vier Liganden-/Cofaktorinstanzen mit CCD-Bindungen und Originalkoordinaten |
| `ibuprofen-A601.sdf` | SDF der primären Ibuprofeninstanz mit unveränderten xyz-Werten |
| `validation.json` | Datenprüfungen und unveränderte lokale Geometrieannotationen der Quelle |
| `manifest.json` | Einstieg, Herkunft, Dateihashes und ausdrücklich begrenzter Status |

## Identitäten und Koordinaten

Eine Atom-ID hat die Form `4ph9:<Modellnummer>:<Original-atom_site.id>`. Sie wird in allen Dateien gleich verwendet. Beispiel: Die stereogene C6-Position des primären Ibuprofens ist `4ph9:1:9116`.

`label_asym_id` und `auth_asym_id` sind unterschiedliche Kennungen. Für das primäre Ibuprofen gilt `label_asym_id = F`, aber `auth_asym_id = A` und `auth_seq_id = 601`. Eine Auswahl nur über eine unspezifische „Kette A“ ist deshalb unzureichend. Die konkreten Instanz-IDs stehen im Manifest.

Quellenseitige Identifikatoren werden als Zeichenketten bewahrt. In den normalisierten Identitäts- und Zahlenfeldern stehen fehlende oder unbekannte Angaben als `null`; sie erhalten keine erfundenen Zahlen. Ausdrücklich übernommene Originalfelder – einschließlich `*_raw`, `source_record` und der quellenseitigen Alternativkennung in `ligand-topology.json` – bewahren die ursprünglichen mmCIF-Zeichen.

Alle Koordinaten liegen in Ångström im Rahmen `4ph9:deposited`. Die asymmetrische Einheit enthält hier die vollständige Assemblierung 1; die hinterlegten Operationen sind Identitätsoperationen. `transform_applied` ist `null`. Keine Überlagerung, Optimierung, Bindungssimulation oder Neuberechnung von Koordinaten findet statt.

`structure.json` erhält alle 10.527 Atomdatensätze einschließlich Wasser, Zucker und Alternativlagen. Die geplante Anzeigeauswahl „keine Alternativkennung oder A“ ist nur eine Filterregel. Die 71 A- und 71 B-Alternativdatensätze bleiben vollständig in den Rohdaten. Ein späterer Viewer muss Atome anhand ihrer IDs wählen und darf A/B-Alternativen nicht als gleichzeitig besetzte unabhängige Atome behandeln.

`b_factor` ist der experimentelle atomare Verschiebungsparameter in Å². Er ist weder pLDDT noch eine Bindungswahrscheinlichkeit.

## Ligandenchemie

Die vier ausgewählten Instanzen sind IBP F/T und HEM G/U. Atome werden über Komponentenkennung und Atomnamen eindeutig zugeordnet. Bindungsordnungen, Aromatizität und komponenteninterne Metallkoordinationsangaben stammen aus den gespeicherten CCD-Dateien. Externe Hämkontakte zu Protein und Wasser werden aus `_struct_conn` der experimentellen mmCIF übernommen. Ein Distanzschwellwert erzeugt keine chemischen Bindungen.

Für IBP wird die S-Konfiguration unabhängig aus dem chemischen Graphen und den originalen 3D-Koordinaten ermittelt. Vorhandene Stereotags werden dafür entfernt; Koordinaten bleiben unverändert. Nicht beobachtete Wasserstoffatome werden dokumentiert, aber nicht mit erfundenen xyz-Werten ergänzt.

Der SDF-Export verwendet die neutrale CCD-Wörterbuchform von IBP. Diese Exportkonvention belegt keinen Protonierungszustand im Experiment. Für HEM bleiben die im CCD unbekannte Gesamtladung und Eisenladung `null`; daraus wird keine Oxidationsstufe abgeleitet. Metallkoordination wird als solche gekennzeichnet und nicht durch erzwungene Standardvalenzkorrekturen umgebaut.

`geometry.warnings` ist lediglich das Ergebnis einer groben Bindungslängenprüfung. Eine leere Liste bedeutet nicht, dass der experimentelle Validierungsbericht keine Auffälligkeiten enthält. Dessen Anmerkungen stehen separat in `validation.json`.

## Restzuordnung

Jeder Polymerrest erhält eine eindeutige Kennung sowie `label`-, `auth`- und ursprüngliche Polymerschema-Angaben. Die Zuordnung zu Q05769 (Maus) und P35354 (Mensch) verwendet dokumentierte globale Alignments. Alle optimalen Alignments werden auf Eindeutigkeit der betreffenden Positionen geprüft; die verwendeten Parameter sind gespeichert.

Die beiden künstlichen Histidine am Anfang jeder Proteinkette sind als Expressions-Tag markiert. Ihre kanonische Position ist `null`. Die 549 natürlichen Reste jeder Kette entsprechen exakt den Positionen 20–568 der gespeicherten Mausreferenz. Ein zusätzlicher Test prüft dies durch einen eindeutigen exakten Sequenztreffer unabhängig vom Alignmentverfahren.

Die Hotspotliste enthält sieben Positionen für jede der beiden Proteinuntereinheiten. Für Beschriftungen und Hervorhebungen sind die dort gespeicherten `atom_ids` maßgeblich. Beispiel: Literatur-Arg120 entspricht hier `auth_seq_id = 121` und der kanonischen Position 106. Ein pauschaler Nummernoffset ersetzt diese geprüfte Zuordnung nicht.

## Validierungsbefunde und fehlende Werte

`validation.json` übernimmt die lokalen wwPDB-Befunde für die vier Instanzen. RSCC und RSR beschreiben den jeweiligen Quellenbefund; COX-LAB hat keine eigene Dichtekarte ausgewertet oder Strukturverfeinerung durchgeführt. Die Revision des Berichts wird mit der Koordinatendatei abgeglichen.

`geometry_annotation_counts` zählt XML-Anmerkungen. Insbesondere bedeutet `clash: 4` nicht automatisch vier unterschiedliche Kollisionspaare. Mehrere Anmerkungen können dieselbe `cid` betreffen. Manche nennen Wasserstoffatome, die erst für die ursprüngliche Validierung ergänzt wurden; sie sind keine zusätzlichen in `structure.json` beobachteten Atome.

`prediction_confidence`, `affinity_prediction` und `experimental_inhibition` sind `null`. Der spätere Viewer soll dafür „nicht vorhanden“ bzw. eine passende Auslassung anzeigen. Null ist weder 0 % noch ein unauffälliger Standardwert.

Der Status `passed_with_documented_source_findings` betrifft die implementierten Datenprüfungen. `viewer_integration`, `author_acceptance` und `article_figure` sind getrennte Statusfelder und bleiben für V0.2a offen.

## Reproduzierbarer Aufbau

Referenzumgebung: Python 3.12; Bibliotheksversionen in `requirements-data.txt`. Der normale Bau verwendet nur die gespeicherten Quellen und benötigt keinen Netzwerkzugriff oder GPU-Lauf.

```bash
python -m pip install -r requirements-data.txt
python scripts/build_reference_4ph9.py
python scripts/build_reference_4ph9.py --check
python -m unittest discover -s tests -v
```

Der Bau prüft zuerst die sechs Originalquellen über ihre Größe und SHA-256. Alle Ausgaben werden in einem temporären Verzeichnis erzeugt und dateiübergreifend geprüft. Erst nach bestandenen Prüfungen ersetzt er die Zieldateien einzeln atomar; das Manifest wird zuletzt geschrieben. Dies ist kein Transaktionsmechanismus für konkurrierende Builds. Für denselben Zielordner darf nur ein Bau gleichzeitig laufen.

`--check` erstellt den Bestand separat und vergleicht alle sechs generierten Dateien bytegenau, ohne die vorhandenen Ausgaben zu ersetzen. Mit `--source-dir` und `--output-dir` lassen sich getrennte Prüfverzeichnisse verwenden.

Die unabhängigen Tests importieren keine Builderfunktionen. Sie vergleichen mit Original-mmCIF, externem CCD, FASTAs und ursprünglichem Validierungs-XML. Zusätzlich prüfen sie SDF-Rückimport, vollständige Reproduktion und die Ablehnung einer gleichlangen Ein-Byte-Manipulation an einer Quelldatei.
