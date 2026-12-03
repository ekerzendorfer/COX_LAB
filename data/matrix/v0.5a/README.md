# COX-LAB · drei weitere Eingabepakete

**Stand: 3. Dezember 2026.** Diese Dateien enthalten vorbereitete Eingaben,
keine neuen Vorhersagen. Die Berechnung verwendet einen Proteinstrang A,
einen Wirkstoff L und den unveränderten Häm-Baustein H (`HEM`).

| Systemkennung | Protein | Wirkstoffeingabe | Schweratome / Ladung |
| --- | --- | --- | --- |
| `cox2-celecoxib` | Maus-COX-2, exakt der bestehende Pilot-Input | neutrales Celecoxib | 26 / 0 |
| `cox1-ibuprofen` | Maus-COX-1, P22437 Position 37–584 | S-Ibuprofen-Carboxylat wie im Pilot | 15 / −1 |
| `cox1-celecoxib` | derselbe Maus-COX-1-Input | dasselbe neutrale Celecoxib | 26 / 0 |

## Proteinabschnitte

Der vorhandene COX-2-Input enthält zwei ursprüngliche Histidin-Tagreste und
549 natürliche Reste aus Q05769 (Position 20–568), insgesamt 551 Reste. Er
bleibt für Celecoxib vollständig erhalten. Die vollständige, geprüfte
Maus-COX-1-Sequenz stammt aus [UniProt P22437](https://www.uniprot.org/uniprotkb/P22437/entry).

Ein globaler Sequenzvergleich mit BLOSUM62, Gap-Öffnung −10 und Verlängerung
−0,5 ordnet dem natürlichen COX-2-Abschnitt den zusammenhängenden Abschnitt
**P22437 37–584 mit 548 Resten** zu. Dieser wird ohne zusätzlichen künstlichen
Tag verwendet. Alle vier gleich gut bewerteten Alignments stimmen in den
Abschnittsgrenzen überein. Nur bei den benachbarten COX-2-Resten N89/N90 bleibt
eine lokale Lückenposition mehrdeutig; beide Zuordnungen zu COX-1 N106 sind
im Restverzeichnis sichtbar. Die ausgewählte Sequenz wird dadurch nicht
verändert.

Dies ist eine dokumentierte Auswahl eines homologen Proteinabschnitts,
keine experimentelle Validierung eines neuen COX-1-Konstrukts. Die vollständige
Vorläufersequenz mit Signalpeptid wird nicht als ungleichartiger Partner zum
bereits gekürzten COX-2-Eingang verwendet. Herkunft, Alignment und
Restzuordnung stehen unter `proteins/`.

## Wirkstoffchemie und biologische Umgebung

Für S-Ibuprofen wird unverändert die anionische Carboxylatform des Piloten
übernommen. Die Eingabe hat ein S-Stereozentrum, 15 Schweratome, 15 Bindungen
zwischen Schweratomen und die formale Ladung −1. Die spätere Vorhersage muss
die S-Konfiguration erneut aus ihren tatsächlichen Koordinaten nachweisen.

Für Celecoxib stammt die Eingabe aus dem offiziellen
[CCD-Baustein CEL](https://www.rcsb.org/ligand/CEL). Die SMILES wurde unabhängig
gegen dessen Atom- und Bindungsgraphen geprüft: 26 Schweratome, 28 Bindungen
zwischen Schweratomen, keine tetraedrischen Stereozentren, Ladung 0,
Summenformel C17H14F3N3O2S. Die CCD-Koordinaten werden dafür nicht gelesen und
nicht an Boltz übergeben.

Celecoxib wird als neutrales Sulfonamid modelliert. Die
[FDA-Produktinformation, Abschnitt 11](https://www.accessdata.fda.gov/drugsatfda_docs/label/2025/211759s000lbl.pdf)
nennt für die Sulfonamidgruppe pKa 11,1. Daraus folgt für eine Umgebung um
pH 7,4 die neutrale Form als überwiegende Form in Lösung. Dies ist eine
begründete Protonierungsannahme; der pH-Wert wird in diesem Boltz-Auftrag
nicht dynamisch simuliert, und ein lokaler pKa in der Tasche wurde nicht
berechnet.

## Sequenzinformationen für die KI

Beide Wirkstoffe erhalten je Isoform dieselbe Proteinsequenz und dasselbe
eingefrorene MSA. COX-2 verwendet die archivierte MSA-Datei des ersten Piloten
aus `data/pilots/4ph9-boltz2/v0.4c-guided/`. Die eigene COX-1-MSA für den hier
festgelegten Abschnitt liegt unter `msa/cox1/` bereits vor: 14.230 Zeilen aus
dem offiziellen ColabFold-MSA-Dienst, mit der unveränderten 548-Reste-Abfrage
als erster Sequenz. Beide COX-1-Notebooks verwenden dieselbe lokale Datei;
eine weitere Serveranfrage oder Übertragung zwischen den Notebooks entfällt.
Der Dateiname innerhalb eines Laufes lautet in beiden Fällen
`msa/input_0.csv`; er bezeichnet jeweils die **zum Protein passende** Datei.

## Experimentelle Referenzen bleiben von Eingaben getrennt

Als spätere Vergleichskandidaten dienen [3LN1](https://www.rcsb.org/structure/3LN1)
(Maus-COX-2/Celecoxib), [1EQG](https://www.rcsb.org/structure/1EQG)
(Schaf-COX-1/Ibuprofen) und [3KK6](https://www.rcsb.org/structure/3KK6)
(Schaf-COX-1/Celecoxib). Die COX-1-Referenzen sind homologe Strukturen einer
anderen Tierart. Ihre Ligandenlagen und Protein-Koordinaten werden **nicht**
als Vorlagen in diese Vorhersagen geladen. Die geometrische Prüfung der
neuen Vergleichsstrukturen erfolgt vor ihrer Verwendung in der App.

## Reproduktion und Schnittstelle

Die Eingabepakete werden ausschließlich aus den mit Hashwerten gesicherten
lokalen Quellen erzeugt:

```bash
python scripts/build_matrix_inputs.py
python scripts/build_matrix_inputs.py --check
python scripts/freeze_matrix_msa.py --check
```

Für die Protein-/Ligandenaufbereitung werden die Versionen aus
`requirements-data.txt` benötigt. Der Aufbau ist offline; er startet keine
Berechnung und verändert keine MSA-Datei. Das zweite Skript reproduziert das
eingefrorene COX-1-MSA mit der Python-Standardbibliothek aus der archivierten
Serverantwort. Es liest ausschließlich die vorgesehenen A3M-Einträge des
Archivs, ohne enthaltene Skripte oder sonstige Dateien auszuführen. Je System
enthält `manifest.json` die Eingabeidentität, Protein- und Ligandenmerkmale,
Quellen, MSA-Pfade und Hashwerte der Paketdateien. `input.yaml` verwendet
JSON-Syntax, die als YAML lesbar ist. Es gibt keine Pocket-Constraints,
experimentellen Zielkoordinaten, Affinitätsaufträge oder verborgene
Auswahl zwischen mehreren Ergebnissen.
