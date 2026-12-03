# V0.4d · experimenteller Vergleich und zwei Ibuprofen-Läufe

`comparison.json` enthält drei vollständige, voneinander unabhängige Darstellungsdatensätze im ursprünglichen Koordinatenrahmen von **4PH9**:

| Kennung | Bedeutung | Koordinatengeometrie des Ibuprofens | Zulässige Verwendung |
|---|---|---|---|
| `experiment` | Experimentelles Strukturmodell 4PH9, Untereinheit A | S | Vergleichsreferenz |
| `run1` | Pilot `20261202T211155Z-d6261d9c` | R trotz S-Vorgabe | Ausschließlich deutlich gekennzeichnetes Fehlerbeispiel |
| `run2` | Pilot `20261203T080559Z-02e182a1`, zusätzliche Modellbedingungen | S | Geprüfter S-Pose-Vergleich mit dokumentierten Einschränkungen |

## Was verändert wurde

Für jede KI-Vorhersage werden die bereits vor dem Lauf festgelegten **549 Protein-Cα-Atome** auf ihre 4PH9-Gegenstücke ausgerichtet. Die beiden Histidine des Expressionsanhangs sind nicht Teil dieses Fits. Eine einzige eigentliche Drehung mit anschließender Verschiebung wird dann auf **sämtliche** Atome dieser Vorhersage angewandt. Es gibt keine Spiegelung, Skalierung, Geometriereparatur oder gesonderte Ausrichtung des Liganden. Die Originaldaten bleiben erhalten.

Der Generator berechnet den Fit zur Kontrolle erneut und verwendet dann die vollständig gespeicherten Transformationswerte des jeweiligen wissenschaftlichen Prüfberichts. Koordinaten werden im JSON ohne zusätzliche Rundung gespeichert. Quelle und Atomidentität bleiben unverändert; die Präfixe `run1:1:`, `run2:1:` und `4ph9:1:` verhindern Verwechslungen zwischen Datensätzen.

Die experimentelle Auswahl enthält ausschließlich Untereinheit A sowie ihr Ibuprofen und Häm, jeweils Modell 1 und Alternativkonformation leer/A. Die beiden Vorhersagen enthalten das tatsächlich berechnete Monomer A sowie die ursprünglichen Ligandenketten L und H. Eine zweite vorhergesagte Untereinheit wird nicht ergänzt.

## Kompaktes Datenformat

Jeder Datensatz hat Metadaten, `chirality`, `structure`, `topology`, `mapping` und `contacts`. In `structure` werden die Atome spaltenweise beschrieben:

```js
const atoms = dataset.structure.atom_rows.map((row) => {
  const atom = {
    ...dataset.structure.atom_defaults,
    ...Object.fromEntries(dataset.structure.atom_columns.map((key, index) => [key, row[index]])),
  };
  atom.id = dataset.structure.atom_id_prefix + atom.source_atom_id;
  return atom;
});
```

`xyz` ist bereits der vollständige Koordinatenvektor im gemeinsamen Rahmen. Die Struktur- und Topologieobjekte dürfen für die Darstellung kopiert, aber nicht an Ort und Stelle verändert werden. Ein PDB-Zwischenschritt mit drei Dezimalstellen darf nur zur Ermittlung von Proteinbindungstopologie oder Sekundärstruktur dienen; die Darstellungsatome müssen anschließend die vollständigen JSON-Koordinaten erhalten. Eine erneute ligandenspezifische Überlagerung ist ausgeschlossen.

`component_id: "IBP"` ist bei den Vorhersagen die semantische Kennung für den Lerngegenstand. Das tatsächliche Modell nennt die Komponente `LIG1`; dieser Name steht unverändert an jedem Atom und zusätzlich als `source_component_id` an der Instanz. Die Ligandenbindungen stammen aus dem überprüften Parser-SDF und sind nicht aus Abständen geraten. Der Häm-Anzeigegraph stammt aus dem bereits geprüften CCD-Datensatz; seine Schweratomkanten werden gegen die typisierten Modellarrays geprüft. Metallkoordination bleibt eigens gekennzeichnet.

## Messungen und Aussagegrenzen

Die zwei Messpaare sind in allen drei Datensätzen fest zugeordnet: **Arg120-NH2** und **Tyr355-OH** zum experimentellen Ibuprofen-Sauerstoff **O2** beziehungsweise dessen überprüftem Modellgegenstück **O19**. Es werden jeweils zwei Atome desselben Datensatzes gemessen. Kontakte werden nicht pro Lauf nachträglich als die jeweils kürzesten ausgewählt. Historische Restnamen und tatsächliche Quellnummern bleiben getrennt: zum Beispiel heißt Arg120 in der 4PH9-Atomtabelle `auth A121`, in der Vorhersage `auth A89`.

Bei Lauf 1 ist die Atomzuordnung ausdrücklich diagnostisch, weil die räumliche Konfiguration R statt S ist. Deshalb bleibt `pose_rmsd_angstrom` **null**. Der nur unter Ignorieren der Stereochemie mögliche Zahlenwert wird in diesem Anzeigedatensatz nicht angeboten. Bei Lauf 2 beträgt der reguläre, chiralitäts- und resonanzbewusste Schweratom-RMSD **0,7147521615 Å** ohne Ligandenfit. Ein kleiner Zahlenwert beschreibt die Lage; er beweist keine Wirksamkeit oder korrekte Gesamtchemie.

Die Häm–Histidin-Koordination ist bei Lauf 2 weiterhin auffällig (**2,87 statt 2,12 Å**). Die Modellkonfidenz ist kein chemischer Richtigkeitsnachweis. Ein einzelner rückblickender Vergleich mit möglicher Trainingskenntnis ist kein unabhängiger Leistungstest.

## Reproduktion

Im Repository mit der wissenschaftlichen Python-Umgebung ausführen:

```bash
.venv/bin/python scripts/build_comparison_data.py
.venv/bin/python -m unittest discover -s tests -p 'test_comparison_data.py' -v
```

Der Generator benötigt keine GPU, keinen Netzwerkzugriff und keine Pickle-Dateien. Er liest ausschließlich überprüfte Original-CIFs, typisierte NPZ-Felder mit `allow_pickle=False`, SDF und JSON. Für Lauf 1 wird hier das bisher nur im ursprünglichen Rückgabe-ZIP vorhandene CIF unverändert bewahrt; SHA-256: `859a4a6485100165a1b5374e43e8df47a1686f43ba8a9e429c4988cc9463d43c`. Alle anderen notwendigen Originale liegen bereits unter `docs/pilots/20261203T080559Z-02e182a1/source` beziehungsweise `data/4ph9/0.2a`. Die Datei `comparison.json` enthält Pfade und SHA-256-Werte ihrer Quellen.

Die zusätzlichen Datentests prüfen Reproduzierbarkeit, unveränderte Quellidentitäten, den gemeinsamen starren Transformationsschritt, tatsächliche S/R-Geometrie der ausgegebenen Koordinaten, modelllokale Messungen, Ligandengraphen und den fehlenden S-Pose-RMSD des Fehlerbeispiels.
