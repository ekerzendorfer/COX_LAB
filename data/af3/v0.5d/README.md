# Vorberechneter AlphaFold-Server-Vergleich

`af3.json` ist ein vorbereiteter, statischer Darstellungsdatensatz. Er enthält das erste zurückgegebene Modell (`model_0`) des Auftrags „COX-2 HEM Ibuprofen“ und die Vergleichswerte aller fünf zurückgegebenen Modelle. Die Auswahl erfolgt unabhängig vom Vergleich mit der bekannten experimentellen Struktur.

Die Eingabe verwendet exakt dieselbe 551-AS-COX-2-Sequenz wie unser Boltz-Pilot, aber **neutrales IBP** und aktivierte Protein-Strukturvorlagen. Diese Unterschiede bleiben bei jeder Ergebnisinterpretation sichtbar.

## Koordinaten und Kennzahlen

Alle 4531 schweren Atome erhalten dieselbe eigentliche Drehung und Verschiebung, bestimmt aus den bereits vorgegebenen 549 Protein-Cα-Paaren zu 4PH9-A. Ligand und Häm werden nicht separat angepasst; Geometrie, Stereochemie und Ladung werden nicht korrigiert.

- Das Feld `dataset.pose_rmsd_angstrom` bezeichnet die **räumliche Abweichung schwerer Atome mit ausdrücklich vereinheitlichter Sauerstoffzuordnung**: 0,290740809 Å. Für diese Zuordnung werden nur temporäre chemische Graphkopien zu Carboxylat normalisiert; die dargestellte und archivierte AF3-Struktur bleibt neutral.
- `dataset.strict_neutral_pose_rmsd_angstrom` hält den neutralen Säuregraphen strikt fest: 0,850351722 Å.
- Die Kontaktpaare verwenden dieselbe einmal festgelegte Gesamtzuordnung. Bei Modell 0 entspricht Referenz-O2 dem AF3-Sauerstoff O1. Die Atome für die zwei Kontakte werden nicht jeweils nach dem kürzesten Abstand gewählt.
- `dataset.structure.atoms` enthält unveränderte Atomidentitäten und die gemeinsam transformierten Koordinaten. Das zusätzliche Atom gegenüber den Boltz-Daten ist das terminale Protein-OXT.
- `all_models` enthält Werte für alle fünf Dateien, ohne eine aus gerundeten Vertrauenswerten erfundene Rangfolge.

Der vollständige Bericht mit Quelleninventar, Hashes und atomweiser Zuordnung steht unter [`docs/af3/20261204-cox2-ibuprofen`](../../../docs/af3/20261204-cox2-ibuprofen/COX_AF3_Nachpruefung_20261204.md). Reproduktion: `scripts/review_af3_20261204.py` mit dem unveränderten Original-ZIP.

## AlphaFold Server Output Terms

**This information is subject to AlphaFold Server Output Terms of Use found at [alphafoldserver.com/output-terms](https://alphafoldserver.com/output-terms).** Die im Rücklauf enthaltene Fassung bleibt unter [`terms_of_use.md`](../../../docs/af3/20261204-cox2-ibuprofen/source/terms_of_use.md) unverändert erhalten. Eine allgemeine Softwarelizenz des Repositories ersetzt diese Bedingungen für AF3-Ausgaben und Ableitungen nicht.

Modifikation für die Darstellung: eine dokumentierte eigentliche Protein-Drehung und Verschiebung auf alle Atome; keine sonstige Koordinaten- oder Moleküländerung. Der Viewer zeigt vorberechnete Ergebnisse und führt keine neue Bindungsvorhersage durch.
