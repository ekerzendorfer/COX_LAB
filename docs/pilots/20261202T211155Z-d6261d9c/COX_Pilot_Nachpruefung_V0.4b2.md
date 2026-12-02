# COX-LAB · Nachprüfung des ersten GPU-Piloten

**Prüfstand: 2. Dezember 2026 · technische Korrektur V0.4b.2**

**Ergebnis:** Der Boltz-Pilot wurde tatsächlich auf einer Tesla T4 ausgeführt.
Sein Rückgabepaket besteht nach Korrektur unseres NPZ-Ladefehlers die technische
Vollständigkeitsprüfung. Die vorhergesagte Ibuprofen-Geometrie besitzt jedoch
**R-Konfiguration**, obwohl **S-Ibuprofen-Carboxylat** vorgegeben war. Diese Pose
wird deshalb **nicht als korrektes S-Ibuprofen-Modell freigegeben und nicht in
die Lern-App importiert**.

## 1. Welche Datei geprüft wurde

| Merkmal | Befund |
| --- | --- |
| Lauf-ID | `20261202T211155Z-d6261d9c` |
| Hochgeladene Datei | `COX_Pilot_20261202T211155Z-d6261d9c.zip` |
| ZIP-Größe | 8.467.139 Byte |
| ZIP-SHA-256 | `4b3ab4957593c27be5cc6f431ae60bd323800227e86b31561cf698d4c070c2cc` |
| Inhalt | 60 Dateien, entpackt 29.381.365 Byte |
| Inventar | Alle 58 inventarisierten Originaldateien nach Größe und SHA-256 geprüft; Manifest und ursprünglicher Prüfbericht gesondert erhalten |
| COX-Quellstand des Laufs | `b69c646965b942bdd7d85f06cbf84656cb8d8396` |
| Boltz | 2.2.1, Commit `b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc` |
| Python / GPU | Python 3.12.16 / Tesla T4, tatsächliche CUDA-Nutzung protokolliert |
| Softwareumgebung | PyTorch 2.15.0+cu132; vollständiges Paketinventar im Originalpaket |
| Protokollierte Inferenz | Rund 6 min 30 s; Boltz meldet `Number of failed examples: 0` |
| Gesamter protokollierter Lauf | 7 min 49,54 s von 21:11:55 bis 21:19:44 UTC; vorherige Software-/Modelldownloads nicht enthalten |

Die Archivpfade wurden vor dem Entpacken geprüft. Die Originaldaten,
Originalkoordinaten, der ursprüngliche Manifeststatus und die alte Fehlermeldung
bleiben unverändert. Die Nachprüfung liegt in getrennten Dateien. Es wurden
keine zurückgegebenen Pickles ausgeführt und keine Modelle neu berechnet.

Die Modellgewichte selbst sind absichtlich nicht im Rückgabepaket enthalten.
Ihre festen Quellen, Größen und Prüfsummen sind im Laufmanifest dokumentiert;
die hier direkt nachgerechneten Dateihashes betreffen die zurückgegebenen
Dateien. Einzelheiten stehen in [review-provenance.json](review-provenance.json).

## 2. Warum der erste Validator abgebrochen ist

Der Fehler `Object arrays cannot be loaded when allow_pickle=False` entstand
beim Lesen von `processed/structures/input.npz`. Unser ursprünglicher Helfer
forderte alle enthaltenen Arrays an. Der festgelegte Boltz-Code speichert darin
auch ein optionales Feld `pocket`, dessen leerer Standardwert als Objektarray
abgelegt wird. Dieses Feld wird für unsere Atom-, Rest- und Kettenprüfung nicht
benötigt. [1, 2]

Die Korrektur lädt ausdrücklich nur die erforderlichen Arrays:

- Struktur: `atoms`, `residues`, `chains`;
- MSA: `sequences`, `residues`;
- Konfidenzen: jeweils genau `plddt`, `pae` oder `pde`.

`allow_pickle=False` bleibt gesetzt. Objektarrays in Pflichtfeldern werden
weiterhin zurückgewiesen. Fehlende Pflichtfelder, doppelte Schlüssel,
zusätzliche Konfidenzfelder und die Größenbegrenzung bleiben geprüft.

Der konkrete Fehler geht auf unsere Prüfroutine zurück. Er war kein Nachweis
einer fehlgeschlagenen Vorhersage. **Für seine Behebung ist kein neuer GPU-Lauf
erforderlich.** Der korrigierte Validator besteht 22 gezielte Workflowtests,
darunter fünf neue Regressionstests für diesen Fehler und seine Grenzen.

## 3. Ergebnis der technischen Nachprüfung

Der separate [technische Prüfbericht](technical-validation-v0.4b2.json) lautet:

```json
{
  "status": "technical_complete_scientific_review_pending",
  "technical_success": true,
  "scientific_review": "pending",
  "result_ready": false,
  "app_import_ready": false
}
```

Dieser technische Befund bestätigt die Vollständigkeit und Konsistenz der
Rückgabe. Die fachliche Beurteilung folgt getrennt in Abschnitt 4 und erteilt
für diesen Datensatz keine Freigabe.

| Geprüfter Bestandteil | Ergebnis |
| --- | --- |
| Eingabe und Berechnungsparameter | Unverändert gegenüber dem festgelegten Pilotplan |
| Protein | 551 Cα-Atome; Sequenz stimmt mit der Eingabe überein |
| Ibuprofen | 15 schwere Atome; verarbeitete Eingabechemie entspricht S-Carboxylat |
| Häm | 43 schwere Atome, darunter genau ein Eisenatom |
| Gesamte verarbeitete Struktur | 4.530 Atome |
| MSA | 14.871 CSV-Sequenzeinträge einschließlich Query; 8.192 verarbeitete Sequenzen |
| Konfidenzdaten | 609 pLDDT-Werte, PAE und PDE jeweils 609 × 609 |
| Originale MSA-Belege | Serverantwort, A3M, CSV und verarbeitete NPZ vorhanden |
| Software-/Gewichtsherkunft | Festgelegte Identitäten und Laufprovenienz vorhanden |

Die ursprüngliche ZIP-Datei nennt weiterhin `evidence_invalid`, weil sie den
zum Zeitpunkt des Laufs tatsächlich erzeugten Bericht enthält. Der neue
Befund wird daneben aufbewahrt und ersetzt die historischen Daten nicht.

## 4. Fachlicher Befund: S vorgegeben, R vorhergesagt

Die Input-SMILES, das archivierte Parser-SDF und dessen dreidimensionale
Eingabegeometrie beschreiben **S-Ibuprofen-Carboxylat**. Auch in den verarbeiteten
Geometrievorgaben ist die passende chirale Vorgabe vorhanden. Der Fehler liegt
somit nicht in einer fehlenden Deklaration der S-Konfiguration.

Aus den **unveränderten Originalkoordinaten der Vorhersage** ergibt sich am
stereogenen Atom `L:C32` dagegen **R**. Für diesen Befund wurden die 15
Ligandenatome anhand der typisierten NPZ-Daten eindeutig den mmCIF-Atomen und
dem SDF-Bindungsgraphen zugeordnet. Elemente und Bindungen stimmen überein.

Die Händigkeit wurde unabhängig auf mehreren Wegen neu bestimmt:

1. Stereotags und vorhandene Konformere des Eingabegraphen entfernen, dann die
   Original-Vorhersagekoordinaten einsetzen und Chiralität aus 3D neu zuweisen.
2. Einen frischen Molekülgraphen aus NPZ-Bindungen und mmCIF-Elementen aufbauen,
   ohne übernommene Stereotags, und dieselben Koordinaten prüfen.
3. Beide Graphwege mit zwei RDKit-Funktionen zur 3D-Zuordnung prüfen. [3]
4. Zusätzlich die orientierte Geometrie der drei schweren Substituenten am
   stereogenen Zentrum vergleichen.

Die drei Substituenten werden in derselben Prioritätsfolge verwendet:
Carboxyl-C20, Aryl-C26, Methyl-C31, jeweils relativ zu C32. Der Spatproduktwert
ist im Eingabe-SDF **+2,512888 Å³**, in der Vorhersage **−2,420805 Å³**.
Der Vorzeichenwechsel bestätigt die entgegengesetzte Händigkeit; beide Werte
liegen deutlich außerhalb einer nahezu planaren Grenzlage. Die Bindungen vom
Zentrum zu diesen Nachbarn sind in der Vorhersage rund 1,51–1,52 Å lang.

Die Prüfung erfolgt vor jeder Überlagerung. Der Befund entsteht damit weder
durch eine Spiegelung beim Fit noch durch eine bloße Änderung der Atomreihenfolge.
Das [unabhängige Stereochemieprotokoll](independent-stereochemistry.json) enthält
Atomzuordnung, Quellhashes, alle Zuordnungswege und die geometrische Gegenprüfung.

**Fachliche Entscheidung:** Die gespeicherte Pose erfüllt die chemische
Identität der vorgegebenen S-Ibuprofen-Untersuchung nicht. Eine gute Lage in
der Bindungstasche oder ein hoher Konfidenzwert hebt diesen Befund nicht auf.
Es handelt sich um eine Abweichung der erzeugten Modellgeometrie, nicht um
einen Nachweis einer chemischen Umwandlung von S- zu R-Ibuprofen durch das Enzym.

## 5. Räumliche Nähe und Grenzen der Konfidenzen

Für die Proteinüberlagerung werden ausschließlich die vorab festgelegten
**549 natürlichen Cα-Atome** verwendet. Die beiden zusätzlichen N-terminalen
Reste gehören nicht zum Fit. Es wird eine eigentliche Rotation mit positiver
Determinante verwendet; dieselbe Transformation gilt anschließend für alle
Atome. Der Ligand ist kein Fit-Ziel.

Die Protein-Cα-Abweichung beträgt **0,258 Å**. Der Schwerpunkt der 15
Ligandenatome liegt nach genau diesem Fit **0,647 Å** vom Schwerpunkt des
experimentellen Ibuprofens entfernt. Das belegt eine räumliche Nähe zur
Referenztasche, aber keine stereochemisch richtige S-Ibuprofen-Pose.

Ein Vergleichswert, der die entgegengesetzte Händigkeit bei der Atomzuordnung
ignoriert, darf nicht als erfolgreicher stereochemisch zulässiger
S-Ibuprofen-RMSD ausgegeben werden.

Zur Diagnose wurde dieser Unterschied ausdrücklich quantifiziert: Wenn die
R/S-Differenz beim Graphvergleich ignoriert wird, beträgt der kleinste
geometrische RMSD **0,806 Å** über acht Symmetrie-/Carboxylatresonanz-Abbildungen.
Es wurde auch dafür kein zusätzlicher Ligandenfit vorgenommen. Der Wert
illustriert, warum eine kleine Koordinatenabweichung allein den Stereofehler
übersehen würde. Die zulässige, Chiralität respektierende Abbildungsmenge ist
leer; im fachlichen Prüfbericht bleibt ihr RMSD daher `null`.

Das Häm liegt nach derselben Proteintransformation ebenfalls nahe an der
Referenz: **0,505 Å RMSD** für 43 anhand ihrer CCD-Namen zugeordnete Schweratome,
**0,220 Å** Positionsabweichung des Eisens. Fe–His-NE2 (ausdrücklich
`auth A389`, Inputposition 357) liegt bei **2,162 Å** gegenüber **2,119 Å** in
der Referenz. Diese Koordinationsgeometrie wird nicht als gewöhnlicher
sterischer Konflikt behandelt; ein Eisenoxidationszustand wird nicht abgeleitet.

Der kürzeste Ibuprofen–Protein-Schweratomabstand beträgt **2,751 Å**.
In der begrenzten Distanzprüfung treten keine Ligand–Protein-Schweratompaare
unter 2,0 Å und keine Überlappungsflags über 0,4 Å auf. Das ist keine umfassende
energetische oder allatomare Geometriefreigabe. Atomzuordnungen, Transformation,
Kontakte und Detailwerte stehen in [scientific-review.json](scientific-review.json).

| Originale Konfidenzangabe / Auswertung | Wert | Bedeutung und Grenze |
| --- | ---: | --- |
| `confidence_score` | 0,95083 | Aggregierter Modellscore; keine 95-%-Wahrscheinlichkeit einer chemisch richtigen Pose |
| `complex_plddt` | 0,98062 | Hohe globale lokale Modellkonfidenz; stark vom großen Protein beeinflusst |
| Mittlerer pLDDT, Protein A | 0,98464 | Aus den 551 Protein-Tokens der Originaldatei |
| Mittlerer pLDDT, Ibuprofen L | 0,88718 | Aus 15 Ligandentokens; keine Stereochemiegarantie |
| Mittlerer pLDDT, Häm H | 0,96172 | Aus 43 Hämtokens |
| `ligand_iptm` | 0,83166 | Gemeinsame Protein–Nichtpolymer-Auswertung; umfasst Ibuprofen und Häm |

Die Werte sind hier auf der originalen Skala 0–1 angegeben. Der gepinnte
Boltz-Code bildet `confidence_score` aus 0,8 × `complex_plddt` + 0,2 × `iptm`.
Das Feld `ligand_iptm` ist in diesem Drei-Ketten-System kein ausschließlich
Ibuprofen-bezogener Wert. Die paarweisen ipTM-Angaben sind im Code gerichtet;
für Protein/Ibuprofen stehen 0,47121 und 0,84074 in den beiden Richtungen.
Ihre Asymmetrie wird nicht durch Auswahl des höheren Werts oder durch eine
unbegründete Mittelung entfernt. [4]

Zusätzlich bleibt dieser Einzelpilot wegen möglicher Trainingsdatenexposition
von 4PH9 ein Lehr- und Plausibilitätsbeispiel, kein unabhängiger Benchmark.
Monomer- und Protonierungsannahmen sowie der Unterschied zwischen einer
Strukturvorhersage und experimentellen Aussagen zu Hemmung, Selektivität oder
Nebenwirkungen bleiben erhalten.

## 6. Konsequenz für die Weiterentwicklung

Die funktionierende Colab-Startstrecke und der technisch vollständige Lauf
sind gesichert. Die Fehlerkorrektur am Validator wird getrennt von einer
Verbesserung der Modellpose versioniert. Die Lern-App verwendet weiterhin
ihre geprüfte experimentelle Referenz.

Für einen gezielten Folgelauf muss die bereits erklärte S-Stereochemie
zusätzlich in der erzeugten Geometrie überprüft werden. Ein möglicher Ansatz
ist die vom gepinnten Boltz-Code vorgesehene physikalische Unterstützung mit
`--use_potentials`. Das verändert den Berechnungsweg und muss vor einem neuen
Lauf als eigene Variante dokumentiert werden. Es ist keine Zusage korrekter
Stereochemie und kann mehr GPU-Speicher und Rechenzeit benötigen. [5]

Der konkrete gepinnte Code verwendet bei diesem Flag standardmäßig drei
interne Partikel und zusätzliche Gradientenschritte. Die vorhandene Einstellung
`--max_parallel_samples 1` garantiert in diesem Codepfad keine Verarbeitung
nur eines Partikels zur selben Zeit. Deshalb wird die beobachtete T4-Lauffähigkeit
des ersten Versuchs nicht als Zusage für einen solchen Folgelauf ausgegeben.

Ein kontrollierter Vergleich sollte das bereits erhaltene MSA wiederverwenden,
die daraus abgeleitete Eingabe und ihre Prüfsumme getrennt festhalten und die
übrigen festgelegten Parameter beibehalten. Die neue Pose erhält erneut eine
Koordinaten-, Chiralitäts- und Geometrieprüfung. Die aktuelle Pose wird weder
still gespiegelt noch durch Umbenennung von Atomen als S ausgegeben.
Als Ausgangspunkt ist die unveränderte archivierte `msa/input_0.csv` vorgesehen;
der gepinnte Code unterstützt diese Eingabe. Server-Neuberechnung und daraus
entstehende zusätzliche Änderungen am Alignment entfallen in diesem Folgeplan.

**Aktuell ist kein erneuter Lauf durch den Autor nötig.** Zuerst wird der
begrenzte Folgeschritt auf Basis dieser Befunde festgelegt.

## 7. Nachprüfung reproduzieren

Die Original-ZIP-Datei zunächst mit geprüften Pfaden in einen eigenen Ordner
entpacken. In der COX-Referenzumgebung mit den Paketen aus
`requirements-data.txt`:

```bash
python scripts/validate_pilot_run.py /pfad/zur/originalrueckgabe \
  --output /pfad/ausserhalb/technical-validation.json

python scripts/reproduce_pilot_20261202_stereochemistry.py \
  --run-directory /pfad/zur/originalrueckgabe \
  --output /pfad/ausserhalb/independent-stereochemistry.json

python scripts/review_pilot_20261202.py \
  --run-directory /pfad/zur/originalrueckgabe \
  --repository /pfad/zum/COX_LAB \
  --output-dir /pfad/ausserhalb/scientific-review

python -m unittest discover -s tests -p test_pilot_run.py -v
```

Die beiden wissenschaftlichen Skripte reproduzieren ausdrücklich den Befund
dieses festen Originalpiloten; sie sind keine allgemeinen Freigabeautomaten
für künftige Posen.
Die separate technische Nachprüfung ergibt Exitcode 0 bei weiterhin gesperrter
Ergebnis-/Appfreigabe. Die vorliegende fachliche Nachprüfung dokumentiert den
zusätzlichen Sperrgrund der falschen Ligandenkonfiguration.

## Primärquellen und Belege

1. NumPy: [numpy.load und Objektarrays](https://numpy.org/doc/stable/reference/generated/numpy.load.html).
2. Boltz, festgelegter Commit: [StructureV2 und Speicherung optionaler Felder](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/data/types.py).
3. RDKit: [3D-Stereochemiezuordnung](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolops.html) und [CIP-Zuordnung](https://www.rdkit.org/docs/source/rdkit.Chem.rdCIPLabeler.html).
4. Boltz, festgelegter Commit: [Vorhersagedokumentation](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/docs/prediction.md), [Scores im Boltz-2-Modell](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/models/boltz2.py) und [Konfidenzaggregation](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/layers/confidence_utils.py).

5. Boltz, festgelegter Commit: [CLI und Steering-Parameter](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/main.py), [Chiralitäts- und weitere Potentiale](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/potentials/potentials.py) und [Diffusionscode/Partikelaufteilung](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/src/boltz/model/modules/diffusionv2.py).

Alle laufbezogenen Zahlen wurden aus der oben identifizierten Originalrückgabe
berechnet. Das Originalarchiv bleibt der Ausgangsbeleg; neue Berichte und
Analysecodes ändern dessen Inhalt nicht.
