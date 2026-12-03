# Zweiter COX-Boltz-2-Pilot: Ergebnis und Unterrichtsentscheidung

**Lauf:** `20261203T080559Z-02e182a1` · **Prüfung:** 3. Dezember 2026

## Hauptbefund

**Der zweite Lauf ist für den gekennzeichneten Unterrichtsvergleich verwertbar.**
Die vorgegebene **S-Konfiguration ist diesmal erhalten**. Nach dem vorher
festgelegten Proteinfit beträgt der stereochemisch zulässige Ibuprofen-Pose-RMSD
**0,715 Å** gegenüber der experimentellen Referenz 4PH9. Der erste Lauf hatte
R- statt S-Geometrie geliefert.

Damit wurde der wesentliche chemische Fehler behoben und eine der Referenz nahe
Bindungslage erhalten. Nicht jeder Einzelwert ist verbessert. Insbesondere die
Eisen–Histidin-Koordination des Häm-Modells weicht im zweiten Lauf deutlicher ab.
Der Datensatz eignet sich für den Vergleich der Ibuprofenpose; er wird nicht als
fehlerfreie Darstellung des gesamten katalytischen Komplexes freigegeben.

## Vergleich beider Versuche

| Prüfgröße | Lauf 1 | Lauf 2 |
| --- | ---: | ---: |
| Tatsächliche Ibuprofen-Konfiguration | **R, widerspricht der S-Eingabe** | **S, entspricht der Eingabe** |
| Protein-Cα-RMSD, unveränderte 549 Paare | 0,258 Å | 0,288 Å |
| Regulärer S-Ibuprofen-Pose-RMSD, 15 Schweratome | **Nicht zulässig** | **0,715 Å** |
| Rein räumlicher Diagnose-RMSD bei ignorierter R/S-Differenz | 0,806 Å | 0,715 Å |
| Abstand der Ligandenschwerpunkte zur Referenz | 0,647 Å | 0,662 Å |
| Häm-Schweratom-RMSD, feste CCD-Atomnamen | 0,505 Å | 0,550 Å |
| Fe–His389-NE2; Referenz: 2,119 Å | 2,162 Å | 2,869 Å |

**Aus 0,806 → 0,715 Å wird keine prozentuale Verbesserung eines regulären
Docking-Scores abgeleitet.** Für Lauf 1 existiert wegen der falschen Händigkeit
keine zulässige S-Atomabbildung. Die beiden Diagnosewerte beschreiben lediglich
die räumliche Nähe unter ausdrücklich ignorierter R/S-Differenz.

## Wie wurde verglichen?

Das unveränderte Vergleichsprotokoll gibt 549 Cα-Paare vor (Inputpositionen
3–551; die beiden Expressionstag-Reste sind ausgeschlossen). Ein einziger
starrer Kabsch-Fit mit Determinante +1 bestimmt Rotation und Translation.
Dieselbe Transformation wird auf alle Vorhersageatome angewandt. Es gibt
keinen Ligandennachfit, keine Skalierung, Spiegelung oder Geometriekorrektur.

Die 15 Ligandenschweratome werden über den archivierten Parsergraphen,
typisierte NPZ-Bindungen und eindeutige Atomnamen zugeordnet. Die erneute
Händigkeitsbestimmung aus den originalen Vorhersagekoordinaten ergibt über
zwei RDKit-Verfahren S an `L:C32`; das vorzeichenbehaftete Volumen der drei
priorisierten Schweratomvektoren ist positiv. Für den Referenzvergleich
werden chemische Symmetrien und die äquivalenten Carboxylat-Sauerstoffe
berücksichtigt: Acht zulässige Abbildungen werden ausgewertet.
Die COOH-Wörterbuchform der Referenz wird ausschließlich zur
Schweratomkorrespondenz zu COO− normalisiert; die experimentelle Protonierung
wird dadurch nicht bestimmt.

## Kontakte und Geometrie

Die kurze Geometrieprüfung fand keine groben Bindungslängenfehler,
intramolekularen Überschneidungen oder schweren Ligand–Protein-Überlappungen.
Der kürzeste Ligand–Protein-Schweratomabstand beträgt **2,644 Å**.
Die zwei einfachen Van-der-Waals-Überlappungsflags betreffen kurze polare
Kontakte an Arg120 und Tyr355; daraus folgt kein harter sterischer Zusammenstoß.
Auch im Experiment gibt es einen kurzen polaren Kontakt.

Anschauliche Kontakte im neuen Modell sind O18–Arg120-NE **3,029 Å**,
O19–Arg120-NH2 **2,700 Å** und O19–Tyr355-OH **2,644 Å**. Die entsprechenden
Referenzabstände betragen 2,972 / 3,007 / 2,424 Å. Die historische Nummerierung
ist auf **auth A121 / Input89** und **auth A356 / Input324** abgebildet.
Abstände allein beweisen weder Wasserstoffbrücken noch eine Bindungsenergie.

### Verbleibende Häm-Grenze

Der Porphyrinring ist in ähnlichem Ausmaß gewölbt wie in der Referenz:
Der RMS-Abstand seiner 24 Ringatome zur jeweiligen besten Ebene beträgt
**0,155 Å** gegenüber **0,150 Å**. Die vier Fe–Porphyrin-N-Abstände liegen im
neuen Modell bei 2,044–2,077 Å. Allerdings liegt Fe weiter aus der Ebene der
vier N-Atome heraus (**0,417 Å** gegenüber **0,122 Å**), und der
Fe–His389-NE2-Abstand steigt auf **2,869 Å** gegenüber **2,119 Å** im Experiment.
Die vollständige Eisenkoordination ist damit nicht experimentgetreu.

Häm darf als Bestandteil der unveränderten Vorhersage mit diesem Hinweis
sichtbar bleiben. Für eine Unterrichtsaussage über seine Koordination wird die
experimentelle Referenz verwendet. Es wird keine Eisenoxidationsstufe aus
diesen Koordinaten abgeleitet. Das rechtfertigt keinen weiteren Ibuprofen-Lauf
für das aktuelle Lernziel und keine manuelle Verschiebung des Eisenatoms.

## Konfidenz und Laufbedingungen

Das mittlere Liganden-pLDDT beträgt **0,881**; die mittleren PAE-Werte zwischen
Referenztaschenresten und Ligand betragen **7,76 Å** beziehungsweise **13,17 Å**
in der Gegenrichtung. Diese Konfidenzen sind gegenüber Lauf 1 nicht verbessert.
Sie sind interne Modellgrößen und keine gemessenen Lagefehler oder
Bindungsstärken. Die beobachtete Nähe zu dieser einen Referenz ersetzt keine
allgemeine Validierung.

Der Lauf verwendete Tesla T4, Boltz 2.2.1 am festgelegten Quellstand,
denselben Seed, dasselbe Protein, denselben S-Ibuprofen-Input und dasselbe
archivierte MSA wie Lauf 1. Die typisierten MSA-Arrays stimmen exakt überein.
`use_potentials` war aktiv; experimentelle Ligandenkoordinaten,
Taschenvorgaben oder Strukturvorlagen wurden nicht als Lösung übergeben.
Die reine Vorhersage dauerte laut Log etwa **8 Minuten 7 Sekunden**.

Der Unterschied zwischen diesen zwei Einzelproben belegt keine allgemeine
Erfolgswahrscheinlichkeit der Zusatzhilfen. Ob die Referenz im
Trainingsmaterial vertreten war, ist ungeklärt. Das Ergebnis ist ein
retrospektives Lernbeispiel, kein unabhängiger Test unbekannter Zielstrukturen.
Der Monomeransatz enthält weder das zweite Protomer noch Kristallwasser
oder Glykane und erlaubt keine Aussage über Affinität, Hemmung oder Selektivität.

## Entscheidung für die Weiterarbeit

- **Für den gekennzeichneten Vergleich von Ibuprofenpose und Experiment geeignet.**
- Lauf 1 bleibt das ausdrücklich bezeichnete R-Fehlerbeispiel.
- Lauf 2 darf als geprüfte S-Ibuprofen-Vorhersage integriert werden;
  Autorensichtprüfung und technische Viewer-Integration bleiben eigene Schritte.
- Die zusätzliche Geometrieunterstützung wird für die nächsten drei
  Kombinationen beibehalten; eine allgemeine Verbesserung wird nicht versprochen.
- Die Häm-Abweichung wird dokumentiert. Sie löst keine weitere Suchserie nach
  einer optisch schöneren Gesamtstruktur aus.

## Belege und Reproduktion

Primärdaten sind das unveränderte Rückgabearchiv mit SHA-256
`1fd59305f7e0c4a8926a80d379ede39c7890d303167c353024aea742ed225858`, die
[Originalvorhersage](source/input_model_0.cif), das
[Original-Laufmanifest](source/run-manifest.json) und der vorhandene
[experimentelle 4PH9-Datensatz](../../../data/4ph9/0.2a/README.md).
Die Referenzquelle ist [RCSB PDB 4PH9](https://www.rcsb.org/structure/4PH9).

[scientific-review.json](scientific-review.json) enthält die vollständige
Atomzuordnung, Transformation, Kontaktlisten, Konfidenzen und Prüfsummen.
[technical-validation-rechecked.json](technical-validation-rechecked.json)
und [pose-check-rechecked.json](pose-check-rechecked.json) enthalten die
unabhängig wiederholten Prüfungen. Die unveränderten Original-Statusfelder
bleiben im Quellmanifest erhalten; die nachträgliche, auf den Lernvergleich
begrenzte Entscheidung steht in diesem Prüfbericht.

Reproduktion nach sicherem Entpacken des Rückgabearchivs:

```bash
python scripts/review_pilot_20261203.py \
  --run-directory /pfad/zum/entpackten/original \
  --repository . --output-dir /pfad/zur/auswertung
```

Es werden keine Rückgabe-Pickles ausgeführt. NPZ-Dateien werden ausschließlich
mit `allow_pickle=False` und benannten typisierten Feldern gelesen.
