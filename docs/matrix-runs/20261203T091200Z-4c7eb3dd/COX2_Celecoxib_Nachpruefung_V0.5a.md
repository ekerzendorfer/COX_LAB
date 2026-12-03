# COX-2 / Celecoxib: Ergebnis und Unterrichtsentscheidung

**Lauf:** `20261203T091200Z-4c7eb3dd` · **Prüfung:** 3. Dezember 2026

## Hauptbefund

**Der Lauf ist verwertbar.** Das vorhergesagte Celecoxib liegt nach dem
Proteinvergleich nahe an der experimentellen Bindungslage in **3LN1, Kette A**.
Der Pose-RMSD über alle **26 Schweratome beträgt 0,523 Å**. Molekülgraph und
neutrale Modellform entsprechen der vorgegebenen Eingabe. Die begrenzte
Geometrieprüfung fand keine groben Bindungslängenfehler oder schweren
Ligand–Protein-Überschneidungen.

Die Unterrichtsfreigabe gilt für den **gekennzeichneten räumlichen Vergleich der
Celecoxibpose**. Einzelne lokale Kontakte und die Häm-Koordination weichen ab.
Das Modell wird deshalb nicht als vollständig experimentgetreuer Komplex oder
als Nachweis einer Hemmwirkung freigegeben. Die Integration in die App und die
Autorensichtprüfung folgen getrennt. Für dieses Lernziel ist **kein weiterer
COX-2/Celecoxib-Lauf nötig**.

## Was ist geprüft?

| Prüfgröße | Befund |
| --- | --- |
| Technische Vollständigkeit | Unabhängig erneut bestanden; unveränderte Eingaben, MSA, Software-/Gewichtsidentitäten und Dateiprüfsummen |
| Celecoxib-Identität | 26 Schweratome, 28 Bindungen, neutrale Form, korrekter Graph |
| S/R-Prüfung | Nicht anwendbar: Celecoxib besitzt im festgelegten Graphen kein tetraedrisches Stereozentrum |
| Protein-Cα-RMSD zu 3LN1-A | 0,315 Å, über 549 identische natürliche Reste |
| Celecoxib-Pose-RMSD zu 3LN1-A | **0,523 Å**, ohne Nachfit des Liganden |
| Abstand der Ligandenschwerpunkte | 0,136 Å |
| Kürzester Ligand–Protein-Schweratomabstand | 2,746 Å |
| Grobe Ligand–Protein-Überlappungen unter 2 Å | Keine |
| Reine Vorhersagedauer laut Log | Etwa 8 Minuten 38 Sekunden |

Die genauen Berechnungen und Atomzuordnungen stehen in
[scientific-review.json](scientific-review.json). Die wiederholten technischen
und chemischen Prüfungen stehen in
[technical-validation-rechecked.json](technical-validation-rechecked.json) und
[pose-check-rechecked.json](pose-check-rechecked.json).

## Vergleich mit einer passenden experimentellen Struktur

[RCSB PDB 3LN1](https://www.rcsb.org/structure/3LN1) beschreibt den Komplex von
Celecoxib mit **Maus-COX-2** aus einer Röntgenstrukturanalyse mit **2,40 Å
Auflösung**. Die Ablage enthält vier Protein-/Celecoxib-Kopien A–D. Die
Hauptreferenz ist die alphabetisch erste Kopie **A**. Sie wurde nicht nach dem
kleinsten Fehler ausgewählt. Alle vier Kopien werden zusätzlich ausgewertet:

| Experimentelle Kopie | Protein-Cα-RMSD | Celecoxib-Pose-RMSD |
| --- | ---: | ---: |
| **A, Hauptreferenz** | 0,315 Å | **0,523 Å** |
| B | 0,318 Å | 0,333 Å |
| C | 0,314 Å | 0,778 Å |
| D | 0,322 Å | 0,391 Å |

Die Unterschiede zwischen den experimentellen Kopien gehören zum Ergebnis.
Auch ein experimentelles Strukturmodell liefert keine für alle Moleküle
identische, unveränderliche Momentaufnahme. Die hier angegebenen RMSD-Werte
beschreiben die Übereinstimmung mit diesen konkreten Modellen; sie sind keine
allgemeine Genauigkeitsgarantie der KI und kein Vergleich der Wirkstärke mit
Ibuprofen.

### Wie wurde überlagert?

Die natürliche Sequenz wird vor der Betrachtung der Koordinaten zugeordnet:
**UniProt Q05769, Positionen 20–568**, ergibt 549 identische Aminosäuren.
Die Vorhersage verwendet davor zwei HH-Expressionstag-Reste; diese werden
ausgeschlossen. Das experimentell hinterlegte Konstrukt umfasst Positionen
18–604, beobachtete Koordinaten liegen hier für 18–569 vor. Die gemeinsame
Auswahl entspricht in beiden Datensätzen den Positionen `label_seq_id` 3–551.
Diese Übereinstimmung wurde anhand der Sequenz und der natürlichen Nummerierung
geprüft; bloß gleiche Positionsnummern wurden nicht vorausgesetzt.

Ein starrer Kabsch-Fit der Cα-Atome bestimmt genau eine Rotation und Translation
pro experimenteller Kopie. Dieselbe Transformation wird auf **alle**
Vorhersageatome angewandt. Es gibt keine Spiegelung, Skalierung,
Ausreißerentfernung, nachträgliche Optimierung oder gesonderte Anpassung des
Liganden. Die Celecoxib-Atomzuordnung berücksichtigt **48 zulässige chemische
Symmetrien**, beispielsweise äquivalente Fluoratome. Der unabhängig archivierte
CCD-Graph und der tatsächliche Parsergraph stimmen überein.

## Gute Gesamtpose bedeutet nicht: jeder Kontakt stimmt

Einige anschauliche Abstände an der Sulfonamidgruppe zeigen die verbleibenden
Unterschiede. Die Tabelle verwendet historisch übliche COX-Bezeichnungen;
abweichende Originalnummern sind ausdrücklich angegeben.

| Atomkontakt | KI-Modell | Experiment 3LN1-A |
| --- | ---: | ---: |
| Sulfonamid-N ··· Ser353, Rückgrat-O (3LN1 auth A339) | 2,769 Å | 2,956 Å |
| Sulfonamid-O ··· His90-NE2 (3LN1 auth A75) | **4,116 Å** | **2,974 Å** |
| Sulfonamid-O ··· Arg513-NH1 (3LN1 auth A499) | 3,513 Å | 3,345 Å |

Die Atome sind über dieselbe chemisch gültige Zuordnung wie im Posevergleich
verbunden. Besonders am Histidin ist der Abstand deutlich größer. Aus der guten
Gesamtübereinstimmung darf deshalb nicht folgen, dass die KI alle lokalen
Wechselwirkungen korrekt dargestellt hat. Abstände allein beweisen außerdem
keine Wasserstoffbrücken, Bindungsenergie oder Hemmung. Der volle Bericht
enthält alle experimentellen N/O/S-Kontakte bis 3,5 Å samt dem entsprechenden
Abstand in der Vorhersage, ohne Auswahl nach besonders günstiger KI-Übereinstimmung.

### Häm bleibt eine erkennbare Modellgrenze

Der Eisen–Histidin-NE2-Abstand beträgt im neuen Modell **2,840 Å**, in 3LN1-A
**2,052 Å**. Gemeint ist Histidin an Inputposition 357 / UniProtposition 374 /
3LN1 auth A374; dies entspricht dem historischen His388 und der
`atom_site`-Nummer auth A389 in der bisherigen 4PH9-Referenz.

Die Eisenkoordination ist damit erneut nicht experimentgetreu. Der Häm-RMSD
über 43 anhand ihrer CCD-Namen zugeordnete Schweratome beträgt 1,010 Å. Das Eisen
liegt außerdem weiter außerhalb der Ebene der vier Porphyrin-N-Atome
(0,413 Å gegenüber 0,114 Å). Die vier Fe–N-Abstände im vorhergesagten Porphyrin
liegen bei 2,033–2,073 Å.

Häm darf mit diesem Hinweis als Bestandteil des unveränderten Modells sichtbar
bleiben. Für eine konkrete Aussage zur Eisenkoordination wird das experimentelle
Modell herangezogen. Das Eisen wird nicht manuell verschoben, um das Modell
nachträglich passender aussehen zu lassen.

## Einordnung für COX-LAB

Der Lauf verwendet die vorbereiteten Eingaben und dieselbe Geometrieunterstützung
wie der erfolgreiche zweite Ibuprofen-Lauf. Experimentelle Ligandenkoordinaten,
Taschenvorgaben oder Strukturvorlagen wurden nicht als Lösung übergeben.
Vorhergesagt wurde ein einzelnes Protomer mit einem Celecoxib und einem Häm.
Das zweite Protomer, Kristallwasser und Glykane sind nicht enthalten.

Das mittlere Liganden-pLDDT beträgt 0,932. Die mittleren PAE-Werte zwischen
Referenztaschenresten und Ligand betragen richtungsabhängig 9,49 beziehungsweise
14,07 Å. Dies sind interne Modellgrößen, keine direkt gemessenen Lagefehler oder
Bindungsstärken. Eine gute Übereinstimmung mit dieser historischen Referenz
ersetzt keine unabhängige Validierung; mögliche Trainingsexposition ist ungeklärt.

**Für die Weiterarbeit:** Der Celecoxib-Datensatz ist für die spätere
COX-1/COX-2-Vergleichsstation verfügbar. Die beiden COX-1-Läufe bleiben offen.
V0.4d mit dem Vergleich der beiden Ibuprofen-Läufe und dem Experiment kann
unabhängig davon umgesetzt werden. Eine Behauptung über Selektivität wird weder
aus diesem einzelnen Modell noch aus einem Vergleich der RMSD-Werte abgeleitet.

### Kompakter Text für SchülerInnen

> Die KI hat Celecoxib fast an dieselbe Stelle gesetzt wie im experimentellen
> Strukturmodell. Das ist ein gutes Ergebnis. Trotzdem stimmen nicht alle
> Abstände zu den Aminosäuren überein. Eine passende Gesamtform bedeutet also
> noch nicht, dass jede Wechselwirkung richtig beschrieben ist. Ob ein Wirkstoff
> ein Enzym stark hemmt oder bevorzugt an COX-2 wirkt, braucht zusätzliche
> experimentelle Untersuchungen.

## Quellen, Unverändertheit und Reproduktion

Die [Originalvorhersage](source/input_model_0.cif), das
[Original-Laufmanifest](source/run-manifest.json) und die übrigen kleinen
Originalbelege liegen unverändert unter `source/`. Das hochgeladene vollständige
Rückgabearchiv hat SHA-256
`078bdc9652dc3268f8082c329cbe3cc1ae5bb713e3c22e95435d6285efca78a4`.
Die [experimentellen Originalkoordinaten](source/3LN1.cif.gz) sind verlustfrei
komprimiert; die entpackte Datei hat SHA-256
`6e47073d8cc0fd0478265f4136d6310c1ed560ecc11d2117129c58ec6c5a7b30`.
Die Quelle ist [RCSB-Dateidienst](https://files.rcsb.org/download/3LN1.cif),
abgerufen am 3. Dezember 2026. Weitere Identitäten und Kopierpfade dokumentiert
[review-provenance.json](review-provenance.json).

Die Original-Statusfelder bleiben erhalten. Die nachträgliche und auf den
Lernvergleich begrenzte Entscheidung steht in diesem Bericht und in
`scientific-review.json`.

Nach sicherem Entpacken des vollständigen Rückgabearchivs lässt sich die
Auswertung mit NumPy, Biopython und RDKit reproduzieren:

```bash
python scripts/review_matrix_20261203.py \
  --run-directory /pfad/zum/entpackten/original \
  --reference-cif docs/matrix-runs/20261203T091200Z-4c7eb3dd/source/3LN1.cif.gz \
  --repository . --output-dir /pfad/zur/auswertung
```

Die Auswertung öffnet keine Rückgabe-Pickles. NPZ-Dateien werden ausschließlich
mit `allow_pickle=False` und benannten typisierten Feldern gelesen. Die Originale
wurden nach der Prüfung mit sämtlichen Archivdateien byteweise verglichen und
stimmen unverändert überein.
