# COX-1 / S-Ibuprofen: Ergebnis und Unterrichtsentscheidung

**Lauf:** `20261203T105057Z-73451450` · **Prüfung:** 3. Dezember 2026

## Hauptbefund

**Der Lauf ist verwertbar.** Die vorgegebene S-Konfiguration von Ibuprofen ist
erhalten. Nach Ausrichtung der Proteine liegt der Ligand nahe an der
experimentellen Bindepose in **1EQG, Kette A**. Der Pose-RMSD über alle
**15 Nichtwasserstoffatome beträgt 0,624 Å**. Die begrenzte Geometrieprüfung fand
keine groben Bindungslängenfehler oder schweren Überschneidungen mit dem Protein.

Dabei gilt eine wesentliche Einschränkung: **Berechnet wurde Maus-COX-1;
die experimentelle Vergleichsstruktur stammt vom Schaf.** Der Wert beschreibt
deshalb die Übereinstimmung mit einem homologen Enzym. Er ist kein isolierter
KI-Fehler am identischen Protein und darf nicht als Rangliste mit dem
Maus-COX-2/Ibuprofen-Wert verglichen werden.

Die fachliche Entscheidung gilt für diesen **gekennzeichneten räumlichen
Lernvergleich**. Für dieses Ziel ist **kein weiterer COX-1/Ibuprofen-Lauf nötig**.
Die Integration in die spätere COX-1/COX-2-Station und ihre Autorensichtprüfung
folgen getrennt. In der vorbereiteten Matrix bleibt nur **COX-1/Celecoxib** offen.

## Was ist geprüft?

| Prüfgröße | Befund |
| --- | --- |
| Technische Vollständigkeit | Erneut bestanden; feste Eingaben, MSA, Software-/Gewichtsidentitäten, GPU-Nachweis und vollständige Dateiprüfsummen |
| Molekülidentität | S-Ibuprofen-Carboxylat, 15 Nichtwasserstoffatome, 15 Bindungen, Gesamtladung −1 |
| Stereochemie | S aus den unveränderten Vorhersagekoordinaten bestimmt; zwei Zuordnungswege stimmen überein |
| Proteinvergleich | 548 homologe Cα-Positionen; 490 identische Reste und 58 Unterschiede zwischen Maus und Schaf |
| Protein-Cα-RMSD zu 1EQG-A | 0,570 Å |
| Ibuprofen-Pose-RMSD zu 1EQG-A | **0,624 Å**, ohne Nachfit des Liganden |
| Abstand der Ligandenschwerpunkte | 0,420 Å |
| Kürzester Ligand–Protein-Schweratomabstand | 2,633 Å |
| Ligand–Protein-Schweratomabstände unter 2 Å | Keine |
| Reine Vorhersagedauer laut Log | Etwa 7 Minuten 20 Sekunden auf Tesla T4 |

Die vollständigen Zahlen und Atomzuordnungen stehen in
[scientific-review.json](scientific-review.json). Die wiederholten technischen
und chemischen Prüfungen stehen in
[technical-validation-rechecked.json](technical-validation-rechecked.json) und
[pose-check-rechecked.json](pose-check-rechecked.json).

## Wie belastbar ist der experimentelle Vergleich?

[RCSB PDB 1EQG](https://www.rcsb.org/structure/1EQG) beschreibt **Schaf-COX-1
mit Ibuprofen**, experimentell bestimmt durch Röntgenstrukturanalyse mit
**2,61 Å Auflösung**. Die Struktur enthält zwei Protein-/Ibuprofen-Kopien A und B.
Die alphabetisch erste Kopie **A** ist die Hauptreferenz; sie wurde nicht nach
dem kleinsten Lagefehler ausgewählt. Die zweite Kopie liefert eine zusätzliche
Kontrolle:

| Experimentelle Kopie | Protein-Cα-RMSD | Ibuprofen-Pose-RMSD |
| --- | ---: | ---: |
| **A, Hauptreferenz** | 0,570 Å | **0,624 Å** |
| B | 0,556 Å | 0,626 Å |

Die ähnliche Ligandenabweichung zu beiden experimentellen Kopien spricht dafür,
dass der Hauptbefund nicht von der Auswahl einer besonders günstigen Kopie
abhängt. Die beiden Werte teilen jedoch dieselbe Vorhersage und sind keine
unabhängigen KI-Wiederholungen.

### Sequenzzuordnung vor der räumlichen Ausrichtung

Die Eingabe umfasst **Maus-UniProt P22437, Positionen 37–584**, ohne
Expressionsanhang. Die experimentell hinterlegte Sequenz von Schaf-COX-1
entspricht **P05979, Positionen 20–599**. Die Zuordnung wurde mit BLOSUM62,
festgelegten Strafen für innere Lücken und freien Endlücken ermittelt, um die
unterschiedlichen Konstruktlängen zu berücksichtigen. Es gibt genau eine
optimale Zuordnung: Inputpositionen 1–548 entsprechen `1EQG label_seq_id`
15–562. **490 von 548 Resten sind identisch (89,4 %).**

Alle 548 entsprechenden Cα-Atome gehen in denselben starren Proteinfit ein,
auch an Positionen mit unterschiedlichen Aminosäuren. Es gibt keine Auswahl
besonders gut passender Taschenreste, keine Ausreißerentfernung und keinen
nachträglichen Ligandenfit. Eine Rotation mit Determinante +1 und eine
Translation werden unverändert auf alle Vorhersageatome angewandt. Spiegelung,
Skalierung und geometrische Reparatur sind ausgeschlossen.

Die Ligandenatome werden über **acht chemisch zulässige Zuordnungen** verglichen.
Dabei bleiben die S-Konfiguration und die äquivalenten Atome berücksichtigt.
Der neutrale IBP-Dictionary-Graph wird nur in einer Vergleichskopie zur
Carboxylatform normalisiert; beide Resonanzformen werden berücksichtigt.
Experimentelle Koordinaten und Originaldateien bleiben unverändert. Dieses
Vorgehen bestimmt keine experimentelle Protonierung und simuliert keinen pH-Wert.

## Anschauliche Kontakte an der Carboxylatgruppe

Die Tabelle verwendet die in der COX-Literatur üblichen Bezeichnungen. Für diese
Referenz stimmen sie mit den `auth`-Nummern in 1EQG überein. Die tatsächlichen
Maus-UniProt-Positionen sind ausdrücklich angeführt.

| Kontakt | KI-Modell | Experiment 1EQG-A | Maus-UniProt / Inputposition |
| --- | ---: | ---: | --- |
| Arg120-NH2 ··· Carboxyl-O | 2,633 Å | 2,910 Å | P22437 Arg122 / Input 86 |
| Tyr355-OH ··· dasselbe Carboxyl-O | 2,679 Å | 2,783 Å | P22437 Tyr357 / Input 321 |
| Arg120-NE ··· zweites Carboxyl-O | 3,215 Å | 2,835 Å | P22437 Arg122 / Input 86 |

Die Zuordnung entspricht durchgehend der chemisch gültigen Zuordnung des
Posevergleichs: experimentelles O1 → KI-O19, experimentelles O2 → KI-O18.
Die JSON-Auswertung enthält alle experimentellen N/O/S-Kontakte bis 3,5 Å samt
ihren entsprechenden KI-Abständen. Sie wurden nicht nach günstiger
Übereinstimmung ausgewählt.

Die beiden markanten Kontakte zu Arginin und Tyrosin sind gut nachvollziehbar,
aber die Abstände stimmen nicht exakt überein. Ein kleinerer Abstand ist auch
nicht automatisch eine stärkere oder bessere Bindung. Abstände allein
bestimmen weder Wasserstoffbrückenenergien noch Hemmwirkung oder Selektivität.

### Häm bleibt eine Modellgrenze

Der Fe–Histidin-NE2-Abstand beträgt im KI-Modell **2,857 Å**, in 1EQG-A
**2,378 Å**. Gemeint ist der historische His388: Input 354 / Maus-P22437 390 /
1EQG `auth` 388 / Schaf-P05979 387.

Der Häm-RMSD über 43 gleichnamige Nichtwasserstoffatome liegt bei 0,396 Å.
Trotz dieser guten Gesamtübereinstimmung liegt das Eisen im Modell weiter
außerhalb der Ebene der vier Porphyrin-N-Atome: **0,434 Å statt 0,040 Å**.
Das Modell bleibt unverändert. Für Aussagen über die Eisenkoordination wird
die experimentelle Struktur herangezogen.

## Konsequenz für die spätere COX-1/COX-2-Lernstation

Die Mausmodelle können in der geplanten Matrix einheitlich gegenübergestellt
werden. Ihre experimentellen Referenzen müssen jeweils mit Organismus und
Konstrukt gekennzeichnet bleiben. Der hier erhaltene Wert von 0,624 Å ist
**kein Beweis für eine bessere KI-Vorhersage als bei COX-2** und kein Maß dafür,
welches Enzym Ibuprofen stärker bindet oder hemmt.

Ein konkreter Sequenzbefund ist für die weitere Beschriftung wichtig:
**Die dem historischen His513 entsprechende Position ist in dieser
Maus-COX-1-Sequenz Gln515 (Input 479), in Schaf-1EQG dagegen His513.**
Die häufig verwendete Gegenüberstellung „COX-1 His513 / COX-2 Arg513“ darf daher
nicht ungeprüft auf unsere Mausdaten übertragen werden. Das bekannte
Isoleucin/Valin-Beispiel und weitere Taschenpositionen müssen ebenfalls anhand
der tatsächlich verwendeten Sequenzen beschriftet werden.

Die Rechnung verwendet die festgelegte Geometrieunterstützung
`--use_potentials`, jedoch keine experimentellen Ligandenkoordinaten,
Strukturvorlagen oder Taschen-/Kontaktvorgaben. Berechnet wurde ein einzelnes
Protomer mit einem Ibuprofen und einem Häm. Zweites Protomer, Kristallwasser,
Glykane und Detergenzien der experimentellen Präparation fehlen.

Das mittlere Liganden-pLDDT liegt bei 0,863. Die mittleren PAE-Werte zwischen
Referenztaschenresten und Ligand betragen richtungsabhängig 9,38 und 14,24 Å.
Dies sind interne Modellgrößen, keine direkt gemessenen Lagefehler oder
Bindungsstärken. Eine mögliche Trainingsexposition gegenüber der historischen
Referenz ist ungeklärt; der Vergleich ist kein unabhängiger Benchmark.

### Kompakter Text für SchülerInnen

> Die KI hat die richtige S-Form von Ibuprofen erhalten und eine Bindungslage
> vorhergesagt, die gut zum experimentellen Strukturmodell passt. Die wichtigen
> Kontakte zu Arginin und Tyrosin sind wiederzuerkennen. Allerdings vergleichen
> wir hier das Enzym der Maus mit dem sehr ähnlichen Enzym des Schafs. Kleine
> Unterschiede können deshalb mehrere Ursachen haben. Aus einem gut passenden
> Bild können wir außerdem noch nicht ablesen, wie stark Ibuprofen ein Enzym
> hemmt oder welches der beiden COX-Enzyme es bevorzugt.

## Quellen, Originalbelege und Reproduktion

Die [Originalvorhersage](source/input_model_0.cif), das
[Original-Laufmanifest](source/run-manifest.json) und weitere kleine Belege
liegen unverändert unter `source/`. Die [experimentelle Referenz](source/1EQG.cif.gz)
ist verlustfrei komprimiert. [review-provenance.json](review-provenance.json)
dokumentiert Hashes, Kopierpfade und zusätzliche Kontrollen.

- Rückgabearchiv SHA-256: `f10cfe6ab3a3bedc3bdd59245cfb0271c5732b36d96689a85c426146d1b48857`
- Entpackte 1EQG-Datei SHA-256: `e2f6b5f129c2640af1fd20fb431a6b2b90387bb8df3b7dc90709fe84f85186e6`
- Referenz: [RCSB-Dateidienst](https://files.rcsb.org/download/1EQG.cif), abgerufen am 3. Dezember 2026.
- Primärpublikation: Selinsky et al., *Biochemistry* 40, 5172–5180 (2001), [DOI 10.1021/bi010045s](https://doi.org/10.1021/bi010045s).

Die Original-Statusfelder bleiben erhalten. Die nachträgliche, auf den
Lernvergleich begrenzte Entscheidung steht in diesem Bericht und in
`scientific-review.json`.

Nach sicherem Entpacken des vollständigen Rückgabearchivs lässt sich die
Auswertung mit NumPy, Biopython und RDKit reproduzieren:

```bash
python scripts/review_cox1_ibuprofen_20261203.py \
  --run-directory /pfad/zum/entpackten/original \
  --reference-cif docs/matrix-runs/20261203T105057Z-73451450/source/1EQG.cif.gz \
  --repository . --output-dir /pfad/zur/auswertung
```

Die Auswertung öffnet keine Rückgabe-Pickles. NPZ-Dateien werden ausschließlich
mit `allow_pickle=False` und benannten typisierten Feldern gelesen. Die Originale
wurden nach der Prüfung mit sämtlichen Archivdateien byteweise verglichen.
Auswertungen mit der unkomprimierten und der komprimierten Referenz sind
byteidentisch. Ein zusätzlicher Biopython-Superimposer bestätigt den Proteinfit;
RDKit `CalcRMS` bestätigt beide Pose-RMSD-Werte ohne Veränderung der Koordinaten.
Diese und weitere Quellen-/Stereoprüfungen sind in fünf gezielten Tests
unter `tests/test_cox1_ibuprofen_review.py` festgehalten.
