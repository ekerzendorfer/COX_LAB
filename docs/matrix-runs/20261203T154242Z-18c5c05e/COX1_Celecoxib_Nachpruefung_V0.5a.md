# COX-1 / Celecoxib: Ergebnis und Unterrichtsentscheidung

**Lauf:** `20261203T154242Z-18c5c05e` · **Prüfung:** 3. Dezember 2026

## Hauptbefund

**Der letzte Lauf ist für unseren gekennzeichneten räumlichen Lernvergleich
verwertbar.** Celecoxib liegt nach Ausrichtung der Proteine in ähnlicher Lage
wie in der experimentellen Vergleichsstruktur **3KK6, Kette A**. Der Pose-RMSD
über alle **26 Nichtwasserstoffatome beträgt 0,810 Å**. Molekülidentität,
neutrale Ladung und der achirale Molekülgraph stimmen; die begrenzte
Geometrieprüfung findet keine groben Bindungslängenfehler oder Atompaare zum
Protein unter 2 Å.

**Die gute Gesamtpose bestätigt nicht jedes Detail der Bindungstasche.** Im
KI-Modell gibt es auffällig kurze Kontakte. Auch die experimentelle Referenz
enthält dokumentierte Geometrieauffälligkeiten. Beides bleibt sichtbar und wird
erklärt; weder Modell noch Referenz werden nachträglich passend gemacht.

Für das Lernziel ist **kein weiterer COX-1/Celecoxib-Lauf nötig**. Zusammen mit
den schon geprüften Kombinationen ist damit die vorbereitete Matrix aus
COX-1/COX-2 und Ibuprofen/Celecoxib vollständig gerechnet und fachlich für den
begrenzten Vergleich gesichtet. Die spätere Darstellung der Matrix in der App
und ihre Sichtprüfung sind eigene Arbeitsschritte.

## Ergebnis in Zahlen

| Prüfgröße | Befund |
| --- | --- |
| Technische Vollständigkeit | Erneut bestanden; alle 56 entpackten Dateien bytegleich zum Originalarchiv, feste Eingaben/MSA/Befehle/Software-/Gewichtsbelege überprüft |
| Molekülidentität | Neutrales Celecoxib: 26 Nichtwasserstoffatome, 28 Bindungen, keine tetraedrischen Stereozentren |
| Proteinvergleich | 548 homologe Cα-Paare; 490 identische Reste und 58 Unterschiede zwischen Eingabe und hinterlegter Referenzsequenz |
| Protein-Cα-RMSD zu 3KK6-A | 0,698 Å |
| Celecoxib-Pose-RMSD zu 3KK6-A | **0,810 Å**, ohne Nachfit des Liganden |
| Abstand der Ligandenschwerpunkte | 0,218 Å |
| Kürzester Ligand–Protein-Schweratomabstand | 2,476 Å; ein problematischer O···O-Kontakt, keine günstige Wasserstoffbrücke |
| Ligand–Protein-Schweratompaare unter 2 Å | Keine |
| Reine Vorhersagedauer laut Log | Etwa 7 Minuten 51 Sekunden auf Tesla T4 |
| Gesamter protokollierter Lauf | Etwa 9 Minuten 14 Sekunden |

RMSD ist eine quadratische Zusammenfassung der räumlichen Abweichungen aller
zugeordneten Ligandenatome. Der Wert bedeutet nicht, dass jedes einzelne Atom
genau 0,810 Å abweicht. Die vollständigen Zuordnungen und ungerundeten Werte
stehen in [scientific-review.json](scientific-review.json); technische und grobe
chemische Prüfungen sind in [technical-validation-rechecked.json](technical-validation-rechecked.json)
und [pose-check-rechecked.json](pose-check-rechecked.json) erhalten.

## Vergleichsgrundlage und faire Ausrichtung

[RCSB PDB 3KK6](https://www.rcsb.org/structure/3KK6) beschreibt Schaf-COX-1 mit
Celecoxib, bestimmt durch Röntgenstrukturanalyse bei **2,75 Å Auflösung**. Die
Struktur enthält zwei Protein-/Celecoxib-Kopien A und B. Die alphabetisch erste
Kopie A wurde vor dem Posevergleich als Hauptreferenz festgelegt. B dient als
zusätzlicher Vergleich und wurde nicht wegen eines günstigeren Ergebnisses
ausgewählt. Die CEL-Besetzungen in der unveränderten mmCIF-Datei betragen 1,0
für A und 0,5 für B; diese beiden experimentellen Modelle sind daher keine
gleichwertigen unabhängigen Wiederholungen.

| Experimentelle Kopie | Protein-Cα-RMSD | Celecoxib-Pose-RMSD |
| --- | ---: | ---: |
| **A, vorab festgelegte Hauptreferenz** | 0,698 Å | **0,810 Å** |
| B, zusätzlicher Vergleich | 0,672 Å | 0,755 Å |

Beide Vergleiche stützen die anschauliche Aussage einer ähnlichen Gesamtpose.
Die experimentelle Auflösung ist kein pauschaler Fehlerbalken für jedes Atom
und macht Abstände im Zehntelångström-Bereich nicht automatisch exakt.

### Spezies, Konstrukt und Nummerierung

Die Vorhersage verwendet **Maus-COX-1, UniProt P22437 Positionen 37–584**, ohne
Expressionsanhang. 3KK6 enthält je Kette 553 modellierte Aminosäuren mit
`label_seq_id` 1–553 und `auth_seq_id` 32–584.

Die Sequenzen wurden zuerst mit BLOSUM62, festen Strafen für innere Lücken und
freien Endlücken verglichen. Es gibt genau eine optimale Zuordnung:
Inputposition `p` entspricht 3KK6-`label` `p+3` beziehungsweise `auth` `p+34`.
Alle 548 entsprechenden Cα-Atome gehen in denselben starren Fit ein, auch an
Positionen mit unterschiedlichen Aminosäuren. Es gibt keine Auswahl besonders
gut passender Taschenreste und keine Ausreißerentfernung. Eine Rotation mit
Determinante +1 und eine Translation werden auf sämtliche Vorhersageatome
angewandt. Ligand und Häm werden nicht separat nachjustiert.

3KK6 enthält alternative Proteinlagen und Atome mit Besetzung null. Für den
Vergleich werden nur positiv besetzte Nichtwasserstoffatome verwendet. Bei
Alternativen wird je Aminosäurerest die Lage mit der höchsten mittleren
Besetzung gewählt, bei Gleichstand die alphabetisch erste. Diese Auswahl
verwendet ausschließlich Referenzdaten, keine KI-Abstände. Die Auswahl ist
vollständig protokolliert.

Die Atomzuordnung des Celecoxibs berücksichtigt **48 chemisch zulässige
Symmetrien**, mit chiralitäts- und resonanzbewusstem Graphvergleich. Celecoxib
ist in diesem Eingabegraphen achiral; ein S/R-Kriterium wie bei Ibuprofen wäre
hier falsch. Originalkoordinaten, Ladungen und Bindungsgraphen bleiben erhalten.

Die direkt archivierte aktuelle [Schafsequenz P05979](https://rest.uniprot.org/uniprotkb/P05979.fasta)
zeigt außerdem zwei Abweichungen zur hinterlegten 3KK6-Sequenz: 3KK6 hat Gly164
und Gly193, die aktuelle UniProt-Sequenz Asp164 und Ser193. Der ältere
Datenbankverweis in 3KK6 nennt zusätzlich Leu92 gegenüber damaligem Met92;
die jetzt archivierte UniProt-Sequenz hat dort ebenfalls Leu. Diese Befunde
werden als **Sequenz-/Datenbankunterschiede** dokumentiert. Sie beweisen keine
gezielt eingeführten Mutationen; die RCSB-Metadaten bezeichnen den Eintrag als
ohne Mutationen.

Für die spätere Beschriftung wichtig: **Maus-Gln515, Input 479, entspricht
Schaf-His513 in 3KK6.** Die übliche Lehrbuchbezeichnung „COX-1 His513“ darf daher
nicht ungeprüft auf unser Mausmodell übertragen werden.

## Was die gute Gesamtpose nicht beantwortet

### Lokale Kontakte: näher ist nicht automatisch besser

Die folgenden Bezeichnungen verwenden die historischen/3KK6-`auth`-Nummern.
Die zugehörige Mausposition ist jeweils zwei größer.

| Abstand an der Sulfonamidgruppe | KI-Modell | 3KK6-A | Einordnung |
| --- | ---: | ---: | --- |
| Celecoxib-N ··· Leu352-Backbone-O | 3,233 Å | 2,231 Å | Der sehr kurze experimentelle Kontakt ist im wwPDB-Bericht als Clash markiert; kein idealer Zielabstand |
| Dasselbe Celecoxib-N ··· Gln192-OE1 | 4,035 Å | 2,331 Å | Deutlich unterschiedliches lokales Kontaktmuster; auch der kurze Referenzkontakt ist markiert |

Weitere Auffälligkeiten betreffen das KI-Modell selbst:

- Celecoxib-O16 ··· Leu352-Backbone-O: **2,476 Å**. Beide sind
  Sauerstoff-Akzeptoren. Das wird als auffälliger enger Kontakt markiert,
  nicht als günstige Wasserstoffbrücke.
- Celecoxib-O15 ··· Ile523-CD1: **2,654 Å**. Die breite Prüfung mit
  Van-der-Waals-Radien markiert eine Überlappung. Das ist ein lokaler
  Prüfhinweis, kein berechneter Energie- oder Hemmwert.

Die grobe Geometrieprüfung und diese genauere Betrachtung beantworten
unterschiedliche Fragen: Ein Modell kann ohne massive Überschneidungen eine
ähnliche Bindepose finden und dennoch bei einzelnen Kontakten ungenau sein.

### Auch die experimentelle Referenz hat Grenzen

Der aktuelle [wwPDB-Validierungsbericht für 3KK6](https://files.rcsb.org/validation/view/3kk6_full_validation.pdf)
markiert für CEL-A Clashes und mehrere Bindungs-/Winkelabweichungen. Beispielsweise
sind S–O-Längen um 1,61–1,62 Å im Bericht als auffällig ausgewiesen. Diese
Referenz ist deshalb als experimenteller **Posevergleich**, nicht als Sammlung
idealer Bindungslängen oder perfekter Einzelkontakte zu verwenden. Die
maschinenlesbare Originalvalidierung ist als
[3KK6-validation.xml.gz](source/3KK6-validation.xml.gz) mit Prüfsumme gesichert.

Das bedeutet weder, dass Celecoxib nicht an COX-1 bindet, noch dass die KI
wegen einzelner plausiblerer Geometriedetails die Realität besser trifft.
Die Daten tragen eine begrenzte räumliche Aussage; Bindungsstärke, Hemmung und
Selektivität folgen daraus nicht.

### Hämkoordination bleibt außerhalb der Freigabe

Der Abstand Fe–His388-NE2 beträgt im Modell **2,854 Å**, in 3KK6-A **3,880 Å**
und in 3KK6-B **3,771 Å**. Auch das andere Ring-N des Histidins liegt in diesen
Referenzkoordinaten weit vom Eisen entfernt. Dieser Fall liefert somit
**keine ideale Fe–Histidin-Geometrie**, die wir den Lernenden als Sollwert
zeigen sollten. Eine kürzere Modellstrecke beweist hier ebenfalls keine
richtige Koordination.

Der Häm-RMSD über 43 gleichnamige Nichtwasserstoffatome beträgt nach demselben
Proteinfit 1,179 Å zu A. Der Abstand des Eisens von der Ebene der vier
Porphyrin-N-Atome ist im Modell 0,437 Å, in A 0,035 Å. Häm wird weder repariert
noch für eine Oxidationszustands-, Bindungsenergie- oder Koordinationsaussage
freigegeben. Der Celecoxib-Posevergleich bleibt davon als begrenztes Lernziel
unterscheidbar.

## Didaktische Entscheidung

Für die künftige Matrixstation lassen sich zwei Fragen gut trennen:

1. **Findet die KI eine ähnliche Lage des Wirkstoffs in der Tasche?** Dafür
   ist dieser Lauf ein brauchbares Beispiel.
2. **Beweist diese Lage eine bestimmte Hemmwirkung oder Selektivität?** Dafür
   reichen Pose, wenige Atomabstände und Modellkonfidenz nicht aus.

Mausvorhersage und Schafexperiment bleiben sichtbar beschriftet. Der Wert von
0,810 Å ist keine Ranglistennote gegenüber dem Maus-COX-2/Celecoxib-Wert;
Spezies, Konstrukt und Referenzqualität unterscheiden sich. Aus der Tatsache,
dass Celecoxib in der COX-1-Tasche liegen kann, darf insbesondere nicht die
Gleichsetzung von Bindung und gleicher Enzymhemmung entstehen.

Das mittlere Liganden-pLDDT beträgt 0,882, das Minimum 0,784. Die mittleren PAE
zwischen den durch das Experiment definierten Taschenresten und dem Liganden
betragen richtungsabhängig 11,04 und 15,38 Å. Diese internen Modellgrößen sind
weder experimentell gemessene Fehler noch Affinitäten. Der Lauf verwendet
ein Monomer, einen Liganden und Häm, feste MSA und `--use_potentials`, jedoch
keine experimentellen Ligandenkoordinaten, Strukturvorlagen oder Taschenvorgaben.
Ein zweites Protomer, Kristallwasser, Glykane und Detergenzien fehlen. Eine
mögliche Trainingsexposition gegenüber der historischen Struktur ist ungeklärt;
dies ist kein unabhängiger Benchmark.

### Kompakte Erklärung für SchülerInnen

> Die KI hat für Celecoxib eine Lage in COX-1 gefunden, die dem experimentellen
> Modell recht ähnlich ist. Dazu haben wir zuerst die Proteine übereinandergelegt
> und anschließend den Wirkstoff verglichen. Trotzdem stimmt nicht jedes Detail:
> Einige Atome kommen sich im KI-Modell auffällig nahe. Auch ein experimentelles
> Strukturmodell hat Unsicherheiten. Außerdem vergleichen wir hier Maus-COX-1
> mit Schaf-COX-1. Unser Ergebnis zeigt deshalb, wie KI eine mögliche Bindepose
> vorhersagen kann und wie wir sie prüfen. Ob ein Wirkstoff ein Enzym stark hemmt
> oder ein anderes bevorzugt, lässt sich daraus allein nicht ablesen.

## Nachvollziehbarkeit und technische Prüfung

Das Original-ZIP bleibt unverändert. SHA-256:
`a8191b3525eac60594d6cfbfa99b5e3d62a334701b9d7eac902735ef293a5d15`.

Kleine Belege einschließlich Vorhersagekoordinaten, ursprünglicher Statusdateien,
Parserchemie, Laufmanifest, Konfidenzen, Eingabe und Quellreferenzen liegen in
`source/`; Herkunft und Prüfsummen stehen in
[review-provenance.json](review-provenance.json). Große MSA-/PAE-/PDE-Dateien,
Inventare und unbenutzte Pickles bleiben im Originalarchiv. Kein Pickle wurde
ausgeführt; NPZ-Felder werden ausschließlich typisiert mit `allow_pickle=False`
gelesen. Die ursprünglichen Statusdateien wurden nicht auf „freigegeben“ geändert.

Reproduktion aus dem Repository mit dem vollständig entpackten Rücklauf:

```bash
python scripts/review_cox1_celecoxib_20261203.py \
  --run-directory /pfad/zum/entpackten/original \
  --return-archive /pfad/COX_Matrix_cox1-celecoxib_20261203T154242Z-18c5c05e.zip \
  --reference-cif docs/matrix-runs/20261203T154242Z-18c5c05e/source/3KK6.cif.gz \
  --output-dir /tmp/cox1-celecoxib-nachpruefung
```

Sechs gezielte Tests prüfen Quellidentitäten, Spezies-/Sequenzzuordnung,
Alternativlagen/Besetzungen, neutrale achirale Chemie und die begrenzte
Aussagekraft trotz guter Gesamtpose. **Bio.PDB.Superimposer** bestätigt den
Proteinfit unabhängig; **RDKit CalcRMS** bestätigt den festen Ligandenvergleich
ohne Nachfit. Reproduktionen mit unkomprimierter und verlustfrei komprimierter
Referenz liefern bytegleiche Ausgabedateien.

```bash
python -m unittest discover -s tests -p test_cox1_celecoxib_review.py -v
```
