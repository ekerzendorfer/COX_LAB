# Entwicklungsplan COX-LAB

## Aktuell: V0.4e.1 freigegeben, V0.5b mit offener Autorenprüfung

**3. Dezember 2026:** Der Autor hat alle drei Prüfgruppen des
Animationsfeinschliffs bestanden und V0.4e.1 ausdrücklich freigegeben.
[PR #13](https://github.com/ekerzendorfer/COX_LAB/pull/13) ist auf `main`
übernommen (Merge `ff4f39c746370385fb9d37637371955278b8832f`). Die
[Abnahme](V0.4e_1_ABNAHME.md) hält die Rückmeldung fest. Der KI-Vergleich
V0.4d und die grundlegende Animation V0.4e waren bereits zuvor abgenommen.

**V0.5b, die Enzym-Wirkstoff-Matrix, ist als neuer Entwicklungsstand
implementiert.** Alle vier dafür benötigten KI-Berechnungen liegen fachlich geprüft vor;
eine weitere GPU-Berechnung ist für diesen Lernumfang nicht nötig. Die neue
Oberfläche verbindet diese Modelle mit vier experimentellen Referenzen und
unabhängigen Daten zur Enzymhemmung. Ihre fünf gezielten Autoren-Prüfgruppen
sind noch offen.

| Etappe | Aktueller Stand | Nachweis oder nächster Schritt |
| --- | --- | --- |
| V0.4d · KI und Experiment | Vom Autor abgenommen | Lauf 1 als R-Fehlerbeispiel, Lauf 2 mit S-Geometrie und experimentelle Referenz bleiben getrennt zugänglich. |
| V0.4e.1 · Animationsfeinschliff | Drei Gruppen bestanden; auf `main` | Proteinoption wirkt während der Bewegung; Endlage und gewählte Messlinie bleiben im selben Blickwinkel. |
| V0.5a · Vier Berechnungen | Für den gekennzeichneten Posevergleich geprüft | [Berechnungsübersicht und Fachberichte](V0.5a_BERECHNUNGEN.md) bewahren Originaldaten und Grenzen. |
| V0.5b · Vergleichsmatrix | Implementiert; Autorenprüfung offen | [Fünf Prüfgruppen](V0.5b_ABNAHME.md) auf einem WebGL-fähigen Gerät durchlaufen. |

### Umfang von V0.5b

Die [Matrix](../matrix.html?v=0.5b) umfasst COX-1/COX-2 mit jeweils
S-Ibuprofen und Celecoxib: **vier Kombinationen, acht Strukturmodelle**.
Alle KI-Eingaben verwenden Maus-Sequenzen; die experimentellen
COX-1-Referenzen 1EQG/3KK6 stammen vom Schaf und die COX-2-Referenzen
4PH9/3LN1 von der Maus. Die Datenart und Tierart bleiben in jeder Ansicht
sichtbar.

Ein gemeinsamer räumlicher Bezugsrahmen erlaubt Quellen- und
Kombinationswechsel bei erhaltener Blickrichtung. Die Geometrie der
Moleküle bleibt dabei erhalten; Liganden werden nicht getrennt an ihre
Referenz angepasst. Die historische Vergleichsstelle 523 hebt Isoleucin
in COX-1 und Valin in COX-2 hervor. Tatsächliche Originalnummern und
Sequenzidentitäten werden weiterhin pro Datensatz zugeordnet.

Die Lernbegleitung beschränkt den Pflichtweg auf drei Aufgaben:

1. Bindungslagen bei festgehaltener Blickrichtung beobachten.
2. Die Seitenketten an der zugeordneten Vergleichsstelle untersuchen.
3. Unabhängige Hemmungsdaten zur Beurteilung einer Aussage über Wirkung heranziehen.

Die Datenkarte verwendet Warner et al. (1999), Tabelle 1, Spalten COX-1
und WHMA-COX-2. Sie erklärt IC50, die menschlichen Probenkontexte und die
Grenzen der Übertragung auf die Mausmodelle. Die experimentelle
COX-1/Celecoxib-Struktur wird ausdrücklich als mögliche Bindungslage
behandelt. Selektivität wird weder als starres „passt nicht“ noch als
Rangfolge aus RMSD oder Atomabständen erklärt.

Die optionale schematische Bewegung wird auf die vier Kombinationen
übertragen. Eigene Notizen sowie Bild-, Legenden- und Protokollexporte
bleiben quellenbezogen. Weg und Geschwindigkeit sind gestaltet;
Zwischenlagen erhalten keine wissenschaftlichen Messwerte oder Exporte.

### Gezielte Abnahme und anschließende Entscheidung

[Abnahmebeschreibung](V0.5b_ABNAHME.md) und
[ausfüllbares HTML-Prüfprotokoll](COX_LAB_Pruefprotokoll_V0.5b.html)
prüfen Kombinationen und Quellen, Chemie und Markierung, Kontakte und
Exporte, Animation sowie Lernweg und Hemmungsdaten. Frühere bestandene
Forschungs- und Animationsprüfungen müssen nicht vollständig wiederholt
werden. Die [Lernbegleitung](unterricht/COX_LAB_Enzym_Wirkstoffvergleich_V0.5b.html)
ist eigenständig les- und druckbar; ihre [Markdown-Fassung](unterricht/COX_LAB_Enzym_Wirkstoffvergleich_V0.5b.md)
erlaubt die weitere redaktionelle Bearbeitung.

Die sichtbare WebGL-Prüfung bleibt beim Autor. Eine Autorenfreigabe und
eine spätere Erprobung mit einer SEK2-Lerngruppe sind verschiedene Schritte.
Die Rückmeldung zu diesen fünf Gruppen bestimmt die nächste gezielte
Überarbeitung. Das [Gesamtkonzept](V0.5_KONZEPT_VERGLEICH_ANIMATION.md)
dokumentiert die fachlichen Entscheidungen.

Die folgenden Abschnitte halten **historische Planungsstände** fest;
für den aktuellen Stand gilt ausschließlich die Fortschreibung oben.

## Historischer Entwicklungsverlauf

**Arbeitsstand vom 03.12.2026 nach dem zweiten GPU-Lauf:** Der geführte
Ibuprofen-Lauf ist technisch vollständig und für den gekennzeichneten
S-Ibuprofen-Posevergleich geprüft: S-Konfiguration erhalten, zulässiger
Pose-RMSD 0,715 Å nach dem unveränderten 549-Cα-Fit. Die dokumentierte
Häm-Koordinationsabweichung bleibt sichtbar verfügbar. Siehe
[Nachprüfung Lauf 2](pilots/20261203T080559Z-02e182a1/COX_Pilot_Nachpruefung_V0.4c.md).
Der Autor hat das weitere Konzept bestätigt und parallel die Vorbereitung
aller drei zusätzlichen Berechnungsnotebooks beauftragt. Die
[Berechnungsübersicht V0.5a](V0.5a_BERECHNUNGEN.md) bündelt diese Läufe;
der [kompakte SchülerInnentext](unterricht/COX_LAB_KI_Vergleich_Kurztext_V0.4c.md)
enthält jetzt die tatsächlichen Befunde. Nächster sichtbarer App-Schritt
bleibt V0.4d (Lauf 1 / Lauf 2 / Experiment), anschließend V0.4e (optionale
Animation). Die folgenden Abschnitte halten die vorherigen Planungsstände fest.

**Konzeptfortschreibung vom 03.12.2026:** Während der zweite Pilot auf eine
GPU wartet, ist der weitere Lernweg als
[Berechnungsmatrix und Animationskonzept](V0.5_KONZEPT_VERGLEICH_ANIMATION.md)
festgehalten. Vorgeschlagen sind S-Ibuprofen und Celecoxib mit jeweils
COX-1/COX-2 aus einem einheitlichen Maus-Modellsystem, gekennzeichnete
experimentelle Referenzen und eine optionale schematische Annäherung an die
gespeicherte Bindungslage. Umfang: der vorbereitete Folgelauf plus drei neue
Kombinationen. Neue Vorhersagen oder eine implementierte Animation liegen
damit noch nicht vor.

Stand: 2. Dezember 2026. Arbeitsgrundlage sind die angenommene Konzeptprüfung V0.2, die erfolgreiche Autorenprüfung von V0.3 und die Autorenfreigaben der Lernbegleitung V0.4a/V0.4b.

**Beauftragter nächster Schritt V0.4c:** Ein gezielter zweiter Boltz-Lauf mit
zusätzlicher Geometrieunterstützung, unveränderten Molekülen und dem MSA aus
Lauf 1. Das [Folgeprotokoll](V0.4c_FOLGELAUF.md) und das neue Notebook bereiten
diesen Lauf vor; eine bessere Pose wird nicht vorweggenommen. Der Autor
möchte beide originalen KI-Ergebnisse mit dem Experiment vergleichen und
daraus eine verständliche SEK2-Lerneinheit zur kritischen Modellprüfung
entwickeln. Ein [kompakter Begleittext](unterricht/COX_LAB_KI_Vergleich_Kurztext_V0.4c.md)
liegt mit ausdrücklich offenen Ergebnissen des zweiten Laufs vor.

**Damals aktueller Pilotbefund V0.4b.2:** Der erste reale GPU-Lauf ist vorhanden und
nach Korrektur des NPZ-Ladefehlers technisch vollständig. Seine Ibuprofenpose
besitzt jedoch R- statt vorgegebener S-Konfiguration und bleibt fachlich sowie
für den App-Import gesperrt. Die gute Proteinüberlagerung hebt die falsche
Ligandenkonfiguration nicht auf. Nächster Schritt ist ein getrennt deklarierter
Folgelauf mit eingefrorenem MSA und erneuter Stereoprüfung. Lauf 1 kann später
als ausdrücklich gekennzeichnetes Fehlerbeispiel gezeigt werden; er bleibt
als reguläres S-Ibuprofen-Modell gesperrt. Siehe
[Nachprüfung](pilots/20261202T211155Z-d6261d9c/COX_Pilot_Nachpruefung_V0.4b2.md).

COX-LAB soll Lernenden der Sekundarstufe II einen nachvollziehbaren Zugang zu Bindungstaschen, molekularen Wechselwirkungen und den Grenzen von Strukturmodellen geben. Die Entwicklung beginnt mit einer gekennzeichneten experimentellen Referenz. KI-Vorhersagen werden später mit eigener Herkunft und eigenen Qualitätsangaben ergänzt.

## Ursprünglich vereinbarte Etappen

| Etappe | Ergebnis | Abnahmekriterium |
|---|---|---|
| **V0.2a – Referenzdaten** | Originalkoordinaten von Maus-COX-2 mit S-Ibuprofen (4PH9), Ligandenchemie, Restzuordnung, Quellen und Prüfbericht | Reproduzierbarer Bau; unabhängige Tests gegen Originalquellen; Befunde und Grenzen dokumentiert |
| **V0.2b – Referenzansicht** | Bedienbare 3D-Ansicht der Referenz; korrekte Restbeschriftung; ausgewählte Abstände; verständliche Herkunftsanzeige | Browserprüfung, nachvollziehbare Atomselektion, Rücksetzen der Ansicht und fachliche Autorenabnahme |
| **V0.3 – Artikelpfad** | Kompakter Unterrichtsweg und reproduzierbare Abbildung für Teil 3 | Text, Bild, Legende, Quellen und tatsächliche App-Funktionen passen zusammen |
| **V0.4a – Lernbegleitung und Pilotvorbereitung** | SEK2-Skriptum als MD/PDF/HTML, direkte Hilfen je Station, ein überprüftes Boltz-Eingabe- und Provenienzpaket | Fachliche und visuelle Prüfung der Begleitmaterialien; Eingabeprüfung getrennt von noch ausstehender Berechnung |
| **V0.4b – Lebenswelt, Ligandenchemie und Pilotweg** | Medizinischer Einstieg, pH-bezogene Ibuprofen-Abbildung, GPU-Notebook mit Runner und Rückgabeprüfung | Überarbeitete Lernbegleitung geprüft; Laufweg technisch vorbereitet; tatsächliche Berechnung und Ergebnisprüfung ausdrücklich ausstehend |
| **V0.4 – KI-Pilot** | Ein vollständig dokumentierter Boltz-Lauf und Vergleich mit der Referenz | Originaleingaben und -ausgaben, Softwarestand, Laufparameter, Sequenzidentität, Unsicherheiten und Transformationen nachweisbar |
| **V0.5 – Selektivität** | Belastbarer Vergleich mit Celecoxib und geeigneten COX-1-/COX-2-Referenzen | Vergleichbare Daten und korrekt zugeordnete Reste; keine aus Form allein behauptete Wirksamkeit |

V0.2a stellt die Datengrundlage bereit. Der Entwicklungszweig V0.2b ersetzt die frühere Oberfläche durch die experimentelle Referenzansicht. Browserprüfung, automatisierte Prüfungen und fachlich-didaktische Autorenabnahme werden getrennt in [V0.2b_ABNAHME.md](V0.2b_ABNAHME.md) dokumentiert.

## Lernweg für V0.2b/V0.3

1. **Orientieren:** Protein, gebundenes Molekül und Bindungstasche erkennen. Ein Satz nennt Herkunft und Organismus des Modells.
2. **Beobachten:** S-Ibuprofen in der experimentell bestimmten Lage betrachten; die Ansicht zuverlässig zurücksetzen können.
3. **Untersuchen:** Wenige begründete Kontaktstellen hervorheben und ausgewählte Atomabstände messen.
4. **Erklären:** Mit bereits bekannten chemischen Begriffen eine mögliche Wechselwirkung beschreiben. Ein kurzer Abstand ist zunächst eine geometrische Beobachtung.
5. **Begrenzen:** Erkennen, welche Aussagen die Struktur unterstützt und welche zusätzlichen Messungen oder Rechnungen benötigen.
6. **Festhalten:** Eine kurze Begründung bzw. Abbildung für Unterricht oder Artikel erstellen, einschließlich Quellen- und Modellhinweis.

Die genaue sprachliche Tiefe wird bei der Autorenabnahme an die konkrete Lerngruppe angepasst. In der Startansicht sollen nur die für den jeweiligen Lernschritt nötigen Bedienelemente erscheinen. Detailangaben zu Quellen, Nummerierung und Validierung bleiben über eine zusätzliche Informationsebene erreichbar.

## Fachliche Regeln für die Umsetzung

- Originalkoordinaten und chemische Bindungsinformationen haben getrennte, überprüfbare Quellen.
- Ein Darstellungsfilter verändert den gespeicherten Datenbestand nicht. Transformationen werden erst eingeführt, wenn sie benötigt und dokumentiert sind.
- Maus-COX-2 bleibt als Mausprotein gekennzeichnet. Der Vergleich mit menschlichen Referenzsequenzen ändert die experimentelle Spezies nicht.
- Literaturbezeichnungen, mmCIF-Nummern und kanonische Sequenzpositionen werden ausdrücklich zugeordnet. Die Ansicht verwendet geprüfte Atom-IDs.
- Fehlende Affinitäts-, Hemmungs- oder Vorhersagewerte bleiben unbekannt. Experimentelle B-Faktoren werden nicht als KI-Konfidenz angezeigt.
- CCD-Formalladungen legen keine experimentelle Protonierung oder Eisenoxidationsstufe fest.
- Eine geometrische Nähe ist keine Messung der Bindungsstärke. Eine Animation darf keinen tatsächlich berechneten Bindungsvorgang vortäuschen.
- Quellenseitige Geometrieauffälligkeiten werden erklärt und aufbewahrt. Sie werden nicht durch eine optisch gefällige Korrektur verdeckt.

## Verbindung zu Artikel Teil 3

V0.2a schafft die überprüfbare Grundlage für Herkunft, Originalgeometrie, chemische Identität und Restbeschriftung. Die Anforderungen CX-01 bis CX-06 bleiben eine gemeinsame Prüfliste für App und Artikel. Die Referenzansicht V0.2b ist inzwischen vom Autor vollständig abgenommen. V0.3 ergänzt Forschungsweg, Protokoll, reproduzierbaren Abbildungszustand, Export und ein direkt nutzbares Abbildungspaket. Der aktuelle Abgleich steht in der [Artikelübergabe](V0.3_ARTIKEL_UEBERGABE.md).

Für den Artikel ist die experimentelle Referenz bereits ein sinnvoller Ausgangspunkt. Ein kompletter Satz neuer KI-Komplexe ist keine Voraussetzung für den ersten belastbaren Unterrichtsweg. Der Boltz-Pilot folgt als eigene, nachvollziehbare Erweiterung.

## Konkreter Stand V0.2b

V0.2b liest das Manifest und die daraus referenzierten Dateien ein. Die Startansicht verwendet Proteinuntereinheit A mit originalem S-Ibuprofen und Häm; die zweite Untereinheit bleibt zugänglich. Beschriftungen verwenden die geprüfte Resttabelle. Drei ausgewählte Abstandspaare mit Arg120, Tyr355 und Ser530 sind pro Untereinheit ausdrücklich dokumentiert. Ein Wechsel der Lernschritte führt vom Überblick über die Bindungstasche zu den Messpunkten.

Der Autor hat die vollständige Durchsicht über GitHub Pages einschließlich Messlinien, A/B-Wechsel, Kamera-Reset und Kameraerhalt bestätigt. V0.2b wurde mit PR #2 auf main übernommen. Die positive Autorenabnahme und eine spätere Erprobung mit Lernenden bleiben im [Abnahmeprotokoll](V0.2b_ABNAHME.md) getrennt dokumentiert.

## Konkreter Stand V0.3

Fünf Stationen ergänzen die freie Referenzansicht: Vermuten, Beobachten, Erklären, Gegenprüfen und Schlussfolgern. Eigene Notizen bleiben lokal im Browser erhalten und lassen sich zusammen mit bewusst übernommenen A/B-Messwerten als Markdown-Protokoll sichern. Eine Quellenkarte unterscheidet den Strukturbeobachtungsbefund vom ergänzenden Aktivitätstest der Originalpublikation.

Die Abbildungsfunktion speichert die tatsächliche Kamera und Auswahl zusammen mit dem Referenzbestand. PNG, Legende und Ansichtsdatei gehören zum selben Zustand; importierte wissenschaftliche Werte werden aus den geprüften Daten neu abgeleitet. Ein zusätzliches PNG/SVG-Abbildungspaket entsteht deterministisch aus den Originalkoordinaten über ein Plot-Skript. Es ist als koordinatenbasierte Projektion gekennzeichnet.

V0.3 hat am 02.12.2026 alle drei Autoren-Prüfgruppen bestanden. Der Autor bestätigt Bedienung und vollständigen Forschungsablauf einschließlich der neuen Bildausgabe und Ansichtsdateien. Er sieht zugleich Unterstützungsbedarf für SEK2-Lernende und beauftragt ein ausführlicheres Forschungsskriptum als Markdown und PDF. Diese Rückmeldung ist kein Nachweis einer bereits erfolgten Erprobung mit Lernenden.

Der [Prüfstand](V0.3_ABNAHME.md), der [Forschungsweg](V0.3_FORSCHUNGSWEG.md) und die [Übergabe an den getrennten Artikelchat](V0.3_ARTIKEL_UEBERGABE.md) dokumentieren Umsetzung und Autorenprüfung. Der folgende Schritt verbindet die schriftliche Lernbegleitung mit der Vorbereitung des vereinbarten KI-Piloten.

Technische Grundlage: [Datenformat V0.2a](DATENFORMAT_V0.2a.md). Fachliche Referenz: [4PH9-Datenkarte](../data/4ph9/0.2a/README.md).

## Konkreter Schritt V0.4a

Die Autorenrückmeldung zu V0.3 führt zu einer ausführlicheren schriftlichen Lernbegleitung. Grundlegender Proteinaufbau und vorgestellte Wirkstoffe werden vorausgesetzt; Enzym/Substrat/Hemmstoff, Modelllesen, Ångström, Rest- und Atomnamen sowie die Bedeutung ergänzender Versuche werden erläutert. Das [Forschungsskriptum](unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.0.md) enthält eigene Schreibaufträge und Hilfen. Sein Pflichtweg bleibt auf Untereinheit A begrenzt; B und Bildexport dienen der Vertiefung. Die App öffnet die passenden Abschnitte zusätzlich zur freien Modellarbeit.

Der KI-Pilot beginnt mit einem nachprüfbaren Eingabepaket. Die älteren ausgerichteten PDB-Dateien und ihre zusammenfassende JSON-Datei dokumentieren keinen vollständigen ursprünglichen Rechenlauf. Sie werden deshalb nicht als nachträglich verifizierte KI-Vorhersagen eingesetzt. V0.4a legt Proteinsequenz, Stereochemie, deklarierte Protonierungsannahme, Hämkonvention, MSA-Strategie, Softwarestand, Parameter und Vergleichsregeln für genau einen neuen Lauf fest.

Die Eingabevorbereitung ist ein eigener abgeschlossener Arbeitsschritt; der GPU-Lauf und die Ergebnisprüfung stehen aus. Der [Pilotbericht](V0.4a_KI_PILOT.md) dokumentiert dies mit getrennten Zuständen für gültige Eingabe, ausführbare Umgebung und vorhandene Ergebnisse. Eine spätere Überlagerung soll die passende Proteinatomzuordnung verwenden und den Liganden nicht als Fit-Ziel einbeziehen. Der Vergleich dient dem Unterricht und ist wegen möglicher Trainingsdatenexposition kein unabhängiger Leistungsnachweis für das KI-Modell.

## Konkreter Schritt V0.4b

Der Autor bestätigt die Einbindung des Skriptums und seine Begleitung durch die Stationen. Das [Skriptum V1.1](unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.1.md) ergänzt daraufhin einen lebensweltlichen Einstieg: COX-Hemmung kann Schmerzen, Entzündung und Fieber beeinflussen und zugleich Schutz- und Regulationsfunktionen berühren. COX-1 und COX-2 erhalten keine pauschalen Etiketten „gut“ und „schlecht“. Die Selektivität verschiedener Wirkstoffe wird als Frage eingeführt, die passende strukturelle und experimentelle Vergleichsdaten braucht.

Station 3 stellt die chemischen Bereiche von S-Ibuprofen dar. Die neutrale COOH-Form und das Carboxylat behalten dieselbe S-Konfiguration. Der Bezug auf wässriges Milieu bei etwa pH 7,4 erklärt die überwiegende Carboxylat-Form, bestimmt aber nicht automatisch die Protonierung in der Bindungstasche. Die gemeinsame negative Ladung der beiden Sauerstoffatome, Wasser, passende Partner und räumliche Ausrichtung werden in die Erklärung einbezogen. Kurze Abstände ergeben weiterhin keine Rangfolge von Bindungsenergien.

Die erweiterte Lernbegleitung liegt als Markdown, PDF mit 14 Seiten und eigenständige HTML-Datei vor. Ein ZIP enthält zusätzlich die zur Markdown-Datei gehörende Abbildung. Alle fünf Stationen behalten ihre Aufgaben und verlinken auf die überarbeitete Fassung. Der Referenzdatensatz und der Viewer bleiben unverändert.

Der Autor hat am 02.12.2026 alle drei Prüfgruppen der V0.4b-Lernbegleitung bestanden und die Freigabe ausdrücklich erteilt. Er bestätigt den didaktischen Mehrwert für Einstieg und Einordnung der Untersuchung. Die Lernbegleitung ist damit abgenommen; eine Erprobung mit Lernenden und der tatsächliche KI-Lauf bleiben getrennte nächste Schritte.

Der zweite Teil von V0.4b bereitet die tatsächliche Durchführung des Piloten vor: ein Notebook für eine GPU-Laufzeit, ein auf festgelegte Quellen bezogener Runner und ein Validator für das Rückgabepaket. Hier sind weder die notwendige GPU noch eine eingerichtete Boltz-Laufzeit verfügbar; **es wurde kein neuer Modelllauf ausgeführt**. Die automatisierten Offline-Prüfungen des Laufwegs sind keine Prüfung des eigentlichen Boltz-Modells.

Das übergeordnete V0.4-Abnahmekriterium bleibt offen, bis ein realer Lauf mit seinen Originaleingaben, MSA, tatsächlich verwendeten Moleküldateien, Laufparametern, Software- und Gewichtsquellen sowie unveränderten Ausgaben vorliegt und fachlich geprüft ist. Erst danach folgen Proteinzuordnung, dokumentierte Überlagerung, Qualitätsbeurteilung und eine begrenzte Interpretation für die Lernumgebung. Siehe [Pilotprotokoll V0.4b](V0.4b_KI_PILOT.md) und [Autorenprüfung V0.4b](V0.4b_ABNAHME.md).
