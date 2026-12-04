# COX-LAB

Eine Lernumgebung für den Chemieunterricht der Sekundarstufe II: Proteinstrukturen untersuchen, gebundene Moleküle betrachten und die Aussagekraft von Strukturmodellen verstehen.

## V0.5e · Vier Quellen im KI-Vergleich und Lehrkräfteband

**V0.5e ist vom Autor freigegeben:** „1–3 bestanden, V0.5e-KI-Vergleich und Lehrkräfteband freigegeben.“
Die Fassung wurde mit [PR #17](https://github.com/ekerzendorfer/COX_LAB/pull/17)
auf `main` übernommen (Merge `ce93663804400de921fc2e923139864a5eb65aa5`).
Die Freigabe baut auf der bereits angenommenen V0.5d auf. Eine Erprobung mit
einer Schulklasse ist weiterhin gesondert zu dokumentieren.

Der Forschungsweg führt durch **Experiment → KI-Prüfung → COX-1/COX-2-Vergleich**.
Im zweiten Bereich ist AlphaFold 3 jetzt direkt als vierte Quelle erreichbar:
**Experiment → KI-Lauf 1 → KI-Lauf 2 → KI-Lauf 3 · AlphaFold 3**. Die
Weiter-Schaltflächen folgen dieser Reihenfolge und führen anschließend zur
Matrix. Alle Quellen bleiben frei anwählbar. Der ausführliche AlphaFold-Exkurs
bleibt erhalten und ist oberhalb des Vergleichs deutlich verlinkt.

AlphaFold und das R-Fehlerbeispiel werden statisch dargestellt; bei beiden ist
der Annäherungsblock ausgeblendet. Experiment und Boltz-Lauf 2 behalten ihre
freigegebenen Ansichten und schematischen Bewegungen. Die Blickrichtung bleibt
beim Quellenwechsel erhalten. Notizen aus V0.5d bleiben lesbar.

| Einstieg | Zweck |
|---|---|
| [Forschungsweg beginnen](index.html?v=0.5e) | Experimentelles Ibuprofen finden, Tasche öffnen, Kontakte messen |
| [KI-Vergleich mit vier Quellen](comparison.html?v=0.5e) | R-Fehler, zweiten Boltz-Lauf und AlphaFold-Modell gemeinsam prüfen |
| [Vergleichsmatrix](matrix.html?v=0.5e) | Zwei Enzyme, zwei Wirkstoffe und unabhängige Hemmungsdaten |
| [AlphaFold-Exkurs](methods.html?v=0.5e) | Eingaben, alle fünf AF3-Ausgaben und beide Lagewerte vertiefen |
| [Materialien & Downloads](materialien.html) | Feste Weblinks und Download-Schaltflächen für Lehrkräfteband und Forschungsskriptum |
| [COX-LABOR im Online-Begleitkurs](https://ekerzendorfer.github.io/CHEMIE-MIT-KI-ONLINEKURS/proteinfaltung/cox-labor/) | Illustrierte Kursfassung mit Unterrichtsweg und fachlicher Vertiefung |
| [HTML-Prüfprotokoll](docs/COX_LAB_Pruefprotokoll_V0.5e.html) | Drei gezielte Prüfgruppen für die Ergänzungen |
| [Forschungsskriptum V1.2](docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.2.html) · [PDF](docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.2.pdf) | Freigegebene Grundlagen und Lernbegleitung für Schülerinnen und Schüler |
| [Lehrkräfteband V1.0](docs/unterricht/COX_LAB_Lehrkraefteband_V1.0.html) · [PDF](docs/unterricht/COX_LAB_Lehrkraefteband_V1.0.pdf) · [Markdown](docs/unterricht/COX_LAB_Lehrkraefteband_V1.0.md) · [Materialpaket](docs/unterricht/COX_LAB_Lehrkraefteband_V1.0_Material.zip) | Fachliche Vertiefung, sieben Abbildungen und ausführlicher Unterrichtsweg |
| [Kurzer Forschungsweg V0.5e](docs/unterricht/COX_LAB_Forschungsweg_V0.5e.md) | Kompakte Orientierung für Lernende |
| [Artikelübergabe V0.5e](docs/V0.5e_ARTIKEL_UEBERGABE.md) | Stand, Befunde, Quellen und Textvorschlag für Teil 3 |
| [Kurzübergabe für den APP-HUB](docs/COX_LAB_APP_HUB_KURZUEBERGABE.md) | Kacheltitel, Kurztext, Zielgruppe und feste Verweise |
| [Boltz-GUI unter Windows mit RTX 4070 SUPER](docs/berechnung/BOLTZ_GUI_Windows_RTX4070SUPER_Installationsweg.html) · [Markdown](docs/berechnung/BOLTZ_GUI_Windows_RTX4070SUPER_Installationsweg.md) | Geprüfter Quellstand, Installationsweg und Grenzen; noch kein lokaler GPU-Test |

Die Links beziehen sich auf die bereitgestellte Fassung **V0.5e**. Ein
Versionsparameter im Link allein veröffentlicht keine neue Fassung.

Der Autor meldete trotz Freigabe Probleme beim Herunterladen der im Chat
angebotenen Dateien. Die öffentlichen Originaldateien (PDF, HTML, Markdown und
ZIP) wurden mit HTTP 200 und bytegleichem Inhalt geprüft. Die
[Materialseite](materialien.html) stellt feste Webadressen mit nativen
Download-Schaltflächen bereit; die Downloadumgebung auf dem Gerät des Autors
wurde damit nicht unabhängig geprüft.

Der Lehrkräfteband ergänzt das Schüler-Skriptum. Er erläutert den medizinischen
Zusammenhang, Protonierung und Wechselwirkungen, experimentelle und KI-basierte
Strukturgewinnung sowie den Weg durch sämtliche Stationen. Vorschläge für die
Unterrichtsplanung, Erwartungshorizonte und häufige Fehlvorstellungen unterstützen
die erste Durchführung. Der Band ist mit V0.5e vom Autor freigegeben; eine
Erprobung mit einer Klasse ist ein eigener nächster Schritt.

### AlphaFold als dokumentierte Fallstudie

Alle fünf ausgegebenen AF3-Modelle wurden nachgeprüft und behalten S-Ibuprofen.
Die App zeigt **Servermodell 0**, die erste ausgelieferte Datei, ohne Auswahl
anhand ihrer Nähe zum Experiment. Der Server verwendete neutrales Ibuprofen
und Strukturvorlagen; Boltz verwendete das Carboxylat und keine Strukturvorlagen.
Dies ist ein Vergleich konkreter Arbeitsabläufe, kein kontrollierter Benchmark
und kein allgemeiner Nachweis einer Überlegenheit oder eines Experimentersatzes.

Für AF3 werden **0,29 Å** bei ausdrücklich austauschbarer Sauerstoffzuordnung und
**0,85 Å** bei striktem neutralem COOH-Graphen gemeinsam ausgewiesen. Beide Werte
verwenden dieselben Koordinaten nach demselben Proteinfit. Die Kontaktlinien
gehören zur jeweils aktiven Quelle; in AF3 führen beide zum zugeordneten Atom
O1. [Prüfbericht und alle fünf Ergebnisse](docs/af3/20261204-cox2-ibuprofen/COX_AF3_Nachpruefung_20261204.md)
erläutern die beiden Zahlen und die konkreten Kontakte.

Die AF3-Ausgaben und abgeleiteten Darstellungsdaten unterliegen den
[AlphaFold Server Output Terms of Use](https://alphafoldserver.com/output-terms).
Quellen- und Bedingungshinweise bleiben in Abbildung, Legende und Protokoll
enthalten. Für die Anzeige wurde der ganze Komplex starr am Protein ausgerichtet;
seine innere Geometrie wurde nicht verändert.

Die [V0.5e-Abnahme](docs/V0.5e_ABNAHME.md) konzentriert sich auf die vierte Quelle,
ihre Exporte und den Lehrkräfteband. Die erfolgreiche V0.5d-Prüfung wird nicht
vollständig wiederholt. Weitere GPU-Läufe und Aspirin sind für den
Artikelabschluss nicht erforderlich.

### Freigegebene Matrix und Lernweg

- **Bindungslagen beobachten:** Alle acht Darstellungen verwenden einen
  gemeinsamen räumlichen Bezugsrahmen. Quellen- und Kombinationswechsel
  erhalten die Blickrichtung; die experimentelle Wirkstofflage lässt sich
  im jeweiligen KI-Modell überlagern. Enzym, Wirkstoff und Tierart bleiben
  sichtbar zugeordnet.
- **Eine Seitenkette vergleichen:** Isoleucin in COX-1 und Valin in COX-2
  werden an der historischen Vergleichsposition 523 hervorgehoben. Die
  tatsächlichen Restnummern stammen aus dem jeweiligen Datensatz.
- **Hemmung gesondert beurteilen:** Die Karte mit experimentellen
  IC50-Werten aus Warner et al. (1999) verwendet ausschließlich COX-1 und
  WHMA-COX-2. Die Studie untersucht menschliches Material; ihre Werte werden
  nicht aus den Mausmodellen oder deren RMSD berechnet.

Eigene Notizen bleiben frei formuliert. Atomabstände, Matrixprotokoll,
Bild und Bildlegende nennen ihre Quellen. Die optionale Animation erreicht
jeweils die gespeicherte Endlage; Weg und Geschwindigkeit bleiben gestaltet.
Zwischenlagen erhalten keine wissenschaftlichen Messwerte oder Exporte.
Der [KI-Vergleich](comparison.html?v=0.5e) bewahrt Lauf 1 als statisches
R-Fehlerbeispiel und den geprüften zweiten S-Lauf; AlphaFold ergänzt die vierte Quelle.

### Berechnungsstand: alle vier Kombinationen geprüft

Die Ergebnisse sind für den jeweils gekennzeichneten räumlichen Lernvergleich
verwertbar. Alle KI-Eingaben verwenden Maus-Sequenzen. Die COX-1-Referenzen
stammen vom Schaf, die COX-2-Referenzen von der Maus.

| Kombination | Befund und Prüfbericht |
| --- | --- |
| Maus-COX-2 / S-Ibuprofen | S erhalten; Pose-RMSD 0,715 Å zu 4PH9 nach 549-Cα-Fit. [Zweiter Pilotlauf](docs/pilots/20261203T080559Z-02e182a1/COX_Pilot_Nachpruefung_V0.4c.md). |
| Maus-COX-2 / Celecoxib | Pose-RMSD 0,523 Å zu 3LN1-A. [Celecoxib-Nachprüfung](docs/matrix-runs/20261203T091200Z-4c7eb3dd/COX2_Celecoxib_Nachpruefung_V0.5a.md). |
| Maus-COX-1 / S-Ibuprofen | S erhalten; Pose-RMSD 0,624 Å zu **Schaf-1EQG-A** nach 548-Cα-Fit. [COX-1/Ibuprofen-Nachprüfung](docs/matrix-runs/20261203T105057Z-73451450/COX1_Ibuprofen_Nachpruefung_V0.5a.md). |
| Maus-COX-1 / Celecoxib | Neutraler, achiraler Ligand; Pose-RMSD 0,810 Å zu **Schaf-3KK6-A** nach 548-Cα-Fit. [COX-1/Celecoxib-Nachprüfung](docs/matrix-runs/20261203T154242Z-18c5c05e/COX1_Celecoxib_Nachpruefung_V0.5a.md). |

Die Werte beschreiben jeweils den räumlichen Vergleich nach Proteinüberlagerung,
ohne nachträgliche Anpassung des Liganden. Wegen verschiedener Experimente,
Konstrukte und teilweise Tierarten bilden sie **keine Rangliste der
Vorhersagequalität oder Hemmwirkung**. Lokale Kontakte und Häm-Koordination
bleiben dokumentierte Modellgrenzen. Für das vereinbarte Lernziel ist
**kein weiterer GPU-Lauf erforderlich**.

Die [Berechnungsübersicht V0.5a](docs/V0.5a_BERECHNUNGEN.md) bewahrt
Notebooks und Ergebnisse. Das [fortgeschriebene Konzept](docs/V0.5_KONZEPT_VERGLEICH_ANIMATION.md)
ordnet die gemeinsame Darstellung, die drei Aufgaben und die unabhängigen
Hemmungsdaten ein. Die früheren wissenschaftlichen Prüfberichte werden
durch die neue Oberfläche nicht nachträglich umgeschrieben.

Die folgenden Versionsabschnitte bewahren **historische Arbeitsstände**
und die damals getroffenen Entscheidungen. Maßgeblich für den aktuellen
Stand ist die Fortschreibung oben.

## V0.4b.2 – erster GPU-Pilot und getrennte Ergebnisprüfung

**Der erste reale Boltz-Lauf liegt vor.** Der Autor hat den Pilot `20261202T211155Z-d6261d9c` auf einer Tesla T4 ausgeführt und die Originalrückgabe bereitgestellt. Unser Validator lud zunächst unnötig ein optionales Objektfeld der Boltz-NPZ-Datei. Nach dem gezielten Fix besteht das unveränderte Paket die technische Vollständigkeitsprüfung; `allow_pickle=False` bleibt erhalten.

**Die vorhergesagte Ibuprofen-Geometrie ist jedoch R statt des vorgegebenen S.** Dieser Befund wurde unabhängig aus den Originalkoordinaten geprüft. Die Pose erhält keine wissenschaftliche oder App-Import-Freigabe. Die App bleibt auf ihrer freigegebenen experimentellen Referenz. Der [Nachprüfungsbericht V0.4b.2](docs/pilots/20261202T211155Z-d6261d9c/COX_Pilot_Nachpruefung_V0.4b2.md) dokumentiert den technischen Erfolg, die gute Proteinüberlagerung, den Stereofehler und den begrenzten Folgeplan. Für die Validator-Korrektur ist kein erneuter GPU-Lauf erforderlich.

## V0.4b – Medizinischer Einstieg, Ibuprofenchemie und ausführbarer Pilotweg

**Lernbegleitung vom Autor freigegeben (02.12.2026): „1–3 bestanden, V0.4b-Lernbegleitung freigegeben.“** Der Autor bestätigt den didaktischen Mehrwert der Ergänzungen für Einstieg und Einordnung. Das Forschungsskriptum V1.1 ergänzt den lebensweltlichen Zusammenhang zwischen COX-Hemmung, erwünschter Wirkung und möglichen Nebenwirkungen. COX-1 und COX-2 werden mit ihren Schutz- und Regulationsfunktionen erklärt. Der Vergleich mit Celecoxib führt zur Frage nach Selektivität, ohne aus einer Struktur die klinische Wirksamkeit oder Sicherheit abzuleiten.

In Station 3 zeigt eine eigens erzeugte Strukturabbildung S-Ibuprofen als neutrale Carbonsäure und als Carboxylat mit derselben S-Konfiguration. Der überwiegend unpolare Kohlenwasserstoffbereich und die polare beziehungsweise geladene Gruppe sind markiert. Der Text unterscheidet wässriges Milieu bei etwa pH 7,4 von der lokalen Umgebung einer Bindungstasche. Die Gesamtladung −1 ist beim Carboxylat über beide Sauerstoffatome verteilt. Atomabstände bleiben geometrische Hinweise und werden nicht als Bindungsenergie oder Rangfolge der Kontaktstärken ausgegeben.

| Lernmaterial V1.1 | Verwendung |
|---|---|
| [HTML-Lesefassung](docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.1.html) | Parallel zur App lesen; Abbildung direkt eingebettet |
| [PDF, 14 A4-Seiten](docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.1.pdf) | Vorbereiten und ausdrucken |
| [Markdown](docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.1.md) | Text weiterbearbeiten |
| [Materialpaket als ZIP](docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.1_Material.zip) | Markdown mit zugehöriger Abbildung, PDF und eigenständiger HTML-Datei |
| [Abbildungsquellen und Konventionen](docs/unterricht/IBUPROFEN_ABBILDUNG_QUELLEN.md) | Stereochemie, Ladung, Darstellungsregeln und Reproduktion nachvollziehen |

Die App verlinkt auf V1.1 und nennt V0.4b in neuen Exporten. V0.3- und V0.4a-Ansichtsdateien bleiben bei gültigen Referenzwerten importierbar. Der damalige Speicherbereich für Forschungsnotizen bleibt gleich; bei derselben Website-Adresse und demselben Browserprofil bleiben vorhandene Notizen erhalten. Experimentelle Daten und 3D-Viewer bleiben unverändert.

Für den KI-Piloten gibt es ein [GPU-Notebook V0.4b.1](notebooks/COX_LAB_Boltz2_Pilot_V0.4b.1.ipynb), einen Lauf-Runner und einen getrennten Rückgabevalidator. **Der Startweg wurde korrigiert:** aktuelle Colab-Laufzeit verwenden; das passende Python 3.12 wird getrennt eingerichtet. Die zuvor empfohlene ältere Laufzeit blieb bei der Autorenprüfung vor der Codeausführung hängen. [Kurzanleitung und Prüfstand](docs/V0.4b1_COLAB_START.md) erklären die Änderung. Der Ablauf fixiert Eingaben und Softwarequellen und bereitet ein überprüfbares Rückgabepaket vor. Der inzwischen tatsächlich ausgeführte erste Lauf und seine fehlende fachliche Freigabe sind oben unter V0.4b.2 dokumentiert. Ein technisch vollständiges Paket ist noch keine Freigabe einer KI-Pose. Einzelheiten zum Laufweg stehen im [Pilotprotokoll V0.4b](docs/V0.4b_KI_PILOT.md), die kurze Autorenprüfung im [Abnahmeprotokoll V0.4b](docs/V0.4b_ABNAHME.md).

## V0.4a – Lernbegleitung und Vorbereitung des KI-Piloten

**Grundsätzlich vom Autor freigegeben (02.12.2026).** Die Einbindung und Begleitung durch die Stationen sind bestätigt. Ergänzungen zu COX-1/COX-2, medizinischer Bedeutung und pH-abhängiger Ibuprofenchemie folgen in V0.4b. Das SEK2-Forschungsskriptum erklärt die fachlichen Voraussetzungen des Referenzwegs und begleitet jede der fünf Forschungsstationen. Es liegt als [Markdown](docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.0.md), [PDF](docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.0.pdf) und [HTML-Lesefassung](docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.0.html) vor. In der App führen ein allgemeiner Einstieg und ein Link je Forschungsstation zum passenden Abschnitt. Untereinheit A ist der Pflichtweg; B und Bildexport sind Wahlvertiefungen. Eigene Vermutungen und Ergebnisse werden nicht durch ausgefüllte Lösungen vorweggenommen.

Die experimentelle Referenz bleibt der Untersuchungsgegenstand. Vorhandene V0.3-Notizen bleiben bei derselben Website-Adresse und demselben Browserprofil erhalten; V0.3-Ansichtsdateien können weiter eingelesen werden. Neue Exporte nennen V0.4a. Der Inhalt und die Atomkoordinaten des geprüften Referenzbestands bleiben unverändert.

Parallel bereitet V0.4a genau einen dokumentierten Boltz-2-Piloten vor: geprüftes 4PH9-Proteinkonstrukt, explizite S-Ibuprofen-Eingabe, Häm, Laufplan, Restzuordnung und Provenienzvorlage. **Es wurde noch kein neuer Boltz-Lauf ausgeführt und keine neue KI-Pose in die Schüler-App aufgenommen.** GPU-Umgebung, tatsächlich verwendetes MSA, Checkpoint und Originalausgaben sind vor dem späteren Vergleich nachzuweisen. Das [Pilotprotokoll](docs/V0.4a_KI_PILOT.md) erläutert Eingaben, Prüfungen und Modellannahmen; das [Abnahmeprotokoll](docs/V0.4a_ABNAHME.md) trennt diese Vorbereitung von der Lernbegleitung.

## V0.3 – Forschungsweg und Artikelabbildung

**Autorenprüfung bestanden (02.12.2026):** Der Autor bestätigt „1-3 bestanden“ sowie sämtliche Bedienungsschritte und den vollständigen Forschungsablauf. Damit sind auch die neuen Export- und Importfunktionen auf einem WebGL-fähigen Gerät geprüft. Als nächste didaktische Ergänzung ist ein ausführlicheres SEK2-Forschungsskriptum beauftragt; eine Erprobung mit Lernenden liegt noch nicht vor.

**Leitfrage:** Was zeigt die Lage von S-Ibuprofen in Maus-COX-2 – und welche Aussage über seine Wirkung braucht zusätzliche Experimente?

Über **Forschungsprotokoll** führen die Stationen Vermuten, Beobachten, Erklären, Gegenprüfen und Schlussfolgern durch das Beispiel. Freitexte bleiben freiwillig; die Modellbedienung ist jederzeit zugänglich. Notizen werden im Browser gespeichert. Die Schaltfläche **Messwerte übernehmen** hält die aktuell gewählte Untereinheit ausdrücklich fest; A und B bleiben im Protokoll getrennt. **Protokoll als Markdown** sichert Notizen, gewählte Messwerte, Originalatom-IDs und Quellen.

Über **Abbildung & Ansicht** lassen sich feste Ausgangsansichten wählen, eine PNG-Vorschau mit 2400 × 1800 Pixeln erzeugen und Bild, passende Legende sowie eine Ansichtsdatei herunterladen. Die JSON-Datei speichert Kamera, Auswahl, ursprünglichen Bildausschnitt und Referenzprüfsummen. Beim Import werden Messwerte und Legende wieder aus den geprüften Daten erzeugt.

Ein direkt verwendbarer **Abbildungsentwurf mit 3600 × 2000 Pixeln und passendem SVG** liegt zusätzlich unter [docs/figures](docs/figures/COX_LAB_V03_4PH9_Artikel_Legende.md). Er zeigt beide Proteinuntereinheiten als Cα-Spuren und zwei ausgewählte Atomabstände. Ein dokumentiertes Plot-Skript erzeugt ihn aus den Originalkoordinaten; er ist eine orthogonale Projektion, kein Screenshot der App.

Prüfungen und konkrete Grenzen stehen in [V0.3_ABNAHME.md](docs/V0.3_ABNAHME.md). Der Forschungsweg wurde im Browser einschließlich Notizen, Neuladen, A/B-Übernahme und tatsächlichem Markdown-Download geprüft. Die ergänzende Autorenprüfung bestätigt die interaktive PNG-Ausgabe und die Wiederherstellung gespeicherter Ansichten. Die separate Artikelabbildung wurde visuell geprüft und ist reproduzierbar.

## Experimentelle Grundlage des Referenzlabors

Das Referenzlabor (`index.html`) verwendet den geprüften **V0.2a-Datensatz von Maus-COX-2 mit S-Ibuprofen, PDB 4PH9**. Sie lädt ursprüngliche Atomkoordinaten, explizite Ligandenbindungen und geprüfte Restzuordnungen. Die freie Darstellung bietet drei Ansichten:

1. **Orientieren:** Protein, S-Ibuprofen und Häm im Überblick erkennen.
2. **Bindungstasche:** Die ursprüngliche Bindungslage mit benachbarten Proteinresten untersuchen.
3. **Kontakte messen:** Drei ausdrücklich gewählte Atompaare vergleichen; die Messlinie und Beschriftungen folgen den tatsächlichen Originalatomen.

Die Ansicht bietet einen Wechsel zwischen Untereinheit A/B, die zuschaltbare Partneruntereinheit, Wasser, Beschriftungen, Dreh- und Zoomschaltflächen sowie einen reproduzierbaren Kamera-Reset. Ein Informationsdialog erläutert Herkunft, Nummerierung und Aussagegrenzen. Die vollständige Autorenfreigabe der Referenzansicht steht in [V0.2b_ABNAHME.md](docs/V0.2b_ABNAHME.md).

| Einstieg | Zweck |
|---|---|
| [Forschungsweg V0.3](docs/V0.3_FORSCHUNGSWEG.md) | Arbeitsauftrag mit getrennten Hinweisen für die Lehrkraft |
| [Artikelübergabe V0.3](docs/V0.3_ARTIKEL_UEBERGABE.md) | CX-01–CX-06, Kurzbefund, Dateien und Legende für den separaten Artikelchat |
| [Prüfstand V0.3](docs/V0.3_ABNAHME.md) | Neue Funktionen, automatische Prüfungen und bestandene Autorenprüfung |
| [Artikelabbildung PNG](docs/figures/COX_LAB_V03_4PH9_Artikel.png) · [SVG](docs/figures/COX_LAB_V03_4PH9_Artikel.svg) | Wissenschaftliche Koordinatendarstellung mit zwei Teilbildern |
| [Abnahme V0.2b](docs/V0.2b_ABNAHME.md) | Implementierter Umfang, Prüfungen und kurze Anleitung zur Durchsicht |
| [Messpunkte V0.2b](docs/V0.2b_MESSPUNKTE.md) | Exakte Atome, Abstände, Rundung und Anzeigeauswahl |
| [4PH9-Datenkarte](data/4ph9/0.2a/README.md) | Experimentelle Referenz und ihre Grenzen |
| [Datenformat V0.2a](docs/DATENFORMAT_V0.2a.md) | Verbindliche Identitäten, Nummerierungen und Quelldaten |
| [Darstellung und Drittanbieter](docs/THIRD_PARTY.md) | Lokal gespeicherte 3Dmol-Version, Lizenz und wissenschaftlicher Darstellungsadapter |
| [Entwicklungsplan](docs/ENTWICKLUNGSPLAN.md) | Weitere Etappen bis zum Artikelpfad und späteren KI-Vergleich |

Die menschliche Referenzsequenz dient ausschließlich der homologen Positionszuordnung; die experimentelle Struktur stammt von der Maus. Ein Abstand misst keine Bindungsstärke. Affinität, Hemmung und Vorhersagekonfidenz erhalten keine erfundenen Werte. Die frühere Datei `cox_embedded_data.js` wird von der neuen Oberfläche nicht geladen und nicht in den Web-Build übernommen.

## Forschungsskriptum aktualisieren

Die aktuelle gemeinsame Inhaltsquelle ist `docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.2.md`. Frühere Fassungen bleiben als historische Artefakte erhalten. `python3 scripts/build_research_guide.py` setzt daraus PDF, HTML und das Materialpaket; `--check` prüft die bytegleiche Reproduktion ohne Schreibzugriff. Die optionalen Abhängigkeiten stehen in `requirements-guide.txt` (ReportLab, Pandoc und Liberation Sans). Die Ibuprofen-Abbildung wird separat mit `python3 scripts/build_ibuprofen_guide_figure.py` erzeugt; auch dieser Generator unterstützt `--check`. Dafür werden RDKit aus `requirements-data.txt` und Inkscape 1.4 verwendet. Die Browser-Anwendung benötigt diese Werkzeuge nicht. Nach inhaltlichen oder gestalterischen Änderungen sind alle PDF-Seiten erneut visuell zu kontrollieren.

## Lokal starten

### Lehrkräfteband aktualisieren

Die gemeinsame Textquelle ist `docs/unterricht/COX_LAB_Lehrkraefteband_V1.0.md`.
Die Druckfassung umfasst 30 A4-Seiten mit 13 Kapiteln und sieben Abbildungen.
Der eigenständige HTML-Band bettet die Bilder ein; das Materialpaket enthält
zusätzlich die bearbeitbare Markdown-Datei sowie PNG- und SVG-Abbildungen.

```bash
python3 scripts/build_teacher_figures.py
python3 scripts/build_teacher_guide.py
python3 scripts/build_teacher_guide.py --check
```

Dafür werden die optionalen Pakete aus `requirements-guide.txt`, Pandoc und
DejaVu Sans benötigt. Die chemische Abbildung wird unverändert aus dem bereits
geprüften Schülermaterial übernommen. Neue Figuren beruhen auf Quellendaten
beziehungsweise benannten Fachquellen; ihre Prüfsummen und Herkunft stehen in
`docs/unterricht/lehrkraefte_v1/figures-manifest.json`. Nach Änderungen an Text
oder Satz sind die PDF-Seiten erneut visuell zu kontrollieren.

### Browser-Anwendung

Benötigt werden Node.js ab Version 20 für Tests/Build und ein gewöhnlicher lokaler Webserver. Die Browser-Anwendung selbst hat keinen Serverteil. Bibliothek, Stile und Strukturdaten liegen lokal im Repository; es ist keine Script-CDN-Verbindung erforderlich.

```bash
npm test
npm run build
python3 -m http.server 8000 --directory dist
```

Danach `http://localhost:8000/` im Browser öffnen. Ein Doppelklick auf `index.html` mit `file://` genügt nicht, weil der Browser die Referenzdateien per `fetch` lädt. Das Build-Skript kopiert die benötigten Dateien nach `dist/`; es verändert keine wissenschaftlichen Quellen. Die Dateien funktionieren auch unter einem Unterverzeichnis wie einer GitHub-Pages-Projektadresse.

Die 3D-Darstellung benötigt einen funktionsfähigen WebGL-Renderpfad. Bei einem Grafikfehler bleiben im Referenzlabor Quellenangaben, Untereinheitenwechsel und die Abstände als Tabelle verfügbar. Die Matrix stellt Quellen und Hemmungsdaten auch unabhängig von der 3D-Darstellung bereit. Die Anwendung verwendet keinen Analyse- oder Telemetriedienst.

## Prüfungen

```bash
# Referenzlogik und Renderer-Adapter
npm test

# Unveränderten wissenschaftlichen Bestand überprüfen (Python 3.12)
python3 -m pip install -r requirements-data.txt
python3 scripts/build_reference_4ph9.py --check
python3 -m unittest discover -s tests -v

# Statische App mit allen lokalen Ressourcen erzeugen
npm run build
```

Die Datentests verwenden Original-mmCIF, FASTAs, CCD-Dateien und den ursprünglichen wwPDB-Bericht als Vergleichsquellen. Ein vollständiger V0.2a-Neubau reproduziert alle sechs generierten Datendateien bytegenau. Die Oberfläche prüft Dateigrößen und bei verfügbarem Web-Crypto die SHA-256-Werte der vier geladenen Datendateien gegen das Manifest.

Die [V0.2a-Quelldaten](data/4ph9/0.2a/manifest.json) bleiben unverändert. Die Statusfelder in diesem Datenmanifest beschreiben die damalige Datenversion; der Fortschritt der Oberfläche steht getrennt in den Abnahmeprotokollen von V0.2b und V0.3.

### Artikelabbildung reproduzieren

Die Browser-App benötigt diese Python-Bibliotheken nicht. Für den separat erzeugten Artikelentwurf:

~~~bash
python3 -m pip install -r requirements-figure.txt
python3 scripts/build_article_figure.py
python3 scripts/build_article_figure.py --check
~~~

Der zweite Lauf prüft in derselben Umgebung die byte-identische Reproduktion von PNG, SVG, Darstellungsprotokoll und Legende. Die konkrete wissenschaftliche Auswahl und Projektionsmatrizen stehen in der zugehörigen JSON-Datei.

## Quellen

- [RCSB PDB: 4PH9](https://www.rcsb.org/structure/4PH9), Datensatz-DOI [10.2210/pdb4PH9/pdb](https://doi.org/10.2210/pdb4PH9/pdb).
- Zugehörige Strukturpublikation: [10.1016/j.jsb.2014.11.005](https://doi.org/10.1016/j.jsb.2014.11.005).
- [wwPDB-Validierungsbericht](https://files.rcsb.org/validation/view/4ph9_full_validation.pdf); der verwendete XML-Stand ist gespeichert.
- UniProt: [Q05769 – Maus-COX-2](https://www.uniprot.org/uniprotkb/Q05769/entry), [P35354 – menschliche COX-2](https://www.uniprot.org/uniprotkb/P35354/entry).
- CCD: [IBP](https://www.rcsb.org/ligand/IBP), [HEM](https://www.rcsb.org/ligand/HEM).

Konkrete Quellenstände, Abrufzeitpunkte und Prüfsummen stehen im [Datenmanifest](data/4ph9/0.2a/manifest.json).
