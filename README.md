# COX-LAB

Eine Lernumgebung für den Chemieunterricht der Sekundarstufe II: Proteinstrukturen untersuchen, gebundene Moleküle betrachten und die Aussagekraft von Strukturmodellen verstehen.

## V0.4e freigegeben; V0.4e.1 mit gezieltem Animationsfeinschliff

**3. Dezember 2026:** Der Autor hat alle fünf Prüfgruppen der Animation
bestanden und **V0.4e ausdrücklich freigegeben**. Die Änderungen wurden mit
[PR #12](https://github.com/ekerzendorfer/COX_LAB/pull/12) auf `main` übernommen
(Merge `24e1ac1b48f56b951f88040831b7126b68724d80`). Auch der zugrunde liegende
KI-Vergleich V0.4d ist abgenommen. Eine Erprobung mit einer Schulklasse
bleibt davon getrennt.

Die [Vergleichsansicht V0.4e.1](comparison.html?v=0.4e.1) greift drei
konkrete Wünsche aus der Sichtprüfung auf:

- Die Proteinoption gilt auch während der schematischen Bewegung. Ohne
  Zurücknehmen bleibt das Protein als durchscheinender Kontext sichtbar;
  der ausdrücklich geöffnete Taschenausschnitt hält den Wirkstoff erkennbar.
- Am regulären Ende und bei „Direkt zur Endlage“ bleibt die Blickrichtung
  erhalten. Wirkstoff, Arg120 und Tyr355 behalten ihre räumliche Lage.
- In dieser Ansicht erscheint der gewählte Atomabstand mit Messlinie und,
  wenn aktiviert, Beschriftungen. Beide Aminosäuren bleiben sichtbar.

Die Originalkoordinaten bleiben unverändert. Zwischenlagen erhalten keine
Messwerte oder Exporte. Lauf 1 bleibt das statische R-Fehlerbeispiel.
[Kurze Abnahme V0.4e.1](docs/V0.4e_1_ABNAHME.md) und
[ausfüllbares HTML-Prüfprotokoll](docs/COX_LAB_Pruefprotokoll_V0.4e_1.html)
bündeln **drei gezielte, noch offene Sichtprüfungen**. Die bereits
bestandene V0.4e-Prüfung muss nicht vollständig wiederholt werden.

### Berechnungsmatrix: alle vier Kombinationen geprüft

Die Ergebnisse sind für den jeweils gekennzeichneten räumlichen Lernvergleich
verwertbar. Die COX-1-Referenzen stammen vom Schaf, die KI-Modelle von der Maus.

| Kombination | Befund und Prüfbericht |
| --- | --- |
| Maus-COX-2 / S-Ibuprofen | S erhalten; Pose-RMSD 0,715 Å zu 4PH9 nach 549-Cα-Fit. [Zweiter Pilotlauf](docs/pilots/20261203T080559Z-02e182a1/COX_Pilot_Nachpruefung_V0.4c.md). |
| Maus-COX-2 / Celecoxib | Pose-RMSD 0,523 Å zu 3LN1-A. [Celecoxib-Nachprüfung](docs/matrix-runs/20261203T091200Z-4c7eb3dd/COX2_Celecoxib_Nachpruefung_V0.5a.md). |
| Maus-COX-1 / S-Ibuprofen | S erhalten; Pose-RMSD 0,624 Å zu **Schaf-1EQG-A** nach 548-Cα-Fit. [COX-1/Ibuprofen-Nachprüfung](docs/matrix-runs/20261203T105057Z-73451450/COX1_Ibuprofen_Nachpruefung_V0.5a.md). |
| Maus-COX-1 / Celecoxib | Neutraler, achiraler Ligand; Pose-RMSD 0,810 Å zu **Schaf-3KK6-A** nach 548-Cα-Fit. [COX-1/Celecoxib-Nachprüfung](docs/matrix-runs/20261203T154242Z-18c5c05e/COX1_Celecoxib_Nachpruefung_V0.5a.md). |

Die Werte beschreiben jeweils den räumlichen Vergleich nach Proteinüberlagerung,
ohne nachträgliche Anpassung des Liganden. Wegen verschiedener Experimente,
Konstrukte und teilweise Tierarten bilden sie **keine Rangliste der
Vorhersagequalität**. Lokale Kontakte und Häm-Koordination bleiben dokumentierte
Modellgrenzen; Hemmstärke und Selektivität werden daraus nicht abgeleitet.
Für das vereinbarte Lernziel ist **kein weiterer GPU-Lauf erforderlich**.

Die [Berechnungsübersicht V0.5a](docs/V0.5a_BERECHNUNGEN.md) hält sämtliche
Notebooks und Ergebnisse fest. Als nächster größerer Schritt folgt die
Wirkstoff-/Enzymmatrix mit den vier geprüften Kombinationen. Die jetzige
Vergleichsansicht zeigt weiterhin den freigegebenen COX-2/Ibuprofen-Lernweg.
Das [fortgeschriebene Konzept](docs/V0.5_KONZEPT_VERGLEICH_ANIMATION.md)
ordnet die nächste Erweiterung ein.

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

Die App verlinkt auf V1.1 und nennt V0.4b in neuen Exporten. V0.3- und V0.4a-Ansichtsdateien bleiben bei gültigen Referenzwerten importierbar. Der Speicherbereich für Forschungsnotizen bleibt gleich; bei derselben Website-Adresse und demselben Browserprofil bleiben vorhandene Notizen erhalten. Experimentelle Daten und 3D-Viewer bleiben unverändert.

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

## Experimentelle Grundlage

Die Oberfläche verwendet den geprüften **V0.2a-Datensatz von Maus-COX-2 mit S-Ibuprofen, PDB 4PH9**. Sie lädt ursprüngliche Atomkoordinaten, explizite Ligandenbindungen und geprüfte Restzuordnungen. Die freie Darstellung bietet drei Ansichten:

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

Die gemeinsame Inhaltsquelle ist `docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.1.md`. `python3 scripts/build_research_guide.py` setzt daraus PDF, HTML und das Materialpaket; `--check` prüft die bytegleiche Reproduktion ohne Schreibzugriff. Die optionalen Abhängigkeiten stehen in `requirements-guide.txt` (ReportLab, Pandoc und Liberation Sans). Die Ibuprofen-Abbildung wird separat mit `python3 scripts/build_ibuprofen_guide_figure.py` erzeugt; auch dieser Generator unterstützt `--check`. Dafür werden RDKit aus `requirements-data.txt` und Inkscape 1.4 verwendet. Die Browser-Anwendung benötigt diese Werkzeuge nicht. Nach inhaltlichen oder gestalterischen Änderungen sind alle PDF-Seiten erneut visuell zu kontrollieren.

## Lokal starten

Benötigt werden Node.js ab Version 20 für Tests/Build und ein gewöhnlicher lokaler Webserver. Die Browser-Anwendung selbst hat keinen Serverteil. Bibliothek, Stile und Strukturdaten liegen lokal im Repository; es ist keine Script-CDN-Verbindung erforderlich.

```bash
npm test
npm run build
python3 -m http.server 8000 --directory dist
```

Danach `http://localhost:8000/` im Browser öffnen. Ein Doppelklick auf `index.html` mit `file://` genügt nicht, weil der Browser die Referenzdateien per `fetch` lädt. Das Build-Skript kopiert die benötigten Dateien nach `dist/`; es verändert keine wissenschaftlichen Quellen. Die Dateien funktionieren auch unter einem Unterverzeichnis wie einer GitHub-Pages-Projektadresse.

Die 3D-Darstellung benötigt einen funktionsfähigen WebGL-Renderpfad. Bei einem Grafikfehler bleiben Quellenangaben, Untereinheitenwechsel und die Abstände als Tabelle verfügbar. Die Anwendung verwendet keinen Analyse- oder Telemetriedienst.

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
