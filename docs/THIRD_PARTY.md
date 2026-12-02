# 3D-Darstellung und Drittanbieterkomponenten

## 3Dmol.js 3.0.0

Die Referenzansicht seit V0.2b verwendet **3Dmol.js 3.0.0**, lokal im Repository gespeichert. V0.3 verwendet dieselbe unveränderte Bibliothek. Die Anwendung benötigt beim Laden keine externe Script-CDN-Verbindung. Die Bibliothek wurde unverändert aus dem veröffentlichten npm-Paket übernommen.

| Angabe | Wert |
|---|---|
| Paket | `3dmol@3.0.0` |
| Originalarchiv | [3dmol-3.0.0.tgz](https://registry.npmjs.org/3dmol/-/3dmol-3.0.0.tgz) |
| Abruf | 30. November 2026 |
| Im Bundle ausgewiesener Git-Commit | `b351517bb2616ae627ef35a3d4319a3694ee1f3d` |
| Lizenz | BSD-3-Clause; einschließlich der im Original-Lizenztext aufgeführten integrierten Komponenten |
| Bibliotheksdatei | [vendor/3dmol-3.0.0.min.js](../vendor/3dmol-3.0.0.min.js) |
| Original-Lizenztext | [vendor/3dmol-LICENSE.txt](../vendor/3dmol-LICENSE.txt) |
| Herkunft und Prüfsummen | [vendor/3dmol-manifest.json](../vendor/3dmol-manifest.json) |

Das Paketarchiv wurde vor der Übernahme gegen die im npm-Metadatensatz veröffentlichte SHA-512-Integritätsangabe geprüft. SHA-256 und Dateigrößen der gespeicherten Dateien stehen im Manifest.

Primärquellen: [Projekt](https://github.com/3dmol/3Dmol.js), [npm-Paket](https://www.npmjs.com/package/3dmol/v/3.0.0), [GLModel-Quellcode dieses Versionsstands](https://github.com/3dmol/3Dmol.js/blob/b351517bb2616ae627ef35a3d4319a3694ee1f3d/src/GLModel.ts), [GLViewer-Quellcode dieses Versionsstands](https://github.com/3dmol/3Dmol.js/blob/b351517bb2616ae627ef35a3d4319a3694ee1f3d/src/GLViewer.ts).

Zugehörige Publikation: Rego, N. und Koes, D. (2015), *3Dmol.js: molecular visualization with WebGL*, Bioinformatics 31(8), 1322–1324, [doi:10.1093/bioinformatics/btu829](https://doi.org/10.1093/bioinformatics/btu829).

## Was der Render-Adapter tut

Der Adapter [web/viewer.mjs](../web/viewer.mjs) übersetzt die geprüften V0.2a-Daten in die Darstellungsschnittstelle. Er verwendet dieselben Originalkoordinaten und bewahrt jede ursprüngliche Atom-ID in `properties.coxAtomId`. Ein Element wie `FE` wird nur für die Farbdarstellung in die von 3Dmol erwartete Schreibweise `Fe` übersetzt. Das ursprüngliche Atomobjekt bleibt unverändert.

**Protein:** Der Adapter erzeugt vorübergehend einen ausschließlich aus Protein-ATOM-Datensätzen bestehenden PDB-Text für den Standard-Proteinparser von 3Dmol. Damit werden Proteinbindungen und eine geometrische Sekundärstrukturzuordnung für die Cartoon-Darstellung bereitgestellt. Die ursprünglichen 4PH9-Koordinaten haben drei Dezimalstellen und passen ohne Rundungsverlust in dieses Format. Nach dem Einlesen werden Atomzahl, ursprüngliche Seriennummern, Atomnamen, Restnummern, Ketten, Elemente und sämtliche xyz-Werte gegen die Originalobjekte geprüft. Die endgültigen Render-Atomobjekte erhalten ihre Koordinaten direkt aus `structure.json`. Diese Cartoon-Zuordnung ist eine Darstellungsberechnung und keine neue experimentelle Strukturbestimmung.

**Ibuprofen und Häm:** Diese Atome passieren keinen PDB-Parser und keine Bindungsinferenz. `GLModel.addAtoms` erhält Kopien der Originalatome und den explizit zugeordneten CCD-Bindungsgraphen. Für jede Ibuprofeninstanz sind das 15 Atome und 15 Bindungen; für jede Hämgruppe 43 Atome und 50 komponenteninterne Bindungen einschließlich Metallkoordination. Die vier Fe–N-Koordinationsverbindungen jeder Hämgruppe bleiben im Graphen erhalten, werden jedoch als gestrichelte Verbindungen dargestellt. Externe Metallkontakte aus `_struct_conn` werden nur gezeichnet, wenn beide ursprünglichen Atome in der aktuellen Anzeigeauswahl geladen sind. Diese Darstellung weist dem Eisen keine Oxidationsstufe zu.

**Messlinien:** Die drei auswählbaren Linien verbinden die in [V0.2b_MESSPUNKTE.md](V0.2b_MESSPUNKTE.md) dokumentierten Originalatome. Ihre Länge wird unmittelbar aus diesen Koordinaten berechnet. Sie sind geometrische Messhilfen und keine zusätzlichen chemischen Bindungen. Die Sauerstoffnamen O1/O2 werden entsprechend der jeweiligen Untereinheit beibehalten.

**Ansicht und Filter:** Kameradrehung, Verschiebung und Zoom ändern keine atomaren Koordinaten. `resetView()` stellt den Ausgangsblick für die aktuelle Untereinheit und den gewählten Lernschritt wieder her. Das Umschalten von Beschriftungen, Partner oder Wasser bewahrt den manuell eingestellten Blick. Ein neuer Lernschritt, eine andere Untereinheit oder ein anderes Messpunktpaar erhält einen passenden neuen Ausgangsblick.

Alle gespeicherten V0.2a-Datensätze bleiben erhalten. Die Einführungsansicht lädt die gewählten Proteinuntereinheiten mit Ibuprofen und Häm sowie auf Wunsch Wasser; Zucker und weitere Komponenten werden in dieser Ansicht ausgeblendet. Alternative Atomlagen werden nach der dokumentierten Auswahlregel leer/A behandelt. In der Bindungstaschenansicht dient ein Umkreis von 6 Å um die ursprünglichen Ibuprofenatome zur Auswahl vollständiger benachbarter Proteinreste für den visuellen Kontext. Die Messpunkte selbst werden unabhängig davon über ihre geprüften IDs gewählt.

## Verfügbarkeitsgrenze

Die Anwendung verwendet die offiziell dokumentierte API `createViewerGrid` mit genau einer Zeile und einer Spalte. Dadurch verwendet 3Dmol.js 3.0.0 einen regulären sichtbaren Canvas und den vorgesehenen Versuch von WebGL2, anschließend `experimental-webgl` bzw. WebGL1. Der normale Einzelviewer verwendet bei vorhandenem `OffscreenCanvas` dagegen einen Offscreen-WebGL2-Pfad ohne diesen Fallback. Bei der ersten Browserprüfung lieferte gerade dieser Offscreen-Pfad keinen Kontext. Der Wechsel auf den unterstützten 1×1-Viewer ist eine Bibliothekskonfiguration; Browser- oder GPU-Einstellungen und globale Browserfunktionen werden nicht verändert. Die zurückgegebene Ansicht bleibt ein normaler `GLViewer`; `resize()` passt sie an den Container an, und `destroy()` entfernt beim einzigen Grid-Viewer den zugehörigen Canvas sowie seine Listener und Grafikressourcen. Falls die Erstellung scheitert, entfernt der Adapter den neu angefügten Canvas.

Die interaktive Darstellung benötigt WebGL. Bei fehlendem WebGL oder einem verlorenen Grafik-Kontext zeigt die Anwendung eine verständliche Meldung; Herkunft und numerische Messwerte bleiben in der tabellarischen Ansicht zugänglich. Die 3D-Diagnose ist eine lokale Schnittstelle der Anwendung und sendet keine Daten an externe Dienste.

## V0.3: Ansichtsdateien und PNG-Export

Der Adapter erfasst Auswahl, acht Kamerawerte und die Abmessungen des Ausgangsfensters. Ansichtsdateien enthalten zusätzlich Version, Datenbestand und SHA-256 der Struktur-, Nummerierungs- und Topologiedateien. Importierte Beschriftungstexte oder Messwerte werden nicht als wissenschaftliche Quelle verwendet; die Anwendung erzeugt sie erneut aus ihrem geprüften Referenzbestand.

Der PNG-Export vergrößert vorübergehend den tatsächlichen Render-Canvas über die öffentlichen 3Dmol-Methoden setWidth/setHeight, skaliert Beschriftungen entsprechend und übernimmt die echten Pixel. Ein 2D-Canvas setzt bei abweichendem Seitenverhältnis Ränder hinzu. Der gespeicherte Bildausschnitt bleibt vollständig erhalten. Der Export verändert weder Quellkoordinaten noch den globalen Gerätepixelfaktor; Größe, Kamera und Darstellungsstil werden auch im Fehlerfall wiederhergestellt.

Eine geladene Ansichtsdatei bewahrt den ursprünglichen Fensterausschnitt für den erneuten Export. Bei anderem Bildschirmformat kann die unmittelbare Bildschirmansicht zusätzliche Bereiche zeigen; die PNG-Ausgabe verwendet den gespeicherten Ausschnitt. Daten, Auswahl und Kamera sind reproduzierbar. Bitidentische Rasterbilder über unterschiedliche Browser, Schriften und GPUs hinweg werden nicht zugesichert.

Primärdokumentation: [pngURI](https://3dmol.csb.pitt.edu/doc/glviewer/index.html#pnguri), [getView](https://3dmol.csb.pitt.edu/doc/glviewer/index.html#getview), [setWidth](https://3dmol.csb.pitt.edu/doc/glviewer/index.html#setwidth). Der Einsatz wurde mit dem oben fixierten Bibliotheksstand abgeglichen.

Das separat erzeugte Artikel-PNG/SVG benutzt Python/Matplotlib für eine dokumentierte orthogonale Projektion der Originalkoordinaten. Es ist kein Screenshot des WebGL-Viewers. Sein Darstellungsprotokoll steht direkt bei den [Abbildungsdateien](figures/COX_LAB_V03_4PH9_Artikel.json).
