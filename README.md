# COX-LAB

Eine Lernumgebung für den Chemieunterricht der Sekundarstufe II: Proteinstrukturen untersuchen, gebundene Moleküle betrachten und die Aussagekraft von Strukturmodellen verstehen.

## V0.2b – experimentelle Referenzansicht

**Prüfstand:** Im letzten Prüflauf bestanden 12 JavaScript-Tests und 17 Referenzdatentests. Oberfläche, Quellenprüfung und Datenbedienung wurden im Browser geprüft. Der Autor hat anschließend über GitHub Pages eine funktionierende 3D-Darstellung, Drehen und Zoomen, die Sichtbarkeit beider Untereinheiten sowie verständliche und umsetzbare Lernschritte bestätigt. Für die vollständige visuelle Abnahme sind die Messlinien beim A/B-Wechsel und das Rücksetzen beziehungsweise Beibehalten der Kamera noch nicht ausdrücklich bestätigt. Die Weiterentwicklung zu V0.3 kann auf diesem Stand aufbauen.

Die neue Oberfläche verwendet den geprüften **V0.2a-Datensatz von Maus-COX-2 mit S-Ibuprofen, PDB 4PH9**. Sie lädt ursprüngliche Atomkoordinaten, explizite Ligandenbindungen und geprüfte Restzuordnungen. Die Darstellung besteht aus drei Lernschritten:

1. **Orientieren:** Protein, S-Ibuprofen und Häm im Überblick erkennen.
2. **Bindungstasche:** Die ursprüngliche Bindungslage mit benachbarten Proteinresten untersuchen.
3. **Kontakte messen:** Drei ausdrücklich gewählte Atompaare vergleichen; die Messlinie und Beschriftungen folgen den tatsächlichen Originalatomen.

Die Ansicht bietet einen Wechsel zwischen Untereinheit A/B, die zuschaltbare Partneruntereinheit, Wasser, Beschriftungen, Dreh- und Zoomschaltflächen sowie einen reproduzierbaren Kamera-Reset. Ein Informationsdialog erläutert Herkunft, Nummerierung und Aussagegrenzen. Prüfstand, Autorenrückmeldung und die zwei verbleibenden visuellen Detailprüfungen stehen in [V0.2b_ABNAHME.md](docs/V0.2b_ABNAHME.md).

| Einstieg | Zweck |
|---|---|
| [Abnahme V0.2b](docs/V0.2b_ABNAHME.md) | Implementierter Umfang, Prüfungen und kurze Anleitung zur Durchsicht |
| [Messpunkte V0.2b](docs/V0.2b_MESSPUNKTE.md) | Exakte Atome, Abstände, Rundung und Anzeigeauswahl |
| [4PH9-Datenkarte](data/4ph9/0.2a/README.md) | Experimentelle Referenz und ihre Grenzen |
| [Datenformat V0.2a](docs/DATENFORMAT_V0.2a.md) | Verbindliche Identitäten, Nummerierungen und Quelldaten |
| [Darstellung und Drittanbieter](docs/THIRD_PARTY.md) | Lokal gespeicherte 3Dmol-Version, Lizenz und wissenschaftlicher Darstellungsadapter |
| [Entwicklungsplan](docs/ENTWICKLUNGSPLAN.md) | Weitere Etappen bis zum Artikelpfad und späteren KI-Vergleich |

Die menschliche Referenzsequenz dient ausschließlich der homologen Positionszuordnung; die experimentelle Struktur stammt von der Maus. Ein Abstand misst keine Bindungsstärke. Affinität, Hemmung und Vorhersagekonfidenz erhalten keine erfundenen Werte. Die frühere Datei `cox_embedded_data.js` wird von der neuen Oberfläche nicht geladen und nicht in den Web-Build übernommen.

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

Die [V0.2a-Quelldaten](data/4ph9/0.2a/manifest.json) bleiben unverändert. Die Statusfelder in diesem Datenmanifest beschreiben die damalige Datenversion; der Fortschritt der neuen Oberfläche wird getrennt in der V0.2b-Abnahmedokumentation geführt.

## Quellen

- [RCSB PDB: 4PH9](https://www.rcsb.org/structure/4PH9), Datensatz-DOI [10.2210/pdb4PH9/pdb](https://doi.org/10.2210/pdb4PH9/pdb).
- Zugehörige Strukturpublikation: [10.1016/j.jsb.2014.11.005](https://doi.org/10.1016/j.jsb.2014.11.005).
- [wwPDB-Validierungsbericht](https://files.rcsb.org/validation/view/4ph9_full_validation.pdf); der verwendete XML-Stand ist gespeichert.
- UniProt: [Q05769 – Maus-COX-2](https://www.uniprot.org/uniprotkb/Q05769/entry), [P35354 – menschliche COX-2](https://www.uniprot.org/uniprotkb/P35354/entry).
- CCD: [IBP](https://www.rcsb.org/ligand/IBP), [HEM](https://www.rcsb.org/ligand/HEM).

Konkrete Quellenstände, Abrufzeitpunkte und Prüfsummen stehen im [Datenmanifest](data/4ph9/0.2a/manifest.json).
