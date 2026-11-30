# COX-LAB

Eine Lernumgebung für den Chemieunterricht der Sekundarstufe II: Proteinstrukturen untersuchen, gebundene Moleküle betrachten und die Aussagekraft experimenteller Strukturen und KI-Modelle unterscheiden.

## Aktueller Entwicklungsstand: V0.2a

**V0.2a stellt einen überprüfbaren experimentellen Referenzdatensatz bereit.** Grundlage ist **Maus-COX-2 mit S-Ibuprofen, PDB 4PH9**, mit unveränderten Originalkoordinaten, chemisch zugeordneten Liganden, eindeutiger Restnummerierung und dokumentierten Quellenbefunden.

| Einstieg | Zweck |
|---|---|
| [4PH9-Datenkarte](data/4ph9/0.2a/README.md) | Verständlicher Überblick über Inhalt, ausgewählte Moleküle und Grenzen |
| [Manifest](data/4ph9/0.2a/manifest.json) | Datenversion, Herkunft, Prüfstatus und Dateihashes |
| [Prüfbericht](data/4ph9/0.2a/validation.json) | Bestandene Datenprüfungen und ursprüngliche lokale Validierungsbefunde |
| [Datenformat](docs/DATENFORMAT_V0.2a.md) | Verbindliche Identitäten, Nummerierungen und Schnittstelle für die nächste Viewer-Version |
| [Entwicklungsplan](docs/ENTWICKLUNGSPLAN.md) | Etappen von der Referenzansicht bis zum späteren KI- und Selektivitätsvergleich |

Die ursprünglichen Dateien `index.html` und `cox_embedded_data.js` gehören weiterhin zum früheren Prototyp. Die neue Datengrundlage ist noch nicht an diese Oberfläche angeschlossen. Die [bestehende GitHub-Pages-Seite](https://ekerzendorfer.github.io/COX_LAB/) zeigt daher noch keinen geprüften V0.2b-Viewer. Frühere Angaben zu Modellherkunft, Ligandenplatzierung, Affinität und Selektivität gelten durch V0.2a nicht als bestätigt.

## Was V0.2a enthält

- Alle **10.527 ursprünglichen Atomdatensätze** einschließlich beider Proteinuntereinheiten, Cofaktoren, Wasser, Zucker und Alternativlagen.
- Beide beobachteten Ibuprofeninstanzen mit **aus Originalkoordinaten geprüfter S-Konfiguration**, sowie beide Hämgruppen mit CCD-Bindungsinformationen.
- **14 geprüfte Hotspotzuordnungen**: sieben Positionen je Proteinuntereinheit, mit getrennten Literatur-, mmCIF- und kanonischen Sequenznummern.
- Sechs unveränderte Originalquellen mit SHA-256 und Abrufständen, einen SDF-Export der primären Ibuprofeninstanz und einen reproduzierbaren Bau.
- Unabhängige Tests gegen Originalquellen, einschließlich vollständiger Reproduktion und Erkennung einer veränderten Quelldatei.

Eine 3D-Bindungslage liefert keine experimentelle Hemmungsstärke. Fehlende Affinitäts- und KI-Konfidenzwerte bleiben ausdrücklich unbekannt. Experimentelle B-Faktoren werden als solche gespeichert. Auch quellenseitige Geometrieauffälligkeiten bleiben im Prüfbericht sichtbar.

## Aufbau und Prüfung

Referenzumgebung: **Python 3.12**. Die benötigten Bibliotheksversionen sind festgelegt.

```bash
python -m pip install -r requirements-data.txt
python scripts/build_reference_4ph9.py
python scripts/build_reference_4ph9.py --check
python -m unittest discover -s tests -v
```

Der Datenbau verwendet ausschließlich die gespeicherten Quellen; er benötigt keine neue Vorhersage und keinen Netzwerkzugriff. `--check` prüft die bytegenaue Reproduktion aller sechs erzeugten Dateien, ohne die vorhandenen Ergebnisse zu ändern. Weitere Optionen und Datenkonventionen stehen im [Datenformat](docs/DATENFORMAT_V0.2a.md).

## Quellen

- [RCSB PDB: 4PH9](https://www.rcsb.org/structure/4PH9), Datensatz-DOI: [10.2210/pdb4PH9/pdb](https://doi.org/10.2210/pdb4PH9/pdb).
- Zugehörige Strukturpublikation: [10.1016/j.jsb.2014.11.005](https://doi.org/10.1016/j.jsb.2014.11.005).
- [wwPDB-Validierungsbericht](https://files.rcsb.org/validation/view/4ph9_full_validation.pdf); der verwendete XML-Stand ist im Repository gespeichert.
- UniProt: [Q05769 – Maus-COX-2](https://www.uniprot.org/uniprotkb/Q05769/entry), [P35354 – menschliche COX-2](https://www.uniprot.org/uniprotkb/P35354/entry).
- CCD: [IBP](https://www.rcsb.org/ligand/IBP), [HEM](https://www.rcsb.org/ligand/HEM).

Die konkreten Quellenstände und Prüfsummen sind im [Manifest](data/4ph9/0.2a/manifest.json) festgehalten. Die menschliche Referenzsequenz dient hier der homologen Positionszuordnung; die experimentelle Struktur stammt von der Maus.
