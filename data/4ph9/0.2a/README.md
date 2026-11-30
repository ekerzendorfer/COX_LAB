# 4PH9 – experimentelle Referenz für COX-LAB V0.2a

**Maus-COX-2 mit S-Ibuprofen.** Dieser Datenbestand ist die geprüfte Grundlage für die nächste COX-LAB-Ansicht. Er enthält keine neue KI-Vorhersage und noch keine integrierte Benutzeroberfläche.

## Datenkarte

| Eigenschaft | Gespeicherter Stand |
|---|---|
| Strukturquelle | [PDB 4PH9](https://www.rcsb.org/structure/4PH9), Röntgenstrukturanalyse |
| Organismus | *Mus musculus* (Maus), UniProt Q05769 |
| Auflösung | 1,81 Å |
| PDB-Eintragsversion | 3.3; Revisionsdatum 12. August 2026 |
| Quellenabruf | 30. November 2026; genaue Zeitpunkte und SHA-256 im Manifest |
| Koordinaten | 10.527 ursprüngliche Atomdatensätze, unveränderte xyz-Werte in Å |
| Protein | Untereinheiten A und B, jeweils 551 Reste des experimentellen Konstrukts |
| Konstrukt | Je 549 natürliche Reste entsprechend Q05769 Position 20–568 plus zwei künstliche N-terminale Histidine |
| Gebundene Moleküle im Fokus | Je ein S-Ibuprofen und eine Hämgruppe pro Untereinheit |
| Assemblierung | Assemblierung 1, bereits vollständig im ursprünglichen Koordinatenrahmen vorhanden |
| Menschliche Referenz | P35354, ausschließlich für homologe Restzuordnungen |
| Freigabestand | Datenprüfungen bestanden; Quellenauffälligkeiten dokumentiert; Viewer und Autorenabnahme offen |

**Bedeutung für Lernende:** Das Modell zeigt eine experimentell bestimmte Bindungslage eines Moleküls im Protein. Es unterstützt die Untersuchung von Form und Atomabständen. Aus dieser Ansicht allein erhält man weder eine Hemmungsstärke noch einen vollständigen Bindungsvorgang.

## Ausgewählte Moleküle

Die primäre Unterrichtsansicht soll Untereinheit A verwenden. Die Partneruntereinheit B und alle ursprünglichen Atome bleiben erhalten.

| Funktion | Komponente | mmCIF `label_asym_id` | `auth_asym_id` / `auth_seq_id` | Beobachtete Schweratome |
|---|---|---|---|---:|
| Primärer Ligand | S-Ibuprofen, IBP | F | A / 601 | 15 |
| Primärer Cofaktor | Häm, HEM | G | A / 602 | 43 |
| Partnerligand | S-Ibuprofen, IBP | T | B / 601 | 15 |
| Partnercofaktor | Häm, HEM | U | B / 602 | 43 |

Die S-Konfiguration beider Ibuprofeninstanzen wurde aus Originalkoordinaten und CCD-Bindungen unabhängig ermittelt. Der [SDF-Export](ibuprofen-A601.sdf) enthält den primären Liganden mit unveränderten xyz-Werten. Er verwendet die neutrale CCD-Wörterbuchform; ein experimenteller Protonierungszustand ist damit nicht bestimmt. Unbekannte Ladungsangaben beim Häm und Eisen bleiben unbekannt.

## Geprüfte Restbeschriftungen

Die Tabelle gilt für beide Proteinuntereinheiten. Literaturbezeichnungen und Nummern in der konkreten Struktur sind unterschiedliche Angaben. Die App muss die gespeicherte Zuordnung verwenden.

| Historische Bezeichnung / Vergleichsposition | Rest in 4PH9 | 4PH9 `auth_seq_id` | 4PH9 `label_seq_id` | Kanonische Position Q05769 / P35354 |
|---|---|---:|---:|---:|
| Arg120 | Arg | 121 | 89 | 106 / 106 |
| Tyr355 | Tyr | 356 | 324 | 341 / 341 |
| Tyr385 | Tyr | 386 | 354 | 371 / 371 |
| Ile/Val434 | Val | 435 | 403 | 420 / 420 |
| His/Arg513 | Arg | 514 | 482 | 499 / 499 |
| Ile/Val523 | Val | 524 | 492 | 509 / 509 |
| Ser530 | Ser | 531 | 499 | 516 / 516 |

Beispiel: **„Arg120“ darf hier nicht durch blindes Auswählen von Atomdatensätzen mit der Restnummer 120 dargestellt werden.** Der zugehörige Rest trägt in `_atom_site.auth_seq_id` die Nummer 121. Alle zugehörigen Atom-IDs stehen in [residue-mapping.json](residue-mapping.json).

Die Expressions-Tagreste erhalten keine kanonische Position. Alle optimalen Alignments wurden geprüft; die aufgeführten Hotspotzuordnungen sind eindeutig. Die natürliche Maussequenz wurde zusätzlich durch einen exakten Sequenzvergleich unabhängig bestätigt.

## Welche Prüfung bestanden wurde

Der Bau und die unabhängigen Tests prüfen Originalatome einschließlich Belegungen und B-Faktoren, Molekülidentitäten, CCD-Bindungen, S-Konfiguration, Restzuordnung, Quellenhashes, SDF-Rückimport und dateiübergreifende Konsistenz. Ein vollständiger Neubau muss alle sechs generierten Dateien bytegenau reproduzieren.

Die 142 Atomdatensätze mit Alternativkennungen (71 × A, 71 × B) sind erhalten. Eine spätere Anzeigeauswahl verändert die Quelle nicht. Wasser und Zucker wurden ebenfalls nicht aus dem Datenbestand entfernt.

Die Tests lesen Originalquellen unabhängig von den Builderfunktionen. Eine gleichlange Ein-Byte-Manipulation an einer temporären Quelle wird vor dem Ersetzen vorhandener Ausgaben abgewiesen.

## Was der ursprüngliche Validierungsbericht festhält

Die lokalen wwPDB-Werte wurden aus dem gespeicherten Original-XML übernommen und den vier konkreten Molekül-Instanzen sowie der Eintragsrevision zugeordnet. COX-LAB hat keine eigene Dichtekartenanalyse oder Verfeinerung vorgenommen.

| Instanz | RSCC | RSR | Belegung | Übernommene Geometrieannotationen |
|---|---:|---:|---:|---|
| IBP A601 / F | 0,936 | 0,074 | 1,0 | 1 Bindungslängen-, 2 Winkel-, 1 Torsionsanmerkung |
| IBP B601 / T | 0,933 | 0,069 | 1,0 | 1 Winkelanmerkung |
| HEM A602 / G | 0,984 | 0,059 | 1,0 | 9 Bindungslängen-, 10 Winkel-, 3 Torsions-, 4 Clash-Anmerkungen |
| HEM B602 / U | 0,984 | 0,057 | 1,0 | 9 Bindungslängen-, 8 Winkel-, 2 Torsions-, 4 Clash-Anmerkungen |

Diese Zahlen zählen Anmerkungen im XML-Bericht. Mehrere Clash-Anmerkungen können dasselbe Paar betreffen; zum Teil werden für die Quellenvalidierung ergänzte Wasserstoffatome genannt. Daraus dürfen weder vier unabhängige Kollisionen noch zusätzliche experimentell beobachtete Atome abgeleitet werden. Sämtliche Originalattribute bleiben in [validation.json](validation.json) erhalten.

„Datenprüfungen bestanden“ bedeutet, dass der Bestand seine Quellen korrekt und konsistent abbildet. Es bedeutet nicht, dass die experimentelle Quelle frei von Auffälligkeiten ist. Die Geometrie wird nicht stillschweigend korrigiert.

## Verwendung und Grenzen

- **Geeignet:** Originalbindungslage zeigen, ausgewählte geometrische Abstände untersuchen, eindeutige Restzuordnungen darstellen, später mit einem gekennzeichneten Vorhersagemodell vergleichen.
- **Zusätzliche Evidenz nötig:** Hemmungsstärke, Affinität, klinische Wirkung, Selektivität und Übertragbarkeit auf menschliche Enzyme.
- **Unbekannt statt Ersatzwert:** Vorhersagekonfidenz, Affinitätsvorhersage und experimentelle Hemmung sind `null`. B-Faktoren sind experimentelle Verschiebungsparameter, keine pLDDT-Werte.
- **Nächste Abnahme:** Korrekte Darstellung, verständliche Bedienung und altersangemessene Erklärung im V0.2b-Viewer.

Für die technische Weiterarbeit: [Manifest](manifest.json), [Datenformat](../../../docs/DATENFORMAT_V0.2a.md), [Entwicklungsplan](../../../docs/ENTWICKLUNGSPLAN.md).

## Quellen

[4PH9-Datensatz](https://doi.org/10.2210/pdb4PH9/pdb) · [Strukturpublikation](https://doi.org/10.1016/j.jsb.2014.11.005) · [wwPDB-Validierungsbericht](https://files.rcsb.org/validation/view/4ph9_full_validation.pdf) · [Q05769](https://www.uniprot.org/uniprotkb/Q05769/entry) · [P35354](https://www.uniprot.org/uniprotkb/P35354/entry) · [CCD IBP](https://www.rcsb.org/ligand/IBP) · [CCD HEM](https://www.rcsb.org/ligand/HEM).

Die verwendeten Dateien liegen unverändert in `source/`. Quellen-URLs, Abrufzeitpunkte und Prüfsummen sind in [manifest.json](manifest.json) festgehalten.
