# COX-LAB V0.3 – Legende zur Artikelabbildung

**Status: Abbildungsentwurf zur Autorenprüfung.** Die Dateien sind eine wissenschaftliche Koordinatendarstellung, kein Screenshot der Browser-App.

## Bildlegende

**S-Ibuprofen in Maus-COX-2.** Links: Übersicht der beiden Untereinheiten von PDB 4PH9 als Cα-Spuren mit der Lage der beiden S-Ibuprofen-Moleküle. Die Linien verbinden aufeinanderfolgende Cα-Positionen und kennzeichnen weder einzelne chemische Bindungen noch berechnete Helices. Rechts: Alle 15 Schweratome von S-Ibuprofen in Untereinheit A (IBP A601) mit dem übernommenen CCD-Bindungsgraphen sowie die beiden ausgewählten Protein-Messatome Arg120 NH2 und Tyr355 OH. Gestrichelte Linien verbinden diese Atome mit Ibuprofen-O2; ihre Beschriftungen geben die aus den ursprünglichen 3D-Koordinaten berechneten Abstände von 3,01 Å und 2,42 Å an. Die historischen Restbezeichnungen entsprechen in dieser Struktur den Autorennummern 121 und 356. Die zwei Panels verwenden unterschiedliche orthogonale Ansichten und Maßstäbe. Datenquelle: experimentelle Röntgenstruktur 4PH9, *Mus musculus*, 1,81 Å Auflösung; COX-LAB V0.3, kuratierter Datenbestand V0.2a.

Die Atomzentren bleiben an den Projektionen ihrer Originalkoordinaten. Beschriftungen sind grafisch versetzt; Doppelbindungen besitzen parallele Striche. Deren Darstellung übernimmt die neutrale CCD-Wörterbuchform, bestimmt aber keine experimentelle Protonierung. Die Zahlen beziehen sich auf räumliche Abstände; im Bild gemessene Linienlängen sind wegen der Projektion nicht dieselbe Größe. Zwei Dezimalstellen sind keine Angabe einer experimentellen Genauigkeit von 0,01 Å. Aus der Geometrie allein folgt keine Bindungs- oder Hemmungsstärke.

## Reproduktion und zugehörige Dateien

```bash
python3 scripts/build_article_figure.py
python3 scripts/build_article_figure.py --check
```

Ausführung im Repository; Python mit NumPy und Matplotlib erforderlich. Die konkret verwendeten Versionen stehen in der JSON-Datei. Es ist keine Browser- oder WebGL-Laufzeit beteiligt. Ein unveränderter Lauf in derselben Umgebung erzeugt dieselben Dateibytes.

- `COX_LAB_V03_4PH9_Artikel.png`: 3600 × 2000 Pixel, mit 300-dpi-Metadaten. Die passende Druckgröße legt die Redaktion fest.
- `COX_LAB_V03_4PH9_Artikel.svg`: vektorielle Linien und eingebettete Schriftkonturen.
- `COX_LAB_V03_4PH9_Artikel.json`: Dateihashes, Auswahl- und Atom-IDs, Originalkoordinaten des Liganden und der Messpunkte, CCD-Kanten, 3D-Abstände und vollständige Kameraprojektionen.

Der Generator prüft die relevanten Datenhashes, identische Ligandenkoordinaten, eindeutige Cα-Auswahl und starre Kamerarotationen. Lücken in der Cα-Spur werden bei fehlenden aufeinanderfolgenden Sequenzpositionen oder Abständen über 4,5 Å unterbrochen. In dieser Auswahl liegen je 551 Cα-Atome ohne solche Lücken vor. Proteinseitenketten, Häm, Wasser und weitere Komponenten sind zugunsten der dargestellten Fragestellung ausgeblendet. Es wird keine vollständige Bindetasche behauptet: rechts sind ausschließlich zwei Protein-Messatome und der Ligand dargestellt.

## Quellen

- PDB 4PH9: https://www.rcsb.org/structure/4PH9 · https://doi.org/10.2210/pdb4PH9/pdb
- Orlando, B. J.; Lucido, M. J.; Malkowski, M. G. (2015): *The structure of ibuprofen bound to cyclooxygenase-2*. Journal of Structural Biology 189, 62–66. https://doi.org/10.1016/j.jsb.2014.11.005
- CCD IBP: https://www.rcsb.org/ligand/IBP
- Unveränderte lokale Quellen und Datensatzhashes: `data/4ph9/0.2a/manifest.json`.
