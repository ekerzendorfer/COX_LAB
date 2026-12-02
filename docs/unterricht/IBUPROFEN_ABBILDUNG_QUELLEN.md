# Ibuprofen-Abbildung: Quellen und Zeichenkonventionen

**Stand: 02.12.2026 · Abbildung V1 · für das SEK2-Forschungsskriptum V1.1**

Dateien: [SVG](../../assets/unterricht/ibuprofen_milieu_v1.svg),
[PNG](../../assets/unterricht/ibuprofen_milieu_v1.png),
[Generator](../../scripts/build_ibuprofen_guide_figure.py).

## Chemische Grundlage

Die Abbildung vergleicht **S-Ibuprofen** mit neutraler Carboxylgruppe und sein
einfach negativ geladenes **S-Carboxylat**. Es handelt sich um neu erzeugte
**2D-Lehrzeichnungen**, keine aus einer Röntgenstruktur abgeleiteten
Protonierungsbefunde oder gemessenen Bindungslängen.

| Form | SMILES | Summenformel | Gesamtladung |
| --- | --- | --- | --- |
| Neutral | `CC(C)Cc1ccc([C@H](C)C(=O)O)cc1` | C₁₃H₁₈O₂ | 0 |
| Carboxylat | `CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1` | C₁₃H₁₇O₂⁻ | −1 |

RDKit prüft jeweils ein S-Stereozentrum, 15 schwere Atome, Summenformel und
formale Ladung. Nach Neutralisierung müssen beide Molekülgraphen identisch
sein. Zusätzlich wird die neutrale Form mit dem stereospezifischen
SMILES-Deskriptor des unveränderten archivierten CCD-Eintrags IBP verglichen.
Dessen SHA-256 lautet
`dcf9fa8c27bbbd901c92ae4f1208d3f4a19d72bf6cf14591daf39e5dc42abdef`.
Die beiden Bilder verwenden dieselben neu erzeugten 2D-Koordinaten und
denselben Maßstab; Originalkoordinaten und CCD-Dateien werden nicht geändert.

## Quellen und Reichweite

1. **wwPDB Chemical Component Dictionary, IBP:**
   [RCSB IBP](https://www.rcsb.org/ligand/IBP).
   Belegt Identität, neutrale Wörterbuchform und S-Konfiguration. Der
   Wörterbucheintrag ist keine Messung des Protonierungszustands in 4PH9.
2. **Shaw et al. (2005):** *The effect of selected water-soluble excipients on
   the dissolution of paracetamol and Ibuprofen.* Drug Development and
   Industrial Pharmacy 31, 515–525.
   [DOI: 10.1080/03639040500215784](https://doi.org/10.1080/03639040500215784),
   [Primärpublikation bei PubMed](https://pubmed.ncbi.nlm.nih.gov/16109624/).
   Experimentelle pH-Löslichkeitsuntersuchung; berichtet einen aus den Daten
   ermittelten pKₐ von 4,4. Dieser bedingungsbezogene Befund stützt die
   qualitative Säure-Base-Einordnung.
3. **DailyMed, Ibuprofen suspension**, Fachinformation vom 15.07.2026,
   Abschnitt „Description“:
   [Fachinformation](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=38ebacc3-378f-483e-babc-76119677e7df).
   Nennt pKₐ 4,43 ± 0,03. Die Aussage „bei etwa pH 7,4 im wässrigen Milieu
   überwiegend Carboxylat“ ist die qualitative Säure-Base-Folgerung aus einer
   pKₐ deutlich unter 7,4. Die Grafik nennt bewusst keinen
   exakten Anteil und keinen universellen pKₐ-Wert.
4. **Evoli et al. (2016):** *Multiple binding modes of ibuprofen in human serum
   albumin identified by absolute binding free energy calculations.*
   [DOI: 10.1039/C6CP05680F](https://doi.org/10.1039/C6CP05680F),
   [Volltext](https://pmc.ncbi.nlm.nih.gov/articles/PMC5130592/).
   Verwendet zur Einordnung von Blut-pH und möglicher Abhängigkeit der
   Protonierung von der Proteinumgebung. Die Simulation betrifft Albumin,
   **nicht COX-2**. Es wird keine exakte Ionisierungsfraktion aller freien
   und proteingebundenen Moleküle im Blut behauptet.

## Leseschlüssel und didaktische Entscheidungen

- Unbeschriftete Ecken und Enden der Skelettformel stehen für C-Atome; an C
  gebundene H-Atome sind teilweise weggelassen. Der Keil zeigt eine Bindung
  aus der Zeichenebene heraus; beide Formen haben dieselbe S-Konfiguration.
- **Bereich 1** enthält den aromatischen Ring und die Alkylreste. Er ist
  überwiegend unpolar und hydrophob. **Bereich 2** ist in beiden Formen
  polar; das Carboxylat trägt zusätzlich eine negative Gesamtladung.
- Im Carboxylat zeigt die Abbildung einen **Resonanzhybrid**: gleiche
  gestrichelte Zusatzlinien an beiden C–O-Bindungen bedeuten verteilte
  Bindungsanteile. Sie stehen nicht für zwei vollständige zusätzliche
  Bindungen. Eine gemeinsame Klammer trägt **ein** Minuszeichen; die
  Gesamtladung −1 ist über beide O-Atome verteilt. Es werden weder zwei
  negative Ladungen noch numerisch berechnete atomare Teilladungen gezeigt.
  Die gültigen Lewis-Molekülgraphen im Generator bleiben unverändert.
- Nummern sowie durchgezogene und gestrichelte Umrandungen machen die
  Unterscheidung auch ohne Farbe lesbar. Die gleich großen Bilder legen
  kein Mengenverhältnis fest. pH 7,4 ist ein Milieubeispiel; die konkrete
  Protonierung in der COX-Bindungstasche bleibt offen.

## Reproduktion und Ausgabe

```bash
.venv/bin/python scripts/build_ibuprofen_guide_figure.py
.venv/bin/python scripts/build_ibuprofen_guide_figure.py --check
```

Verwendete Umgebung: RDKit 2026.09.3, Biopython 1.88, Inkscape 1.4 und
Liberation Sans. Der Generator arbeitet lokal ohne Netzwerkzugriff.
SVG: 176 × 117,33 mm; PNG: 2400 × 1600 Pixel, bei 176 mm Breite etwa 346 dpi.
Die Fließbeschriftungen entsprechen bei dieser Satzbreite mindestens
10,8 pt; chemische tiefgestellte Ziffern sind entsprechend kleiner.
`--check` vergleicht beide Ausgabedateien byteweise in derselben Umgebung.
