#!/usr/bin/env python3
"""Build the exact 2D ibuprofen teaching figure (SVG and print-resolution PNG).

Run with the reference-data environment (requirements-data.txt) and Inkscape 1.4.
No network access, original-coordinate changes, or generative image tools are
used. --check compares the committed outputs with a fresh, temporary build.

The two sanitized RDKit molecular graphs remain conventional Lewis graphs.
Only the drawing of the carboxylate is a resonance hybrid: the atomic charge
glyph is replaced by one bracketed group charge, and BOTH C--O bonds receive
the same solid-plus-dashed depiction. This rendering is not an atomistic
charge calculation, a measured geometry, or a proposed 4PH9 protonation state.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Geometry import Point2D


ROOT = Path(__file__).resolve().parents[1]
DESTINATION = ROOT / "assets" / "unterricht"
STEM = "ibuprofen_milieu_v1"
SVG_NS = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG_NS)
WIDTH, HEIGHT = 1200, 800
PRINT_WIDTH_MM = 176
PNG_WIDTH = 2400
NEUTRAL = "CC(C)Cc1ccc([C@H](C)C(=O)O)cc1"
CARBOXYLATE = "CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1"
CCD_SOURCE = ROOT / "data" / "4ph9" / "0.2a" / "source" / "IBP.cif"
CCD_SHA256 = "dcf9fa8c27bbbd901c92ae4f1208d3f4a19d72bf6cf14591daf39e5dc42abdef"
INK = "#20333e"
MUTED = "#485c65"
HYDRO = "#5c6446"
HYDRO_FILL = "#f0f2e9"
POLAR = "#245f78"
POLAR_FILL = "#edf5fa"


def element(parent: ET.Element, tag: str, **attributes: object) -> ET.Element:
    return ET.SubElement(parent, f"{{{SVG_NS}}}{tag}", {
        key.replace("_", "-"): str(value) for key, value in attributes.items()
    })


def text(parent: ET.Element, x: float, y: float, value: str, size: int = 28,
         bold: bool = False, fill: str = INK, **attributes: object) -> ET.Element:
    node = element(parent, "text", x=x, y=y, font_size=size, fill=fill,
                   font_weight="700" if bold else "400", **attributes)
    node.text = value
    return node


def convex_hull(points: list[tuple[float, float]]) -> list[tuple[float, float]]:
    points = sorted(set(points))

    def cross(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    lower, upper = [], []
    for point in points:
        while len(lower) > 1 and cross(lower[-2], lower[-1], point) <= 0:
            lower.pop()
        lower.append(point)
    for point in reversed(points):
        while len(upper) > 1 and cross(upper[-2], upper[-1], point) <= 0:
            upper.pop()
        upper.append(point)
    return lower[:-1] + upper[:-1]


def outline(parent: ET.Element, coordinates: dict, indices: list[int],
            fill: str, stroke: str, dashed: bool = False) -> None:
    cloud = []
    for index in indices:
        x, y = coordinates[index]
        radius_x = 47 if index in (0, 2, 9) else 22
        radius_y = 24
        for step in range(16):
            theta = 2 * math.pi * step / 16
            cloud.append((x + radius_x * math.cos(theta),
                          y + radius_y * math.sin(theta)))
    hull = convex_hull(cloud)
    element(parent, "polygon", points=" ".join(f"{x:.2f},{y:.2f}" for x, y in hull),
            fill=fill, stroke=stroke, stroke_width=2,
            stroke_dasharray="7 5" if dashed else "none", stroke_linejoin="round")


def checked_molecules() -> tuple[Chem.Mol, Chem.Mol, tuple[int, int, int]]:
    molecules = [Chem.MolFromSmiles(smiles) for smiles in (NEUTRAL, CARBOXYLATE)]
    for mol, expected_charge, expected_formula in zip(
        molecules, (0, -1), ("C13H18O2", "C13H17O2-")
    ):
        if mol is None:
            raise ValueError("Invalid teaching-figure molecular graph")
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        stereocentres = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        if len(stereocentres) != 1 or stereocentres[0][1] != "S":
            raise ValueError(f"Expected exactly one S stereocentre: {stereocentres}")
        if Chem.GetFormalCharge(mol) != expected_charge:
            raise ValueError("Incorrect molecular formal charge")
        if mol.GetNumHeavyAtoms() != 15:
            raise ValueError("Ibuprofen must have 15 heavy atoms")
        if rdMolDescriptors.CalcMolFormula(mol) != expected_formula:
            raise ValueError("Incorrect molecular formula")

    neutral, anion = molecules
    if hashlib.sha256(CCD_SOURCE.read_bytes()).hexdigest() != CCD_SHA256:
        raise ValueError("The archived original IBP chemical component has changed")
    ccd = MMCIF2Dict(str(CCD_SOURCE))
    source_smiles = [value for kind, program, value in zip(
        ccd["_pdbx_chem_comp_descriptor.type"],
        ccd["_pdbx_chem_comp_descriptor.program"],
        ccd["_pdbx_chem_comp_descriptor.descriptor"],
    ) if kind == "SMILES_CANONICAL" and program == "OpenEye OEToolkits"]
    if len(source_smiles) != 1:
        raise ValueError("Missing unique original stereospecific CCD descriptor")
    source_mol = Chem.MolFromSmiles(source_smiles[0])
    if source_mol is None or Chem.MolToSmiles(source_mol) != Chem.MolToSmiles(neutral):
        raise ValueError("The neutral teaching graph differs from original S-IBP")
    acid = neutral.GetSubstructMatch(Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]"))
    anionic_acid = anion.GetSubstructMatch(Chem.MolFromSmarts("[CX3](=[OX1])[OX1-]"))
    if len(acid) != 3 or acid != anionic_acid:
        raise ValueError("Unexpected carboxyl/carboxylate atom mapping")

    # Verify that protonation is the only graph change, with S retained.
    neutralized = Chem.Mol(anion)
    oxygen = neutralized.GetAtomWithIdx(acid[2])
    oxygen.SetFormalCharge(0)
    oxygen.SetNumExplicitHs(1)
    Chem.SanitizeMol(neutralized)
    if Chem.MolToSmiles(neutralized) != Chem.MolToSmiles(neutral):
        raise ValueError("The two forms differ in more than protonation")

    # These are fresh 2D coordinates. Experimental/CCD coordinates are not used.
    rdDepictor.Compute2DCoords(neutral, canonOrient=True, clearConfs=True,
                              sampleSeed=0, forceRDKit=True)
    anion.AddConformer(Chem.Conformer(neutral.GetConformer()), assignId=True)
    return neutral, anion, acid


def resonance_bonds(parent: ET.Element, mol: Chem.Mol, coordinates: dict,
                    acid: tuple[int, int, int]) -> None:
    carbon, *oxygens = acid
    cx, cy = coordinates[carbon]
    for oxygen, other in ((oxygens[0], oxygens[1]), (oxygens[1], oxygens[0])):
        ox, oy = coordinates[oxygen]
        length = math.hypot(ox - cx, oy - cy)
        ux, uy = (ox - cx) / length, (oy - cy) / length
        nx, ny = -uy, ux
        other_x, other_y = coordinates[other]
        if nx * (other_x - cx) + ny * (other_y - cy) < 0:
            nx, ny = -nx, -ny
        element(parent, "path", d=f"M {cx:.3f},{cy:.3f} L {ox-ux*17:.3f},{oy-uy*17:.3f}",
                fill="none", stroke="#000000", stroke_width=2.8,
                stroke_linecap="round")
        # Equal extra bond contributions on both C--O bonds, not two formal
        # double bonds. Dashed segments are explained in the figure caption.
        sx, sy = cx + ux * 10 + nx * 6.5, cy + uy * 10 + ny * 6.5
        ex, ey = ox - ux * 19 + nx * 6.5, oy - uy * 19 + ny * 6.5
        element(parent, "path", d=f"M {sx:.3f},{sy:.3f} L {ex:.3f},{ey:.3f}",
                fill="none", stroke="#000000", stroke_width=2.2,
                stroke_dasharray="5 4")

    points = [coordinates[i] for i in acid]
    left = min(p[0] for p in points) - 19
    right = max(p[0] for p in points) + 18
    top = min(p[1] for p in points) - 20
    bottom = max(p[1] for p in points) + 21
    for x, inward in ((left, 7), (right, -7)):
        element(parent, "path", d=(f"M {x+inward:.2f},{top:.2f} H {x:.2f} "
                                   f"V {bottom:.2f} H {x+inward:.2f}"),
                fill="none", stroke="#000000", stroke_width=2)
    text(parent, right + 5, top + 8, "−", size=30, fill="#000000")


def draw_molecule(parent: ET.Element, mol: Chem.Mol, acid: tuple[int, int, int],
                  position_x: int, anionic: bool) -> dict:
    width, height = 536, 260
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    options = drawer.drawOptions()
    options.clearBackground = False
    options.padding = 0
    options.fixedFontSize = 30
    options.bondLineWidth = 2.8
    options.explicitMethyl = True
    options.addStereoAnnotation = True
    options.annotationFontScale = 0.85
    options.useBWAtomPalette()
    if anionic:
        # Keep the actual formal charge in mol, suppress only its local glyph.
        options.atomLabels[acid[2]] = "O"

    conformer = mol.GetConformer()
    xs = [conformer.GetAtomPosition(i).x for i in range(mol.GetNumAtoms())]
    ys = [conformer.GetAtomPosition(i).y for i in range(mol.GetNumAtoms())]
    drawer.SetScale(width, height, Point2D(min(xs)-1.0, min(ys)-0.9),
                    Point2D(max(xs)+1.4, max(ys)+0.9))
    drawer.DrawMolecule(mol)
    coordinates = {i: (drawer.GetDrawCoords(i).x, drawer.GetDrawCoords(i).y)
                   for i in range(mol.GetNumAtoms())}
    drawer.FinishDrawing()
    drawing = ET.fromstring(drawer.GetDrawingText())
    layer = element(parent, "g", transform=f"translate({position_x} 216)")
    hydro_indices = [i for i in range(mol.GetNumAtoms()) if i not in acid]
    outline(layer, coordinates, hydro_indices, HYDRO_FILL, HYDRO)
    outline(layer, coordinates, list(acid), POLAR_FILL, POLAR, dashed=True)

    excluded_bonds = {mol.GetBondBetweenAtoms(acid[0], oxygen).GetIdx()
                      for oxygen in acid[1:]} if anionic else set()
    if anionic:
        resonance_bonds(layer, mol, coordinates, acid)
    for child in drawing:
        classes = set(child.get("class", "").split())
        if any(f"bond-{index}" in classes for index in excluded_bonds):
            continue
        layer.append(child)

    # The numbered legend remains usable in monochrome printing.
    for number, x, y, colour in ((1, 171, 120, HYDRO), (2, 450, 28, POLAR)):
        element(layer, "circle", cx=x, cy=y, r=17, fill="white", stroke=colour, stroke_width=2)
        text(layer, x, y + 9, str(number), size=26, bold=True, fill=colour, text_anchor="middle")
    return coordinates


def svg_bytes() -> bytes:
    neutral, anion, acid = checked_molecules()
    root = ET.Element(f"{{{SVG_NS}}}svg", {
        "width": f"{PRINT_WIDTH_MM}mm",
        "height": f"{PRINT_WIDTH_MM*HEIGHT/WIDTH:.4f}mm",
        "viewBox": f"0 0 {WIDTH} {HEIGHT}",
        "role": "img", "aria-labelledby": "figure-title figure-description",
        "font-family": "Liberation Sans, Arial, sans-serif",
    })
    element(root, "title", id="figure-title").text = "S-Ibuprofen: neutrale Form und Carboxylat im Vergleich"
    element(root, "desc", id="figure-description").text = (
        "Zwei aus chemisch geprüften Molekülgraphen erzeugte 2D-Lehrzeichnungen "
        "zeigen S-Ibuprofen mit neutraler COOH-Gruppe und sein einfach negativ "
        "geladenes Carboxylat. Der aromatische Ring und die Alkylreste bilden "
        "den überwiegend unpolaren, hydrophoben Kohlenwasserstoffbereich (1, "
        "durchgezogene Umrandung). Die sauerstoffhaltige Gruppe (2, gestrichelte "
        "Umrandung) ist polar. Das Carboxylat trägt insgesamt eine negative "
        "Ladung, verteilt über beide Sauerstoffatome; gleiche gestrichelte "
        "Zusatzlinien an beiden C–O-Bindungen und eine einzige Gruppenladung "
        "zeigen diese Resonanz. Bei etwa pH 7,4 überwiegt im wässrigen Milieu "
        "die Carboxylatform. Die zwei gleich großen Bilder behaupten kein "
        "Mischungsverhältnis und keinen Protonierungszustand in der 4PH9-Tasche."
    )
    element(root, "metadata").text = json.dumps({
        "generator": "scripts/build_ibuprofen_guide_figure.py",
        "rdkit_version": rdBase.rdkitVersion,
        "neutral_smiles": NEUTRAL, "carboxylate_smiles": CARBOXYLATE,
        "formal_charges": [0, -1], "CIP": ["S", "S"],
        "original_CCD_sha256": CCD_SHA256,
        "geometry": "fresh 2D depiction; no experimental coordinates",
        "anion_drawing": "resonance hybrid; one total group charge",
        "sources": "docs/unterricht/IBUPROFEN_ABBILDUNG_QUELLEN.md",
    }, ensure_ascii=False, sort_keys=True)
    element(root, "rect", x=0, y=0, width=WIDTH, height=HEIGHT, fill="white")
    text(root, 24, 44, "S-Ibuprofen und das Milieu", size=40, bold=True)
    text(root, 24, 84, "Die Carboxylgruppe kann ein Proton (H⁺) abgeben oder aufnehmen.", size=28)

    for x, heading, subtitle in (
        (16, "Neutrale Form", "Carboxylgruppe: COOH"),
        (624, "Carboxylat-Form", "Carboxylatgruppe: COO⁻"),
    ):
        element(root, "rect", x=x, y=110, width=560, height=386, rx=14,
                fill="white", stroke="#c6d3d9", stroke_width=2)
        text(root, x+24, 153, heading, size=32, bold=True)
        text(root, x+24, 192, subtitle, size=28)

    first_coordinates = draw_molecule(root, neutral, acid, 28, False)
    second_coordinates = draw_molecule(root, anion, acid, 636, True)
    if first_coordinates != second_coordinates:
        raise ValueError("The two molecular drawings must share scale and coordinates")

    for x, number, colour, heading, lines in (
        (24, 1, HYDRO, "Kohlenwasserstoffbereich", (
            "Aromatischer Ring und Alkylreste:",
            "überwiegend unpolar (hydrophob).",
        )),
        (632, 2, POLAR, "Sauerstoffhaltiger Bereich", (
            "COOH: polar, ungeladen.",
            "COO⁻: polar, Gesamtladung −1.",
        )),
    ):
        element(root, "circle", cx=x+17, cy=540, r=17, fill="white", stroke=colour, stroke_width=2)
        text(root, x+17, 549, str(number), size=26, bold=True, fill=colour, text_anchor="middle")
        text(root, x+46, 550, heading, size=29, bold=True, fill=colour)
        for index, line in enumerate(lines):
            text(root, x, 590 + index*36, line, size=27)

    text(root, 632, 662, "Eine Ladung, über beide O verteilt.", size=27)
    element(root, "rect", x=16, y=691, width=1168, height=58, rx=10, fill="#eef5f7")
    text(root, 40, 730, "Wässriges Milieu bei etwa pH 7,4: überwiegend Carboxylat.", size=30, bold=True)
    text(root, 24, 785, "2D-Lehrdarstellung; die Protonierung in einer Bindungstasche bleibt hier offen.",
         size=26, fill=MUTED)
    ET.indent(root, space="  ")
    return ET.tostring(root, encoding="utf-8", xml_declaration=True) + b"\n"


def generate_png(svg_path: Path, png_path: Path) -> None:
    if not shutil.which("inkscape"):
        raise RuntimeError("Inkscape is required for SVG-to-PNG rendering (tested: 1.4).")
    result = subprocess.run([
        "inkscape", str(svg_path), "--export-type=png", f"--export-filename={png_path}",
        f"--export-width={PNG_WIDTH}", "--export-background=#ffffff",
        "--export-background-opacity=1",
    ], text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(result.stderr)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare generated bytes without writing outputs")
    args = parser.parse_args()
    svg = svg_bytes()
    with tempfile.TemporaryDirectory(prefix="cox-ibuprofen-figure-") as temporary:
        directory = Path(temporary)
        svg_path, png_path = directory/f"{STEM}.svg", directory/f"{STEM}.png"
        svg_path.write_bytes(svg)
        generate_png(svg_path, png_path)
        outputs = {svg_path.name: svg, png_path.name: png_path.read_bytes()}
        if args.check:
            for name, contents in outputs.items():
                existing = DESTINATION/name
                if not existing.is_file() or existing.read_bytes() != contents:
                    raise SystemExit(f"Not reproducible in this environment: {existing}")
        else:
            DESTINATION.mkdir(parents=True, exist_ok=True)
            for name, contents in outputs.items():
                (DESTINATION/name).write_bytes(contents)
    print(json.dumps({
        "status": "checked" if args.check else "built",
        "rdkit": rdBase.rdkitVersion, "CIP": ["S", "S"],
        "formal_charge": [0, -1], "PNG_width_px": PNG_WIDTH,
        "print_size_mm": [PRINT_WIDTH_MM, round(PRINT_WIDTH_MM*HEIGHT/WIDTH, 2)],
        "sha256": {name: hashlib.sha256(data).hexdigest() for name, data in outputs.items()},
    }, indent=2))


if __name__ == "__main__":
    main()
