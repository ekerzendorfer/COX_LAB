#!/usr/bin/env python3
"""Render a scientific article figure from the unchanged V0.2a reference.

This is an orthogonal projection of deposited coordinates, not an app screenshot.
Only NumPy, Matplotlib and the Python standard library are needed. Run with
``python3 scripts/build_article_figure.py``; ``--check`` verifies byte reproduction
against the saved PNG, SVG, JSON and caption in the same runtime environment.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import platform
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/4ph9/0.2a"
OUTPUT = ROOT / "docs/figures"
STEM = "COX_LAB_V03_4PH9_Artikel"
PLOT_VERSION = "cox-article-orthographic-1"
SIZE_PX = (3600, 2000)
DPI = 300
COLORS = {
    "ink": "#193342", "muted": "#506673", "a": "#218e95", "b": "#7d9fae",
    "C": "#dfad42", "O": "#c84e52", "N": "#426da7", "bond": "#a17f3d",
    "contact": "#526774", "rule": "#d5dfe3",
}
TARGET_IDS = {"Arg120": "4ph9:1:731", "Tyr355": "4ph9:1:2667"}
OXYGEN_ID = "4ph9:1:9125"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def xyz(atom) -> np.ndarray:
    return np.asarray(atom["xyz"], dtype=np.float64)


def load_reference():
    manifest = read_json(DATA / "manifest.json")
    for filename in ("structure.json", "ligand-topology.json"):
        expected = next(item for item in manifest["generated_files"] if item["file"] == filename)
        path = DATA / filename
        if path.stat().st_size != expected["bytes"] or digest(path) != expected["sha256"]:
            raise ValueError(f"Reference integrity mismatch: {filename}")
    structure = read_json(DATA / "structure.json")
    topology = read_json(DATA / "ligand-topology.json")
    if structure["source_frame"]["id"] != "4ph9:deposited" or structure["source_frame"]["transform_applied"] is not None:
        raise ValueError("Expected the unchanged deposited coordinate frame")
    if topology["source_frame_id"] != structure["source_frame"]["id"]:
        raise ValueError("Inconsistent topology coordinate frame")
    for filename in ("4PH9.cif", "IBP.cif"):
        if digest(DATA / "source" / filename) != topology["source_hashes"][filename]:
            raise ValueError(f"Original source integrity mismatch: {filename}")
    by_id = {atom["id"]: atom for atom in structure["atoms"]}
    if len(by_id) != len(structure["atoms"]):
        raise ValueError("Duplicate source atom ID")
    ligands = {}
    for chain in ("A", "B"):
        instance = next(item for item in topology["instances"]
                        if item["component_id"] == "IBP" and item["auth_asym_id"] == chain)
        if len(instance["atoms"]) != 15 or len(instance["bonds"]) != 15:
            raise ValueError("Unexpected IBP heavy-atom graph")
        for atom in instance["atoms"]:
            raw = by_id[atom["id"]]
            if atom["xyz"] != raw["xyz"] or atom["label_atom_id"] != raw["label_atom_id"] or atom["element"] != raw["element"]:
                raise ValueError("Ligand topology does not preserve the original atom")
        if {atom["element"] for atom in instance["atoms"]} != {"C", "O"}:
            raise ValueError("Unexpected ligand element set")
        ligands[chain] = instance
    return manifest, structure, topology, by_id, ligands


def ca_selection(structure, chain):
    atoms = sorted((atom for atom in structure["atoms"]
                    if atom["model"] == "1" and atom["group"] == "ATOM"
                    and atom["label_asym_id"] == chain and atom["label_atom_id"] == "CA"
                    and atom["alt_id"] in (None, "A")),
                   key=lambda atom: int(atom["label_seq_id"]))
    if len({atom["label_seq_id"] for atom in atoms}) != len(atoms):
        raise ValueError("Ambiguous C-alpha selection")
    edges, gaps = [], []
    for first, second in zip(atoms, atoms[1:]):
        distance = float(np.linalg.norm(xyz(first) - xyz(second)))
        if int(second["label_seq_id"]) == int(first["label_seq_id"]) + 1 and distance <= 4.5:
            edges.append((first["id"], second["id"]))
        else:
            gaps.append({"a": first["id"], "b": second["id"], "distance_angstrom": distance})
    return atoms, edges, gaps


def camera_overview(points):
    origin = points.mean(axis=0)
    _, _, directions = np.linalg.svd(points - origin, full_matrices=False)
    x, y = directions[:2].copy()
    x *= 1 if x[np.argmax(np.abs(x))] >= 0 else -1
    y *= 1 if y[np.argmax(np.abs(y))] >= 0 else -1
    return origin, np.stack((x, y, np.cross(x, y)))


def camera_detail(ligand):
    atoms = {atom["label_atom_id"]: xyz(atom) for atom in ligand["atoms"]}
    # Fixed viewing direction selected for readable, non-overlapping atom centres.
    # The same rotation applies to every atom and contact endpoint in this panel.
    azimuth, elevation = np.deg2rad([180.0, 50.0])
    normal = np.array([np.cos(elevation) * np.cos(azimuth),
                       np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])
    x = atoms["C5"] - atoms["O2"]
    x = x - normal * np.dot(x, normal)
    x /= np.linalg.norm(x)
    y = np.cross(normal, x)
    return atoms["O2"].copy(), np.stack((x, y, normal))


def project(points, origin, rotation):
    if not np.allclose(rotation @ rotation.T, np.eye(3), rtol=0, atol=1e-12) or not np.isclose(np.linalg.det(rotation), 1, atol=1e-12):
        raise ValueError("Camera rotation must be rigid and right handed")
    return (np.asarray(points) - origin) @ rotation.T


def note(ax, text, point, label, *, color=None, size=13, align="left"):
    return ax.annotate(text, xy=point, xytext=label, textcoords="data", fontsize=size,
                       color=color or COLORS["ink"], ha=align, va="center",
                       arrowprops={"arrowstyle": "-", "color": COLORS["muted"], "lw": 0.8,
                                   "shrinkA": 4, "shrinkB": 6},
                       bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": "none"},
                       zorder=30)


def draw_ligand(ax, ligand, by_id, origin, rotation, *, detailed=False):
    projected = {atom["id"]: project(xyz(atom), origin, rotation) for atom in ligand["atoms"]}
    for bond in ligand["bonds"]:
        first, second = projected[bond["a"]][:2], projected[bond["b"]][:2]
        displacement = second - first
        perpendicular = np.array([-displacement[1], displacement[0]])
        perpendicular /= np.linalg.norm(perpendicular)
        offsets = [-0.035, 0.035] if detailed and bond["numeric_order"] == 2 else [0.0]
        for offset in offsets:
            ends = np.stack((first + offset * perpendicular, second + offset * perpendicular))
            ax.plot(ends[:, 0], ends[:, 1], color=COLORS["bond"], linewidth=2.15 if detailed else 1.5,
                    solid_capstyle="round", zorder=10)
    for atom in sorted(ligand["atoms"], key=lambda item: projected[item["id"]][2]):
        pos = projected[atom["id"]]
        ax.scatter(pos[0], pos[1], s=(105 if atom["element"] == "O" else 82) if detailed else 13,
                   c=COLORS[atom["element"]], edgecolors="white", linewidths=0.7 if detailed else 0.3,
                   zorder=15)
    return projected


def render(output):
    manifest, structure, topology, by_id, ligands = load_reference()
    output.mkdir(parents=True, exist_ok=True)
    source_coordinate_bytes = json.dumps([atom["xyz"] for atom in structure["atoms"]]).encode()
    traces = {chain: ca_selection(structure, chain) for chain in ("A", "B")}
    all_ca = np.array([atom["xyz"] for chain in ("A", "B") for atom in traces[chain][0]])
    overview_origin, overview_rotation = camera_overview(all_ca)
    detail_origin, detail_rotation = camera_detail(ligands["A"])
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 13, "svg.fonttype": "path",
        "svg.hashsalt": PLOT_VERSION, "savefig.facecolor": "white", "axes.unicode_minus": False,
    })
    fig = plt.figure(figsize=(SIZE_PX[0] / DPI, SIZE_PX[1] / DPI), dpi=DPI, facecolor="white")
    fig.text(0.045, 0.948, "S-Ibuprofen in Maus-COX-2", fontsize=21, weight="bold", color=COLORS["ink"])
    fig.text(0.045, 0.905, "Experimentelle Röntgenstruktur · PDB 4PH9 · 1,81 Å Auflösung", fontsize=13, color=COLORS["muted"])
    fig.add_artist(Line2D([0.045, 0.965], [0.875, 0.875], transform=fig.transFigure, color=COLORS["rule"], lw=0.8))
    fig.text(0.045, 0.830, "Proteinübersicht", fontsize=16, weight="bold", color=COLORS["ink"])
    fig.text(0.045, 0.793, "Cα-Spuren und Lage der beiden Liganden", fontsize=12, color=COLORS["muted"])
    fig.text(0.535, 0.830, "Zwei ausgewählte Atomabstände", fontsize=16, weight="bold", color=COLORS["ink"])
    fig.text(0.535, 0.793, "Untereinheit A · S-Ibuprofen, IBP A601", fontsize=12, color=COLORS["muted"])
    left = fig.add_axes([0.045, 0.260, 0.420, 0.500])
    right = fig.add_axes([0.525, 0.260, 0.440, 0.500])
    for ax in (left, right):
        ax.set_aspect("equal")
        ax.set_axis_off()
    overview_points = {}
    for chain in ("A", "B"):
        atoms, edges, _ = traces[chain]
        points = {atom["id"]: project(xyz(atom), overview_origin, overview_rotation) for atom in atoms}
        overview_points[chain] = points
        segments = [[points[first][:2], points[second][:2]] for first, second in edges]
        left.add_collection(LineCollection(segments, colors=COLORS[chain.lower()], linewidths=0.85, alpha=0.9, zorder=2))
        draw_ligand(left, ligands[chain], by_id, overview_origin, overview_rotation)
        atom = next(atom for atom in ligands[chain]["atoms"] if atom["label_atom_id"] == "C6")
        anchor = project(xyz(atom), overview_origin, overview_rotation)[:2]
        note(left, f"IBP {chain}601", anchor, (-39, -36) if chain == "A" else (18, -36), size=12)
    left.text(-41, 36, "Untereinheit A", color=COLORS["a"], fontsize=12, weight="bold")
    left.text(9, 36, "Untereinheit B", color=COLORS["b"], fontsize=12, weight="bold")
    left.set_xlim(-52, 52)
    left.set_ylim(-43, 43)
    projected = draw_ligand(right, ligands["A"], by_id, detail_origin, detail_rotation, detailed=True)
    contacts = []
    for historical, atom_id in TARGET_IDS.items():
        raw, oxygen = by_id[atom_id], by_id[OXYGEN_ID]
        original_distance = float(np.linalg.norm(xyz(raw) - xyz(oxygen)))
        source_pair = np.array([raw["xyz"], oxygen["xyz"]])
        rotated_pair = project(source_pair, detail_origin, detail_rotation)
        if not np.isclose(np.linalg.norm(rotated_pair[0] - rotated_pair[1]), original_distance, rtol=0, atol=1e-12):
            raise ValueError("Camera rotation changed a 3D contact distance")
        first, second = rotated_pair[:, :2]
        right.plot([first[0], second[0]], [first[1], second[1]], color=COLORS["contact"], lw=1.35,
                   linestyle=(0, (3.8, 2.8)), zorder=4)
        right.scatter(first[0], first[1], s=130, c=COLORS[raw["element"]], edgecolors=COLORS["ink"], linewidths=1, zorder=17)
        atom_label = f"{historical} · {raw['label_atom_id']}"
        label_point = (-3.3, -3.75) if historical == "Arg120" else (-3.3, 3.15)
        note(right, atom_label, first, label_point, size=13)
        distance_point = (-1.8, -1.28) if historical == "Arg120" else (-1.9, 0.75)
        right.text(*distance_point, f"{original_distance:.2f} Å".replace(".", ","), fontsize=14, weight="bold",
                   ha="center", color=COLORS["ink"], zorder=25,
                   bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "none"})
        contacts.append({
            "historical_residue": historical, "protein_atom_id": atom_id, "protein_atom_name": raw["label_atom_id"],
            "protein_auth_seq_id": raw["auth_seq_id"], "ligand_atom_id": OXYGEN_ID, "ligand_atom_name": "O2",
            "source_xyz_angstrom": source_pair.tolist(), "distance_3d_angstrom": original_distance,
            "display_text": f"{original_distance:.2f} Å".replace(".", ","),
            "projected_endpoints_angstrom": rotated_pair[:, :2].tolist(),
            "distance_2d_projection_angstrom": float(np.linalg.norm(first - second)),
        })
    right.text(0.45, 0.33, "O2", fontsize=11, ha="center", color=COLORS["O"], weight="bold")
    o1 = next(atom for atom in ligands["A"]["atoms"] if atom["label_atom_id"] == "O1")
    o1_xy = projected[o1["id"]][:2]
    right.text(o1_xy[0] + 0.28, o1_xy[1] - 0.12, "O1", fontsize=11, color=COLORS["O"], weight="bold")
    right.set_xlim(-3.6, 8.7)
    right.set_ylim(-4.2, 3.7)
    fig.text(0.045, 0.215, "Spuren verbinden aufeinanderfolgende Cα-Atome.", fontsize=11.5, color=COLORS["muted"])
    fig.text(0.045, 0.183, "Keine Darstellung von Helices oder Bindungstypen.", fontsize=11.5, color=COLORS["muted"])
    for xpos, color, label in [(0.535, COLORS["C"], "Kohlenstoff"), (0.686, COLORS["O"], "Sauerstoff"), (0.828, COLORS["N"], "Stickstoff")]:
        fig.add_artist(Line2D([xpos], [0.221], marker="o", markersize=7, color=color, linestyle="None", transform=fig.transFigure))
        fig.text(xpos + 0.012, 0.215, label, fontsize=11.5, color=COLORS["muted"])
    fig.text(0.535, 0.183, "Gestrichelt: räumliche Abstände, keine Bindungsstärken.", fontsize=11.5, color=COLORS["muted"])
    fig.add_artist(Line2D([0.045, 0.965], [0.151, 0.151], transform=fig.transFigure, color=COLORS["rule"], lw=0.8))
    fig.text(0.045, 0.111, "Orthogonale Projektionen unveränderter Koordinaten · unterschiedliche Ansichten und Maßstäbe", fontsize=11.5, color=COLORS["ink"])
    fig.text(0.045, 0.073, "Quelle: PDB 4PH9 · Orlando et al. (2015) · COX-LAB V0.3 / Daten V0.2a · Entwurf zur Autorenprüfung", fontsize=10.5, color=COLORS["muted"])
    png = output / f"{STEM}.png"
    svg = output / f"{STEM}.svg"
    fig.savefig(png, dpi=DPI, metadata={"Software": f"COX-LAB {PLOT_VERSION}; Matplotlib {matplotlib.__version__}"})
    fig.savefig(svg, metadata={"Date": None, "Creator": f"COX-LAB {PLOT_VERSION}", "Description": "Orthographic projections of original PDB 4PH9 coordinates; article draft."})
    plt.close(fig)
    if source_coordinate_bytes != json.dumps([atom["xyz"] for atom in structure["atoms"]]).encode():
        raise ValueError("Source coordinates were modified")
    paths = ["manifest.json", "structure.json", "ligand-topology.json", "source/4PH9.cif", "source/IBP.cif"]
    provenance = {
        "schema": "cox-article-figure-1", "status": "draft_for_author_review", "app_version": "0.3",
        "dataset_id": manifest["dataset_id"], "dataset_version": manifest["dataset_version"],
        "structure_id": "4PH9", "species": "Mus musculus", "method": "X-RAY DIFFRACTION",
        "entry_version": manifest["entry_version"], "source_frame": structure["source_frame"],
        "original_coordinates_changed": False, "display_transform_only": True,
        "rendering": "Orthogonal coordinate projection; not an application screenshot",
        "projection_convention": "camera_xyz = (source_xyz - origin_angstrom) @ rotation_rows.T; draw x,y",
        "source_files": [{"path": f"data/4ph9/0.2a/{name}", "sha256": digest(DATA / name)} for name in paths],
        "citations": manifest["citations"],
        "plot": {"version": PLOT_VERSION, "script": "scripts/build_article_figure.py", "script_sha256": digest(Path(__file__)),
                 "python": platform.python_version(), "numpy": np.__version__, "matplotlib": matplotlib.__version__,
                 "png_pixels": list(SIZE_PX), "png_dpi_metadata": DPI, "svg_text": "embedded glyph paths",
                 "font": "DejaVu Sans", "atom_positions_offset": False,
                 "bond_stroke_offsets_angstrom": [-0.035, 0.035], "bond_stroke_note": "Parallel strokes depict CCD double bonds; atom centres stay at projected source positions."},
        "overview": {"origin_angstrom": overview_origin.tolist(), "rotation_rows": overview_rotation.tolist(),
                     "camera_rule": "SVD of both C-alpha traces; first two directions have positive largest-magnitude coordinate; normal is their cross product",
                     "selection": "Model 1, protein CA, alt_id null or A; both original IBP instances",
                     "trace_policy": "Connect only consecutive label_seq_id with 3D C-alpha distance <= 4.5 angstrom; no helix or chemical-bond assignment",
                     "chains": {chain: {"atom_ids": [atom["id"] for atom in traces[chain][0]], "edges": traces[chain][1],
                                       "omitted_gaps": traces[chain][2], "ligand_instance_id": ligands[chain]["instance_id"],
                                       "ligand_atom_ids": [atom["id"] for atom in ligands[chain]["atoms"]]} for chain in ("A", "B")}},
        "detail": {"origin_angstrom": detail_origin.tolist(), "rotation_rows": detail_rotation.tolist(),
                   "camera_rule": "View normal azimuth 180 deg, elevation 50 deg; horizontal direction is projected O2-to-C5 vector",
                   "ligand_instance_id": ligands["A"]["instance_id"], "ligand_atom_ids": [atom["id"] for atom in ligands["A"]["atoms"]],
                   "ligand_atoms": [{"id": atom["id"], "name": atom["label_atom_id"], "element": atom["element"], "source_xyz_angstrom": atom["xyz"]} for atom in ligands["A"]["atoms"]],
                   "ligand_bonds": [{"a": bond["a"], "b": bond["b"], "ccd_order": bond["order"], "numeric_order": bond["numeric_order"]} for bond in ligands["A"]["bonds"]],
                   "protein_selection": "Only the two measured heavy-atom endpoints; no invented side-chain connectivity",
                   "contacts": contacts, "distance_note": "Labels are 3D Euclidean distances; apparent 2D line lengths are projection dependent.",
                   "chemical_note": "CCD dictionary bond orders are retained; they do not establish experimental protonation."},
        "outputs": [{"file": png.name, "sha256": digest(png)}, {"file": svg.name, "sha256": digest(svg)}],
    }
    (output / f"{STEM}.json").write_text(json.dumps(provenance, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (output / f"{STEM}_Legende.md").write_text(caption(), encoding="utf-8")
    return [f"{STEM}.png", f"{STEM}.svg", f"{STEM}.json", f"{STEM}_Legende.md"]


def caption():
    return """# COX-LAB V0.3 – Legende zur Artikelabbildung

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
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare a fresh render with the four saved output files")
    args = parser.parse_args()
    if args.check:
        with tempfile.TemporaryDirectory(prefix="cox-article-check-") as temporary:
            names = render(Path(temporary))
            changed = [name for name in names if not (OUTPUT / name).is_file() or (OUTPUT / name).read_bytes() != (Path(temporary) / name).read_bytes()]
            if changed:
                raise SystemExit("Article figure differs: " + ", ".join(changed))
        print("Article figure: all four files reproduced byte-identically.")
    else:
        names = render(OUTPUT)
        print("Rendered " + ", ".join(names))


if __name__ == "__main__":
    main()
