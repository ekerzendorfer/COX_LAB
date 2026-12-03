#!/usr/bin/env python3
"""Build the three matrix notebooks from the proven V0.4c bootstrap.

No software is installed and no model is run by this generator. Publish only
after replacing SOURCE_COMMIT_TO_BE_PINNED with the backend/input commit.
"""
from __future__ import annotations

import argparse
import ast
import copy
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "notebooks/COX_LAB_Boltz2_Folgelauf_V0.4c.ipynb"
UNPINNED = "SOURCE_COMMIT_TO_BE_PINNED"
SYSTEMS = {
    "cox2-celecoxib": {
        "file": "COX_LAB_Boltz2_COX2_Celecoxib_V0.5a.ipynb",
        "title": "COX-2 + Celecoxib",
        "purpose": "Zwei Wirkstoffe in derselben Enzymtasche vergleichen.",
        "protein": "Maus-COX-2",
        "ligand": "Celecoxib in der festgelegten neutralen Form",
        "reference": "3LN1 (Maus)",
        "order": 1,
    },
    "cox1-ibuprofen": {
        "file": "COX_LAB_Boltz2_COX1_Ibuprofen_V0.5a.ipynb",
        "title": "COX-1 + S-Ibuprofen",
        "purpose": "Denselben Wirkstoff an COX-1 und COX-2 vergleichen.",
        "protein": "Maus-COX-1",
        "ligand": "S-Ibuprofen-Carboxylat mit Ladung −1",
        "reference": "1EQG (Schaf; homologe Vergleichsstruktur)",
        "order": 2,
    },
    "cox1-celecoxib": {
        "file": "COX_LAB_Boltz2_COX1_Celecoxib_V0.5a.ipynb",
        "title": "COX-1 + Celecoxib",
        "purpose": "Die Vierer-Matrix ergänzen und bevorzugte Hemmung diskutieren.",
        "protein": "Maus-COX-1",
        "ligand": "Celecoxib in der festgelegten neutralen Form",
        "reference": "3KK6 (Schaf; homologe Vergleichsstruktur)",
        "order": 3,
    },
}


def substitute(source: str, old: str, new: str) -> str:
    """Fail if the proven template changed instead of silently missing a patch."""
    if source.count(old) != 1:
        raise ValueError(f"Expected exactly one template occurrence: {old!r}")
    return source.replace(old, new, 1)


def source(nb, index):
    return "".join(nb["cells"][index]["source"])


def put(nb, index, value):
    nb["cells"][index]["source"] = value.splitlines(keepends=True)
    if nb["cells"][index]["cell_type"] == "code":
        ast.parse(value)
        nb["cells"][index]["execution_count"] = None
        nb["cells"][index]["outputs"] = []


def build_notebook(system, source_commit):
    if system not in SYSTEMS:
        raise ValueError("Unknown matrix system")
    if source_commit != UNPINNED and (
            not re.fullmatch(r"[0-9a-f]{40}", source_commit) or source_commit == "0" * 40):
        raise ValueError("A full, nonzero source commit is required")
    spec = SYSTEMS[system]
    nb = copy.deepcopy(json.loads(TEMPLATE.read_text(encoding="utf-8")))
    nb["metadata"]["colab"]["name"] = spec["file"]
    nb["metadata"]["colab"]["provenance"] = []
    for index, cell in enumerate(nb["cells"]):
        cell["id"] = f"{system}-{index:02}"
        cell["metadata"] = {}

    put(nb, 0, f'''# COX-LAB · {spec["title"]} · V0.5a

**Berechnung {spec["order"]} von 3 zur Ergänzung unserer Vergleichsmatrix.**

{spec["purpose"]} Dieses Notebook berechnet **{spec["protein"]}, {spec["ligand"]} und Häm** als Komplex. Es gibt genau ein Strukturmodell aus.

## So starten

Unter **Laufzeit → Laufzeittyp ändern**: **Python 3 · T4 GPU · Neueste (empfohlen)** wählen und **Speichern** anklicken. Danach die sechs nummerierten Schritte nacheinander ausführen. **Es sind keine Parameter zu bearbeiten und keine Eingabedateien hochzuladen.**

Der erfolgreiche Startweg des zweiten Ibuprofen-Piloten bleibt erhalten: getrenntes Python 3.12.16, festgelegte Boltz-Version und Modellgewichte sowie chemische und geometrische Unterstützung (`use_potentials`). Das zu dieser Enzymsequenz gehörende Sequenzalignment ist bereits enthalten. Experimentelle Ligandenkoordinaten werden der Vorhersage nicht als Ziel vorgegeben.

Die drei Notebooks können unabhängig voneinander abgearbeitet werden. Für denselben Enzymtyp werden dieselbe Proteinsequenz und dasselbe gespeicherte Alignment verwendet. In einer neuen Colab-Sitzung müssen Software und rund 6,20 GB Modelldateien erneut geladen werden. Befinden sich bereits geprüfte Dateien im gemeinsamen Arbeitsordner, werden sie weiterverwendet.

**Schritt 5 bitte genau einmal ausführen und danach das Rückgabe-ZIP aus Schritt 6 im COX-LAB-Chat hochladen.** Währenddessen können App und Lernmaterialien weiterentwickelt werden. Es ist nicht erforderlich, mehrere GPU-Sitzungen gleichzeitig zu starten.

Der automatische Grundcheck prüft Identität und grobe Geometrie des tatsächlichen Ergebnisses. Die Überlagerung mit dem Experiment und die fachliche Auswertung folgen nach dem Upload. Diese neue Kombination wurde bei der Vorbereitung des Notebooks noch nicht auf einer GPU berechnet.
''')

    startup = source(nb, 2)
    startup = substitute(startup,
                         'FOLLOWUP_RUN_ATTEMPTED = globals().get("FOLLOWUP_RUN_ATTEMPTED", False)',
                         'MATRIX_RUN_ATTEMPTS = globals().get("MATRIX_RUN_ATTEMPTS", {})')
    startup = re.sub(r'^COX_COMMIT = "[0-9a-f]{40}"$', f'COX_COMMIT = "{source_commit}"', startup,
                     count=1, flags=re.MULTILINE)
    startup = substitute(startup, 'PROFILE = "guided-v04c"',
                         f'PROFILE = "matrix-guided-v05a"\nSYSTEM = "{system}"')
    startup = substitute(startup, '"cox-pilot-v04b1"', '"cox-matrix-v05a"')
    startup = substitute(startup,
                         'if not re.fullmatch(r"[0-9a-f]{40}", COX_COMMIT):',
                         'if not re.fullmatch(r"[0-9a-f]{40}", COX_COMMIT) or COX_COMMIT == "0" * 40:')
    startup = substitute(startup, 'raise RuntimeError("Ungültiger fester COX-Quellstand.")',
                         'raise RuntimeError("Dieses Notebook hat noch keinen gültigen festen Quellstand. Bitte die fertig veröffentlichte Version verwenden.")')
    startup = substitute(startup,
                         'print("Laufprofil:", PROFILE, "– zweiter Lauf mit Geometrieunterstützung", flush=True)',
                         f'print("Berechnung:", SYSTEM, "– {spec["title"]} mit Geometrieunterstützung", flush=True)')
    put(nb, 2, startup)

    bootstrap = source(nb, 4)
    bootstrap = substitute(bootstrap,
                           '"notebook_version": "V0.4c", "validator_profile": "V0.4c", "profile": PROFILE,',
                           '"notebook_version": "V0.5a", "validator_profile": "V0.5a", "profile": PROFILE, "system": SYSTEM,')
    bootstrap = substitute(bootstrap, 'WORK / "COX_LAB_V0.4c_Startprotokoll.json"',
                           'WORK / f"COX_LAB_V0.5a_Startprotokoll_{SYSTEM}.json"')
    put(nb, 4, bootstrap)

    put(nb, 5, '''## 3 · Festen COX-Quellstand und Eingaben laden

Der festgelegte Quellstand enthält die zu dieser Kombination gehörenden Moleküle, das passende gespeicherte Sequenzalignment und die Prüfroutinen. Vor den großen Downloads werden die Eingabedateien, GPU und freier Plattenspeicher geprüft. Jede Kombination und jeder Versuch erhalten eindeutig zugeordnete Rückgabedateien.
''')
    loader = source(nb, 6)
    loader = substitute(loader, '"scripts/run_pilot_4ph9.py"', '"scripts/run_matrix.py"')
    loader = substitute(loader, 'Bitte das veröffentlichte V0.4c-Folgenotebook verwenden.',
                         'Bitte das veröffentlichte V0.5a-Berechnungsnotebook verwenden.')
    loader = substitute(loader, '"--profile", PROFILE', '"--system", SYSTEM')
    put(nb, 6, loader)

    put(nb, 7, '''## 4 · Boltz-Umgebung und Modelldateien vorbereiten

Vorhandene Dateien werden geprüft und weiterverwendet. In einer neuen Colab-Sitzung beginnt hier der größere Download: Software sowie etwa 6,20 GB Checkpoints und Moleküldaten. Bei ruhiger Programmausgabe erscheint regelmäßig eine Statusmeldung.

Die Eingabe und GPU werden vor der Vorhersage geprüft. Der zusätzliche Affinitäts-Checkpoint gehört zum offiziellen Downloadweg; dieses Notebook berechnet keine Affinität. Es verwendet die Geometrieunterstützung des erfolgreichen zweiten Piloten und bleibt auf ein ausgegebenes Strukturmodell begrenzt.
''')
    setup = source(nb, 8)
    setup = substitute(setup, '"--profile", PROFILE', '"--system", SYSTEM')
    setup = substitute(setup, 'Jetzt kann der zweite Lauf mit Geometrieunterstützung gestartet werden.',
                       f'Jetzt kann {spec["title"]} mit Geometrieunterstützung berechnet werden.')
    put(nb, 8, setup)

    put(nb, 9, f'''## 5 · {spec["title"]} einmal berechnen

Die Zelle erzeugt einen neuen Laufordner. Die KI erhält die festgelegten Moleküle und das zu **{spec["protein"]}** gehörende gespeicherte Sequenzalignment. Experimentelle Koordinaten dienen später dem Vergleich und werden hier nicht als Lösung übergeben.

Nach der Vorhersage folgen die technische Rückgabeprüfung und ein für diesen Wirkstoff geeigneter Grundcheck der tatsächlichen Koordinaten. Auch bei einer Fehlermeldung bitte anschließend Schritt 6 ausführen, sofern ein Rückgabepaket erzeugt wurde. Ein einzelnes Modell erlaubt noch keine Aussage über die bevorzugte Hemmung eines Enzymtyps.
''')
    put(nb, 10, '''if not globals().get("SETUP_READY", False):
    raise RuntimeError("Bitte zuerst Schritt 4 erfolgreich ausführen.")
if globals().get("MATRIX_RUN_ATTEMPTS", {}).get(SYSTEM, False):
    raise RuntimeError("In diesem Notebook-Durchlauf wurde bereits ein Versuch gestartet. Bitte jetzt Schritt 6 zum Herunterladen ausführen; kein zweiter GPU-Lauf wird automatisch gestartet.")
(WORK / f"last-run-{SYSTEM}.json").unlink(missing_ok=True)
MATRIX_RUN_ATTEMPTS = globals().setdefault("MATRIX_RUN_ATTEMPTS", {})
MATRIX_RUN_ATTEMPTS[SYSTEM] = True
exit_code = run_live([PY312, RUNNER, "run", "--workdir", WORK, "--system", SYSTEM,
                     "--source-commit", COX_COMMIT],
                    env=RUN_ENV, label="Boltz-Berechnung starten: " + SYSTEM, check=False)
print("Runner-Exitcode:", exit_code, flush=True)
print("0 = technisch vollständig; 2 = technisch unvollständig; 1 = Startfehler.", flush=True)
print("Die Molekülprüfung wird getrennt im Rückgabebericht ausgewiesen. Der Vergleich mit dem Experiment folgt nach dem Upload.", flush=True)

import json
receipt_path = WORK / f"last-run-{SYSTEM}.json"
if receipt_path.is_file():
    receipt = json.loads(receipt_path.read_text())
    if receipt.get("system") != SYSTEM:
        raise RuntimeError("Der Laufstatus gehört nicht zu dieser Kombination. Bitte die Ausgabe zur Diagnose sichern.")
    print("Technische Rückgabe vollständig:", "ja" if receipt.get("technical_success") else "nein", flush=True)
    pose_path = Path(receipt["pose_check"]) if receipt.get("pose_check") else None
    if pose_path and pose_path.resolve().is_relative_to((WORK / "runs").resolve()) and pose_path.is_file():
        pose = json.loads(pose_path.read_text())
        print(pose.get("summary_de", "Die Molekülprüfung ist im Rückgabepaket dokumentiert."), flush=True)
        if pose.get("observed_ligand_cip"):
            print("Händigkeit aus den tatsächlichen Koordinaten:", ", ".join(pose["observed_ligand_cip"]), flush=True)
print("Jetzt Schritt 6 ausführen und die Rückgabe herunterladen.", flush=True)
''')

    put(nb, 11, f'''## 6 · Ergebnis oder Diagnose herunterladen

Die Zelle bietet ausschließlich das Rückgabepaket für **{spec["title"]}** aus diesem Notebook-Durchlauf an. Das ZIP enthält das neue Modell, die Ausgangsdaten, die technische Prüfung und den Molekül-Grundcheck, soweit die Berechnung abgeschlossen wurde. Es enthält keine großen Modellgewichte und ist auf 200 MiB begrenzt.

**Dieses ZIP bitte im COX-LAB-Chat hochladen.** Das gilt auch bei einem nicht bestandenen Grundcheck. Falls kein ZIP erzeugt wurde, bietet die Zelle den kleinen Laufstatus an. Die Kombination ist im Laufstatus und im Dateinamen erkennbar.
''')
    put(nb, 12, '''if not globals().get("MATRIX_RUN_ATTEMPTS", {}).get(globals().get("SYSTEM"), False):
    raise RuntimeError("In diesem Notebook-Durchlauf wurde noch kein Versuch gestartet; keine ältere Rückgabe wird angeboten.")
import json, hashlib
last_run = WORK / f"last-run-{SYSTEM}.json"
if not last_run.is_file():
    raise RuntimeError("Noch keine Lauf-Rückgabe vorhanden. Bitte die Fehlermeldung der vorherigen Zellen sichern.")
status = json.loads(last_run.read_text())
if status.get("system") != SYSTEM:
    raise RuntimeError("Der Rückgabezeiger gehört nicht zu dieser Kombination. Es wird keine andere Berechnung als neues Ergebnis angeboten.")
print(json.dumps(status, indent=2, ensure_ascii=False))
archive = status.get("archive", {})
download = Path(archive["path"]) if archive.get("created") else last_run
if archive.get("created"):
    if not download.resolve().is_relative_to((WORK / "returns").resolve()) or not download.is_file():
        raise RuntimeError("Der Ergebnisdownload liegt nicht im erwarteten Rückgabeordner.")
    if download.stat().st_size != archive["bytes"] or download.stat().st_size > 200 * 1024**2:
        raise RuntimeError("Die Rückgabe hat eine unerwartete Größe.")
    if hashlib.sha256(download.read_bytes()).hexdigest() != archive["sha256"]:
        raise RuntimeError("Die Rückgabe stimmt nicht mit ihrer Prüfsumme überein.")
try:
    from google.colab import files
except ImportError:
    print("Rückgabe in dieser Jupyter-Umgebung manuell herunterladen:", download)
else:
    files.download(str(download))
''')

    put(nb, 15, f'''## Was wir anschließend vergleichen

Die Vorhersage wird nach der Rückgabe geprüft und mit **{spec["reference"]}** verglichen. Für beide Wirkstoffe bleibt die Proteinsequenz innerhalb eines Enzymtyps gleich. Die COX-1-Referenzen vom Schaf sind homologe Vergleichsstrukturen; Unterschiede zu unseren Maus-Modellen sind deshalb nicht ausschließlich KI-Vorhersagefehler.

Der Wirkstoff wird beim späteren Vergleich nicht gesondert an die Referenz angepasst. Zuerst werden einander entsprechende Proteinbereiche überlagert; dieselbe Verschiebung und Drehung wird auf den gesamten Komplex angewandt. So bleibt die vorhergesagte Lage des Wirkstoffs relativ zum Protein erhalten.

Die automatische Rückgabeprüfung ist ein Grundcheck. Eine plausible Bindungslage liefert allein keine Hemmungsstärke und keine Aussage zur Arzneimittelwahl. Für den COX-1/COX-2-Lernweg ergänzen wir gekennzeichnete experimentelle Hemmungsdaten. Der Monomeransatz bildet keine vollständige Enzymdimer-Wirkung ab; mögliche Trainingsbezüge zu bekannten Strukturen bleiben eine Grenze dieses Lehrbeispiels.

**Arbeitsplan:** [Berechnungsübersicht V0.5a](https://github.com/ekerzendorfer/COX_LAB/blob/main/docs/V0.5a_BERECHNUNGEN.md) · [Lernweg, Matrix und Animation](https://github.com/ekerzendorfer/COX_LAB/blob/main/docs/V0.5_KONZEPT_VERGLEICH_ANIMATION.md).

**Primärquellen:** [Boltz-Vorhersagedokumentation des festen Softwarestands](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/docs/prediction.md) · [Colab FAQ](https://research.google.com/colaboratory/faq.html).
''')
    return nb


def write_notebooks(source_commit, output_dir=None):
    output_dir = Path(output_dir or ROOT / "notebooks")
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for system, spec in SYSTEMS.items():
        path = output_dir / spec["file"]
        path.write_text(json.dumps(build_notebook(system, source_commit), ensure_ascii=False, indent=2) + "\n",
                        encoding="utf-8")
        paths.append(path)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-commit", required=True,
                        help="Immutable backend/input commit; temporary preparation may use " + UNPINNED)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    for path in write_notebooks(args.source_commit, args.output_dir):
        print(path)


if __name__ == "__main__":
    main()
