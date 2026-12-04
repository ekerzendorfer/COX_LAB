# Boltz-GUI unter Windows mit RTX 4070 SUPER

**Stand: 4. Dezember 2026. Dokumentations- und Quelltextprüfung; auf deinem Rechner noch nicht installiert oder mit der GPU getestet.**

[Zurück zu COX-LAB](https://ekerzendorfer.github.io/COX_LAB/index.html?v=0.5e) · [Materialien](https://ekerzendorfer.github.io/COX_LAB/materialien.html)

Die RTX 4070 SUPER hat 12 GB Grafikspeicher. Lokale Boltz-Versuche sind grundsätzlich eine Option. Ob unser COX-Komplex mit 551 Aminosäuren, Ibuprofen und Häm in diese 12 GB passt, muss ein konkreter Lauf zeigen. Die Installation allein beantwortet diese Frage nicht.

## Was hier eigentlich installiert wird

Die GUI besteht aus zwei Programmen, die gleichzeitig laufen:

| Teil | Aufgabe | Adresse nach dem Start |
|---|---|---|
| Python-Backend | Nimmt Eingaben an und startet Boltz auf dem Rechner | http://localhost:6969 |
| React/Vite-Frontend | Eingabeformulare, Aufträge und Ergebnisdarstellung | http://localhost:6868 |

Der Browser ist die Bedienoberfläche. Die GPU-Arbeit findet auf deinem Rechner statt. Ohne eigene MSA-Datei verwendet dieses Projekt zusätzlich den externen MSA-Server. Es handelt sich nicht um ein fertiges Windows-Installationsprogramm und auch nicht um einen neuen kostenlosen GPU-Cloudzugang.

## A. Sinnvolle Umgebung vorbereiten

Die folgenden Angaben gehen von Windows 11 aus. Für diese Kombination empfehle ich WSL 2 mit Ubuntu 24.04 LTS: Linux läuft dabei innerhalb von Windows; du musst Windows nicht ersetzen.

### 1. NVIDIA-Treiber und WSL

Den aktuellen NVIDIA-Windows-Treiber für die RTX 4070 SUPER installieren beziehungsweise aktualisieren. NVIDIA weist für WSL ausdrücklich darauf hin, keinen zusätzlichen Linux-Displaytreiber in Ubuntu zu installieren. Auch eine pauschale CUDA-13-Toolkit-Neuinstallation gehört nicht zu diesem Weg.

Falls WSL noch nicht eingerichtet ist, **PowerShell als Administrator** öffnen:

```powershell
wsl --install -d Ubuntu-24.04
```

Windows bei Aufforderung neu starten. Ubuntu einmal öffnen und den Linux-Benutzernamen samt Passwort einrichten. Danach in PowerShell:

```powershell
wsl --update
wsl --list --verbose
```

Bei Ubuntu muss Version **2** stehen. Falls schon eine passende WSL-2-Umgebung besteht, kann diese verwendet werden; kein zweites Ubuntu ist nötig.

### 2. GPU in Ubuntu prüfen

Alle folgenden Linux-Befehle gehören in das **Ubuntu-Terminal**, nicht in PowerShell:

```bash
nvidia-smi
```

Die Ausgabe muss die RTX 4070 SUPER erkennen. Fehlt der Befehl lediglich im Suchpfad, nennt NVIDIA für WSL auch `/usr/lib/wsl/lib/nvidia-smi`. Erscheint dort ebenfalls keine nutzbare GPU, ist zuerst die Windows-/WSL-Verbindung zu klären. Boltz oder eine andere GPU-Auswahl in der GUI können das nicht reparieren.

### 3. Hilfsprogramme, Python und Node.js

In Ubuntu:

```bash
sudo apt update
sudo apt install git curl build-essential python3-venv pipx
pipx install uv
pipx ensurepath
```

Das Ubuntu-Terminal danach schließen und neu öffnen. Prüfen und die bewusst gewählte Python-Version bereitstellen:

```bash
uv --version
uv python install 3.12.16
```

Python 3.12 ist hier eine gezielte Wahl: Das GUI-Projekt nennt zwar „3.12+“, der aktuell geprüfte Boltz-Kern 2.2.1 unterstützt jedoch Python unter 3.13.

Für das Frontend wird Node.js mit npm **in Ubuntu** benötigt. Eine vorhandene Node-Installation in Windows ist nicht automatisch dieselbe Umgebung. Ein möglicher Weg ist der offizielle nvm-Installationsweg. Falls nvm bereits vorhanden ist, die ersten drei Befehle überspringen:

```bash
curl -fsSLo /tmp/nvm-install-v0.41.0.sh https://raw.githubusercontent.com/nvm-sh/nvm/v0.41.0/install.sh
bash /tmp/nvm-install-v0.41.0.sh
source ~/.bashrc
nvm install 24.23.0
nvm use 24.23.0
node --version
npm --version
```

Node 24.23.0 war bei der Prüfung als LTS-Version auf der offiziellen Downloadseite geführt. Diese Version erfüllt die Anforderungen des vorhandenen Frontends. Der nvm-Installer stammt aus dem nvm-Projekt; er wurde für diese Anleitung nicht ausgeführt.

## B. So funktioniert die Originalinstallation

**Dieser Abschnitt erklärt und fixiert den untersuchten Originalstand. Er installiert weiterhin den alten Boltz-Kern 2.0.3 aus dessen Lockdatei. Für unseren endgültigen COX-Versuch ist Abschnitt C zu beachten.**

### 4. Projekt holen und geprüften Stand wählen

Im Ubuntu-Terminal:

```bash
cd ~
git clone https://github.com/ravishar313/boltz-gui.git boltz-gui-cox-review
cd ~/boltz-gui-cox-review
git switch --detach a3f8a7048f2f778746125ee8098d0316d169ef44
```

Der feste Commit verhindert, dass sich Anleitung und heruntergeladener Code unbemerkt unterscheiden. Der Ordnername ist absichtlich eigenständig. Existiert er bereits, dort nicht erneut hinein klonen.

### 5. Backend installieren und GPU-Erkennung prüfen

```bash
cd ~/boltz-gui-cox-review/backend
uv sync --frozen --python 3.12.16
```

`--frozen` verwendet die mitgelieferte Lockdatei unverändert. Damit werden die Versionen des untersuchten Projekts installiert, insbesondere Boltz 2.0.3 und Torch 2.7.1. Die Downloads und Installation können entsprechend umfangreich sein. Der Befehl startet noch keine Strukturvorhersage.

Danach in derselben Umgebung:

```bash
uv run --frozen --python 3.12.16 python - <<'PY'
import sys
import torch
from importlib.metadata import version

print('Python:', sys.version.split()[0])
print('Boltz:', version('boltz'))
print('PyTorch:', torch.__version__)
print('CUDA-Paket:', torch.version.cuda)
print('GPU erreichbar:', torch.cuda.is_available())
if not torch.cuda.is_available():
    raise SystemExit('Noch keine GPU in dieser Python-Umgebung verfügbar.')
print('GPU:', torch.cuda.get_device_name(0))
print('Grafikspeicher in GiB:', round(torch.cuda.get_device_properties(0).total_memory / 2**30, 2))
PY
```

Diese Prüfung lädt noch keine Boltz-Modellgewichte und sagt nur, ob die Umgebung die GPU erkennt. Ein späterer Kernel- oder Speicherfehler ist damit noch nicht ausgeschlossen.

### 6. Beide Dienste starten

**Ubuntu-Terminal 1, im Backend-Verzeichnis:**

```bash
cd ~/boltz-gui-cox-review/backend
uv run --frozen --python 3.12.16 run_server.py
```

Dieses Terminal offen lassen.

**Ubuntu-Terminal 2, im Frontend-Verzeichnis:**

```bash
cd ~/boltz-gui-cox-review/frontend
nvm use 24.23.0
npm ci
npm run dev
```

`npm ci` nutzt die vorhandene Paket-Lockdatei. Es wird nur bei der Einrichtung oder nach einer bewussten Änderung der Pakete benötigt. Auch dieses Terminal bleibt offen.

Im normalen Windows-Browser öffnen:

**http://localhost:6868**

`localhost` meint hier deinen Rechner. Die Adresse ist erst erreichbar, wenn der Frontend-Server läuft. Zum Beenden in den beiden Terminals jeweils **Strg+C** drücken. Beim nächsten Start genügen die Startbefehle der beiden Dienste; Python und Pakete werden nicht erneut vollständig installiert.

## C. Was vor unserem COX-Lauf angepasst werden sollte

Der Originalstand ist für unser Projekt noch keine gleichwertige Alternative zum geprüften Notebook:

1. **Boltz-Version und Python-Bereich festlegen.** Die Original-Lockdatei hält 2.0.3 fest. Eine angepasste Fassung sollte einen überprüften aktuellen Kern beziehungsweise unseren geprüften COX-Quellstand verwenden und in `pyproject.toml` Python `>=3.12,<3.13` festlegen. Ein bloßes `pip install -U` neben einer unveränderten uv-Lockdatei schafft zwei widersprüchliche Vorgaben.
2. **Laufzeitgrenze korrigieren.** Das Backend beendet den Boltz-Prozess nach 600 Sekunden. Das betrifft auch einen gesunden, aber länger dauernden Lauf. Für COX braucht es eine geeignete längere Grenze beziehungsweise ein ordentliches Job-Handling mit Logausgabe und Abbruchmöglichkeit. Eine größere Zahl allein behebt noch nicht die blockierende Statusabfrage.
3. **Die bewährten Versuchsbedingungen übernehmen.** Die Original-GUI setzt `--use_potentials`, Seed und weitere Einstellungen unseres verbesserten Laufs nicht. Gleiche Sequenz und gleicher Wirkstoff reichen daher nicht zur Wiederholung dieses Laufs.
4. **Zuerst ein Strukturmodell, keine Affinitätsberechnung.** Eine GPU, ein Modell, keine parallelen Jobs. COX-Sequenz, Ibuprofen-Stereochemie und Ladung sowie Häm müssen aus den geprüften Eingaben übernommen werden. Das spart vermeidbare Zusatzlast, garantiert aber noch keinen Erfolg unter 12 GB.
5. **Affinitätsanzeige überarbeiten.** Im Original sind pIC50 und Energieeinheiten vermischt; außerdem enthält eine IC50-Umrechnung einen Fehler. Für die Lern-App werden diese Anzeigen nicht ungeprüft übernommen.

Ich habe diese Anpassungen hier bewusst noch nicht als ausgeführten Patch ausgegeben. Ein aufgelisteter Codewechsel wäre kein GPU-Test. Vor einem verlässlichen lokalen COX-Paket müssen die zusammengehörenden Versionen und das Laufzeitverhalten auf der Zielumgebung geprüft werden.

### Fehler richtig einordnen

| Meldung / Verhalten | Was damit zunächst gemeint ist |
|---|---|
| `localhost:6868` nicht erreichbar | Frontend läuft nicht oder wurde beendet; kein Beleg für eine ungeeignete GPU. |
| `nvidia-smi` erkennt keine GPU | Windows-/WSL-/Treiber-Verbindung prüfen. |
| PyTorch meldet CUDA `False` | Python-/PyTorch-Umgebung sieht die GPU noch nicht. |
| `CUDA out of memory` | Der konkrete Lauf überschreitet verfügbaren Grafikspeicher; die GUI erweitert diesen nicht. |
| Abbruch nach genau ungefähr zehn Minuten | Die feste 600-Sekunden-Grenze im GUI-Backend. |
| cuEquivariance-/Triton-Fehler | Kernel-/Paketkompatibilität prüfen. `--no_kernels` ist kein pauschaler Speichersparmodus. |

Die empfohlenen Voraussetzungen und der Originalablauf wurden anhand der folgenden Quellen und des festgehaltenen Quellcodes geprüft. Eine erfolgreiche Installation oder Laufzeit auf deiner Karte ist damit noch nicht praktisch nachgewiesen.

## Quellen

- GUI-README des geprüften Stands: https://github.com/ravishar313/boltz-gui/blob/a3f8a7048f2f778746125ee8098d0316d169ef44/README.md
- CLI-Aufruf und 600-Sekunden-Limit: https://github.com/ravishar313/boltz-gui/blob/a3f8a7048f2f778746125ee8098d0316d169ef44/backend/app.py#L411-L485
- Original-Lockdatei: https://github.com/ravishar313/boltz-gui/blob/a3f8a7048f2f778746125ee8098d0316d169ef44/backend/uv.lock
- NVIDIA-Kartendaten: https://www.nvidia.com/en-us/geforce/graphics-cards/40-series/rtx-4070-family/
- NVIDIA-CUDA unter WSL: https://docs.nvidia.com/cuda/wsl-user-guide/index.html
- Microsoft-WSL-Installation: https://learn.microsoft.com/en-us/windows/wsl/install
- Ubuntu 24.04 in WSL: https://ubuntu.com/wsl/docs/stable/howto/install-ubuntu-wsl2/
- uv-Installation: https://docs.astral.sh/uv/getting-started/installation/
- uv-Lockdateien und `--frozen`: https://docs.astral.sh/uv/concepts/projects/sync/
- nvm: https://github.com/nvm-sh/nvm
- Node.js-LTS-Versionen: https://nodejs.org/en/download
- Python 3.12.16: https://www.python.org/downloads/release/python-31216/
- Offizieller Boltz-Kern: https://github.com/jwohlwend/boltz
- Boltz-Pythonbereich: https://github.com/jwohlwend/boltz/blob/main/pyproject.toml
- Boltz-Vorhersageparameter: https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md
- Python-Timeout-Verhalten: https://docs.python.org/3.12/library/subprocess.html#subprocess.run
