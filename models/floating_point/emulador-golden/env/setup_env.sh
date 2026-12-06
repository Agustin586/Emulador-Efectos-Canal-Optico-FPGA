#!/usr/bin/env bash
# Crea o repara el entorno de ISI y CD en esta máquina (D3.2e, decisión 41).
#
#   models/floating_point/emulador-golden/env/setup_env.sh
#
# Hace, en orden (se puede correr las veces que haga falta):
#   1. crea models/floating_point/emulador-golden/.venv con Python 3.12, si no existe;
#   2. instala las versiones exactas de requirements-lock.txt (baja o sube lo que difiera);
#   3. instala en modo editable los paquetes propios: emulador-golden y emulador-fixed;
#   4. registra el kernel de Jupyter "emulador-golden" (el que piden los notebooks) apuntando a ese .venv;
#   5. activa nbstripout en el repositorio (borra las salidas de los notebooks al commitear);
#   6. verifica todo con check_env.py.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
G="$(cd "$HERE/.." && pwd)"
ROOT="$(cd "$G/../../.." && pwd)"
F="$ROOT/models/fixed_point/emulador-real/emulador-fixed"
PY="${PYTHON:-python3.12}"
VPY="$G/.venv/bin/python"

if ! command -v "$PY" >/dev/null 2>&1; then
    echo "Falta $PY. En Ubuntu 24.04: sudo apt install python3.12 python3.12-venv" >&2
    exit 1
fi
if [ ! -x "$VPY" ]; then
    echo "== Creando $G/.venv con $PY"
    "$PY" -m venv "$G/.venv"
fi

echo "== Instalando las versiones de requirements-lock.txt"
"$VPY" -m pip install --disable-pip-version-check -q -r "$HERE/requirements-lock.txt"

echo "== Instalando emulador-golden y emulador-fixed (editables)"
"$VPY" -m pip install --disable-pip-version-check -q --no-deps -e "$G" -e "$F"

echo "== Registrando el kernel de Jupyter emulador-golden"
"$VPY" -m ipykernel install --user --name emulador-golden --display-name "Python 3.12 (emulador-golden)" >/dev/null

echo "== Activando nbstripout en el repositorio"
(cd "$ROOT" && "$G/.venv/bin/nbstripout" --install)

echo "== Verificando"
"$VPY" "$HERE/check_env.py"
