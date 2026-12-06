"""Verifica el entorno de ISI y CD (D3.2e, decisión 41). Sale con código 1 si algo no coincide.

Uso: models/floating_point/emulador-golden/.venv/bin/python models/floating_point/emulador-golden/env/check_env.py

Comprueba:
  - que corre con el Python del .venv del golden, versión 3.12;
  - que cada paquete de requirements-lock.txt está instalado con esa versión exacta;
  - que se importan emulador (golden) y emulador_fixed (bit a bit) desde este repositorio;
  - que el kernel de Jupyter "emulador-golden" existe y apunta a este Python;
  - que nbstripout está activo en el repositorio.
"""
import json
import re
import subprocess
import sys
from importlib import metadata
from pathlib import Path

HERE = Path(__file__).resolve().parent
G = HERE.parent
ROOT = G.parents[2]
LOCK = HERE / "requirements-lock.txt"
KERNEL = "emulador-golden"


def norm(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def main() -> int:
    problems: list[str] = []
    warnings: list[str] = []

    venv = (G / ".venv").resolve()
    if Path(sys.prefix).resolve() != venv:
        problems.append(f"Python fuera del .venv del golden: {sys.executable} (esperado: {venv}/bin/python)")
    if sys.version_info[:2] != (3, 12):
        problems.append(f"Python {sys.version.split()[0]}; el lock es para 3.12")

    installed = {norm(d.metadata["Name"]): d.version for d in metadata.distributions()}
    pinned = {}
    for line in LOCK.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if line and "==" in line:
            name, ver = line.split("==", 1)
            pinned[norm(name)] = ver.strip()
    for name, ver in sorted(pinned.items()):
        have = installed.get(name)
        if have is None:
            problems.append(f"falta {name}=={ver}")
        elif have != ver:
            problems.append(f"{name}: instalada {have}, el lock pide {ver}")
    extra = sorted(set(installed) - set(pinned) - {"pip", "setuptools", "wheel", "emulador-golden", "emulador-fixed"})
    if extra:
        warnings.append("instalados y no fijados en el lock: " + ", ".join(extra))

    for mod, where in (("emulador", G), ("emulador_fixed", ROOT / "models" / "fixed_point")):
        try:
            m = __import__(mod)
            if where not in Path(m.__file__).resolve().parents:
                problems.append(f"{mod} se importa desde {m.__file__}, no desde {where}")
        except ImportError as e:
            problems.append(f"no se importa {mod}: {e}")

    try:
        out = subprocess.run([sys.executable, "-m", "jupyter", "kernelspec", "list", "--json"],
                             capture_output=True, text=True, check=True).stdout
        spec = json.loads(out)["kernelspecs"].get(KERNEL)
        if spec is None:
            problems.append(f"falta el kernel de Jupyter {KERNEL!r} (correr setup_env.sh)")
        else:
            argv0 = Path(spec["spec"]["argv"][0])
            if argv0.parent.parent.resolve() != venv:
                problems.append(f"el kernel {KERNEL!r} usa {argv0}, no el .venv del golden")
    except (subprocess.CalledProcessError, FileNotFoundError, KeyError, json.JSONDecodeError) as e:
        problems.append(f"no se pudo consultar los kernels de Jupyter: {e}")

    cfg = subprocess.run(["git", "-C", str(ROOT), "config", "--get", "filter.nbstripout.clean"],
                         capture_output=True, text=True).stdout.strip()
    if "nbstripout" not in cfg:
        problems.append("nbstripout no está activo en el repositorio (correr setup_env.sh)")

    for w in warnings:
        print("aviso:", w)
    if problems:
        print(f"Entorno con {len(problems)} problema(s):")
        for p in problems:
            print("  -", p)
        print("Para repararlo: models/floating_point/emulador-golden/env/setup_env.sh")
        return 1
    print(f"Entorno OK: Python {sys.version.split()[0]}, {len(pinned)} paquetes con la versión del lock, "
          f"emulador y emulador_fixed importables, kernel {KERNEL!r} y nbstripout activos.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
