# env/ · entorno reproducible de ISI y CD

Para que los notebooks y los tests corran igual en la **asus** y en la **lenovo** (decisión 41 de la guía).

| Archivo | Qué es |
|---|---|
| `requirements-lock.txt` | Versiones **exactas** de todos los paquetes del entorno (Python 3.12): numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2, pytest 9.1.1, jupyterlab 4.6.4, nbconvert, ipykernel, nbstripout, etc. |
| `setup_env.sh` | Crea o repara el entorno: `.venv` del golden, versiones del lock, `emulador-golden` y `emulador-fixed` editables, kernel de Jupyter `emulador-golden`, nbstripout. Se puede correr las veces que haga falta |
| `check_env.py` | Verifica el entorno y dice qué no coincide |

## Uso

```bash
# en cada máquina, desde la raíz del repositorio (una vez, y después de cada git pull que cambie el lock)
models/floating_point/emulador-golden/env/setup_env.sh

# para verificar sin cambiar nada
models/floating_point/emulador-golden/.venv/bin/python models/floating_point/emulador-golden/env/check_env.py
```

## Por qué fallaban los notebooks en la otra máquina

Los notebooks pedían el kernel `python3`. Abiertos desde VS Code o desde un Jupyter que no era el del `.venv`, `python3` era el **Python del sistema**: sin numpy, sin `emulador`, y en Ubuntu 24.04 `pip install` está bloqueado ahí ("externally-managed-environment"). Ahora todos los notebooks vigentes piden el kernel **`emulador-golden`**, que `setup_env.sh` registra apuntando al `.venv` del golden. En VS Code, elegir el kernel "Python 3.12 (emulador-golden)".

## Agregar o actualizar un paquete

```bash
. models/floating_point/emulador-golden/.venv/bin/activate
pip install <paquete>==<versión>
pip freeze --exclude-editable > models/floating_point/emulador-golden/env/requirements-lock.txt   # conservar las 3 líneas de cabecera
```

Commit del lock y push; en la otra máquina, `git pull` y `setup_env.sh`.
