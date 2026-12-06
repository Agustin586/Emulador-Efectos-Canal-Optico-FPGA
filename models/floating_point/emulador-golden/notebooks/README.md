# notebooks/ · golden de ISI y CD en flotante

Notebooks que muestran y validan el **núcleo en flotante** (`emulador/`). Importan solo del paquete `emulador`. Las figuras van a `../docs/golden_model/figuras/`.

| Notebook | Qué muestra |
|---|---|
| `00_escenario_y_convenciones.ipynb` | Unidades, `Scenario`, `HardwareParams` (decisión 38) y convenciones |
| `01_estimulos.ipynb` | PRBS, mapper Gray, RRC y receptor mínimo |
| `02_isi_generica.ipynb` | Exploración de la ISI genérica a 32 GBd y 2 sps (`mode="explore"`): perfiles, orden, SNR equivalente |
| `03_cd_modelo_fisico.ipynb` | Física de la CD: H<sub>CD</sub>, β₂, β₃, R, referencia ideal |
| `04_cd_overlap_save.ipynb` | Método overlap-save y su alcance en escenarios largos (versión N = 2048 de la decisión 30), residuo de β₃ |

Los estudios de arquitectura (notebooks 08 y 09) están en `studies/isi_cd/notebooks/`; los notebooks con valores viejos (05, 07 y la entrega 07), en `archive/isi_cd/notebooks/`.

Correr con el kernel del entorno del golden (`.venv`), por ejemplo:

```bash
. .venv/bin/activate && jupyter nbconvert --to notebook --execute --inplace notebooks/02_isi_generica.ipynb
```
