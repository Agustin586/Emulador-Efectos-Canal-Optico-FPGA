# studies/isi_cd/

Estudios de arquitectura de la **ISI** y la **CD** para el escenario del proyecto (DP-16QAM, 60 GBd, 1,2 sps, 72 GS/s, fibra G.652.D). Las decisiones que respaldan están en [`GUIA_ISI_CD.md`](../../models/floating_point/emulador-golden/docs/golden_model/GUIA_ISI_CD.md), §1 (sobre todo 6, 27 y 35 a 38).

| Carpeta | Contenido |
|---|---|
| [`notebooks/`](notebooks/) | Notebooks 08 (escenario común), 09 (evidencias E1 a E19) y 10 (configuración decidida: E20 y E21) y sus utilidades `utils_08.py`, `utils_09*.py`, `utils_10.py` |
| [`resultados/`](resultados/) | Salidas de los notebooks: figuras (PNG y SVG), CSV, `meta.json` e `informe.html` |
| [`caracterizacion_lut/`](caracterizacion_lut/) | Síntesis en Vivado de piezas chicas (mariposas, rotadores) que calibran el modelo de recursos |
| [`tests/`](tests/) | Cruces del núcleo (flotante y bit a bit) contra los modelos de los notebooks |

**Por dónde empezar:** la *Guía de lectura* al principio del notebook 09 dice qué secciones están vigentes y cuáles son pruebas de escenarios que no se podían realizar.

**Los notebooks son la fuente.** Los `.ipynb` de `notebooks/` (08, 09 y 10) se editan directamente; no hay scripts que los generen. Desde D3.2j esto vale también para el 10, que hasta D3.2i se armaba con un generador fuera del repositorio.

## Cómo correr

Con el entorno del golden (`models/floating_point/emulador-golden/env/setup_env.sh` lo crea con las versiones exactas y el kernel `emulador-golden`):

```bash
. models/floating_point/emulador-golden/.venv/bin/activate     # desde la raíz del repositorio
cd studies/isi_cd
jupyter nbconvert --to notebook --execute --inplace notebooks/09_evidencias_cd_isi_72gsps.ipynb
jupyter nbconvert --to html notebooks/09_evidencias_cd_isi_72gsps.ipynb --output-dir resultados/09_evidencias_cd_isi --output informe
jupyter nbconvert --to notebook --execute --inplace notebooks/10_configuracion_decidida_cd_isi.ipynb
jupyter nbconvert --to html notebooks/10_configuracion_decidida_cd_isi.ipynb --output-dir resultados/10_configuracion_decidida --output informe
pytest                                                         # tests de esta carpeta
```

El 09 lee los CSV del 08 (`resultados/08_escenario_60gbd/csv/`) y los costos de `caracterizacion_lut/resultados.csv`; no hace falta Vivado para correrlo. Tiempos medidos en la lenovo: 08, 2 min 23 s; 09, 1 min 39 s; 10 (E20), 1 min 10 s.
