# studies/isi_cd/resultados/

Salidas de los notebooks de `../notebooks/`. Se regeneran al correrlos; no se editan a mano.

| Carpeta | Contenido |
|---|---|
| `08_escenario_60gbd/` | Notebook 08: `csv/` (tablas T1 a T7), `fig/` (G1 a G6, PNG y SVG) y `meta.json` (commit, versiones, tiempos) |
| `09_evidencias_cd_isi/` | Notebook 09: `csv/` (tablas T-E*), `fig/` (figuras G-E*, PNG y SVG), `meta.json` e **`informe.html`** (el notebook ejecutado, para leer sin Jupyter) |
| `10_configuracion_decidida/` | Notebook 10: `csv/` (T-E20*, T-E21*), `fig/` (G-E20*, G-E21*), `meta.json` e `informe.html` |
| `11_isi_frecuencia_fusion_cd/` | Notebook 11 (D3.1): `csv/` (T-11.1 a T-11.10b, con T-11.6b de D3.1b, T-11.9a/b de D3.1g T-11.9c de D3.1h y T-11.10/T-11.10b de D3.1k), `fig/` (G-11.1 a G-11.9b, con G-11.6b, G-11.9 de D3.1g y G-11.9b de D3.1h), `meta.json` e `informe.html` |
| `12_anchos_fusion/` | Notebook 12 (D3.5): `csv/` (T-12.1 a T-12.9), `fig/` (G-12.1 a G-12.7), `fig/presentacion/` (P1 a P6 en 16:9, PNG de 300 dpi y SVG, y `NOTAS.md`), `meta.json` e `informe.html` |

Los nombres siguen la sección: `T-E16h_desglose.csv` es la tabla h de E16; `G-E12a_…` la figura a de E12. Los SVG se escriben con `svg.hashsalt` fijo, así que regenerarlos sin cambios no ensucia el diff.
