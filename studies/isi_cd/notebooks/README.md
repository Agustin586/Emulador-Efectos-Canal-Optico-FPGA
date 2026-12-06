# studies/isi_cd/notebooks/

| Archivo | Qué es |
|---|---|
| `08_escenario_60gbd_1p2sps.ipynb` | D1.1 y D1.2: el escenario común del equipo (60 GBd, 1,2 sps). Rango en Q1.15, CD a distancias cortas, diseño de la ISI (criterios a a e), DSP por fórmula |
| `09_evidencias_cd_isi_72gsps.ipynb` | D2.1 a D2.13: evidencias E1 a E19 de las decisiones 27 y 35 a 38. Empieza con una *Guía de lectura* |
| `utils_08.py` | Utilidades del 08: señal común, perfiles de ISI de referencia, criterio (e) (`best_window`, `best_ls`, `LagGram`), CSV y metadatos |
| `utils_09.py` | Utilidades del 09: overlap-save con V ≠ L/2 (`os_hbar`, `os_apply`), criterio (e) sobre la señal común, figuras y CSV |
| `utils_09b.py` | E9 y E10: overlap-save bit a bit con L y V cualesquiera (`os_fixed`), rotadores por carril, modelo de recursos (conteo + calibración con `../caracterizacion_lut/resultados.csv`) y rango de parámetros de la CD |
| `utils_09c.py` | E13 y E14: descomposiciones radix-2<sup>k</sup> de la FFT de 128, P = 96 y fusión CD + ISI |
| `utils_09d.py` | E16, E17 y E18: FFT de 16 carriles, radix mixto (con etapa radix-3) y mariposas de r entradas, tablas de ROM por carril, sobremuestreo |

Las utilidades no son un paquete: los notebooks las importan desde esta carpeta, y los tests de `../tests/` agregan esta carpeta a `sys.path`. Las salidas van a `../resultados/`.
