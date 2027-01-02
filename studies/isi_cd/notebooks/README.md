# studies/isi_cd/notebooks/

| Archivo | Qué es |
|---|---|
| `08_escenario_60gbd_1p2sps.ipynb` | D1.1 y D1.2: el escenario común del equipo (60 GBd, 1,2 sps). Rango en Q1.15, CD a distancias cortas, diseño de la ISI (criterios a a e), DSP por fórmula |
| `09_evidencias_cd_isi_72gsps.ipynb` | D2.1 a D2.13: evidencias E1 a E19 de las decisiones 27 y 35 a 38. Empieza con una *Guía de lectura* |
| `10_configuracion_decidida_cd_isi.ipynb` | D3.2b y D3.2c sobre la configuración decidida: E20 (¿la CD emulada es la misma al cambiar (L, V) y el radix?) y E21 (desglose de recursos) |
| `11_isi_frecuencia_fusion_cd.ipynb` | D3.1: ¿la ISI en frecuencia (dentro del overlap-save, H̄ = H<sub>CD</sub> · H<sub>ISI</sub>) produce los mismos efectos que el FIR de K = 12? ISI sola, EVM y ojo, largo de la respuesta, conmutación, pico, bypass, efecto de cada modo del bloque fusionado (6b, D3.1b), perfiles fuera del FIR, recursos y recursos contra la CD de tres opciones (9, D3.1g), G-E9a con P = 12 (9b, D3.1h), radix de la FFT del bloque fusionado (10, D3.1k); termina con "Para el equipo" (evidencia para la decisión 37, sin decidir) |
| `12_anchos_fusion.ipynb` | D3.5: anchos de palabra del bloque fusionado CD + ISI en punto fijo. Rango de cada nodo, formato de H̄, un nodo a la vez, barrido W<sub>d</sub> × W<sub>c</sub>, interfaz, rango de CD, costo por bit, radix-4 (modelo de estudio) y figuras para presentación; termina con "Para el equipo" (sin decidir) |
| `utils_08.py` | Utilidades del 08: señal común, perfiles de ISI de referencia, criterio (e) (`best_window`, `best_ls`, `LagGram`), CSV y metadatos |
| `utils_09.py` | Utilidades del 09: overlap-save con V ≠ L/2 (`os_hbar`, `os_apply`; desde D3.2h son `cd_hbar` y `cd_overlap_save` del golden), criterio (e) sobre la señal común, figuras y CSV |
| `utils_09b.py` | E9 y E10: overlap-save bit a bit con L y V cualesquiera (`os_fixed`), rotadores por carril, modelo de recursos (conteo + calibración con `../caracterizacion_lut/resultados.csv`) y rango de parámetros de la CD |
| `utils_09c.py` | E13 y E14: descomposiciones radix-2<sup>k</sup> de la FFT de 128, P = 96 y fusión CD + ISI |
| `utils_09d.py` | E16, E17 y E18: FFT de 16 carriles, radix mixto (con etapa radix-3) y mariposas de r entradas, tablas de ROM por carril, sobremuestreo |
| `utils_10.py` | E20: CD con D, S, λ y z cualesquiera, overlap-save alineado, respuesta en frecuencia efectiva exacta (`h_eff`), retardo de grupo, ensanchamiento de un pulso, EVM compensada, límites y radix; E20.7: bloque del golden (`golden_block`) y su réplica bit a bit alineada (`golden_fixed`). E21: factores de calibración desde `caracterizacion_lut/resultados.csv` (`calibration`) y desglose pieza por pieza de la CD y la ISI (`breakdown_cd`, `breakdown_isi`) |
| `utils_11.py` | Notebook 11: perfil de ISI con su referencia sin truncar y su alineación (`make_isi`, `make_echo`, `make_measured`), T (`isi_T`), F y fusión (`hbar_fused`, `isi_F`, `fused`), referencia de la cascada (`ref_cd_isi`), respuesta efectiva con un H̄ cualquiera (`h_eff_hbar`), pendiente de τ y ensanchamiento, EVM y ojo a 4 sps |
| `utils_12.py` | Notebook 12: overlap-save bit a bit sobre las piezas de `emulador_fixed.cd_fft`, con H̄ en `<W_h, I_h>`, W<sub>d</sub> < 17 y contadores de saturación de las tablas (`Fmt`, `Sim`, `sweep`), rango por nodo (`node_ranges`), EVM del error (`evm_fixed`), costo contra los anchos (`cost`) y puertos del DSP48E2 (`fits_3dsp`) |

Las utilidades no son un paquete: los notebooks las importan desde esta carpeta, y los tests de `../tests/` agregan esta carpeta a `sys.path`. Las salidas van a `../resultados/`.
