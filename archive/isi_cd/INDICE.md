# Índice de decisiones anteriores · ISI y CD

Material de decisiones **descartadas o superadas** del golden de ISI y CD. Se conserva para documentar cómo se llegó a la configuración vigente, **no se mantiene**: los notebooks de esta carpeta no corren con el código actual. Para verlos funcionando, hacer checkout del commit de la columna "Dónde funciona" (por ejemplo `git switch --detach c64cc21`) y correrlos desde su ubicación original.

Las decisiones están en [`GUIA_ISI_CD.md`](../../models/floating_point/emulador-golden/docs/golden_model/GUIA_ISI_CD.md), §1. La configuración vigente se resume en la guía, sección "Estructura del repositorio", y en la *Guía de lectura* del notebook 09.

## Archivos archivados

| Elemento | Qué era | Qué lo superó | Fecha | Última versión | Dónde funciona | Ubicación original |
|---|---|---|---|---|---|---|
| [`notebooks/07_cd_parametros_cdc.ipynb`](notebooks/07_cd_parametros_cdc.ipynb) | CD en el punto de diseño del compensador (CDC): 60 GBd, 72 GSa/s, 200 km de SSMF (~3400 ps/nm), N<sub>CD</sub> = 2048 | Decisión 35 (rango 0 a 200 ps/nm, z ≤ 10 km) y decisión 38 ((L, V) = (128, 32)) | 2026-11-22 / 2026-12-05 | 3a868fa | c64cc21 (último commit antes de D3.0) | `models/floating_point/emulador-golden/notebooks/` |
| [`notebooks/entregas/07_avance_cd_punto_diseno.ipynb`](notebooks/entregas/07_avance_cd_punto_diseno.ipynb) | Entrega al grupo del CDC (27/10/2026): cadena Tx 16-QAM → CD de 200 km → Rx, pulso RC | Decisiones 35 y 38 (igual que el anterior) | 2026-11-22 / 2026-12-05 | 03eb576 | c64cc21 | `models/floating_point/emulador-golden/notebooks/entregas/` |
| [`notebooks/05_cuantizacion.ipynb`](notebooks/05_cuantizacion.ipynb) | Exploración de bits C3.1 y C3.2: anchos de la decisión 32 (CD con W<sub>d</sub> = 20, entrada `<14, 1>`, salida `<14, 2>`; ISI con acumulador de precisión completa), N<sub>CD</sub> = 512 y 2048 | Decisión 36 ((W<sub>d</sub>, W<sub>c</sub>) = (17, 12)), decisión 38 y D3.0b (ISI con h real y acumulador de 2 bits). Se descarta: la cuantización se vuelve a analizar cuando la arquitectura esté cerrada (D3.2a) | 2026-12-06 | 29d6fab | c64cc21 | `models/floating_point/emulador-golden/notebooks/` |
| [`docs/Arquitectura de la FFT del bloque de CD — Recomendación y especificación.md`](<docs/Arquitectura de la FFT del bloque de CD — Recomendación y especificación.md>) | Especificación de la FFT de la CD: N<sub>CD</sub> ∈ {512, 2048}, V = L/2, anchos de la decisión 32, opciones A y B de 16 u 8 carriles | Decisiones 36 y 38. Se reemplaza por una especificación nueva con la arquitectura vigente (pendiente, D3.2d) | 2026-12-05 | 177b1d8 | — (documento) | `models/floating_point/emulador-golden/docs/golden_model/` |
| `figuras/07_*` (6 archivos, borrados) | Figuras del notebook 07 | Igual que el notebook 07 | 2026-12-06 | 3a868fa | se regeneran en c64cc21 | `models/floating_point/emulador-golden/docs/golden_model/figuras/` |

## Secciones superadas que quedan dentro del notebook 09

No se separan del notebook (las celdas dependen unas de otras y el `informe.html` es uno solo). Cada una tiene una **Nota (D3.2a)** al principio: el rango (0 a 200 ps/nm) y el paralelismo (12 por ciclo, FFT de 16 carriles) quedaron definidos, y lo que muestran fueron pruebas de un escenario propuesto que no se podía realizar. Notebook: [`studies/isi_cd/notebooks/09_evidencias_cd_isi_72gsps.ipynb`](../../studies/isi_cd/notebooks/09_evidencias_cd_isi_72gsps.ipynb).

| Sección | Qué probaba | Qué lo superó | Fecha | Commit en que se agregó o se vio por última vez vigente |
|---|---|---|---|---|
| E1, E2, E5 (puntos de 300 a 800 ps/nm) | Extensión opcional del rango hasta 800 ps/nm (800GBASE-ER1, 40 km) | Decisión 35 | 2026-11-22 | 4b6ce20 (D2.1) |
| E4 | Recursos por fórmula con P = 48 | Decisión 38 | 2026-12-05 | 4b6ce20 (D2.1), regenerada en 5db3fdc (D2.11) |
| E9 (T-E9, T-E9e a T-E9g, G-E9b) | Modelo de recursos con (256, 64) y P = 48; la calibración (T-E9c) y la ISI (T-E9d) siguen vigentes | Decisiones 36 (D2.5) y 38 | 2026-11-22 / 2026-12-05 | 047c330 (D2.2) |
| E11 (T-E11c) | Recursos con P = 48 y 96 por tolerancia | Decisión 38 | 2026-12-05 | a8f8678 (D2.9) |
| E13 | Descomposiciones radix-2<sup>k</sup> con 64 carriles (P = 48) | Decisión 38; la comparación vigente es E17 | 2026-12-05 | d03ba90 (D2.8) |
| E14 | Qué hace falta para P = 96 (128 carriles) | Decisión 38 | 2026-12-05 | a8f8678 (D2.9) |
| E8 (filas con P = 48 u 800 ps/nm) | Resumen de propuestas | *Conclusiones* del 09 (D3.0) | 2026-12-05 | 5db3fdc (D2.11) |

## Decisiones superadas que siguen en el código como herramienta

No se archivan porque la guía las conserva a propósito y los tests las usan.

| Herramienta | Decisión de origen | Para qué se conserva |
|---|---|---|
| `HardwareParams.N_CD_VALUES` = (512, 2048), `cd_N`, `ChromaticDispersion(N=…)`, versiones (1024, 512) y (4096, 2048) de `CD_VERSIONS` | 30 (superada por la 38) | Escenarios largos de los hitos 3 a 5 (notebook 04) |
| (256, 64) en `CD_VERSIONS` | 36 (alternativa documentada) | Comparaciones de arquitectura (E3, E16, E20) |
| `CdFixedConfig.decision32()` | 32 (superada por la 36) | Reproducir la exploración de bits de C3.2 |
| `K_rule`, `mode="explore"`, `design="sampling"` | 6 antes de D3.0b (FIR complejo, B = 0,6·R<sub>s</sub>) | Exploración de la ISI (notebook 02) |
