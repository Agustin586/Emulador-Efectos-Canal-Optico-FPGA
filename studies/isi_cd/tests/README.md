# studies/isi_cd/tests/

Cruces del núcleo contra los modelos de los notebooks de estudio. Importan las utilidades desde `../notebooks/` (si faltan, se saltean).

| Archivo | Qué verifica |
|---|---|
| `test_cd_decision38.py` | La CD del golden con (128, 32) coincide con el modelo del 09 (configuración a de E16): H̄ idéntico, NRMSE ≤ 1e-13; la réplica bit a bit (`emulador_fixed`) da los mismos enteros que la de 16 carriles |
| `test_isi_d30b_notebooks.py` | El criterio (e) del núcleo da los mismos coeficientes que `utils_09.design_e`; peor NRMSE con K = 12 (7,13·10⁻³); punto fijo de hardware sin saturaciones y SQNR ≥ 60 dB |
| `test_e20_utils10.py` | Funciones de E20 (`utils_10`): la respuesta efectiva exacta es el promedio de las respuestas al impulso por posición; identidad con CD 0; mismo overlap-save que `utils_09`; pendiente de τ; radix idénticos en flotante; límite R ≤ V igual a `cd_os_check`; E20.7: `ChromaticDispersion` da la misma salida y su réplica bit a bit con RMS 0,20 no satura a 200 ps/nm; decisión 42 (RMS 0,20 contra pico 0,95); D3.2g: criterios de la decisión 43 en (128, 32) a 200 ps/nm |
| `test_os_common_d32h.py` | D3.2h: `utils_09.os_apply`, `utils_09.os_hbar` y `utils_10.hbar` son `cd_overlap_save` y `cd_hbar` del golden, bit a bit, en las 7 (L, V) de E20 |
| `test_d34_peak_margin.py` | D3.4: regla de margen de la decisión 34 con la señal común a RMS 0,20: pico por componente ≤ 0,95 a la salida de la CD (128, 32), de la ISI en modo hardware y de la cascada en los dos órdenes; peor caso 0,9345 |
| `test_d31_utils11.py` | D3.1 (`utils_11`, notebook 11): H̄ de la CD igual al de `ChromaticDispersion`; H<sub>ISI</sub> es la DTFT del perfil sin truncar; F (ISI en frecuencia) más cerca de la referencia que T (FIR K = 12) en los 9 perfiles; F+CD cumple 1e-2 a 200 ps/nm; bypass de cuatro modos con latencia V/2; conmutación; eco complejo exacto en frecuencia, eco largo con 200 ps/nm fuera de V, Butterworth m = 8 necesita más de 12 coeficientes; D3.1b: EVM de cada modo del bloque fusionado a ≤ 0,1 puntos de la referencia ideal |
| `test_d31k_utils11.py` | D3.1k (sección 10 del notebook 11): el bloque fusionado usa las mismas FFT que la CD sola; los grafos radix-2², radix-4 y radix-2 dan la salida de `numpy.fft` con el H̄ fusionado; T-11.10 coincide con T-E17, T-E19a y T-E16a |
| `test_d35_utils12.py` | D3.5 (`utils_12`, notebook 12): con H̄ en `<18, 1>` da los mismos enteros que `emulador_fixed`; control de E17 (67,2 dB); el H̄ fusionado en `<18, 1>` satura la tabla y el núcleo informa 0; saturación de la tabla de twiddles; la radix-4 coincide con `utils_09d`; el costo a 17/12 es el de E21 |
| `test_e21_utils10.py` | Desglose de E21: la CD (128, 32) suma 492 DSP / 28 251 LUT / 50 758 FF y la ISI 216 DSP / 18 519 LUT / 23 173 FF (los totales de E16); cantidades de piezas; el conteo de las piezas sintetizadas es el de T-E9c |

```bash
cd studies/isi_cd && pytest
```
