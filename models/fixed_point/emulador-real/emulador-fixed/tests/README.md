# emulador-fixed/tests/

| Archivo | Qué verifica |
|---|---|
| `test_fixed_point_cd.py` | CD bit a bit: etapas y escalado por versión, FFT DIF e IFFT DIT contra numpy en orden bit invertido, tablas de twiddles y H̄, enteros contra una referencia, saturaciones, anchos de las decisiones 32 y 36, versiones (L, V) admitidas (C3.2.2, C3.2.3, D3.0) |
| `test_fixed_point_isi.py` | `round_shift` y `saturate_int`; FIR de la ISI en modo exploración (FIR complejo de C3.1): enteros contra un lazo entero, acumulador, saturaciones, formatos |
| `test_isi_fixed_d30b.py` | FIR de hardware (D3.0b): con h real, los 2 productos por coeficiente dan los mismos enteros que el FIR complejo; rechaza h complejo y K > 12 |

Los cruces contra los notebooks de estudio están en `studies/isi_cd/tests/`.
