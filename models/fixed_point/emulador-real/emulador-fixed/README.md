# emulador-fixed · modelo bit a bit de la ISI y la CD

Réplica en Python, **bit a bit**, de la aritmética en punto fijo del hardware de la ISI (bloque 01) y la CD (bloque 03), con la semántica de `ac_fixed` de HALCON (decisiones 25, 26 y 33 de [`GUIA_ISI_CD.md`](../../../floating_point/emulador-golden/docs/golden_model/GUIA_ISI_CD.md)). Da los enteros esperados a la salida de cada etapa: es la referencia para el modelo de HALCON y para el RTL. Separado del golden en flotante desde D3.2a (decisión 14).

| Carpeta o archivo | Contenido |
|---|---|
| `emulador_fixed/cd_fft.py` | `cd_overlap_save_fixed`: overlap-save (L, V) = (128, 32) por defecto, FFT DIF radix-2² → ×H̄ en orden bit invertido → IFFT DIT, (W<sub>d</sub>, W<sub>c</sub>) = (17, 12) por defecto (decisiones 31, 36 y 38); `CdFixedConfig` (con `decision32()` para los anchos anteriores), tablas de twiddles y escalado |
| `emulador_fixed/isi_fir.py` | `isi_fir_fixed`: FIR de la ISI; en `mode="hardware"`, h real, K ≤ 12, 2 productos por coeficiente y acumulador con 2 bits enteros (D3.0b) |
| `emulador_fixed/integer.py` | `round_shift` y `saturate_int`: cambios de formato con enteros (redondeos `AC_RND_CONV`, `AC_RND`, `AC_TRN`, saturación) |
| `tests/` | Tests del modelo bit a bit (ver [`tests/README.md`](tests/README.md)) |
| `pyproject.toml` | Paquete `emulador-fixed`; depende de `emulador-golden` (`emulador.config`, `emulador.quantization`) |

## Instalación y tests

Se instala en el **mismo entorno** que el golden, en modo editable. Lo hace `models/floating_point/emulador-golden/env/setup_env.sh` (decisión 41); a mano:

```bash
. models/floating_point/emulador-golden/.venv/bin/activate     # desde la raíz del repositorio
pip install --no-deps -e models/fixed_point/emulador-real/emulador-fixed
cd models/fixed_point/emulador-real/emulador-fixed && pytest
```

Uso: `from emulador_fixed import cd_overlap_save_fixed, isi_fir_fixed`. Las utilidades de cuantización (`quantize`, `to_int`) siguen en el golden (`emulador.quantization`), porque también se usan para generar los vectores de entrada (decisión 33).

La carpeta vecina [`../quant_crosscheck/`](../quant_crosscheck/) compara `emulador.quantization` con `ac_fixed` de HALCON (C3.0).
