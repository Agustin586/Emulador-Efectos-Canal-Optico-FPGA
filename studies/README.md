# studies/

**Estudios de arquitectura**: análisis que respaldan decisiones de diseño del hardware (paralelismo, tamaño de la FFT, radix, recursos, anchos), separados de los modelos. No son parte del golden en flotante ni del modelo en punto fijo: los usan, pero ningún modelo depende de ellos.

| Carpeta | Contenido |
|---|---|
| [`isi_cd/`](isi_cd/) | Estudios de los bloques de ISI genérica (01) y dispersión cromática (03) |

Dependencias, en un solo sentido: `models/floating_point/emulador-golden` (flotante) ← `models/fixed_point/emulador-real/emulador-fixed` (bit a bit) ← `studies/` (estudios).
