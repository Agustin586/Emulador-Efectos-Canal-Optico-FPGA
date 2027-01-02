# Guía de trabajo · Golden model de ISI genérica y dispersión cromática

Guía para completar, **dentro de este repositorio**, el golden model de los bloques ISI genérica (01) y dispersión cromática (03). Rama de trabajo: `wanda_dev`.

- Referencia técnica: [referencia_guia_ISI_CD.md](referencia_guia_ISI_CD.md) (en esta guía, "Ref. §X").
- Fundamento teórico: [Fundamentos_CD_ISI_golden_model.pdf](Fundamentos_CD_ISI_golden_model.pdf) (en esta guía, "PDF Ec. N").
- Decisiones: §1 de esta guía. Avance: checklist de §4 y `git log`.

Todas las rutas son relativas a `models/floating_point/emulador-golden/`, salvo las que empiezan con `studies/`, `archive/` o `models/`, que son desde la raíz del repositorio. La estructura está en §2.4.

---

## 1. Decisiones vigentes

Esta tabla es el **único registro de decisiones**:
- una decisión nueva se agrega como fila, en el mismo commit que la tarea que la necesitó;
- si una decisión cambia, se edita su fila y el motivo va en el mensaje del commit;
- una fila "sin confirmar" no se aplica al código hasta que Wanda la confirme.

| # | Tema | Decisión | Estado |
|---|---|---|---|
| 1 | Escenario de referencia | 32 GBd, 2 sps, f<sub>s</sub> = 64 GSa/s, **configurable** mediante `Scenario` (`emulador/config.py`) | aceptada |
| 2 | Signo de la CD | **Positivo**: H<sub>CD</sub>(f) = exp(+jπDλ²z f²/c), equivalente a exp(−jβ(ω)z) con β₂ = −Dλ²/(2πc). El grupo del CDC confirmó (2026-10-24) que compensa con H*, la convención conjugada | aceptada |
| 3 | Factor ½ de la guía original del proyecto | **Descartado**: emularía la mitad de la dispersión | aceptada |
| 4 | Término β₃ | Incluido, con S = 0 por defecto (con S = 0, β₃ = 0 exacto) | aceptada |
| 5 | Método de la CD | Muestreo en frecuencia + overlap-save; FFT de L = 2N; retardo N/2; N ≥ R. **N = N<sub>CD</sub>, parámetro de síntesis (decisión 30)**. Antes: N automático = max(128, menor potencia de 2 ≥ R), hasta N<sub>max</sub>; se eliminó en B5.2 | aceptada (N automático reemplazado por la 30) |
| 6 | ISI | FIR complejo causal, K ≤ 32, energía normalizada. Coeficientes diseñados en frecuencia: Bessel y Butterworth desde el prototipo analógico, **nunca con la transformación bilineal**. Perfil principal: Bessel m = 4, B = 0,6 R<sub>s</sub>, K = 16. Regla: K = 32 si B ≤ 0,4 R<sub>s</sub> y m ≥ 4. Por defecto, el bloque queda en bypass. **Actualización (D3.0b, 2026-12-05): el núcleo implementa la propuesta** (notebooks 08 y 09; E8): **4 FIR reales** (h real), **K = 12** (`K_MAX`), perfiles gaussiano, Bessel y Butterworth con **m = 4**, **B de 0,3 a 0,5·R<sub>s</sub>** (0,4 por defecto; B ≥ 0,6·R<sub>s</sub> no se representa a 1,2 sps, E18) y diseño por el **criterio (e)** (`isi.design_e`: mínimos cuadrados en frecuencia pesados por \|H<sub>RRC</sub>\|², sistema de K × K, posición de la ventana como en los notebooks; coeficientes idénticos a `utils_09.design_e`). Peor NRMSE con K = 12 contra el perfil sin truncar: 7,13·10⁻³ (Bessel, B = 0,5·R<sub>s</sub>), cumple 1e-2. Bloque `ISI` con `mode="hardware"` (por defecto: esos límites; h complejo → `ValueError`, porque el FIR de hardware solo admite h real y los perfiles complejos se aplican en frecuencia, fusionados con la CD) o `mode="explore"` (exploración en flotante: taps, echo y measured con h complejo, K hasta 32, cualquier m y B). El muestreo en frecuencia con truncado queda como opción (`design="sampling"`); `K_rule`, como herramienta de análisis. Punto fijo (`isi_fir_fixed`, modo hardware): 2 productos reales por coeficiente y polarización y **acumulador con 2 bits enteros**; con Q1.15, h `<18, 1>` y RMS 0,20 y 0,25, sin saturaciones y SQNR ≥ 87,2 dB. **D3.0c (2026-12-05): el modo hardware exige 1,2 sps** en los perfiles diseñados desde B (gaussiano, Bessel, Butterworth), porque a 2 sps la banda de la señal, \|f\| ≤ (1 + β)·R<sub>s</sub>/2, cubre solo el 55 % hasta Nyquist y el criterio (e) deja la ganancia fuera de banda sin controlar (Butterworth B = 0,3·R<sub>s</sub>: energía de h 939); a 1,2 sps (decisión 38, E18) cubre el 92 % y la ganancia entre (1 + β)·R<sub>s</sub>/2 y Nyquist queda ≤ −2,25 dB. Los taps reales cargados a mano y el bypass no tienen restricción de sps. El bloque usa por defecto 60 GBd y 1,2 sps. En exploración, peso fuera de banda opcional `oob_eps` (W = \|H<sub>RRC</sub>\|² + ε fuera de banda; apagado por defecto). Antes: FIR complejo, K = 16 o 32 por `K_rule`, B = 0,6·R<sub>s</sub> por defecto, muestreo en frecuencia, acumulador de crecimiento completo | aceptada; **propuesta de hardware en el núcleo** (D3.0b) |
| 7 | Hardware | **Placa confirmada (2026-11-06): ZCU208** (RFSoC Gen3, XCZU48DR), **ADC y DAC de 14 bits**. El host calcula H̄ con la f<sub>s</sub> **emulada** (64, 72 o 120 GSa/s), no con la de los conversores. P y f<sub>clk</sub> siguen **parametrizados** en `HardwareParams` (valores provisorios, `provisional=True`); N<sub>CD</sub> ∈ {512, 2048} es de síntesis (decisión 30); la arquitectura de la FFT de la CD está en la decisión 31. Antes (2026-10-27): modelo de RFSoC sin confirmar. Reemplaza la suposición de Artix-7 del PDF. **Actualización (decisión 38, 2026-12-05):** P = 12 muestras complejas por ciclo y por polarización y f<sub>clk</sub> = 184,32 MHz, decididos por el equipo; `HardwareParams` ya no es provisorio (`provisional=False`) | aceptada (placa confirmada); P y f<sub>clk</sub>: **decididos en la 38** |
| 8 | Retardo | En ISI y CD, `process()` devuelve la salida **alineada** (descuenta el retardo entero; el fraccionario no se corrige). El bloque expone `delay_samples`, `coefficients()` y `process_hw()` (salida cruda, como el hardware, que es la que se exporta) | aceptada |
| 9 | Extensión de `Block` | Agregar esas tres piezas a `common.Block` con valores neutros. Hasta que haya acuerdo, se definen solo en ISI y CD | confirmada; falta acuerdo del equipo |
| 10 | Estímulos | Módulo nuevo `emulador/stimuli/`, sin tocar `common.py` | confirmada; falta acuerdo del equipo |
| 11 | Notebooks | `notebooks/` + extra `notebooks` en `pyproject.toml` (`jupyterlab`, `ipykernel`, `jupytext`, `nbstripout`, `nbconvert`). Cada máquina corre `nbstripout --install` una vez (config local de git) | aplicada en `wanda_dev`; falta PR al equipo |
| 12 | Entorno | venv por máquina en `.venv/` (ignorado); Docker más adelante. **Desde D3.2e**, con versiones exactas y script de instalación (decisión 41) | aceptada |
| 13 | Estructura | Prevalecen las convenciones del repo sobre la referencia (§2) | aceptada |
| 14 | Punto fijo | **Modelo bit a bit en Python separado del golden** (D3.2a): paquete `emulador_fixed` en `models/fixed_point/emulador-real/emulador-fixed/` (`cd_fft.py`, `isi_fir.py`, `integer.py` y sus tests), instalado en el mismo entorno que el golden; los simuladores de HALCON van al lado (`quant_crosscheck/`, decisión 28). En el golden quedan solo las utilidades de cuantización (`emulador/quantization.py`: `quantize`, `to_int`), que sirven para generar los vectores de entrada y de referencia bit a bit (decisión 33). El golden no importa nada del modelo bit a bit. Antes (hasta D3.1x): el modelo bit a bit estaba en `emulador/fixed_point/` | **confirmada por Wanda (2026-12-06), aplicada en D3.2a**; falta comunicarla al equipo |
| 15 | RRC de los estímulos y del receptor | span = 64 símbolos por defecto (`shape`, `comm_signal`, `matched_filter`). Piso de EVM back-to-back medido en P3.3 con roll-off 0,1 y 2 sps: span 32 → 0,58 %, 48 → 0,27 %, **64 → 0,12 %**, 96 → 0,04 %. Criterio back-to-back: EVM < 0,5 % | aceptada; **en revisión por el documento común del 21/11/2026**: la señal común del equipo usa span = 32 en el transmisor (el filtro adaptado de `rx` sigue en 64). Sin cambios en el código hasta que se resuelva |
| 16 | Convención de la PRBS | LFSR de Fibonacci según ITU-T O.150 (x<sup>m</sup> + x<sup>k</sup> + 1): b[n] = b[n−m] ⊕ b[n−k]. Los primeros m bits de salida son la semilla, del MSB al LSB. Sin inversión por defecto; `invert=True` da la salida invertida que O.150 pide para PRBS-15/23/31. El generador del RTL tiene que usar la misma convención | aceptada |
| 17 | Orden de trabajo de ISI y CD | **Intercalado por paso**, para presentar avances de los dos efectos: A1 → B1 → A2 → B2 → A3 → A4 → B3 → A5 → B4, agrupados en 4 hitos (checklist de §4). Se respetan las dependencias de cada paso | aceptada |
| 18 | Referencia ideal de la CD (`cd_reference`) | Con `full=True` devuelve **las L muestras** del buffer de la FFT (x[n] ↔ y[pad + n], pad = R + 64 = `cd_reference_pad`), así la energía se conserva (rel. ~1e-16). Reversibilidad (D, S) → (−D, −S): **NRMSE < 1e-5**, no 1e-12: las colas del chirp discreto decaen como ~1/n, no entran en el relleno y dan la vuelta. El piso crece con z y baja con el largo de la señal (4096 símbolos QAM16: 1,0e-6 a 100 km, 2,8e-6 a 500 km, 7,3e-6 a 2000 km; con 2048 símbolos, 2,0e-5 a 2000 km). Sobre la misma grilla de L puntos, H* deshace H exacto (1e-12) | aceptada |
| 19 | Criterios de Bessel y Butterworth (A3) | A 2 sps, con B > 0,5·R<sub>s</sub>, el prototipo analógico no está limitado en banda en f<sub>s</sub>/2 y el −3 dB se corre (hasta 0,66 dB con m = 2; 0,4 dB con Bessel m = 6, B = 0,6·R<sub>s</sub>); a 4 sps, con K y d al doble, el desvío baja a 0,11 dB: es el muestreo, no el diseño. Criterios: **−3 dB ±0,3 dB y energía ≥ 98,5 %** a 2 sps para B ≤ 0,5·R<sub>s</sub> (m = 2…6) y para el perfil principal (B = 0,6·R<sub>s</sub>, m = 4), y a 4 sps para B = 0,3…0,8·R<sub>s</sub>. **Fidelidad** (< 0,5 dB y < 0,4 muestras) en la banda pasante \|f\| ≤ B, no en \|H<sub>P</sub>\| > −20 dB: cerca de Nyquist el FIR no puede seguir al prototipo y hay ceros profundos. Vale para m ≥ 3 y B ≤ 0,7·R<sub>s</sub> (Bessel m = 3, B = 0,8·R<sub>s</sub>: 0,82 dB). Perfil principal: 0,06 dB y 0,03 muestras | aceptada |
| 20 | Perfil `cd_short` (A4) | Taps de Savory normalizados, R ≤ 31 (K ≤ 32 y R impar: ~55 km de SSMF a 64 GSa/s). Con **R = 1** (z ≤ 3 km) devuelve **[1]**: el único tap de Savory sería una rotación de 45° (NRMSE ~0,7 contra la referencia; [1] da ≤ 0,15). Cursor = tap central (los taps tienen todos la misma magnitud). **Es ilustrativo**: el truncamiento abrupto del chirp deja 2 a 5 dB de ondulación en la banda. NRMSE contra `cd_reference` (QAM16, 4096 símbolos, 2 sps), medido: 0,38 (10 km), 0,23 (20), 0,19 (30), 0,17 (40), 0,14 (55); con R = 3 es peor que no aplicar nada. Criterio de test: < 0,40 a 10 km, < 0,25 a 20–30 km, < 0,20 a 40–55 km | **reemplazada por la 24** (perfil eliminado) |
| 21 | Overlap-save contra la referencia (B3) | El error del método depende de cuánta energía tiene la señal cerca de Nyquist: las colas del chirp que no entran en N muestras son las de frecuencia instantánea alta. **QAM16** (32 GBd, 2 sps, roll-off 0,1), con N = N<sub>CD</sub> = 2048 (decisión 30): NRMSE 1,1e-5 / 5,4e-5 / 1,1e-4 / 2,3e-4 a 100/500/1000/2000 km; con N = 512: 8,9e-5 / 5,1e-4 a 100/500 km. Criterio < 1e-2. Peor caso del método (test con N = 128 explícito, fuera de los N del hardware): 229 km, R = 127, 9,8e-3, criterio < 1,5e-2. **Ruido blanco** (toda la banda, peor caso), con N = 2048: 4,8e-4 / 2,4e-3 / 4,8e-3 / 9,7e-3, criterio < 2e-2; con N = 128 en 229 km llega a 5e-2. Antes (B3, con el N automático de la decisión 5): QAM16 1,6e-3 / 5e-4 / 3e-4 / 2e-4, ruido 0,7e-2 a 1,4e-2 | aceptada (propuesta, revisar) |
| 22 | SNR equivalente de la ISI (A5) | Instante óptimo: perfil diseñado con 16 sps (K y d ×8, mismo tiempo que a 2 sps) y la mejor de las 16 fases (`isi.isi_snr_eq`). Reproduce los 9 valores de la Tabla 4 del PDF con diferencia ≤ 0,1 dB; criterio **±0,2 dB** (el PDF redondea a 0,1). Grilla fija (2 sps, muestreo en el cursor entero): gaussiano igual al óptimo; Bessel m = 4 pierde 5 a 10 dB (10,1 / 10,2 / 18,3 dB con B = 0,4 / 0,5 / 0,6·R<sub>s</sub>); Butterworth m = 4 hasta 19 dB (7,7 / 15,3 / 6,6 dB) | aceptada (propuesta, revisar) |
| 23 | Residuo de β₃ (B4, Tabla 17) | Canal `cd_reference(D, S = 0,057, full=True)` → compensación `cd_reference(−D, S = 0, full=True)` → `rx.recover` (`cd.beta3_residual`). β₃ agrega un retardo global con parte fraccionaria (τ(ω) = β₃zω²/2 tiene media no nula). **`timing="grid"`** (fases enteras a 2 sps, como el PDF): a 1000 km, EVM 0,69 / 5,49 / 21,2 % a 32 / 64 / 100 GBd (PDF: 0,7 / 5,6 / 22 %), criterio ±5 %. **`timing="ideal"`** (además, el mejor retardo fraccionario continuo, como una recuperación de temporización perfecta): 0,29 / 2,2 / 8,3 %, criterio ±10 %; es la ISI residual de β₃ sola y crece monótonamente con la tasa. **La Tabla 17 mezcla un error de temporización del receptor** (0,69 → 0,29 %; 5,5 → 2,2 %; 21 → 8,3 %). A 200 GBd: EVM 69 % con las dos (SNR equivalente 3,2 dB), no > 100 %: `evm_opt` usa la ganancia óptima y no pasa de 100 %. Criterio: EVM > 50 %. Control sin β₃: 0,12 %, criterio < 0,2 % | aceptada (propuesta, revisar) |
| 24 | Taps de Savory y perfil `cd_short` | **Eliminados** del código, de los tests y de los notebooks (2026-10-12): el perfil era solo ilustrativo (decisión 20) y no se usa. La CD se emula únicamente con el bloque `ChromaticDispersion` (overlap-save). El bloque `ISI` pierde los campos `D_ps_nm_km`, `wavelength_nm` y `length_km`, que solo usaba ese perfil. La justificación del overlap-save frente a un FIR en el tiempo queda en el largo del chirp R (55 taps a 100 km, 1117 a 2000 km, contra K ≤ 32) | aceptada |
| 25 | Convención de formato de punto fijo | La de `ac_fixed<W, I, S>` de Algorithmic C, que usa HALCON: **W bits totales, I bits enteros incluido el signo**, W − I fraccionarios (paso q = 2^−(W−I)). Rango con signo: [−2^(I−1), 2^(I−1) − q]. Ejemplo de notación: el Q2.8 de Jiang es `ac_fixed<10, 2, true>` (como punto de partida se descartó, decisión 32). La misma notación en Python (`quantization.py`) y en C++ | aceptada |
| 26 | Redondeo y desborde | **Modificada 2026-11-06.** Por defecto **redondeo a par en empates (`AC_RND_CONV` de `ac_fixed`; en Python, `np.round(x/q)·q`) y `AC_SAT` (saturación)**, en Python y en HALCON. **Propuesta de dónde aplicarlo:** en todos los puntos de cuantización de la CD y de la ISI: modelo del ADC (entrada), H̄ y h[k], salida de cada etapa de la FFT y de la IFFT (escalado entre etapas) y salida al DAC. Motivo: el redondeo a par no tiene sesgo, y el half-up suma +q/2 en cada empate; en una FFT de log₂L etapas ese sesgo se acumula como un error de continua que no baja con más bits. Además, `np.round` ya redondea a par, así que Python y HALCON coinciden bit a bit sin código propio. Costo en hardware: unas pocas LUT por redondeo para detectar el empate (bits descartados = 100…0) y mirar el LSB. En la CD, la decisión 32 fija `AC_RND_CONV` en las mariposas y `AC_RND` en los productos. Se puede cambiar por señal en la exploración de bits (por ejemplo, truncar donde el sesgo no importa) si se justifica por recursos. Antes: `AC_RND` (half-up) | aceptada (redondeo a par); puntos de aplicación: propuesta, revisar |
| 27 | Criterios de error | **Modificada 2026-11-10 (B5.2); corregida 2026-11-22 (D2.4, D2.6 y D2.7).** Criterios **absolutos** sobre el **error total** (método + cuantización) contra `cd_reference`: **tolerancia del modelo NRMSE ≤ 1e-2 (Jiang et al., 2026), adoptada (D2.6)** (Tabla 10 del PDF y test B.6; el barrido de 1e-2 a 5e-2 está en el notebook 09, E11). **El objetivo de diseño NRMSE < 1e-3 queda descartado** (D2.6): 1e-3 aparece en las tablas solo como referencia. Con (128, 32) el peor caso a 10 km da 2,3e-3 (notebook 09, E12, T-E12a). **Error de punto fijo (ISI y CD): SQNR ≥ 60 dB por bloque contra la salida en flotante (documento común); equivale a NRMSE ≤ 1e-3. No confundir con la tolerancia del modelo (1e-2).** En la CD, la SQNR se mide sobre la salida del bloque (FFT + ×H̄ + IFFT) contra el mismo overlap-save en flotante. Antes (D2.7): ISI ≤ 1e-3 contra la salida en flotante; CD, error interno ≤ ½ del error de cuantizar la entrada a 14 bits (ADC). Motivo: con N = 2048 el error del método baja a 1e-5…2e-4 (decisión 21), y 1/10 de él quedaba por debajo de lo que permiten el ADC y el DAC de 14 bits. Antes: NRMSE contra la salida en flotante ≤ 1/10 del error del método en la CD | error de punto fijo (SQNR ≥ 60 dB, documento común): vigente; tolerancia 1e-2: **adoptada** (D2.6); objetivo 1e-3: **descartado** (D2.6), solo referencia |
| 28 | Herramienta del modelo en punto fijo | **HALCON** (simulador de DSP en C++ de Fundación Fulgor, sugerido al equipo). Los simuladores van en `models/fixed_point/emulador-real/`; HALCON es una **dependencia externa clonada aparte** (no submódulo), con la versión usada anotada. **Versión usada (2026-11-10):** copia `tutorials` de HALCON, con `lib/core` d3a04c3 (devel), `lib/tools` e5b7e02 (devel) y `lib/modules` a662c3d (rama `issue_1-5`). Se monta `tutorials/lib` de solo lectura en el contenedor; no se inicializan los submódulos de `template/`. Imagen `hawk_workspace`, construida con el dockerfile de `lib/tools/docker`; su Python, los compiladores y `pip freeze` están en `models/fixed_point/emulador-real/quant_crosscheck/container_environment.txt` (el dockerfile no fija las versiones de pip). Python corre en el host (el contenedor trae Python 3.8.10 y el paquete pide ≥ 3.10) e intercambia archivos con el simulador | propuesta, pendiente de acuerdo del equipo |
| 29 | Tasa del emulador y referencia de arquitectura | Respuesta del equipo (2026-10-27): la referencia principal es **Fiber-on-Chip** (Börjeson y Larsson-Edefors, 2023). **La tasa no está definida: todo queda parametrizado** (f<sub>s</sub>, P, f<sub>clk</sub>, N<sub>max</sub>; N<sub>max</sub> pasó a ser N<sub>CD</sub>, decisión 30); no se diseña para un escenario fijo. Las pruebas usan valores de interés (los escenarios ya usados: 64 GSa/s a 2 sps, 72 GSa/s a 1,2 sps, 120 GSa/s, de 100 a 2000 km). La arquitectura de la FFT tiene que admitir cualquier P y el modelo en punto fijo tiene que dar el mismo resultado bit a bit para cualquier P | confirmada; la 38 fija P y f<sub>clk</sub> de la implementación (12 por ciclo, 184,32 MHz); el código sigue parametrizado |
| 30 | Tamaño de bloque N de la CD (B5) | **Decisión del equipo (2026-11-06), aplicada en B5.2 (2026-11-10).** N = **N<sub>CD</sub> ∈ {512, 2048}** (L = 1024 o 4096) es un **parámetro de síntesis**: dos versiones del hardware, fijo en ejecución; en ejecución solo cambia H̄. **No se elige según R**: el host solo verifica R ≤ N<sub>CD</sub> (`cd_N(R, N_CD)`, `ValueError` si no). `HardwareParams.N_CD` = 2048 por defecto y `ValueError` con cualquier valor que no sea 512 o 2048. N<sub>max</sub> deja de existir como concepto aparte: es N<sub>CD</sub>. Reemplaza el N automático de la decisión 5 (y a la regla de B5.1, en la que el host elegía 512 o 2048 según R). Alcance con D = 17 ps/(nm·km) (último z con R ≤ N, de `cd_R`): N<sub>CD</sub> = 512 hasta 917,5 / 724,9 / 260,9 km y N<sub>CD</sub> = 2048 hasta 3670,1 / 2899,8 / 1043,9 km a 64 / 72 / 120 GSa/s. **Versión por defecto:** en el código, 2048 (`HardwareParams.N_CD`); la del hardware falta acordarla con el equipo (lo dice el PDF de arquitectura) | **superada por la 38** para el hardware: (L, V) = (128, 32). N<sub>CD</sub> ∈ {512, 2048} con V = L/2 se conserva en el código para los escenarios largos de los hitos 3 a 5 y la réplica de C3.2 (`cd_N`, `ChromaticDispersion(N=…)`) |
| 31 | Arquitectura de la FFT de la CD | **Decidida (2026-11-10).** FFT **radix-2² propia** (no la IP de Xilinx). Cadena **FFT DIF → ×H̄ en orden bit invertido → IFFT DIT**, sin reordenamiento: la salida de la DIF sale en orden bit invertido, se multiplica así por H̄ (que tiene que estar en ese orden) y la DIT la devuelve en orden natural. Especificación bit a bit: [Arquitectura de la FFT del bloque de CD — Recomendación y especificación](<../../../../../archive/isi_cd/docs/Arquitectura de la FFT del bloque de CD — Recomendación y especificación.md>) (archivada en D3.2a: describe N<sub>CD</sub> ∈ {512, 2048}; la especificación con la arquitectura vigente se escribe en D3.2d), sección "Aritmética bit a bit"; el modelo en punto fijo de C3.2 la replica. **Escalado:** un vector de desplazamientos por etapa para la FFT (s<sub>f</sub>) y otro para la IFFT (s<sub>i</sub>), que carga el host junto con N; como \|H̄\| = 1, la suma de los dos es log₂L (ganancia 1). Por defecto, "mitad + 1": s = 1 en cada BF2I y en la segunda etapa, ⌊log₂L/2⌋ + 1 bits en la FFT, y en la IFFT lo complementario (s<sub>i</sub> = 1 − s<sub>f</sub>). La opción de hardware (**A**: 16 carriles a 184,32 MHz, o **B**: 8 carriles a 368,64 MHz) sigue abierta, pero no cambia los bits (decisión 29), así que no frena C3.2 | aceptada; **opción A elegida en la 38** (16 carriles a 184,32 MHz) |
| 32 | Anchos de partida del punto fijo | **CD** (se descarta el Q2.8 de Jiang): entrada `ac_fixed<14, 1>` (ADC), datos internos `ac_fixed<20, 2>`, twiddles y H̄ `ac_fixed<18, 1>`, salida `ac_fixed<14, 2>` (DAC). Un solo ancho interno W<sub>d</sub>, con 1 bit de guarda. **W<sub>d</sub> = 20 confirmado en C3.2.3** (2026-11-10; réplica bit a bit `emulador_fixed/cd_fft.py` (`models/fixed_point/emulador-real/emulador-fixed/`), notebook `05_cuantizacion`): el peor error interno sobre 3 semillas y 22 escenarios (N<sub>CD</sub> = 512 y 2048) es 4,12·10⁻⁵, ≤ ½ del piso del ADC (5,25·10⁻⁵), sin saturaciones; con 21 y 22 bits baja a 2,2 y 1,3·10⁻⁵, pero el total casi no cambia (lo dominan los conversores); con 18 no alcanza (1,6·10⁻⁴). Error total contra `cd_reference`: 2,4 a 6,7·10⁻⁴. Redondeo `AC_RND_CONV` en las mariposas (a ± b exacto con W<sub>d</sub> + 1 bits, desplazamiento s y un redondeo; el desplazamiento es un cambio exacto de escala, reinterpretando los mismos bits con I − s enteros, seguido de un solo redondeo; el `>>` de `ac_fixed` trunca y no se usa, verificado en C3.0, `ac_fixed.h` ~851) y `AC_RND` en los productos (rotaciones no triviales y ×H̄: producto exacto y un solo redondeo por componente); `AC_SAT` en todo. Las **tablas** de twiddles y H̄ se redondean con `AC_RND` a su formato; el +1 no es representable y satura al máximo (las rotaciones triviales no pasan por la tabla). **ISI** (elegidos en C3.1, 2026-11-10; notebook `05_cuantizacion`, modelo `emulador_fixed/isi_fir.py` (`models/fixed_point/emulador-real/emulador-fixed/`)): entrada `ac_fixed<14, 1>` (ADC) a pico 0,95 (decisión 34), coeficientes `ac_fixed<18, 1>` (puerto de 18 bits del DSP48E2), productos exactos y **acumulador de precisión completa**: `<37, 7>` con K = 16 y `<38, 8>` con K = 32, I<sub>acc</sub> = 3 + ⌈log₂K⌉. Entra en los 48 bits del acumulador del DSP48E2, así que no se recorta. **Salida `ac_fixed<14, 2>`** (DAC, como la CD), con un solo redondeo `AC_RND_CONV` y `AC_SAT`. Resultado con Bessel m = 4: error total de 1,8 a 2,0·10⁻⁴, sin saturaciones. Con salida `<14, 1>` saturaban los sobrepicos (1,086 veces el pico de entrada) y el error subía a 1,5–1,8·10⁻³, que no cumple la decisión 27 | aceptada (CD e ISI); **en revisión por el documento común del 21/11/2026**: entrada y salida de cada bloque en 16 bits Q1.15 = `ac_fixed<16, 1>` (RMS ≈ 0,25 del fondo de escala por canal; **el 0,25 queda superado por la decisión 42: RMS 0,20**, D3.3). Sin cambios en el código hasta que se resuelva. **CD (D3.0):** los anchos de la 36 (W<sub>d</sub> = 17, W<sub>c</sub> = 12) son los por defecto de `cd_fft.py`; los de esta fila, con `CdFixedConfig.decision32()` |
| 34 | Escala de entrada de cada bloque | La entrada de cada bloque (ISI y CD) se normaliza para que el **pico por componente** (I y Q por separado) sea **0,95 del fondo de escala** de `ac_fixed<14, 1>`. Es la convención del PDF de arquitectura, que lo deja como pregunta abierta ("¿con qué escala de pico?"). Va a la lista de temas a confirmar con el equipo, junto con la interfaz entre bloques (§6). **Actualización (D3.4, decidida por Wanda 2026-12-06):** la 34 deja de ser una regla de escala y pasa a ser una **regla de margen**: con la señal común a RMS 0,20 por componente a la entrada (decisión 42, que fija el nivel de la interfaz), el **pico por componente a la salida de cada bloque tiene que quedar ≤ 0,95** en todo el rango de parámetros del bloque. Si un bloque no la cumple, se informa y se decide; no se reescala dentro del bloque. El pico 0,95 de los tests bit a bit de `emulador-fixed` se mantiene como **estímulo sintético a escala casi completa para estresar la aritmética**, no como nivel de la interfaz. **Verificación en flotante (D3.4)**, señal común (DP-16QAM, RRC 0,1, 60 GBd, 1,2 sps, X e Y, RMS 0,20; pico de entrada 0,5583), bloques del golden `ChromaticDispersion` (128, 32) e `ISI` en modo hardware (K = 12, m = 4):<br>· CD sola (0 a 200 ps/nm y 6 esquinas de 10 km de E12): pico máx. 0,8563 a 200 ps/nm, margen 0,90 dB;<br>· ISI sola (gaussiano, Bessel y Butterworth, B = 0,3; 0,4; 0,5·Rs): pico máx. 0,5766 con Butterworth B = 0,5, margen 4,34 dB;<br>· CD → ISI: pico máx. 0,9343 con 200 ps/nm y Butterworth B = 0,5, margen 0,14 dB;<br>· ISI → CD: pico máx. **0,9345** con Butterworth B = 0,5 y 200 ps/nm, margen **0,14 dB** (el peor de todos).<br>Todos los casos cumplen; la cascada a 200 ps/nm con Butterworth B = 0,5 queda al borde. Tabla por caso en §3, D3.4; test `studies/isi_cd/tests/test_d34_peak_margin.py` | propuesta, a confirmar con el equipo; **en revisión por el documento común del 21/11/2026**: RMS ≈ 0,25 del fondo de escala por canal en Q1.15 (`ac_fixed<16, 1>`). Sin cambios en el código hasta que se resuelva. Decisión 38: el RMS común 0,20 sigue como propuesta. **D3.4: reformulada como regla de margen; el conflicto con la 42 queda resuelto** |
| 33 | Origen de los vectores de prueba del RTL | **Dos modelos, cada uno con su papel.** (1) **Entradas y coeficientes, del golden en flotante:** estímulos (PRBS → 16-QAM → pulso) y H̄ o h[k] calculados como el host, cuantizados con `quantization.py` (`quantize`, `to_int`) a los formatos de la decisión 32; los mismos archivos alimentan al modelo de punto fijo y al RTL. (2) **Salida esperada bit a bit, del modelo de punto fijo** (HALCON, decisión 28) sobre esas mismas entradas: el RTL se verifica por **igualdad** contra ella. (3) **La salida en flotante valida al modelo de punto fijo, no al RTL**: criterios de la decisión 27 (error total contra `cd_reference` y error interno). Antes de exportar `.hex`, un test cruzado comprueba que `quantize` y `ac_fixed` de HALCON dan los mismos enteros para las mismas entradas (C3.0: `tests/test_quant_crosscheck.py`) | aceptada |
| 35 | Rango de la CD y de sus parámetros (fibra G.652.D; D2.2, decidido en D2.5) | **Decidido con el equipo de PROCOM (2026-11-22, D2.5).** Rango nominal de la CD: **0 a 200 ps/nm**, **z de 0 a 10 km**, fibra G.652.D: λ en banda O (1285 a 1330 nm) o banda C (1530 a 1565 nm); D de −3,5 a 3,5 ps/(nm·km) en banda O y de 0 a 18 en banda C; S de 0 a 0,092 ps/(nm²·km). Condición única que valida el ARM: **CD efectiva \|D\|·z·(λ/1550 nm)² ≤ 200 ps/nm**. **La extensión a 800 ps/nm queda descartada.** Límites de D, S y λ de las hojas de datos G.652.D de Prysmian y Corning (referencias [4] y [5] del notebook 09). Evidencia: E12 del notebook 09 (T-E12a, G-E12a: esquinas de 10 km con (128, 32)); E10 (T-E10, G-E10) cubre hasta 40 km con (256, 64). **`Scenario` acepta la unión de las bandas O y C** (`WAVELENGTH_BANDS`, D2.2); con λ en banda C el golden da los mismos resultados bit a bit. Antes (D2.2, propuesta): z de 0 a 40 km y CD efectiva ≤ 800 ps/nm | **decidida con el equipo** (D2.5) |
| 36 | Arquitectura de la CD en el hardware (escenario de 72 GS/s) | **Decidido con el equipo de PROCOM (2026-11-22, D2.5).** Overlap-save con **(L, V) = (128, 32)**, **rotadores constantes generales en DSP** (3 DSP por multiplicador complejo, coeficiente fijo en el puerto B), W8 en LUT, **W<sub>d</sub> = 17 y W<sub>c</sub> = 12**. **(256, 64) queda como alternativa documentada.** Evidencia: notebook 09, E3 (G-E3a, T-E3c), E9 variante D2.3 (pieza `rot_const_dsp`: cierra 375 MHz), E11 (T-E11c: recursos con P = 48 y 96; T-E11d: SQNR interna ≥ 67 dB con (17, 12)) y E12 (T-E12a, G-E12b). Con (128, 32) el error del método a 200 ps/nm es ~2,5·10⁻³: cumple la tolerancia 1e-2 (decisión 27); el peor caso a 10 km da 2,3e-3 (E12). La referencia 1e-3 (no es un objetivo, decisión 27) la cumple hasta 75 ps/nm de la grilla. Para este escenario reemplaza el V = L/2 de la decisión 5 y los anchos de la CD de la decisión 32; el código del núcleo (`cd_overlap_save`, `cd_fft.py`) sigue con V = L/2 y no se modifica en D2.5 (**aplicado al núcleo en D3.0**: (128, 32) y (17, 12) por defecto). **Recursos (estimación calibrada, D2.9):** CD con (128, 32), radix-2² y P = 48: **1776 DSP y 96 869 LUT**. Los rotadores de la R2 son constantes con multiplexor contra 1 (notebook 09, E13; T-E11c corregido). CD + ISI con P = 48: **2640 DSP (62 %) y unas 171 mil LUT (40 %)**, con el W8 medido a (17, 12) (D2.10). Antes (D2.10): 93 208 LUT para la CD y unas 167 mil para CD + ISI, con el W8 calibrado a (18, 16). Antes (D2.9): 1824 DSP y 92 114 LUT para la CD, y 2664 DSP para CD + ISI. El conteo tomaba las posiciones de la R2 sin rotación como W<sup>127</sup>. **Alternativa en reserva: FFT 2³·2⁴ (E13), −480 DSP y +20 mil LUT; no se implementa mientras el DSP no limite. Antes de proponerla hay que sintetizar el W8 con multiplexor y el rotador variable a (17, 12) y 375 MHz.** Actualización (D2.10): con el W8 medido, la reserva cuesta +24 mil LUT. El W8 con multiplexor a (17, 12) no cierra en una etapa (WNS −0,307 ns), así que lleva un registro intermedio (+95 FF por pieza, ya incluido en la estimación). Falta sintetizar el rotador variable. **Actualización (decisión 38, 2026-12-05): el paralelismo de P = 48 (64 carriles) de esta fila queda superado por la 38** (12 muestras por ciclo y por polarización, FFT de 16 carriles, 184,32 MHz). Las cifras con P = 48 (1776 DSP, 96 869 LUT; 2640 DSP para CD + ISI) y la reserva 2³·2⁴ quedan como historia; las vigentes son las de la configuración a de E16 (492 DSP, 28 251 LUT y 50 758 FF para la CD). (L, V), H̄, anchos y radix-2² no cambian. | **decidida con el equipo** (D2.5); paralelismo P = 48 **superado por la 38** |
| 37 | Fusión de CD e ISI al integrar | Implementar la CD y la ISI como **un solo bloque en frecuencia** al integrar (un único H̄ que incluya las dos respuestas). Evidencia de estudio en el notebook 09 (T-E14b; E14 y T-E9i con P = 48 y 96, superados por la 38 como paralelismo). **Decisión 38 (2026-12-05): sigue como propuesta, sin cambiar; espera D3.1.** **D3.1 (2026-12-06): evidencia en el notebook 11** (la ISI en frecuencia cumple los criterios de la decisión 43 igual que el FIR; detalle en §3, D3.1); sigue sin decidir. Desde D3.0b, los perfiles de ISI con h complejo (taps, echo, measured), que el FIR de hardware no admite, quedan para aplicarse en frecuencia con esta fusión (H̄ = H<sub>CD</sub> · H<sub>ISI</sub>, sin costo extra) | **propuesta, pendiente de feedback del equipo** (espera D3.1) |
| 38 | Interfaz común, CD con FFT de 16 carriles y reloj (D3.0) | **Decidido por el equipo de PROCOM (2026-12-05).** (1) **Interfaz común de todos los bloques: 12 muestras complejas por ciclo y por polarización** (12 por canal real XI, XQ, YI, YQ; 48 valores reales por ciclo en total). (2) **CD: overlap-save (L, V) = (128, 32)**, 25 % de solapamiento, **FFT de 16 carriles**, 96 muestras nuevas por bloque, 8 ciclos por bloque (configuración a de E16). Mismo H̄ (corrimiento e<sup>−j2πk(V/2)/L</sup>), mismos anchos (W<sub>d</sub> = 17, W<sub>c</sub> = 12) y misma estructura que la decisión 36: radix-2² DIF → ×H̄ en orden bit invertido → IFFT DIT, sin reordenamiento (decisión 31). (3) **Reloj: el punto fijo y la implementación se hacen a 184,32 MHz** (12 × 184,32 MHz = 2,21184 GS/s por polarización, ≈ 1/32,6 del tiempo real de 72 GS/s). **375 MHz queda documentado como factible:** toda la caracterización en Vivado (D2.2, D2.10, D2.13) cierra a 2,667 ns. Las cifras de LUT y FF del modelo, calibradas con síntesis a 375 MHz, quedan **conservadoras** a 184,32 MHz; no se recalculan. (4) **Radix: sigue vigente radix-2².** La radix-4 4·4·4·2 (D2.13: −72 DSP, −2148 LUT y −6026 FF con 16 carriles) queda como **propuesta**; a 184,32 MHz (5,425 ns) el riesgo de margen de su mariposa de 4 entradas (+0,265 ns a 375 MHz, fuera de contexto) prácticamente desaparece. (5) **Siguen como propuesta, sin cambiar:** RMS común 0,20 (decisión 34; **adoptado en D3.3, decisión 42**), fusión de CD e ISI (decisión 37, espera D3.1) y carga de parámetros. **Evidencia:** notebook 09, E16 (T-E16, T-E16a a T-E16h, G-E16: configuración a, CD con 2 polarizaciones 492 DSP, 28 251 LUT y 50 758 FF; CD + ISI separadas 708 DSP, 16,6 %; peor error 2,5·10⁻³ hasta 200 ps/nm; 16 y 64 carriles dan los mismos bits), E17 (T-E17, G-E17: comparación de radix) y D2.13 (T-E19a, T-E19: rotador variable con ROM y mariposa radix-4 medidos). **Reemplaza:** las 192 muestras por ciclo del documento común (21/11/2026) y la propuesta anterior de 48 (P = 48, 64 carriles: decisión 36, D2.9 a D2.11, E8); la opción A/B abierta de la decisión 31 (queda la A); los P y f<sub>clk</sub> provisorios de la decisión 7; N<sub>CD</sub> ∈ {512, 2048} como versión del hardware (decisión 30). **En el código (D3.0):** `HardwareParams` (P = 12, f<sub>clk</sub> = 184,32 MHz, `F_CLK_ALT` = 375 MHz, (L<sub>CD</sub>, V<sub>CD</sub>) = (128, 32), P<sub>FFT</sub> = 16, `CD_VERSIONS`), `cd_os_check`, `cd_hbar(N, …, V)`, `cd_overlap_save(x, H̄, V)`, `ChromaticDispersion` con (128, 32) por defecto y `cd_fft.py` con (L, V) y (17, 12) por defecto. La salida en flotante coincide con el modelo del notebook 09 (configuración a): H̄ idéntico y NRMSE ≤ 4,4·10⁻¹⁶; la réplica bit a bit da los mismos enteros que la de 16 carriles (`studies/isi_cd/tests/test_cd_decision38.py`) | **decidida con el equipo** (2026-12-05) |
| 39 | Uso del PDF de fundamentos | **Del PDF *Fundamentos* (`Fundamentos_CD_ISI_golden_model.pdf`) se toma solo el contenido teórico**: modelos, ecuaciones y convenciones (signo de la CD, β₂ y β₃, muestreo en frecuencia, overlap-save, SNR equivalente). Su escenario (32 GBd, 2 sps, Artix-7, distancias de cientos de km), sus tablas y sus parámetros pueden estar desactualizados: cuando un notebook o un test se compara con un valor del PDF, es una comparación, **no un criterio**. Los criterios vigentes son los de la decisión 27 y las decisiones 35 a 38 | **decidida por Wanda (2026-12-06, D3.2a)** |
| 40 | Estructura del repositorio (ISI y CD) | Cuatro lugares, con dependencias en un solo sentido (flotante ← punto fijo ← estudios): (1) **golden en flotante** `models/floating_point/emulador-golden/` (núcleo, sus tests y los notebooks 00 a 04); (2) **modelo bit a bit** `models/fixed_point/emulador-real/emulador-fixed/` (decisión 14); (3) **estudios de arquitectura** `studies/isi_cd/` (notebooks 08 y 09 con sus utilidades, resultados, caracterización en Vivado y los tests que cruzan el núcleo con los notebooks); (4) **decisiones anteriores** `archive/isi_cd/`, con `INDICE.md` (qué decisión superó cada elemento, fecha y commit donde funciona). Cada carpeta tiene un `README.md`. Detalle en §2.4 | **decidida por Wanda (2026-12-06), aplicada en D3.2a**; las carpetas nuevas de la raíz (`studies/`, `archive/`) hay que comunicarlas al equipo (README de la raíz, compartido) |
| 41 | Entorno reproducible de los notebooks (D3.2e) | **Versiones exactas con pip y un script por máquina**, sin herramientas nuevas: `env/requirements-lock.txt` (todas las versiones, Python 3.12), `env/setup_env.sh` (crea o repara `.venv`, instala el lock, `emulador-golden` y `emulador-fixed` editables, registra el kernel de Jupyter **`emulador-golden`** y activa nbstripout) y `env/check_env.py` (verifica). Todos los notebooks vigentes piden el kernel `emulador-golden` (antes `python3`, que fuera del `.venv` es el Python del sistema, donde Ubuntu 24.04 no deja instalar con pip). Cambiar una versión = actualizar el lock, commit, y `setup_env.sh` en la otra máquina. Docker sigue para más adelante (decisión 12) | **decidida por Wanda (2026-12-06), aplicada en D3.2e** |
| 42 | Nivel RMS común de la señal entre bloques (D3.3) | **RMS 0,20 por canal real (I y Q de cada polarización) en Q1.15 = `ac_fixed<16, 1>`, en lugar del 0,25 del documento común de punto fijo (21/11/2026)**, para la ISI y la CD. **Motivo:** con 0,25 la CD satura dentro del rango decidido: con la señal común a 200 ps/nm y (128, 32), (17, 12), hay 2 saturaciones en el DAC y la SQNR baja a 60,7 dB, apenas por encima de los 60 dB de la decisión 27 (E20.6 y E20.7 del notebook 10 hasta D3.2i; quedan en el commit `b871920`, `resultados/10_configuracion_decidida/` T-E20f y T-E20h_saturaciones_senal_comun). Con 0,20: 0 saturaciones y 67,2 dB (E16 del notebook 09; E20.7 hasta D3.2i). **Medido con la señal común** (DP-16QAM, 4 PRBS15, RRC 0,1, 60 GBd, 1,2 sps; X e Y, 98 304 muestras por canal; notebook 10 y D3.3):<br>· **RMS 0,20:** pico por componente a la entrada 0,558 (cresta 2,78 a 2,79); a la salida de la CD a 200 ps/nm (bloque del golden), pico 0,856 (cresta 4,28), sin saturación.<br>· **Pico 0,95 a la entrada (decisión 34):** RMS por componente 0,340 (> 0,20); a la salida de la CD a 200 ps/nm, pico 1,457: la réplica bit a bit (17, 12) satura **691 muestras en el DAC** y la SQNR cae a 38,2 / 38,7 dB (X / Y).<br>**Relación con la decisión 34:** no son compatibles con esta señal. Coincidirían solo con cresta 4,75 a la entrada; la señal común tiene 2,79, y la CD la sube hasta 4,28 a 200 ps/nm. En el emulador real el nivel a la entrada de cada bloque no se renormaliza por bloque: lo fija la interfaz común entre bloques (Q1.15, documento común), así que manda el RMS común de esta decisión. La 34 se usa hoy solo en los tests bit a bit de `emulador-fixed` (ruido sintético con pico 0,95), que no miden el nivel de la interfaz. **La decisión 34 no se cambió** (indicación de Wanda): queda en conflicto con esta y hay que resolverla. **Resuelto en D3.4** (decisión 34 actualizada): la 42 fija el nivel de la interfaz (RMS 0,20 a la entrada de cada bloque) y la 34 es la regla de margen (pico ≤ 0,95 a la salida de cada bloque con ese nivel); los números de arriba con pico 0,95 a la entrada quedan como historia. **Código:** `studies/isi_cd/notebooks/utils_08.py`, `RMS_TARGET = 0.20`. El golden y `emulador-fixed` no tienen un RMS por defecto; los archivos compartidos (`common.py`, `test_contract.py`, README, `pyproject.toml`) no mencionan 0,25 | **adoptada por Wanda (2026-12-06), aplicada en D3.3**; falta comunicarla al equipo (reemplaza el 0,25 del documento común) |
| 43 | Criterios de CD equivalente (E20, D3.2g) | Una (L, V) produce un efecto equivalente a la CD ideal si: (1) **NRMSE ≤ 1e-2** (decisión 27, Jiang); (2) **pendiente de τ(f) igual a la teórica** (−D·z·λ²/c), informando el error en %; (3) **ensanchamiento RMS promedio** de un pulso aislado sobre las L − V posiciones de la trama, informando el error en %; (4) **EVM sin compensar igual a la de la CD ideal ±0,1 puntos** (D3.2k, Wanda, 2026-12-08: el emulador no tiene compensador; hasta D3.2k era la EVM tras compensar con la CD inversa ideal contra back-to-back). Los criterios 2 y 3 no tienen umbral. **Se eliminan como criterio** el error de τ(f) en toda la banda (±1 %) y el ensanchamiento en la peor posición (±1 %), porque esos ±1 % no tienen justificación externa. La peor posición queda como observación: el overlap-save es periódicamente variante (período L − V), y en (128, 32) a 200 ps/nm un pulso aislado en la peor posición se ensancha +5,63 % de más, mientras que en una señal continua se promedia a +0,34 %. **Resultado:** (128, 32) es equivalente (NRMSE 2,49e-3; EVM +0,023 puntos; pendiente −0,031 %; ancho medio +0,34 %); solo (64, 16) no lo es (EVM +0,35 puntos). **Desde D3.2k** (EVM sin compensar): las 7 (L, V) son equivalentes; (128, 32) queda a +4,1e-4 puntos de la CD ideal y (64, 16) a +6,2e-3, con NRMSE 9,98e-3 (al borde de 1e-2) | **decidida por Wanda (2026-12-06), aplicada en D3.2g** |

---

## 2. Mapeo de la referencia al repositorio

La Ref. §4 propone una estructura genérica. Acá se adapta al repositorio, que tiene prioridad.

### 2.1 Convenciones del repo que prevalecen sobre la referencia

| Referencia | Repositorio (se adopta) | Motivo |
|---|---|---|
| Identificadores en castellano (`Bloque`, `retardo`, `Escenario`, `cd_referencia`) | **Identificadores en inglés** (`Block`, `delay_samples`, `Scenario`, `cd_reference`); docstrings y comentarios en castellano | Convención de `emulador/` |
| Clase `Bloque(fs)` en `base.py` con `__call__` | `common.Block` (dataclass): se implementa `process()`, y `__call__` maneja bypass y forma | Interfaz común del equipo |
| `bloque.retardo` | `delay_samples` (propiedad del bloque) | Nombre en inglés; ver decisión 8 de §1 |
| `bloque.coeficientes()` | `coefficients()` | Idem |
| Parámetros del bloque en SI | **Campos del bloque en unidades de hoja de datos con sufijo** (`D_ps_nm_km`, `wavelength_nm`, `length_km`, `S_ps_nm2_km`). Todo el cálculo interno (`emulador/cd/`, `emulador/isi/`) es en SI, y la conversión se hace en el bloque con `config.D_si`/`S_si` | Convención de los esqueletos; la regla "SI adentro" de la Ref. §3 se mantiene |
| Por defecto z = 100 km, perfil Bessel | **Por defecto, efecto nulo** (`length_km=0`, ISI en bypass). 100 km y Bessel m=4 son los casos de ensayo de tests y notebooks | `test_contract.py` exige efecto nulo por defecto |
| `ParametrosISI`, `ParametrosCD` | Campos de dataclass del bloque, más `from_scenario(...)` | Así se construyen los bloques del repo (`REGISTRY`, `run_block`) |
| Señal `(n,)` | `(n,)` o `(2, n)`; operar sobre el último eje | Contrato provisorio |
| Paquete `emulador`, extra `dev` con Jupyter | Paquete `emulador-golden` (sin cambios); Jupyter en un extra `notebooks` aparte | `pyproject.toml` es compartido |
| `vectores/` en la raíz del paquete | `outputs/vectores/` | `outputs/` ya está en `.gitignore`, así no se toca el ignore compartido |
| `docs/figuras/`, `docs/referencias/` | `docs/golden_model/figuras/`; el PDF y la referencia ya están en `docs/golden_model/` | Documentación propia en una sola carpeta |
| Nivel "punto fijo" dentro del golden | Solo utilidades de cuantización en el golden; el modelo bit a bit va en `models/fixed_point/emulador-real/emulador-fixed/` (paquete `emulador_fixed`) | Estructura del repo (decisión 14, **aplicada en D3.2a**; §2.4) |
| README = guía | Esta guía; el `README.md` del paquete es compartido | — |

### 2.2 Módulo por módulo

| Referencia | Archivo real | Estado | Integración |
|---|---|---|---|
| `emulador/config.py` | `emulador/config.py` | crear | `C`, `D_si`, `S_si`, `Scenario(Rs, sps, wavelength, rolloff)` con `fs`/`Ts`, y `HardwareParams(P, f_clk, L_CD, V_CD)` (separado del escenario; P = 12, f<sub>clk</sub> = 184,32 MHz y (128, 32) desde la decisión 38) |
| `emulador/base.py` | `emulador/common.py` (`Block`) | existe, **no se modifica** | Mientras no se acepte el cambio en `Block`, `delay_samples`/`coefficients()`/`process_hw()` se definen en cada bloque |
| `emulador/metricas.py` | `emulador/metrics.py` | crear | Reusa `common.evm_percent`; agrega `nrmse`, `group_delay`, `snr_eq_db`, `rms_width`, `peak_distortion`, `isi_power_ratio` |
| `emulador/estimulos/{prbs,mapper,pulso,pruebas}.py` | `emulador/stimuli/{prbs,mapper,pulse,test_signals}.py` | crear | `pulse.py` reusa `common.rrc_taps`. `gen_signal` queda para `test_contract`/`run_block` |
| `emulador/rx.py` | `emulador/rx.py` | crear | Generaliza `common.recover_symbols` con la búsqueda del instante óptimo y el descuento de retardo |
| `emulador/graficos.py`, `estilo.mplstyle` | `emulador/plots.py`, `emulador/style.mplstyle` | crear | Reusa la idea de `scripts/run_block.plot_before_after`; paleta `#14213D`, `#B35418`, `#2B5C9E` |
| `emulador/isi/perfiles.py` | `emulador/isi/profiles.py` | crear | Funciones puras de diseño (SI) |
| `emulador/isi/bloque.py` | `emulador/isi/fir.py` + `emulador/blocks/isi.py` | crear / completar esqueleto | `fir.py`: `isi_apply`, `isi_apply_stream`. El bloque `ISI` sigue en `REGISTRY["isi"]` |
| `emulador/cd/fisica.py` | `emulador/cd/physics.py` | crear | `betas`, `cd_transfer`, `cd_R`, `cd_os_check` (decisión 38), `cd_N` (decisión 30), `cd_summary` (`savory_taps` se eliminó, decisión 24) |
| `emulador/cd/referencia.py` | `emulador/cd/reference.py` | crear | `cd_reference(x, fs, D, lam, z, S, full=False)` |
| `emulador/cd/overlap_save.py` | `emulador/cd/overlap_save.py` | crear | `cd_hbar` (host), `cd_overlap_save` (FPGA); (L, V) con `V` (decisión 38) |
| `emulador/cd/bloque.py` | `emulador/blocks/chromatic_dispersion.py` | completar esqueleto | Sigue en `REGISTRY["chromatic_dispersion"]`; corregir el signo del docstring y `fs` por defecto a 64e9 |
| `emulador/cuantizacion.py` | `emulador/quantization.py` | crear | Solo utilidades `ac_fixed<W, I>` (`quantize`, `to_int`) y barridos exploratorios |
| `emulador/exportar.py` | `emulador/export.py` + `scripts/export_vectors.py` | crear | Escribe en `outputs/vectores/<isi\|cd>/<caso>/` |
| `tests/test_config.py`, `test_isi.py`, `test_cd.py` | `tests/test_config.py`, `tests/test_metrics.py`, `tests/test_stimuli.py`, `tests/test_isi.py`, `tests/test_chromatic_dispersion.py`, `tests/test_quantization.py`, `tests/test_export.py`, `tests/data/` (regresiones) | crear | `tests/test_contract.py` tiene que seguir pasando |
| `notebooks/0X_*.ipynb` | `notebooks/0X_*.ipynb` (nombres de la Ref. §7) | crear | Importan de `emulador/`; figuras en `docs/golden_model/figuras/` |
| `scripts/` | `scripts/` (existe `run_block.py`) | ampliar | `run_block isi --param profile=bessel` debe funcionar |

### 2.3 Interfaz de los dos bloques (propuesta de firma)

```python
@dataclass
class ISI(Block):
    taps: np.ndarray = field(default_factory=lambda: np.array([1.0 + 0j]))  # se usa si profile="taps"
    profile: str = "taps"      # taps | echo | gaussian | bessel | butter | measured
    Rs: float = 32e9
    sps: int = 2
    B_rel: float = 0.6         # B / Rs
    order: int = 4             # m
    K: int | None = None       # None -> regla de K
    echoes: tuple = ()         # ((d_i, a_i), ...)
    name = "isi"
    # __post_init__: calcula self.h; delay_samples = k0 = argmax|h|
    # process(x): FIR y recorte de k0 (salida alineada)   process_hw(x): FIR causal sin recortar

@dataclass
class ChromaticDispersion(Block):
    fs: float = 64e9
    D_ps_nm_km: float = 17.0
    wavelength_nm: float = 1550.0
    length_km: float = 0.0
    S_ps_nm2_km: float = 0.0
    N: int | None = None       # forma de la decisión 30: 512 o 2048 -> L = 2N, V = N
    L: int | None = None       # L y V: una de HardwareParams.CD_VERSIONS; None -> (128, 32) (decisión 38)
    V: int | None = None       # con R <= V; después de construir, N = L - V
    name = "chromatic_dispersion"
    # delay_samples = V/2; coefficients() = {"Hbar": Hbar, "N": N, "L": L, "V": V}
    # process(x): OLS alineado (descuenta V/2)   process_hw(x): OLS crudo
```

`from_scenario(esc, **kw)` completa `Rs`, `sps`, `fs` y `wavelength` a partir de un `Scenario`.

### 2.4 Estructura del repositorio (D3.2a)

Lo de ISI y CD está en cuatro lugares (decisión 40). Las dependencias van en un solo sentido: el golden no importa nada de los otros tres; el modelo bit a bit usa el golden; los estudios usan los dos.

```
models/floating_point/emulador-golden/          golden en flotante (paquete emulador)
├─ emulador/
│  ├─ config.py, metrics.py, rx.py, plots.py,   base común (escenario, HardwareParams,
│  │  style.mplstyle, quantization.py            métricas, receptor, gráficos, quantize/to_int)
│  ├─ stimuli/                                   PRBS, mapper, RRC, señales de prueba
│  ├─ isi/   cd/                                 cálculo en SI de la ISI y de la CD
│  └─ blocks/isi.py, chromatic_dispersion.py     bloques 01 y 03 (heredan de common.Block)
├─ tests/                                        tests del flotante (test_contract.py incluido)
├─ notebooks/  00 a 04 + README.md               notebooks del núcleo
└─ docs/golden_model/                            esta guía, referencia, PDF (solo teoría), figuras/

models/fixed_point/emulador-real/
├─ emulador-fixed/                               modelo bit a bit (paquete emulador_fixed)
│  ├─ emulador_fixed/ cd_fft.py, isi_fir.py, integer.py
│  ├─ tests/                                     tests del bit a bit
│  └─ pyproject.toml, README.md
└─ quant_crosscheck/                             quantize/to_int contra ac_fixed de HALCON (C3.0)

studies/isi_cd/                                  estudios de arquitectura
├─ notebooks/  08, 09 (con guía de lectura), utils_08.py, utils_09*.py
├─ resultados/ 08_escenario_60gbd/, 09_evidencias_cd_isi/ (CSV, figuras, informe.html)
├─ caracterizacion_lut/                          RTL, run.tcl, reportes y resultados.csv de Vivado
└─ tests/                                        cruces del núcleo contra los notebooks

archive/isi_cd/                                  decisiones anteriores (no se mantiene)
├─ INDICE.md                                     qué lo superó, fecha y commit donde funciona
├─ notebooks/  05_cuantizacion, 07_cd_parametros_cdc, entregas/07_avance_cd_punto_diseno
└─ docs/       especificación anterior de la FFT de la CD
```

| Carpeta | Para qué sirve | Qué no va ahí |
|---|---|---|
| `models/floating_point/emulador-golden/` | El modelo de referencia en flotante: lo que el canal **hace** (física de la CD, perfiles de ISI) y el algoritmo del hardware en flotante (overlap-save (128, 32), FIR de K = 12) | Aritmética de punto fijo bit a bit, estudios de recursos, RTL |
| `models/fixed_point/emulador-real/emulador-fixed/` | Lo que el hardware **calcula**, bit a bit: los enteros esperados en cada etapa, para HALCON y el RTL | Decisiones de arquitectura, notebooks de estudio |
| `studies/isi_cd/` | Por qué el hardware es como es: comparaciones de arquitectura, recursos, sobremuestreo, caracterización en Vivado | Código que usen los modelos |
| `archive/isi_cd/` | Lo que se probó y se descartó, con el commit donde se lo puede ver funcionando | Nada que haya que mantener |

**Tests (pytest completo):** tres carpetas, una corrida.

```bash
. models/floating_point/emulador-golden/.venv/bin/activate        # desde la raíz
pytest models/floating_point/emulador-golden/tests models/fixed_point/emulador-real/emulador-fixed/tests studies/isi_cd/tests
```

**Instalación** (una vez por máquina, y después de cada `git pull` que cambie el lock): `models/floating_point/emulador-golden/env/setup_env.sh` desde la raíz (decisión 41). Instala las versiones exactas de `env/requirements-lock.txt`, `emulador-golden` y `emulador-fixed` editables, el kernel de Jupyter `emulador-golden` y nbstripout; `env/check_env.py` verifica.

---

## 3. Pasos

### 3.0 Cómo se trabaja

Cada paso (P1, A2, …) se divide en **tareas atómicas**, listadas en la checklist de §4. Una tarea es la unidad de trabajo entre las dos computadoras:

> **Una tarea = un commit = un push.** Al terminar una tarea el repositorio queda con los tests en verde y la casilla marcada. Así la otra computadora puede seguir con solo hacer `git pull`.

Ciclo de cada tarea:

1. `git pull --rebase` y elegir la primera tarea sin marcar de §4 (respetando las dependencias del paso).
2. **Leer** la sección del paso en §3 y la parte de la referencia y del PDF que indica. Verificar que no contradiga §1; si hace falta una decisión nueva, preguntarle a Wanda y agregarla a §1.
3. **Escribir los tests** con los criterios numéricos del paso.
4. **Implementar** en `emulador/`. La lógica vive en funciones puras en SI (`emulador/isi/`, `emulador/cd/`); los bloques de `emulador/blocks/` solo convierten unidades y llaman a esas funciones.
5. **Correr `pytest` completo.** `test_contract.py` tiene que seguir pasando.
6. **Marcar la casilla** de la tarea en §4 y hacer commit: `[golden-isi-cd] <ID> <descripción>` (por ejemplo, `[golden-isi-cd] P2.1 nrmse y group_delay`).
7. **Push**, preguntando antes.

Si hay que cortar a mitad de una tarea, commit `[golden-isi-cd] <ID> WIP: <qué falta>` y push; la casilla queda sin marcar. Los tests pueden quedar rotos solo en un commit WIP.

Cada paso tiene los mismos apartados:

| Apartado | Qué dice |
|---|---|
| Objetivo | El resultado en una línea |
| Depende de | Pasos que tienen que estar listos antes |
| Para qué | Por qué existe el paso y qué problema evita |
| Archivos | Rutas reales que se crean (+) o modifican (~) |
| Qué hacer | Subpasos en orden, con firmas y ecuaciones |
| Tests | Cómo se arma cada test y su criterio |
| Notebook | Qué se muestra y qué gráficos se guardan |
| Errores a evitar | Trampas conocidas |
| Verificar | Comandos para comprobarlo |
| Listo cuando | Condición de cierre |

Esfuerzo: **S** (≤ medio día), **M** (1 a 2 días), **L** (≥ 3 días). Una vez terminada la base común, las partes A y B son independientes, salvo A4, que usa una función de B1. Se avanzan intercaladas, en el orden de §4 (decisión 17).

Comandos habituales, desde `models/floating_point/emulador-golden/` y con el venv activo (`. .venv/bin/activate`):

```bash
pytest                                   # todo
pytest tests/test_isi.py -k gaussian -v  # un subconjunto
python -m scripts.run_block isi --param profile=bessel
jupyter nbconvert --to notebook --execute --inplace notebooks/02_isi_generica.ipynb   # "Restart & Run All" por consola
```

---

### Base común

#### P0 · Entorno y línea de base — S

- **Objetivo:** `pytest` corriendo en ASUS y en LENOVO con el mismo resultado.
- **Depende de:** nada.
- **Para qué:** si las dos máquinas no dan el mismo resultado de partida, más adelante no se sabe si una diferencia viene del código o del entorno.
- **Archivos:** ninguno versionado. `.venv/` es local y está ignorado.
- **Qué hacer:**
  1. `cd models/floating_point/emulador-golden`.
  2. `python3 -m venv .venv && . .venv/bin/activate`.
  3. `pip install -U pip && pip install -e ".[dev,notebooks]"`. El modo editable hace que los notebooks y los tests vean los cambios sin reinstalar.
  3b. `nbstripout --install`: borra las salidas de los notebooks al commitear. Es configuración local de git, así que va una vez por máquina.
  4. `pytest` y `python -m scripts.run_block phase_offset --param delta_theta_rad=0.3`.
  5. Anotar en la tabla de máquinas de `CLAUDE.md` (raíz del repo) las versiones de Python, numpy y scipy (`pip list | grep -Ei "numpy|scipy|matplotlib|pytest"`).
- **Tests:** los de `tests/test_contract.py`. Resultado esperado: los de `phase_offset` pasan y el resto de los bloques queda en `skipped`.
- **Notebook:** —
- **Errores a evitar:** instalar con el `pip` del sistema (hay que activar el venv antes); commitear `.venv/`; distintas versiones mayores de numpy o scipy en cada máquina.
- **Verificar:** `pytest -q` da la misma cuenta de passed/skipped en las dos máquinas.
- **Listo cuando:** las dos filas de la tabla de máquinas tienen las versiones y el resultado de `pytest`.

#### P1 · Escenario, unidades y parámetros de hardware — S

- **Objetivo:** una sola fuente para f<sub>s</sub>, T<sub>s</sub>, λ y roll-off, y las conversiones de unidades.
- **Depende de:** P0.
- **Para qué:** todo lo que depende de la velocidad (B de los perfiles, R y N de la CD) se deriva del escenario. Cambiar de 32 a 100 GBd no debe requerir tocar otro módulo (Ref. §2).
- **Archivos:** + `emulador/config.py`, + `tests/test_config.py`.
- **Qué hacer:**
  1. **Constante:** `C = 299_792_458.0` (m/s, exacta).
  2. **Conversiones:**
     - `D_si(D_ps_nm_km)`: 1 ps/(nm·km) = 10⁻¹² / (10⁻⁹ · 10³) = 10⁻⁶ s/m², así que 17 → 1,7·10⁻⁵;
     - `S_si(S_ps_nm2_km)`: 1 ps/(nm²·km) = 10⁻¹² / (10⁻¹⁸ · 10³) = 10³ s/m³, así que 0,057 → 57.
  3. **`@dataclass(frozen=True) class Scenario`** con `Rs=32e9`, `sps=2`, `wavelength=1550e-9` y `rolloff=0.1`, y las propiedades `fs = Rs·sps` y `Ts = 1/fs`.
     - Validar en `__post_init__`: R<sub>s</sub> ∈ [1, 480] GBd; sps racional en [1, 16] con denominador ≤ 16: enteros 1 a 16 como `int`, no enteros como `Fraction` (B5.3, ampliado en B5.4); λ ∈ [1530, 1565] nm; roll-off ∈ [0,05, 0,5].
     - Agregar `to_dict()` para guardarlo en los `meta.json`.
  4. **`@dataclass(frozen=True) class HardwareParams`** con `P=1`, `f_clk=None` y `N_max=2048` (desde B5.2, `N_CD=2048`, decisión 30), y `provisional: bool = True`. Queda separado del escenario porque describe la implementación, no el canal (Ref. B.8).
  5. Docstring de módulo con la tabla de convenciones de la Ref. §3: SI, `fftfreq`, signo positivo y retardos.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Conversión de D | `D_si(17.0)` contra `1.7e-5` | rel. 10⁻¹² |
  | Conversión de S | `S_si(0.057)` contra `57.0` | rel. 10⁻¹² |
  | Escenario por defecto | `fs == 64e9`, `Ts == 1/64e9` | exacto |
  | Validación | `Scenario(Rs=500e9)`, `sps=3`, `wavelength=1600e-9` | `ValueError` |
  | Inmutable | asignar `esc.Rs = 1` | `FrozenInstanceError` |
  | Hardware provisorio | `HardwareParams().provisional` | `True` |

- **Notebook:** `00_escenario_y_convenciones.ipynb` (primera parte): tabla del escenario, unidades y convención de signo explicada en palabras. Las magnitudes derivadas se agregan en B1.
- **Errores a evitar:** convertir unidades en más de un lugar; usar `3e8` en vez de `C` (cambia R en algunos casos límite de la Tabla 6).
- **Verificar:** `pytest tests/test_config.py -v`.
- **Listo cuando:** los tests pasan y ningún módulo nuevo escribe `64e9` a mano.

#### P2 · Métricas — S

- **Objetivo:** las métricas que comparan los tres niveles (referencia, flotante, punto fijo) y que caracterizan la ISI.
- **Depende de:** P1.
- **Para qué:** todos los tests y notebooks posteriores usan estas funciones. Si una métrica está mal, todos los criterios quedan mal, por eso se testean contra casos analíticos.
- **Archivos:** + `emulador/metrics.py`, + `tests/test_metrics.py`.
- **Qué hacer** (firmas):
  1. `nrmse(y, ref)` = √(Σ|y − ref|² / Σ|ref|²) (Ref. §1, PDF Ec. 32). Exige el mismo largo; alinear es responsabilidad del que llama.
  2. `group_delay(H, fs) -> (f, tau)`: H en orden `fftfreq`; `fftshift`, `unwrap` de la fase y τ = −dφ/dω con `np.gradient(fase, 2πf)` (Ref. C.2). Devuelve f ordenada.
  3. `evm_opt(rx, ref)`: EVM con ganancia **y fase** óptimas, g = Σ rx*·ref / Σ|rx|², EVM = ‖g·rx − ref‖/‖ref‖.
     - Es distinta de `common.evm_percent`, que **no** corrige fase. Documentar la diferencia; las dos se usan.
  4. `snr_eq_db(rx, ref) = −20·log10(evm_opt)`.
  5. `rms_width(a, t)`: σ = √(Σt²|a|²/Σ|a|² − (Σt|a|²/Σ|a|²)²).
  6. `peak_distortion(p)`: D<sub>p</sub> = Σ<sub>n≠n₀</sub>|p[n]| / |p[n₀]|, con n₀ = argmax|p| (PDF Ec. 13).
  7. `isi_power_ratio(p)`: Σ<sub>n≠n₀</sub>|p[n]|² / |p[n₀]|². Su inversa en dB es la "SNR equivalente" de la Tabla 4 del PDF.
  8. `symbol_rate_response(h, sps, rolloff, span, phase)`: respuesta total RRC ∗ h ∗ RRC muestreada cada sps muestras a partir de `phase`. Es la p[n] de las dos métricas anteriores.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | NRMSE nulo y conocido | `nrmse(x, x)`; `nrmse(1.01*x, x)` | 0 y 0,01 (10⁻¹²) |
  | Retardo de grupo de un retardo puro | H = e^(−j2πf·d·T<sub>s</sub>) con d = 5 | τ = 5·T<sub>s</sub> (rel. 10⁻⁹) |
  | EVM con fase óptima | `rx = 2·e^(j0,7)·ref` | EVM = 0 (10⁻¹²) |
  | Ancho rms | a = exp(−t²/2T₀²), \|a\|² = exp(−t²/T₀²) | σ = T₀/√2 (rel. 10⁻³) |
  | Distorsión de pico e ISI | p = [0, 1, 0] y p = [1, a] | 0; \|a\|² (10⁻¹²) |
  | Respuesta a símbolo sin ISI | `symbol_rate_response([1], …)` | ISI < −40 dB (piso del RRC truncado) |

- **Notebook:** — (se usan en todos).
- **Errores a evitar:** calcular el retardo de grupo sin `unwrap`; mezclar orden `fftfreq` y `fftshift`; usar `evm_percent` donde hace falta corregir fase (la CD rota la constelación).
- **Verificar:** `pytest tests/test_metrics.py -v`.
- **Listo cuando:** los tests pasan y cada función tiene docstring con su ecuación y unidades.

#### P3 · Estímulos — M

- **Objetivo:** señales reproducibles de prueba física (impulso, pulso gaussiano, tonos) y de comunicación (PRBS → mapper Gray → RRC).
- **Depende de:** P1. Usa la decisión 10 de §1 (estímulos en módulo nuevo).
- **Para qué:** cada test necesita un estímulo específico. El impulso valida h[n], el gaussiano el ensanchamiento de la CD, los tonos \|H\| y φ, y QAM/PAM el efecto sobre una señal real. La PRBS es la misma que generará el hardware, así los vectores exportados son reproducibles en RTL (Ref. C.1).
- **Archivos:** + `emulador/stimuli/{__init__,prbs,mapper,pulse,test_signals}.py`, + `tests/test_stimuli.py`.
- **Qué hacer:**
  1. **`prbs.py`:** `prbs(order, n_bits, seed=1) -> np.ndarray[uint8]` con LFSR de Fibonacci según ITU-T O.150.
     - Polinomios: PRBS-15 = x¹⁵ + x¹⁴ + 1; PRBS-31 = x³¹ + x²⁸ + 1.
     - La semilla no puede ser 0.
  2. **`mapper.py`:** `map_gray(bits, mod)`.
     - PAM4: 00→−3, 01→−1, 11→+1, 10→+3, normalizado por √5.
     - QAM16: 2 bits para I y 2 para Q, cada uno como PAM4 Gray, normalizado por √10.
     - Error si `len(bits)` no es múltiplo de los bits por símbolo.
  3. **`pulse.py`:** `shape(symbols, esc, span=64)` inserta ceros (× sps) y convoluciona con `common.rrc_taps(esc.rolloff, span, esc.sps)` en modo `"same"`, como `gen_signal`. Normaliza a potencia media 1.
  4. **`CommSignal`** (dataclass): `samples`, `symbols`, `bits`, `scenario`, `seed`, `mod`, más `meta()`. Y `comm_signal(esc, mod="qam16", n_symbols=4096, prbs_order=15, seed=1)`.
  5. **`test_signals.py`:**
     - `impulse(n, pos)`;
     - `gaussian_pulse(T0, fs, n)` con A = exp(−t²/2T₀²) centrado;
     - `tone(k, n)` = exp(j2πkn/N), sobre la grilla de la FFT para que caiga en un solo bin.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Período de la PRBS-15 | generar 2·(2¹⁵−1) bits | se repite con período 2¹⁵−1 (exacto) |
  | Balance | contar unos en un período | 2¹⁴ (exacto) |
  | Gray | etiquetas de símbolos vecinos | difieren en 1 bit (exacto) |
  | Potencia | constelación completa | media 1 (10⁻¹²) |
  | Back-to-back | `comm_signal` → filtro adaptado ideal con roll-off 0,1 (en P4, con `recover`) | EVM < 0,5 % (decisión 15) |
  | Tono | `fft(tone(k, n))` | un solo bin ≠ 0 (10⁻¹²) |
  | Reproducible | misma semilla dos veces | idéntico (exacto) |

- **Notebook:** `01_estimulos.ipynb`: bits → símbolos → espectro del RRC (ancho (1+roll-off)·R<sub>s</sub>), constelación limpia y ojo PAM4.
- **Errores a evitar:** usar `rng.integers` en lugar de la PRBS para los vectores de RTL; olvidar normalizar la potencia (la ISI supone potencia 1); span corto que sube el piso de EVM (con 32 símbolos y roll-off 0,1 ya da 0,58 %; decisión 15).
- **Verificar:** `pytest tests/test_stimuli.py -v`.
- **Listo cuando:** los tests pasan y `CommSignal.meta()` incluye escenario, semilla, orden de PRBS, modulación y largo.

#### P4 · Receptor mínimo y gráficos — M

- **Objetivo:** recuperar símbolos para medir y graficar. **No es parte del emulador.**
- **Depende de:** P2, P3.
- **Para qué:** Bessel y Butterworth introducen un retardo con parte fraccionaria, y la CD rota la constelación. Sin buscar el instante óptimo ni descontar el retardo, la EVM medida refleja el receptor y no el canal (PDF §3.5.5: más de 10 dB de diferencia).
- **Archivos:** + `emulador/rx.py`, + `emulador/plots.py`, + `emulador/style.mplstyle`, ~ `tests/test_stimuli.py`.
- **Qué hacer:**
  1. `matched_filter(x, esc, span=64)`: convolución con el mismo RRC.
  2. `recover(x, sig, search=True) -> RxResult(symbols, phase, delay, evm)`:
     - para cada fase de muestreo 0 … sps−1, submuestrear;
     - estimar el retardo entero en símbolos por correlación cruzada con `sig.symbols`;
     - quedarse con la combinación de menor `evm_opt`.
  3. Para análisis fino del instante óptimo, generar la señal con `Scenario(sps=16)`: los perfiles escalan con B/R<sub>s</sub>.
  4. `plots.py`:
     - `constellation(ax, s)`;
     - `eye(ax, x, sps, n_traces)`, con ventanas de 2 símbolos superpuestas;
     - `spectrum(ax, x, fs)` con `welch` de dos lados;
     - `save_fig(fig, name)` → `docs/golden_model/figuras/<name>.png` (y `.pdf` para presentaciones).
  5. `style.mplstyle` con la paleta `#14213D`, `#B35418`, `#2B5C9E`, grilla suave y tamaños de fuente para diapositivas.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Back-to-back | `comm_signal` → `recover` | EVM < 0,5 % |
  | Retardo entero | desplazar la señal 7 muestras | `delay` y `phase` recuperan el 7; EVM vuelve al piso |
  | Fase de portadora | multiplicar por e^(j0,5) | `evm_opt` en el piso |

- **Notebook:** `01_estimulos.ipynb`: ojo PAM4 y constelación QAM16 limpios con el estilo del proyecto.
- **Errores a evitar:** usar `common.recover_symbols` (asume retardo cero y fase 0); medir la EVM sobre los bordes (descartar ≥ span símbolos).
- **Verificar:** `pytest tests/test_stimuli.py -v`; abrir una figura guardada.
- **Listo cuando:** los tests pasan y hay figuras en `docs/golden_model/figuras/`.

---

### Parte A · ISI genérica

#### A1 · FIR y bloque `ISI` con taps arbitrarios — M

- **Objetivo:** `ISI.process` y `ISI.process_hw` para `(n,)` y `(2, n)`, con retardo declarado.
- **Depende de:** P1.
- **Para qué:** el FIR es la estructura del hardware. Todos los perfiles solo cambian los h[k] que se cargan (Ref. A.2), así que la estructura se valida primero con taps arbitrarios.
- **Archivos:** + `emulador/isi/{__init__,fir}.py`, ~ `emulador/blocks/isi.py`, + `tests/test_isi.py`.
- **Qué hacer:**
  1. **Modelo** (Ref. A.1, PDF Ec. 8): y[n] = Σ<sub>k=0</sub><sup>K−1</sup> h[k]·x[n−k], con taps a f<sub>s</sub>.
  2. **`fir.py`:**
     - `isi_apply(x, h)`: FIR causal del mismo largo que x, sobre el último eje, con `scipy.signal.lfilter(h, 1, x, axis=-1)`;
     - `isi_apply_stream(chunks, h)`: procesa una lista de bloques y conserva las últimas K−1 muestras de estado con `zi` (arranca en ceros y pasa `zf` al bloque siguiente) (PDF §3.6).
  3. **Bloque `ISI`** (campos en §2.3):
     - en `__post_init__`, con `profile="taps"`, `self.h = np.asarray(taps, complex)`, y validar 1 ≤ K ≤ 32;
     - `delay_samples = int(np.argmax(abs(h)))` (cursor k₀);
     - `process_hw(x) = isi_apply(x, h)`: causal, retrasado k₀, como el hardware;
     - `process(x)`: salida alineada. Rellenar x con k₀ ceros al final, filtrar y descartar las primeras k₀ muestras, así el largo se mantiene. El retardo **fraccionario** no se corrige (le toca al receptor);
     - `coefficients() = {"h": h}`.
  4. Actualizar el docstring del esqueleto: quitar el TODO de retardo y documentar la convención.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Bypass | `ISI()(x)` | igual a x (exacto) |
  | Impulso | `process_hw(δ[n])` | primeros K valores = h (exacto) |
  | Contra `numpy.convolve` | h complejo aleatorio con K = 7, 16 y 32 | `convolve(x, h)[:n]` (10⁻¹²) |
  | Por bloques | x partido en trozos de largos distintos | igual al procesamiento completo (10⁻¹²) |
  | Linealidad | ISI(a·x₁ + b·x₂) contra a·ISI(x₁) + b·ISI(x₂), con a y b complejos | 10⁻¹² |
  | Retardo | h = [0,1; 0,2; 1; 0,3] | `delay_samples == 2`; `process` = `process_hw` adelantado 2 (exacto) |
  | Dos polarizaciones | x de forma (2, n) | cada fila igual al caso (n,) (exacto) |
  | Límite de K | taps de largo 33 | `ValueError` |

- **Notebook:** — (el 02 arranca en A2).
- **Errores a evitar:** `np.convolve(..., "same")`, que centra el filtro y rompe la causalidad; recortar k₀ en `process_hw`; olvidar `axis=-1`.
- **Verificar:** `pytest tests/test_isi.py tests/test_contract.py -v`; `python -m scripts.run_block isi --param "taps=[1, 0.3j]"`.
- **Listo cuando:** los tests pasan y `run_block` guarda la figura.

#### A2 · Perfiles eco, gaussiano y medido — M

- **Objetivo:** el método de diseño en frecuencia y los perfiles de fase lineal.
- **Depende de:** A1, P2.
- **Para qué:** el gaussiano tiene fórmula cerrada y es simétrico, así que es el perfil de **validación** del método que después usan Bessel, Butterworth y la respuesta medida (Ref. A.2–A.3, PDF §3.5.3).
- **Archivos:** + `emulador/isi/profiles.py`, ~ `emulador/blocks/isi.py`, ~ `tests/test_isi.py`.
- **Qué hacer:**
  1. `normalize_energy(h)`: h/√Σ\|h\|² (PDF Ec. 9).
  2. `echo(echoes, K=None)`:
     - h[0] = 1 y h[dᵢ] = aᵢ;
     - K por defecto = max(dᵢ) + 1;
     - validar \|aᵢ\| < 1 y dᵢ ≤ 31;
     - normalizar.
  3. `gaussian(B, fs, K, L=8192)`:
     - H<sub>G</sub>(f) = exp(−(ln 2/2)·f²/B²) en `fftfreq(L, 1/fs)`;
     - h̃ = `fftshift(ifft(H)).real`;
     - truncar centrado: h[k] = h̃[L/2 − ⌊K/2⌋ + k] (PDF Ec. 10–11);
     - normalizar.
  4. `measured(H, fs, K, L=8192)` con el mismo método. H puede ser una función `H(f)` o una tabla `(f, H)`: se interpola magnitud en dB y fase desenrollada con `np.interp`, y vale 0 fuera del rango.
  5. `K_rule(B, Rs, m)`: 32 si B ≤ 0,4·R<sub>s</sub> y m ≥ 4; 16 si no.
  6. Auxiliar `energy_captured(profile, K)`: diseñar con K = L (sin truncar) y calcular la fracción de energía en los K coeficientes elegidos.
  7. En el bloque:
     - `profile="echo" | "gaussian" | "measured"`;
     - B = `B_rel`·R<sub>s</sub> y f<sub>s</sub> = R<sub>s</sub>·sps;
     - K = `K` o `K_rule(...)`.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Energía | todos los perfiles | Σ\|h\|² = 1 (10⁻¹²) |
  | −3 dB en B | 20·log10(\|H(B)\|/\|H(0)\|) con H(f) = Σ h[k]e^(−j2πfkT<sub>s</sub>), para B/R<sub>s</sub> = 0,3 … 0,8 | −3,0 ± 0,3 dB |
  | Simetría | h[k₀−i] y h[k₀+i] | iguales (10⁻¹²), k₀ = ⌊K/2⌋ |
  | Truncamiento | `energy_captured`, mismos casos | ≥ 98,5 % |
  | Escala con el escenario | mismo B/R<sub>s</sub> a 32 y 100 GBd | mismo h (10⁻¹²) |
  | Medido = gaussiano | `measured` con H<sub>G</sub> | igual a `gaussian` (10⁻¹²) |
  | Eco | `echo([(2, 0.5)])` | antes de normalizar, h = [1, 0, 0,5] |

- **Notebook:** `02_isi_generica.ipynb` (primera parte): modelo, normalización, magnitud y coeficientes del gaussiano. Incluye por qué no se muestrea h(t): figura del −3 dB corrido por aliasing (PDF, recuadro de §3.5.3).
- **Errores a evitar:** medir el −3 dB en valor absoluto (la normalización por energía cambia \|H(0)\|, siempre relativo a f = 0); muestrear la h(t) continua; olvidar `fftshift` antes de truncar el gaussiano.
- **Verificar:** `pytest tests/test_isi.py -k "gaussian or echo or measured" -v`.
- **Listo cuando:** los tests pasan y `ISI(profile="gaussian")` corre en `run_block`.

#### A3 · Perfiles Bessel y Butterworth — M

- **Objetivo:** perfiles causales desde el prototipo analógico, incluido el **perfil principal** (Bessel m = 4, B = 0,6 R<sub>s</sub>, K = 16).
- **Depende de:** A2.
- **Para qué:** representan componentes reales. El Bessel tiene fase casi lineal más un retardo; el Butterworth agrega ISI por fase y es el perfil de estrés. Diseñarlos en frecuencia evita la deformación de la transformación bilineal cerca de Nyquist (Ref. A.3, PDF §3.5.3, Tablas 2–3).
- **Archivos:** ~ `emulador/isi/profiles.py`, ~ `emulador/blocks/isi.py`, ~ `tests/test_isi.py`, + `tests/data/isi_bessel_m4_B06_K16.npy`.
- **Qué hacer:**
  1. `analog(kind, B, fs, m, K, d=None, L=4096)`:
     - `kind` es `"bessel"` o `"butter"`;
     - prototipo: `signal.bessel(m, 2πB, analog=True, norm="mag")` o `signal.butter(m, 2πB, analog=True)`.
  2. Evaluar H<sub>P</sub> en la grilla: `signal.freqs(b, a, worN=2π·fftfreq(L, 1/fs))`.
  3. Pre-retardo: multiplicar por e^(−j2πf·d·T<sub>s</sub>), con d = 3 si K = 16 y d = 6 si K = 32 (PDF Ec. 12). Conserva la oscilación previa al pulso que genera el recorte en Nyquist.
  4. `ifft`, parte real, primeros K valores y normalizar.
  5. En el bloque: `profile="bessel" | "butter"`, con `order` = m y K por `K_rule`.
  6. Generar y revisar a ojo (gráfico) los coeficientes del perfil principal; recién entonces guardarlos como `.npy` de regresión.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | −3 dB en B | m = 2 … 6; K por regla; a 2 sps B/R<sub>s</sub> = 0,3 … 0,5 y el perfil principal; a 4 sps (K y d al doble) B/R<sub>s</sub> = 0,3 … 0,8 (decisión 19) | −3,0 ± 0,3 dB |
  | Truncamiento | `energy_captured`, mismos casos | ≥ 98,5 % |
  | Fidelidad en magnitud | \|H<sub>FIR</sub>(f)/H<sub>FIR</sub>(0)\| contra \|H<sub>P</sub>(f)\| en \|f\| ≤ B, m ≥ 3, B ≤ 0,7·R<sub>s</sub> (decisión 19) | < 0,5 dB |
  | Fidelidad en retardo | τ<sub>FIR</sub>(f) − d contra τ<sub>P</sub>(f), en muestras, misma banda | < 0,4 muestras |
  | Regla de K | (0,4 R<sub>s</sub>, m=4) → 32; (0,6 R<sub>s</sub>, m=4) → 16; (0,3 R<sub>s</sub>, m=3) → 16 | exacto |
  | Regresión del perfil principal | contra el `.npy` | 10⁻¹² |
  | `norm="mag"` | Bessel m=4 | \|H<sub>P</sub>(B)\| = −3 dB (10⁻⁶) |

- **Notebook:** `02_isi_generica.ipynb`:
  - efecto del orden m en magnitud, retardo de grupo y respuesta al escalón (Tabla 2 y Fig. 1 del PDF);
  - comparación entre diseño en frecuencia y bilineal (sobrepico 0,8 % contra 15 %; 0,04 dB contra 0,53 dB), que documenta la decisión 6.
- **Errores a evitar:**
  - `signal.bessel(m, Wn)` sin `analog=True` (bilineal);
  - Bessel sin `norm="mag"` (B deja de ser el −3 dB);
  - comparar retardos sin descontar d;
  - guardar la regresión antes de que pasen los demás tests (congelaría un error).
- **Verificar:** `pytest tests/test_isi.py -k "bessel or butter or K_rule" -v`; `python -m scripts.run_block isi --param profile=bessel`.
- **Listo cuando:** los tests pasan y está la figura de diseño en frecuencia contra bilineal.

#### A4 · Perfil CD corta — S · eliminado (decisión 24)

> **Eliminado.** El perfil `cd_short` y `savory_taps` se sacaron del código, de los tests y de los notebooks (decisión 24). Esta sección queda como registro de lo que se hizo y por qué se descartó.


- **Objetivo:** cargar en el FIR los taps de Savory para pocos km, que vinculan ISI y CD.
- **Depende de:** A1 y B1 (`savory_taps` y `cd_R` viven en `emulador/cd/physics.py`).
- **Para qué:** permite comparar el FIR truncado con el método en frecuencia de la CD, y es el "FIR truncado" de la Fig. 9 del PDF.
- **Archivos:** ~ `emulador/isi/profiles.py`, ~ `emulador/blocks/isi.py`, ~ `tests/test_isi.py`.
- **Qué hacer:**
  1. En B1 ya existe `savory_taps(fs, D, lam, z)`: h[n] = √(jcT<sub>s</sub>²/(Dλ²z))·exp(−jπcT<sub>s</sub>²n²/(Dλ²z)), con n = −(R−1)/2 … (R−1)/2 (PDF Ec. 24–26). Es coherente con el signo positivo: es la inversa de exp(+jπDλ²z f²/c).
  2. `cd_short(fs, D, lam, z)`: llama a `savory_taps`, exige R ≤ 32 y normaliza. A 64 GSa/s, R ≤ 31 equivale a z ≲ 55 km con SSMF.
  3. En el bloque, `profile="cd_short"` con `D_ps_nm_km`, `wavelength_nm` y `length_km` como parámetros extra. Si el bloque crece mucho, pasarle un dict `profile_params`.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Largo | 10 km a 64 GSa/s | K = R = 5 (exacto) |
  | Magnitud constante | antes de normalizar | \|h[n]\| iguales (10⁻¹²) |
  | Fase cuadrática | ajuste de grado 2 a `unwrap(angle(h))` | residuo 10⁻¹⁰ |
  | Signo | fase de H<sub>FIR</sub> a baja frecuencia contra `cd_transfer` | mismo signo de curvatura |
  | Límite | z = 100 km a 64 GSa/s (R = 55) | `ValueError` |
  | Contra la referencia | NRMSE contra `cd_reference`, QAM16, 4096 símbolos | < 0,40 (10 km), < 0,25 (20–30 km), < 0,20 (40–55 km) (decisión 20) |

- **Notebook:** ninguno (eliminado, decisión 24).
- **Errores a evitar:** usar el signo de Savory tal cual sin verificarlo contra `cd_transfer` (Savory escribe el compensador).
- **Verificar:** `pytest tests/test_isi.py -k cd_short -v`.
- **Listo cuando:** los tests pasan y el criterio contra la referencia quedó agregado a §1.

#### A5 · Caracterización de la ISI — L

- **Objetivo:** reproducir la Tabla 4 del PDF y cerrar el notebook 02.
- **Depende de:** A3, P4.
- **Para qué:** confirma de punta a punta (estímulo → ISI → receptor → métrica) que los perfiles producen la ISI esperada. Además deja cuantificado el efecto del retardo fraccionario, que las tesis de temporización tienen que corregir.
- **Archivos:** + `notebooks/02_isi_generica.ipynb` (completo), ~ `tests/test_isi.py`, opcional + `scripts/sweep_isi.py`.
- **Qué hacer:**
  1. **SNR equivalente determinista:** p[n] = `symbol_rate_response(h, …)` con roll-off 0,1; SNR<sub>eq</sub> = −10·log10(`isi_power_ratio(p)`).
     - "Instante óptimo": diseñar el perfil con `Scenario(sps=16)` y el mismo B/R<sub>s</sub>, y elegir la fase de muestreo que maximiza SNR<sub>eq</sub>.
     - "Grilla fija": a 2 sps, con la fase 0 después de descontar el retardo entero.
  2. Barrido B/R<sub>s</sub> ∈ {0,4; 0,5; 0,6} × {gaussiano, Bessel m=4, Butterworth m=4}, con tabla contra el PDF.
  3. Constelación QAM16 y ojo PAM4 para cada B con Bessel m=4, usando `comm_signal` → `ISI` → `recover`.
  4. Reportar D<sub>p</sub>, la potencia de ISI relativa al cursor y \|H<sub>ISI</sub>(f)\| en banda (PDF §6.3, "magnitudes derivadas").
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Tabla 4 del PDF | SNR<sub>eq</sub> en el instante óptimo para los 9 casos | ±0,2 dB (decisión 22; medido ≤ 0,1 dB) |
  | Orden entre perfiles | B = 0,4 R<sub>s</sub> | Butterworth < Bessel ≈ gaussiano |

- **Notebook:** `02_isi_generica.ipynb` con la estructura de la Ref. §7 (objetivo, teoría, parámetros, simulación, validación, gráficos, conclusiones) y las figuras de la Ref. A.7.
- **Errores a evitar:** medir en la grilla fija y compararlo con la Tabla 4 (que es en el instante óptimo); usar roll-off 0,2 (el de `gen_signal`) en vez de 0,1.
- **Verificar:** `jupyter nbconvert --execute --inplace notebooks/02_isi_generica.ipynb` sin errores; `pytest`.
- **Listo cuando:** el notebook corre limpio, las figuras están guardadas y el cambio de estado del bloque 01 en el README está propuesto por PR.

---

### Parte B · Dispersión cromática

#### B1 · Física de la CD — M

- **Objetivo:** β₂, β₃, H<sub>CD</sub> con signo positivo, R y N, en SI y como funciones puras (los taps de Savory se eliminaron, decisión 24).
- **Depende de:** P1, P2.
- **Para qué:** es el corazón matemático del bloque. El test de signo y el de pendiente del retardo de grupo **fijan** las decisiones 2 y 3: si alguien cambia el signo o reintroduce el ½, fallan (Ref. B.1–B.2, §3).
- **Archivos:** + `emulador/cd/{__init__,physics}.py`, + `tests/test_chromatic_dispersion.py`.
- **Qué hacer:**
  1. `betas(D, lam, S=0.0)`, con k = λ²/(2πc) (PDF Ec. 16):
     - β₂ = −D·k;
     - β₃ = k²·(S + 2D/λ);
     - si S = 0, devolver β₃ = 0 exacto (decisión 4: con S = 0 el modelo es el de solo β₂).
  2. `cd_transfer(L, fs, D, lam, z, S=0.0)` = exp(−j(β₂ω²/2 + β₃ω³/6)z), con ω = 2π·`fftfreq(L, 1/fs)` (PDF Ec. 18). Con β₃ = 0 da exp(+jπDλ²z f²/c).
  3. `cd_R(fs, D, lam, z)` = 2·⌊\|D\|λ²z/(2cT<sub>s</sub>²)⌋ + 1 (PDF Ec. 26).
  4. `cd_N(R, N_CD=None)` = N<sub>CD</sub> (512 o 2048; None → `HardwareParams().N_CD`), con `ValueError` si R > N<sub>CD</sub> (decisión 30, desde B5.2). Hasta B5.2 era `cd_N(fs, D, lam, z)` = max(128, 2^⌈log₂R⌉), hasta N<sub>max</sub> (decisión 5).
  5. ~~`savory_taps(fs, D, lam, z)`~~ (eliminado, decisión 24).
  6. `cd_summary(esc, D, z, S)`: dict con β₂ [ps²/km], β₃ [ps³/km], pendiente del retardo de grupo [ps/GHz], R, `N_fits_hw` (R ≤ N<sub>CD</sub>) y L<sub>D</sub> para T₀ = 1/R<sub>s</sub> (PDF Tabla 15).
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | **Signo positivo** | fase de H contra +πDλ²z f²/c para \|f\| < 2 GHz, z = 10 km (fase < π) | 10⁻¹² |
  | Pasa-todo | \|H\| para z = 100 y 2000 km | 1 (10⁻¹²) |
  | Pendiente de τ(f) | `polyfit(f, tau, 1)` en \|f\| < f<sub>s</sub>/4 contra −Dλ²z/c | rel. < 0,1 % (detecta ½ y signo) |
  | Composición | H(z₁)·H(z₂) contra H(z₁+z₂) | 10⁻¹² |
  | Parábola con β₃ | S = 0,057; ajuste de grado 2 de τ(ω) contra β₂z y β₃z/2 | rel. < 1 % |
  | Compatibilidad | S = 0 contra modelo sin β₃ | idéntico (exacto) |
  | Valores de tabla | β₂ = −21,7 ps²/km; β₃ ≈ 0,13 ps³/km | rel. < 1 % |
  | R | 40 GSa/s: 10 km → 3, 500 km → 109; 64 GSa/s: 10/100/500/1000/2000 km → 5/55/279/559/1117 | exacto |
  | N (desde B5.2) | N<sub>CD</sub> = 512: R = 511 → 512, R = 513 falla; N<sub>CD</sub> = 2048: R = 2047 → 2048, R = 2049 falla; N<sub>CD</sub> = 1024 falla; 64 GSa/s: 917 km entra en 512, 918 no; 3670 km entra en 2048, 3671 no | exacto / `ValueError` |

- **Notebook:** `03_cd_modelo_fisico.ipynb` (primera parte): magnitud (= 1), fase parabólica y retardo de grupo lineal para 10/50/100 km (Fig. 4 del PDF) y tabla de R. Completa `00_…` con las magnitudes derivadas.
- **Errores a evitar:**
  - D en ps/nm/km dentro de `physics.py` (todo en SI);
  - `np.sign` o el ½ de la guía original;
  - ajustar la pendiente en toda la banda (los bordes tienen errores numéricos del gradiente);
  - usar `3e8` (cambia algún R de tabla).
- **Verificar:** `pytest tests/test_chromatic_dispersion.py -k "sign or group_delay or cd_R or cd_N" -v`.
- **Listo cuando:** los tests pasan y `cd_summary` reproduce la Tabla 15 del PDF.

#### B2 · Referencia ideal con FFT completa — M

- **Objetivo:** la "verdad física" contra la que se mide el error del overlap-save.
- **Depende de:** B1.
- **Para qué:** separa el error del **método** (bloques finitos) del error de **cuantización** que aparece después (Ref. §1 y B.3, PDF §4.7.3).
- **Archivos:** + `emulador/cd/reference.py`, ~ `tests/test_chromatic_dispersion.py`.
- **Qué hacer:**
  1. `cd_reference(x, fs, D, lam, z, S=0.0, full=False)`:
     - pad = R + 64 ceros a cada lado;
     - L = 2^⌈log₂(len)⌉;
     - `ifft(fft(xp, L) · cd_transfer(L, …))`.
  2. Con `full=False`, recortar al largo de x y alinear (y[n] corresponde a x[n]); con `full=True`, devolver las L muestras del buffer, incluidas las colas (decisión 18).
  3. Operar sobre el último eje para aceptar `(2, n)`.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Identidad | z = 0 | NRMSE ~10⁻¹⁵ |
  | Energía | `full=True`, z = 500 km | Σ\|y\|² = Σ\|x\|² (rel. 10⁻¹²) |
  | Reversibilidad | (D, S) y luego (−D, −S) con `full=True`, 4096 símbolos | NRMSE < 10⁻⁵ (decisión 18) |
  | Pulso gaussiano | T₀ = 15,6 ps, f<sub>s</sub> ≥ 256 GSa/s, z = 25…100 km; `rms_width(z)/rms_width(0)` contra √(1 + (z/L<sub>D</sub>)²) | rel. < 1 % |

- **Notebook:** `03_cd_modelo_fisico.ipynb`:
  - ensanchamiento del gaussiano (Fig. 5 del PDF);
  - constelaciones QAM16 con CD de 1 y 5 km, y 500 km + H* (Fig. 6);
  - (el chirp h<sub>T</sub>[n] de la Fig. 7 se quitó junto con los taps de Savory, decisión 24).
- **Errores a evitar:** hacer `ifft(fft(x)·H)` sin relleno (las colas dan la vuelta); muestrear el gaussiano a 64 GSa/s con T₀ ≈ T<sub>s</sub> (aliasing: usar f<sub>s</sub> alta o T₀ ≥ 3·T<sub>s</sub>); medir la energía sobre la salida recortada.
- **Verificar:** `pytest tests/test_chromatic_dispersion.py -k "reference or gauss" -v`.
- **Listo cuando:** los tests pasan y las Figs. 5–7 están reproducidas.

#### B3 · Overlap-save y bloque `ChromaticDispersion` — L

- **Objetivo:** el algoritmo que ejecutará la FPGA, integrado al `REGISTRY`.
- **Depende de:** B2.
- **Para qué:** es el modelo por bloques en flotante. Su error contra la referencia es el error del método; su salida cruda (`process_hw`) es la que se exporta para el RTL (Ref. B.4, PDF §4.7.2, Fig. 8).
- **Archivos:** + `emulador/cd/overlap_save.py`, ~ `emulador/blocks/chromatic_dispersion.py`, ~ `tests/test_chromatic_dispersion.py`.
- **Qué hacer:**
  1. **`cd_hbar(N, fs, D, lam, z, S=0.0)`** (lo calcula el host):
     - L = 2N;
     - H[k] = `cd_transfer(L, …)`;
     - H̄[k] = H[k]·e^(−j2πk(N/2)/L), con k = `fftfreq(L)·L` (PDF Ec. 28).
  2. **`cd_overlap_save(x, Hbar)`** (lo hace la FPGA). Para cada bloque b:
     - ventana de L = [N anteriores | N nuevas], con el primer bloque precedido por ceros;
     - FFT, producto por H̄ e IFFT;
     - descartar las primeras N muestras y entregar las N últimas.
     - La salida queda retrasada N/2.
  3. **Bloque**, con campos según §2.3:
     - `__post_init__`: convertir con `D_si`/`S_si`, λ·10⁻⁹ y z·10³; N = `cd_N(R, N)` (512 o 2048, decisión 30; antes N automático y N par ≥ R); precalcular `self.Hbar`;
     - `delay_samples = N // 2`; `coefficients() = {"Hbar": Hbar, "N": N}`;
     - `process_hw(x)`: `cd_overlap_save` recortado a len(x), fila por fila si la forma es (2, n);
     - `process(x)`: agregar N/2 ceros al final, aplicar OLS y tomar [N/2 : N/2 + n];
     - `from_scenario(esc, **kw)`.
  4. Corregir el docstring del esqueleto: signo **positivo**, fórmula con β₃, `fs=64e9` por defecto y referencia a §1.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Contra la referencia | z = 100/500/1000/2000 km; N = `cd_N(R)` (2048); comparar y[N/2 : N/2+m] con r[:m], m = n − 2N | QAM16: NRMSE < 10⁻²; ruido complejo de 20 000 muestras: < 2·10⁻² (decisión 21) |
  | Retardo declarado | `delay_samples` | N/2 (exacto) |
  | Alineada contra cruda | `process` contra `process_hw` desplazado N/2 | exacto |
  | Identidad | `length_km=0` | ~10⁻¹⁵; `test_contract` pasa |
  | Pasa-todo de H̄ | \|H̄\| | 1 (10⁻¹²) |
  | Dos polarizaciones | (2, n) | cada fila igual al caso (n,) |
  | Compatibilidad β₃ | S = 0 | H̄ idéntico al del modelo sin β₃ |

- **Notebook:** `04_cd_overlap_save.ipynb` (primera parte): diagrama del algoritmo, el retardo N/2 visto en la salida y la elección automática de N.
- **Errores a evitar:**
  - quedarse con las primeras N muestras de la IFFT en vez de las últimas;
  - olvidar el factor de retardo en H̄ (el chirp no causal se "parte" en la ventana);
  - usar N < R;
  - comparar contra la referencia sin descontar N/2.
- **Verificar:** `pytest tests/test_chromatic_dispersion.py tests/test_contract.py -v`; `python -m scripts.run_block chromatic_dispersion --param length_km=100`.
- **Listo cuando:** los tests pasan y `run_block` muestra la constelación dispersada.

#### B4 · Alcance del método y residuo de β₃ — L

- **Objetivo:** reproducir las Figs. 9 y 10 del PDF y cerrar los notebooks 03 y 04.
- **Depende de:** B3, P4. A4 es opcional (curva del FIR truncado).
- **Para qué:**
  - la Fig. 9 justifica la regla N ≥ R y el alcance de cada N<sub>CD</sub> del hardware (decisión 30);
  - la Fig. 10 justifica la decisión 4 (incluir β₃): muestra la ISI residual que queda cuando el compensador solo invierte β₂ (PDF §6.2).
- **Archivos:** ~ `notebooks/03_cd_modelo_fisico.ipynb`, + `notebooks/04_cd_overlap_save.ipynb`, ~ `tests/test_chromatic_dispersion.py`, opcional + `scripts/sweep_cd.py`.
- **Qué hacer:**
  1. **Barrido de alcance:** NRMSE de OLS contra la referencia con QAM16 a 32 GBd y 2 sps, z = 0 … 2000 km, N ∈ {128, …, 2048} (la curva del FIR de Savory se quitó, decisión 24). Esperado: N=128 hasta ≈ 200 km, 256 hasta 300–400, 512 hasta 800–900, 1024 hasta ≈ 1500.
  2. **Residuo de β₃:**
     - canal `cd_reference(D, S=0,057)` seguido de compensación `cd_reference(−D, S=0)`;
     - `recover` y `evm_opt`;
     - R<sub>s</sub> ∈ {32, 64, 100, 200} GBd a 1000 km (y 500/2000 km para la curva);
     - usar la referencia y no OLS, porque a 400 GSa/s R ≈ 22 000.
  3. **Sección de hardware (Ref. B.8):** tasa R<sub>CD</sub> = P·f<sub>clk</sub>/2 y tabla de N necesario contra z y R<sub>s</sub>, con los parámetros provisorios marcados como tales.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Residuo de β₃ | 1000 km, 32/64/100 GBd, grilla de 2 sps; y con temporización ideal | EVM ≈ 0,7 % / 5,6 % / 22 % (±5 % relativo); ideal 0,29 / 2,2 / 8,3 % (±10 %) (decisión 23) |
  | Residuo a 200 GBd | 1000 km | EVM > 50 % (decisión 23; medido 69 %) |
  | Control sin β₃ | S = 0 en canal y compensación | EVM < 0,2 % (piso del RRC, medido 0,12 %) |

- **Notebook:** `04_cd_overlap_save.ipynb` con la Fig. 9 (NRMSE contra z) y la Fig. 10 (constelaciones y SNR equivalente contra R<sub>s</sub>).
- **Errores a evitar:** barridos largos dentro de los tests (el test cubre solo los puntos de tabla; las curvas van al notebook o script); comparar EVM sin corregir la fase.
- **Verificar:** el notebook corre limpio con `nbconvert --execute`; `pytest`.
- **Listo cuando:** figuras guardadas, conclusiones escritas y cambio de estado del bloque 03 en el README propuesto por PR.

#### B5 · Tamaño de bloque N de la CD — S

Último paso en punto flotante: después de B5 la CD sigue en punto fijo (C2 a C4).

- **Objetivo:** registrar y aplicar la decisión del equipo sobre N: N = N<sub>CD</sub> ∈ {512, 2048}, parámetro de síntesis (decisión 30).
- **Depende de:** B3, B4 y la decisión 7 (ZCU208).
- **Para qué:** N fija el tamaño de la FFT (L = 2N), los recursos y la latencia; C3 (exploración de bits de la CD) necesita saber sobre qué L trabajar.
- **Archivos:** ~ §1 (decisiones 5, 7 y 30); en B5.2, ~ `emulador/cd/physics.py` (`cd_N`), ~ `emulador/config.py` (`HardwareParams`), ~ `tests/test_chromatic_dispersion.py`, ~ `tests/test_config.py`.
- **Qué hacer:**
  1. **B5.1:** registrar la decisión 30 en §1 y ajustar las decisiones 5 y 7.
  2. **B5.2 (hecho):** `HardwareParams.N_CD` = 2048, solo {512, 2048}, sin `N_max`; `cd_N(R, N_CD)` devuelve N<sub>CD</sub> si R ≤ N<sub>CD</sub> y `ValueError` si no (N no se elige según R); el bloque `ChromaticDispersion` solo acepta N ∈ {512, 2048}; `cd_summary` pierde la clave `"N"`. Notebooks 00, 03, 04, 07 y `entregas/07` corridos con N<sub>CD</sub> = 2048. Decisión 27 reemplazada por criterios absolutos.
  3. **B5.3 (opcional, antes de C4):** que `Scenario` y `comm_signal` admitan sps racional (UP/DOWN), para generar la señal de 1,2 sps del proyecto dentro de `stimuli/` (hoy el notebook 07 la arma a 6 sps y decimando por 5). Cambia funciones existentes: proponer antes. No frena C2 ni C3.
     **Hecho (2026-11-10):** `Scenario.sps` acepta enteros {1, 2, 4, 8, 16} o racionales up/down en (1, 16) con down ≤ 16 (1.2 → `Fraction(6, 5)`), con `sps_up` y `sps_down`; R<sub>s</sub> hasta 480 GBd; `shape`/`comm_signal` arman a `sps_up` y deciman por `sps_down`; `to_dict` agrega `sps_up`/`sps_down` solo con sps racional; `rx` rechaza sps racional. Sin tocar archivos compartidos. El notebook `05_cuantizacion` ya genera la señal con `comm_signal`.
  4. **B5.4 (hecho, 2026-11-21):** `Scenario.sps` acepta cualquier racional en [1, 16] con denominador ≤ 16 (`limit_denominator(16)`; el 3 pasa a ser válido; sps < 1 sigue rechazado); alias `sps_num`/`sps_den` de `sps_up`/`sps_down`; `fs = float(Fraction(Rs)·sps)` (72 GSa/s exacto con 60 GBd a 6/5). `rx.matched_filter`/`recover` con sps = p/q interpolan con `resample_poly(x, q, 1)` a p sps y siguen igual (piso de EVM back-to-back a 6/5, span 64: 0,138 %; a 2 sps: 0,116 %). `plots.eye` y `metrics.symbol_rate_response` quedan solo para sps entero y fallan con un mensaje claro. Con sps 1, 2, 4, 8 y 16 los resultados son bit a bit los de antes (hash de señal, ISI, CD y receptor igual a HEAD 6ea542a).
- **Tests (B5.2):** `cd_N` en los bordes (R siempre impar): con N<sub>CD</sub> = 512, R = 511 pasa y 513 falla; con 2048, 2047 pasa y 2049 falla; N<sub>CD</sub> = 1024 falla. Tabla a 64 GSa/s (B1.3 reescrita) y `HardwareParams()` con los valores decididos.
- **Errores a evitar:** cambiar `cd_N` sin actualizar los tests de tabla de B1.3 ni los notebooks que dependen del N automático (03, 04 y 07).
- **Verificar:** `pytest`.
- **Listo cuando:** la decisión 30 está aplicada en el código y los tests pasan (B5.2); B5.3 es opcional.

---

### Cuantización y exportación de vectores

#### C1 · Cerrar parámetros de hardware — S

- **Objetivo:** confirmar el modelo de RFSoC, P, f<sub>clk</sub> y N<sub>CD</sub>.
- **Depende de:** información externa (dirección de tesis, equipo de RTL).
- **Para qué:** el modelo bit a bit de la CD tiene que replicar las etapas radix-2² y el escalado de la FFT elegida (Ref. B.8). La arquitectura quedó decidida (decisión 31); P y f<sub>clk</sub> (opción A o B) no cambian los bits.
- **Archivos:** ~ `emulador/config.py` (`HardwareParams`), ~ fila 7 de §1.
- **Qué hacer:**
  1. Relevar: dispositivo (DS889), DSP disponibles y f<sub>clk</sub> alcanzable.
  2. Fijar P según la tasa de emulación deseada: R<sub>CD</sub> = P·f<sub>clk</sub>/2.
  3. Fijar N según la distancia máxima emulada: decidido, N<sub>CD</sub> ∈ {512, 2048}, de síntesis (decisión 30).
  4. Actualizar la fila 7 de §1 y `HardwareParams` con `provisional=False`.
- **Tests:** `HardwareParams()` por defecto = valores decididos (exacto).
- **Notebook:** `04_cd_overlap_save.ipynb`, sección de hardware.
- **Errores a evitar:** decidir P solo por recursos sin fijar primero la tasa objetivo.
- **Verificar:** `pytest tests/test_config.py`.
- **Listo cuando:** la fila 7 de §1 queda "aceptada" y los valores provisorios quedaron reemplazados.

#### C2 · Utilidades de cuantización — S

- **Objetivo:** `quantize(x, W, I, rounding="half_even", saturate=True)` para complejos (decisión 26).
- **Depende de:** P2. Convención de formato: decisión 25 (`ac_fixed<W, I>`, I incluye el signo). Redondeo y desborde: decisión 26.
- **Para qué:** es la herramienta de la exploración de bits (Ref. C.3). Es independiente de dónde termine viviendo el modelo bit a bit.
- **Archivos:** + `emulador/quantization.py`, + `tests/test_quantization.py`.
- **Qué hacer:**
  1. Paso q = 2^−(W−I); rango [−2^(I−1), 2^(I−1) − q] (decisión 25).
  2. Redondeo `half_even` (por defecto) = `np.round(x/q)·q`, a par en empates (`AC_RND_CONV`); `"half_up"` = `floor(x/q + 0.5)·q` (`AC_RND`); `"trunc"` = `floor(x/q)·q`.
  3. Saturar al rango (`saturate=False`: desborde en complemento a dos, `AC_WRAP`); aplicar por separado a la parte real y a la imaginaria.
  4. `to_int(x, W, I)` para obtener los enteros en complemento a dos (se usan en C4 para los `.hex`).
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Representables | valores múltiplos de q dentro del rango | sin cambio (exacto) |
  | Error de redondeo | valores aleatorios dentro del rango | \|e\| ≤ q/2 |
  | Saturación | ±10 con `ac_fixed<14, 1>` | extremos del rango, −1 y 1 − 2⁻¹³ (exacto) |
  | I/Q independientes | x = a + jb | igual a cuantizar a y b por separado |
  | `half_even` | 0,5·q, 1,5·q y −0,5·q | 0, 2q y 0 (empates a par) |
  | `half_up` | 0,5·q y −0,5·q | q y 0 |

- **Notebook:** `05_cuantizacion.ipynb` (primera parte).
- **Errores a evitar:** usar `floor(x/q + 0.5)` como redondeo por defecto (es half-up, no el de la decisión 26); `np.round` ya redondea a par, que es lo que se quiere.
- **Verificar:** `pytest tests/test_quantization.py -v`.
- **Listo cuando:** los tests pasan (la convención `ac_fixed<W, I>` ya está en §1, decisión 25).

#### C3 · Exploración de bits (ISI y CD) — M

- **Objetivo:** curvas NRMSE contra bits, separando referencia → flotante → cuantizado.
- **Depende de:** C2, A3 y B3. La CD depende además de la decisión 30 (L = 1024 y 4096: los dos tamaños sobre los que se exploran bits) y de la 31 (arquitectura de la FFT). La ubicación del modelo bit a bit (decisión 14) afecta a C4, no a C3.
- **Para qué:** dimensiona los anchos de palabra del RTL con un criterio numérico (Ref. C.3).
- **Archivos:** + `archive/isi_cd/notebooks/05_cuantizacion.ipynb`. El modelo bit a bit va donde se decida: golden o `models/fixed_point/emulador-real/`.
- **Qué hacer:**
  1. **ISI:**
     - punto de partida (decisión 32): entrada `ac_fixed<14, 1>`, h[k] `ac_fixed<18, 1>`, salida de 14 bits;
     - productos a precisión completa y acumulador con log₂K bits de crecimiento;
     - redondear la salida;
     - barrer los anchos desde ahí y graficar NRMSE contra la salida flotante (≤ 1e-3, decisión 27).
  2. **CD, primera aproximación** (sin réplica de FFT): cuantizar la entrada y H̄[k] con los anchos de la decisión 32 y hacer la FFT en flotante.
  3. **CD, réplica bit a bit** (decisión 31): FFT DIF radix-2² → ×H̄ en orden bit invertido → IFFT DIT, con la aritmética de la sección "Aritmética bit a bit" del PDF de arquitectura, para L = 1024 y 4096. Criterios de la decisión 27: error total contra `cd_reference` ≤ 1e-2 (tolerancia adoptada, Jiang et al. 2026; 1e-3 solo como referencia) y error de punto fijo con SQNR ≥ 60 dB contra el flotante (documento común; en C3 se usó error interno ≤ ½ del de cuantizar la entrada a 14 bits).
  4. Agregar los formatos elegidos a §1.
- **Tests:** a definir junto con los formatos (por ejemplo, NRMSE < umbral para el formato elegido).
- **Notebook:** `05_cuantizacion.ipynb`: curvas NRMSE contra bits para h[k] y H̄[k], y crecimiento del acumulador.
- **Errores a evitar:** en la CD, medir solo contra el flotante: la decisión 27 pide el error total contra la referencia (tolerancia del modelo, 1e-2) y, aparte, el error de punto fijo contra el flotante (SQNR ≥ 60 dB). En la ISI, el error de punto fijo también se mide contra el flotante.
- **Verificar:** el notebook corre limpio.
- **Listo cuando:** los formatos `ac_fixed<W, I>` elegidos están agregados a §1.

#### C4 · Exportación de vectores — M

- **Objetivo:** casos reproducibles para la verificación del RTL.
- **Depende de:** A3, B3 y P3 (PRBS). Los `.hex` dependen además de C2 y C3, y la salida esperada bit a bit del modelo de punto fijo (decisiones 14, 28 y 33).
- **Para qué:** `verification/` compara el RTL contra estos archivos. Cada caso tiene que poder regenerarse bit a bit desde su `meta.json` (Ref. C.4).
- **Archivos:** + `emulador/export.py`, + `scripts/export_vectors.py`, + `tests/test_export.py`, + `notebooks/06_vectores_rtl.ipynb`.
- **Qué hacer:**
  1. `export_case(block, signal, out_dir)` escribe (decisión 33):
     - `entrada.npy` y, con formato, `entrada.hex` (cuantizada a `ac_fixed<14, 1>` con `to_int`);
     - `coeficientes.npy` (h o H̄) y, con formato, `coeficientes.hex` (`ac_fixed<18, 1>`, `AC_RND`);
     - `salida_flotante.npy`, la de **`process_hw`** porque el RTL tiene retardo: valida al modelo de punto fijo, no al RTL;
     - `meta.json`.
     La salida esperada bit a bit (`salida_esperada.hex`) la agrega el modelo de punto fijo, que lee estos mismos archivos.
  2. `meta.json` incluye:
     - `scenario.to_dict()`;
     - parámetros del bloque (`dataclasses.asdict`);
     - semilla y orden de PRBS;
     - `delay_samples`;
     - versión del paquete y `git rev-parse HEAD`;
     - fecha;
     - formato `ac_fixed<W, I>` de cada señal (null mientras no exista).
  3. `scripts/export_vectors.py --block isi --case bessel_m4_B06 …` con casos predefinidos (bypass, eco, Bessel principal, CD 100/500/1000 km).
  4. Destino: `outputs/vectores/<isi|cd>/<caso>/`, que no se versiona. Se regenera con el script.
  5. Cuando haya formatos `ac_fixed<W, I>`, sumar `.hex` para `$readmemh`: una línea por muestra, I y Q en complemento a dos. El formato de línea se acuerda con verificación.
- **Tests:**

  | Test | Cómo | Criterio |
  |---|---|---|
  | Ida y vuelta | exportar y cargar con `np.load` | idéntico (exacto) |
  | Metadatos | claves obligatorias de `meta.json` | todas presentes |
  | Reproducible | exportar dos veces con la misma semilla | archivos idénticos (bytes) |
  | Coherencia | `process_hw(entrada)` | = `salida_flotante` (exacto) |
  | `.hex` | releer los `.hex` y pasarlos a valor con q | = `quantize(entrada)` (exacto) |

- **Notebook:** `06_vectores_rtl.ipynb`: casos, formato de archivos y cómo los consume `verification/`.
- **Errores a evitar:** exportar la salida alineada (`process`) en vez de la del hardware; versionar los vectores en git; comparar el RTL contra la salida en flotante (se compara bit a bit contra el modelo de punto fijo, decisión 33).
- **Verificar:** `pytest tests/test_export.py -v`; `python -m scripts.export_vectors --block cd --case z100`.
- **Listo cuando:** existen los casos predefinidos y el formato de `meta.json` está acordado con quien haga `verification/`.

---

### Parte D · Escenario común del equipo (documento del 21/11/2026)

**D1 · Verificación con el golden del escenario 60 GBd, 1,2 sps** (notebook `08_escenario_60gbd_1p2sps`, utilidades en `studies/isi_cd/notebooks/utils_08.py`, resultados en `studies/isi_cd/resultados/08_escenario_60gbd/`)
- **Objetivo:** mostrar datos para comparar arquitecturas, **sin decidir**: rango en Q1.15 de la señal común y de las salidas de la CD y la ISI; CD a 0,1–10 km con FIR complejo, forma de primer orden y precisión reducida; ISI a 1,2 sps con cuatro criterios de K; DSP por fórmula.
- **Señal común:** 4 PRBS15 (XI, XQ, YI, YQ), estados separados ¼ de período, 2 bits por símbolo MSB primero, Gray /3, RRC roll-off 0,1 span 32 a 6 sps diezmado por 5, 81 920 símbolos, factor común para RMS medio 0,25 (**desde D3.3, 0,20: decisión 42**).
- **No modifica** el núcleo del golden (B5.4 fue el único cambio); las decisiones 15, 32 y 34 quedan "en revisión por el documento común" sin cambios en el código.
- **Pendiente con el equipo:** las 4 PRBS15 son desplazamientos de la misma secuencia m (ver §6).
- **Listo cuando:** el notebook corre de principio a fin y guarda figuras (PNG y SVG), CSV y `meta.json`.

**D1.2 · Ampliación del notebook 08** (sin tocar el núcleo)
- (e) ISI con mínimos cuadrados en frecuencia pesados por |H<sub>RRC</sub>(f)|² (roll-off 0,1), sin datos, para los 3 perfiles con m = 4 y B = 0,3 a 0,5·R<sub>s</sub>: columna (e) en T5 y T6. Da los mismos K que (d).
- T5b: cota Σ|h|·pico, pico real del acumulador (salida y sumas parciales en forma directa) y bits enteros para los diseños (c) y (e) con K = 12 y 16. Cota: hasta 2 bits; pico real: 1 bit.
- T1b: CD entre 10 y 20 km en Q1.15. Sin saturación hasta 10 km; satura desde 12 km.

**D2.1 · Evidencias de CD e ISI a 72 GS/s** (notebook `09_evidencias_cd_isi_72gsps`, utilidades en `studies/isi_cd/notebooks/utils_09.py`, resultados e `informe.html` en `studies/isi_cd/resultados/09_evidencias_cd_isi/`; sin tocar el núcleo)
- **Objetivo:** una figura o tabla por cada decisión **propuesta** de CD e ISI con el rango de distancias nuevo (CD acumulada 0 a 200 ps/nm nominal, opcional hasta 800 ps/nm; fuentes externas citadas en E1). No toma decisiones: las de E8 quedan como "propuesta" o "pendiente con el equipo" en el notebook, sin filas nuevas en §1.
- **Secciones:** E1 rango y parámetros (D, S, z, λ); E2 fuerza de la CD; E3 arquitectura de la CD ((A) primer orden, (B) FIR, (C) overlap-save con (L, V) = (128, 32), (256, 64), (512, 128)); E4 DSP por fórmula (y valores externos para (C)); E5 rango en Q1.15 por RMS (4 corridas desplazadas y una larga); E6 ISI (reutiliza T5, T5b, T6 y T7 del 08); E7 memoria equivalente (hipótesis pendiente del equipo); E8 resumen.
- **Overlap-save con V ≠ L/2:** `os_hbar` y `os_apply` en `studies/isi_cd/notebooks/utils_09.py`, verificadas contra `cd_overlap_save` (V = L/2), con CD = 0 y contra `cd_reference`.
- **Listo cuando:** el notebook corre de principio a fin y guarda figuras (PNG y SVG con `svg.hashsalt`), CSV, `meta.json` e `informe.html`.

**D2.2 · Recursos, rango de parámetros y referencias** (notebook 09, utilidades en `studies/isi_cd/notebooks/utils_09b.py`, piezas de caracterización en `studies/isi_cd/caracterizacion_lut/`)
- **E1:** referencias completas [1] a [5] (Maniloff, OIF, Marvell, Prysmian y Corning).
- **E9, modelo de recursos (estimación):** SQNR del overlap-save (256, 64) en punto fijo contra (W<sub>d</sub>, W<sub>c</sub>) con la aritmética de `cd_fft.py`; rotadores por carril recorriendo el grafo plegado (comparados con el conteo externo); conteo de LUT, FF, DSP y memoria de la CD y de la ISI (FFA recursivo con K = 12, verificado contra la convolución directa); calibración con síntesis + place & route fuera de contexto de piezas chicas en Vivado 2024.2 (`run.tcl`, `resultados.csv`). Criterio práctico de ocupación (70 % LUT y FF, 80 % DSP y BRAM): criterio de diseño, no del fabricante.
- **E10, rango de parámetros de la CD** (decisión 35, propuesta): esquinas del rango con overlap-save (256, 64) contra `cd_reference`. `Scenario` acepta las bandas O y C; con λ en banda C los resultados quedan bit a bit iguales.
- **Listo cuando:** el notebook corre de principio a fin, `informe.html` está regenerado y `pytest` pasa.

**D2.3 · Variante de la CD con los rotadores constantes generales en DSP** (notebook 09, E9; `cd_count(..., gen_dsp=True)` en `studies/isi_cd/notebooks/utils_09b.py`; pieza `rtl/rot_const_dsp.v` en `studies/isi_cd/caracterizacion_lut/`)
- 3 DSP por rotador constante general, con el coeficiente fijo en el puerto B; los W8 siguen en LUT. Calibración con la pieza sintetizada fuera de contexto a 2,667 ns (cierra timing). T-E9 de la variante para P = 48, 96 y 192, CD y CD + ISI. Estimación, sin decidir.

**D2.4 · Tolerancia del modelo** (notebook 09, E11; sin Vivado, con los factores de calibración de D2.2 y D2.3; `cd_count(..., L, V)` en `studies/isi_cd/notebooks/utils_09b.py` calcula los carriles para cualquier (L, V))
- Barrido t = 1e-2, 2e-2, 3e-2 y 5e-2: alcance de la CD con (128, 32) y (256, 64) en la grilla de E3 y menor K de la ISI (diseño (e), 3 perfiles con m = 4, B ≤ 0,4 y ≤ 0,5·R<sub>s</sub>).
- Recursos de la CD con (128, 32) y los generales en DSP para P = 48 (128 puntos en 2 ciclos) y 96. T-E11: configuración más barata por t y rango, CD + ISI con P = 48, ahorro contra la base (t = 1e-2: (256, 64) y K = 12) y pérdida de SNR de un enlace a 16 dB, 10·log₁₀(1 + t²·10<sup>1,6</sup>).
- 1e-2 pasa a figurar como tolerancia propuesta (Jiang et al. 2026), pendiente de acordar con el equipo: decisión 27, rótulo de G-E3a y encabezado del notebook 09. Estimación, sin decidir.

**D2.5 · Decisiones de rango y arquitectura de la CD** (decisiones 35 y 36 decididas con el equipo; decisión 37 propuesta; notebook 09, E12)
- Registra en §1: rango de la CD de 0 a 200 ps/nm con z de 0 a 10 km (sin la extensión a 800 ps/nm) y el ARM validando CD efectiva ≤ 200 ps/nm; overlap-save (128, 32) con los rotadores generales en DSP, W<sub>d</sub> = 17 y W<sub>c</sub> = 12, con (256, 64) como alternativa; fusión de CD e ISI en un bloque en frecuencia como propuesta pendiente de feedback.
- E12: E10 y G-E3d repetidos con (128, 32) en las esquinas de 10 km (las combinaciones de D, S y λ de E10 con z = 10 km; `os_effective_response_direct` en `studies/isi_cd/notebooks/utils_09b.py`). E8 actualizado.

**D2.6 · Tolerancia adoptada y pendientes de implementación** (solo guía y textos del notebook 09; sin código del núcleo)
- Decisión 27: tolerancia del modelo NRMSE ≤ 1e-2 (Jiang et al., 2026) adoptada; el objetivo 1e-3 queda descartado y aparece solo como referencia. Fila 36 y textos del notebook 09 corregidos (sin regenerar figuras ni `informe.html`).
- Lo que falta llevar al golden queda en §4, "Por hacer".

**D2.7 · Criterio de punto fijo como SQNR** (solo guía)
- Decisión 27: el error de punto fijo de la ISI y de la CD se expresa como SQNR ≥ 60 dB por bloque contra la salida en flotante (documento común), equivalente a NRMSE ≤ 1e-3; no se confunde con la tolerancia del modelo (1e-2).

**D2.8 · Descomposiciones radix-2<sup>k</sup> de la FFT de L = 128 con 64 carriles** (estudio, sin cambiar la decisión 36; notebook 09, E13; `studies/isi_cd/notebooks/utils_09c.py`; sin Vivado ni cambios en el núcleo)
- Compara radix-2, radix-2² vigente, radix-2³ (2³·2³·2 y 2·2³·2³) y radix-2⁴ (2⁴·2³ y 2³·2⁴), siempre FFT DIF → ×H̄ → IFFT DIT sin reordenar. Split-radix solo como referencia de conteo. Todas dan orden bit invertido y se verifican en flotante contra `np.fft.fft` (error ≤ 4e-16). La radix-2² es bit a bit igual al núcleo.
- Conteo por carril con el criterio "un solo valor no trivial (con multiplexor contra 1) = constante". El conteo de E11 / decisión 36 tomaba como variables los 64 carriles de la R2, porque `lane_rotators` trata e = −1 (sin rotación) como W<sup>127</sup>. Con el criterio de la tarea, la radix-2² da 1776 DSP y 93 208 LUT, contra 1824 y 92 114. La decisión 36 no cambia.
- Resultado (T-E13, G-E13, P = 48, calibrado): 2³·2³·2 y 2³·2⁴ bajan a 1296 DSP (−480), con +24 547 y +19 799 LUT, 44 rotadores variables por transformada y más multiplexores. Todas cumplen 60 dB con (17, 12): de 66,8 a 68,4 dB. Las piezas sin caracterizar (W8 con multiplexor a (17, 12), variable con tabla de 2 coeficientes, W16 constante en LUT) quedan propuestas para sintetizar.

**D2.9 · Conteo de la CD corregido y P = 96** (notebook 09, E11 corregido y E14; `utils_09b.lane_rotators(..., legacy_r2)` y `studies/isi_cd/notebooks/utils_09c.py`; sin Vivado ni cambios en el núcleo; la decisión 36 no cambia)
- Conteo corregido: las posiciones de la R2 sin rotación cuentan como 1, y un carril con un solo valor no trivial es constante aunque alterne con 1. Con (128, 32), P = 48: 1776 DSP, 93 208 LUT y 85 261 FF (antes 1824, 92 114 y 84 992). Con P = 96: 2832 DSP (antes 3600). Con (256, 64) no cambia. E13 conserva el conteo anterior como referencia (`legacy_r2=True`).
- Cambia una conclusión de E11 (T-E11): con P = 48, la configuración más barata es ahora (128, 32) en todas las filas donde cumple el rango, porque tiene 24 DSP menos que (256, 64). Antes salía (256, 64) en todas las filas.
- Decisión 36: valores corregidos, "Antes (D2.9)" y la FFT 2³·2⁴ como alternativa en reserva.
- E14 (estudio), P = 96, CD (128, 32): con la ISI FFA separada (la mejor es 2-2-3: 1728 DSP), ninguna opción entra en el criterio de diseño (radix-2²: 106,7 % de DSP; 2³·2⁴: 95,5 % de DSP y 74,7 % de LUT). Con la CD y la ISI fusionadas en un solo H̄ (fila 37) entran: radix-2² con 66,3 % de DSP y 36,3 % de LUT; 2³·2⁴ con 55,1 % y 39,9 %. La fusión cumple 1e-2 con V = 32 en los 9 casos (3 perfiles × B de 0,3 a 0,5·R<sub>s</sub>, peor 4,2e-3). Con 1 ciclo por bloque no aparecen piezas nuevas: desaparecen los multiplexores y los variables.

**D2.10 · Caracterización del rotador W8 a (17, 12) y 375 MHz** (`studies/isi_cd/caracterizacion_lut/`: `run.tcl`, `rtl/rot_w8_mux.v` nueva, `resultados.csv`; notebook 09, subsección D2.10 después de E14 con T-E15a y T-E15; sin cambiar la decisión 36)
- Vivado 2024.2, fuera de contexto, `xczu48dr-fsvg1517-2-e`, 2,667 ns. **W8 constante** (`rot_w8_W17_12`): 190 LUT y 88 FF (0,731 y 0,936 del conteo), **WNS +0,015 ns: cierra, justo**. **W8 con multiplexor contra 1** (`rot_w8mux_W17_12`): 209 LUT y 89 FF (0,711 del conteo), **WNS −0,307 ns: no cierra**. No se sintetizó el rotador variable. Las piezas de D2.2 y D2.3 dan exactamente lo mismo que antes.
- Remedio para el W8 con multiplexor: un registro entre el producto y el multiplexor (+95 FF por pieza y 1 ciclo; `utils_09b.w8mux_reg_ff`), incluido en el modelo. Si el W8 constante no cierra dentro del diseño, el mismo registro cuesta unos 60 FF por pieza (no incluido; ~5300 FF con P = 48, ~10 100 con P = 96).
- Estimaciones actualizadas (factor del W8 a (17, 12) y registro): decisión 36 con P = 48, 96 869 LUT (+3660) y 86 010 FF (+750); reserva 2³·2⁴, +7942 LUT y +11 993 FF; E14 con P = 96, +6994 LUT (radix-2²) y +11 323 LUT (2³·2⁴). No cambia ninguna conclusión de E11, E13 ni E14.

**D2.11 · Figuras y tablas del notebook 09 al contexto vigente; fusión con P = 48** (notebook 09: celda de auditoría antes de E8, T-E9i nueva, filas e y f de T-E14; sin Vivado ni cambios en el núcleo; no cambia ninguna decisión)
- Auditoría de todas las figuras y tablas: vigentes, regeneradas (mostraban la propuesta con supuestos viejos) e históricas (estado anterior o alternativa, con el rótulo en el título).
- Regeneradas: **G-E9a** (CD (128, 32) en DSP, separadas y fusionadas, P = 48 / 96 / 192, sin la variante MCM; T-E9i), **G-E4 y T-E4** ((C) 1776 DSP con P = 48 en lugar de los 1128 externos; (256, 64) como alternativa), **G-E3d** (con (128, 32)), **G-E3a y G-E12a** ("1e-2 (adoptada)", "1e-3 (referencia)"), **T-E8** e `informe.html`. T-E5 suma el control con (128, 32).
- Históricas: T-E9, T-E9a, T-E9b, T-E9e, T-E9f, G-E9b, T-E9g (estado de D2.2), T-E9h (alternativa (256, 64)), G-E10 y T-E10 (hasta 40 km).
- Configuración vigente contra P (G-E9a): separadas entran solo con P = 48 (2640 DSP, 61,8 %; 170 943 LUT, 40,2 %); fusionadas entran con P = 48 y 96; con P = 192 (2 instancias de P = 96) no entra ninguna (la CD sola pide 133 % de DSP).
- Fusión con P = 48 (mismo modelo que E14): radix-2² **1776 DSP, 96 869 LUT y 86 010 FF**, exactamente la CD sola (ahorra la ISI entera: 864 DSP, 74 075 LUT, 81 189 FF); 2³·2⁴ 1296 DSP, 120 949 LUT y 100 741 FF.

**D2.12 · Estudios E16 (FFT de 16 carriles), E17 (radix) y E18 (sobremuestreo)** (notebook 09 y `studies/isi_cd/notebooks/utils_09d.py`; sin Vivado ni cambios en el núcleo; no cambia ninguna decisión)
- **E16, FFT de 16 carriles por polarización** (referencia: el grupo de CDC, 8 muestras por ciclo a 184,32 MHz, FFT de 384 con radix-3 y una polarización). Configuraciones a (128, 32) con P = 12, b (128, 64), c (256, 128) y d (384, 192), estas tres con P = 8. Todas cumplen 1e-2 (peor caso 2,5e-3 en a) y entran con margen: CD + ISI separadas 708, 708, 720 y 900 DSP (16,6 a 21,1 %). Tasa por polarización a 375 MHz: 4,5 GS/s en a (6,25 % de 72 GS/s) y 3 GS/s en b, c y d. Con (128, 32), la salida con 16 y con 64 carriles es idéntica bit a bit (T-E16f).
- **Recomendada con 16 carriles: a (128, 32)**: el mismo (L, V) y los mismos bits de la decisión 36, 12 muestras por ciclo y el menor costo por muestra. b (128, 64) si la interfaz tiene que ser 8. No hay otro (L, V) para proponer: la decisión 36 no cambia.
- Sin caracterizar con 16 carriles: el rotador variable con ROM (8 a 24 palabras, 29 a 45 por transformada) y la mariposa radix-3 (solo d). Si se sigue con 16 carriles, se propone sintetizarlos antes de decidir.
- **E17, radix:** con 64 carriles la radix-2² tiene la menor cantidad de LUT (96 869) con 1776 DSP; las de menos DSP (radix-8 y 2³·2⁴, 1296) piden 16 000 a 24 000 LUT más y piezas sin caracterizar. La radix-2² con la R2 al final (2²·2²·2²·2) ahorra 288 DSP con +7256 LUT y 30 rotadores variables (hallazgo, sin proponer). L = 384 con radix-3: +39 % de DSP contra (128, 64) a la misma tasa. Todas cumplen 60 dB con (17, 12).
- **E18, sobremuestreo:** a 1,2 sps la CD y la ISI con B ≤ 0,5·Rs se representan exactamente (NRMSE ≤ 1,1e-15 contra 4 sps con interpolación ideal; la señal ocupa 0,55·Rs y Nyquist está en 0,6·Rs). Las diferencias con `resample_poly` (4,1e-3) y con el receptor a la sps nativa vienen del remuestreador y de la grilla de fases del receptor. Los recursos escalan como sps/1,2 (×3,33 a 4 sps). B ≥ 0,6·Rs no es representable (T-E18d).
- **Pendiente con el equipo:** la entrada por ciclo es la interfaz común de todos los bloques. Hoy son 48 (decisión 36), 12 u 8 con 16 carriles; el documento común dice 192. **Resuelto en la decisión 38 (D3.0): 12 por ciclo y por polarización, configuración a.**

**D2.13 · Caracterización: rotador variable con ROM y mariposa radix-4 a (17, 12)** (Vivado 2024.2, xczu48dr-fsvg1517-2-e, 375 MHz, fuera de contexto; `studies/isi_cd/caracterizacion_lut`: `rtl/rot_var_rom_c8.v` y `rot_var_rom_c24.v` generados por `gen_rot_var_rom.py`, `rtl/bfly_r4.v`, `run.tcl -tclargs`; notebook 09: T-E19a, T-E19, E16 y E17 actualizados; no cambia ninguna decisión)
- **Rotador variable con ROM** (3 DSP con la ROM delante del puerto B; palabras K1 = C, K2 = S − C, K3 = C + S en 13 bits, el 1 trivial exacto; ROM de un carril real): 8 palabras 9 LUT, 3 FF y 3 DSP; 24 palabras 19 LUT, 5 FF y 3 DSP; WNS +1,119 ns en los dos. El conteo daba 24 LUT y 0 FF.
- **Mariposa radix-4** de 4 entradas, exacta: sin registro interno 250 LUT, 288 FF, WNS +0,265 ns (cierra; factor 0,845 contra el conteo); con registro interno 280 LUT, 432 FF, WNS +1,687 ns.
- **E16:** DSP sin cambios; de 900 a 1740 LUT menos y de 348 a 900 FF más. La recomendación sigue siendo (128, 32) con 16 carriles: 492 DSP, 28 251 LUT y 50 758 FF (CD, 2 polarizaciones).
- **E17:** con las piezas medidas, la **radix-4 4·4·4·2 es mejor que la radix-2² con 16 carriles** (420 DSP, 26 103 LUT y 44 732 FF contra 492 / 28 251 / 50 758) **y con 64** (1488 / 93 587 / 61 153 contra 1776 / 96 869 / 86 010), con la misma SQNR. Si la mariposa necesitara el registro interno en el diseño completo, conserva el ahorro de DSP y queda con +2478 LUT y +2412 FF con 64 carriles.
- **Propuesta para revisar con el equipo, sin cambiar la decisión 36:** radix-4 4·4·4·2 en lugar de radix-2² (mismos (L, V), bits y H̄). Antes, implementar una transformada completa para confirmar que la mariposa de 4 entradas cierra 375 MHz en contexto. **Decisión 38:** sigue como propuesta; a 184,32 MHz (5,425 ns) el riesgo de margen prácticamente desaparece.
- Sin caracterizar: la mariposa radix-3, la de 8 entradas y las FIFO en SRL. E9 a E15 siguen con el conteo anterior de los rotadores variables (la vigente con 64 carriles no tiene).

**D3.0 · Decisión 38: interfaz de 12 por ciclo, (128, 32) con FFT de 16 carriles, reloj de 184,32 MHz** (decisión del equipo del 05/12/2026; guía §1; núcleo: `config.py`, `cd/physics.py`, `cd/overlap_save.py`, `blocks/chromatic_dispersion.py`, `fixed_point/cd_fft.py` (hoy `emulador_fixed/cd_fft.py`); tests; notebook 09: solo conclusiones e `informe.html`; sin Vivado ni archivos compartidos)
- **Guía:** decisión 38. Las filas 7, 29, 30, 31, 32, 34, 36 y 37 marcan lo que la 38 supera, sin borrar la historia; §6 actualizado.
- **Núcleo de la CD:**
  - `HardwareParams`: P = 12, f<sub>clk</sub> = 184,32 MHz (`F_CLK_ALT` = 375 MHz), (L<sub>CD</sub>, V<sub>CD</sub>) = (128, 32) y `CD_VERSIONS` = (128, 32), (256, 64), (1024, 512) y (4096, 2048). Derivados: `M_CD` = 96, `P_FFT` = 16, `rate` = 2,21184 GS/s. El campo `N_CD` desaparece (`N_CD_VALUES` queda para la decisión 30);
  - `cd_os_check(R, L, V)`: chequeo del host, R ≤ V y (L, V) en `CD_VERSIONS`; por defecto (128, 32). `cd_N` queda como el chequeo de la decisión 30 (N<sub>CD</sub> = 2048 por defecto);
  - `cd_hbar(N, …, V)` con N = L − V y el corrimiento e<sup>−j2πk(V/2)/L</sup>; `cd_overlap_save(x, H̄, V)`. Con V = None las dos usan V = N = L/2, así que las llamadas anteriores (notebooks 03, 04, 05, 07 y 09) dan lo mismo;
  - `ChromaticDispersion`: (L, V) = (128, 32) por defecto, retardo V/2 = 16; `N=512` o `N=2048` sigue dando la forma de la decisión 30; `coefficients()` agrega L y V;
  - `cd_fft.py`: `cd_overlap_save_fixed(…, V)` y `stage_errors(…, V)` con cualquier versión de `CD_VERSIONS` (la (128, 32) usa la R2 al principio); `CdFixedConfig()` con W<sub>d</sub> = 17 y W<sub>t</sub> = W<sub>c</sub> = 12 (decisión 36); `CdFixedConfig.decision32()` da los de C3.2 (20, 18).
- **Coincidencia con el notebook 09** (`studies/isi_cd/tests/test_cd_decision38.py`, configuración a a 72 GS/s, 0 a 200 ps/nm y S = 0,057): H̄ idéntico a `utils_09.os_hbar(128, 32, …)`; salida del bloque contra `os_apply`, `os_aligned` y el grafo radix-2² de `utils_09d.os_float_mixed` con NRMSE ≤ 4,4·10⁻¹⁶; réplica bit a bit con (17, 12) igual a `os_fixed_mixed` con 16 carriles y a `utils_09b.os_fixed`.
- **Tests que cambian (suponían V = L/2 o N<sub>CD</sub> = 2048 por defecto):** `test_config` (valores por defecto y validación de `HardwareParams`), `test_chromatic_dispersion` (`cd_N` por defecto, `N_fits_hw` de `cd_summary` contra V = 32, bloques de 100 a 2000 km con `N=2048` explícito, validación del bloque) y `test_fixed_point_cd` (el test de los formatos de la decisión 32 los pide explícitamente). Tests nuevos para (128, 32), `cd_os_check` y los anchos (17, 12): SQNR ≥ 60 dB sin saturaciones.
- **ISI (revisión, sin cambios):** el núcleo no usa la propuesta vigente (4 FIR reales, K = 12, criterio (e), m = 4, B de 0,3 a 0,5·R<sub>s</sub> con 0,4 por defecto); las diferencias quedan para que Wanda decida (checklist, "Por hacer" b).
- **Pendiente:** los notebooks 00, 03, 04, 07 y `entregas/07` suponen `HardwareParams().N_CD` y N<sub>CD</sub> = 2048 por defecto: al volver a correrlos hay que pasar `N=2048` (los bloques de 100 a 2000 km) y leer (L, V) de `HardwareParams`. El 05 barre anchos sobre los valores por defecto de `CdFixedConfig`: para reproducir C3.2 hay que partir de `CdFixedConfig.decision32()`. No se corrieron.
- **Listo cuando:** pytest completo pasa y el notebook 09 dice lo decidido (conclusiones y "Para el equipo"), sin volver a correr los estudios.

**D3.0b · ISI del golden a la propuesta: 4 FIR reales, K = 12, criterio (e), B de 0,3 a 0,5·R<sub>s</sub>** (decisión 6 actualizada; núcleo: `isi/profiles.py`, `blocks/isi.py`, `fixed_point/isi_fir.py` (hoy `emulador_fixed/isi_fir.py`); tests; sin Vivado ni archivos compartidos)
- **Diseño:**
  - `isi.design_e(kind, B, fs, Rs, m, K, rolloff)` es el criterio (e) de `utils_08` y `utils_09.design_e`: prototipo sin truncar (`isi.prototype`, 8192 coeficientes, pre-retardo 2048), ventana de 64 de más energía, banda \|f\| ≤ (1 + β)·R<sub>s</sub>/2 con peso `isi.rc_weight`, sistema de K × K y la mejor de las posiciones −64 a 127. Devuelve (h, start, error pesado). Los coeficientes son idénticos a los del notebook 09 (diferencia 0) para los 3 perfiles y B = 0,3, 0,4 y 0,5·R<sub>s</sub>;
  - h sale tal cual del ajuste (no se normaliza: energía de 0,98 a 1,004 a 1,2 sps).
- **Bloque `ISI`:**
  - `mode="hardware"` (por defecto): gaussiano, Bessel y Butterworth con K = 12, m = 4 y 0,3 ≤ B<sub>rel</sub> ≤ 0,5; taps, echo y measured solo con h real de hasta 12 coeficientes (el bypass [1] es uno). Con h complejo, `ValueError` claro: el FIR de hardware solo admite h real y esos perfiles se aplican en frecuencia (fusión con la CD, H̄ = H<sub>CD</sub> · H<sub>ISI</sub>, sin costo extra);
  - `mode="explore"`: todo lo anterior, sin esos límites (K hasta `K_MAX_EXPLORE` = 32);
  - `design="e"` (por defecto) o `"sampling"` (muestreo y truncado); B<sub>rel</sub> = 0,4 por defecto; campo `rolloff` (0,1) para el peso; `from_scenario` toma también el roll-off;
  - `K_MAX` = 12; `K_rule` queda como herramienta de análisis.
- **Punto fijo (`isi_fir_fixed`):** `mode="hardware"` por defecto: h real (si no, `ValueError`), K ≤ 12, 2 productos reales por coeficiente y polarización, acumulador `<2 + F_x + F_h, 2>` (`acc_int` para otro valor). `mode="explore"` es el FIR complejo de C3.1.
- **Resultados (tests):** punto fijo con Q1.15, h `<18, 1>` y acumulador `<34, 2>` sobre la señal común (X e Y), 3 perfiles × B = 0,3 a 0,5·R<sub>s</sub> × RMS 0,20 y 0,25: **sin saturaciones y SQNR de 87,25 a 89,67 dB** (pico del acumulador ≤ 0,72). Error del FIR con K = 12: **peor NRMSE 7,13·10⁻³** (Bessel, B = 0,5·R<sub>s</sub>), cumple 1e-2.
- **Tests que cambian:** los del bloque con h complejo, K = 16 o 32, m = 3 o B = 0,6·R<sub>s</sub> pasan a `mode="explore"` (y `design="sampling"` cuando comparan con `gaussian` o `analog`); los de los valores por defecto (B = 0,6, K por `K_rule`) usan los nuevos (B = 0,4, K = 12, criterio (e)); los de invariancia con R<sub>s</sub> toleran 1e-8 (error numérico del ajuste K × K, medido ~1e-9); los de C3.1 en `test_fixed_point_isi.py` usan `mode="explore"`. Nuevos: `tests/test_isi_d30b.py`.
- **Hallazgo (resuelto en D3.0c: hardware a 1,2 sps):** a 2 sps (el escenario por defecto del bloque, 32 GBd) el criterio (e) no controla la banda entre (1 + β)·R<sub>s</sub>/2 y Nyquist: el sistema queda mal condicionado y h puede tener mucha ganancia fuera de banda (Butterworth B = 0,3·R<sub>s</sub>: energía 939; B = 0,4: 3,1). A 1,2 sps la banda cubre el 92 % hasta Nyquist y no pasa. Definir con Wanda si el modo hardware exige 1,2 sps o si se agrega un peso fuera de banda.
- **Pendiente (notebooks, no se corrieron):** `02_isi_generica` usa `ISI(profile=…, B_rel=0.6, order=4)` y K por `K_rule` (pasar `mode="explore", design="sampling", K=K_rule(…)`); `05_cuantizacion` usa `ISI(profile="bessel", B_rel=0.6 / 0.4, K=16 / 32)` e `isi_fir_fixed` con el acumulador completo y h de 16 y 32 (pasar `mode="explore"` en los dos). Los notebooks 08 y 09 usan `gaussian`, `analog` y `K_rule` directamente: no cambian.
- **Listo cuando:** pytest completo pasa.

**D3.0c · ISI: modo hardware a 1,2 sps y peso fuera de banda opcional en exploración** (decisión 6 actualizada; `blocks/isi.py`, `isi/profiles.py`; tests; sin Vivado ni archivos compartidos)
- **Modo hardware a 1,2 sps:** en los perfiles diseñados desde B (gaussiano, Bessel, Butterworth, con `design="e"` o `"sampling"`), sps ≠ 6/5 → `ValueError`: el FIR de hardware se diseña para 1,2 sps (decisión 38, E18); para otras tasas, `mode="explore"`. Los taps reales cargados a mano, el eco real y el bypass no tienen restricción. Valores por defecto del bloque: `Rs = 60e9`, `sps = Fraction(6, 5)` (`SPS_HW`).
- **Peso fuera de banda (exploración):** `design_e(…, eps=ε)` y `ISI(oob_eps=ε, mode="explore")`: con ε > 0 el ajuste usa toda la grilla hasta Nyquist con W = \|H<sub>RRC</sub>\|² + ε para \|f\| > (1 + β)·R<sub>s</sub>/2. Apagado por defecto (ε = 0: coeficientes idénticos a `utils_09.design_e`); en modo hardware, `oob_eps ≠ 0` → `ValueError`. Butterworth, B = 0,3·R<sub>s</sub>, 2 sps, K = 12:

  | ε | Energía de h | NRMSE hasta Nyquist | NRMSE en banda | Máx \|H\| fuera de banda |
  |---|---|---|---|---|
  | 0 | 938,7 | 30,6 | 7,4·10⁻³ | +38,6 dB |
  | 1e-3 | 1,005 | 7,1·10⁻² | 1,14·10⁻² | −13,7 dB |
  | 1e-2 | 1,000 | 2,1·10⁻² | 1,12·10⁻² | −16,9 dB |

  Con ε > 0 el error en banda sube a ~1,1·10⁻², por encima de la tolerancia 1e-2: por eso es solo de exploración.
- **Ganancia fuera de banda a 1,2 sps (modo hardware):** máx \|H(f)\| del FIR entre (1 + β)·R<sub>s</sub>/2 = 33 GHz y 0,6·R<sub>s</sub> = 36 GHz (Nyquist), en dB absolutos (h tal cual del criterio (e)):

  | Perfil | B = 0,3·R<sub>s</sub> | B = 0,4·R<sub>s</sub> | B = 0,5·R<sub>s</sub> |
  |---|---|---|---|
  | Gaussiano | −6,99 | −3,66 | −2,25 |
  | Bessel m = 4 | −9,98 | −4,07 | −3,45 |
  | Butterworth m = 4 | −16,09 | −11,98 | −5,65 |

  Cota del test: ≤ −1 dB (margen de 1,25 dB sobre el peor caso). Es la caída propia del perfil en ese tramo, no ganancia espuria.
- **Tests:** los del modo hardware que corrían a 2 sps pasan a 1,2 sps; los de exploración que dependen de 32 GBd y 2 sps los fijan explícitos (sin cambiar lo que prueban ni el `.npy`). Nuevos: `tests/test_isi_d30c.py`.
- **Pendiente para el equipo:** `Scenario()` (`config.py`) sigue en 32 GBd y 2 sps, mientras el escenario del proyecto (documento común, decisión 38) es 60 GBd y 1,2 sps. Hasta que se actualice, `ISI.from_scenario(Scenario(), profile=…)` con un perfil diseñado da error en modo hardware (el bypass y los taps reales funcionan).
- **Pendiente (notebooks, no se corrieron ni se modificaron):** `02_isi_generica` y `05_cuantizacion` (ver D3.0b): además de `mode="explore"`, ahora dependen de los valores por defecto viejos del bloque (32 GBd, 2 sps), así que hay que pasarles `Rs=32e9, sps=2` explícitos.
- **Listo cuando:** pytest completo pasa.

**D3.1x · Desempate determinista del criterio (e)** (`isi/profiles.py`, `studies/isi_cd/notebooks/utils_08.py`; test nuevo `tests/test_isi_d31x.py`; sin archivos compartidos)
- **Problema:** en la lenovo fallaban `test_isi.py::test_block_gaussian_scales_with_Rs` y `test_chromatic_dispersion.py::test_from_scenario` (755 passed, 2 failed). El gaussiano es simétrico y, con K = 12 par, hay **dos empates exactos**: la ventana de 64 coeficientes de más energía (posiciones 4064 y 4065) y la posición de los K taps (start 25 y 26, error relativo 2,796986·10⁻⁷ en las dos, diferencia ~2·10⁻¹⁸). `argmax` y `err < best` los desempataban con el ruido numérico (cambia con R<sub>s</sub> y con la BLAS de cada máquina) y h salía invertido en el tiempo (diferencia 0,84).
- **Cambio:** en un empate gana siempre **la primera posición**: valores a menos de `E_TIE_TOL` = 1e-12 (fracción de la energía) se consideran iguales (`profiles._first_max`; mismo criterio en `utils_08.best_window` y `best_ls`, así el núcleo y los notebooks siguen dando los mismos coeficientes). Fuera de los empates no cambia nada (Bessel y Butterworth no son simétricos).
- **Efecto en resultados guardados:** con el gaussiano, los taps de los notebooks 08 y 09 pueden quedar espejados respecto de los CSV guardados; los errores son los mismos (el espejo es igual de bueno). Se regeneran cuando se vuelvan a correr.
- **Tests:** 10 nuevos (`test_isi_d31x.py`: desempate, mismos taps y misma posición para 32 a 200 GBd). Resultado: 767 passed, 37 skipped.
- **Listo cuando:** pytest completo pasa en las dos máquinas.

**D3.2a · Orden del repositorio: flotante, punto fijo, estudios de arquitectura y decisiones anteriores** (decisiones 14, 39 y 40; estructura en §2.4; sin tocar archivos compartidos)
- **Movido con `git mv`:**
  - punto fijo: `emulador/fixed_point/` → `models/fixed_point/emulador-real/emulador-fixed/emulador_fixed/` (paquete nuevo, `pyproject.toml` propio); `tests/test_fixed_point_cd.py` y `test_fixed_point_isi.py` → `emulador-fixed/tests/`;
  - estudios: notebooks 08 y 09, `utils_08.py`, `utils_09*.py` → `studies/isi_cd/notebooks/`; `docs/golden_model/resultados/` → `studies/isi_cd/resultados/`; `docs/golden_model/caracterizacion_lut/` → `studies/isi_cd/caracterizacion_lut/`; `tests/test_cd_decision38.py` → `studies/isi_cd/tests/`;
  - archivo: notebooks `05_cuantizacion` (descartado: la cuantización se vuelve a analizar con la arquitectura cerrada), `07_cd_parametros_cdc` y `entregas/07_avance_cd_punto_diseno` → `archive/isi_cd/notebooks/`; la especificación anterior de la FFT de la CD → `archive/isi_cd/docs/`; índice en `archive/isi_cd/INDICE.md`.
- **Borrado:** `docs/golden_model/figuras/07_*` (6 archivos, regenerables desde c64cc21).
- **`tests/test_isi_d30b.py` separado en tres:** 16 tests del bloque quedan en el golden; 2 del FIR de hardware van a `emulador-fixed/tests/test_isi_fixed_d30b.py`; 28 que cruzan con `utils_08`/`utils_09` van a `studies/isi_cd/tests/test_isi_d30b_notebooks.py`. No se archivó ningún test.
- **Imports y rutas:** `emulador.fixed_point` → `emulador_fixed`; dentro del paquete, `..config` y `..quantization` → `emulador.config` y `emulador.quantization`; `utils_08.OUT`, `utils_09.OUT` y `utils_09b.OUT_CAL` apuntan a `studies/isi_cd/resultados/` y `caracterizacion_lut/`; `gen_rot_var_rom.py` busca las utilidades en `../notebooks`.
- **Notebooks actualizados** (corren de principio a fin): `00` (`HardwareParams` de la decisión 38 y versiones de síntesis), `02` (exploración con `mode="explore"`, `design="sampling"`, K por `K_rule`, 32 GBd y 2 sps explícitos), `03` (R ≤ V = 32; las distancias del PDF quedan como física de referencia), `04` (versión larga N = 2048 explícita para los escenarios largos; tasa con P = 12 y 184,32 MHz). En los cuatro, el PDF solo como teoría (decisión 39).
- **Notebook 09:** *Guía de lectura* al principio (qué está vigente, recorrido corto, tabla por sección) y una **Nota (D3.2a)** en E1, E2, E4, E5, E9, E11, E13, E14 y E8: el rango y el paralelismo quedaron definidos y esas partes fueron pruebas de un escenario propuesto que no se podía realizar. Corre desde `studies/isi_cd/` (lenovo: 08 en 2 min 23 s, 09 en 1 min 39 s, sin errores); `informe.html` regenerado. Los CSV cambian solo por ruido numérico (~1e-16, depende de la máquina) y por el desempate D3.1x del gaussiano (misma calidad, posición 25 → 26).
- **README** nuevos en cada carpeta: `studies/`, `studies/isi_cd/` y sus cuatro subcarpetas, `archive/`, `archive/isi_cd/` y sus dos subcarpetas, `emulador-fixed/` y sus tests, `notebooks/` y `docs/golden_model/` del golden. `.gitignore` propios en `studies/`, `archive/` y `emulador-fixed/` (el de la raíz no ignora `__pycache__/` ni `*.egg-info/`).
- **Instalación nueva (una vez por máquina):** `pip install -e models/fixed_point/emulador-real/emulador-fixed` en el `.venv` del golden.
- **Tests:** 767 passed, 37 skipped, igual que después de D3.1x (golden 632 + 37 skipped, punto fijo 98, estudios 37).
- **Para comunicar al equipo (archivos compartidos, no se tocaron; desde D3.3 también el RMS común 0,20 en lugar de 0,25, decisión 42; desde D3.4, la decisión 34 reformulada como regla de margen (pico ≤ 0,95 a la salida de cada bloque con RMS 0,20 a la entrada): cada bloque (AWGN, PMD, fase, timing) tiene que verificarla):** README de la raíz (agregar `studies/` y `archive/`, y que `models/fixed_point/` ya arrancó); `models/fixed_point/emulador-real/README.md` (dice "sin empezar"); `.gitignore` de la raíz (`__pycache__/`, `*.egg-info/`, `.pytest_cache/`). `pyproject.toml` del golden no cambia.
- **Listo cuando:** pytest completo (las tres carpetas) pasa y el notebook 09 corre desde `studies/isi_cd/`.

**D3.2b · E20: ¿la CD emulada es la misma al cambiar (L, V) y el radix?** (notebook 10 de `studies/isi_cd/`, `utils_10.py`; sin cambios en el núcleo)
- **Escenario:** decisión 38 (60 GBd, 1,2 sps, DP-16QAM, G.652.D).
  - (L, V) ∈ {(64, 16), **(128, 32)**, (128, 64), (256, 64), (256, 128), (384, 192), (512, 128)}.
  - Radix-2², radix-2 y radix-4 4·4·4·2 para L = 128.
  - CD de 0 a 200 ps/nm más las 6 esquinas de 10 km de E12; para los límites, hasta 800 ps/nm.
  - Referencia: la CD ideal con la FFT de toda la señal.
- **Criterios:** desde D3.2g, los de la decisión 43: NRMSE ≤ 1e-2, pendiente de τ(f) (error en %), ensanchamiento promedio (error en %) y EVM compensada igual a back-to-back ±0,1 puntos. Los criterios originales de D3.2b (τ(f) ±1 % en toda la banda y ancho ±1 % en la peor posición) quedaron superados.
- **Resultados de (128, 32):**
  - NRMSE 2,49e-3 a 200 ps/nm. En punto fijo (17, 12), hasta D3.2i: 2,53e-3 con RMS 0,20 y 2,79e-3 con RMS 0,25.
  - Pendiente de τ: error de 0,03 % como máximo (−1,603 ps/GHz a 200 ps/nm).
  - Ensanchamiento promedio +0,34 % a 200 ps/nm; en la peor posición, +5,63 % (observación).
  - EVM compensada a +0,023 puntos de back-to-back.
  - Límites: R ≤ V hasta 770 ps/nm, pero el NRMSE pasa 1e-2 a 575 ps/nm.
  - Radix: idénticos en flotante (1,7e-15 del RMS). En fijo, hasta D3.2i: 67,2 / 66,8 / 67,2 dB con RMS 0,20.
- **Equivalencia (decisión 43):** todas las (L, V) menos (64, 16), que falla en EVM (+0,35 puntos). Con los criterios originales de D3.2b eran solo (256, 128) y (384, 192).
- **Sin decisión nueva sobre la arquitectura:** el estudio no cambia la decisión 38.
- **Salidas:** `studies/isi_cd/resultados/10_configuracion_decidida/` (T-E20a a T-E20g, G-E20a a G-E20e, `informe.html`; desde D3.2g también T-E20c2 y G-E20c2, ancho de cada (L, V) contra el ideal). Tests: `studies/isi_cd/tests/test_e20_utils10.py`.
- **Listo cuando:** el notebook 10 corre, las tablas de conclusión y de límites están, y el pytest completo pasa.

**D3.2c · E21: desglose de recursos de la configuración decidida** (notebook 10, `utils_10.py`; sin Vivado: usa las síntesis de D2.2, D2.3, D2.10 y D2.13)
- **Configuración:** CD (128, 32), 16 carriles, radix-2², 2 polarizaciones, (17, 12). ISI con K = 12, entrada de 12 por ciclo, FFA 2-2-3.
- **Método:**
  1. conteo de piezas por transformada (`utils_09d.cd_count_mixed`);
  2. costo por pieza por fórmula;
  3. calibración: factor síntesis/conteo de las piezas medidas en `studies/isi_cd/caracterizacion_lut/resultados.csv`, o el costo medido entero para las piezas en DSP;
  4. suma. Es el mismo modelo que dio T-E16 en el notebook 09.
- **CD = 492 DSP / 28 251 LUT / 50 758 FF:**
  - DSP: 116 rotadores variables con ROM (348), 32 ×H̄ (96) y 16 rotadores constantes (48);
  - LUT: 224 mariposas (15 279, el 54 %);
  - FF: 12 FIFO entre ciclos (30 046, el 59 %).
- **ISI = 216 DSP / 18 519 LUT / 23 173 FF:** 216 multiplicadores (54 por canal real) y 468 post-sumas de 35 a 37 bits (15 708 LUT).
- **Ocupación:** CD + ISI separadas ocupan el 16,6 % de los DSP, el 11,0 % de las LUT y el 8,7 % de los FF del XCZU48DR.
- **Salidas:** T-E21a a T-E21d y G-E21a en `studies/isi_cd/resultados/10_configuracion_decidida/`. Tests: `studies/isi_cd/tests/test_e21_utils10.py`.
- **Listo cuando:** el desglose suma los totales de E16 y el pytest completo pasa.

**D3.2f · E20.7: constelación a la salida del bloque del golden (`ChromaticDispersion`) y de su réplica bit a bit** (notebook 10; sin cambios en el núcleo)
- **Qué:** la CD (128, 32) del golden en flotante y `emulador_fixed.cd_overlap_save_fixed` (17, 12), con entrada y salida Q1.15, contra la CD ideal.
  - Las mismas dos señales DP-16QAM de E20.4; CD de 0 a 200 ps/nm y esquinas de 10 km.
  - En punto fijo, RMS 0,20 por canal real, con 0,25 como caso explícito.
- **Resultados:**
  - El bloque da la misma salida que el overlap-save de E20 (NRMSE 0).
  - A 200 ps/nm, EVM sin compensar 85,37 % en las tres salidas; compensada, +0,023 puntos (flotante) y +0,029 (fijo) contra back-to-back.
  - SQNR del fijo con RMS 0,20: 67,2 a 67,9 dB, sin saturaciones.
  - Con la señal común (X e Y) a 200 ps/nm, RMS 0,25 da 2 saturaciones en el DAC y 60,7 dB; RMS 0,20 da 0 saturaciones y 67,2 dB. Es la evidencia de la decisión del RMS 0,20.
- **Corrección:** las réplicas bit a bit alineadas (`fixed_out`, `golden_fixed`) agregan V/2 ceros a la entrada, como `ChromaticDispersion.process`. Sin eso, con un número entero de tramas faltaban las últimas V/2 muestras. T-E20a cambia solo en la cola.
- **Salidas:** T-E20h y G-E20f. Tests en `studies/isi_cd/tests/test_e20_utils10.py`.
- **Desde D3.2i:** el notebook muestra solo el bloque en flotante (`T-E20h_bloque_golden`, `G-E20f_constelacion_bloque_golden`). La parte de punto fijo y estos resultados quedan en el commit `b871920`; la réplica alineada (`golden_fixed`) sigue en `utils_10` con su test.

**D3.2g · E20: criterios de CD equivalente** (decisión 43; notebook 10, `utils_10.py`; sin mediciones nuevas)
- **Criterios (decisión 43):**
  - con umbral: NRMSE ≤ 1e-2 y EVM compensada igual a back-to-back ±0,1 puntos;
  - informados en %, sin umbral: error de la pendiente de τ(f) y error del ensanchamiento promedio.
  - Se quitan el error de τ(f) en toda la banda (±1 %) y el ancho en la peor posición (±1 %).
- **Notebook 10:**
  - introducción de E20 con los criterios nuevos;
  - E20.2 sin el panel del error τ_eff − τ_th (G-E20b queda con τ(f) contra la teórica);
  - E20.3 con el promedio como criterio y la peor posición como observación (G-E20c sin la banda ±1 %);
  - conclusión (T-E20g) y sección "Para el equipo" rehechas.
  - G-E20a sin las líneas de punto fijo (128, 32), que siguen en la tabla de E20.1 (pedido de Wanda).
- **Resultado:** (128, 32) es equivalente. Equivalentes: todas menos (64, 16) (EVM).
- **Tests:** ningún test verificaba los criterios viejos. `utils_10` pierde `CRIT_TAU_PCT` y `CRIT_WIDTH_PCT`; test nuevo `test_d32g_criteria_128_32_at_200`.
- **Listo cuando:** el notebook 10 corre, `informe.html` está regenerado y el pytest completo pasa.

**D3.1 · ISI en frecuencia contra FIR en el tiempo y fusión CD + ISI** (decisión 37, evidencia sin decidir; notebook 11 `studies/isi_cd/notebooks/11_isi_frecuencia_fusion_cd.ipynb`, `utils_11.py`, resultados e `informe.html` en `studies/isi_cd/resultados/11_isi_frecuencia_fusion_cd/`; test `studies/isi_cd/tests/test_d31_utils11.py`; solo flotante; sin cambios en el núcleo ni en archivos compartidos)
- **Pregunta:** ¿la ISI aplicada en frecuencia, dentro del overlap-save de la CD (H̄ = H<sub>CD</sub> · H<sub>ISI</sub>), produce los mismos efectos que el FIR de la propuesta? Es la evidencia para que el equipo decida la 37; no la decide.
- **Configuraciones:** referencia (perfil sin truncar y CD ideal, FFT de toda la señal); T (`ISI` en modo hardware, K = 12); F (overlap-save (128, 32) con H̄ = H<sub>ISI</sub>); F+CD (fusión); T+CD en los dos órdenes (`ChromaticDispersion` (128, 32) e `ISI`). Señal común (DP-16QAM, 60 GBd, 1,2 sps, RMS 0,20; decisión 42). Perfiles gaussiano, Bessel y Butterworth m = 4, B = 0,3; 0,4; 0,5·R<sub>s</sub>; CD 0, 50, 100 y 200 ps/nm y las 6 esquinas de 10 km de E12. Criterios de la decisión 43.
- **Resultados:**
  - ISI sola (T-11.1, G-11.1): F más cerca de la referencia que T en los 9 perfiles (peor F 3,87·10⁻³, peor T 7,12·10⁻³, los dos Bessel B = 0,5); F − T ≤ 8,08·10⁻³, del orden del error del FIR (7,13·10⁻³ en el 08). Error de módulo en la banda: hasta 2,27 dB con T y 0,052 dB con F.
  - Efecto visible (T-11.2, G-11.2): EVM de F y T a ≤ 0,028 puntos entre sí y a ≤ 0,027 de la referencia; constelación y ojo (4 sps) iguales.
  - Largo (T-11.3a a d, G-11.3): F+CD (128, 32) ≤ 4,25·10⁻³ en los 90 casos (CD → T ≤ 7,31·10⁻³). Alcance con (128, 32): CD sola hasta 570 ps/nm; con la ISI fusionada, 643 ps/nm o más (los perfiles son pasa-bajos y atenúan los bordes de la banda, donde está el error de la CD; con (64, 16) y Bessel B = 0,5, 186 contra 194 ps/nm). Pendiente de τ y ensanchamiento promedio con la ISI fusionada del mismo orden que E20 con la CD sola.
  - Conmutación (T-11.4): las referencias conmutan (1,2·10⁻⁵, bordes); fusión, CD → T y T → CD difieren hasta 8,3·10⁻³, del orden del error de cada una (ninguna implementación es exactamente LTI). Vale solo si la CD y la ISI quedan contiguas (sin bloques no lineales ni con ruido entre ellas).
  - Pico (T-11.5, G-11.5): fusión 0,9328 (Butterworth B = 0,5, 200 ps/nm; margen 0,16 dB), cascadas 0,9345 como en D3.4. Cumple la decisión 34.
  - Bypass (T-11.6, G-11.6): CD sola, ISI sola, ambas y ninguna con la misma latencia (V/2 = 16); *ninguna* es el retardo exacto (1,5·10⁻¹⁵); *CD sola* es `ChromaticDispersion`.
  - Fuera del FIR (T-11.7a a c, G-11.7): Butterworth m = 8, B = 0,3·R<sub>s</sub> (el FIR de 12 da 2,1·10⁻², necesita K = 15) en frecuencia 3,1·10⁻⁵; eco y medido con h complejo (el modo hardware los rechaza) en frecuencia 2·10⁻¹⁵ y 3,1·10⁻³. Límite: el largo. Con 200 ps/nm un eco cumple hasta d = 20 muestras; con d = 24, 1,9·10⁻².
  - Recursos (T-11.8, citando E16 y E21): separadas 708 DSP / 46 770 LUT / 73 931 FF; fusionadas 492 / 28 251 / 50 758 (−216 DSP, −18 519 LUT, −23 173 FF: el bloque ISI entero). La CD no crece; H̄ (memoria de 576 LUT) pasa a depender de la CD y del perfil de ISI.
- **Para el equipo:** respuesta y ventajas y costos de cada opción en la última sección del notebook 11. La decisión 37 sigue como propuesta.
- **Cambios del núcleo que haría falta si se elige la fusión** (anotados, no hechos):
  - `ChromaticDispersion` no tiene cómo multiplicar H<sub>ISI</sub> en H̄: hace falta un bloque fusionado o un parámetro (perfil de ISI o H<sub>ISI</sub>) en el bloque.
  - `cd_os_check` solo verifica R ≤ V de la CD; con la fusión tendría que contar el largo de la ISI (por ejemplo, la energía de h<sub>ISI</sub> fuera de V).
  - El mensaje `_ERR_COMPLEX` de `blocks/isi.py` dice que los perfiles con h complejo "se aplican en frecuencia, fusionados con la CD": hoy el núcleo no lo ofrece (solo `mode="explore"`).
  - El bypass de cuatro modos (H<sub>ISI</sub> = 1, H<sub>CD</sub> = 1, ninguno) y la carga de H̄ desde los parámetros de los dos efectos.
- **Listo cuando:** el notebook 11 corre, `informe.html` está exportado y el pytest completo pasa.

**D3.1b · Notebook 11: efecto de cada modo del bloque fusionado** (sección 6b del notebook 11; `mode_effect` en `utils_11.py`; test `test_mode_effect_table_6b` en `studies/isi_cd/tests/test_d31_utils11.py`; solo flotante; sin cambios en el núcleo ni en archivos compartidos)
- **Pregunta:** ¿qué le hace a la señal cada modo del bloque fusionado (overlap-save (128, 32) con H̄ = `hbar_fused`)?
- **Medición:** señal de 8192 símbolos de E20 (DP-16QAM, 60 GBd, 1,2 sps, semilla 11), polarización X, RMS 0,20 por componente. Modos: ninguna (retardo V/2), CD sola (200 ps/nm), ISI sola (Bessel m = 4, B = 0,4·R<sub>s</sub>) y CD + ISI. Espectro, constelación sin compensar (`recover`), ojo a 4 sps y constelación con la CD compensada por la CD inversa ideal (`cd_reference` con −D, −S); referencia ideal de cada modo con `isi_ref` y `cd_reference`.
- **Resultados (T-11.6b, G-11.6b):**

| Modo | EVM sin compensar | EVM tras compensar la CD | Referencia (sin / tras compensar) | Δ (puntos, sin / tras) |
|---|---|---|---|---|
| ninguna | 0,139 % | 0,139 % | 0,139 % / 0,139 % | 0,000 / 0,000 |
| CD sola | 85,368 % | 0,159 % | 85,367 % / 0,139 % | +0,000 / +0,021 |
| ISI sola | 15,741 % | 15,741 % | 15,742 % / 15,742 % | −0,000 / −0,000 |
| CD + ISI | 85,143 % | 15,737 % | 85,142 % / 15,742 % | +0,001 / −0,005 |

  - Todas las diferencias con la referencia ideal ≤ 0,021 puntos (criterio ±0,1, decisión 43).
  - *CD + ISI* compensada (15,737 %) coincide con *ISI sola* (15,741 %): compensar la CD deja solo la ISI. La CD no cambia el módulo del espectro; la ISI (normalizada en energía) da +1,85 dB en 0 y −3,09 dB a 30 GHz.
- **Listo cuando:** la sección 6b corre, `informe.html` está regenerado y el pytest completo pasa.

**D3.1c · Notebook 11: G-11.1 con filtro aplicado y respuesta al impulso, T contra F** (sección 1 del notebook 11; `h_ideal`, `hbar_taps`, `isi_F_lti` y `energy_outside` en `utils_11.py`; tests `test_h_ideal_interpolates_the_samples`, `test_hbar_taps_are_the_folded_profile`, `test_F_error_is_mostly_periodic` y `test_energy_outside_window` en `studies/isi_cd/tests/test_d31_utils11.py`; solo flotante; sin cambios en el núcleo ni en archivos compartidos)
- **Por qué:** la G-11.1 anterior (error de módulo y de fase en escala lineal, coloreado por B) no mostraba que F queda más cerca de la referencia que T: el error de T en el roll-off (hasta 2,27 dB) aplastaba el de F (≤ 0,052 dB) contra el 0.
- **Figura nueva (`G-11.1_filtro_y_respuesta_T_F`):** color = T (naranja) o F (azul), el ideal siempre gris. Fila 1: |H(f)| de 0 a 36 GHz con B = 0,4·R<sub>s</sub> (gaussiano, Bessel y Butterworth m = 4), los tres normalizados a la ganancia en continua del ideal, con el espectro de la señal (|H<sub>RRC</sub>|²) sombreado y el roll-off (27 a 33 GHz) marcado; en la leyenda, el error de módulo máximo en la banda. Fila 2: respuesta al impulso en el mismo eje de lags (muestras a 1,2 sps): el ideal interpolado, los 12 coeficientes de T con el corte del FIR marcado y los 33 coeficientes útiles de h̄ = IFFT(H̄). Fila 3: NRMSE de los 9 perfiles (T-11.1), T contra F, escala log, criterio 1e-2. Se quitó la vista del error en frecuencia pesado por |H<sub>RRC</sub>|².
- **Resultados (T-11.1b con los 9 perfiles, T-11.1c nueva):**
  - La conclusión "F más cerca que T" se apoya en el NRMSE: F / T entre 0,24 y 0,65 en los 9 perfiles.
  - En frecuencia, T tiene entre 34 y 102 veces más error de módulo que F, pero esa ventaja no llega entera al NRMSE: la parte LTI de F (la respuesta promedio `h_eff_hbar`) queda entre 7 y 20 veces más cerca de la referencia que F entero, y la parte periódicamente variante del overlap-save (período L − V = 96) es el 99 a 100 % del NRMSE de F. La causa es la energía del perfil fuera de los 33 lags que el overlap-save aplica bien (de 7,5·10⁻⁷ en el gaussiano a 1,96·10⁻³ en Bessel B = 0,5), que se pliega módulo L en h̄. T es LTI: todo su error está en su respuesta en frecuencia.
- **Listo cuando:** la sección 1 corre con la figura nueva, `informe.html` está regenerado y el pytest completo pasa.

**D3.1d · G-11.1: respuesta al impulso en dB y alineada en el pico** (fila 2 de G-11.1, notebook 11; solo la figura: `center_of` y los cálculos no cambian; solo flotante; sin cambios en el núcleo ni en archivos compartidos)
- **Cambio:** |h| en dB (20·log10|h|, piso −60 dB, ±30 lags) para que se vean las colas; los tres paneles alineados en el pico de h (la muestra de mayor |h|), solo para la figura; en cada panel, la energía del perfil fuera de los 33 lags (T-11.1c). El ideal se dibuja como una línea por sus muestras y no interpolado fino: en dB, la interpolación limitada en banda muestra entre muestras la oscilación del recorte en Nyquist (≈ −45 dB, nula en cada muestra), que tapaba las colas.
- **Se ve:** gaussiano y Bessel caen por debajo de −60 dB antes de ±16 lags (energía fuera de los 33 lags: 1,2·10⁻⁶ y 8,3·10⁻⁶); Butterworth decae lento (≈ −50 dB todavía en ±30 lags; 6,0·10⁻⁴), y sus colas plegadas levantan los coeficientes extremos de h̄ por encima del ideal.
- **Listo cuando:** la figura se regenera, `informe.html` está regenerado y el pytest completo pasa.

**D3.1e · Notebook 11: constelación y ojo con B = 0,3·R<sub>s</sub>** (sección 2 del notebook 11; figura G-11.2b; solo flotante; sin cambios en el núcleo ni en archivos compartidos)
- **Por qué:** G-11.2 usa B = 0,5·R<sub>s</sub>, donde se ve el ojo y que es además el peor caso de la comparación (Bessel 0,5: mayor error de T y mayor F − T). G-11.2b muestra el extremo opuesto, B = 0,3·R<sub>s</sub>, el de mayor ISI de la propuesta. El texto de la sección 2 lo aclara: la conclusión se apoya en la tabla de los 9 perfiles (T-11.2); las figuras son ejemplos.
- **Figura (`G-11.2b_constelacion_ojo_T_F_B03`):** mismo formato que G-11.2 (constelación y ojo a 4 sps, T y F lado a lado, los 3 perfiles), la misma señal (semilla 11) y el mismo receptor (`recover`); la EVM de T-11.2 en el título de cada panel. (D3.1f: se quitó la fila de la diferencia de las salidas |y<sub>F</sub> − y<sub>T</sub>| y su tabla T-11.2b, que no aportaban información.)
- **Resultados (T-11.2):** EVM de la referencia 25,5 % (gaussiano), 28,7 % (Bessel) y 44,1 % (Butterworth), contra 10,1; 10,0 y 17,0 % con B = 0,5: el ojo cerrado es el efecto emulado. T y F la reproducen con |ΔEVM F − T| ≤ 0,011 puntos (Bessel; criterio 0,1).
- **Listo cuando:** la sección 2 corre con G-11.2b, `informe.html` está regenerado y el pytest completo pasa.

**D3.1g · Notebook 11: recursos contra la CD (fusión, CD en frecuencia + ISI en el tiempo, CD e ISI en el tiempo)** (sección 9 del notebook 11; `fir_cd_dsp`, `k_fir_e3`, `resources_e21`, `dsp_options` y `first_cd_above` en `utils_11.py`; test nuevo `studies/isi_cd/tests/test_d31g_utils11.py`; solo flotante; sin cambios en el núcleo ni en archivos compartidos; sin Vivado)
- **Pregunta:** la G-E4 del notebook 09 (DSP contra CD acumulada, con P = 48) llevada al escenario vigente: P = 12 muestras complejas por ciclo y por polarización, FFT de 16 carriles, 2 polarizaciones, XCZU48DR (decisión 38). **Estimación por fórmula y conteo, no síntesis.**
- **Opciones:** (1) fusión, CD + ISI en frecuencia con (128, 32) (A de D3.1): recursos de la CD sola de E21 / T-11.8 (T-E21d no tiene una fila "fusionadas"). (2) CD en frecuencia + ISI en el tiempo (B de D3.1): T-E21d, "CD + ISI separadas". (3) CD e ISI en el tiempo: la CD como FIR complejo simétrico con la fórmula (B) de E4, DSP = 2·P·⌈K/2⌉·3 con P = 12, más el bloque ISI de E21 (T-E21c). **K de cada CD:** de T-E3b del notebook 09 (S = 0). E3 se midió con el escenario vigente (60 GBd, 1,2 sps, 72 GS/s), así que no se recalculó. **Control:** con P = 12, los DSP del FIR son exactamente 1/4 de T-E4 (P = 48), en las 14 CD y con las dos tolerancias (assert en el notebook y en el test).
- **Resultados (T-11.9a, T-11.9b, G-11.9_dsp_vs_cd):**
  - Punto de diseño (200 ps/nm, NRMSE ≤ 1e-2; el hardware se dimensiona para la CD máxima del rango, decisión 35): 1 = 492 DSP (11,5 %), 28 251 LUT, 50 758 FF; 2 = 708 DSP (16,6 %), 46 770 LUT, 73 931 FF; 3 = 792 DSP (18,5 %; FIR K = 15: 576 DSP + ISI 216). La fusión ahorra 216 DSP (30,5 %) contra la 2 y 300 DSP (37,9 %) contra la 3. **LUT y FF de la 3 quedan vacíos:** E9 no calibra un FIR complejo para la CD y no se estimó de nuevo (como mínimo, las 18 519 LUT y 23 173 FF del bloque ISI).
  - Cruces, en la grilla de E3, con 1e-2: la 3 cuesta más que la 1 desde 25 ps/nm y más que la 2 desde 150 ps/nm. Con 1e-3 (referencia): desde 5 y desde 25 ps/nm. A 800 ps/nm la 3 pide 1656 DSP (38,8 %) con 1e-2 y 2376 (55,6 %) con 1e-3.
  - Alcance con NRMSE ≤ 1e-2 (T-11.3c): 2 hasta 570 ps/nm (CD sola con (128, 32)); 1 hasta 643 ps/nm en el peor perfil fusionado (Bessel 0,5), y 570 en el modo *CD sola*; 3 en toda la grilla (K = 39 a 800 ps/nm). Las tres cumplen en el rango nominal. (**Quitado en D3.1j**: el notebook ya no calcula el alcance; la observación (c) informa el error en el rango nominal.)
- **Para el equipo:** una línea con el ahorro de la fusión en el punto de diseño, sin decidir (la decisión 37 sigue como propuesta).
- **Listo cuando:** la sección 9 corre, `informe.html` está regenerado y el pytest completo pasa.

**D3.1h · Notebook 11: G-E9a con la configuración vigente (P = 12), separadas contra fusionadas** (sección 9b del notebook 11; `ge9a_groups` y `vigente_model` en `utils_11.py`; test nuevo `studies/isi_cd/tests/test_d31h_utils11.py`; solo flotante; sin cambios en el núcleo, en el notebook 09 ni en archivos compartidos; sin Vivado)
- **Qué es:** la G-E9a del notebook 09 (recursos de CD + ISI contra P: CD separada + ISI separada contra fusionadas, LUT y DSP, líneas del dispositivo y del criterio de diseño de 70 % LUT y 80 % DSP) con un grupo más a la izquierda: P = 12 (FFT de 16 carriles, vigente; decisión 38). P mantiene la definición de la G-E9a, que es la cantidad de muestras de entrada por ciclo y por polarización. **Estimación por conteo, no síntesis.**
- **Fuentes:** P = 48, 96 y 192 de `T-E9i_recursos_vigentes_vs_P.csv` (notebook 09, sin recalcular); P = 12 de E21 / T-11.9b (CD 492 DSP / 28 251 LUT, ISI 216 / 18 519, fusión 492 / 28 251).
- **Verificación:** el modelo de E16 / E21 (conteo D2.9, calibración D2.10) reproduce exactamente los cuatro grupos (assert en el notebook y en el test). **Diferencia de método, decidida por Wanda (2026-12-20):** con P = 12 la CD tiene 116 rotadores variables con ROM de 8 palabras, que E21 valúa con la pieza medida en D2.13 (9 LUT + 3 FF cada uno). Con el conteo D2.9 (2·W<sub>c</sub> = 24 LUT) la CD daría 29 991 LUT / 50 410 FF. Con P = 48, 96 y 192 no hay rotadores variables, así que el modelo vigente (D2.9 + D2.10 + D2.13) les da los valores de T-E9i. Se grafica 28 251, con una nota en la figura.
- **Resultados (G-11.9b_recursos_vs_P_vigente, T-11.9c):**
  - Con P = 12 la fusión ahorra 216 DSP y 18 519 LUT (el bloque ISI): DSP de 16,6 a 11,5 % y LUT de 11,0 a 6,6 % del dispositivo (5,1 y 4,4 puntos).
  - Con P = 12 las dos opciones quedan muy por debajo de los criterios de diseño. Con P = 96 las separadas no entran (106,7 % de DSP) y la fusión sí (66,3 % de DSP, 37,9 % de LUT); con P = 192 no entra ninguna (fusionadas 132,6 % de DSP).
- **Listo cuando:** la sección 9b corre, `informe.html` está regenerado y el pytest completo pasa.

**D3.1i · Notebook 11: por qué la fusión da menos error que la CD sola** (sección 3 del notebook 11, celda nueva después de la tabla b; tabla T-11.3b2; solo flotante; sin cambios en `utils_11.py`, en el núcleo ni en archivos compartidos)
- **Pregunta:** con (128, 32), a 200 ps/nm y B = 0,3·R<sub>s</sub>, la fusión da menos NRMSE que la CD sola con los tres perfiles (T-11.3b). ¿Por qué? ¿Pasa en todas las configuraciones?
- **Medición (T-11.3b2_error_por_banda):** espectro del error con (128, 32), 200 ps/nm y B = 0,3·R<sub>s</sub>, en las primeras 32 768 muestras de X e Y: % de la energía en 0–25, 25–33 y 33–36 GHz, error absoluto respecto de la CD sola, norma de la referencia y |H<sub>ISI</sub>| en 34,5 GHz.
- **Resultados:**
  - Con la CD sola, el 81,7 % de la energía del error cae en |f| > 33 GHz, donde la señal tiene el 0,003 % de la suya. Es la parte de h̄ con mayor retardo de grupo, que no entra en los V + 1 coeficientes.
  - La fusión multiplica H̄ por H<sub>ISI</sub>, que es pasa-bajos: |H<sub>ISI</sub>| en 34,5 GHz es 0,10–0,39. El error absoluto queda en 0,35 (gaussiano y Butterworth) y 0,82 (Bessel) veces el de la CD sola. La referencia con ISI tiene un 8–9 % más de norma, que explica una parte menor.
  - El error que queda con la fusión está sobre todo en banda (42–67 % en 0–25 GHz): es el error del perfil, que baja más lento que el de la CD al crecer L y V. La ventaja **no** vale en todas las configuraciones: Bessel da más error que la CD sola desde (256, 64), y Butterworth con (384, 192) y (512, 128). Con (128, 32) gana en los tres perfiles (assert en el notebook), y todos los casos cumplen 1e-2.
  - Se corrigió la observación de la sección 3, que decía que la fusión daba menos error "en todas las configuraciones".
- **Listo cuando:** la sección 3 corre con la nota, `informe.html` está regenerado y el pytest completo pasa.

**D3.1j · Notebook 11: sin el barrido de alcance en CD** (pedido de Wanda, 2026-12-26: el rango quedó fijo en 0 a 200 ps/nm, decisión 35; solo flotante; sin cambios en `utils_11.py`, en el núcleo ni en archivos compartidos)
- **Se quitó:** la medición (c) de la sección 3, que buscaba hasta qué CD cumple NRMSE ≤ 1e-2 cada configuración y perfil, junto con la CD máxima de `cd_os_check`. También se borró `T-11.3c_cd_maxima.csv`. La letra (d) de la pendiente y del ensanchamiento no cambia, para que T-11.3d y G-11.3 mantengan su nombre.
- **Lo que dependía del barrido:**
  - Observación de la sección 3: sale el ítem del alcance y de la excepción (64, 16) con Bessel 0,5.
  - Sección 9: T-11.9a pierde las columnas "1 cumple 1e-2" y "2 cumple 1e-2". En G-11.9, las opciones 1 y 2 son rectas en todo el eje ("no depende de la CD"), sin marca de alcance. La observación (c) ahora informa el error en el rango nominal: opción 1, peor 4,25e-3 (T-11.3a); opción 2, 2,51e-3 a 200 ps/nm (T-11.3b); opción 3, K = 15 a 200 ps/nm.
  - "Para el equipo": con (128, 32) la fusión cumple 1e-2 en todo el rango, sin la cifra de alcance.
- **Tiempo:** el barrido tardaba ~52 s (`meta.json` de D3.1h).
- **Listo cuando:** el notebook corre, `informe.html` está regenerado y el pytest completo pasa.

**D3.1k · Notebook 11: radix de la FFT del bloque fusionado** (pedido de Wanda, 2026-12-26; sección 10 del notebook 11; `fft_calls`, `shared_fft_outputs`, `radix_diff` y `radix_table` en `utils_11.py`; test nuevo `studies/isi_cd/tests/test_d31k_utils11.py`; solo flotante; sin cambios en el núcleo, en `emulador-fixed` ni en archivos compartidos; sin Vivado; no cambia ninguna decisión)
- **Pregunta:** ¿la comparación de radix de E17 y D2.13 (notebook 09) cambia si el bloque de la CD también aplica la ISI?
- **Misma FFT (asserts):** la CD sola y la fusión hacen las mismas FFT e IFFT (L = 128, V = 32, 16 carriles, 8 ciclos por bloque, DIF → ×H̄ → DIT). Con una sola DIF para los distintos H̄ salen las mismas salidas, bit a bit. Solo cambian el contenido de H̄ y su carga.
- **Flotante (T-11.10b):** el bloque fusionado con los grafos radix-2², radix-4 4·4·4·2 y radix-2 de `utils_09d` (Bessel B = 0,4·R<sub>s</sub> y Butterworth B = 0,5·R<sub>s</sub>, 0 y 200 ps/nm) difiere de `numpy.fft` en 2,1e-15 del RMS como máximo.
- **Lo que depende de la radix (T-11.10), leído de T-E17, T-E19 y T-E19a:** ninguna fila cambia con la fusión.
  - Radix-2² vigente: 492 DSP, 28 251 LUT y 50 758 FF. Radix-4 4·4·4·2: 420, 26 103 y 44 732. Radix-2: 636, 31 571 y 52 044.
  - Holgura de la mariposa a 375 MHz, medida: +1,765 ns (radix-2, W = 18) y +0,265 ns (radix-4, W = 17). A 184,32 MHz **no hay síntesis**; sumando la diferencia de período se estiman +4,52 y +3,02 ns.
  - Latencia: 58, 46 y 68 ciclos. T-E16a solo publica la primera; las otras salen de la misma función (`utils_09d.cd_count_mixed`).
- **Conclusión:** la radix-2² sigue vigente (decisión 38) y la radix-4 4·4·4·2 sigue como propuesta, con menos DSP, LUT, FF y latencia. La fusión no aporta argumentos a favor ni en contra de ninguna.
- **Pendiente de punto fijo:** el ruido de la FFT por radix con el H̄ fusionado (checklist).
- **Listo cuando:** la sección 10 corre, `informe.html` está regenerado y el pytest completo pasa.

**D3.5 · Notebook 12: anchos de palabra del bloque fusionado CD + ISI** (pedido de Wanda, 2027-01-02; `studies/isi_cd/notebooks/12_anchos_fusion.ipynb`, `utils_12.py` y `studies/isi_cd/tests/test_d35_utils12.py`; sin cambios en el núcleo, en `emulador-fixed` ni en archivos compartidos; sin Vivado; **no cambia ninguna decisión: las confirma Wanda**)
- **Pregunta:** ¿alcanzan W<sub>d</sub> = 17 y W<sub>c</sub> = 12 con H̄ = H<sub>CD</sub> · H<sub>ISI</sub>? ¿Qué formato necesita H̄? ¿Limita la interfaz Q1.15?
- **Medición:** SQNR a la salida Q1.15 contra el mismo overlap-save en flotante con la misma entrada en Q1.15. 100 casos (sin ISI y 9 perfiles × 10 CD), X e Y, 3 semillas, RMS 0,20. Criterio: ≥ 60 dB (decisión 27) y 0 saturaciones, contando también las tablas de H̄ y de twiddles.
- **H̄ necesita 2 bits enteros:** su componente máxima es 1,397. En `<18, 1>` (el formato del núcleo) la tabla satura **sin aviso** y la SQNR cae a 14,9 dB; en `<18, 2>` da 67,2 dB sin saturaciones.
- **17/12 cumple:** 67,2 dB en el peor caso, que es la CD sola a 200 ps/nm. El menor W<sub>d</sub> + W<sub>c</sub> que cumple es 16/11 (61,6 dB); el menor que además deja 6 dB de margen es 17/12. W<sub>d</sub> = 16 agrega un redondeo a la entrada que hoy el núcleo no admite.
- **Q1.15 no limita:** sola da 87,1 dB. El pico de salida es 0,934.
- **Costo (estimación por conteo):** un bit de W<sub>d</sub>, 1162 LUT y 2730 FF; un bit de W<sub>c</sub>, 219 LUT y 43 FF; ningún DSP. Con W<sub>h</sub> = 18, ×H̄ deja de entrar en 3 DSP desde W<sub>d</sub> = 19.
- **Radix-4 4·4·4·2** (modelo de estudio de `utils_09d`, no está en `emulador-fixed`): 67,2 dB, igual que la radix-2².
- **Resultados anteriores:** ninguno pasó el H̄ fusionado por punto fijo (E14 y el notebook 11 son en flotante; E9 a E17 y los tests usan la CD sola). No cambia ninguna conclusión. El criterio de 66 dB no figura en la guía ni en los documentos.
- **Propuesta para `emulador-fixed`, sin aplicar:** bits enteros de H̄ como parámetro y un error o aviso si la tabla satura (notebook 12, "Para el equipo").
- **Para confirmar (Wanda):** el formato de H̄ y si se mantiene 17/12.
- **Listo cuando:** el notebook corre, `informe.html` y las figuras de presentación están generados y el pytest completo pasa.

**D3.4 · Decisión 34 como regla de margen de pico** (decidida por Wanda, 2026-12-06; solo flotante; sin cambios en el núcleo ni en archivos compartidos)
- **Decisión:** la 42 fija el nivel de la interfaz (RMS 0,20 por componente a la entrada de cada bloque); la 34 pasa a ser regla de margen: pico por componente ≤ 0,95 a la salida de cada bloque, en todo su rango, con ese nivel a la entrada. Si un bloque no la cumple, se informa y se decide. El pico 0,95 de los tests de `emulador-fixed` queda como estímulo de estrés de la aritmética (solo cambiaron sus docstrings).
- **Verificación** (señal común X e Y, RMS 0,20, pico de entrada 0,5583; `ChromaticDispersion` (128, 32) e `ISI` en modo hardware; cascada con 200 ps/nm y con la esquina de mayor CD, en los dos órdenes, de la que se informa el peor):

| Grupo | Caso | Pico máx. por componente | Margen hasta 0,95 |
|---|---|---|---|
| CD sola | 0 ps/nm | 0,5583 | 4,62 dB |
| CD sola | 50 ps/nm | 0,6599 | 3,17 dB |
| CD sola | 100 ps/nm | 0,7468 | 2,09 dB |
| CD sola | 150 ps/nm | 0,7813 | 1,70 dB |
| CD sola | 200 ps/nm | 0,8563 | 0,90 dB |
| CD sola | esquina D = 18, S = 0,092, λ = 1565 nm | 0,8160 | 1,32 dB |
| CD sola | esquina D = 18, S = 0, λ = 1530 nm | 0,7956 | 1,54 dB |
| CD sola | esquina D = 17, S = 0,057, λ = 1550 nm | 0,7975 | 1,52 dB |
| CD sola | esquina D = 3,5, S = 0,092, λ = 1330 nm | 0,6017 | 3,97 dB |
| CD sola | esquina D = −3,5, S = 0,092, λ = 1285 nm | 0,6348 | 3,50 dB |
| CD sola | esquina D = 0, S = 0,092, λ = 1310 nm | 0,5584 | 4,62 dB |
| ISI sola | gaussiano B = 0,3·Rs | 0,5049 | 5,49 dB |
| ISI sola | gaussiano B = 0,4·Rs | 0,5384 | 4,93 dB |
| ISI sola | gaussiano B = 0,5·Rs | 0,5496 | 4,75 dB |
| ISI sola | Bessel B = 0,3·Rs | 0,4943 | 5,67 dB |
| ISI sola | Bessel B = 0,4·Rs | 0,5397 | 4,91 dB |
| ISI sola | Bessel B = 0,5·Rs | 0,5521 | 4,71 dB |
| ISI sola | Butterworth B = 0,3·Rs | 0,5098 | 5,41 dB |
| ISI sola | Butterworth B = 0,4·Rs | 0,5353 | 4,98 dB |
| ISI sola | Butterworth B = 0,5·Rs | 0,5766 | 4,34 dB |
| CD + ISI | gaussiano B = 0,3·Rs, 200 ps/nm; peor orden ISI→CD | 0,8795 | 0,67 dB |
| CD + ISI | gaussiano B = 0,4·Rs, 200 ps/nm; peor orden ISI→CD | 0,8876 | 0,59 dB |
| CD + ISI | gaussiano B = 0,5·Rs, 200 ps/nm; peor orden ISI→CD | 0,8829 | 0,64 dB |
| CD + ISI | Bessel B = 0,3·Rs, 200 ps/nm; peor orden ISI→CD | 0,8961 | 0,51 dB |
| CD + ISI | Bessel B = 0,4·Rs, 200 ps/nm; peor orden ISI→CD | 0,8880 | 0,59 dB |
| CD + ISI | Bessel B = 0,5·Rs, 200 ps/nm; peor orden ISI→CD | 0,9224 | 0,26 dB |
| CD + ISI | Butterworth B = 0,3·Rs, 200 ps/nm; peor orden CD→ISI | 0,8643 | 0,82 dB |
| CD + ISI | Butterworth B = 0,4·Rs, 200 ps/nm; peor orden ISI→CD | 0,9012 | 0,46 dB |
| CD + ISI | Butterworth B = 0,5·Rs, 200 ps/nm; peor orden ISI→CD | 0,9345 | 0,14 dB |
| CD + ISI | gaussiano B = 0,3·Rs, esquina de mayor CD (183,5 ps/nm); peor orden ISI→CD | 0,8548 | 0,92 dB |
| CD + ISI | gaussiano B = 0,4·Rs, esquina de mayor CD (183,5 ps/nm); peor orden ISI→CD | 0,8554 | 0,91 dB |
| CD + ISI | gaussiano B = 0,5·Rs, esquina de mayor CD (183,5 ps/nm); peor orden ISI→CD | 0,8470 | 1,00 dB |
| CD + ISI | Bessel B = 0,3·Rs, esquina de mayor CD (183,5 ps/nm); peor orden ISI→CD | 0,8729 | 0,74 dB |
| CD + ISI | Bessel B = 0,4·Rs, esquina de mayor CD (183,5 ps/nm); peor orden ISI→CD | 0,8589 | 0,88 dB |
| CD + ISI | Bessel B = 0,5·Rs, esquina de mayor CD (183,5 ps/nm); peor orden ISI→CD | 0,8866 | 0,60 dB |
| CD + ISI | Butterworth B = 0,3·Rs, esquina de mayor CD (183,5 ps/nm); peor orden CD→ISI | 0,8578 | 0,89 dB |
| CD + ISI | Butterworth B = 0,4·Rs, esquina de mayor CD (183,5 ps/nm); peor orden CD→ISI | 0,8830 | 0,64 dB |
| CD + ISI | Butterworth B = 0,5·Rs, esquina de mayor CD (183,5 ps/nm); peor orden ISI→CD | 0,8997 | 0,47 dB |

- **Resultado:** todos los casos cumplen. El peor es ISI → CD con Butterworth B = 0,5·Rs y 200 ps/nm: pico 0,9345, margen 0,14 dB. Los dos órdenes de la cascada difieren en menos de 0,001.
- **Test:** `studies/isi_cd/tests/test_d34_peak_margin.py` (39 casos, cota 0,95, y el peor caso fijado en 0,9345).
- **Para comunicar al equipo:** cada bloque (AWGN, PMD, fase, timing) tiene que verificar la regla de margen.
- **Listo cuando:** la tabla está en la guía, el test pasa y el pytest completo pasa.

**D3.2k · E20.4 y E20.7: EVM sin compensador** (pedido de Wanda, 2026-12-08; decisión 43, criterio 4; notebook 10, `utils_10.py`; sin cambios en el núcleo)
- **Motivo:** el emulador no tiene compensador. La EVM compensada de la CD ideal era back-to-back por construcción (H·H* = 1), así que esa fila no medía nada.
- **Cambio:** el criterio 4 pasa a |EVM (L, V) − EVM CD ideal| ≤ 0,1 puntos, las dos sin compensar, semilla por semilla. `utils_10.evm_pair` se reemplaza por `utils_10.evm`; E20.7 ya no tiene la fila compensada en G-E20f. El notebook 11 sigue usando la EVM compensada (sin cambios).
- **Tabla resumen de E20.4:** EVM con 6 decimales y Δ en notación científica, para que se vea la variación entre (L, V).
- **Resultado:** a 200 ps/nm, EVM 85,367124 % con la CD ideal y 85,367535 % con (128, 32) (+4,1e-4 puntos); entre las 7 (L, V) va de 85,367049 a 85,370360 %. La mayor diferencia es la de (64, 16), +6,2e-3 puntos. Las 7 (L, V) cumplen; (64, 16) pasa a ser equivalente (antes fallaba solo por la EVM compensada) y queda al borde por NRMSE (9,98e-3).
- **Observación:** sin compensar, el error del overlap-save se suma en cuadratura a una EVM de 85 % (≈ NRMSE²/(2·EVM) ≈ 4e-4 puntos): la EVM no discrimina entre (L, V); el NRMSE sí.
- **Test:** `test_d32g_criteria_128_32_at_200` compara la EVM con la de la CD ideal y verifica que `evm_pair` ya no existe.

**D3.2j · Notebook 10 como fuente; utils de punto fijo documentadas** (sin cambios en el núcleo ni en los tests)
- **Notebook 10:** desde ahora se edita directamente, como el 08 y el 09. El generador con que se armó hasta D3.2i (fuera del repositorio) no se versiona. Anotado en `studies/isi_cd/README.md`.
- **`utils_10.fixed_out`, `radix_fixed` y `golden_fixed`:** el notebook ya no las usa (D3.2i). Se conservan con un docstring que lo dice:
  - `fixed_out` y `golden_fixed` respaldan el test de la decisión 42 (`test_golden_fixed_aligned_full_length_and_no_saturation_at_rms020`: RMS 0,20 sin saturar a 200 ps/nm, SQNR ≥ 60 dB);
  - `radix_fixed` no la llama ningún test; reproduce la evidencia de E20.6 (commit `b871920`).
- **Pendiente:** moverlas a `emulador-fixed` cuando empiece la etapa de punto fijo (casilla en §4).

**D3.2i · Notebook 10 sin punto fijo** (pedido de Wanda, 2026-12-06; sin cambios en el núcleo)
- **Se quitó del notebook 10:**
  - E20.1: el NRMSE de (128, 32) en punto fijo (17, 12) con RMS 0,20 y 0,25 (filas de la tabla, observación, líneas comentadas de G-E20a y `T-E20a_nrmse_fijo_128_32.csv`);
  - E20.6: la SQNR y las saturaciones de cada radix en punto fijo (`T-E20f_radix.csv` queda con las columnas en flotante);
  - E20.7: la réplica bit a bit (SQNR, EVM, saturaciones con la señal común, columna de la constelación). Pasan a `T-E20h_bloque_golden.csv` y `G-E20f_constelacion_bloque_golden`; se borraron `T-E20h_bloque_golden_flotante_fijo.csv`, `T-E20h_saturaciones_senal_comun.csv` y `G-E20f_constelacion_bloque_golden_fijo`.
- **Se mantiene:** E21 (recursos de la configuración (17, 12): es costo de hardware, no un análisis numérico en punto fijo). `utils_10` conserva `fixed_out`, `radix_fixed` y `golden_fixed`, que prueban sus tests (`test_golden_fixed_aligned_full_length_and_no_saturation_at_rms020`).
- **Dónde quedó el punto fijo:** notebook 09 (E16), `emulador-fixed` y sus tests; los resultados quitados, en el commit `b871920`. La evidencia de la decisión 42 apunta ahí.
- **Verificación:** las tablas en flotante no cambian (|Δ| < 1e-12; el radix, ruido de 1e-15).
- **Listo cuando:** el notebook 10 corre sin punto fijo, `informe.html` está regenerado y el pytest completo pasa.

**D3.2h · Overlap-save común: los estudios usan el del golden** (notebooks 09 y 10; sin cambios en el núcleo)
- **Por qué había dos:** el notebook 09 (D2.1, 2026-11-22) escribió `utils_09.os_hbar` y `os_apply` porque entonces `cd_hbar` fijaba V = L/2. Desde D3.0 (2026-12-05) `cd_hbar` acepta V, y `cd_overlap_save` siempre aceptó cualquier V par con 0 < V < L. Solo el bloque `ChromaticDispersion` restringe a las (L, V) del hardware (`cd_os_check`).
- **Cambio:**
  - `utils_09.os_apply` es `emulador.cd.cd_overlap_save`;
  - `utils_09.os_hbar` y `utils_10.hbar` llaman a `cd_hbar(L − V, …, V=V)`;
  - `utils_10.H_cd` queda, porque evalúa H_CD en frecuencias arbitrarias (respuesta efectiva de E20.2);
  - los usuarios de `os_apply` (`utils_09b`, `utils_09c`, `utils_10`) no cambian.
- **Tests:** nuevo `test_os_common_d32h.py` (igualdad bit a bit con el golden en las 7 (L, V) de E20); los de equivalencia existentes pasan sin cambios.
- **Listo cuando:** los notebooks 09 y 10 dan los mismos CSV que antes (salvo ruido de redondeo) y el pytest completo pasa.

**D3.3 · Nivel RMS común 0,20** (decisión 42; sin archivos compartidos)
- **Medición previa** (relación con la decisión 34, con la señal común):
  - con RMS 0,20, pico 0,558 a la entrada y 0,856 a la salida de la CD a 200 ps/nm, sin saturación;
  - con pico 0,95 a la entrada, RMS 0,340 y pico 1,457 a la salida, con 691 saturaciones en el DAC y SQNR de 38,2 dB.
  - La decisión 34 no se tocó: queda en conflicto con la 42 (detalle en la fila 42). Resuelto en D3.4.
- **Código:** `utils_08.RMS_TARGET` pasa de 0,25 a 0,20. Es el único valor por defecto; el golden, `emulador-fixed` y los archivos compartidos no tienen uno.
- **Tests (aprobados por Wanda):**
  - `test_cd_decision38._pol` pasa a RMS 0,20;
  - `test_isi_d30b_notebooks.test_fixed_hw_no_saturation_and_sqnr` usa 0,20 por defecto y 0,25 como caso explícito.
  - Sin cambios: `test_isi_fixed_d30b`, el radix de `test_e20_utils10` y los tests con pico 0,95.
- **Notebooks 08, 09 y 10 regenerados.** Comparación de todos los CSV contra los anteriores (|Δ| < 1e-12 se toma como ruido):
  - **en flotante no cambia nada** (09 y 10 completos, y T2, T3, T5, T6 y T7 del 08);
  - los estudios de punto fijo del 09 y el 10 ya usaban RMS explícitos (0,20 y 0,25) y tampoco cambian.
- **Tablas de punto fijo del 08 que cambian:**
  - picos, RMS y cotas: × 0,8 (`senal_comun_canales`, T1, T1b, T5b);
  - **T1:** la CD ya no satura a 20 y 80 km (antes 17 y 15 muestras); a 120 km satura en 2 muestras, antes 24, y la SQNR pasa de 41,6 a 52,8 dB. En `T1_resumen`, 4 muestras saturadas en 2 casos, antes 112 en 6;
  - **T1b:** de 12 a 20 km ya no satura (antes 2 a 17 muestras, 52,4 a 59,3 dB); ahora 87,1 dB;
  - **SQNR de Q1.15 sin saturar:** 89,0 → 87,1 dB (entrada, CD e ISI);
  - **T4:** la SQNR baja hasta 2,0 dB. El FIR K = 7 con bx = 8 y bh = 5 queda en 59,999 dB;
  - **T5b:** la cota pide 2 bits enteros en 4 de 36 casos (antes 24); el pico real sigue pidiendo 1 bit.
  - Los textos del 08 se actualizaron con los números nuevos.
- **Para comunicar al equipo:** RMS 0,20 en lugar de 0,25; desde D3.4, la decisión 34 reformulada como regla de margen (pico ≤ 0,95 a la salida de cada bloque con RMS 0,20 a la entrada): cada bloque (AWGN, PMD, fase, timing) tiene que verificarla.
- **Listo cuando:** el pytest completo pasa y los CSV en flotante no cambian.

**D3.2e · Entorno reproducible para los notebooks en las dos máquinas** (decisión 41; `env/` del golden; kernel de los notebooks; sin archivos compartidos)
- **Causa de los errores al cambiar de máquina:** los notebooks pedían el kernel `python3`. Fuera del `.venv` (VS Code, un Jupyter del sistema) eso es el Python del sistema, sin numpy ni `emulador`, y en Ubuntu 24.04 `pip install` ahí está bloqueado ("externally-managed-environment"): las librerías "no se instalan".
- **Cambio:** `env/requirements-lock.txt` (107 paquetes con versión exacta, de `pip freeze --exclude-editable` en la lenovo; mismas versiones que la asus según CLAUDE.md), `env/setup_env.sh` (idempotente: `.venv`, lock, paquetes propios editables, kernel `emulador-golden`, nbstripout, verificación), `env/check_env.py` y `env/README.md`. Kernel `emulador-golden` en los notebooks 00 a 04, 08 y 09 (nbstripout conserva el `kernelspec`).
- **Verificado en la lenovo:** `setup_env.sh` y `check_env.py` dan "Entorno OK"; el lock se instala desde cero en un venv nuevo de Python 3.12 en 35 s (numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2); `nbconvert --execute` del 00 usa el kernel `emulador-golden`. **En la asus:** `setup_env.sh` corrido el 2026-12-08 (`check_env.py`: "Entorno OK"; el aviso de los kernels de Jupyter venía de otro venv, en la raíz del repo, primero en el `PATH`).
- **Listo cuando:** `check_env.py` da OK en las dos máquinas.

## 4. Checklist

Cada casilla es una tarea atómica: un commit y un push (ver §3.0). Se marca en el mismo commit que la completa.

**Base común**
- [x] P0.a · Entorno y línea de base en ASUS
- [x] P0.b · Entorno y línea de base en LENOVO
- [x] P0.c · Extra `notebooks` en `pyproject.toml` + `nbstripout --install` (ASUS)
- [x] P0.d · `pip install -e ".[dev,notebooks]"` + `nbstripout --install` en LENOVO (no requiere commit)
- [x] P1.1 · `config.py` (`C`, `D_si`, `S_si`, `Scenario`, `HardwareParams`) + `tests/test_config.py`
- [x] P1.2 · Notebook `00_escenario_y_convenciones` (primera parte)
- [x] P2.1 · `metrics.py`: `nrmse`, `group_delay` + tests
- [x] P2.2 · `metrics.py`: `evm_opt`, `snr_eq_db`, `rms_width` + tests
- [x] P2.3 · `metrics.py`: `peak_distortion`, `isi_power_ratio`, `symbol_rate_response` + tests
- [x] P3.1 · `stimuli/prbs.py` (PRBS-15/31) + tests
- [x] P3.2 · `stimuli/mapper.py` (Gray PAM4/QAM16) + tests
- [x] P3.3 · `stimuli/pulse.py`, `CommSignal`, `comm_signal` + tests
- [x] P3.4 · `stimuli/test_signals.py` (impulso, pulso gaussiano, tono) + tests
- [x] P4.1 · `rx.py` (`matched_filter`, `recover`) + tests (back-to-back, retardo, fase)
- [x] P4.2 · `plots.py` + `style.mplstyle`
- [x] P4.3 · Notebook `01_estimulos`

**Partes A y B, intercaladas** (decisión 17 de §1: A = ISI, B = CD)

*Hito 1 · Bloque ISI con taps y física de la CD*
- [x] A1.1 · `isi/fir.py` (`isi_apply`, `isi_apply_stream`) + tests
- [x] A1.2 · Bloque `ISI` con taps (`delay_samples`, `process`, `process_hw`, `coefficients`) + tests + `run_block`
- [x] B1.1 · `cd/physics.py`: `betas`, `cd_transfer` + tests de signo, pasa-todo y composición
- [x] B1.2 · Tests de pendiente del retardo de grupo y parábola con β₃
- [x] B1.3 · `cd_R`, `cd_N` + tests de tabla
- [x] B1.4 · `savory_taps`, `cd_summary` + tests (`savory_taps` eliminado después, decisión 24)

*Hito 2 · Perfiles de ISI y referencia ideal de la CD*
- [x] A2.1 · `isi/profiles.py`: `normalize_energy`, `echo`, `K_rule` + tests
- [x] A2.2 · `isi/profiles.py`: `gaussian`, `energy_captured` + tests
- [x] A2.3 · `isi/profiles.py`: `measured`; perfiles echo/gaussian/measured en el bloque + tests
- [x] B2.1 · `cd/reference.py` + tests de identidad, energía y reversibilidad
- [x] B2.2 · Test del pulso gaussiano
- [x] B2.3 · Notebook `03_cd_modelo_fisico`

*Hito 3 · Perfiles analógicos, CD corta y bloque `ChromaticDispersion`*
- [x] A3.1 · `isi/profiles.py`: `analog` (Bessel/Butterworth) + tests de −3 dB y energía
- [x] A3.2 · Tests de fidelidad contra el prototipo analógico
- [x] A3.3 · Perfiles bessel/butter en el bloque + regresión del perfil principal (`tests/data/`)
- [x] A4.1 · Perfil `cd_short` (requiere B1.4) + tests (eliminado después, decisión 24)
- [x] B3.1 · `cd/overlap_save.py` (`cd_hbar`, `cd_overlap_save`) + test contra la referencia
- [x] B3.2 · Bloque `ChromaticDispersion` (docstring corregido, `fs=64e9`) + tests + `run_block`

*Hito 4 · Caracterización de la ISI y alcance del overlap-save*
- [x] A5.1 · Test de SNR equivalente contra la Tabla 4 del PDF
- [x] A5.2 · Notebook `02_isi_generica`
- [x] B4.1 · Tests del residuo de β₃ (Tabla 17 del PDF)
- [x] B4.2 · Notebook `04_cd_overlap_save` (Figs. 9 y 10, hardware)

*Hito 5 · Cierre en flotante de la CD* (último paso en punto flotante; después sigue el punto fijo)
- [x] B5.1 · Registrar la decisión del equipo: N ∈ {512, 2048}, N<sub>max</sub> = 2048 (decisión 30; ajusta 5 y 7)
- [x] B5.2 · Aplicar la decisión 30 (N<sub>CD</sub> de síntesis) en `cd_N`, `HardwareParams` y el bloque + tests; notebooks 00, 03, 04, 07 y `entregas/07`; decisión 27 con criterios absolutos
- [x] B5.3 · (opcional, antes de C4) `Scenario` y `comm_signal` con sps racional (1,2 sps)
- [x] B5.4 · `Scenario` con sps racional en [1, 16] (denominador ≤ 16), `sps_num`/`sps_den`, fs exacto; `rx` con `resample_poly`; `eye` y `symbol_rate_response` solo sps entero

*Escenario común del equipo (documento del 21/11/2026)*
- [x] D1.1 · Notebook `08_escenario_60gbd_1p2sps`: rango en Q1.15, CD a distancias cortas, ISI a 1,2 sps y recursos por fórmula (sin decidir)
- [x] D1.2 · Notebook 08: ISI con MC pesado por |H<sub>RRC</sub>|² (e), acumulador de la ISI (T5b) y CD entre 10 y 20 km (T1b)
- [x] D2.1 · Notebook `09_evidencias_cd_isi_72gsps`: evidencias de CD (0 a 800 ps/nm) e ISI a 72 GS/s, con resumen de decisiones propuestas (E8) e `informe.html`
- [x] D2.2 · Notebook 09: referencias de E1, modelo de recursos E9 (conteo + calibración con síntesis), rango de parámetros de la CD E10 (decisión 35, propuesta) y `Scenario` con bandas O y C
- [x] D2.3 · Notebook 09: variante de la CD con los rotadores constantes generales en DSP (T-E9 variante), calibrada con `rot_const_dsp` en Vivado
- [x] D2.4 · Notebook 09, E11: barrido de la tolerancia del modelo (1e-2 a 5e-2), CD con (128, 32) y T-E11; 1e-2 como tolerancia propuesta (Jiang et al. 2026), no criterio de aceptación
- [x] D2.5 · Guía §1: rango de la CD 0 a 200 ps/nm y overlap-save (128, 32) decididos con el equipo (filas 35 y 36), fusión CD + ISI propuesta (fila 37); notebook 09, E12 (esquinas de 10 km con (128, 32))
- [x] D2.6 · Guía: tolerancia 1e-2 adoptada, objetivo 1e-3 descartado (decisión 27); paso a golden flotante y punto fijo como pendiente
- [x] D2.7 · Guía: criterio de punto fijo expresado como SQNR ≥ 60 dB del documento común (decisión 27, ISI y CD)
- [x] D2.8 · Notebook 09: E13, comparación de descomposiciones radix-2^k para L = 128 con 64 carriles (estudio, sin cambiar la decisión 36)
- [x] D2.9 · Guía: conteo de la CD corregido (1776 DSP) y reserva 2³·2⁴ en la decisión 36; notebook 09: T-E11c corregido y E14 (P = 96, ISI separada o fusionada)
- [x] D2.10 · Caracterización: rotador W8 a (17, 12) y 375 MHz (constante cierra con +0,015 ns; con multiplexor no cierra, registro intermedio); estimaciones del notebook 09 actualizadas
- [x] D2.11 · Notebook 09: figuras y tablas actualizadas al contexto vigente (auditoría; G-E9a, G-E4, G-E3d, G-E3a, G-E12a y T-E8 regeneradas); fusión con P = 48
- [x] D2.12 · Notebook 09: E16 (FFT de 16 carriles; recomendada (128, 32) con P = 12), E17 (comparación de radix) y E18 (sobremuestreo: 1,2 sps alcanza con B ≤ 0,5·Rs); estudios, sin cambiar decisiones
- [x] D2.13 · Caracterización: rotador variable con ROM (8 y 24 palabras) y mariposa radix-4 a (17, 12); E16 y E17 actualizados (radix-4 4·4·4·2 mejor que radix-2²: propuesta, sin cambiar la decisión 36)
- [x] D3.0 · Decisión 38 (equipo, 05/12/2026): interfaz de 12 por ciclo, (128, 32) con FFT de 16 carriles, reloj de 184,32 MHz; núcleo de la CD en flotante y bit a bit con (128, 32) y (17, 12) por defecto, test contra el notebook 09; revisión de la ISI (sin cambios)
- [x] D3.0b · ISI del golden a la propuesta: 4 FIR reales, K = 12, criterio (e), B de 0,3 a 0,5·R<sub>s</sub>; punto fijo con h real y acumulador de 2 bits enteros
- [x] D3.0c · ISI: modo hardware a 1,2 sps (perfiles diseñados desde B; bloque por defecto a 60 GBd y 1,2 sps) y peso fuera de banda opcional en exploración
- [x] D3.1x · Desempate determinista del criterio (e): en un empate (gaussiano con K par) gana la primera posición; mismos taps en las dos máquinas
- [x] D3.2a · Orden del repositorio: golden en flotante, modelo bit a bit (`emulador-fixed`), estudios (`studies/isi_cd/`) y decisiones anteriores (`archive/isi_cd/`, con `INDICE.md`); notebooks 00, 02, 03 y 04 actualizados; guía de lectura en el 09; decisiones 14 (confirmada), 39 y 40
- [x] D3.2b · E20: ¿la CD emulada es la misma al cambiar (L, V) y el radix? (notebook 10; criterios originales superados por D3.2g)
- [x] D3.2c · E21: desglose de recursos de la configuración decidida (notebook 10; suma 492 DSP / 28 251 LUT / 50 758 FF en la CD y 216 DSP en la ISI)
- [ ] D3.2d · Especificación de la arquitectura vigente (reemplaza la archivada)
- [x] D3.3 · Nivel RMS común 0,20 (decisión 42; la 34 queda en conflicto, sin cambiar)
- [x] D3.4 · Decisión 34 como regla de margen de pico (≤ 0,95 a la salida con RMS 0,20 a la entrada); peor caso 0,9345 (ISI Butterworth B = 0,5 y CD 200 ps/nm)
- [x] D3.1 · Notebook 11: ISI en frecuencia contra FIR en el tiempo y fusión CD + ISI (evidencia para la decisión 37, sin decidir)
- [x] D3.1b · Notebook 11: efecto de cada modo del bloque fusionado (sección 6b; EVM a ≤ 0,021 puntos de la referencia ideal; CD + ISI compensada = ISI sola)
- [x] D3.1c · Notebook 11: G-11.1: filtro aplicado y respuesta al impulso, T contra F (NRMSE de los 9 perfiles; el error de F es la variación periódica del overlap-save)
- [x] D3.1d · G-11.1: respuesta al impulso en dB y alineada en el pico (colas visibles; energía fuera de los 33 lags en cada panel)
- [x] D3.1e · Notebook 11: constelación y ojo con B = 0,3·Rs (G-11.2b; el ojo cerrado es el efecto emulado; |ΔEVM F − T| ≤ 0,011 puntos)
- [x] D3.1f · G-11.2b sin la diferencia de las salidas (fila y tabla T-11.2b quitadas)
- [x] D3.1g · Notebook 11: recursos contra la CD (sección 9, G-11.9, T-11.9a/b; estimación): a 200 ps/nm, fusión 492 DSP, CD en frecuencia + ISI en el tiempo 708, CD e ISI en el tiempo 792
- [x] D3.1h · Notebook 11: G-E9a con la configuración vigente (sección 9b, G-11.9b, T-11.9c; estimación): con P = 12 la fusión ahorra 216 DSP y 18 519 LUT, y las dos opciones quedan muy por debajo de los criterios de diseño
- [x] D3.1i · Notebook 11: por qué la fusión da menos error que la CD sola (nota en la sección 3, T-11.3b2): el 82 % del error de la CD sola está fuera de banda y la ISI lo atenúa; con (128, 32) gana en los tres perfiles, pero no en todas las configuraciones
- [x] D3.1j · Notebook 11: sin el barrido de alcance en CD (sección 3c, T-11.3c); la sección 9 informa el error en el rango nominal de 0 a 200 ps/nm
- [x] D3.1k · Notebook 11: radix de la FFT del bloque fusionado (sección 10, T-11.10, T-11.10b): la fusión usa la misma FFT y no cambia la comparación de E17; sigue radix-2² (decisión 38), con radix-4 4·4·4·2 como propuesta
- [x] D3.1l · Notebook 11, "Para el equipo": W<sub>c</sub> = 12 es el ancho de los rotadores y H̄ tiene el suyo (W<sub>h</sub> = 18); ninguno está verificado con el H̄ fusionado
- [x] D3.5 · Notebook 12: anchos de palabra del bloque fusionado: 17/12 cumple (67,2 dB) y H̄ necesita 2 bits enteros, `<18, 2>` (con `<18, 1>`, 14,9 dB); falta confirmar las decisiones
- [ ] Etapa de punto fijo: mover `fixed_out`, `radix_fixed` y `golden_fixed` de `studies/isi_cd/notebooks/utils_10.py` a `emulador-fixed` (con el test de la decisión 42)
- [ ] Etapa de punto fijo: ruido de cuantización de la FFT por radix (dónde redondea cada una) contra la atenuación que suma la ISI en H̄; verificar W<sub>c</sub> = 12 (rotadores) y el ancho de H̄ (W<sub>h</sub> = 18 en `CdFixedConfig`) con el H̄ fusionado (D3.1k) — medido en D3.5; falta que Wanda confirme las decisiones
- [x] D3.2k · E20.4 y E20.7 sin compensador: EVM contra la CD ideal (criterio 4 de la decisión 43), tabla con 6 decimales; las 7 (L, V) son equivalentes
- [x] D3.2j · Notebook 10 como fuente (se edita directamente); utils de punto fijo de `utils_10` documentadas
- [x] D3.2i · Notebook 10 sin punto fijo (E20.1, E20.6 y E20.7 solo en flotante)
- [x] D3.2h · Overlap-save común: los estudios (09, 10) usan `cd_hbar` y `cd_overlap_save` del golden
- [x] D3.2g · E20: criterios de CD equivalente (decisión 43): NRMSE, pendiente de τ, ensanchamiento promedio y EVM; (128, 32) es equivalente
- [x] D3.2f · E20.7: constelación a la salida de `ChromaticDispersion` (128, 32) y de su réplica bit a bit (17, 12) contra la CD ideal
- [x] D3.2e · Entorno reproducible para los notebooks: versiones exactas (`env/requirements-lock.txt`), `env/setup_env.sh`, `env/check_env.py` y kernel `emulador-golden` en los notebooks (`setup_env.sh` corrido en la asus el 2026-12-08)

**Por hacer** (P decidido en la 38; RMS común y carga de parámetros siguen pendientes del equipo)
- [ ] a · Pasar las decisiones 35 y 36 al núcleo del golden en flotante: `cd_overlap_save` y `cd_fft.py` con V = L/4, (L, V) = (128, 32) y validación de CD efectiva \|D\|·z·(λ/1550 nm)² ≤ 200 ps/nm. **(L, V) = (128, 32) y V = L/4: hechos en D3.0; falta la validación de la CD efectiva.**
- [x] b · Pasar el diseño de la ISI al golden: perfiles con m = 4, B de 0,3 a 0,5·R<sub>s</sub> con 0,4 por defecto, criterio (e) (MC pesado por \|H<sub>RRC</sub>\|²), K = 12. **Hecho en D3.0b.**
- [ ] c · Después, el punto fijo completo (W<sub>d</sub> = 17, W<sub>c</sub> = 12, acumulador de la ISI con 2 bits enteros) y los vectores de prueba.

**Cuantización y exportación**
- [x] C1.1 · Confirmar RFSoC, P, f<sub>clk</sub> y N<sub>max</sub>; actualizar `HardwareParams` y la fila 7 de §1 (dispositivo sin confirmar: queda parametrizado, decisión 7)
- [x] C2.1 · Definir la convención Qm.n (fila nueva en §1): decisiones 25 a 28
- [x] C2.1b · Registrar la arquitectura de la FFT (decisión 31) y los anchos de partida de la CD y de la ISI (decisión 32); 14 y 28 como propuesta pendiente del equipo
- [x] C2.2 · `quantization.py` (`quantize`, `to_int` con (W, I)) + tests
- [x] C3.0 · Test cruzado: `quantize`/`to_int` (Python) contra `ac_fixed` de HALCON, mismos enteros para las mismas entradas (decisión 33)
- [x] C3.1 · Exploración de bits de la ISI (notebook `05_cuantizacion`)
- [x] C3.2 · Exploración de bits de la CD
- [x] C4.0 · Registrar el origen de los vectores (decisión 33) y completar 30 a 32 con el PDF de arquitectura actualizado
- [ ] C4.1 · `export.py` + tests
- [ ] C4.2 · `scripts/export_vectors.py` con casos predefinidos
- [ ] C4.3 · Notebook `06_vectores_rtl`

**Coordinación con el equipo**
- [x] Comunicar la convención de signo positiva a la tesis de CDC (confirmado 2026-10-24: el CDC compensa con H*)
- [ ] PR al equipo: extensión de `Block` (decisión 9)
- [ ] PR al equipo: extra `notebooks` (decisión 11), `package-data` de `style.mplstyle` y módulo `stimuli/` (decisión 10)
- [ ] PR al equipo: estado de los bloques 01 y 03 en el README

---

## 5. Puntos de integración con el equipo

Todo lo que sigue toca código o configuración compartidos: requiere acuerdo o PR hacia `main`.

| Punto | Qué se toca | Cómo se maneja |
|---|---|---|
| Interfaz `Block` | `emulador/common.py`: agregar `delay_samples`, `coefficients()` y `process_hw()` con valores por defecto neutros | Decisión 9 de §1. Hasta aceptarse, se define solo en ISI y CD |
| Contrato por defecto | `tests/test_contract.py` | No se modifica. ISI y CD lo cumplen con bypass y z = 0 |
| Utilidades nuevas | `emulador/config.py` (`Scenario`), `metrics.py`, `stimuli/`, `rx.py`, `plots.py` | Archivos nuevos que otros bloques pueden usar (AWGN, ruido de fase y PMD también necesitan f<sub>s</sub>). Avisar al crearlos |
| Señal de prueba | `common.gen_signal` (β = 0,2, no Gray, sin PRBS) contra `stimuli/` (β = 0,1, Gray, PRBS) | No tocar `gen_signal`; proponer a futuro una sola fuente de estímulos |
| Dependencias | `pyproject.toml`: extra `notebooks` (`jupyterlab`, `ipykernel`, `jupytext`, `nbstripout`, `nbconvert`) | Decisión 11 de §1; PR |
| Documentación | `README.md` del paquete: tabla de estado, "Convenciones abiertas" (signo de la CD ya decidido) | PR al cerrar A5 y B4 |
| Definición de SNR | Bloque AWGN (otra persona) | La normalización Σ\|h\|² = 1 de la ISI supone potencia conservada; coordinar |
| Tesis de CDC | Signo de H<sub>CD</sub> | Confirmado (2026-10-24): su filtro usa la conjugada |
| Punto fijo | `models/fixed_point/emulador-real/` | Decidir con el equipo si el modelo bit a bit vive ahí (§6) |
| Verificación | `verification/` consume `outputs/vectores/` | Acordar el formato de `meta.json` y `.hex` |

---

## 6. Riesgos y decisiones abiertas

| Tema | Riesgo o pregunta | Propuesta | Estado |
|---|---|---|---|
| Modelo de RFSoC, P, f<sub>clk</sub>, N<sub>CD</sub> | Bloqueaba C3 (réplica radix-2²) y la exportación bit a bit | ZCU208 (decisión 7), N<sub>CD</sub> ∈ {512, 2048} (decisión 30) y arquitectura de la FFT decidida (decisión 31). **Decisión 38:** opción A, 12 muestras por ciclo y por polarización, FFT de 16 carriles, (L, V) = (128, 32) y 184,32 MHz | cerrada (decisión 38) |
| Alcance de N<sub>CD</sub> en escenarios rápidos | A 200 GSa/s y 1000 km, R ≈ 5450 > 2048; a 120 GSa/s, N<sub>CD</sub> = 2048 alcanza solo 1043,9 km (2000 km pediría N = 4096) | N<sub>CD</sub> ∈ {512, 2048} (decisión 30); `cd_N` falla explícitamente si R > N<sub>CD</sub> | aceptado (límite conocido) |
| Criterio de la decisión 27 con N = 2048 | Con N mucho mayor que R el error del método baja mucho; 1/10 de él puede quedar por debajo de lo que permiten el ADC y el DAC de 14 bits | Criterios absolutos (decisión 27, B5.2): NRMSE total ≤ 1e-2 (tolerancia adoptada, Jiang et al. 2026; 1e-3 descartado como objetivo, solo referencia) y error de punto fijo con SQNR ≥ 60 dB contra el flotante (documento común; antes, error interno ≤ ½ del error de cuantizar la entrada a 14 bits) | cerrada |
| 1,2 sps en `Scenario` | La tasa del proyecto es 1,2 sps y `Scenario` solo admite sps ∈ {1, 2, 4, 8, 16}; el notebook 07 la arma a 6 sps y decimando por 5, fuera de `stimuli/` | Proponer que `Scenario` y `comm_signal` admitan sps racional (UP/DOWN); cambia funciones existentes, así que antes se acuerda | cerrada: B5.3 hecha (2026-11-10) |
| PRBS de los 4 tributarios (D1.1) | La señal común usa una sola PRBS15 (x<sup>15</sup> + x<sup>14</sup> + 1) para XI, XQ, YI e YQ con estados separados ¼ de período: con un solo polinomio, **cualquier par de estados iniciales son desplazamientos de la misma secuencia m**. Medido en el notebook 08: \|ρ\| ≤ 0,0033 para \|lag\| ≤ 1024 símbolos, pero \|ρ\| = 1 a desfasajes de 12 288 a 40 959 símbolos (más que la memoria de cualquier filtro del notebook) | Un polinomio primitivo distinto por tributario o una PRBS más larga | **pendiente con el equipo** |
| Receptor a 1,2 sps | `rx.matched_filter` y `rx.recover` solo admiten sps entero; con sps racional lanzan `ValueError` (B5.3). El receptor de 1,2 sps (interpolar a 6 sps, filtro adaptado, muestra por símbolo) sigue en los notebooks 07 | Llevarlo a `rx.py` cuando haga falta; no lo necesita C4. **Resuelto en B5.4** (`resample_poly` a p sps) | resuelta (B5.4) |
| Pulso de `transmit()` en los notebooks 07 | `07_cd_parametros_cdc` y `entregas/07_avance_cd_punto_diseno` arman la señal con coseno realzado (RC). La señal que ve el canal tiene que ser RRC; el RC es la respuesta total Tx + Rx | Revisar después (no se cambia por ahora). El notebook `05_cuantizacion` (C3.2) ya usa RRC β = 0,1 en su `transmit()` local | abierta |
| Ubicación del modelo bit a bit | La Ref. lo pone en el golden; el repo tiene `models/fixed_point/emulador-real/` | Utilidades de cuantización en el golden, modelo bit a bit en `models/fixed_point/emulador-real/emulador-fixed/` (Python) y simuladores de HALCON al lado | **cerrada**: decisión 14 confirmada y aplicada en D3.2a; falta comunicarla al equipo |
| Formatos `ac_fixed<W, I>` | Convención definida (decisión 25) | Anchos de partida decididos (decisión 32; se descarta el Q2.8 de Jiang); C3 los ajusta | cerrada (punto de partida) |
| Piso del ADC y el DAC de 14 bits | El PDF de arquitectura da 2,4·10⁻⁴ y lo cita del notebook 08, que se borró | **Medido de nuevo en C3.2** (notebook `05_cuantizacion`, secciones 7 y 9; entrada `ac_fixed<14, 1>` a pico 0,95 y salida `ac_fixed<14, 2>`, 3 semillas, 22 escenarios): **ADC solo 1,05·10⁻⁴**; **ADC + DAC 2,34·10⁻⁴** (z > 0). Caso límite z = 0: 2,78·10⁻⁴, porque la salida reproduce la grilla 2⁻¹³ de la entrada y al pasar a la de 2⁻¹² la mitad de las muestras son empates. El PDF de arquitectura ya cita estos valores y la confirmación de W<sub>d</sub> = 20 (C3.2.3) | medido; cita actualizada |
| Interfaz entre bloques en punto fijo | Los dos bloques reciben `ac_fixed<14, 1>` y entregan `ac_fixed<14, 2>` (decisión 32). Eso sirve si cada bloque va solo, entre el ADC y el DAC. Si en el emulador se encadenan (por ejemplo, ISI → CD), la salida de uno no entra en la entrada del otro sin reescalar, y reescalar cuesta 1 bit o puede saturar | Dentro de la FPGA no hace falta usar 14 bits entre bloques. Es una decisión del sistema: un formato común entre bloques (por ejemplo `<16, 2>`) o que cada bloque acepte `<W, 2>`. Por ahora cada bloque se modela solo, de ADC a DAC. Confirmar con el equipo junto con la escala de entrada (decisión 34). La decisión 38 fija el ancho de la interfaz en muestras (12 complejas por ciclo y por polarización), no en bits | abierta (bits); muestras por ciclo: decisión 38 |
| Tolerancia de la Tabla 4 (SNR eq. de la ISI) | El PDF no da tolerancia | ±0,5 dB | abierta |
| EVM back-to-back | Con roll-off 0,1 y span 32 el piso es 0,58 % (medido en P3.3) | span 64: piso 0,12 % (decisión 15) | cerrada |
| Criterio de "CD corta" contra la referencia | El PDF no lo define | Definir al hacer A4 | cerrada: decisión 20; el perfil se eliminó (decisión 24) |
| Retardo fraccionario de Bessel/Butterworth | Afecta la EVM medida si el receptor no busca el instante óptimo | `rx.py` con búsqueda del instante (sps = 16 para análisis fino) | mitigado en P4 |
| Versionado de notebooks | Diffs ilegibles y conflictos entre ASUS y LENOVO | `nbstripout` instalado en cada máquina + pares `jupytext` (percent) | abierta |
| Duplicación de estímulos | `gen_signal` y `stimuli/` divergen | Unificar por PR cuando el equipo defina la interfaz de señal | abierta |
| Interfaz común provisoria | El equipo puede cambiar `Block` | Mantener la lógica en funciones puras (`isi/`, `cd/`) y los bloques como envoltorios finos | mitigado |
| Rendimiento del OLS en Python | Lento para señales muy largas en barridos | Vectorizar por bloques si hace falta; no afecta la corrección | bajo |
