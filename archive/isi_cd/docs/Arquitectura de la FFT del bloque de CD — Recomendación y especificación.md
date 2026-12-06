# Arquitectura de la FFT del bloque de CD — Recomendación y especificación

Oct 31, 2026 · @Wanda Molina

## Resumen

Recomiendo una **FFT radix-2² propia**, no la IP de Xilinx, montada en la ZCU208 con **8 carriles a 368,64 MHz** (opción B, unos 228 DSP) o, si el presupuesto de DSP lo permite, con **16 carriles a 184,32 MHz** (opción A, unos 426 DSP). La cadena es FFT DIF → producto por H̄ en orden bit invertido → IFFT DIT, sin buffers de reordenamiento, y da los **mismos bits** con cualquier cantidad de carriles.

Después de una introducción que explica radix-2² en hardware desde cero, el documento tiene dos partes que se apoyan una en la otra:

1. **La especificación general** (Arquitectura, Descomposición por etapas y Aritmética bit a bit) define el grafo, los redondeos y el escalado. No depende de la placa ni de P, y es lo que tiene que replicar el modelo de punto fijo.
2. **La implementación en la ZCU208** (desde Consideraciones de la ZCU208 hasta Flujo continuo) decide cuántos carriles y qué reloj usa esa misma especificación para sostener 1,47456 GSa/s, y cuánto cuesta.

Como la segunda parte solo cambia en qué ciclo y en qué carril se calcula cada nodo del grafo, elegir A o B no cambia el modelo bit a bit.

- **Tamaño de bloque:** N se fija al sintetizar, con dos versiones: **N\_CD = 512 (L = 1024)** o **N\_CD = 2048 (L = 4096)**. En ejecución N no cambia; la distancia y la dispersión se cambian cargando otro H̄. Las dos versiones son radix-2² pura, sin etapa R2 (sección Rango de operación y tamaño de bloque).
- **Anchos:** entrada y salida de 14 bits (los convertidores), datos internos de 20 y twiddles y H̄ de 18. Con 20 bits la FFT agrega menos de la mitad del error de cuantizar la entrada, sin costo de DSP.
- **Escalado:** desplazamiento configurable por etapa; por defecto, ⌊log₂L/2⌋ + 1 bits en la FFT y el resto en la IFFT.

La IP de Xilinx tiene un modelo C bit-accurate, pero con más de una muestra por ciclo cambia su aritmética y pierde el cambio de N en ejecución (PG109). Todo lo que no sale de una fuente citada es estimación o diseño propio, y lo marco así.

## Rango de operación y tamaño de bloque

**Decisión (6 de noviembre de 2026):** N es un parámetro de síntesis, **N\_CD ∈ {512, 2048}**, y queda fijo en ejecución. El host calcula H̄ con la f\_s emulada y rechaza las configuraciones con R > N, así que la regla N ≥ R queda como chequeo de validez. Falta acordar con el equipo cuál es la versión por defecto.

**Confirmado con el maestrando (6 de noviembre de 2026):** la guía principal es Fiber-on-Chip. La implementación final corre a **tasa reducida** (la f\_s emulada solo entra en H̄), y el diseño queda parametrizado **hasta 3,2 Tb/s** para poder simular el modelo original. Las dos versiones de N\_CD cubren ese límite: 512 para escenarios de hasta 1,6T o distancias cortas, y 2048 para 3,2T hasta 20 km.

**Caso de uso.** El Plan de Trabajo de Maestría (§1 y §3.2) ubica al emulador como banco de pruebas del Proyecto Marco FI-AFE: transceptores ópticos coherentes con entrelazado en frecuencia para interconexión **dentro** de los data centers, con DP-16QAM y metas de 1,6 a 3,2 Tb/s. El plan no fija ni distancia ni tasa de símbolos; el rango que sigue es una propuesta a partir de los estándares de óptica coherente para data center.

| Parámetro | Nominal | Con margen | De dónde sale |
| --- | --- | --- | --- |
| Tasa de símbolos | 60 a 240 GBd | hasta \~480 GBd | 60 GBd: punto de diseño actual del compensador. 1,6T con DP-16QAM: \~236–240 GBd. 3,2T: estimado en el doble |
| Muestras por símbolo | 1,2 | 1,2 | Tasa del proyecto |
| Distancia | 0 a 10 km | hasta 20 km | Intra-datacenter y campus: 800LR cubre 2 a 10 km; coherent-lite, 2 a 20 km |
| D | 17 ps/nm/km | 20 ps/nm/km | SSMF, con margen |
| R resultante | 1,6T: ≤ 113 · 3,2T: ≤ 451 | 1,6T: ≤ 265 · 3,2T: ≤ 1063 | R = 2⌊Dλ²z·f\_s²/(2c)⌋ + 1 |

**Cobertura de cada versión.** Error total estimado (peor de 3 semillas, 1,2 sps): método medido en flotante, más el piso del ADC y el DAC de 14 bits (2,34·10⁻⁴; solo el ADC, 1,05·10⁻⁴) y el interno (4,1·10⁻⁵). Los tres valores están medidos con la réplica bit a bit en el notebook 05\_cuantizacion del repositorio (C3.2.3).

| Versión | L | Cadena | DSP opción B / A | 1,6T a 10 km | 1,6T a 20 km (D = 20) | 3,2T a 2 km | 3,2T a 10 km | 3,2T a 20 km |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| N\_CD = 512 | 1024 | 5 pares radix-2² | 180 / 330 | 3,8·10⁻⁴ | 8,3·10⁻⁴ | 3,4·10⁻⁴ | fuera de alcance | fuera de alcance |
| N\_CD = 2048 | 4096 | 6 pares radix-2² | 228 / 426 | 2,4·10⁻⁴ | 2,5·10⁻⁴ | 2,4·10⁻⁴ | 2,5–2,6·10⁻⁴ | 2,9–3,1·10⁻⁴ |

- **Con el objetivo de 10⁻³ sobre el error total:** N\_CD = 512 cubre 1,6T intra-datacenter hasta 20 km; N\_CD = 2048 cubre 1,6T y 3,2T hasta 20 km. El criterio actual del proyecto (10⁻²) lo cumplen las dos con mucho margen.
- **Por qué estos dos valores:** dan L potencia de 4 (1024 y 4096), así que la cadena es radix-2² pura, sin etapa R2. N = 1024 (L = 2048) quedaría afuera porque necesita la R2 y cuesta los mismos DSP que N = 2048.
- **Qué se simplifica:** desaparecen la lógica para saltear etapas, las tablas de twiddles por modo y el transitorio al cambiar N en ejecución. La especificación de Descomposición por etapas sigue valiendo para cualquier L; el hardware solo sintetiza L = 1024 o 4096.
- **Qué cuesta:** resintetizar al pasar de una versión a otra y generar vectores de prueba para las dos. Para el modelo bit a bit es el mismo código: la cadena de L = 1024 es la cola de la de 4096.
- **Rango de R por versión:** 1 ≤ R ≤ 512 con N\_CD = 512 y 1 ≤ R ≤ 2048 con N\_CD = 2048.

## Introducción: radix-2² en hardware

Esta sección explica las piezas que usa el resto del documento, de lo más abstracto a lo más concreto:

1. El grafo de puntos: qué se calcula.
2. La etapa R2: qué pasa cuando log₂L es impar.
3. BF2I y BF2II por dentro: cómo se construye cada etapa.
4. Una traza ciclo a ciclo: cómo corre.
5. Los carriles: cómo se reparte cuando entran varias muestras por ciclo.

La referencia para ampliar es el survey de Garrido (§2.1 para el grafo, §4.1 para SDF y §5.1 para carriles en paralelo).

Tres palabras se repiten en todo el documento:

- **Mariposa:** toma dos valores a y b y saca a + b y a − b.
- **Distancia d:** cuántas posiciones separan a las dos muestras de una mariposa.
- **Twiddle o rotación:** un factor W\_M^e = e^(−j2πe/M) que multiplica entre etapas. Es **trivial** si vale 1, −j, −1 o j, porque se aplica cambiando I por Q y signos, y **general** en los demás casos, donde hace falta un multiplicador.

### El grafo de puntos

Radix-2² agrupa las etapas de a dos. Cada par tiene una mariposa de **tipo I (BF2I)** y una de **tipo II (BF2II)**; los nombres son de He y Torkelson (1996).

&#91;embedded content: grafo de flujo radix-2² DIF · 16 puntos\]

- **BF2I:** mariposa común a distancia M/2, donde M es el tamaño de la sub-FFT. **No tiene rotación después.** En radix-2 común, ahí irían rotaciones generales de W16¹ a W16⁷.
- **BF2II:** la misma mariposa a distancia M/4, pero **antes** multiplica por −j el último cuarto de cada bloque (x12 a x15). Es lo que queda de las rotaciones que radix-2 ponía entre las dos etapas, reducido a algo trivial.
- **Después del par:** la única rotación general, W16^e con e = n₃·(k₁ + 2k₂). En la posición 6, e = 4 y W16⁴ = −j, que es trivial.
- **Final:** el mismo par se repite sobre sub-FFT de 4 puntos, donde ya no hay rotaciones generales.

En hardware, cada columna de mariposas es una sola mariposa física y cada columna con círculos resaltados es un solo multiplicador. En 16 puntos, radix-2² tiene una columna de rotaciones generales y radix-2 tendría dos. Para L = 4096 son 5 contra 10.

### De dónde salen los twiddles entre pares

El twiddle entre pares, **e = n₃·(k₁ + 2k₂)**, sale de escribir los índices de la DFT en bits y separar la exponencial en pedazos. La derivación es para una sub-FFT de M puntos, que es lo que procesa cada par.

**1. Partir los índices.** La DFT de M puntos es X\[k\] = Σₙ x\[n\]·W\_M^(n·k), con W\_M = e^(−j2π/M). Radix-2² escribe:

```latex
n = \tfrac{M}{2}\,n_1 + \tfrac{M}{4}\,n_2 + n_3, \qquad k = k_1 + 2k_2 + 4k_3
```

Acá n₁, n₂, k₁ y k₂ valen 0 o 1, y n₃ y k₃ van de 0 a M/4 − 1. Es decir, n₁ y n₂ son los dos bits más altos de n, y k₁ y k₂ los dos más bajos de k.

**2. Multiplicar n·k.** Con W\_M^M = 1, W\_M^(M/2) = −1 y W\_M^(M/4) = −j, cada producto queda así:

| Producto | Factor | Qué es en el hardware |
| --- | --- | --- |
| (M/2)·n₁·k₁ | (−1)^(n₁k₁) | BF2I: mariposa a distancia M/2 |
| (M/2)·n₁·2k₂, (M/2)·n₁·4k₃, (M/4)·n₂·4k₃ | 1 | Desaparecen (múltiplos de M) |
| (M/4)·n₂·k₁ | (−j)^(n₂k₁) | El −j antes de BF2II |
| (M/4)·n₂·2k₂ | (−1)^(n₂k₂) | BF2II: mariposa a distancia M/4 |
| n₃·(k₁ + 2k₂) | W\_M^(n₃(k₁+2k₂)) | El twiddle entre pares |
| n₃·4k₃ | W\_(M/4)^(n₃k₃) | La FFT siguiente, de M/4 puntos (el próximo par) |

Juntando, de adentro hacia afuera, queda la cadena del hardware: BF2I, el −j, BF2II, el twiddle y el par siguiente.

```latex
X[k_1+2k_2+4k_3] = \sum_{n_3} W_{M/4}^{n_3k_3}\, W_M^{n_3(k_1+2k_2)} \sum_{n_2} (-1)^{n_2k_2}(-j)^{n_2k_1} \sum_{n_1} (-1)^{n_1k_1}\, x[n]
```

**3. Pasarlo a posiciones del flujo.** Las mariposas DIF reemplazan n₁ por k₁ y n₂ por k₂ en su lugar, así que después del par el dato de la posición q del bloque es q = (M/2)·k₁ + (M/4)·k₂ + n₃.

- El bit más alto de q es k₁, el segundo es k₂ y los de abajo son n₃ = q mod (M/4).
- k₁, el bit alto, pesa 1 y k₂ pesa 2: el factor es esos dos bits **dados vuelta**. Por eso, en los cuatro cuartos del bloque, los factores salen 0, 2, 1 y 3.
- El −j aplica cuando n₂ = 1 y k₁ = 1, es decir, en el último cuarto del bloque (q ≥ 3M/4).

Ejemplo con M = 16: e en W16^e para cada posición. Los valores 0, 4, 8 y 12 son triviales (1, −j, −1 y j); los demás necesitan multiplicador.

| Cuarto del bloque | k₁, k₂ | Factor | n₃ = 0 | n₃ = 1 | n₃ = 2 | n₃ = 3 |
| --- | --- | --- | --- | --- | --- | --- |
| q = 0–3 | 0, 0 | ×0 | 0 | 0 | 0 | 0 |
| q = 4–7 | 0, 1 | ×2 | 0 | 2 | 4 (−j) | 6 |
| q = 8–11 | 1, 0 | ×1 | 0 | 1 | 2 | 3 |
| q = 12–15 | 1, 1 | ×3 | 0 | 3 | 6 | 9 |

Son los mismos números de la columna de rotaciones del grafo de 16 puntos.

**4. Por qué ahorra multiplicadores.** Radix-2 común, después de su primera etapa, multiplica por W\_M^((M/4)·n₂ + n₃). Radix-2² parte ese factor en dos:

- **(−j)^(n₂k₁):** es trivial y se adelanta hasta BF2II.
- **W\_M^(n₃k₁):** se posterga hasta después de la segunda etapa y se junta con el twiddle que radix-2 pondría ahí, W\_M^(2n₃k₂).

Así, dos columnas de multiplicadores pasan a ser una.

**5. Para L = 4096 y para la R2.**

- **En cada par:** la misma fórmula con su M, aplicada a q mod M. La posición A usa M = 4096 y n₃ de 0 a 1023; la B usa M = 1024, repetida en cada bloque de 1024; y así hasta la E, con M = 16. El par de 4 puntos no tiene twiddle porque ahí n₃ = 0 siempre.
- **En la R2:** es la descomposición radix-2 común, n = (M/2)·n₁ + n′ y k = k₁ + 2k′. Sale un único twiddle, W\_M^(n′·k₁), que en posiciones es e = q − M/2 para la mitad de abajo.

**6. Cómo se genera en hardware.** Hay dos formas, y dan los mismos bits porque la tabla de valores es la misma:

1. **Calcularlo:** separar del contador los dos bits altos (k₁, k₂) y los bajos (n₃) y hacer n₃·c con c entre 0 y 3. Multiplicar por 2 es un desplazamiento y por 3 es n₃ + 2n₃: un sumador chico, sin DSP.
2. **Guardarlo:** una ROM con el twiddle ya resuelto para cada posición, que es lo que propone este documento.

En los dos casos se usa una sola tabla de W4096: W\_M^e = W4096^(e·4096/M), y como 4096/M es potencia de 2, el cambio de escala es otro desplazamiento.

### La etapa R2

Cuando log₂L es impar (8, 512, 2048), las etapas no se pueden agrupar todas de a dos y sobra una. Esa etapa suelta es la **R2**: una etapa radix-2 DIF común.

&#91;embedded content: grafo de flujo con etapa R2 · 8 puntos\]

- **Qué hace:** la mariposa a distancia M/2 y, **después**, la rotación W\_M^e sobre la mitad de abajo, con e = q − M/2. En 8 puntos, W8¹ y W8³ son generales y W8² = −j es trivial.
- **Por qué va primero:** así lo que queda después es exactamente la FFT de L/2. En 8 puntos es el mismo par de 4 puntos que cierra la FFT de 16, y en 2048 es la cadena entera de 1024. En esto se basa el cambio de N en ejecución salteando etapas (Arquitectura).

### BF2I y BF2II por dentro

En la arquitectura SDF, cada etapa es una mariposa física que procesa una muestra por ciclo, con una FIFO de d palabras como memoria. Las dos etapas tienen el mismo núcleo; BF2II solo le agrega un bloque de entrada.

&#91;embedded content: BF2I y BF2II a nivel de registros · etapa SDF\]

- **Sumador y restador:** calculan a + b y a − b en paralelo, en I y en Q por separado. a es el dato que sale de la FIFO y b el que entra. Son 4 sumadores reales de W\_d + 1 bits, en lógica, sin DSP.
- **Desplazamiento, redondeo y saturación:** cada resultado se desplaza s\_k bits (el escalado de esa etapa), se redondea con AC\_RND\_CONV y se satura con AC\_SAT. Como se redondea antes de los multiplexores, la FIFO guarda palabras de W\_d bits.
- **Multiplexor de salida:** con s = 0 saca a, la resta guardada del par anterior; con s = 1 saca a + b.
- **Multiplexor de la FIFO:** con s = 0 guarda b, la muestra que acaba de entrar; con s = 1 guarda a − b, que va a salir d ciclos después.
- **FIFO:** d palabras de 2·W\_d bits (I y Q). Para d chico se hace con registros o SRL, y para d grande con BRAM.
- **Bloque −j (solo BF2II):** un multiplexor que deja pasar la muestra o la cambia por (Q, −I), que es multiplicar por −j. Se activa cuando s = 1 y el bit siguiente del contador vale 1, el último cuarto de cada bloque.
- **Registro de salida:** separa la etapa de la siguiente para cerrar timing.

Después de un BF2II, si hay rotación general, sigue el rotador: un multiplicador complejo de 3 DSP con su ROM de twiddles, direccionada por el mismo contador. Una R2 es este mismo circuito sin el bloque −j y siempre seguida de su rotador.

| Señal | De dónde sale | Qué controla |
| --- | --- | --- |
| t | Contador de log₂L bits, posición dentro del bloque | Todo lo demás |
| s | Bit t\[k\], con k = log₂d | Los dos multiplexores: llenar o calcular |
| sel\_j | s · t\[k+1\], solo en BF2II | El bloque −j |
| Dirección de ROM | t retrasado la latencia de la etapa | El twiddle del rotador que sigue |
| Modo L | Registro de configuración | Si la etapa se usa o se saltea (pasa el dato sin tocarlo) |

### Una FFT de 4 puntos ciclo a ciclo

Con x = \[1, 2, 3, 4\] entrando de a una muestra por ciclo, un BF2I con d = 2 seguido de un BF2II con d = 1 entrega X en orden bit invertido. Cada etapa tarda d ciclos y la salida empieza en el ciclo 3.

| Ciclo | Entra | BF2I (t, fase) | BF2I guarda / saca | BF2II (t, fase) | BF2II guarda / saca |
| --- | --- | --- | --- | --- | --- |
| 0 | x0 = 1 | 0, llenar | guarda 1 | — | — |
| 1 | x1 = 2 | 1, llenar | guarda 2 | — | — |
| 2 | x2 = 3 | 2, calcular | saca 1 + 3 = 4, guarda −2 | 0, llenar | guarda 4 |
| 3 | x3 = 4 | 3, calcular | saca 2 + 4 = 6, guarda −2 | 1, calcular | saca **X0 = 10**, guarda −2 |
| 4 | x′0 | 0, llenar | saca −2 | 2, llenar | saca **X2 = −2**, guarda −2 |
| 5 | x′1 | 1, llenar | saca −2 | 3, calcular, −j activo | entra (−2)·(−j) = 2j; saca **X1 = −2 + 2j**, guarda −2 − 2j |
| 6 | x′2 | 2, calcular | (bloque siguiente) | 0, llenar | saca **X3 = −2 − 2j** |

- **Latencia:** cada etapa entrega su primer dato d ciclos después. Para L = 4096 la suma de las FIFO es 2048 + 1024 + … + 1 = 4095 ciclos, más el pipeline.
- **Sin huecos:** el bloque siguiente entra mientras sale el anterior.
- **El −j cae siempre en la misma posición:** en BF2II es t = 3, la última de cada grupo de 4.
- **El modelo bit a bit no ve las FIFO ni el contador:** solo calcula los mismos valores que el grafo de puntos.

### Con P carriles

Con P muestras por ciclo, la muestra j entra por el carril j mod P en el ciclo j div P. Lo que decide cómo se arma cada etapa es dónde cae la pareja de cada mariposa.

&#91;embedded content: FFT de 16 puntos con 4 carriles · zona temporal y espacial\]

- **Zona temporal (d ≥ P):** la pareja (j, j + d) cae en el **mismo carril**, d/P ciclos después. Cada carril es una copia de la SDF de arriba, con FIFO de d/P. La memoria total sigue siendo del orden de L; lo que se multiplica por P son las mariposas y los rotadores.
- **Zona espacial (d < P):** la pareja llega en el **mismo ciclo**, por dos carriles distintos. Alcanza con una mariposa cableada entre esos carriles, sin FIFO ni multiplexores de fase.
- **Todo lo que depende de la posición queda fijo por carril en la zona espacial.** El −j cae siempre en el mismo carril, y un rotador que en ese carril ve un solo twiddle pasa a ser una constante (sumas fijas, sin DSP).

Esto es lo que explica la tabla de rotadores de la sección Estructura con P carriles. En la ZCU208 con P = 8 y L = 4096, la zona temporal son las etapas con d de 2048 a 8, y la espacial son d = 4, 2 y 1. El rotador E (W16) cae justo en el borde: por eso quedan 2 rotadores generales y 4 constantes. Con P = 16, E queda entero en la zona espacial y no usa DSP.

Cualquier P da los mismos bits que la SDF de un carril, porque calcula los mismos nodos del grafo con los mismos redondeos; solo cambia en qué carril y en qué ciclo.

## Arquitectura

La FFT es una cadena de 6 grupos de etapas con un multiplicador entre grupo y grupo. La IFFT es la misma cadena recorrida al revés, con los twiddles conjugados.

&#91;embedded content: cadena FFT DIF → ×H̄ → IFFT DIT · L\_max = 4096\]

Los dos primeros grupos combinan un par radix-2² y una etapa radix-2 suelta (R2) que nunca se usan a la vez. Por eso comparten el multiplicador que sigue: con L par el multiplicador lee la tabla del par y con L impar, la de la R2. En total son 5 multiplicadores por transformada para cualquier L. Con L = 256 solo trabajan C, D y E (diseño propio, verificado en Verificación hecha).

Con la decisión N\_CD ∈ {512, 2048}, las etapas R2 del diagrama y la selección de modo de los multiplicadores A y B no se sintetizan: con L = 4096 se usan los seis pares, y con L = 1024 la cadena arranca en el par de 1024. El diagrama muestra el caso general, que sigue siendo la referencia si en el futuro hiciera falta otro L.

- **P = 1 (SDF):** cada etapa es una mariposa con una FIFO de realimentación, como en el survey de Garrido (§4.1). La FIFO de la IFFT DIT crece de 1 a L/2, al revés que en la FFT.
- **P > 1 (carriles en paralelo):** entran P muestras consecutivas por ciclo. Las etapas con distancia d ≥ P son P SDF en paralelo, con FIFO de d/P por carril. Las etapas con d < P combinan carriles del mismo ciclo, con mariposas cableadas y sin memoria. Corresponde a la familia MDF del survey (§5.1); en la ZCU208 se usa con P = 8 o 16 (Estructura con P carriles).
- **Condición para los mismos bits:** que cualquier P calcule cada nodo del grafo con el mismo twiddle, el mismo desplazamiento y el mismo redondeo. La arquitectura solo cambia en qué ciclo y en qué carril se calcula cada nodo.

## Descomposición por etapas

La FFT de L puntos tiene log₂L etapas radix-2 DIF, agrupadas así: si log₂L es impar, **primero** va una etapa R2 suelta; después, pares BF2I + BF2II hasta llegar a 4 puntos. Esto hace que la cadena de un L chico sea exactamente la cola de la cadena de L\_max.

| L | Etapas (tipo, distancia d) | Rotaciones caras después de |
| --- | --- | --- |
| 256 | I 128 · II 64 · I 32 · II 16 · I 8 · II 4 · I 2 · II 1 | II 64, II 16, II 4 (3) |
| 512 | R2 256 · (cadena de 256) | R2, II 64, II 16, II 4 (4) |
| 1024 | I 512 · II 256 · (cadena de 256) | II 256 + las de 256 (4) |
| 2048 | R2 1024 · (cadena de 1024) | R2 + las de 1024 (5) |
| 4096 | I 2048 · II 1024 · (cadena de 1024) | II 1024 + las de 1024 (5) |

Cada etapa es (tipo, d, M), con M el tamaño de la sub-FFT: M = 2d en I y R2, y M = 4d en II. Los datos entran en orden natural, una ventana de L muestras por bloque. Para la posición j del bloque se define q = j mod M.

1. **Solo en BF2II, antes de la mariposa:** se multiplica por −j (cambio de I y Q más negación, exacto) si q ≥ 3M/4.
2. **Mariposa:** para (j mod 2d) < d, sale a + b en j y a − b en j + d, donde a es el dato de la posición j y b el de j + d. Después se aplica el desplazamiento de esa etapa (Aritmética bit a bit).
3. **Rotación después de la etapa**, por W\_M^e con W\_M = e^(−j2π/M):
   - Después de R2: e = q − d si q ≥ d; si no, nada.
   - Después de BF2II: e = n₃·(k₁ + 2k₂), con k₁ = ⌊q/(M/2)⌋, k₂ = ⌊q/(M/4)⌋ mod 2 y n₃ = q mod (M/4).
   - Después de BF2I: nada.
4. **Rotaciones triviales:** si e mod (M/4) = 0, el factor es 1, −j, −1 o j y se aplica exacto, sin multiplicador ni redondeo. Solo las demás pasan por el multiplicador.

Ejemplo, L = 16 después del primer BF2II: e = \[0 0 0 0 | 0 2 4 6 | 0 1 2 3 | 0 3 6 9\]. El 4 es −j (trivial).

**IFFT (DIT):** las mismas etapas en orden inverso. En cada una, primero la rotación con el twiddle **conjugado**, después la mariposa, y en BF2II, después de la mariposa, ×(+j) donde q ≥ 3M/4. Entra en orden bit invertido y sale en orden natural, sin el factor 1/L.

**Producto por H̄:** en la posición p del flujo se multiplica por H̄\[bitrev(p)\]. El host carga la tabla ya permutada.

**Tabla de twiddles:** W\_M^e = W\_4096^(e·4096/M), así que alcanza una sola tabla de L\_max entradas (o un cuarto de onda con simetrías, si da los mismos valores). La genera un script y la leen tanto el RTL (inicialización de la ROM) como HALCON. Es diseño propio, verificado contra numpy en Verificación hecha.

## Aritmética bit a bit

Hay un solo ancho de datos W\_d en toda la cadena, con 1 bit de guarda. Se redondea en dos tipos de lugar: en la mariposa, cuando hay desplazamiento, y en cada multiplicación no trivial. Todo lo demás es exacto. Los valores por defecto son una propuesta mía, respaldada por la simulación de Verificación hecha; los valores para la ZCU208 están en la tabla siguiente.

| Señal | Formato (I y Q por separado) | Valor para la ZCU208 |
| --- | --- | --- |
| Entrada x | `ac_fixed<W_in, 1, true>`, rango \[−1, 1) | W\_in = 14 (los ADC) |
| Datos internos (FFT, ×H̄, IFFT) | `ac_fixed<W_d, 2, true>`, rango \[−2, 2) | W\_d = 20 |
| Twiddles | `ac_fixed<W_t, 1, true>` | W\_t = 18 |
| H̄ | `ac_fixed<W_h, 1, true>` | W\_h = 18 |
| Salida y | `ac_fixed<W_out, 2, true>`, con AC\_RND\_CONV y AC\_SAT | W\_out = 14 (los DAC) |

- **Por qué W\_d = 20:** con 18 bits la FFT agrega tanto error como la propia entrada de 14 bits; con 20 agrega menos de la mitad (Verificación). No cuesta DSP: los datos van al puerto A, de 27 bits, del DSP48E2 (DS889). Solo cuesta un 11 % más de memoria. Confirmado con la réplica bit a bit (C3.2.3): error interno de 4,1·10⁻⁵ como máximo en 22 escenarios, debajo del límite de ½ ADC (5,25·10⁻⁵), sin saturaciones.
- **Por qué no más de 20:** la salida se vuelve a cuantizar a 14 bits para el DAC, así que la mejora se pierde.
- **Límite de 18 bits en twiddles y H̄:** van al puerto B, de 18 bits. Con más, cada producto real pasaría a usar 2 DSP.

La entrada pasa a W\_d por extensión de signo, que es exacta.

**Puntos de cuantización, en orden dentro de una etapa:**

1. **×(−j) en BF2II:** exacto. La única excepción es negar el mínimo (−2), que satura a 2 − 2^−(W\_d−2).
2. **Mariposa:** a ± b se calcula exacto con W\_d + 1 bits, se desplaza s bits a la derecha, se redondea a W\_d con **AC\_RND\_CONV** y se satura con **AC\_SAT**. Con s = 0 solo hay saturación.
3. **Rotación no trivial:** el producto complejo se calcula **exacto** y cada componente se redondea **una sola vez** a W\_d, con **AC\_RND** y AC\_SAT. Como no hay redondeo intermedio, da los mismos bits con 3 o con 4 DSP.
4. **×H̄:** igual que el punto 3.
5. **Etapas salteadas** (las que L no usa): no redondean ni desplazan; pasan el dato tal cual.

**Por qué dos modos de redondeo:** al desplazar 1 bit, la mitad de los valores caen justo en un empate. Con AC\_RND eso sumaría un sesgo medio de +¼ LSB por etapa, que se acumula como continua. AC\_RND\_CONV lo evita, y el DSP48E2 lo implementa con el detector de patrón (DS889). En los productos los empates son raros, así que AC\_RND, que es una constante sumada en el DSP, alcanza. Los modos quedan como parámetros.

**Tablas:** twiddles y H̄ se redondean con AC\_RND a su formato Q1. El valor +1 no es representable y satura al máximo. Nunca se necesita +1 exacto, porque las rotaciones triviales no pasan por la tabla.

**Escalado:** es un vector de desplazamientos por etapa, uno para la FFT (s\_f) y otro para la IFFT (s\_i), que carga el host junto con N. Como |H̄| = 1 y el bloque no debe cambiar la potencia, la suma de los desplazamientos de FFT e IFFT tiene que ser log₂L. Con esa condición la ganancia total es 1.

- **Por defecto (“mitad + 1”):** en la FFT, s = 1 en cada etapa BF2I y R2, y también en la segunda etapa. Total: ⌊log₂L/2⌋ + 1 bits. En la IFFT, cada etapa desplaza lo complementario (s\_i = 1 − s\_f), lo que suma el resto.
- **Por qué:** para una señal con espectro parecido a ruido, como QAM con RRC, el valor eficaz crece en √L dentro de la FFT. Desplazar la mitad de las etapas lo mantiene constante, y el bit extra cubre los picos espectrales. Sin ese bit aparecieron saturaciones con L = 256 y 4096 (Verificación hecha).
- **Conservador** (todo el desplazamiento en la FFT): nunca satura, pero pierde unos log₂L/2 bits de SNR. Con 16 bits llega a un NRMSE de 6,6·10⁻³ para L = 4096.
- **Sin escalado en la FFT** (como Jiang): con un datapath de W\_d bits no alcanza. Satura masivamente salvo que se reduzca la entrada, como hace Jiang con 10 bits sobre 18.
- **Bloque flotante:** no lo recomiendo. Agrega un exponente por bloque que cambia la ganancia bloque a bloque y complica el modelo, sin necesidad.

Propongo agregar un **contador de saturaciones** por transformada que el host pueda leer. El modelo lo reproduce exactamente y sirve para elegir el vector de escalado.

## Consideraciones de la ZCU208

Acá empieza la implementación en la placa. El recurso escaso es el DSP; la lógica y la memoria sobran para la CD. Los datos del sistema son los que dio el equipo; los recursos salen de DS889 y del kit ([Mouser](https://www.mouser.ee/new/amd/xilinx-zynq-ultrascale-rfsoc-zcu208-kit/)).

| Aspecto | Valor | Qué implica para la CD |
| --- | --- | --- |
| Dispositivo | XCZU48DR (Gen 3) | — |
| DSP48E2 | 4 272, multiplicador 27 × 18 | Twiddles y H̄ ≤ 18 bits; datos hasta 27 bits sin costo extra |
| CLB LUT | 425 280 | Margen para sumas fijas y CORDIC acotados |
| Block RAM | 1 080 BRAM36 (38 Mb) | La CD usa del orden de 60 a 70 (est.) |
| UltraRAM | 80 bloques (22,5 Mb) | No hace falta para la CD |
| Convertidores | 8 ADC y 8 DAC de 14 bits | W\_in = W\_out = 14 |
| Paralelismo del sistema | P = 8 muestras por ciclo | Todos los bloques reciben 8 por ciclo |
| Reloj del sistema | 184,32 MHz (período 5,43 ns) | 8 × 184,32 MHz = 1,47456 GSa/s |

- **Flujo continuo:** los ADC y DAC no esperan, así que no hay backpressure. La CD tiene que aceptar y entregar exactamente 8 muestras por ciclo, siempre (Flujo continuo).
- **Presupuesto compartido:** el ZU48DR aloja también ISI genérica, AWGN, PMD, offset de portadora, ruido de fase del láser, error de temporización y la lógica de los convertidores. Con los números de Fiber-on-Chip (Tabla I), solo PMD, AWGN y ruido de fase costarían unos 250 DSP por carril, unos 2 000 con P = 8 (estimación de orden de magnitud).
- **Frecuencia máxima:** el kit trae el XCZU48DR de grado -2, según la ficha de un distribuidor. En ese grado el MMCM admite salidas de hasta 775 MHz (DS926); lo que falta saber es si el núcleo de la opción B cierra timing a 368,64 MHz, y eso se confirma con una síntesis de prueba.
- **Reloj doble:** 368,64 MHz = 2 × 184,32 MHz sale del mismo MMCM que el reloj del sistema (Interfaz con los conversores y relojes). El cruce entre dominios es síncrono.
- **f\_s de H̄:** el host tiene que calcular H̄ con la f\_s **emulada** (64, 72 o 120 GSa/s). Con la tasa real de 1,47 GSa/s, R valdría 1 incluso a 2000 km, porque R crece con f\_s². El hardware corre la misma física escalada en el tiempo, como en Fiber-on-Chip.

### Interfaz con los conversores y relojes

La configuración prevista del RF Data Converter en Vivado confirma la interfaz que supone la CD: **8 muestras complejas por ciclo a 184,32 MHz**, armadas con dos canales reales.

| Aspecto | Configuración prevista | Qué implica |
| --- | --- | --- |
| Entrada | ADC 0 (I) y ADC 1 (Q) del tile 226, en modo real, 1,47456 GSa/s, sin decimación, mezclador Real→Real a 0 Hz, zona de Nyquist 1 | Cada canal entrega 8 muestras reales por ciclo; la CD las junta en 8 complejas |
| Salida | DAC 0 (I) y DAC 1 (Q) del tile 228, en modo real, sin interpolación, 8 muestras por ciclo | La CD entrega I y Q por separado |
| Reloj de muestreo | PLL de cada tile con referencia de 184,32 MHz: VCO de 11 796,48 MHz (× 64) dividido por 8 | La referencia la da el chip de reloj de la placa; es parte de la plataforma |
| Reloj de la lógica | El conversor pide 184,32 MHz en sus puertos AXI4-Stream, pero no los entrega. Cada tile tiene un Clock Out: 184,32 MHz en el DAC 228 y 11,52 MHz en el ADC 226 | Un MMCM alimentado por el Clock Out genera 184,32 MHz y, para la opción B, también 368,64 MHz (VCO de 1 105,92 MHz, dentro de 800 a 1 600 MHz en el grado -2, DS926) |

- **I y Q en el mismo tile** comparten el reloj del tile, que es lo que mantiene alineadas las dos mitades de cada muestra compleja. Conviene verificarlo una vez con un patrón conocido en lazo ADC → DAC.
- **Los dos relojes del MMCM son sincrónicos:** Vivado analiza los caminos entre ellos, así que no se declaran asíncronos en las restricciones. El buffer de entrada, de doble puerto, hace el cruce.
- **Pendientes de la configuración:**
  - confirmar que el DAC 1 está habilitado igual que el DAC 0;
  - decidir si se usa el filtro de sinc inverso del DAC. Sin él, la salida cae unos 3,9 dB en f\_s/2 (respuesta teórica de un retenedor de orden cero), una distorsión lineal extra sobre la señal que ve el DSP bajo prueba;
  - activar Multi Tile Sync si se agrega la segunda polarización, que tendría que ir en otro tile.

## Propuestas de arquitectura para la ZCU208

La CD tiene que procesar **2,95 GSa/s internamente** para sostener los 1,47456 GSa/s del sistema. El overlap-save al 50 % hace que la FFT vea cada muestra dos veces (R\_CD = P·f\_clk/2), y con 8 muestras por ciclo a 184,32 MHz se llegaría solo a 0,74 GSa/s. Hay tres formas de duplicar el caudal del núcleo sin tocar el resto del sistema:

&#91;embedded content: opciones A, B y C en la ZCU208 · ADC → buffer → núcleo → FIFO → DAC\]

En las tres, el núcleo (FFT, ×H̄ e IFFT) es la cadena radix-2² de la sección Arquitectura, con P carriles. Los recuadros resaltados son los que gastan DSP.

## Comparación de las opciones

La opción B cuesta la mitad de DSP que A o C, a cambio de un segundo dominio de reloj a 368,64 MHz. Las tres dan los mismos bits. Las cifras son estimaciones mías, para L\_max = 4096:

- **DSP:** del conteo de rotadores carril por carril (Estructura con P carriles), a 3 DSP por multiplicador complejo general (dato de Jiang, Tabla II).
- **LUT y BRAM:** de orden de magnitud.

|  | A: 16 por ciclo a 184,32 MHz | B: 8 por ciclo a 368,64 MHz | C: 2 motores de 8 por ciclo a 184,32 MHz |
| --- | --- | --- | --- |
| Multiplicadores generales (FFT + IFFT + H̄) | 63 + 63 + 16 = 142 | 34 + 34 + 8 = 76 | 2 × 76 = 152 |
| DSP | 426 (10,0 %) | 228 (5,3 %) | 456 (10,7 %) |
| DSP con ×H̄ en CORDIC | 378 (8,8 %) | 204 (4,8 %) | 408 (9,6 %) |
| LUT | \~55 000 (13 %) | \~30 000 (7 %) | \~60 000 (14 %) |
| BRAM36 | \~70 (6 %) | \~60 (6 %) | \~120 (11 %) |
| Relojes | Uno | Dos (184,32 y 368,64 MHz) | Uno |
| Latencia con L = 4096 | \~640 ciclos + p, \~3,5 µs | \~1 280 ciclos + p a 368,64 MHz, \~3,5 µs | \~1 280 ciclos + p, \~6,9 µs |
| Riesgo principal | Ninguno especial; más DSP | Cerrar timing a 368,64 MHz | El doble de memoria y un despachador de bloques |

Los porcentajes son sobre el ZU48DR. p son los registros de pipeline, que dependen del RTL.

- **A si a la CD le tocan unos 430 DSP o más:** es la más simple de cerrar.
- **B si el presupuesto es más ajustado:** cuesta la mitad, pero el equipo tiene que aceptar el segundo reloj y comprobar el timing temprano, con una síntesis de prueba de una etapa.
- **C solo si se quiere reutilizar exactamente el mismo módulo de 8 carriles que el resto del sistema:** no ahorra nada frente a A y gasta más memoria.

Llevar todas las rotaciones a CORDIC ya no conviene con tantos carriles: con 16 costaría unas 176 000 LUT, el 41 % del chip (estimación).

## Estructura con P carriles

Con P muestras consecutivas por ciclo, la cadena de la sección Arquitectura (con N\_CD = 2048, L = 4096) se reparte en dos zonas:

1. **Etapas temporales (d ≥ P):** las dos muestras de cada mariposa caen en el **mismo carril**, en ciclos distintos. Cada carril es una SDF con FIFO de d/P. Con P = 16 son las 8 etapas de d = 2048 a 16; con P = 8 se suma la de d = 8 y son 9.
2. **Etapas espaciales (d < P):** las dos muestras llegan en el **mismo ciclo**, en carriles distintos. Son mariposas cableadas entre carriles, sin memoria. Con P = 16 son las de d = 8, 4, 2 y 1; con P = 8, las de d = 4, 2 y 1.

La IFFT DIT es la misma estructura espejada: primero las etapas espaciales y después las temporales.

**Rotadores por posición.** En cada posición de multiplicador (A a E en el diagrama de Arquitectura) hay un rotador por carril. Según qué twiddles le tocan a cada carril, el rotador es de uno de tres tipos:

- **Ninguno:** solo le tocan valores triviales.
- **Constante:** siempre el mismo valor; va con sumas fijas en LUT, sin DSP.
- **General:** varios valores; va con un DSP y una ROM de twiddles.

Conteo por FFT (la IFFT es igual), calculado con el modelo de Descomposición por etapas:

| Posición | Twiddles | P = 8: generales | P = 8: constantes | P = 16: generales | P = 16: constantes |
| --- | --- | --- | --- | --- | --- |
| A | W4096 | 8 | 0 | 16 | 0 |
| B | W1024 o W512 | 8 | 0 | 16 | 0 |
| C | W256 | 8 | 0 | 16 | 0 |
| D | W64 | 8 | 0 | 15 | 0 |
| E | W16 | 2 | 4 | 0 | 8 |
| **Total por FFT** |  | **34** | **4** | **63** | **8** |

Con P = 16 la posición E queda entera en la zona espacial: cada carril ve un solo twiddle y no hace falta ningún DSP. Sumando FFT, IFFT y los P multiplicadores de ×H̄ salen los 76 y 142 generales de la comparación.

**Memoria por carril.** Cada rotador general necesita su ROM con los twiddles que le tocan, así que con P grande las tablas se replican. En las posiciones A y B son de 256 a 1 024 entradas y van en BRAM; en C y D son chicas y entran en LUT. Es la parte que más crece con P (estimación).

**Con N de síntesis no queda hardware sin usar:** cada versión sintetiza solo las etapas de su L. Con N\_CD = 2048 se usan las posiciones A a E (34 rotadores generales y 4 constantes por FFT con P = 8); con N\_CD = 512, las posiciones B a E (26 generales y 4 constantes). Por eso la opción B pasa de 228 a 180 DSP.

## Detalle de cada opción

Las tres usan la cadena y la aritmética de la parte general; cambia cómo se reparten las muestras entre carriles y relojes. El modelo bit a bit es el mismo para las tres. Lo único que depende de la opción es el transitorio al cambiar N, cuántas muestras inválidas aparecen, y eso hay que definirlo para la opción elegida. Todo lo que sigue es diseño propio, con cifras estimadas para L\_max = 4096.

### Opción A: 16 muestras por ciclo a 184,32 MHz

1. **Buffer de entrada:** 16 bancos (banco = j mod 16) de 256 palabras de 28 bits (14 + 14). El ADC escribe 8 bancos por ciclo; la FFT lee los 16. Cada bloque lee \[kN − N, kN + N), y como N\_CD ∈ {512, 2048}, siempre es múltiplo de 16.
2. **FFT de 16 carriles:**
   - Ocho etapas temporales por carril, con FIFO de d/16: 128, 64, 32, 16, 8, 4, 2 y 1. Son 255 palabras por carril, unas 4 100 en total con N\_CD = 2048.
   - Cuatro etapas espaciales.
3. **×H̄:** 16 multiplicadores. H̄ con doble buffer, en 16 bancos de 2 × 256 palabras.
4. **IFFT:** la misma estructura espejada.
5. **Salida:** cada bloque entrega sus N muestras útiles en N/16 ciclos, de a 16 por ciclo. Una FIFO de N/2 muestras (1 024 con N = 2048) las pasa a exactamente 8 por ciclo para el DAC.
6. **Control:** contador de bloques, conmutación de H̄ y del escalado en bordes de bloque.

A favor: un solo reloj y un timing cómodo (5,43 ns). En contra: es la de más DSP (426).

### Opción B: 8 muestras por ciclo a 368,64 MHz

1. **Dominios:** ADC, DAC y resto del sistema a 184,32 MHz; núcleo de la CD a 368,64 MHz, del mismo MMCM.
2. **Buffer de entrada:** 8 bancos de 512 palabras en BRAM de doble puerto con relojes independientes. El puerto de escritura va a 184,32 MHz (8 por ciclo) y el de lectura a 368,64 MHz (8 por ciclo). **La propia RAM hace el cruce de dominio**, sin FIFO extra.
3. **FFT de 8 carriles:**
   - Nueve etapas temporales, con FIFO de d/8: 256, 128, 64, 32, 16, 8, 4, 2 y 1. Son 511 palabras por carril, unas 4 100 en total con N\_CD = 2048.
   - Tres etapas espaciales.
4. **×H̄:** 8 multiplicadores. **IFFT:** la estructura espejada.
5. **Salida:** FIFO de N/2 muestras, también de doble reloj. Se escribe en ráfagas a 368,64 MHz y se lee a 8 por ciclo a 184,32 MHz.
6. **Timing a 2,71 ns:**
   - Registro después de cada suma y cada multiplexor.
   - DSP48E2 con todos sus registros internos.
   - BRAM con registro de salida.
   - Señales de modo replicadas para bajar el fanout.

A favor: la mitad de DSP (228). En contra: el segundo reloj y el riesgo de timing. Conviene sintetizar temprano una etapa con rotador y FIFO en BRAM, para confirmar que cierra a 368,64 MHz en el grado de velocidad del kit.

### Opción C: dos motores de 8 muestras por ciclo a 184,32 MHz

1. **Despachador:** los bloques pares van al motor 0 y los impares al motor 1. Cada motor recibe un bloque cada L/8 ciclos y lo procesa en ese tiempo.
2. **Buffer de entrada:** tiene que atender dos lecturas simultáneas de 8 por ciclo, así que se organiza en 16 bancos, igual que en A.
3. **Motores:** cada uno es el módulo de 8 carriles de B, pero a 184,32 MHz, con su propio ×H̄ y sus ROM de twiddles.
4. **Salida:** se intercalan los bloques en orden y se pasan por una FIFO a 8 por ciclo.

A favor: un solo módulo de 8 carriles, igual al ancho del resto del sistema, y un solo reloj. En contra: más DSP que A (456), el doble de memoria y el doble de latencia (\~6,9 µs).

## Alternativa: N configurable en ejecución

Como alternativa a N\_CD fijo, la misma cadena admite elegir N en ejecución con **los mismos DSP** (228 en la opción B). El costo está en el control y en la verificación. Es la propuesta original, antes de fijar N\_CD ∈ {512, 2048}, y queda documentada para presentarla como opción. Todas las cifras son estimaciones mías para la opción B.

| Aspecto | N fijo (actual) | N configurable (alternativa) |
| --- | --- | --- |
| Parametrización | N\_CD por síntesis: 512 o 2048 | N\_max por síntesis y N ≤ N\_max en ejecución, en potencias de 2 desde 128 |
| Escenarios | 1,6T y 3,2T con N\_CD = 2048, sin resintetizar | Además, N por escenario: 1,6T con N ≥ 128 y 3,2T con N ≥ 512 (nominal) |
| DSP | 228 | 228: la etapa R2 y el par radix-2² comparten multiplicador |
| Latencia | \~3,5 µs siempre | Proporcional a L: de \~0,2 µs (N = 128) a \~3,5 µs (N = 2048) |
| Verificación | 1 modo por versión | 5 modos (N = 128, 256, 512, 1024 y 2048), cada uno con su H̄ y su escalado |

**Qué se agrega al hardware.** Todo está descripto en la parte general (La etapa R2, Arquitectura):

1. **Etapas salteables:** se sintetiza la cadena de N\_max y un L menor usa su cola. Hacen falta multiplexores para entrar a la FFT en la etapa que corresponde y para salir antes de la IFFT.
2. **La etapa R2,** para los L con log₂L impar (N = 256 y 1024). Comparte el multiplicador que sigue al par: las posiciones A y B leen una tabla u otra según el modo, así que esas ROM se duplican (unas pocas BRAM36 más).
3. **Un registro de modo L,** que decide qué etapas se saltean, qué tablas leen A y B, cuántas muestras toma el buffer por bloque y cuántas entrega la FIFO de salida.
4. **H̄ y escalado por L:** el host carga L valores de H̄ y un vector de log₂L desplazamientos.
5. **El transitorio al cambiar N:** cambian el bloque, la latencia y el retardo N/2. Hay que vaciar el pipeline, marcar las muestras inválidas y avisar el salto de latencia a los bloques siguientes (Flujo continuo).

**Qué cambia en el modelo bit a bit.** La cadena de cada L sigue siendo la cola de la de N\_max, y una etapa salteada pasa el dato exacto. La réplica de C3.2.2 (`cd_fft.py`) ya implementa la R2 y la probó bit a bit con L = 32; hoy solo la limita la validación de N\_CD\_VALUES. Lo nuevo sería el vector de escalado por L y el transitorio.

**Cuándo conviene.** Con N grande el error del método es menor (de 2,9 a 1 076 veces en el notebook), así que el host usaría N = N\_max salvo que importe la latencia. Por eso la alternativa vale si la latencia baja para enlaces cortos o la generalidad del bloque son un requisito; para cubrir 1,6T y 3,2T alcanza con N\_CD = 2048 fijo.

## Flujo continuo: orden, buffers, latencia y reconfiguración

Como el ADC y el DAC no se pueden detener, el bloque acepta y entrega exactamente 8 muestras por ciclo, siempre. No hay reordenamiento en ningún punto: la entrada y la salida van en orden natural, y el orden bit invertido queda encerrado entre la FFT y la IFFT.

- **Entrada:** con la opción A, leer un bloque de L muestras a 16 por ciclo dura lo mismo que tardan en llegar sus N nuevas a 8 por ciclo. El balance es exacto. Con la opción B pasa lo mismo, en el dominio de 368,64 MHz. Las N muestras nuevas se escriben sobre la mitad más vieja del buffer, que ya se leyó.
- **Salida:** la IFFT entrega L muestras por bloque; se descartan las primeras N y las N útiles salen en ráfagas. Una FIFO de unas N/2 muestras hace que el DAC reciba exactamente 8 por ciclo.
- **Latencia (est.):** con la opción A y L = 4096, unos 640 ciclos más el pipeline, alrededor de 3,5 µs, más la FIFO de salida. Las etapas salteadas no suman latencia. Aparte está el retardo algorítmico de N/2 muestras, que ya está en el modelo de referencia. La latencia en ciclos no afecta la comparación bit a bit, porque se comparan secuencias de muestras.

| Cambio | Qué hace el hardware | Qué tiene que reproducir el modelo |
| --- | --- | --- |
| Solo H̄ (otra distancia, misma N) | H̄ con doble buffer; conmuta en un borde de bloque, sin cortes | Los bloques desde k₀ usan el H̄ nuevo; el hardware informa k₀ |
| Vector de escalado | En un borde de bloque, igual que H̄ | Igual: desde k₀ |
| N (y por lo tanto L) | No puede pausar la entrada: durante uno o dos bloques entrega muestras inválidas | Cuántas muestras inválidas y con qué valor (por ejemplo, ceros); después, `cd_overlap_save` desde cero |

Con N\_CD de síntesis, la fila de cambio de N no aplica en ejecución: solo ocurre al cargar un bitstream con la otra versión. En operación normal, cambiar de distancia es solo la primera fila, sin cortes.

La cantidad de muestras inválidas y su valor se tienen que fijar con el equipo para la opción elegida, para que el modelo lo reproduzca exactamente.

## Verificación hecha

La descomposición es exacta y, con 18 bits y el escalado por defecto, el error de cuantización queda entre 1,1·10⁻⁴ y 1,6·10⁻⁴ de NRMSE. Las simulaciones son mías, en Python.

**Estructura (punto flotante):**

- La FFT radix-2² DIF de Descomposición por etapas coincide con `np.fft.fft` en orden bit invertido, y la IFFT DIT coincide con L·`np.fft.ifft` partiendo de esa entrada. Probado para L = 4, 8, …, 4096, con error relativo máximo ≤ 6·10⁻¹⁶.
- La cadena de cada L es la cola de la cadena de L\_max: la de 1024 es la de 4096 sin sus dos primeras etapas, y la de 2048 es R2 más la de 1024.
- Las rotaciones caras dan 3, 4, 4, 5 y 5 columnas para L = 256 a 4096, que es la cantidad de multiplicadores de Arquitectura.

**Punto fijo:** el NRMSE de la salida del bloque cuantizado contra overlap-save en doble precisión sobre la **misma** entrada cuantizada. Mide solo el error interno.

- Señal: 16-QAM con 2 muestras por símbolo (64 GSa/s), RRC con β = 0,1, 20 000 símbolos, una semilla. Entrada de 10 bits con pico de componente 0,95.
- W\_d = W\_t = W\_h en cada columna. Mariposas con AC\_RND\_CONV, productos con AC\_RND, saturación en todos los puntos.

| Escenario | Conservador, 16 bits | Conservador, 18 bits | Por defecto, 16 bits | Por defecto, 18 bits |
| --- | --- | --- | --- | --- |
| 200 km, R = 111, L = 256 | 1,6·10⁻³ | 4,1·10⁻⁴ | 4,9·10⁻⁴ | 1,2·10⁻⁴ |
| 1000 km, R = 559, L = 2048 | 4,7·10⁻³ | 1,2·10⁻³ | 4,5·10⁻⁴ | 1,1·10⁻⁴ |
| 2000 km, R = 1117, L = 4096 | 6,6·10⁻³ | 1,7·10⁻³ | 6,5·10⁻⁴ | 1,6·10⁻⁴ |

Ninguna de estas combinaciones saturó. Para comparar, el error propio del método es de 2·10⁻⁴ a 1,6·10⁻³ entre 100 y 2000 km, con 16-QAM a 2 muestras por símbolo.

- **Mitad sin el bit extra:** con L = 256 y L = 4096 hubo 3 y 5 saturaciones, que con L = 4096 dejan el NRMSE en 1,4·10⁻³ aun con 18 bits.
- **Sin escalado en la FFT:** satura en cientos de miles de puntos, con NRMSE de 0,8 a 0,96.

**Con los datos de la ZCU208** (entrada de 14 bits, twiddles y H̄ de 18, escalado por defecto), con 2 y 1,2 muestras por símbolo. Las columnas de W\_d son el NRMSE contra la referencia en punto flotante de la misma entrada ya cuantizada:

| Escenario | Error de cuantizar la entrada a 14 bits | Interno, W\_d = 18 | Interno, W\_d = 20 | Interno, W\_d = 22 |
| --- | --- | --- | --- | --- |
| 2 sps (64 GSa/s), 200 km, L = 256 | 1,1·10⁻⁴ | 1,2·10⁻⁴ | 3,1·10⁻⁵ | 9,7·10⁻⁶ |
| 2 sps (64 GSa/s), 2000 km, L = 4096 | 1,1·10⁻⁴ | 1,6·10⁻⁴ | 4,1·10⁻⁵ | 1,3·10⁻⁵ |
| 1,2 sps (72 GSa/s), 200 km, L = 512 | 1,1·10⁻⁴ | 9,8·10⁻⁵ | 2,5·10⁻⁵ | 9,0·10⁻⁶ |
| 1,2 sps (72 GSa/s), 2000 km, L = 4096 | 1,1·10⁻⁴ | 1,6·10⁻⁴ | 4,2·10⁻⁵ | 1,3·10⁻⁵ |

No hubo saturaciones en ningún caso, incluido 1,2 muestras por símbolo. De acá sale la elección de W\_d = 20: es el primer ancho en que el error interno queda claramente por debajo del de la entrada.

**Lo que falta probar:** el término de β₃, 120 GSa/s, otras semillas y modulaciones, y la salida recortada a 14 bits. Cuando exista `quantization.py`, estos resultados tienen que reproducirse con él.

## Respuestas a las preguntas del pedido

1. **¿IP de Xilinx o FFT propia?** Propia.
   - La IP en Pipelined Streaming tiene un modelo C bit-accurate listo para usar (PG109, *C Model*). Pero es una caja negra: no hay especificación por etapa para escribir en `ac_fixed`.
   - Con SSR > 1, que en la ZCU208 es obligatorio, cambia la aritmética (twiddles de 19 bits, otro redondeo) y pierde la configuración en ejecución de NFFT (PG109).
   - Su IFFT pide entrada en orden natural, lo que obliga a reordenar.
   - La propia se especifica nodo por nodo y da los mismos bits para cualquier P.
2. **¿Radix-2² o radix-2 con P > 1?** Radix-2². Para L = 4096 son 5 multiplicadores por transformada y carril contra 10 de radix-2, y los dos dan el mismo grafo con otras rotaciones. Radix-2³ y radix-2^k reducen el costo de algunas rotaciones (Garrido), pero no la cantidad de multiplicadores generales en este rango.
3. **¿Cómo se cambia N en ejecución?** Decidido: no se cambia; N\_CD ∈ {512, 2048} se fija al sintetizar y en ejecución solo cambia H̄. Si en el futuro hiciera falta, se haría salteando las primeras etapas de la FFT y las últimas de la IFFT. Los multiplicadores A y B cambian de tabla según L sea par o impar (Arquitectura). El modelo corre la cadena de L, porque una etapa salteada pasa el dato exacto. Lo que sí tiene que modelar es el transitorio de la reconfiguración (Flujo continuo).
4. **¿Hace falta reordenar?** No. La FFT DIF entrega bit invertido, H̄ se carga ya permutado y la IFFT DIT acepta bit invertido y devuelve orden natural.
5. **¿Qué escalado?** Un vector de desplazamientos por etapa que suma log₂L entre FFT e IFFT. Por defecto, ⌊log₂L/2⌋ + 1 bits en la FFT y el resto en la IFFT. Que |H̄| = 1 es lo que permite repartir así sin cambiar la potencia (Aritmética bit a bit).
6. **¿Buffer de entrada?** Una RAM de L\_max = 4096 palabras complejas de 28 bits, repartida en 16 bancos (opción A) o en 8 bancos de doble reloj (opción B) (Detalle de cada opción).
7. **¿Qué copiar de Fiber-on-Chip?** Que el hardware vea solo parámetros normalizados: N, H̄ y el escalado. f\_s, D, λ y z los usa el host para calcular H̄, con la f\_s **emulada**. FoC corre a 100 MHz con un carril y expresa la física normalizada al período de muestra (DGD en fracciones de T\_s, ruido de fase con ΔfT\_s).
8. **Recursos y tasa:** para la ZCU208, en Comparación de las opciones: de 228 a 456 DSP según la opción, para 1,47456 GSa/s.
9. **Parámetros nuevos:** en la tabla siguiente.

### Por qué no la arquitectura de Jiang

Jiang et al. usan una FFT e IFFT **radix-4 totalmente paralelas**: calculan los L puntos de cada transformada en un solo ciclo. Ese diseño resuelve un problema distinto del nuestro y no entra en la ZCU208.

**Lo que implementan (§III y Tablas I y II):**

- **Dispositivo:** una Virtex UltraScale+ XCVU9P, grado -1.
- **Tamaño:** N = 128 y L = 256, fijos.
- **FFT:** núcleos radix-4 totalmente paralelos generados con Spiral, de 18 bits.
- **Caudal:** 128 carriles a 312,5 MHz, o sea 40 GSa/s.
- **Recursos y latencia:** el 63,86 % de los DSP del chip y unos 53 ciclos (unos 170 ns).
- **Control:** H̄ precalculado y guardado en ROM; la distancia se cambia por JTAG, eligiendo otra dirección de la ROM.
- **Datos:** la entrada sale de una ROM y la salida la captura una PC (co-simulación con Matlab, §IV-A).

**Por qué no sirve acá:**

| Aspecto | Jiang | La CD en la ZCU208 | Consecuencia |
| --- | --- | --- | --- |
| Puntos por ciclo | 256 (toda la FFT en un ciclo) | 16 (2 × 8, por el overlap-save) | Una FFT totalmente paralela tendría 16 veces el caudal necesario. Las arquitecturas segmentadas (SDF y MDF) reparten el mismo grafo en el tiempo y usan el hardware que el caudal pide |
| DSP | 63,86 % de 6 840, unos 4 370 | 4 272 en todo el chip, compartidos con los demás bloques | Solo la CD de Jiang ya no entra en el XCZU48DR |
| Tamaño de bloque | L = 256, R ≤ 128 | L = 4096, R hasta unos 1 063 (3,2T a 20 km) | Una FFT totalmente paralela crece como L·log L: con L = 4096 sería unas 24 veces más grande (estimación mía) |
| Interfaz | Entrada desde ROM, sin conversores | Flujo continuo de 8 muestras por ciclo desde el ADC y hacia el DAC | Hace falta el buffer de entrada, la FIFO de salida y el control en bordes de bloque |
| Aritmética | La fija el generador Spiral; sin escalado, con entrada de 10 bits sobre 18 | Especificada nodo por nodo, con escalado por etapa | La nuestra se puede replicar bit a bit en `ac_fixed` |

**Lo que sí tomamos de Jiang:** el overlap-save con L = 2N, H̄ con la fase lineal de τ = N/2 (ec. 7), los 3 DSP por multiplicador complejo (Tabla II) y el NRMSE contra una referencia de FFT completa como métrica (ec. 8). La XCVU9P tiene 6 840 DSP ([Aldec](https://aldec.com/en/products/emulation/hes_fpga_boards/virtex_ultrascale_plus/hes_xcvu9p_qdr)).

## Parámetros para `HardwareParams`

Se dividen en dos grupos: los que se fijan al sintetizar y los que se cargan en ejecución con cada configuración. Los nombres son una propuesta.

| Parámetro | Cuándo se fija | Valor para la ZCU208 | Para qué |
| --- | --- | --- | --- |
| `N_CD` | Síntesis | 512 o 2048 (por defecto, a definir) | L = 2·N\_CD; dimensiona etapas, FIFO y tablas |
| `P_sys` | Síntesis | 8 | Muestras por ciclo en la interfaz del bloque |
| `f_clk` | Síntesis | 184,32 MHz | Reloj del sistema; R = P\_sys·f\_clk = 1,47456 GSa/s |
| `P_cd` | Síntesis | 16 (opción A) u 8 (opción B) | Carriles del núcleo; no cambia los bits |
| `clk_mult_cd` | Síntesis | 1 (opción A) o 2 (opción B) | Reloj del núcleo = clk\_mult\_cd · f\_clk |
| `W_in` | Síntesis | 14 | Ancho de la entrada, Q1 |
| `W_d` | Síntesis | 20 | Ancho interno de datos, Q2 |
| `W_t` | Síntesis | 18 | Ancho de twiddles, Q1 (≤ 18 por el DSP48E2) |
| `W_h` | Síntesis | 18 | Ancho de H̄, Q1 (≤ 18 por el DSP48E2) |
| `W_out` | Síntesis | 14 | Ancho de la salida al DAC |
| `rnd_butterfly` | Síntesis | AC\_RND\_CONV | Redondeo después del desplazamiento |
| `rnd_mult` | Síntesis | AC\_RND | Redondeo de rotaciones y ×H̄ |
| `ovf` | Síntesis | AC\_SAT | Desborde en todos los puntos |
| `Hbar` | Ejecución | del host, con la f\_s emulada | L valores Q1, ya en orden bit invertido |
| `shift_fft`, `shift_ifft` | Ejecución | “mitad + 1” | Vectores de log₂L desplazamientos que suman log₂L |
| Chequeo R ≤ N\_CD | Host, al configurar | — | Rechaza distancias o tasas fuera de alcance |

El modelo también necesita reproducir dos salidas del hardware: el **contador de saturaciones** por transformada y el **índice de bloque k₀** en que entra en vigor un H̄ o un escalado nuevo.

## Preguntas para el equipo

- [x] Respondida: el diseño se parametriza hasta 3,2T y N\_CD ∈ {512, 2048} cubre ese rango. Falta solo elegir qué versión se sintetiza primero.
- [ ] ¿Se confirma el rango de operación propuesto (60 a 240 GBd nominal, hasta \~480; 0 a 10 km nominal, hasta 20 km)? ¿Interesa también interconexión entre data centers (hasta 120 km)?
- [ ] ¿Se adopta 10⁻³ como objetivo de diseño sobre el error total, manteniendo 10⁻² como aceptación?
- [x] Respondida: la implementación final es a tasa reducida, al estilo Fiber-on-Chip, aunque el plan de trabajo diga “sincronizada a la tasa de línea”. Conviene corregir esa frase en el plan.
- [ ] El plan escribe H\_CD con signo negativo y la convención vigente es positiva. ¿Se unifica en el plan?
- [ ] ¿Cuántos DSP le tocan a la CD dentro del presupuesto de todo el emulador?
- [ ] ¿Opción A (16 muestras por ciclo a 184,32 MHz) u opción B (8 a 368,64 MHz)? ¿El equipo acepta un segundo dominio de reloj?
- [ ] El kit trae el XCZU48DR de grado -2, según la ficha de un distribuidor; conviene confirmarlo en la etiqueta del chip. Falta la síntesis de prueba que muestre si la opción B cierra a 368,64 MHz.
- [ ] ¿Confirmamos que el host calcula H̄ con la f\_s emulada?
- [x] Respondida: I y Q llegan por dos canales reales del RF Data Converter, con 8 muestras por ciclo cada uno, así que la CD recibe 8 complejas por ciclo (Interfaz con los conversores y relojes). La escala de pico queda en 0,95 como propuesta (decisión 34).
- [ ] ¿Cuántas polarizaciones pasan por el emulador? Con dos (X e Y), la CD se instancia dos veces con el mismo H̄: 456 DSP con la opción B y 852 con la A. La segunda polarización va en otro tile de ADC y necesita Multi Tile Sync.
- [ ] ¿Interesa N configurable en ejecución (Alternativa: N configurable en ejecución)? Cuesta los mismos DSP, pero suma control y cinco modos para verificar.
- [ ] ¿El vector de escalado queda configurable en ejecución o fijo por versión?
- [ ] ¿Alguien del equipo ya tiene una mariposa o un multiplicador complejo en RTL con modos de redondeo definidos para reutilizar?

## Fuentes

- E. Börjeson y P. Larsson-Edefors, [“Fiber-on-Chip: Digital Emulation of Channel Impairments for Real-Time DSP Evaluation”](https://research.chalmers.se/publication/531909/file/531909_Fulltext.pdf), *J. Lightwave Technol.*, 41(3), 2023.
- J. Jiang, C. Xie y M. Chen, “Hardware implementation of configurable chromatic dispersion model for real-time optical fiber communication simulation systems”, *J. Lightwave Technol.*, 44(12), 2026.
- AMD, *Fast Fourier Transform LogiCORE IP Product Guide* (PG109).
- AMD, *Zynq UltraScale+ RFSoC Data Sheet: Overview* (DS889).
- [AMD Zynq UltraScale+ RFSoC ZCU208 Evaluation Kit](https://www.mouser.ee/new/amd/xilinx-zynq-ultrascale-rfsoc-zcu208-kit/) (Mouser): ZU48DR, 8 ADC y 8 DAC de 14 bits.
- M. Garrido, [“A Survey on Pipelined FFT Hardware Architectures”](https://oa.upm.es/86974/), *J. Signal Processing Systems*, 94, 2022.
- M. Garrido, J. Grajal et al., “Pipelined Radix-2^k Feedforward FFT Architectures”, *IEEE Trans. VLSI Syst.*
- S. He y M. Torkelson, “A new approach to pipeline FFT processor”, *Proc. IPPS*, 1996.
- PDF del proyecto, *Fundamentos\_CD\_ISI\_golden\_model*, §4.7 y §4.8.
- AMD, [*Zynq UltraScale+ RFSoC Data Sheet: DC and AC Switching Characteristics* (DS926), MMCM Switching Characteristics](https://docs.amd.com/r/en-US/ds926-zynq-ultrascale-plus-rfsoc/MMCM-Switching-Characteristics): VCO y frecuencia máxima del MMCM en el grado -2.
- Configuración prevista del RF Data Converter en Vivado (capturas del equipo, 16 de noviembre de 2026): tiles ADC 226 y DAC 228.
