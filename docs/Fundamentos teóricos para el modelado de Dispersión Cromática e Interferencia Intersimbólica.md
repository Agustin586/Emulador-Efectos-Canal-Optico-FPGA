---
title: Fundamentos teóricos para el modelado de Dispersión Cromática e Interferencia Intersimbólica
author: Maria Wanda Molina
lang: es
numbersections: false
toc: true
toc-depth: 2
toc-title: Índice
---
\newpage

# 1. Introducción

El presente documento trata los fundamentos teóricos que modelan los efectos de **Dispersión Cromática e Interferencia Intersimbólica** con el fin de implementar bloques que forman parte del **Emulador de Efectos de Canal Óptico Implementado en FPGA**. Dicho emulador nace de la necesidad de probar compensadores y filtros implementados en el proyecto macro: **Analog Front-End basado en Frequency Interleaving**.

El emulador de canal toma una secuencia de muestras digitales ideales y le aplica, en cascada, modelos matemáticos de los deterioros del canal óptico. Los dos efectos tratados en este informe comparten una propiedad fundamental: ambos son lineales e invariantes en el tiempo. En consecuencia, los dos se describen completamente por una respuesta al impulso $h[n]$ o, equivalentemente, por una **función de transferencia** $H(f)$, y los dos se implementan como filtros digitales. Además, por ser lineales e invariantes en el tiempo, pueden combinarse en un único filtro, que es la base de la implementación propuesta (sección 5).

El informe se organiza de la siguiente manera:

- La sección 2 fija el marco común de señales y sistemas y las convenciones
- La sección 3 desarrolla la Interferencia Intersimbólica (ISI)
- La sección 4 desarrolla la Dispersión Cromática (CD)
- La sección 5 muestra cómo se combinan los dos efectos en un único filtro en frecuencia
- La sección 6 resume los criterios con los que se validan los modelos

# 2. Marco común y convenciones

## 2.1 Señal en banda base compleja

En una fibra óptica, la información se transmite modificando la amplitud y la fase de una onda portadora sinusoidal [1]. El campo óptico físico que viaja por la fibra se escribe como una señal pasabanda:

$$E(z, t) = Re\{A(z, t) e^{j 2\pi f_c t}\}$$
donde $f_c$ es la frecuencia de la portadora óptica, que ronda los 193.4 THz (equivalente a una longitud de onda $\lambda \approx 1550 nm$); $e^{j 2\pi f_c t}$ representa esa oscilación rápida de la portadora óptica; $z$ y $t$ representan la distancia recorrida a lo largo de la fibra y el tiempo, respectivamente, y $Re\{.\}$ toma la parte real de la expresión para obtener el campo físico real.

Aunque el campo físico $E(z, t)$ oscila a $193.4 THz$, toda la información transmitida está contenida únicamente en $A(z, t)$, llamada envolvente compleja:
$$A(z, t) = I(z,t)+jQ(z, t)$$
Aquí, $I$ y $Q$ son las componentes en fase y cuadratura de la señal. Para no tener que simular una portadora de terahercios, el emulador descarta el término de la portadora y trabaja únicamente sobre A (es decir, la banda base compleja).

La fibra transporta dos polarizaciones ortogonales, X e Y, y cada una tiene su propia envolvente compleja. Por eso la señal completa se representa con cuatro canales reales: XI, XQ, YI e YQ.

El emulador recibe una secuencia de muestras digitales ideales provenientes del transmisor. Para pasar la envolvente continua A a tiempo discreto, se la muestra periódicamente a una frecuencia de muestreo $f_s = 1/T_s$ (donde $T_s$ es el periodo entre muestras).

Al inicio de la fibra (posición $z = 0$), la secuencia discreta de entrada queda definida como:
$$x[n] = A(0, nT_s)$$
Además, la frecuencia de muestreo $f_s$ está directamente vinculada a la transmisión de datos mediante $f_s = sps \cdot R_s$, donde $R_s$ es la tasa de símbolos (símbolos por segundo) y $sps$ es la cantidad de muestras por símbolo.

Al haber una portadora $f_c$, el eje de frecuencia del modelo se centra en cero. La frecuencia $f$ representa siempre la desviación respecto a la portadora. Por efecto del muestreo a tasa $f_s$, esta frecuencia relativa $f$ solo recorre el intervalo de Nyquist $[-f_s/2, f_s/2)$.

## 2.2 Sistemas LTI discretos

Un sistema LTI discreto queda completamente definido por su respuesta al impulso $h[n]$. Si a la entrada se le inyecta la señal discreta $x[n]$ (la envolvente compleja muestreada vista en la sección 2.1), la salida $y[n]$ se obtiene mediante la convolución, descripta matemáticamente de la siguiente manera:
$$y[n]=\sum_k{h[k]x[n-k]}$$
En términos intuitivos, cada muestra de salida $y[n]$ es una suma ponderada de la muestra actual y de muestras desplazadas de la entrada, usando como pesos los valores h[k].

Para analizar cómo afecta el sistema a cada frecuencia relativa $f$, se aplica la transformada de Fourier en tiempo discreto (DTFT) sobre $h[n]$, obteniendo la respuesta en frecuencia:
$$H(f) = \sum_{k} h[k]\, e^{-j 2\pi f k T_s}$$
Aquí, $T_s$ es el periodo de muestreo. Si escribimos $H(f)$ en forma polar:
$$H(f) = |H(f)|\, e^{j\varphi(f)}$$
aparecen tres conceptos clave para entender qué le hace el canal a la señal:

* **Respuesta en magnitud $|H(f)|$** indica cuánto se atenúa o amplifica cada componente de frecuencia.
* **Respuesta en fase $\varphi(f)$** representa el cambio de fase que introduce el sistema en cada frecuencia.
* **Retardo de grupo $\tau(f)$** se define a partir de la derivada de la fase respecto de la frecuencia:
$$\tau(f) = -\frac{1}{2\pi} \frac{d\varphi}{df}$$
Físicamente, indica cuánto tarda en llegar la energía de las componentes ubicadas alrededor de la frecuencia $f$.

Para emular los efectos anteriormente mencionados, es importante saber cuándo un filtro deforma la señal. La entrada no sufre deformaciones cuando:

1. Su magnitud $|H(f)|$ es constante, lo que significa que trata a todas las frecuencias por igual en amplitud.
2. Su fase $\varphi(f)$ es lineal, es decir, una recta respecto a $f$, lo que hace que su derivada (retardo de grupo $\tau(f)$) sea constante. 

En ese caso ideal, el sistema solo escala y retrasa la señal en bloque, sin alterar su forma.

Por lo tanto, aparece la deformación cuando la magnitud no es plana o cuando la fase no es lineal. Si distintas frecuencias se atenúan de manera desigual o llegan en instantes de tiempo diferentes, los pulsos de los símbolos se ensanchan o distorsionan e invaden a los símbolos vecinos.

Con estas definiciones, se distinguen los dos fenómenos:

- ISI genérica puede alterar tanto la magnitud como la fase de la señal
- En este modelo, CD afecta únicamente a la fase, es decir, es un filtro pasa-todo (magnitud constante) que no atenúa ninguna frecuencia, pero introduce una fase cuadrática que hace que cada frecuencia viaje a distinta velocidad.

## 2.3 Convolución lineal y circular

En la sección anterior vimos que un canal LTI discreto (como la fibra óptica) se describe mediante una convolución lineal: cada muestra que entra deja una "cola" de respuesta de longitud igual a la memoria del filtro, sin repetirse ni envolverse. Si tenemos un bloque de entrada de $N$ muestras y un filtro con $M$ coeficientes, el resultado de su convolución lineal tiene exactamente $N + M -1$ muestras. 

Sin embargo, cuando se quiere acelerar ese cálculo pasando al dominio de la frecuencia con una DFT (o FFT) de L puntos, multiplicando los espectros y volviendo al tiempo con la IFFT, el resultado no es una convolución lineal, sino una convolución circular de longitud L [4].

Por la propia matemática de la DFT, trabajar con un bloque de L puntos equivale a asumir que las señales son periódicas con L muestras. Si el resultado real de la convolución lineal mide N + M -1 muestras, pero la FFT tiene un tamaño L < N + M -1, la salida simplemente no entra en la ventana de L puntos. Lo que sobra de las colas al final del bloque "da la vuelta" y se suma encima de las primeras muestras del comienzo del bloque. A esa superposición de las colas sobre el inicio se la llama aliasing temporal y corrompe las primeras muestras del bloque.

Para que la multiplicación en frecuencia mediante FFT dé exactamente el mismo resultado que la convolución lineal del canal, el tamaño L de la FFT debe ser lo suficientemente grande como para alojar toda la respuesta sin que dé la vuelta:

$$ L \geq N + M -1$$
Una transmisión óptica es un flujo continuo muy largo, así que se la divide en bloques. Hay dos formas de obtener la convolución lineal a partir de bloques procesados con la FFT:

* **Overlap-add:** evita el aliasing. Se agregan ceros al bloque de señal y al filtro hasta cumplir $L \geq N + M - 1$, y las colas de cada bloque se suman al comienzo del siguiente.
* **Overlap-save:** permite el aliasing, pero solo en muestras que después se descartan. La señal no se rellena con ceros, sino que cada bloque se solapa con el anterior.

El emulador usa **overlap-save**. Con una FFT de $L$ puntos y un solape de $V$ muestras, cada bloque se procesa de la siguiente manera:

1. Se arma un vector de $L$ muestras con las últimas $V$ muestras del vector anterior seguidas de $N = L - V$ muestras nuevas.
2. Se aplica la FFT, se multiplica por la respuesta en frecuencia del filtro y se vuelve al tiempo con la IFFT.
3. Se descartan las primeras $V$ muestras de la salida, que son las contaminadas por el aliasing temporal, y se entregan las $N$ restantes, que coinciden con la convolución lineal.

Como el aliasing de un filtro de $M$ coeficientes ocupa las primeras $M - 1$ muestras, la condición para que el resultado sea correcto es que el solape las cubra:

$$V \geq M - 1$$

En el proyecto se adopta $L = 128$ y $V = 32$: cada bloque toma 32 muestras previas y 96 nuevas, es decir, un solape del 25 %. Un caso particular frecuente en la bibliografía es $L = 2N$, con un solape del 50 % [6]. Reducir el solape aprovecha mejor cada FFT, y es posible porque las respuestas de los efectos emulados son cortas (sección 4.5).

## 2.4 Escenario y convenciones del proyecto

Los valores numéricos de este informe corresponden al siguiente escenario:

| Parámetro | Valor |
|---|---|
| Modulación | DP-16QAM |
| Tasa de símbolos $R_s$ | 60 GBd ($T \approx 16{,}7$ ps) |
| Muestras por símbolo $sps$ | 1,2 |
| Frecuencia de muestreo $f_s$ | 72 GS/s por polarización ($T_s \approx 13{,}9$ ps) |
| Intervalo de Nyquist | $-36$ a $+36$ GHz |
| Pulso | RRC con roll-off 0,1 (la señal ocupa $\pm 33$ GHz) |
| Fibra | G.652.D, $\lambda = 1550$ nm, $z$ de 0 a 10 km |
| Dispersión acumulada $D z$ | 0 a 200 ps/nm |
| Parámetros configurables de la CD | $D$, $S$ y $z$ |

Se adoptan además las siguientes convenciones:

* **Unidades:** SI en todas las ecuaciones.
* **Transformada:** $X[k] = \sum_n x[n]\, e^{-j 2\pi k n / L}$, la misma que usa `numpy.fft`.
* **Propagación:** cada componente espectral se multiplica por $e^{-j\beta(\omega)z}$. Con esta elección, la fase de $H_{CD}(f)$ resulta positiva para $D > 0$ (sección 4.4).

Existen textos que usan el signo opuesto y ambas opciones son válidas, pero el emulador y el compensador de dispersión que se quiera probar deben usar la misma. De lo contrario, el compensador duplica la dispersión en lugar de anularla.

# 3. Interferencia Intersimbólica

## 3.1 Origen físico

Cuando se transmiten datos digitales, enviamos una secuencia de símbolos uno detrás de otro. La interferencia intersimbólica (ISI) ocurre cuando la energía de un símbolo se "desparrama" en el tiempo e invade los instantes de muestreo de los símbolos vecinos. Como resultado, al momento de leer un símbolo en el receptor, su valor aparece contaminado por los símbolos que llegaron antes o después. 

Se pueden identificar los siguientes orígenes físicos principales de ISI lineal en la cadena de transmisión:

- Componentes como el DAC, el driver, el modulador, el fotodetector, el TIA (amplificador de transimpedancia) y el ADC no responden de forma infinitamente rápida, por lo que se comportan como filtros pasa-bajos. Al recortar las frecuencias altas de la señal, los pulsos se redondean y se ensanchan en el tiempo.
- Tanto los componentes electrónicos/optoelectrónicos como las pistas físicas de interconexión no tienen una respuesta perfectamente plana; presentan ondulaciones (ripple) en su ganancia y su fase a lo largo de la frecuencia, lo que deforma los pulsos.
- Cuando hay desadaptación de impedancias en las conexiones eléctricas o líneas de transmisión, parte de la señal rebota y vuelve con retardo, generando ecos que se suman sobre símbolos posteriores.
- A lo largo de la red óptica, la señal atraviesa múltiples multiplexores y conmutadores ópticos reconfigurables (ROADM) en serie. Cada uno recorta ligeramente los bordes del espectro óptico y el efecto acumulado estrecha el ancho de banda efectivo.

En lugar de intentar programar un modelo físico separado y complejo para un DAC, un TIA o un ROADM en particular, el bloque de ISI genérica adopta un enfoque unificado: ofrece un filtro lineal configurable. Cambiando sus coeficientes, este único bloque permite reproducir cualquiera de estos efectos lineales e inyectar respuestas arbitrarias de prueba para evaluar algoritmos de ecualización.

## 3.2 Criterio de Nyquist y ausencia de ISI

Supongamos que llamamos $p(t)$ a la respuesta total de toda la cadena (la convolución de las respuestas del conformador de pulso en el transmisor, el canal y el filtro del receptor) y $T$ al periodo de símbolo. Si el receptor muestrea la señal justo en los instantes $t = nT$, el valor que lee es:

$$r[n] = \underbrace{a_n\, p(0)}_{\text{símbolo deseado}} + \underbrace{\sum_{m \neq n} a_m\, p\big((n - m)T\big)}_{\text{ISI}} + \text{ruido}$$

Donde:

- $a_n p(0)$ es el símbolo que queremos leer en el instante $n$, multiplicado por el valor central del pulso.
- $\sum_{m \neq n} a_m\, p((n - m)T)$ es la ISI, es decir, la suma de los "restos" de todos los demás símbolos anteriores y posteriores ($m \neq n$) evaluados en nuestro instante de muestreo.
- **Ruido:** perturbación aleatoria que se suma al enlace.

Para que el término de ISI desaparezca por completo, cada pulso $p(t)$ debe valer cero en todos los múltiplos enteros de $T$ donde se muestrean los demás símbolos, y ser distinto de cero únicamente en el origen ($t=0$):

$$p(nT) = p(0)\delta[n]$$
No hace falta que el pulso sea cero en todo instante de tiempo; solo importa que cruce por cero exactamente en los instantes de muestreo de los vecinos [3].

El criterio de Nyquist también se expresa en el dominio de la frecuencia: la suma de todas las réplicas espectrales del pulso desplazadas cada $1/T$ debe ser constante:

$$\sum_k P(f-k/T) = constante$$
El pulso coseno realzado cumple el criterio de Nyquist y suele implementarse dividiéndolo en un par de filtros de raíz coseno realzado (RRC), uno en el transmisor y otro en el receptor.

Aparece ISI en el canal cuando se introduce cualquier filtro adicional que no sea una ganancia constante o un retardo puro (que se corrige ajustando el instante de muestreo), ya que en general rompe la condición de cruces por cero en $nT$ y de suma espectral constante.

## 3.3 Función de transferencia

El bloque de ISI genérica se define mediante dos expresiones equivalentes:

* En el dominio del tiempo:
$$y[n] = \sum_{k=0}^{K-1} h[k]\, x[n - k]$$
Cada muestra de salida $y[n]$ se obtiene multiplicando la muestra actual de entrada $x[n]$ y las $K-1$ muestras anteriores por los pesos $h[k]$ (coeficientes o taps del filtro) y se suma todo.

- En el dominio de la frecuencia:
$$H_{\text{ISI}}(f) = \sum_{k=0}^{K-1} h[k]\, e^{-j 2\pi f k T_s}$$
Es la transformada de Fourier en tiempo discreto (DTFT) de los coeficientes $h[k]$, donde $T_s$ es el periodo de muestreo. Nos dice cómo el filtro modifica la amplitud y la fase de cada frecuencia $f$.

Cuando se mira la lista de coeficientes $h[0], h[1], ..., h[K-1]$, no todos cumplen el mismo rol. Se dividen en tres partes alrededor del coeficiente más grande:

1. **Cursor principal** ($h[k_0]$) es el coeficiente de mayor magnitud ($k_0 = \arg\max_k |h[k]|$). Representa la componente principal del símbolo que queremos transmitir. El índice $k_0$ introduce un retardo fijo de $k_0$ muestras en la señal. Ese desplazamiento temporal no es ISI (no deforma ni mezcla símbolos, solo corre toda la señal en el tiempo) y debe descontarse al momento de alinear y comparar la entrada con la salida.
2. **Pre-cursores** ($k<k_0$) son todos los coeficientes ubicados antes del cursor principal. Representan energía que se adelanta respecto del pico principal y afectan a los símbolos anteriores.
3. **Post-cursores** ($k>k_0$) son todos los coeficientes ubicados después del cursor principal. Representan energía que se atrasa respecto del pico principal: la "cola" del pulso o los ecos retardados que se suman sobre los símbolos posteriores.

Los coeficientes están separados por un período de muestreo $T_s$, no por un período de símbolo. Con $sps = 1{,}2$, correrse un coeficiente equivale a $1/1{,}2 \approx 0{,}83$ símbolos, por lo que los coeficientes no caen sobre los instantes de muestreo de los símbolos vecinos. La ISI que ve cada símbolo depende de la respuesta total $p(t)$ evaluada en $nT$, no de un coeficiente individual.

## 3.4 Tipo de filtro y normalización

El modelo de ISI genérica tiene cuatro propiedades clave:

* **FIR (Respuesta Finita al Impulso):** es siempre estable y tiene longitud finita, por lo que se puede implementar de forma directa en hardware.
* **Causal:** el retardo del cursor principal $k_0$ absorbe la parte previa de la respuesta al impulso.
* **No necesariamente de fase lineal:** puede deformar tanto la magnitud como la fase.
* **Coeficientes reales o complejos:** si son reales, $|H(f)|$ es simétrica respecto de la portadora y el mismo filtro real se aplica por separado a cada uno de los cuatro canales (XI, XQ, YI, YQ). Si son complejos, se pueden modelar respuestas asimétricas, como la de un filtro óptico descentrado respecto de la portadora.

Los tres perfiles de la sección 3.5 tienen coeficientes reales. El desbalance entre I y Q queda fuera de este modelo: su salida depende también del conjugado de la entrada ($y = \alpha x + \gamma x^*$), algo que ningún filtro $h[k]$, ni siquiera complejo, puede representar en general.

En cuanto a la normalización, una opción habitual es la normalización por energía:
$$\sum_{k} |h[k]|^2 = 1$$
Conserva la potencia media solo si el espectro de la señal es plano en todo el intervalo de Nyquist. En general, el factor por el que cambia la potencia es

$$G = \frac{\int_{-f_s/2}^{f_s/2} S_x(f)\,|H(f)|^2\,df}{\int_{-f_s/2}^{f_s/2} S_x(f)\,df}$$

donde $S_x(f)$ es la densidad espectral de potencia de la entrada. Con 1,2 muestras por símbolo la señal no ocupa toda la banda, y un pasa-bajos atenúa sobre todo la zona donde hay poca señal. Por eso, con los perfiles de la sección 3.5 normalizados por energía, la potencia aumenta entre 0,3 y 0,8 dB aproximadamente. Si se necesita ganancia unitaria exacta, para no modificar la relación señal a ruido (SNR) fijada por el bloque de AWGN, hay que dividir los coeficientes por $\sqrt{G}$.

Como alternativa, cuando interesa leer directamente la amplitud relativa de los ecos, se puede normalizar el cursor principal a $h[k_0] = 1$.

## 3.5 Perfiles disponibles

Se definen tres perfiles pasa-bajos con ancho de banda $B$ a $-3$ dB: Gaussiano, Bessel y Butterworth. Cambiar de perfil no modifica el hardware, solo los valores que se cargan. Sus respuestas en frecuencia son:

* **Gaussiano:**
$$H_G(f) = \exp\left(-\frac{\ln 2}{2}\,\frac{f^2}{B^2}\right)$$

* **Bessel** de orden $m = 4$, donde $a \approx 2{,}114$ es la constante que ubica el punto de $-3$ dB en $f = B$:
$$H_{Be}(f) = \frac{\theta_4(0)}{\theta_4(j a f/B)}, \qquad \theta_4(s) = s^4 + 10s^3 + 45s^2 + 105s + 105$$

* **Butterworth** de orden $m$, cuya magnitud es:
$$|H_{Bu}(f)| = \frac{1}{\sqrt{1 + (f/B)^{2m}}}$$

Las diferencias principales están en la fase y en la causalidad:

| Perfil | Naturaleza y fase | Cursor $k_0$ (como FIR) | Rol en el modelo |
|:-----|:--------------|:-------|:--------|
| **Gaussiano** | Simétrico, **fase lineal exacta**. La ISI proviene solo del recorte de magnitud y se reparte por igual entre pre y post-cursores. | Centrado. | **Validación y referencia** (fórmula cerrada, demasiado benigno para un ensayo real). |
| **Bessel** | Prototipo analógico **causal** con **retardo de grupo máximamente plano** (fase casi lineal en banda), más un retardo físico con parte fraccionaria. | Primeros coeficientes. | **Componente real** con retardo casi constante. |
| **Butterworth** | Prototipo analógico **causal** con **magnitud máximamente plana** y caída más abrupta. Su **retardo de grupo varía en banda**, lo que suma **ISI por fase** y sobrepico. | Primeros coeficientes. | **Estrés y distorsión de fase**. |

En Bessel y Butterworth, $m$ es la cantidad de polos: fija la pendiente de caída lejos de la banda ($-20m$ dB/década) y, en el Butterworth, también la distorsión de fase y el sobrepico. Se adopta $m = 4$ para los dos.

El ancho de banda se configura entre $0{,}3\,R_s$ y $0{,}5\,R_s$, con $0{,}4\,R_s$ (24 GHz) por defecto. El límite superior se debe al muestreo: con 1,2 muestras por símbolo, la frecuencia de Nyquist es $f_s/2 = 0{,}6\,R_s$. Un filtro con $B = 0{,}6\,R_s$ tendría su punto de $-3$ dB justo en el borde de la banda representable, y casi toda su caída quedaría fuera del modelo.

Los perfiles se pueden aplicar de dos maneras:

* **En el tiempo, como FIR:** se evalúa $H(f)$ en una grilla fina de frecuencias, se transforma con la IFFT y se trunca a $K$ coeficientes. En los perfiles causales se agrega antes un pequeño retardo, para no perder la oscilación previa al pulso que aparece al limitar la banda. Con $K = 12$ se cubren 10 símbolos.
* **En frecuencia:** se multiplica el espectro de cada bloque directamente por $H(f)$, sin truncar a $K$ coeficientes. Es la forma que permite combinar la ISI con la dispersión cromática (sección 5).

# 4. Dispersión Cromática

## 4.1 Origen físico

Una fibra óptica está formada por un núcleo de vidrio de sílice rodeado por un revestimiento con un índice de refracción menor, lo que mantiene a la luz guiada dentro del núcleo. Si el núcleo es ancho (fibra multimodo), la luz puede viajar en muchas configuraciones de campo distintas, llamadas modos, cada una con su propia velocidad, y el pulso se ensancha por dispersión intermodal. Las telecomunicaciones de alta velocidad utilizan fibra monomodo, con un núcleo tan delgado que soporta un único modo espacial, por lo que la dispersión intermodal desaparece.

Sin embargo, el ensanchamiento del pulso no se vuelve cero. Incluso dentro de ese único modo, la velocidad de grupo depende de la frecuencia: la señal modulada no tiene una única frecuencia, sino un conjunto de componentes espectrales, y cada una se propaga con una constante de propagación $\beta(\omega)$ que no es lineal respecto de la frecuencia angular. Ese efecto es la dispersión cromática [2].

A partir de $\beta(\omega)$, se definen dos velocidades distintas:

- Velocidad de fase, que corresponde a la velocidad de los frentes de fase de una onda sinusoidal pura:
$$v_p = \frac{\omega}{\beta}$$
- Velocidad de grupo, que es la velocidad a la que viaja la envolvente del pulso, es decir, la velocidad a la que viaja la información:
$$v_g = \left(\frac{d\beta}{d\omega}\right)^{-1}$$
Si $\beta(\omega)$ fuera lineal con $\omega$, su derivada sería constante y todas las frecuencias viajarían a la misma velocidad $v_g$. Como no lo es, $v_g$ depende de la frecuencia: las distintas componentes espectrales del pulso viajan a velocidades ligeramente diferentes y llegan al extremo de la fibra en instantes distintos, haciendo que el pulso se ensanche en el tiempo y termine invadiendo a los símbolos vecinos.

Que la velocidad de grupo varíe con la frecuencia se debe a dos contribuciones que actúan en simultáneo: la dispersión material, debido a que el índice de refracción del vidrio de sílice cambia según la longitud de onda de la luz, y la dispersión de guía de onda, debido a que la fracción de potencia que viaja por el revestimiento también cambia con la longitud de onda.

## 4.2 Desarrollo de la constante de propagación

Como el ancho de banda de la señal modulada es mucho más pequeño que la frecuencia de la portadora óptica $\omega_c$, no hace falta conocer la función exacta $\beta(\omega)$ en todo el espectro. Basta con aproximarla mediante una serie de Taylor alrededor de $\omega_c$:

$$\beta(\omega_c + \omega) \approx \beta_0 + \beta_1\,\omega + \frac{\beta_2}{2}\,\omega^2 + \frac{\beta_3}{6}\,\omega^3$$
donde $\omega$ representa la desviación de frecuencia respecto de la portadora, y cada coeficiente $\beta_m$ es la derivada $m$-ésima de $\beta$ evaluada en $\omega_c$:
$$\beta_m = \left.\frac{d^m \beta}{d\omega^m}\right|_{\omega_c}$$
Al propagarse una distancia $z$ por la fibra, cada componente espectral adquiere un factor de fase $e^{-j\beta(\omega)z}$, por lo que cada término del polinomio produce un efecto físico distinto sobre la envolvente de la señal:

- $\beta_0$ **(fase constante):** introduce un simple desplazamiento de fase global común a toda la señal, sin ningún efecto sobre la forma del pulso.
- $\beta_1 = \frac{1}{v_g}$ **(retardo de grupo común):** como es lineal con $\omega$, aporta el mismo retardo de propagación para todas las frecuencias. No deforma el pulso, simplemente traslada toda la señal entera en el tiempo. En los modelos y simulaciones se lo elimina adoptando un marco de referencia que viaja junto con el pulso a la velocidad de grupo $v_g$.
- $\beta_2$ **(dispersión de la velocidad de grupo, GVD):** es el término principal que deforma y ensancha el pulso. Al multiplicar a $\omega^2$, introduce una fase cuadrática en frecuencia: la derivada de esa fase (el retardo de grupo) varía linealmente con la frecuencia, haciendo que unas componentes espectrales se adelanten y otras se atrasen.
- $\beta_3$ **(dispersión de tercer orden):** agrega un término cúbico en frecuencia ($\omega^3$). En señales convencionales suele ser despreciable frente a $\beta_2$, pero se vuelve relevante cuando se transmiten tasas de símbolo muy altas y cuando se opera cerca de la longitud de onda de dispersión nula (donde $\beta_2 \approx 0$ y $\beta_3$ pasa a dominar el ensanchamiento).

## 4.3 Parámetros de la hoja de datos

En ingeniería de comunicaciones ópticas es habitual trabajar en términos de longitud de onda ($\lambda$, en nanómetros) en lugar de frecuencia angular ($\omega$). Por eso, las hojas de datos especifican dos parámetros:

- Parámetro de dispersión $D$ (en $ps/nm/km$): indica cuánto se ensancha un pulso (en picosegundos) por cada kilómetro de fibra y por cada nanómetro de ancho espectral de la señal.
- Pendiente de dispersión $S = \frac{dD}{d\lambda}$ (en $ps/nm^2/km$): indica qué tan rápido cambia $D$ cuando varía la longitud de onda. Alrededor de una longitud de onda de referencia $\lambda_r$ se cumple $D(\lambda) \approx D(\lambda_r) + S(\lambda - \lambda_r)$.

Para introducir los datos del fabricante en las ecuaciones del modelo en frecuencia, se utilizan las siguientes relaciones:

$$\beta_2 = -\frac{D\,\lambda^2}{2\pi c}, \qquad \beta_3 = \left(\frac{\lambda^2}{2\pi c}\right)^2 \left(S + \frac{2D}{\lambda}\right)$$

donde $c$ es la velocidad de la luz en el vacío y $\lambda$ es la longitud de onda de operación. 

Un detalle importante de la primera fórmula es el signo menos: como $\lambda$ y $c$ son positivos, $D$ y $\beta_2$ siempre tienen signos opuestos.

Los valores típicos de una fibra estándar (SSMF, G.652 a $1550nm$) son:

|Parámetro|Valor en hoja de datos|Valor en unidades del SI|
|---|---|---|
|$D$|$17\text{ ps/nm/km}$|$1{,}7 \times 10^{-5}\text{ s/m}^2$|
|$S$|$0{,}057\text{ ps/nm}^2\text{/km}$|$57\text{ s/m}^3$|
|$\beta_2$|$-21{,}7\text{ ps}^2\text{/km}$|$-2{,}17 \times 10^{-26}\text{ s}^2\text{/m}$|
|$\beta_3$|$0{,}13\text{ ps}^3\text{/km}$|$1{,}3 \times 10^{-40}\text{ s}^3\text{/m}$|

El emulador permite configurar $D$, $S$ y $z$, con una dispersión acumulada $Dz$ de hasta 200 ps/nm. Ese límite cubre el peor caso de la fibra G.652.D: la norma admite hasta 18,6 ps/nm/km a 1550 nm [7, 8], es decir, 186 ps/nm en 10 km.

Como en $1550nm$ la fibra estándar tiene $D > 0$ (y por lo tanto $\beta_2 < 0$), se dice que trabaja en régimen de dispersión anómala. Físicamente, esto significa que las frecuencias más altas (longitudes de onda más cortas) viajan más rápido que las frecuencias más bajas. En cambio, por debajo de la longitud de onda de dispersión nula (entre 1300 y 1324 nm en G.652.D [7, 8]), $D < 0$ y $\beta_2 > 0$ (dispersión normal).

## 4.4 Función de transferencia

En régimen lineal, cada componente espectral de la señal viaja por la fibra de manera independiente, acumulando un factor de fase proporcional a la distancia $z$:

$$A(z, \omega) = A(0, \omega)\, e^{-j\beta(\omega) z}$$

Como vimos en la sección 4.2, al descartar $\beta_0$ (fase global constante) y $\beta_1$ (retardo de grupo común en el marco móvil), la fibra en banda base queda descripta por la función de transferencia:

$$H_{\text{CD}}(\omega) = \exp\left[-j\left(\frac{\beta_2}{2}\omega^2 + \frac{\beta_3}{6}\omega^3\right)z\right]$$
Reemplazando $\beta_2$ y $\beta_3$, se obtiene la expresión estándar:

$$\begin{aligned}
H_{CD}(\omega) &= \exp\left[ -j \left( -\frac{D\lambda^2}{2\pi c} \frac{\omega^2}{2} + \left(\frac{\lambda^2}{2\pi c}\right)^2 \left(S + \frac{2D}{\lambda}\right) \frac{\omega^3}{6} \right) z \right] \\
&= \exp\left[ -j \left( -\frac{D\lambda^2}{4\pi c} \omega^2 + \frac{1}{6} \left(\frac{\lambda^2}{2\pi c}\right)^2 \left(S + \frac{2D}{\lambda}\right) \omega^3 \right) z \right]
\end{aligned}$$
$$H_{CD}(f) = \exp\left[ -j \left( -\frac{\pi D \lambda^2}{c} f^2 + \frac{\pi \lambda^4}{3 c^2} \left(S + \frac{2D}{\lambda}\right) f^3 \right) z \right]
$$

**Esta es la expresión que implementa el bloque de CD.** Incluye los dos términos de dispersión, y por eso el bloque recibe como parámetros tanto $D$ como $S$: $D$ determina $\beta_2$, y $S$, junto con $D$, determina $\beta_3$. La misma $H_{CD}(f)$ se aplica a las polarizaciones X e Y.

Para interpretar el signo de la convención adoptada conviene mirar solo el término cuadrático, que es el dominante:

$$H_{CD}(f)\Big|_{\beta_3 = 0} = \exp\left(+j\,\frac{\pi D \lambda^2 z}{c}\, f^2\right)$$

Al ver que el exponente es puramente imaginario, $|H_{CD}(f)| = 1$ en todas las frecuencias, por lo que la dispersión cromática no atenúa ni amplifica ninguna frecuencia (filtro pasa-todo).

El impacto de mantener $\beta_3$ se observa al derivar la fase respecto de la frecuencia para obtener el retardo de grupo:

$$\tau(\omega) = \left(\underbrace{\beta_2 \omega}_{\text{lineal}} + \underbrace{\frac{\beta_3}{2}\omega^2}_{\text{cuadrático}}\right) z$$

Con $\beta_2$ solo, el retardo de grupo varía de forma lineal con la frecuencia, por lo que el pulso se ensancha de manera simétrica. Al incluir $\beta_3$, se agrega una componente cuadrática al retardo de grupo. Físicamente, significa que el parámetro de dispersión $D$ no es constante en todo el ancho de banda de la señal: los bordes superior e inferior del espectro ven valores de $D$ ligeramente distintos debido a la pendiente $S$. El resultado es una distorsión asimétrica, con colas oscilantes de un solo lado del pulso, algo que el modelo con solo $\beta_2$ no puede reproducir.

El peso de cada término depende del escenario. En el borde de la banda de la señal (33 GHz), con 10 km de fibra estándar ($D = 17$ ps/nm/km, $S = 0{,}057$ ps/nm$^2$/km):

| Término | Retardo adicional en el borde | En períodos de símbolo |
|---|---|---|
| $\beta_2$ | 45 ps | 2,7 |
| $\beta_3$ | 0,03 ps | 0,002 |

En este rango domina $\beta_2$, pero $\beta_3$ forma parte del modelo por tres motivos:

* **Fidelidad:** el modelo queda definido por los dos parámetros que especifica la hoja de datos de la fibra, $D$ y $S$, y reproduce la asimetría que $\beta_2$ solo no puede representar.
* **Alcance:** su retardo crece con el cuadrado del ancho de banda y en forma lineal con la distancia, por lo que gana importancia con tasas de símbolo o distancias mayores.
* **Costo:** en la implementación en frecuencia no agrega operaciones al camino de datos. Solo cambia los valores de $H_{CD}$ que se calculan y se cargan.

Cabe aclarar que configurar $S = 0$ no anula $\beta_3$: queda el término $2D/\lambda$, que para la fibra estándar da $\beta_3 \approx 0{,}036\text{ ps}^3\text{/km}$.

## 4.5 Respuesta al impulso

Al aplicar la transformada inversa de Fourier a la función de transferencia de la sección 4.4 se obtiene la respuesta al impulso de la dispersión cromática. Considerando solo el término dominante, $\beta_2$, tiene una expresión cerrada:

$$h(t) = \sqrt{\frac{jc}{D\lambda^2 z}}\,\exp\left(-j\frac{\pi c\, t^2}{D\lambda^2 z}\right)$$
Esta expresión describe lo que en procesamiento de señales se conoce como un chirp. Es una exponencial compleja cuya magnitud es constante en el tiempo, mientras que su fase varía de forma cuadrática con $t$. Como la frecuencia instantánea es la derivada de la fase respecto del tiempo (dividida por $2\pi$), resulta proporcional a $t$:

$$f_i(t) = -\frac{c}{D\lambda^2 z}\, t$$
Con $D > 0$ la frecuencia instantánea decrece con el tiempo: las frecuencias altas llegan primero y las bajas después, como corresponde a la dispersión anómala. Esto coincide con la interpretación del retardo de grupo lineal vista en la sección anterior: cada componente de frecuencia "sale" de la fibra en un instante distinto.

Con $\beta_3$ la respuesta deja de ser simétrica y esta fórmula ya no es exacta. Se la usa para entender el efecto y estimar su duración, pero no para implementarlo: el bloque trabaja directamente con la $H_{CD}(f)$ completa, que incluye $\beta_3$.

Esta respuesta ideal tiene dos problemas para implementarse: es infinita y no es causal, porque se extiende hacia $t < 0$ y $t > 0$. Los dos se resuelven gracias a que la señal muestreada tiene banda limitada:

* **Longitud finita.** Al trabajar con frecuencias en $[-f_s/2, f_s/2)$, solo interesa la parte del chirp cuya frecuencia instantánea cae en ese intervalo. La cantidad de muestras que ocupa es [5]:
$$R = 2\left\lfloor \frac{|D|\lambda^2 z}{2 c T_s^2} \right\rfloor + 1$$
Para $Dz = 200$ ps/nm y $f_s = 72$ GS/s resulta $R = 9$ muestras. La condición de overlap-save de la sección 2.3 pide $V \geq R - 1 = 8$, y el solape adoptado de $V = 32$ la cumple con margen. $R$ es una estimación del largo efectivo. Se calcula solo con $\beta_2$, porque el retardo que agrega $\beta_3$ (0,03 ps) es mucho menor que un período de muestreo (13,9 ps). Fuera de esas muestras quedan colas pequeñas, que producen un error residual y son otro motivo para dejar margen.
* **Causalidad.** Se desplaza la respuesta $V/2 = 16$ muestras, de modo que su parte anticipada quede dentro del solape. En frecuencia ese desplazamiento es una fase lineal, es decir, un retardo puro que no deforma la señal:
$$\bar{H}_{CD}[k] = H_{CD}(f_k)\, e^{-j 2\pi k (V/2)/L}, \qquad f_k = \frac{k f_s}{L}, \quad k = -\frac{L}{2}, \dots, \frac{L}{2} - 1$$

La salida queda retrasada 16 muestras respecto de la entrada, y ese retardo debe descontarse al comparar ambas señales.

# 5. Combinación de CD e ISI en un único filtro

Como los dos efectos son lineales e invariantes en el tiempo, aplicarlos en cascada equivale a aplicar un único filtro cuya función de transferencia es el producto de las dos:

$$H(f) = H_{CD}(f)\, H_{ISI}(f)$$
El producto es conmutativo, así que el orden de los efectos no cambia el resultado. En la implementación por bloques, la respuesta que se carga es:

$$\bar{H}[k] = H_{CD}(f_k)\, H_{ISI}(f_k)\, e^{-j 2\pi k (V/2)/L}$$
donde $H_{CD}$ es la expresión completa de la sección 4.4, con $\beta_2$ y $\beta_3$.

La dispersión cromática ya requiere una FFT, una multiplicación por $\bar{H}[k]$ y una IFFT. Al incluir la ISI en esa misma multiplicación, el filtro FIR separado deja de ser necesario y el camino de datos no cambia: solo cambian los valores de $\bar{H}[k]$. Esto trae otras dos ventajas: el perfil de ISI se aplica sin truncarlo a $K$ coeficientes y se admiten respuestas con coeficientes complejos.

La combinación es válida bajo dos condiciones:

1. **Los dos efectos deben ser contiguos en la cadena.** Entre ellos no puede haber un bloque que agregue ruido (AWGN), que varíe en el tiempo (ruido de fase) o que no sea lineal, porque en ese caso ya no se los puede reemplazar por un único filtro.
2. **La respuesta combinada debe entrar en el solape.** Si la CD ocupa $R$ muestras y la ISI ocupa $K_{ef}$, su convolución ocupa $R + K_{ef} - 1$, por lo que se necesita al menos $V \geq R + K_{ef} - 2$. Con $R = 9$ y una respuesta de ISI de 12 muestras, se requieren 19 y hay 32 disponibles.

Cada efecto se puede desactivar por separado reemplazando su función de transferencia por 1: con $H_{ISI} = 1$ queda solo la dispersión y con $H_{CD} = 1$ queda solo la ISI.

Esta combinación es la opción propuesta para el emulador y está sujeta a confirmación del equipo, ya que depende del orden de los bloques en la cadena.

# 6. Criterios de validación

El modelo por bloques se compara contra una referencia ideal, que se obtiene aplicando $H(f)$ con una única FFT sobre toda la señal, sin dividirla ni truncar la respuesta. Se usan dos criterios:

* **Error de forma de onda:** el error cuadrático medio normalizado, calculado después de alinear las dos salidas, debe cumplir $\text{NRMSE} \leq 10^{-2}$:
$$\text{NRMSE} = \sqrt{\frac{\sum_n |y[n] - y_{ref}[n]|^2}{\sum_n |y_{ref}[n]|^2}}$$
* **Efecto sobre la constelación:** el EVM que se mide después de compensar el canal debe coincidir con el de la señal sin canal (*back-to-back*) dentro de $\pm 0{,}1$ puntos porcentuales.

Con $L = 128$ y $V = 32$, el error de forma de onda queda por debajo del límite en todo el rango de 0 a 200 ps/nm. El criterio de EVM también se cumple para la CD sola y para la ISI sola.

| Caso | NRMSE máximo |
|---|---|
| CD sola | $2{,}49 \times 10^{-3}$ |
| ISI sola, aplicada en frecuencia | $3{,}87 \times 10^{-3}$ |
| CD e ISI combinadas | $4{,}25 \times 10^{-3}$ |

# Referencias

[1] D. A. A. Mello y F. A. Barbosa, *Digital Coherent Optical Systems: Architecture and Algorithms*, Springer, 2021. Modulación, banda base y dispersión cromática.

[2] G. P. Agrawal, *Fiber-Optic Communication Systems*, Wiley. Modos y dispersión en fibras monomodo.

[3] J. G. Proakis y M. Salehi, *Digital Communications*, McGraw-Hill. ISI y criterio de Nyquist.

[4] J. G. Proakis y D. G. Manolakis, *Digital Signal Processing*, Pearson. Sistemas LTI, DFT, overlap-save y overlap-add.

[5] S. J. Savory, "Digital filters for coherent optical receivers", *Optics Express*, vol. 16, no. 2, pp. 804–817, 2008.

[6] J. Jiang, C. Xie y M. Chen, "Hardware implementation of configurable chromatic dispersion model for real-time optical fiber communication simulation systems", *J. Lightwave Technol.*, vol. 44, no. 12, pp. 4832–4840, 2026.

[7] ITU-T, Recomendación G.652, *Characteristics of a single-mode optical fibre and cable*.

[8] P. Pondillo, "Revision of Chromatic Dispersion Specification for G.652.D Fibres Explained", taller de la ITU-T, enero de 2020.