---
title: Fundamentos teóricos para el modelado de Dispersión Cromática e Interferencia Intersimbólica
author: Maria Wanda Molina
lang: es
numbersections: false
---
# 1. Introducción

El presente documento trata los fundamentos teóricos que modelan los efectos de **Dispersión Cromática e Interferencia Intersimbólica** con el fin de implementar bloques que forman parte del **Emulador de Efectos de Canal Óptico Implementado en FPGA**. Dicho emulador nace de la necesidad de probar compensadores y filtros implementados en el proyecto macro: **Analog Front-End basado en Frequency Interleaving**.

El emulador de canal toma una secuencia de muestras digitales ideales y le aplica, en cascada, modelos matemáticos de los deterioros del canal óptico. Los dos efectos tratados en este informe comparten una propiedad fundamental: ambos son lineales e invariantes en el tiempo. En consecuencia, los dos se describen completamente por respuestas al impulso $h[n]$ o, equivalentemente, por una **función de transferencia** $H(f)$, y los dos se implementan como filtros digitales.

El informe se organiza de la siguiente manera:
- La sección 2 fija el marco común de señales y sistemas y las convenciones
- La sección 3 desarrolla la Interferencia Intersimbólica (ISI)
- La sección 4 desarrolla la Dispersión Cromática (CD)

# 2. Marco común y convenciones

## 2.1 Señal en banda base compleja

En una fibra óptica, la información se transmite modificando la amplitud y la fase de una onda portadora sinusoidal. El campo óptico físico que viaja por la fibra se escribe como una señal pasabanda:

$$E(z, t) = Re\{A(z, t) e^{j 2\pi f_c t}\}$$
donde $f_c$ es la frecuencia de la portadora óptica, que ronda los 193.4 THz (equivalente a una longitud de onda $\lambda \approx 1550 nm$); $e^{j 2\pi f_c t}$ representa esa oscilación rápida de la portadora óptica; $z$ y $t$ representan la distancia recorrida a lo largo de la fibra y el tiempo, respectivamente, y $Re\{.\}$ toma la parte real de la expresión para obtener el campo físico real.

Aunque el campo físico $E(z, t)$ oscila a $193.4 THz$, toda la información transmitida está contenida únicamente en $A(z, t)$, llamada envolvente compleja:
$$A(z, t) = I(z,t)+jQ(z, t)$$
Aquí, $I$ y $Q$ son las componentes en fase y cuadratura de la señal. Para no tener que simular una portadora de terahercios, el emulador descarta el término de la portadora y trabaja únicamente sobre A (es decir, la banda base compleja). 

El emulador recibe una secuencia de muestras digitales ideales provenientes del transmisor. Para pasar la envolvente continua A a tiempo discreto, se la muestra periódicamente a una frecuencia de muestreo $f_s = 1/T_s$ (donde $T_s$ es el periodo entre muestras).

Al inicio de la fibra (posición $z = 0$), la secuencia discreta de entrada queda definida como:
$$x[n] = A(0, nT_s)$$
Además, la frecuencia de muestreo $f_s$ está directamente vinculada a la transmisión de datos mediante $f_s = sps . R_s$ donde $R_s$ es la tasa de símbolos (símbolos por segundo) y $sps$ es la cantidad de muestras por símbolo.

Al haber una portadora $f_c$, el eje de frecuencia del modelo se centra en cero. La frecuencia $f$ representa siempre la desviación respecto a la portadora. Por efecto del muestreo a tasa $f_s$, esta frecuencia relativa $f$ solo recorre el intervalo de Nyquist $[-f_s/2, f_s/2]$.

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
- En este modelo, CD afecta únicamente a la fase, es decir, es un filtro pasa-todo (magnitud constante) que no atenúa ninguna frecuencia pero introduce una fase cuadrática que hace que cada frecuencia viaje a distinta velocidad.

## 2.3 Convolución lineal y circular

En la sección anterior vimos que un canal LTI discreto (como la fibra óptica) se describe mediante una convolución lineal: cada muestra que entra deja una "cola" de respuesta de longitud igual a la memoria del filtro, sin repetirse ni envolverse. Si tenemos un bloque de entrada de $N$ muestras y un filtro con $M$ coeficientes, el resultado de su convolución lineal tiene exactamente $N + M -1$ muestras. 

Sin embargo, cuando se quiere acelerar ese cálculo pasando al dominio de la frecuencia con una DFT (o FFT) de L puntos, multiplicando los espectros y volviendo al tiempo con la IFFT, el resultado no es una convolución lineal, sino una convolución circular de longitud L.

Por la propia matemática de la DFT, trabajar con un bloque de L puntos equivale a asumir que las señales son periódicas con L muestras. Si el resultado real de la convolución lineal mide N + M -1 muestras, pero la FFT tiene un tamaño L < N + M -1, la salida simplemente no entra en la ventana de L puntos. Lo que sobra de las colas al final del bloque "da la vuelta" y se suma encima de las primeras muestras del comienzo del bloque. A esa superposición de las colas sobre el inicio se la llama aliasing temporal y corrompe las primeras muestras del bloque.

Para que la multiplicación en frecuencia mediante FFT dé exactamente el mismo resultado que la convolución lineal del canal, el tamaño L de la FFT debe ser lo suficientemente grande como para alojar toda la respuesta sin que dé la vuelta:

$$ L \geq N + M -1$$
En la práctica, esto se logra mediante el relleno de ceros (zero-padding): tanto al bloque de señal como al filtro se les agregan ceros al final hasta alcanzar el tamaño L (normalmente elegido como una potencia de 2 para aprovechar la FFT). Al dejar ese espacio libre de ceros, las colas caen dentro del margen vacío y no pisan el principio del bloque.

Esta condición es la base de la implementación en frecuencia de los efectos mediante el algoritmo overlap-save. Como una transmisión óptica es un flujo continuo muy largo, se la divide en bloques y se usa una FFT de tamaño $L = 2N$ para procesar bloques de N muestras nuevas. En cada paso, se arma un vector de $2N$ muestras juntando las N muestras del bloque anterior con las N muestras nuevas, se aplica la FFT, se multiplica por la respuesta en frecuencia de la fibra y se vuelve con la IFFT. Las primeras N muestras de la salida quedan contaminadas por el aliasing temporal de la convolución circular y se descartan; las últimas N muestras quedan limpias (equivalentes a la convolución lineal) y se entregan como salida válida.

# 3. Interferencia Intersimbólica

Cuando se transmiten datos digitales, enviamos una secuencia de símbolos uno detrás de otro. La interferencia intersimbólica (ISI) ocurre cuando la energía de un símbolo se "desparrama" en el tiempo e invade los instantes de muestreo de los símbolos vecinos. Como resultado, al momento de leer un símbolo en el receptor, su valor aparece contaminado por los símbolos que llegaron antes o después. 

Se pueden identificar los siguientes orígenes físicos principales de ISI lineal en la cadena de transmisión:
- Componentes como el DAC, el driver, modulador, el fotodetector, el TIA (amplificador de transimpedancia) y el ADC no responden de forma infinitamente rápida, por lo que se comportan como filtros pasa-bajos. Al recortar las frecuencias altas de la señal, los pulsos se redondean y se ensanchan en el tiempo.
- Tanto los componentes electrónicos/optoelectrónicos como las pistas físicas de interconexión no tienen una respuesta perfectamente plana; presentan ondulaciones (ripple) en su ganancia y su fase a lo largo de la frecuencia, lo que deforma los pulsos.
- Cuando hay desadaptación de impedancias en las conexiones eléctricas o líneas de transmisión, parte de la señal rebota y vuelve con retardo, generando ecos que se suman sobre símbolos posteriores.
- A lo largo de la red óptica, la señal atraviesa múltiples multiplexores y conmutadores ópticos reconfigurables (ROADM) en serie. Cada uno recorta ligeramente los bordes del espectro óptico y el efecto acumulado estrecha el ancho de banda efectivo.

En lugar de intentar programar un modelo físico separado y complejo para un DAC, un TIA o un ROADM en particular, el bloque de ISI genérica adopta un enfoque unificado: ofrece un filtro lineal configurable. Cambiando sus coeficientes, este único bloque permite reproducir cualquier efecto físico e inyectar respuestas arbitrarias de prueba para evaluar algoritmos de ecualización.

# 4. Dispersión Cromática

*Sección pendiente de redacción.*
