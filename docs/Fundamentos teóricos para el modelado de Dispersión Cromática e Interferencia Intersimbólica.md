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
- En este modelo, CD afecta únicamente a la fase, es decir, es un filtro pasa-todo (magnitud constante) que no atenúa ninguna frecuencia, pero introduce una fase cuadrática que hace que cada frecuencia viaje a distinta velocidad.

## 2.3 Convolución lineal y circular

En la sección anterior vimos que un canal LTI discreto (como la fibra óptica) se describe mediante una convolución lineal: cada muestra que entra deja una "cola" de respuesta de longitud igual a la memoria del filtro, sin repetirse ni envolverse. Si tenemos un bloque de entrada de $N$ muestras y un filtro con $M$ coeficientes, el resultado de su convolución lineal tiene exactamente $N + M -1$ muestras. 

Sin embargo, cuando se quiere acelerar ese cálculo pasando al dominio de la frecuencia con una DFT (o FFT) de L puntos, multiplicando los espectros y volviendo al tiempo con la IFFT, el resultado no es una convolución lineal, sino una convolución circular de longitud L.

Por la propia matemática de la DFT, trabajar con un bloque de L puntos equivale a asumir que las señales son periódicas con L muestras. Si el resultado real de la convolución lineal mide N + M -1 muestras, pero la FFT tiene un tamaño L < N + M -1, la salida simplemente no entra en la ventana de L puntos. Lo que sobra de las colas al final del bloque "da la vuelta" y se suma encima de las primeras muestras del comienzo del bloque. A esa superposición de las colas sobre el inicio se la llama aliasing temporal y corrompe las primeras muestras del bloque.

Para que la multiplicación en frecuencia mediante FFT dé exactamente el mismo resultado que la convolución lineal del canal, el tamaño L de la FFT debe ser lo suficientemente grande como para alojar toda la respuesta sin que dé la vuelta:

$$ L \geq N + M -1$$
En la práctica, esto se logra mediante el relleno de ceros (zero-padding): tanto al bloque de señal como al filtro se les agregan ceros al final hasta alcanzar el tamaño L (normalmente elegido como una potencia de 2 para aprovechar la FFT). Al dejar ese espacio libre de ceros, las colas caen dentro del margen vacío y no pisan el principio del bloque.

Esta condición es la base de la implementación en frecuencia de los efectos mediante el algoritmo overlap-save. Como una transmisión óptica es un flujo continuo muy largo, se la divide en bloques y se usa una FFT de tamaño $L = 2N$ para procesar bloques de N muestras nuevas. En cada paso, se arma un vector de $2N$ muestras juntando las N muestras del bloque anterior con las N muestras nuevas, se aplica la FFT, se multiplica por la respuesta en frecuencia de la fibra y se vuelve con la IFFT. Las primeras N muestras de la salida quedan contaminadas por el aliasing temporal de la convolución circular y se descartan; las últimas N muestras quedan limpias (equivalentes a la convolución lineal) y se entregan como salida válida.

# 3. Interferencia Intersimbólica

## 3.1 Origen físico

Cuando se transmiten datos digitales, enviamos una secuencia de símbolos uno detrás de otro. La interferencia intersimbólica (ISI) ocurre cuando la energía de un símbolo se "desparrama" en el tiempo e invade los instantes de muestreo de los símbolos vecinos. Como resultado, al momento de leer un símbolo en el receptor, su valor aparece contaminado por los símbolos que llegaron antes o después. 

Se pueden identificar los siguientes orígenes físicos principales de ISI lineal en la cadena de transmisión:
- Componentes como el DAC, el driver, el modulador, el fotodetector, el TIA (amplificador de transimpedancia) y el ADC no responden de forma infinitamente rápida, por lo que se comportan como filtros pasa-bajos. Al recortar las frecuencias altas de la señal, los pulsos se redondean y se ensanchan en el tiempo.
- Tanto los componentes electrónicos/optoelectrónicos como las pistas físicas de interconexión no tienen una respuesta perfectamente plana; presentan ondulaciones (ripple) en su ganancia y su fase a lo largo de la frecuencia, lo que deforma los pulsos.
- Cuando hay desadaptación de impedancias en las conexiones eléctricas o líneas de transmisión, parte de la señal rebota y vuelve con retardo, generando ecos que se suman sobre símbolos posteriores.
- A lo largo de la red óptica, la señal atraviesa múltiples multiplexores y conmutadores ópticos reconfigurables (ROADM) en serie. Cada uno recorta ligeramente los bordes del espectro óptico y el efecto acumulado estrecha el ancho de banda efectivo.

En lugar de intentar programar un modelo físico separado y complejo para un DAC, un TIA o un ROADM en particular, el bloque de ISI genérica adopta un enfoque unificado: ofrece un filtro lineal configurable. Cambiando sus coeficientes, este único bloque permite reproducir cualquier efecto físico e inyectar respuestas arbitrarias de prueba para evaluar algoritmos de ecualización.

## 3.2 Criterio de Nyquist y ausencia de ISI

Supongamos que llamamos $p(t)$ a la respuesta total de toda la cadena (suma de efectos del conformador de pulso en el transmisor, el canal y el filtro del receptor) y $T$ al periodo de símbolo. Si el receptor muestrea la señal justo en los instantes $t = nT$, el valor que lee es:

$$r[n] = \underbrace{a_n\, p(0)}_{\text{símbolo deseado}} + \underbrace{\sum_{m \neq n} a_m\, p\big((n - m)T\big)}_{\text{ISI}} + \text{ruido}$$

Donde:
- $a_n p(0)$ es el símbolo que queremos leer en el instante $n$, multiplicado por el valor central del pulso.
- $\sum_{m \neq n} a_m\, p((n - m)T)$ es la ISI, es decir, la suma de los "restos" de todos los demás símbolos anteriores y posteriores ($m \neq n$) evaluados en nuestro instante de muestreo.
- **Ruido:** perturbación aleatoria que se suma al enlace.

Para que el término de ISI desaparezca por completo, cada pulso $p(t)$ debe valer cero en todos los múltiplos enteros de $T$ donde se muestrean los demás símbolos, y ser distinto de cero únicamente en el origen ($t=0$):

$$p(nT) = p(0)\delta[n]$$
No hace falta que el pulso sea cero en todo instante de tiempo; solo importa que cruce por cero exactamente en los instantes de muestreo de los vecinos.

El criterio de Nyquist también se expresa en el dominio de la frecuencia: la suma de todas las réplicas espectrales del pulso desplazadas cada $1/T$ debe ser constante:

$$\sum_k P(f-k/T) = constante$$
El pulso coseno realzado cumple el criterio de Nyquist y suele implementarse dividiéndolo en un par de filtros de raíz coseno realzado (RRC), uno en el transmisor y otro en el receptor.

Aparece ISI en el canal cuando se introduce cualquier filtro adicional que no sea un retardo puro, rompiendo con la condición de cruces por cero en $nT$ y de suma espectral constante.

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

## 3.4 Tipo de filtro y normalización

El bloque de ISI genérica se implementa siempre sobre la misma arquitectura base con cuatro propiedades clave:

* FIR (Respuesta Finita al Impulso): es siempre estable y tiene longitud finita, por lo que se implementa de forma directa en hardware.
* Coeficientes complejos: permiten modelar respuestas asimétricas en frecuencia (por ejemplo, desbalances entre los canales I y Q); si los coeficientes fueran reales, la magnitud $|H(f)|$ sería necesariamente simétrica.
* Causal: el retardo del cursor principal $k_0$ absorbe la parte previa de la respuesta al impulso.
* No necesariamente de fase lineal: a diferencia de un filtro conformador ideal, aquí sí se puede deformar tanto la magnitud como la fase.

Para que el bloque no altere la potencia media de una señal de espectro aproximadamente plano (y no modifique la relación señal a ruido (SNR) fijada por el bloque de ruido AWGN) se recomienda normalizar por energía:
$$\sum_{k} |h[k]|^2 = 1$$
Como alternativa, cuando interesa leer directamente la amplitud relativa de los ecos, se puede normalizar el cursor principal a $h[k_0] = 1$.

## 3.5 Perfiles disponibles

El hardware del FIR es siempre el mismo; lo único que cambia es el vector $h[k]$ cargado. Además de permitir un vector arbitrario, se definen tres perfiles: Gaussiano, Bessel y Butterworth. Los 3 filtros pasa-bajo de ancho de banda B (a $-3dB$) se diferencian principalmente por su fase y su causalidad:

| Perfil          | Naturaleza y fase                                                                                                                                                                  | Cursor $k_0$                                     | Rol en el modelo                                                                                        |
| --------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------ | ------------------------------------------------------------------------------------------------------- |
| **Gaussiano**   | Simétrico, **fase lineal exacta**. La ISI proviene solo del recorte de magnitud y se reparte por igual entre pre y post-cursores.                                                  | Centrado en $\lfloor K/2 \rfloor$.               | **Validación y referencia** del _golden model_ (fórmula cerrada, demasiado benigno para ensayo real).   |
| **Bessel**      | Filtro IIR truncado a FIR **causal**. Tiene **retardo de grupo máximamente plano** (fase casi lineal en banda) más un retardo físico con parte fraccionaria.                       | Primeros coeficientes (tras el pre-retardo $d$). | **Perfil principal para ensayos** (por defecto: orden $m=4$, $B=0{,}6\,R_s$, $K=16$).                   |
| **Butterworth** | Filtro IIR truncado a FIR **causal**. Tiene **magnitud máximamente plana** y caída más abrupta, pero su **retardo de grupo varía en banda**, sumando **ISI por fase** y sobrepico. | Primeros coeficientes (tras el pre-retardo $d$). | **Perfil de estrés y distorsión de fase** (con $m=4\text{ a }6$ y $B \approx 0{,}3\text{–}0{,}4\,R_s$). |
En Bessel y Butterworth, $m$ representa la cantidad de polos; fija la pendiente de caída fuera de banda ($-20m$ dB/década), la distorsión de fase y el sobrepico en el Butterworth, y el largo necesario de coeficientes $K$.

Se utiliza $K = 16$ en general, y $K = 32$ cuando la banda es angosta y el orden alto ($B \leq 0,4R_s$ y $m \geq 4$) para no recortar la respuesta.

# 4. Dispersión Cromática

## 4.1 Origen físico

Una fibra óptica está formada por un núcleo cilíndrico de vidrio de sílice de radio $a$ con índice de refracción $n_1$, rodeado por un revestimiento con un índice de refracción menor, $n_2$. En las fibras estándar de índice escalonado, el índice cambia de forma abrupta en la frontera entre el núcleo y el revestimiento.

Cuando el núcleo es mucho más grande que la longitud de onda de la luz ($\lambda$), se puede usar la intuición de rayos: si un rayo golpea la frontera entre el núcleo y el revestimiento con un ángulo mayor que el ángulo crítico $\phi_c$ (dado por $\sin \phi_c = n_2 / n_1$), rebota hacia adentro por reflexión interna total y queda atrapado avanzando por el núcleo.

Cuando el tamaño del núcleo se vuelve comparable con la longitud de onda de la luz, la imagen simple de rayos ya no alcanza y hay que tratar a la luz como una onda electromagnética gobernada por las ecuaciones de Maxwell y la ecuación de onda. Al imponer las condiciones de contorno en la interfaz entre el núcleo y el revestimiento, no cualquier distribución de campo puede viajar establemente por la fibra. La ecuación tiene solo un conjunto discreto de soluciones válidas.

Un modo guiado es una configuración o distribución espacial específica del campo electromagnético que satisface todas las condiciones físicas de la fibra y que mantiene su forma transversa intacta a medida que avanza (cambiando únicamente su fase). Cada modo tiene su propia constante de propagación $\beta$ (y, por lo tanto, un índice de refracción efectivo $\bar{n} = \beta / k_0$ comprendido entre $n_2$ y $n_1$), lo que significa que cada modo "siente" un índice distinto y avanza con su propia velocidad. Además, el campo de un modo guiado no queda 100% encerrado en el núcleo: una parte penetra y decae exponencialmente dentro del revestimiento.

El número de modos que puede soportar una fibra depende de la llamada frecuencia normalizada $V$, que combina el radio del núcleo $a$, la diferencia de índices entre núcleo y revestimiento y la longitud de onda $\lambda$:
$$V = \frac{2\pi a}{\lambda}\sqrt{n_1^2 - n_2^2}$$
Según el valor de V (es decir, qué tan ancho sea el núcleo y qué diferencia de índices tenga respecto de la longitud de onda usada), las fibras se dividen en dos grandes familias:

* **Fibra multimodo:** tiene un núcleo más ancho, haciendo que $V$ sea grande y existan muchas soluciones posibles, por lo que la fibra puede transportar muchos modos espaciales simultáneamente. Como cada modo tiene un índice efectivo distinto, cada uno viaja a una velocidad de grupo diferente. En la imagen intuitiva de rayos, es equivalente a que distintos rayos reboten con distintos ángulos y recorran caminos de distinta longitud. Si inyectamos un pulso corto y su energía se reparte entre varios modos, cada modo llega a un instante distinto y el pulso se ensancha fuertemente, limitando el alcance y la velocidad de transmisión. A esto se le llama dispersión intermodal.
* **Fibra monomodo:** se fabrica con un núcleo muy delgado y una diferencia de índices pequeña, de modo que cumpla la condición de monomodo ($V < 2.405$). Por debajo de ese umbral, todos los modos de orden superior quedan "cortados" y la fibra soporta un único modo espacial guiado, llamado modo fundamental. Al viajar toda la energía del pulso dentro de un único modo espacial, la dispersión intermodal desaparece por completo.

Por eso las telecomunicaciones de larga distancia y alta velocidad utilizan fibra monomodo: al eliminar la dispersión intermodal, los pulsos ya no se desarman por culpa de múltiples modos viajando a distintas velocidades. 

Sin embargo, el ensanchamiento del pulso no se vuelve cero. Incluso dentro de ese único modo fundamental, la velocidad de grupo depende de la frecuencia: el pulso se ensancha porque la señal modulada no tiene una única frecuencia, sino un conjunto de componentes espectrales y cada componente se propaga con una constante de propagación $\beta(\omega)$ que no es lineal respecto a la frecuencia angular.

A partir de $\beta(\omega)$, se definen dos velocidades distintas:
- Velocidad de fase, que corresponde a la velocidad de los frentes de fase de una onda sinusoidal pura:
$$v_p = \frac{\omega}{\beta}$$
- Velocidad de grupo, que es la velocidad a la que viaja la envolvente del pulso, es decir, la velocidad a la que viaja la información:
$$v_g = \left(\frac{d\beta}{d\omega}\right)^{-1}$$
Si $\beta(\omega)$ fuera lineal con $\omega$, su derivada sería constante y todas las frecuencias viajarían a la misma velocidad $v_g$. Como no lo es, $v_g$ depende de la frecuencia: las distintas componentes espectrales del pulso viajan a velocidades ligeramente diferentes y llegan al extremo de la fibra en instantes distintos, haciendo que el pulso se ensanche en el tiempo y termine invadiendo a los símbolos vecinos.

Que la velocidad de grupo varíe con la frecuencia se debe a dos contribuciones que actúan en simultáneo: la dispersión material, debido a que el índice de refracción del vidrio de sílice cambia según la longitud de onda de la luz, y la dispersión de guía de onda (fracción de potencia que viaja por el revestimiento).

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

En ingeniería de comunicaciones ópticas es habitual trabajar en términos de longitud de onda ($\lambda$, en nanómetros) en lugar de frecuencia angular ($\omega$). Por eso, las hojas de datos especifican dos parámetros:

- Parámetro de dispersión $D$ (en $ps/nm/km$): indica cuánto se ensancha un pulso (en picosegundos) por cada kilómetro de fibra y por cada nanómetro de ancho espectral de la señal.
- Pendiente de dispersión $S = \frac{dD}{d\lambda}$ (en $ps/nm^2/km$): indica qué tan rápido cambia $D$ cuando varía la longitud de onda. En sistemas multicanal (WDM), esto hace que canales en distintas longitudes de onda perciban valores de dispersión ligeramente diferentes, aproximadamente según $D(\lambda) \approx D(\lambda_0) + S(\lambda - \lambda_0)$.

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

_(Para otras fibras comerciales dentro de la banda C,_ $D$ _suele ubicarse entre_ $2$ _y_ $23\text{ ps/nm/km}$_, y_ $S$ _tiene un máximo normado de_ $0{,}092\text{ ps/nm}^2\text{/km}$ _en G.652)._

Como en $1550nm$ la fibra estándar tiene $D > 0$ (y por lo tanto $\beta_2 < 0$), se dice que trabaja en régimen de dispersión anómala. Físicamente, esto significa que las frecuencias más altas (longitudes de onda más cortas) viajan más rápido que las frecuencias más bajas. En cambio, por debajo de la longitud de onda de dispersión nula (cerca de 1300-1310 nm en una SSMF), $D < 0$ y $\beta_2 > 0$ (dispersión normal).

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
Al ver que el exponente es puramente imaginario, $|H_{CD}(f)| = 1$ en todas las frecuencias, por lo que la dispersión cromática no atenúa ni amplifica ninguna frecuencia (filtro pasa-todo).

El impacto real de mantener $\beta_3$ se observa al derivar la fase respecto de la frecuencia para obtener el retardo de grupo:

$$\tau(\omega) = \left(\underbrace{\beta_2 \omega}_{\text{lineal}} + \underbrace{\frac{\beta_3}{2}\omega^2}_{\text{cuadrático}}\right) z$$

Con $\beta_2$ solo, el retardo de grupo varía de forma lineal con la frecuencia, por lo que el pulso se ensancha de manera simétrica. Al incluir $\beta_3$, se agrega una componente cuadrática al retardo de grupo. Físicamente, significa que el parámetro de dispersión $D$ no es constante en todo el ancho de banda de la señal: los bordes superior e inferior del espectro ven valores de $D$ ligeramente distintos debido a la pendiente $S$. El resultado es una distorsión asimétrica, con colas oscilantes de un solo lado del pulso, algo que el modelo con solo $\beta_2$ no puede reproducir.

## 4.5 Respuesta al impulso

Al aplicar la transformada inversa de Fourier a la función de transferencia cuadrática de la sección 4.4, se obtiene la respuesta al impulso de la dispersión cromática:

$$h(t) = \sqrt{\frac{jc}{D\lambda^2 z}}\,\exp\left(-j\frac{\pi c\, t^2}{D\lambda^2 z}\right)$$
Esta expresión describe lo que en procesamiento de señales se conoce como un chirp. Es una exponencial compleja cuya magnitud es constante en el tiempo, mientras que su fase varía de forma cuadrática con $t$. Como la frecuencia instantánea es la derivada de la fase respecto del tiempo, su frecuencia instantánea crece de manera proporcional a $t$. Esto coincide con la interpretación del retardo de grupo lineal vista en la sección anterior: cada componente de frecuencia "sale" de la fibra en un instante distinto.
