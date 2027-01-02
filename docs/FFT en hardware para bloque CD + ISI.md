---
title: "Arquitecturas FFT: desde cero hasta radix-2²"
author: "Maria Wanda Molina"
lang: es
numbersections: true
---
# 1. Introduccion

El presente documento trata la implementacion en hardware de la Transfromada Rapida de Fourier (FFT) para la implementacion de filtros que modelan los efectos de Dispersion Cromatica e Interferencia Intersimbolica, en el marco del desarrollo de un Emulador de Efectos de Canal Optico Implementado en FPGA. Estos bloques se implementan en la RFSoC ZCU208, compartiendo los recursos de la misma. Dado a que los recursos son limitados y los bloques a implementar llegan a ser 7 en total, se opta por la implementacion del modelado de los efectos mencionados en un mismo bloque, filtrando la señal en frecuencia.

El bloque aplica dos efectos del canal con un solo filtro de frecuencia: transformar, multiplicar por H y volver al tiempo. La dispersion cromatica cambia solo la fase de cada frecuecnia; la ISI cambia la magnitud y tambien la fase. En el tiempo harian falta dos FIR, uno de 15 coeficientes complejos para la dispersion cromatica a 200 ps/nm y otro de 12 reales para la ISI. En frecuecnia, los dos efectos juntos son multiplicacion compleja por punto.

Como la señal transmitida no tiene fin, se la procesa por bloques usando el metodo overlap-save con tamaño de bloque L = 128 y solapamiento V = 32:
1. Se toman 128 muestras, formadas por las 32 ultimas muestras del bloque anterior (solapamiento V) y 96 muestras nuevas.
2. Se calcula la FFT de 128 puntos.
3. Cada uno de los 128 puntos se multiplica por su coeficiente correspondiente:
$$\bar{H}[k] = H_{\text{CD}}(f_k)\cdot H_{\text{ISI}}(f_k)\cdot e^{-j2\pi k (V/2)/L}$$
	Ese factor de fase adicional desplaza la respuesta $V/2 = 16$ muestras para asegurar que la orpcion de la respuesta de la dispersion cromatica anterior a $t = 0$ quede contenida dentro de la ventana de solapamiento.
4. Se calcula la IFFT de 128 puntos para volver al tiempo
5. Se eliminan las 32 muestras contaminadas por la convolucion circular y se entregan las 96 muestras validas.

La cantidad de carriles en paralelo surgen directamente de comativbilizar el tamaño del bloque con la velocidad de entrada de los datos. La interfaz entrega 12 muestras por ciclo de reloj y por polarizacion, de modo que las 96 muestras nuevas tardan 8 ciclos en entrar (128/8 =16), es decir, 16 carriles en paralelo. Al haber dos polarizaciones y requerirse ida y vuelta entre tiempo y frecuecnia, el sistema lleva una FFT y una IFFT por polarizacion (cuatro transformadas en total).

![[Pasted image 20270101104139.png]]

Este informe se organiza de la siguiente manera:
- La seccion 2 explica como conviven ambas funciones de transferencia dentro del bloque.
- La seccion 3 comienza desde la definicion de DFT y su implementacion con FFT.
- La seccion 4 trata la implementacion prevista en hardware el algoritmo FFT y su costo en realcion a la RFSoC utilizada.

# 2. CD e ISI en la misma multiplicacion

Tando la dispersion cromatica como la interferencia intersimbolica son sistemas lineales e invariantes en el tiempo (LTI), por lo que aplicarlos en cascada equivale a un unico filtro cuya respuesta en frecuencia es simplemente el producto de ambas:

$$\bar{H}[k] = H_{\text{CD}}(f_k)\, H_{\text{ISI}}(f_k)\, e^{-j 2\pi k (V/2)/L}, \qquad f_k = \frac{k f_s}{L}$$
donde:
- $H_{CD}$ utiliza la expresion completa (con $\beta_2$ y $\beta_3$) y depende de los parametros $D$, $S$ y $z$:
$$H_{CD}(f) = \exp\left[ -j \left( -\frac{\pi D \lambda^2}{c} f^2 + \frac{\pi \lambda^4}{3 c^2} \left(S + \frac{2D}{\lambda}\right) f^3 \right) z \right]$$
- $H_{ISI}$ representa el perfil elegido (gaussiano, Bessel o Butterworth, estos dos ultimos de orden 4) con un ancho de banda $B$ entre $0.3$ y $0.5R_s$:
	 - **Gaussiano:**
	$$H_G(f) = \exp\left(-\frac{\ln 2}{2}\,\frac{f^2}{B^2}\right)$$
	
	* **Bessel** de orden $m = 4$, donde $a \approx 2{,}114$ es la constante que ubica el punto de $-3$ dB en $f = B$:
	$$H_{Be}(f) = \frac{\theta_4(0)}{\theta_4(j a f/B)}, \qquad \theta_4(s) = s^4 + 10s^3 + 45s^2 + 105s + 105$$
	
	* **Butterworth** de orden $m$, cuya magnitud es:
	$$|H_{Bu}(f)| = \frac{1}{\sqrt{1 + (f/B)^{2m}}}$$
Para que reemplazar los dso filtros por un solo producto sea valida, deben cumplirse dos requisitos:
- **Los blques deben ir contiguos en la cadena:** entre la CD y la ISI no puede haber ningun bloque que agregue ruido, varie ene l tiempo o sea no lineal (como AWGN o ruido de fase), porque en ese caso el producto dejaria de represetar la cascada real.
- **La respuesta combinada entra en V:** el overlap-save aplica correctamente V + 1 = 33 coeficientes (16 a cada lado del centro). La energia de la respuesta combianda de CD e ISI que quede afuera de esos 33 coeficientes debe ser despreciable, ya que de lo contrario vuelve a entrar en el bloque como error circular.

Contar largos da apenas una primera estimacion: a 200ps/nm, la CD ocupa unas R = 9 muestras y una ISI de 12 lleva el total a 9 + 12 - 1 = 20. Sin embargo, esa cuenta no alcanza como criterio porque ambas respuestas tienen colas (R es un largo efectico y en frecuencia el perfil no se trunca a 12), por lo que la condicion se comprueba midiendo el error.

![[Pasted image 20270101182310.png]]


Las graficas demuestran el cumplimiento de la condicion 2:
- La primera fila de graficas muestra la magnitud de la funcion de transferencia, mostrando como Bessel y gaussiano tienen un comportamiento similar y tanto la implementacion en tiempo (FIR de 12 coeficientes) como la implementacion en frecuencia (overlap-save (128, 32)) siguen al modelo de referencia (FFT en todo el largo de la señal).
- La segunda fila de graficas muestra la respuesta al impulso de los tres perfiles, con B = 0.4 Rs, donde en azul tenemos los 33 coeficientes que el overlap-save aplica, en naranja los 12 del FIR y en gris el perfil ideal. Casi toda la energia entra en los 33, excepto en Butterworth donde se ve que la cola sigue fuera de $\pm16$, pero muy baja, quedando afuera el $0.06\%$ de la energia.
- La tercera fila tiene graficado el valor de la metrica NRMSE contra la referencia, demostrando que en cada perfil y cada ancho de banda, el NRMSE de la implementacion en tiempo es mayor que el de la implementacion en frecuencia. Ambos cumplen con el criterio de modelado ($NRMSE \leq 10^{-2}$).

Al comparar contra la referenica ideal (FFT de toda la señal sin truncar el perfil, con el limite $\text{NRMSE} \le 10^{-2}$), hacer a ISI en freceuncia da menor error porque el perfil no se trunca a 12 coeficientes y ademas permite perfiles que el FIR no puede hacer (como de orden mayor o coeficientes complejos).

| Medida                             | ISI en frecuencia      | ISI como FIR de $12$   |
| ---------------------------------- | ---------------------- | ---------------------- |
| **NRMSE máximo, ISI sola**         | $3{,}87\times 10^{-3}$ | $7{,}12\times 10^{-3}$ |
| **NRMSE máximo, CD + ISI**         | $4{,}25\times 10^{-3}$ | $7{,}31\times 10^{-3}$ |
| **Error de módulo en banda**       | $0{,}052\text{ dB}$    | $2{,}27\text{ dB}$     |
| **CD máxima que cumple el límite** | $643\text{ ps/nm}$     | $570\text{ ps/nm}$     |
## 2.1 Comprobacion de la viabilidad de la fusion

La fusion con (128, 32) es viable en todo el rango del proyecto: cumple el limite de error en 90 casso medidos y no cambia el efecto de la dispersion cromatica. Se buscaron responder 3 preguntas:
- **¿El error queda dentro del limite con todos los perfiles?** Se convinarion los 9 perfiles con 10 casos de CD (0, 50, 100, 200 ps/nm) y 6 combinaciones de $D$, $S$ y $\lambda$ a $10km$, que cubran desde $1285nm$ hasta $1565 nm$. La tabla muestra el peor NRMSE de cada perfil, comparado con la CD seguida del FIR de 12 coeficientes:
	
| Perfil      | B/Rs | CD + ISI en frecuencia | CD y después FIR |
| ----------- | ---- | ---------------------- | ---------------- |
| Gaussiano   | 0,3  | 8,25e-4                | 1,26e-3          |
| Gaussiano   | 0,4  | 1,36e-3                | 1,68e-3          |
| Gaussiano   | 0,5  | 1,70e-3                | 1,93e-3          |
| Bessel      | 0,3  | 1,91e-3                | 3,18e-3          |
| Bessel      | 0,4  | 2,96e-3                | 1,64e-3          |
| Bessel      | 0,5  | 4,25e-3                | 7,31e-3          |
| Butterworth | 0,3  | 8,12e-4                | 3,33e-3          |
| Butterworth | 0,4  | 2,15e-3                | 3,76e-3          |
| Butterworth | 0,5  | 2,97e-3                | 4,34e-3          |
	Los 9 cumplen el criterio $NRMSE \leq 10^{-2}$ con margen y el peor caso de la fusion seimepre aparece a $200 ps/nm$. La fusion da menos error en 8 de los 9 perfiles; la excepcion es Bessel con $B = 0.4Rs$.
- **¿Por que agregar la ISI no empeora a la CD?** Porque la ISI atenua justo la zona donde la CD tiene su error. Con la CD sola, el $81,7\%$ de la energia del error cae por encima de 33GHz, fuera de la banda de la señal. Son las frecuencias con mayor retardo de grupo, cuya respues no entra en los 33 coeficientes. Los perfiles son pasa-bajos y reducen el error en ese rango de frecuencias.

| Caso             | NRMSE   | Error respecto de la CD sola | Parte del error sobre 33 GHz |
| ---------------- | ------- | ---------------------------- | ---------------------------- |
| CD sola          | 2,52e-3 | 1,00                         | 81,7 %                       |
| CD + gaussiano   | 8,29e-4 | 0,35                         | 25,6 %                       |
| CD + Bessel      | 1,92e-3 | 0,82                         | 18,2 %                       |
| CD + Butterworth | 8,16e-4 | 0,35                         | 9,0 %                        |
- **¿Se conserva el efecto fisico de la CD?** Se midieron la pendiente del retardo de grupo y el ensanchamiento promedio de un pulso aislado, contra la referencia ideal (a $200ps/nm$ y $B = 0.3Rs$):

| Caso             | Error de la pendiente | Error del ensanchamiento promedio |
| ---------------- | --------------------- | --------------------------------- |
| CD sola          | −0,017 %              | +0,343 %                          |
| CD + gaussiano   | −0,008 %              | +0,068 %                          |
| CD + Bessel      | −0,086 %              | +0,367 %                          |
| CD + Butterworth | −0,131 %              | +0,080 %                          |

Los errores quedan por debajo del $0.4\%$ en todos los casos: la fusion conserva la dispersion que se quiere emular.

# 3. DFT y la idea de la FFT

La Transformada de Fourier Discreta (DFT) de $N$ puntos se define como:

$$X[k] = \sum_{n=0}^{N-1} x[n]\, W_N^{nk}, \qquad W_N = e^{-j 2\pi / N}, \qquad k = 0, 1, \dots, N-1$$
Cada coeficiente $W_N$ es una raiz $N$-esima de la unidad (modulo 1). Multiplicar una muestra compleja por $W_N^m$ no cambia su magnitud: unicamente rota su fase un angulo de $-2\pi m / N$.

Si se calcula la DFT directamente mediante la formula anterior, cada una de las N salidas $X[k]$ exige $N$ productos complejos, es decir, $N^2$ multiplicaciones complejas en total. Para $N = 128$, eso implica 16384 multiplicaciones complejas. El motivo por el cual la Transformada Rapida de Fourier (FFT) logra exactamente el mismo resultado con muchos menos esfuerzo es que los distitnos $X[k]$ comparten operaciones y simetrias en las potencias de $W_N$ que el calculo directo recalculo una y otra vez.

La estrategia de Cooley-Tukey aplica el principio de divide y venceras: descomponer una DFT de N puntos en DFT sucesivamente mas pequeñas. En la variante usada en distitnas fuentes, la derivacion paso a paso es la siguiente:
1. Se separa la suma de $n = 0$ a $N-1$ en dos mitades de logitud $N/2$, reemplazando $n$ por $n +N/2$ en la segunda:
$$X[k] = \sum_{n=0}^{N/2 - 1} x[n]\,W_N^{kn} + \sum_{n=0}^{N/2 - 1} x[n + N/2]\,W_N^{k(n + N/2)}$$
2. Como $W_N^{k(n + N/2)} = W_N^{kN/2}\,W_N^{kn}$ y ademas $W_N^{kN/2} = e^{-j\pi k} = (-1)^k$, ambas sumas se agrupan en una sola:
$$X[k] = \sum_{n=0}^{N/2 - 1} \Big(x[n] + (-1)^k\, x[n + N/2]\Big)\, W_N^{kn}$$
3. Usando la identidad $W_N^2 = W_{N/2}$, se evalua la expresion por separado para indices pares ($2k$) e impares ($2k+1$):
	**Para frecuencias pares ($2k$):** $(-1)^{2k}=+1$, por lo que queda:	 $$X[2k] = \sum_{n=0}^{N/2 - 1} \Big(x[n] + x[n + N/2]\Big)\, W_{N/2}^{kn}$$
	**Para frecuencias impares ($2k+1$):** $(-1)^{2k+1}=-1$, y osbra un factor  $W_N^n$:$$X[2k+1] = \sum_{n=0}^{N/2 - 1} \Big[\Big(x[n] - x[n + N/2]\Big)\, W_N^n\Big]\, W_{N/2}^{kn}$$
Lo que se logro con esto es transformas una Transformada de Fourier Discreta de $N$ puntos en dos DFT independientes de $N/2$ puntos: 
Una aplicada a la secuencia suma $$g_1[n] = x[n] + x[n+N/2]$$ y otra a la secuencia resta rotada $$g_2[n] = (x[n] - x[n+N/2])W_N^n$$
## 3.1 La mariposa radix-2 y su costo

Al repetirse esta division recursivamente $\nu = \log_2 N$ veces (cuando $N=2^\nu$), el problema se reduce a DFT de 2 puntos, que son simplemente $\hat{x} + \hat{x}$ y $\hat{x} - \hat{x}$.

El bloque que calcula $g_1[n]$ y $g_2[n]$ para cada par de muestras separadas una distancia $d$ es la mariposa radix-2:
$$a' = a + b, \qquad b' = (a - b)\,W^m$$
Desde el punto de vista de la implementacion en silicio o FPGA, conviene distinguier tres detalles importantes sobre su costo:
- La mariposa sin twiddle no usa multiplicadores: calcular $a + b$ y $a - b$ requiere unicamente un sumador complejo y un restador complejo. La multiplicacion por $-1$ en la resta se resuelve invirtiendo el signo, por lo que no cuenta como multiplicador.
- El unico costo multiplicativo es el twiddle $W^m$, aplicado despues sobre la rama de la resta.
- No todos los twiddles cuestan un multiplicador complejo. En toda una FFT de N puntos solo existen $N/2$ twiddles distitnos ($64$ para $N = 128$). Ademas, las rotaciones con exponente $\phi \in \{0, N/4, N/2, 3N/4\}$ equivalen a multiplicar por $1, -j, -1$ o $j$ (rotaciones de $0^\circ, 270^\circ, 180^\circ$ y $90^\circ$). Estas son operacion triviales en hardware porque se implementan simplemente intercambiando parte real e imaginaria y/o cambiando signos, sin usar DSP ni multiplicadores. Por ejemplo, $W_N^0 = 1$ aparece $N-1$ veces en la FFT y no consume ninguna multiplicacion (y en la ultima etapa de distancia 1, todas las mariposas son DFT de 2 puntos con $W_2^0 = 1$).

En una FFT radix-2 de $N=2^{\nu}$ puntos:
- Hay $log_2 N$ etapas en cascada.
- Cada etapa contiene $N/2$ mariposas.
- Cada mariposa ejecuta 2 sumas complejas y a lo sumo 1 multiplicacion compleja.

Por lo tanto, el algoritmo completo reduce el costo a $N\ log_2N$ sumas complejas y $\frac{N}{2}\log_2 N$ multiplicaciones complejas. Para el caso de $N = 128$ ($7$ etapas):
- La implementacion de DFT directa nos da $128^2 = 16384$ multiplicaciones complejas.
- La implementacion de FFT radix-2 nos da $(128/2) \times 7 = 448$ multiplicaciones complejas. Esto mejora la velocidad unas $36,6$ veces en multiplicaciones (y aun menor en cantidad de multiplicadores reales si luego se explotan los twiddles triviales y la descomposicion radix-$2^2$).

En una FFT radix-2 DIF de 128 puntos, todas las etapas hacen exactamente la misma operacion de mariposa; lo unico que cambia al avanzar de la etapa 1 a la etapa 7 es la distancia $d$ entre las dos muestras que entran jusntas a cada mariposa:

$$d = 64,\; 32,\; 16,\; 8,\; 4,\; 2,\; 1$$

Ese numero $d$ es la clave arquitectonica cuando el hardware procesa $P=16$ muestras por ciclo de reloj:
- Mientras $d \geq 16$ (distancias $64$, $32$ y $16$),, la muestras $a$ y la muestra $b$ llegan en ciclos de reloj distintos sobre el mismo carril, por lo que el circuito necesita memorias FIFO para retardar una muestra hasta que llegue su pareja.
- Cuando $d < 16$ (distancias $8$, $4$, $2$ y $1$), ambas muestras ya estan presentes en el mismo ciclo de reloj en carriles distitnos, po lo que esas etapas no necesiran memoria y se resuelven unicamente cruzando cables entre carriles.

## 3.2 DIF, DIT y el orden bit-invertido

Al descomponer la DFT en mitades, existen dos variantes equivalentes que producen exactamente el mismo resultado matematico, pero se diferencian en donde ubican el twiddle, el orden de los datos y el sentido en que recorren las distancias $d$:

|Variante|Dónde va el _twiddle_|Orden de entrada|Orden de salida|Distancias de las etapas|
|---|---|---|---|---|
|**DIF** (_Decimation in Frequency_)|**Después** de la mariposa|**Natural**|**Bit-invertido**|$64, 32, \dots, 1$|
|**DIT** (_Decimation in Time_)|**Antes** de la mariposa|**Bit-invertido**|**Natural**|$1, 2, \dots, 64$|
En la FFT DIF (decimacion en frecuencia), se parte la entrada en dos mitades (como vimos en la seccion anterior), por lo que la primera etapa combina muestras separadas por $d=64$ y la ultima por $d=1$. Como la resta pasa por el twiddle al salir de la mariposa, las salidas quedan desordenadas en orden bit-invertido.

En la FFT/IFFT DIT (decimacion en el tiempo), la division se hace separando indices pares e impares desde el inicio: la primera etapa opera a distancia $d = 1$ y la ultima a $d = 64$. El twiddle se aplica antes de la mariposa, acepta datos en orden bit-invertido y devuelve el resultado en orden natural.

> **¿Que es el orden bit-invertido?**
> Para $N = 128 = 2^7$, cada indice de frecuencia $k$ se escribe como un numero binario de 7 bits. El orden bit invertido (o bit-reversed) consiste simplemente en leer esos 7 bits de derecha a izquierda:
> - La salida $X[1]$ tiene indice binario `0000001₂`. Al invertir sus bits se convierte en `1000000₂`, que equivale a la posicion 64 en la memoria o flujo de salida.
> - La salida $X[3]$ tiene indice binario `0000011₂`. Al invertirse sus bits pasa a ser `1100000₂`, por lo que aparece en la posicion 96.

En el emulador de canal, la FFT no es un fin en si mismo: solo transforma la se;al para multiplicarla por la respuesta combinada $\bar{H}[k]$ y volver inmediatamente al dominio del tiempo con la IFFT. Aprovechando que la multiplicacion por $\bar{H}$ es punto a punto, no importa en que orden lleguen los valores de $X[k]$, siempre y cuando cada uno se multiplique por su coeficiente $\bar{H}[k]$ correspondiente. 

Encadenando FFT DIF -> multiplicacion -> IFFT DIT, el flujo funciona sin ninguna etapa de reordenamiento:
1. La FFT DIF recibe el bloque de tiemop en orden natural y entrega las frecuencias en orden de bit-invertido.
2. Los coeficientes de $\bar{H}$ se guardan en memoria directamente en orden bit-invertido, de modo que cada $X[k]$ entrante se multiplica por su $\bar{H}[k]$ exacto al vuelo.
3. La IFFT DIT recibe justamente esos datos en orden bit-invertido y devuelve la se;al en el tiempo neuvamente en orden natural.

De este modo se evita por completo tener que colocar una memoria de reordenamiento de 128 palabras por transformada y se elimina la latencia adicional que esa memoria agregari al camino de datos. Por eso la IFFT recorre la distancias exactamente al reves ($1, 2, ..., 64$): funciona como el espejo exacto de la FFT.

## 3.3 Radix-4  y Radix-2²$

Para entender radix-4 y radix-2², conviene partir del cuello de botella que tiene raidx-2: en una FFT radix-2 de N puntos hay  $\log_2 N$ etapas ($7$ para $N=128$), y despues de casi cada etapa aparece un twiddle general que exige un multiplicador complejo (6 etapas de multiplicadores en $N=128$). Tanto radix-4 como radix-2² nacen para reducir a la mitad esas etapas de multiplicadores complejos, pero lo hacen de formas distintas.

En lugar de dividir la DFT en mitades (2 puntos por mariposa), radix-4 divide en cuartos en cada etapa. Eso reduce la cantidad de etapas a la mitad a $\log_4 N$ etapas.

La operacion basica de raidx-4 toma 4 muestras ($a$, $b$, $c$, $d$) y calcula una DFT de 4 puntos:
$$Y_0 = a + b + c + d, \qquad Y_1 = a - jb - c + jd$$ $$Y_2 = a - b + c - d, \qquad Y_3 = a + jb - c - jd$$
El detalle clave es que todos los coeficiente dentro de esta mariposa son unicamente $\pm 1$ y $\pm j$. Como multiplciar por -j en hardware es simlpemente intercambiar la parte real y la imaginaria y cambiar un signo ($(x+jy)(-j) = y - jx$), la mariposa radix-4 tampoco lleva multiplicadores. Como hay la mitad de etapas, los twiddle generales solo aparecen cada dos etapas equivalentes de radix-2, lo que reduce las multiplicaciones complejas no triviales en torno al 25%.

Podemos destacar al menos dos problemas de implementar el bloque con radix-4:
- Restriccion de tamaño: radix-4 exige que $N$ sea potencia de 4, por lo que para 128 puntos hay que armar una estructura mixta `4·4·4·2`.
- Mariposa grande y mas lenta: la mariposa de 4 entradas duplica la complejidad de sumadores frente a radix-2 (al menos 8 sumadores complejos) y tiene mayor retardo combinacional. 

Por otro lado, He y Torkelson (1996) propusieron la arquitectura radix-2² que consigue exactamente la misma cantidad reducida de multiplicadores complejos que radix-4, pero conservando mariposas simples de 2 entradas (radix-2) t admitiendo cualquier potencia de 2.

En lugar de fusionar dos etapas en una mariposa de 4 entradas, radix-2² mantiene las dos mariposas radix-2 por separado, pero agrupa las etapas de a pares reescribiendo los indices de tiempo ($n$) y frecuencia ($k$) asi:

$$n = \frac{N}{2} n_1 + \frac{N}{4} n_2 + n_3, \qquad k = k_1 + 2k_2 + 4k_3$$

Al desarrollar el exponente del factor de giro $W_N^{nk}$, ocurre algo muy conveniente entre la primera y la segunda mariposa de cada par: el facto que aparece en el medio es unicamente $$W_N^{\frac{N}{4} n_2 k_1} = (-j)^{n_2 k_1}$$
- Entre las dos mariposas del par (etapas impares), el unico twiddle que aparece es $-j$ (o 1). Eso es una rotacion trivial que no gasta ningun multiplicador complejo, solo un intercambio real/imaginario y cambio de signo.
- Despues del par completo queda el unico twiddle general del par,  $W_N^{n_3(k_1 + 2k_2)}$.

De esta manera, solo cada dos etapas aparece un multiplicador complejo real (igual que en radix-4), pero el camino de datos sigue hecho de pequeñas y rapidas mariposas radix-2.

Como $128 = 2^7$ tiene una cantidad impar de etapas, sobra una etapa que no puede emparejarse. La arquitectura del proyecto coloca esa etapa _radix-2_ suelta al principio (**R2**) y a continuación **tres pares** **radix-2²**:

| Bloque                | Distancias $d$ | Qué hay entre las dos etapas | _Twiddle_ general al salir |
| --------------------- | -------------- | ---------------------------- | -------------------------- |
| **R2** (etapa suelta) | $64$           | —                            | $W_{128}$                  |
| **Par 2² n.º 1**      | $32$, $16$     | $-j$ (trivial)               | $W_{64}$                   |
| **Par 2² n.º 2**      | $8$, $4$       | $-j$ (trivial)               | $W_{16}$                   |
| **Par 2² n.º 3**      | $2$, $1$       | $-j$ (trivial)               | Ninguno                    |

Esto reduce las etapas con multiplicadores generales de **6** (en _radix-2_ clásico) a solo **3**.

## 3.4 Comparacion en el proyecto (16 carriles) 

| Criterio                                     | Radix-4 (`4·4·4·2`)               | Radix-2² (`2·4·4·4`)               |
| -------------------------------------------- | --------------------------------- | ---------------------------------- |
| **Tamaño de mariposa**                       | $4$ entradas (más grande y lenta) | $2$ entradas (más simple y rápida) |
| **Consumo de DSP**                           | $420$ DSP (ahorra $72$ DSP)       | $492$ DSP                          |
| **Latencia**                                 | $12$ ciclos menos                 | $+12$ ciclos respecto de _radix-4_ |
| **Holgura temporal a** $375\text{ MHz}$      | Ajustada ($+0{,}265\text{ ns}$)   | Holgada                            |
| **Holgura estimada a** $184{,}32\text{ MHz}$ | $+3{,}02\text{ ns}$               | $+4{,}52\text{ ns}$                |

Por esa mayor holgura temporal en ambas frecuencias de reloj, el diseño se mantiene con **radix-2²**, dejando abierta la opción de evaluar _radix-4_ con el equipo si se trabaja a $184{,}32\text{ MHz}$ y se prioriza ahorrar esos $72$ DSP y $12$ ciclos de latencia.

# 4. Del algoritmo al hardware

En el hardware, las 128 muestras de un bloque no llegan todas en un unico instante: el circuito recibe $P = 16$ muestras por ciclo de reloj, a lo largo de $N/P=8$ ciclos. Cada una de esas 16 posiciones es un carril: una linea de datos que avanza en paralelo con las demas. En orden natural, el carril $p$ (de 0 a 15) durante el ciclo $c$ (de 0 a 7) transporta la muestra $16c+p$ del bloque.

Para operar, toda la mariposa necesita tener sus dos muestras (separadas entre si una distancia $d$) en el mismo lugar y en el mismo ciclo de reloj. Con $P$ carriles en paralelo, la cantidad de etapas que deben resolverse en el tiempo es siempre $\log_2(N/P)$; para $N=128$ y $P=16$, eso sa exactamente 3 etapas en el timepo y 4 etapas por cables.

Segun cuanto valga la distancia $d$ respecto de $P$, aparecen dos casos:

|Distancia $d$|Dónde está la pareja|Cómo se resuelve en hardware|Tipo de etapa|
|---|---|---|---|
|$d \ge P$ ($64, 32, 16$)|En el **mismo carril**, pero $d/P$ **ciclos después** ($4, 2$ o $1$ ciclos)|La primera muestra se retiene en una **FIFO de** $d/P$ **ciclos** hasta que llega su pareja|**En el tiempo** (temporal)|
|$d < P$ ($8, 4, 2, 1$)|En **otro carril**, pero en el **mismo ciclo**|Basta con **tirar un cable** desde ese otro carril hasta la entrada de la mariposa|**Por cables** (espacial)|
En cada transformada hay 7 etapas de 8 mariposas cada una. El recorrido de punta a punta sigue esta secuencia:
1. **Gearbox 12 -> 16:** la interfaz externa entrega 12 muestras por ciclo, y el gearbox las reacomoda para alimentar los 16 carriles en paralelo (donde el carril $p$ en el ciclo $c$ lleva la muestra $16c+p$).
2. **FFT DIF de 128 puntos:** recorre la etapa suelta R2 seguida de los tres radix-2²:
	- Etapas en el tiempo (etapas 1, 2 y 3): como $d \ge 16$, las muestras esperan a su pareja dentro de memorias **FIFO** (de 4, 2 y 1 ciclo, respectivamente).
	- Etapas por cables (etapas 4, 5, 6 y 7): como $d < 16$, la pareja está disponible en el mismo ciclo en otro carril, por lo que no se usa memoria y se resuelve directamente cruzando cables.
3. **Multiplicacion por $\bar{H}$ (CD · ISI):** la señal sale de la etapa 7 en orden bit-invertido y se multiplica punto a punto por los coeficientes combinados de dispersion cromatica e ISI.
4. **IFFT DIT (en espejo):** realiza exactamente las mismas 7 etapas pero en sentido inverso (distancias $d = 1, 2, 4, 8, 16, 32, 64$) y devuelve la señal en el tiempo en orden natural.
5. **Gearbox 16 -> 12:** vuelve a daptar el ancho de 16 a 12 carriles y descarla las 32 muestras de solapamiento del overlap-save.

|Etapa|Bloque|Distancia $d$|Dónde está la pareja|Qué hay después|
|---|---|---|---|---|
|**1**|R2|$64$|Mismo carril, **4 ciclos después** (FIFO)|$W_{128}$|
|**2**|Par 1|$32$|Mismo carril, **2 ciclos después** (FIFO)|$-j$|
|**3**|Par 1|$16$|Mismo carril, **1 ciclo después** (FIFO)|$W_{64}$|
|**4**|Par 2|$8$|Carril $p + 8$, mismo ciclo (cables)|$-j$|
|**5**|Par 2|$4$|Carril $p + 4$, mismo ciclo (cables)|$W_{16}$|
|**6**|Par 3|$2$|Carril $p + 2$, mismo ciclo (cables)|$-j$|
|**7**|Par 3|$1$|Carril $p + 1$, mismo ciclo (cables)|**Nada:** sale en orden bit-invertido|

Dentro de cada par radix-2² solo aparece una rotación trivial por $-j$ (entre las etapas 2–3, 4–5 y 6–7), mientras que los _twiddles_ generales ($W_{128}$**,** $W_{64}$**,** $W_{16}$) aparecen únicamente al salir de la R2 y entre un par y el siguiente.
![[Pasted image 20270102003932.png]]

Según qué ángulos tome el twiddle en un carril, el diseño utiliza cuatro implementaciones distintas:

|Tipo|Valores|Cómo se implementa|Recurso principal|Cantidad|
|---|---|---|---|---|
|**Trivial**|$\pm 1, \pm j$|Intercambiar parte real e imaginaria y cambiar signos; un multiplexor (_mux_) cuando alterna entre ciclos|LUT (solo el mux)|64 con mux|
|$W_8$|$e^{-j\pi/4} = \frac{1 - j}{\sqrt{2}}$ y variantes|Multiplicar por $1/\sqrt{2} \approx 0{,}7071$ usando sumas y desplazamientos (_shift-and-add_)|LUT|16 constantes + 8 con mux|
|**General constante**|Un valor fijo por carril|Multiplicador complejo con el coeficiente fijo en el puerto B del DSP|3 DSP|16|
|**General variable**|Cambia ciclo a ciclo|El mismo multiplicador, leyendo el coeficiente de una **ROM de 8 palabras** (una por ciclo)|3 DSP + ROM en LUT|116|

Las cantidades corresponden al bloque completo: FFT e IFFT para las 2 polarizaciones. La sección 4.1 detalla cómo se obtienen estas cantidades y el costo de cada tipo.

## 4.1 Estimación del costo de los rotadores

El costo se estima en cuatro pasos: clasificar los rotadores por carril, calcular el costo de cada pieza, calibrarlo con síntesis y multiplicar por la cantidad.

**Paso 1: clasificar por carril.** El carril $p$ recibe en el ciclo $c$ la muestra $16c+p$, así que cada rotador físico atiende 8 posiciones del bloque. Su tipo depende de los twiddles que ve en esos 8 ciclos:

- **Solo $\pm1, \pm j$:** trivial. Si el valor es fijo, son cables; si alterna, hace falta un multiplexor.
- **Solo múltiplos de 45°:** $W_8$, con multiplexor si alterna.
- **Un único valor general:** constante.
- **Varios valores, con al menos uno general:** variable, con ROM.

Por ejemplo, después de la R2 el carril 1 ve $W_{128}^{0}$ durante 4 ciclos y luego $W_{128}^{1}, W_{128}^{17}, W_{128}^{33}, W_{128}^{49}$: es variable. El carril 0 ve $W_{128}^{0}, W_{128}^{16}, W_{128}^{32}, W_{128}^{48}$, todos múltiplos de 45°, y se resuelve como $W_8$ con multiplexor.

|Después de la etapa|Variables|Constantes|$W_8$|Triviales con mux|Sin costo|
|---|---|---|---|---|---|
|1 ($W_{128}$)|15|–|1 (mux)|–|–|
|2 ($-j$)|–|–|–|16|–|
|3 ($W_{64}$)|14|–|1 (mux)|–|1|
|4 ($-j$)|–|–|–|–|16|
|5 ($W_{16}$)|–|4|4 (fijos)|–|8|
|6 ($-j$)|–|–|–|–|16|
|**Por transformada**|**29**|**4**|**4 + 2**|**16**|**41**|

Hay rotadores variables solo donde la distancia es $d \ge 16$. En las etapas por cables, cada carril ve siempre el mismo ángulo.

**Paso 2: costo de cada pieza**, con datos de $W_d = 17$ bits y coeficientes de $W_c = 12$ bits.

**General (constante o variable).** El producto $(a+jb)(C+jS)$ requiere 4 multiplicaciones reales, que se reducen a 3:

$$p_1 = C(a+b), \qquad p_2 = (S-C)\,a, \qquad p_3 = (C+S)\,b$$

$$\text{Re} = p_1 - p_3 = aC - bS, \qquad \text{Im} = p_1 + p_2 = aS + bC$$

Cada producto entra en un DSP48E2 (multiplicador de $27\times18$ bits), y $a+b$ se hace en su presumador: **3 DSP**. Las constantes $C$, $S-C$ y $C+S$ (13 bits) se calculan de antemano. El rotador variable agrega solo la ROM que las entrega en cada ciclo.

**$W_8$.** Como sus partes real e imaginaria tienen igual módulo, alcanza con dos sumas y dos productos por la constante $K = 1/\sqrt2$:

$$(a+jb)\,\frac{1-j}{\sqrt2} = K\,[(a+b) + j(b-a)]$$

Con 12 bits, $K = 1448/2^{11}$ y $1448 = 2^{11} - 2^{9} - 2^{7} + 2^{5} + 2^{3}$. Son 5 términos, es decir, 4 sumadores por producto. Cada sumador se cuenta con $W_d + W_c - 1 = 28$ bits, a una LUT por bit:

$$\text{LUT}_{W_8} = \underbrace{2(W_d+1)}_{a+b,\;b-a} + \underbrace{2\cdot 4\cdot 28}_{\text{dos productos por } K} = 36 + 224 = 260$$

**Trivial con multiplexor.** Elige entre la parte real y la imaginaria, bit a bit: $2W_d = 34$ LUT. El signo lo absorbe el sumador siguiente.

**Paso 3: calibrar con síntesis.** El conteo no incluye las optimizaciones de Vivado. Por eso se sintetizó e implementó cada pieza por separado (Vivado 2024.2, XCZU48DR, 375 MHz):

|Pieza|LUT (conteo)|LUT (Vivado)|DSP|Margen (WNS)|
|---|---|---|---|---|
|General constante|0|0|3|$+1{,}196$ ns|
|General variable, ROM de 8 palabras|24|9|3|$+1{,}119$ ns|
|$W_8$ constante|260|190|0|$+0{,}015$ ns|
|$W_8$ con mux|294|209|0|$-0{,}307$ ns|
|Trivial con mux|34|sin medir|0|–|

El $W_8$ con mux no cierra a 375 MHz en un solo ciclo, por lo que el modelo le suma un registro intermedio (95 FF). El proyecto trabaja a 184,32 MHz (período de 5,425 ns en lugar de 2,667 ns), así que la estimación es conservadora.

**Paso 4: multiplicar por la cantidad.** Hay 4 transformadas: FFT e IFFT para cada una de las 2 polarizaciones.

|Rotador|Cantidad|DSP|LUT|FF|
|---|---|---|---|---|
|General variable|$4\times29 = 116$|348|1044|348|
|General constante|$4\times4 = 16$|48|0|0|
|$W_8$ constante|$4\times4 = 16$|0|3040|537|
|$W_8$ con mux|$4\times2 = 8$|0|1672|1018|
|Trivial con mux|$4\times16 = 64$|0|2176|0|
|**Total**|**220**|**396**|**7932**|**1903**|
|**Parte del bloque de CD**||**80 %** de 492|**28 %** de 28 251|**4 %** de 50 758|

Los 396 DSP son el 9,3 % de los 4272 de la placa. Los otros 96 DSP del bloque son las 32 multiplicaciones por $\bar{H}$. El costo en DSP está dominado por los rotadores variables, es decir, por los twiddles de las etapas en el tiempo.

Es una estimación: suma piezas medidas por separado y no reemplaza la síntesis del bloque completo.

