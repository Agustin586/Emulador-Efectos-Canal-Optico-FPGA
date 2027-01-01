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
- La seccion 1 explica como conviven ambas funciones de transferencia dentro del bloque.
- La seccion 2 comienza desde la definicion de DFT y su implementacion con FFT.
- La seccion 3 introduce las implementaciones en hardware de FFT, denominadas Radix.
- La seccion 4 se centra en los recursos de la placa utilizada, con su estimacion y componentes para la implementacion del bloque.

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

La Transformada de Fourier Discreta de N putnos se define como:

$$X[k] = \sum_{n=0}^{N-1} x[n] \, W_N^{nk}, \qquad W_N = e^{-j 2\pi / N}$$


En esta expresion aparece un concepto importante a la hora de implementar transformaciones de dominios en hardware. El twiddle o factor de giro ($W_N$), que es un numero complejo de modulo 1 encargado de rotar la fase: multiplicar por $W_N^m$ equivale simplemente a girar el numero complejo un angulo de $-2\pi m / N$.

El problema de calcular la DFT  directamente es que requiere del orden de $N^2$ operaciones. Para nuestro caso de N = 128, serian $128 \times 128$ productos. La FFT calcula exactamente el mismo resultado que la DFT, pero reducienco el costo a N 