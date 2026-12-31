---
title: "Arquitecturas FFT: desde cero hasta radix-2²"
author: "Maria Wanda Molina"
lang: es
numbersections: true
---
# 1. Introduccion

El presente documento trata la implementacion en hardware de la Transfromada Rapida de Fourier (FFT) para la implementacion de filtros que modelan los efectos de Dispersion Cromatica e Interferencia Intersimbolica, en el marco del desarrollo de un Emulador de Efectos de Canal Optico Implementado en FPGA.  Ambos modulos se implementan en frecuencia, llevando las muestras de entrada al dominio de la freceuncia, multiplicando por la funcion de transferencia del efecto y volviendo al dominio del tiempo con una IFFT. 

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

![[Pasted image 20261231201337.png]]

