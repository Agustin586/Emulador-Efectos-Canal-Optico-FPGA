---
title: "Arquitecturas FFT: desde cero hasta radix-2²"
author: "Maria Wanda Molina"
lang: es
numbersections: true
---
# 1. Introduccion

El presente documento trata la implementacion en hardware de la Transfromada Rapida de Fourier (FFT) para la implementacion de filtros que modelan los efectos de Dispersion Cromatica e Interferencia Intersimbolica, en el marco del desarrollo de un Emulador de Efectos de Canal Optico Implementado en FPGA.  Ambos modulos se implementan en frecuencia, llevando las muestras de entrada al dominio de la freceuncia, multiplicando por la funcion de transferencia del efecto y volviendo al dominio del tiempo con una IFFT. 

