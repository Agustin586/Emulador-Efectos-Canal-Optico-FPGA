# Notas de las figuras de presentación

D3.5, notebook `12_anchos_fusion`. Las escribe el notebook con los valores calculados; no editar a mano.

## P1_sqnr_por_nodo

**Título:** Los datos (70,4 dB) y los twiddles (69,8 dB) fijan la precisión; H̄ y la interfaz quedan por encima de 87 dB

- **Para decir:** Si cuantizamos un nodo por vez, los datos internos y los twiddles son los que mandan; a H̄ y a la interfaz les sobra precisión.
- **Dato principal:** Con los anchos vigentes: datos de 17 bits, 70,4 dB; twiddles de 12, 69,8 dB; interfaz de 16, 87,1 dB; H̄ de 18, 103,9 dB.
- **Limitación:** Medido con los 5 peores casos de 17/12. Los datos de menos de 17 bits incluyen un redondeo más a la entrada, que el modelo del hardware hoy no admite.

## P2_mapa_wd_wc

**Título:** 16/11 es el mínimo que cumple 60 dB (61,6 dB); 17/12 deja 7,2 dB de margen

- **Para decir:** 17/12 cumple con 7,2 dB de margen; con un bit menos en cada uno todavía se cumple, pero con 1,6 dB.
- **Dato principal:** 17/12: 67,2 dB; 16/11: 61,6 dB, los dos en el peor de 100 casos y sin saturaciones.
- **Limitación:** Solo los pares 16/11, 16/12, 17/11, 17/12 están confirmados con los 100 casos; las demás celdas usan los 5 peores y son una cota superior. Los anchos con asterisco no los admite hoy el modelo del hardware.

## P3_formato_hbar

**Título:** Con la ISI, H̄ llega a 1,40: con un solo bit entero satura y la SQNR cae a 14,9 dB; con dos da 67,2 dB

- **Para decir:** Al sumar la ISI, H̄ pasa de 1 y el formato actual lo recorta sin avisar; con un bit entero más se arregla, sin más bits totales.
- **Dato principal:** Componente máxima 1,397; peor caso 14,9 dB con <18, 1> y 67,2 dB con <18, 2>.
- **Limitación:** Vale para los 9 perfiles de ISI probados, normalizados en energía; un perfil más angosto puede necesitar otro bit entero.

## P4_sqnr_vs_cd

**Título:** Con 17/12 la SQNR no baja de 67,2 dB en todo el rango de CD, con ISI o sin ella

- **Para decir:** La precisión del bloque casi no depende de cuánta CD haya ni del perfil de ISI.
- **Dato principal:** Entre 67,21 y 67,86 dB de 0 a 200 ps/nm, sin saturaciones.
- **Limitación:** Cada punto es la peor B del perfil, con 3 semillas; el eje vertical no empieza en cero.

## P5_costo_por_bit

**Título:** Cada bit de W_d cuesta unas 1160 LUT y 2730 FF, y ningún DSP hasta 18 bits

- **Para decir:** Un bit más o menos en los datos mueve alrededor del 4 % de las LUT y el 5 % de los registros; los DSP no cambian hasta 18 bits.
- **Dato principal:** 17/12: 28251 LUT, 50758 FF y 492 DSP. Por bit de W_d: 1162 LUT (4,1 %) y 2730 FF (5,4 %).
- **Limitación:** Solo 17 está calibrado con síntesis; el resto es conteo. Con W_d de 19 o 20 y H̄ de 18 bits, el producto por H̄ ya no entra en 3 DSP y el conteo no lo refleja.

## P6_constelacion

**Título:** El punto fijo agrega un error de 0,041 % de EVM: solo se ve ampliado 1000 veces

- **Para decir:** Las dos constelaciones son iguales a simple vista; lo que se ve abierto es la ISI que emulamos, no el punto fijo.
- **Dato principal:** Bessel con B = 0,4·Rs y 200 ps/nm: EVM 15,75 % en flotante y 15,75 % en fijo; el error solo, 0,041 %.
- **Limitación:** Un solo caso y 8192 símbolos; se compensa solo la CD, sin ecualizar la ISI.
