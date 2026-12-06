# studies/isi_cd/caracterizacion_lut/

Síntesis e implementación **fuera de contexto** en Vivado 2024.2 de piezas chicas de la FFT, para calibrar el modelo de recursos del notebook 09 (D2.2, D2.10 y D2.13). Dispositivo `xczu48dr-fsvg1517-2-e` (ZCU208), reloj de 2,667 ns (375 MHz).

| Archivo | Qué es |
|---|---|
| `rtl/` | Verilog de cada pieza: sumador con registro (`add_reg.v`), mariposas radix-2 y radix-4 (`bfly_r2.v`, `bfly_r4.v`), rotadores constantes en LUT y en DSP (`rot_const.v`, `rot_const_dsp.v`), W8 constante y con multiplexor (`rot_w8.v`, `rot_w8_mux.v`), multiplicador complejo de 3 DSP (`cmul3.v`) y rotadores variables con ROM (`rot_var_rom_c8.v`, `rot_var_rom_c24.v`) |
| `gen_rot_var_rom.py` | Genera `rtl/rot_var_rom_c*.v` con la ROM de un carril real de la FFT de 16 carriles (usa `../notebooks/utils_09d.py`) |
| `run.tcl` | Flujo de Vivado: sintetiza, ubica y rutea cada caso, y escribe una fila por caso en `resultados.csv` |
| `reportes/` | Reportes de utilización (`*.util.rpt`) y de tiempos (`*.timing.rpt`) de cada caso |
| `resultados.csv` | LUT, FF, DSP, CARRY8 y WNS por caso: es lo que lee el notebook 09 (`utils_09b.OUT_CAL`) |

```bash
cd studies/isi_cd/caracterizacion_lut
/tools/Xilinx/Vivado/2024.2/bin/vivado -mode batch -nojournal -nolog -source run.tcl [-tclargs caso1 caso2 ...]
```

Sin argumentos corre todos los casos; con argumentos, solo esos (reemplaza sus filas en `resultados.csv`). Para correr el notebook 09 **no** hace falta Vivado: lee `resultados.csv`.
