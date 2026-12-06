# studies/isi_cd/tests/

Cruces del núcleo contra los modelos de los notebooks de estudio. Importan las utilidades desde `../notebooks/` (si faltan, se saltean).

| Archivo | Qué verifica |
|---|---|
| `test_cd_decision38.py` | La CD del golden con (128, 32) coincide con el modelo del 09 (configuración a de E16): H̄ idéntico, NRMSE ≤ 1e-13; la réplica bit a bit (`emulador_fixed`) da los mismos enteros que la de 16 carriles |
| `test_isi_d30b_notebooks.py` | El criterio (e) del núcleo da los mismos coeficientes que `utils_09.design_e`; peor NRMSE con K = 12 (7,13·10⁻³); punto fijo de hardware sin saturaciones y SQNR ≥ 60 dB |

```bash
cd studies/isi_cd && pytest
```
