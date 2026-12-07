"""ISI en punto fijo de hardware (D3.0b): h real, 2 productos por coeficiente, acumulador con 2 bits enteros.

Venía de ``emulador-golden/tests/test_isi_d30b.py`` (separado en D3.2a).
"""
from fractions import Fraction

import numpy as np
import pytest

from emulador.blocks import ISI
from emulador.config import Scenario
from emulador.quantization import quantize
from emulador_fixed import isi_fir_fixed

ESC = Scenario(Rs=60e9, sps=Fraction(6, 5))  # 72 GS/s


def _block(kind, B, **kw):
    return ISI.from_scenario(ESC, profile=kind, B_rel=B, **kw)


def test_fixed_hw_two_products_equal_complex_fir():
    """Con h real, los 2 productos por coeficiente dan los mismos enteros que el FIR complejo de C3.1.

    El recorte a ±0,95 acota el estímulo a escala casi completa para estresar la aritmética;
    no es el nivel de la interfaz común (decisión 42; decisión 34 como regla de margen, D3.4)."""
    rng = np.random.default_rng(0)
    x = quantize(0.25 * (rng.standard_normal(3000) + 1j * rng.standard_normal(3000)) / np.sqrt(2), 16, 1)
    x = np.clip(x.real, -0.95, 0.95) + 1j * np.clip(x.imag, -0.95, 0.95)
    h = _block("bessel", 0.4).h
    hw = isi_fir_fixed(x, h, x_fmt=(16, 1), out_fmt=(16, 1))
    ex = isi_fir_fixed(x, h, x_fmt=(16, 1), out_fmt=(16, 1), mode="explore")
    assert np.array_equal(hw.codes[0], ex.codes[0]) and np.array_equal(hw.codes[1], ex.codes[1])
    assert hw.acc_fmt[1] == 2 and ex.acc_fmt[1] == 1 + 1 + 1 + 4


def test_fixed_hw_rejects_complex_and_long_h():
    with pytest.raises(ValueError, match="solo admite h real"):
        isi_fir_fixed(np.zeros(10, complex), np.array([1.0, 0.3j]))
    with pytest.raises(ValueError):
        isi_fir_fixed(np.zeros(10, complex), np.ones(13) / 13)
    with pytest.raises(ValueError):
        isi_fir_fixed(np.zeros(10, complex), np.ones(3), mode="nope")
    assert isi_fir_fixed(np.zeros(10, complex), np.array([1.0, 0.3j]), mode="explore").y.shape == (10,)
