"""D3.1x · Desempate determinista del criterio (e).

Con el gaussiano (simétrico) y K par hay dos posiciones con exactamente el mismo
error: la ventana de más energía del prototipo y la posición de los K taps.
Antes, el empate lo decidía el ruido numérico (otro Rs, otra BLAS) y salía h
invertido en el tiempo. Ahora gana siempre la primera posición dentro de la
tolerancia ``E_TIE_TOL``.
"""

from fractions import Fraction

import numpy as np
import pytest

from emulador.blocks import ISI
from emulador.isi import profiles


def test_first_best_picks_first_within_tolerance():
    v = np.array([0.3, 1.0, 1.0 - 1e-15, 1.0 + 1e-15, 0.2])
    assert profiles._first_max(v) == 1
    assert profiles._first_max(-v) == 4
    assert profiles._first_max(np.array([0.0, 1.0, 1.0 + 1e-9])) == 2  # fuera de la tolerancia: gana el mayor


@pytest.mark.parametrize("Rs", [32e9, 60e9, 64e9, 100e9, 200e9])
def test_gaussian_design_independent_of_Rs(Rs):
    """Mismo B/Rs y sps: mismos taps y misma posición, sin importar Rs (el empate ya no depende del ruido)."""
    h0, s0, e0 = profiles.design_e("gaussian", 0.4 * 32e9, 1.2 * 32e9, 32e9)
    h, s, e = profiles.design_e("gaussian", 0.4 * Rs, 1.2 * Rs, Rs)
    assert s == s0
    assert np.max(np.abs(h - h0)) < 1e-8
    assert abs(e - e0) < 1e-12


@pytest.mark.parametrize("B_rel", [0.3, 0.4, 0.5])
def test_gaussian_tie_resolves_to_first_position(B_rel):
    """En el empate gana la primera posición: h[0] es el extremo de la cola izquierda, no el espejo."""
    Rs = 60e9
    h, s, _ = profiles.design_e("gaussian", B_rel * Rs, 1.2 * Rs, Rs)
    h_mirror = h[::-1]
    # el gaussiano es simétrico: el espejo es igual de bueno; se elige siempre el mismo de los dos
    for Rs2 in (32e9, 100e9):
        h2, s2, _ = profiles.design_e("gaussian", B_rel * Rs2, 1.2 * Rs2, Rs2)
        assert s2 == s
        assert np.max(np.abs(h2 - h)) < 1e-8
        if np.max(np.abs(h - h_mirror)) > 1e-8:
            assert np.max(np.abs(h2 - h_mirror)) > 1e-8


def test_block_gaussian_same_taps_for_any_Rs():
    sps = Fraction(6, 5)
    hs = [ISI(profile="gaussian", Rs=Rs, sps=sps).coefficients()["h"] for Rs in (32e9, 60e9, 100e9)]
    for h in hs[1:]:
        assert np.max(np.abs(h - hs[0])) < 1e-8
