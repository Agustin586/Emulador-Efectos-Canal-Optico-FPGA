"""ISI del golden a la propuesta (D3.0b): 4 FIR reales, K = 12, criterio (e), B de 0,3 a 0,5·Rs.

Modos del bloque (hardware y exploración). Desde D3.2a, los cruces contra los notebooks 08
y 09 están en ``studies/isi_cd/tests/test_isi_d30b_notebooks.py`` y los del punto fijo,
en ``models/fixed_point/emulador-real/emulador-fixed/tests/test_isi_fixed_d30b.py``.
"""
from fractions import Fraction

import numpy as np
import pytest

from emulador.blocks import ISI
from emulador.config import Scenario
from emulador.isi.profiles import K_MAX, K_MAX_EXPLORE

ESC = Scenario(Rs=60e9, sps=Fraction(6, 5))  # 72 GS/s


def _block(kind, B, **kw):
    return ISI.from_scenario(ESC, profile=kind, B_rel=B, **kw)


# --------------------------------------------------------------------------
# Modos del bloque
# --------------------------------------------------------------------------
def test_constants():
    assert (K_MAX, K_MAX_EXPLORE) == (12, 32)
    blk = ISI(profile="bessel")  # 60 GBd y 1,2 sps por defecto (D3.0c)
    assert (blk.mode, blk.design, blk.B_rel, blk.order, blk.h.size) == ("hardware", "e", 0.4, 4, 12)
    assert (blk.Rs, blk.sps) == (60e9, Fraction(6, 5))


@pytest.mark.parametrize(
    "kw",
    [{"taps": [1, 0.3j]}, {"profile": "echo", "echoes": ((2, 0.3j),)},
     {"profile": "measured", "H_measured": lambda f: np.exp(-2j * np.pi * f * 1.5 / 64e9) * (np.abs(f) < 2e10)}],
)
def test_hw_rejects_complex_profiles_with_clear_message(kw):
    with pytest.raises(ValueError, match=r"solo admite h real.*H̄ = H_CD · H_ISI"):
        ISI(**kw)
    assert ISI(**kw, mode="explore").h.size >= 2  # siguen disponibles en exploración


@pytest.mark.parametrize("B_rel", [0.29, 0.51, 0.6, 0.8])
def test_hw_rejects_B_outside_range(B_rel):
    with pytest.raises(ValueError, match="E18"):
        ISI(profile="bessel", B_rel=B_rel, sps=Fraction(6, 5))
    assert ISI(profile="bessel", B_rel=B_rel, mode="explore", design="sampling", K=16).h.size == 16


def test_hw_accepts_range_edges_and_real_taps():
    for B in (0.3, 0.5):
        assert ISI.from_scenario(ESC, profile="butter", B_rel=B).h.size == 12
    assert ISI(taps=[0.1, 1.0, 0.2]).delay_samples == 1  # h real de hasta 12: lo carga el FIR
    assert ISI(profile="echo", echoes=((2, 0.5),)).h.size == 3  # eco real


@pytest.mark.parametrize("kw", [{"order": 3}, {"order": 6}, {"K": 16}, {"K": 8}])
def test_hw_rejects_other_order_and_K(kw):
    with pytest.raises(ValueError):
        ISI(profile="butter", sps=Fraction(6, 5), **kw)
    assert ISI(profile="butter", mode="explore", **kw).h.size == kw.get("K", 12)


def test_sampling_design_is_an_option():
    """El muestreo en frecuencia con truncado sigue disponible (también en hardware, con K = 12)."""
    from emulador.isi import analog

    blk = ISI.from_scenario(ESC, profile="bessel", design="sampling")
    assert np.max(np.abs(blk.h - analog("bessel", 0.4 * ESC.Rs, ESC.fs, 4, 12))) < 1e-12


@pytest.mark.parametrize("kw", [{"mode": "fpga"}, {"design": "ls"}])
def test_rejects_unknown_mode_and_design(kw):
    with pytest.raises(ValueError):
        ISI(profile="gaussian", **kw)
