"""ISI: modo hardware a 1,2 sps y peso fuera de banda opcional en exploración (D3.0c).

Hallazgo de D3.0b: a 2 sps la banda de la señal, |f| <= (1 + β)·Rs/2, cubre solo el
55 % hasta Nyquist y el criterio (e) deja la ganancia fuera de banda sin controlar
(Butterworth B = 0,3·Rs: energía de h 939). Decisión: el modo hardware exige 1,2 sps
(decisión 38, E18; la banda cubre el 92 %), y en exploración hay un peso fuera de
banda opcional W = |H_RRC|² + ε para |f| > (1 + β)·Rs/2 (apagado por defecto).
"""
from fractions import Fraction

import numpy as np
import pytest

from emulador.blocks import ISI
from emulador.config import Scenario
from emulador.isi import design_e, prototype
from emulador.metrics import nrmse

SPS12 = Fraction(6, 5)
KINDS = ("gaussian", "bessel", "butter")
B_RELS = (0.3, 0.4, 0.5)


# --------------------------------------------------------------------------
# Punto 1: modo hardware exige 1,2 sps en los perfiles diseñados desde B
# --------------------------------------------------------------------------
def test_block_defaults_are_decision38_scenario():
    blk = ISI(profile="bessel")
    assert (blk.Rs, blk.sps) == (60e9, SPS12) and float(blk.Rs * blk.sps) == 72e9


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("design", ["e", "sampling"])
@pytest.mark.parametrize("sps", [2, 1, Fraction(3, 2), 4])
def test_hw_designed_profiles_require_1p2_sps(kind, design, sps):
    with pytest.raises(ValueError, match=r"se diseña para 1,2 sps.*mode='explore'"):
        ISI(profile=kind, design=design, Rs=32e9, sps=sps)
    assert ISI(profile=kind, design=design, Rs=32e9, sps=sps, mode="explore").h.size == 12


def test_hw_accepts_1p2_sps_given_as_float():
    assert ISI(profile="gaussian", sps=1.2).h.size == 12


def test_hw_taps_and_bypass_have_no_sps_restriction():
    for sps in (1, 2, 4):
        assert np.array_equal(ISI(Rs=32e9, sps=sps).h, [1.0])
        assert ISI(taps=[0.1, 1.0, 0.2], sps=sps).h.size == 3
        assert ISI(profile="echo", echoes=((2, 0.5),), sps=sps).h.size == 3


def test_from_default_scenario_errors_in_hw():
    """``Scenario()`` (config.py, compartido) sigue en 32 GBd y 2 sps: pendiente para el equipo."""
    with pytest.raises(ValueError, match="1,2 sps"):
        ISI.from_scenario(Scenario(), profile="bessel")
    assert ISI.from_scenario(Scenario(), profile="bessel", mode="explore").h.size == 12
    assert ISI.from_scenario(Scenario()).h.size == 1  # bypass


# --------------------------------------------------------------------------
# Punto 2: peso fuera de banda ε (exploración)
# --------------------------------------------------------------------------
def _errors_2sps(h, start, kind="butter", B_rel=0.3, Rs=32e9, rolloff=0.1):
    """NRMSE contra el perfil sin truncar alineado: en el tiempo (hasta Nyquist) y en la banda de la señal."""
    fs = 2 * Rs
    h_ref = prototype(kind, B_rel * Rs, fs, 4)
    e = np.r_[0.0, np.cumsum(h_ref**2)]
    o = int(np.argmax(e[64:] - e[:-64]))
    rng = np.random.default_rng(0)
    x = rng.standard_normal(20000) + 1j * rng.standard_normal(20000)
    y_al = np.convolve(x, h_ref)[o : o + x.size]
    y = np.convolve(x, h)
    n = np.arange(500, 19000)
    t_err = nrmse(y[n - start], y_al[n])
    f = np.fft.fftfreq(8192, 1 / fs)
    band = np.abs(f) <= (1 + rolloff) * Rs / 2
    H = np.fft.fft(h, 8192) * np.exp(-2j * np.pi * f * start / fs)
    Hr = np.fft.fft(h_ref) * np.exp(2j * np.pi * f * o / fs)
    b_err = np.linalg.norm((H - Hr)[band]) / np.linalg.norm(Hr[band])
    return float(np.sum(h**2)), t_err, b_err, float(20 * np.log10(np.max(np.abs(H[~band]))))


def test_oob_eps_fixes_butter_B03_at_2sps():
    """Medido (Butterworth, B = 0,3·Rs, 2 sps, K = 12):
    ε = 0    : energía 938,7; NRMSE hasta Nyquist 30,6; en banda 7,4e-3; máx |H| fuera +38,6 dB
    ε = 1e-3 : energía 1,005; NRMSE hasta Nyquist 7,1e-2; en banda 1,14e-2; máx |H| fuera -13,7 dB
    ε = 1e-2 : energía 1,000; NRMSE hasta Nyquist 2,1e-2; en banda 1,12e-2; máx |H| fuera -16,9 dB
    """
    kw = dict(profile="butter", B_rel=0.3, Rs=32e9, sps=2, mode="explore")
    blk0 = ISI(**kw)
    E0, t0, b0, oob0 = _errors_2sps(blk0.h.real, blk0.start)
    assert E0 > 900 and t0 > 10 and oob0 > 30
    for eps, (E_exp, t_max, b_max, oob_max) in {1e-3: (1.005, 0.08, 0.012, -13), 1e-2: (1.000, 0.025, 0.012, -16)}.items():
        blk = ISI(**kw, oob_eps=eps)
        E, t, b, oob = _errors_2sps(blk.h.real, blk.start)
        assert E == pytest.approx(E_exp, abs=2e-3)
        assert t < t_max and b < b_max and oob < oob_max


def test_oob_eps_zero_is_default_and_identical():
    """ε = 0 (por defecto): mismo cálculo que D3.0b (y que ``utils_09.design_e``, test_isi_d30b)."""
    for kind in KINDS:
        for B in B_RELS:
            h0, s0, e0 = design_e(kind, B * 60e9, 72e9, 60e9, 4, 12, 0.1)
            h1, s1, e1 = design_e(kind, B * 60e9, 72e9, 60e9, 4, 12, 0.1, eps=0.0)
            assert s0 == s1 and np.array_equal(h0, h1) and e0 == e1
            blk = ISI(profile=kind, B_rel=B)
            assert blk.oob_eps == 0.0 and np.array_equal(blk.h.real, h0)


def test_oob_eps_only_in_explore():
    with pytest.raises(ValueError, match="solo de exploración"):
        ISI(profile="bessel", oob_eps=1e-3)
    with pytest.raises(ValueError):
        ISI(profile="bessel", mode="explore", oob_eps=-1e-3)
    with pytest.raises(ValueError):
        design_e("bessel", 24e9, 72e9, 60e9, eps=-1.0)


# --------------------------------------------------------------------------
# Punto 3: ganancia fuera de banda a 1,2 sps, modo hardware
# --------------------------------------------------------------------------
# máx |H(f)| [dB] entre (1 + β)·Rs/2 = 33 GHz y 0,6·Rs = 36 GHz (Nyquist), medido en D3.0c
OOB_MEASURED_DB = {
    ("gaussian", 0.3): -6.99, ("gaussian", 0.4): -3.66, ("gaussian", 0.5): -2.25,
    ("bessel", 0.3): -9.98, ("bessel", 0.4): -4.07, ("bessel", 0.5): -3.45,
    ("butter", 0.3): -16.09, ("butter", 0.4): -11.98, ("butter", 0.5): -5.65,
}
OOB_BOUND_DB = -1.0  # peor caso medido -2,25 dB (gaussiano, B = 0,5·Rs): margen de 1,25 dB


def _oob_gain_db(h, Rs=60e9, fs=72e9, rolloff=0.1):
    f = np.linspace((1 + rolloff) * Rs / 2, 0.6 * Rs, 2001)
    H = np.exp(-2j * np.pi * np.outer(f, np.arange(h.size)) / fs) @ h
    return float(20 * np.log10(np.max(np.abs(H))))


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("B", B_RELS)
def test_hw_out_of_band_gain_at_1p2_sps(kind, B):
    g = _oob_gain_db(ISI(profile=kind, B_rel=B).h.real)
    assert g == pytest.approx(OOB_MEASURED_DB[(kind, B)], abs=0.01)
    assert g <= OOB_BOUND_DB
