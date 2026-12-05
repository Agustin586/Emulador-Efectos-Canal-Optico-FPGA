"""ISI del golden a la propuesta (D3.0b): 4 FIR reales, K = 12, criterio (e), B de 0,3 a 0,5·Rs.

Compara el núcleo con el diseño (e) de los notebooks 08 y 09 (``utils_08``, ``utils_09``)
sobre la señal común del 08 (72 GS/s, 1,2 sps, RMS 0,25), y verifica el punto fijo de
hardware (h real, acumulador con 2 bits enteros). Las utilidades del notebook no son
parte del paquete: se importan desde ``notebooks/`` (si faltan, esos tests se saltean).
"""
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from emulador.blocks import ISI
from emulador.config import Scenario
from emulador.fixed_point import isi_fir_fixed
from emulador.isi import design_e, isi_apply
from emulador.isi.profiles import K_MAX, K_MAX_EXPLORE
from emulador.metrics import nrmse
from emulador.quantization import quantize

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

ESC = Scenario(Rs=60e9, sps=Fraction(6, 5))  # 72 GS/s
PROFILES = (("gaussian", None), ("bessel", 4), ("butter", 4))
B_RELS = (0.3, 0.4, 0.5)
CASES = [(k, m, B) for k, m in PROFILES for B in B_RELS]


@pytest.fixture(scope="module")
def nb():
    """Utilidades de los notebooks 08 y 09, señal común y sistema del criterio (e) como en el 09."""
    u8 = pytest.importorskip("utils_08")
    u9 = pytest.importorskip("utils_09")
    ch = u8.common_signal()["channels"]
    X = ch[0] + 1j * ch[1]
    tr, te = u8.split_indices(X.size, 512)
    # la parte en frecuencia de LagGram (la única que usa el criterio (e)) no depende de la señal
    gram = u8.LagGram(X[:6000], np.arange(600, 2400))
    W = u8.rc_weight(gram.f_band)
    return {"u8": u8, "u9": u9, "ch": ch, "X": X, "te": te, "gram": gram, "W": W, "G": gram.G_weighted(W)}


def _block(kind, B, **kw):
    return ISI.from_scenario(ESC, profile=kind, B_rel=B, **kw)


# --------------------------------------------------------------------------
# Punto 3: criterio (e) del núcleo = el de los notebooks
# --------------------------------------------------------------------------
@pytest.mark.parametrize("kind, m, B", CASES)
def test_design_e_matches_notebooks(nb, kind, m, B):
    h_nb, start_nb, *_ = nb["u9"].design_e(nb["gram"], nb["G"], nb["W"], kind, m, B, 12, nb["X"], nb["te"])
    h, start, _ = design_e(kind, B * ESC.Rs, ESC.fs, ESC.Rs, m or 4, 12, ESC.rolloff)
    assert start == start_nb
    assert np.max(np.abs(h - h_nb)) < 1e-12  # medido: 0 (mismo cálculo)
    blk = _block(kind, B)
    assert blk.h.size == 12 and not np.any(blk.h.imag)
    assert np.max(np.abs(blk.h.real - h_nb)) < 1e-12 and blk.start == start_nb


# --------------------------------------------------------------------------
# Punto 7: error del FIR con K = 12 contra el perfil sin truncar
# --------------------------------------------------------------------------
def test_fir_error_K12_is_the_proposal(nb):
    """Peor NRMSE de (e) con K = 12 sobre la señal común (como el 09): 7,13e-3 (Bessel, B = 0,5); cumple 1e-2."""
    u8, X, te = nb["u8"], nb["X"], nb["te"]
    errs = {}
    for kind, m, B in CASES:
        blk = _block(kind, B)
        h_ref = u8.h_reference(kind, m, B)
        o64, _ = u8.best_window(h_ref, 64)
        y_full = np.convolve(X, h_ref)
        y_al = y_full[o64 : o64 + X.size]
        errs[(kind, B)] = nrmse(u8.apply_at(X, blk.h.real, blk.start, te), y_al[te])
    worst = max(errs, key=errs.get)
    assert worst == ("bessel", 0.5)
    assert errs[worst] == pytest.approx(7.13e-3, rel=2e-3)  # medido: 7,1266e-3
    assert errs[worst] <= 1e-2


# --------------------------------------------------------------------------
# Punto 6: punto fijo de hardware con acumulador de 2 bits enteros
# --------------------------------------------------------------------------
@pytest.mark.parametrize("kind, m, B", CASES)
@pytest.mark.parametrize("rms", [0.20, 0.25])
def test_fixed_hw_no_saturation_and_sqnr(nb, kind, m, B, rms):
    """Q1.15 de entrada y salida, h <18, 1>, acumulador <34, 2>: sin saturaciones y SQNR ≥ 60 dB
    (decisión 27) contra el FIR flotante con la misma entrada. Medido: 87,3 a 89,7 dB; pico del
    acumulador ≤ 0,72."""
    h = _block(kind, B).h
    ch = nb["ch"] * rms / nb["u8"].RMS_TARGET
    for x in (ch[0] + 1j * ch[1], ch[2] + 1j * ch[3]):  # X e Y: 4 canales reales
        xq = quantize(x, 16, 1)
        res = isi_fir_fixed(xq, h, x_fmt=(16, 1), h_fmt=(18, 1), out_fmt=(16, 1))
        assert res.acc_fmt == (2 + 15 + 17, 2)
        assert res.saturations == {"x": 0, "h": 0, "acc": 0, "out": 0}
        ref = isi_apply(xq, h)
        sqnr = 10 * np.log10(np.sum(np.abs(ref) ** 2) / np.sum(np.abs(res.y - ref) ** 2))
        assert sqnr >= 60


def test_fixed_hw_two_products_equal_complex_fir():
    """Con h real, los 2 productos por coeficiente dan los mismos enteros que el FIR complejo de C3.1."""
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
