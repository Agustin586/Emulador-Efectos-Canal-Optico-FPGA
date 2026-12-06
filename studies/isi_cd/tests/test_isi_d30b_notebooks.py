"""ISI del golden contra los notebooks 08 y 09 (D3.0b): criterio (e), error con K = 12 y punto fijo.

Compara el núcleo con el diseño (e) de los notebooks 08 y 09 (``utils_08``, ``utils_09``)
sobre la señal común del 08 (72 GS/s, 1,2 sps; RMS 0,20 desde D3.3, decisión 42), y verifica el punto fijo de
hardware (h real, acumulador con 2 bits enteros). Las utilidades de los notebooks no son
parte de ningún paquete: se importan desde ``studies/isi_cd/notebooks/`` (si faltan, esos
tests se saltean). Venía de ``emulador-golden/tests/test_isi_d30b.py`` (separado en D3.2a).
"""
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from emulador.blocks import ISI
from emulador.config import Scenario
from emulador.isi import design_e, isi_apply
from emulador.metrics import nrmse
from emulador.quantization import quantize
from emulador_fixed import isi_fir_fixed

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
@pytest.mark.parametrize("rms", [0.20, pytest.param(0.25, id="rms0.25-explicito")])  # 0,20 por defecto (decisión 42); 0,25, caso explícito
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
