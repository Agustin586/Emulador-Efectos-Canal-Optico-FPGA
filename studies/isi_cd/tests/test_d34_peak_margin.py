"""D3.4 · Decisión 34 como regla de margen: con la señal común a RMS 0,20 por componente
(decisión 42), el pico por componente a la salida de cada bloque es ≤ 0,95 en todo su rango.

Bloques del golden en flotante: ``ChromaticDispersion`` (128, 32) e ``ISI`` en modo hardware
(K = 12, m = 4). Señal común del notebook 08 (DP-16QAM, RRC 0,1, 60 GBd, 1,2 sps, X e Y).

Peor margen medido (D3.4): cascada Butterworth m = 4, B = 0,5·Rs con 200 ps/nm, pico 0,9345
(ISI → CD; 0,9343 en el orden CD → ISI), 0,14 dB por debajo de 0,95. CD sola: 0,8563 a
200 ps/nm (0,90 dB). ISI sola: 0,5766 con Butterworth B = 0,5 (4,34 dB).
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import utils_10 as u  # noqa: E402
from emulador.blocks import ISI  # noqa: E402

PEAK_MAX = 0.95
CDS = [u.cd_nominal(c) for c in (0, 50, 100, 150, 200)] + u.corners_e12()
CD_CASC = [u.cd_nominal(200), max(u.corners_e12(), key=lambda c: abs(c.cd_eff))]
ISIS = [(p, B) for p in ("gaussian", "bessel", "butter") for B in (0.3, 0.4, 0.5)]


@pytest.fixture(scope="module")
def X():
    x = u.pols()
    comp = np.concatenate([x.real.ravel(), x.imag.ravel()])
    assert np.sqrt(np.mean(comp**2)) == pytest.approx(0.20, abs=1e-6)
    return x


def peak(y):
    return float(max(np.abs(y.real).max(), np.abs(y.imag).max()))


def run(blocks, X):
    out = []
    for p in X:
        for b in blocks:
            p = b.process(p)
        out.append(p)
    return np.stack(out)


@pytest.mark.parametrize("cd", CDS, ids=lambda c: c.name)
def test_cd_alone(cd, X):
    blk = u.golden_block(cd)
    assert (blk.L, blk.V) == (128, 32)
    assert peak(run([blk], X)) <= PEAK_MAX


@pytest.mark.parametrize("prof,B", ISIS)
def test_isi_alone(prof, B, X):
    assert peak(run([ISI(profile=prof, B_rel=B)], X)) <= PEAK_MAX


@pytest.mark.parametrize("cd", CD_CASC, ids=lambda c: c.name)
@pytest.mark.parametrize("prof,B", ISIS)
def test_cascade_both_orders(prof, B, cd, X):
    cdb, isi = u.golden_block(cd), ISI(profile=prof, B_rel=B)
    assert peak(run([cdb, isi], X)) <= PEAK_MAX
    assert peak(run([isi, cdb], X)) <= PEAK_MAX


def test_worst_case_value(X):
    """El peor caso medido, para que un cambio que lo acerque a 0,95 se note."""
    y = run([ISI(profile="butter", B_rel=0.5), u.golden_block(u.cd_nominal(200))], X)
    assert peak(y) == pytest.approx(0.9345, abs=5e-4)
