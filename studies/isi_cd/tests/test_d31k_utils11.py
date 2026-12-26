"""D3.1k · Notebook 11, sección 10: radix de la FFT del bloque fusionado (``utils_11``).

- El bloque fusionado usa las mismas FFT que la CD sola; solo cambia H̄.
- En flotante, los grafos por radix dan la misma salida que ``numpy.fft`` con el H̄ fusionado.
- La tabla T-11.10 sale de T-E17, T-E19 y T-E19a del notebook 09; la latencia de la radix-2², igual a T-E16a.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import utils_09 as u9  # noqa: E402
import utils_09d as ud  # noqa: E402
import utils_10 as u  # noqa: E402
import utils_11 as w  # noqa: E402

R09 = u9.OUT / "csv"


@pytest.fixture(scope="module")
def x():
    rng = np.random.default_rng(31)
    return 0.2 * (rng.standard_normal((2, 9600)) + 1j * rng.standard_normal((2, 9600)))


def test_same_fft(x):
    cd, p = u.cd_nominal(200), w.make_isi("bessel", 0.4)
    H = [w.hbar_cd(128, 32, cd), w.hbar_fused(128, 32, cd, p)]
    (ya, ca), (yb, cb) = (w.fft_calls(x, h) for h in H)
    assert ca == cb == [("fft", (2, 100, 128)), ("ifft", (2, 100, 128))]
    assert np.array_equal(yb, w.os_raw(x, H[1], 32)) and not np.allclose(ya, yb)
    for h, y in zip(H, w.shared_fft_outputs(x[0], H)):
        assert np.array_equal(y, ud.os_float_mixed(x[0], h, 32, ud.DECOMPS_128[w.RADIX_10[0]]))


@pytest.mark.parametrize("name", w.RADIX_10)
@pytest.mark.parametrize("kind, B", [("bessel", 0.4), ("butter", 0.5)])
@pytest.mark.parametrize("cd_ps_nm", [0, 200])
def test_radix_float(x, name, kind, B, cd_ps_nm):
    cd = u.cd_nominal(cd_ps_nm) if cd_ps_nm else None
    assert w.radix_diff(x, w.hbar_fused(128, 32, cd, w.make_isi(kind, B)), name)[1] < 1e-14


def test_table():
    t = w.radix_table(R09)
    a, b, c = (t[n] for n in w.RADIX_10)
    assert [(r["DSP"], r["LUT"], r["FF"]) for r in (a, b, c)] == [(492, 28251, 50758), (420, 26103, 44732), (636, 31571, 52044)]
    for r in (a, b, c):  # 4 transformadas × 3 DSP por rotador + 32 multiplicadores por H̄ × 3 DSP
        assert r["DSP"] == 12 * r["rotadores en DSP"] + 96
        assert (r["carriles"], r["ciclos por bloque"]) == (16, 8)
    assert (a["WNS 375"], b["WNS 375"]) == (1.765, 0.265)
    assert a["WNS 184 est."] == pytest.approx(4.524, abs=1e-3) and b["WNS 184 est."] == pytest.approx(3.024, abs=1e-3)
    e16a = next(r for r in w.read_csv(R09 / "T-E16a_tasas_error_latencia.csv") if r["config."] == "a")
    assert a["latencia"] == int(e16a["latencia [ciclos]"])
