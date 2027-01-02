"""D3.5 · ``utils_12`` (notebook 12): overlap-save bit a bit con H̄ <W_h, I_h> y contadores de las tablas."""
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import utils_09b as ub  # noqa: E402
import utils_09d as ud  # noqa: E402
import utils_10 as u  # noqa: E402
import utils_11 as w  # noqa: E402
import utils_12 as z  # noqa: E402
from emulador_fixed import cd_overlap_save_fixed  # noqa: E402


@pytest.fixture(scope="module")
def sim():
    return z.Sim(u.pols())


@pytest.fixture(scope="module")
def cases():
    return z.make_cases([u.cd_nominal(200)], {None: None, ("butter", 0.3): w.make_isi("butter", 0.3)})


def core(sim, H, W_d=17, W_c=12):
    r = [cd_overlap_save_fixed(np.concatenate([x, np.zeros(16, complex)]), H, ub.cfg_for(W_d, W_c), V=32) for x in sim.xq]
    return (np.array([q.y[16 : 16 + sim.n] for q in r]), np.array([q.y_internal[16 : 16 + sim.n] for q in r]),
            {k: sum(q.saturations[k] for q in r) for k in r[0].saturations})


@pytest.mark.parametrize("W_d,W_c", [(17, 12), (20, 14)])
def test_same_integers_as_core(sim, cases, W_d, W_c):
    for c in cases:
        y, yi, sat = sim.run(c.H, z.Fmt(W_d=W_d, W_c=W_c, W_h=18, I_h=1))
        yc, yic, sc = core(sim, c.H, W_d, W_c)
        assert np.array_equal(y, yc) and np.array_equal(yi, yic)
        assert [sat[k] for k in ("entrada", "FFT", "×H̄", "IFFT", "salida")] == [sc[k] for k in ("in", "fft", "hbar", "ifft", "out")]


def test_reference_is_the_golden_overlap_save(sim, cases):
    assert np.max(np.abs(sim.ref(cases[1].H) - w.os_apply(sim.xq, cases[1].H, 32))) < 1e-13


def test_control_e17(sim, cases):
    assert sim.measure(cases[0])["SQNR"] == pytest.approx(67.2, abs=0.3)


def test_hbar_q1_saturates_silently_in_core(sim, cases):
    q1 = sim.measure(cases[1], z.Fmt(I_h=1))
    assert q1["SQNR"] < 20 and q1["sat"]["tabla de H̄"] > 0
    assert sum(core(sim, cases[1].H)[2].values()) == 0  # el núcleo informa 0
    q2 = sim.measure(cases[1])
    assert q2["SQNR"] >= 60 and q2["n_sat"] == 0


def test_q1_half_compensated_in_product_is_q2(sim, cases):
    a = sim.run(cases[1].H, z.Fmt(comp="prod"))[0]
    assert np.array_equal(a, sim.run(cases[1].H)[0])


def test_twiddle_saturations():
    assert z.twiddle_sats(12)[0] == 0 and z.twiddle_sats(12)[1] > 0
    assert z.twiddle_sats(9)[0] > 0  # cos(2π/128) no entra en <9, 1>


def test_input_rounding_only_below_17(sim):
    k = sim.forward(z.Fmt(W_d=16))[1]
    assert k == 0


def test_radix4_matches_study_model(sim, cases):
    plan = ud.DECOMPS_128[z.RADIX4]
    x = np.concatenate([sim.xq[0], np.zeros(16, complex)])
    y = ud.os_fixed_mixed(x, cases[0].H, 32, ub.cfg_for(17, 12), plan)[0][16 : 16 + sim.n]
    assert np.array_equal(sim.run(cases[0].H, z.Fmt(I_h=1), plan)[0][0], y)


def test_cost_at_17_12_is_e21():
    _, t = z.cost(17, 12, u.calibration())
    assert [round(t[k]) for k in ("DSP", "LUT", "FF")] == [492, 28251, 50758]


def test_ports():
    assert z.fits_3dsp(17, 12) and z.fits_3dsp(18, 18) and z.fits_3dsp(20, 17)
    assert not z.fits_3dsp(19, 18)
