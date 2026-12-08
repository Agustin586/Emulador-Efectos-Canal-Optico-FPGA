"""D3.2b · E20: controles de las funciones de ``utils_10`` que usa el notebook 10.

- La respuesta efectiva exacta (``h_eff``) es el promedio de las respuestas al
  impulso del overlap-save en las L − V posiciones del período.
- Con CD 0 el bloque es la identidad (alineado: sin el retardo V/2).
- ``os_out`` coincide con el overlap-save del 09 (``utils_09.os_aligned``).
- τ teórico: pendiente −D·z·λ²/c; los tres radix dan la misma salida en flotante.
- El límite R ≤ V coincide con ``cd_os_check``.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import utils_09 as u9  # noqa: E402
import utils_10 as u  # noqa: E402
from emulador.cd import cd_os_check  # noqa: E402


@pytest.mark.parametrize("lv", [(64, 16), (128, 32), (256, 128)])
def test_h_eff_is_mean_of_position_responses(lv):
    L, V = lv
    M = L - V
    cd = u.cd_nominal(200, S_ps=0.092)
    n, n0 = 4 * L + 64, 2 * L
    lags = np.arange(-L, L + 1)
    f = np.linspace(-u.BAND, u.BAND, 101)
    E = np.exp(-2j * np.pi * np.outer(f, lags / u.FS))
    acc = np.zeros(f.size, complex)
    for j in range(M):
        x = np.zeros(n, complex)
        x[n0 + j] = 1.0
        y = u.os_out(x, L, V, cd)
        acc += E @ y[n0 + j + lags]
    H, _ = u.h_eff(L, V, cd, f)
    assert np.max(np.abs(acc / M - H)) < 1e-12


def test_identity_at_cd_zero():
    rng = np.random.default_rng(1)
    x = rng.standard_normal(4096) + 1j * rng.standard_normal(4096)
    c0 = u.cd_nominal(0)
    for lv in u.CONFIGS:
        assert np.max(np.abs(u.os_out(x, *lv, c0) - x)) < 1e-12
        H, dH = u.h_eff(*lv, c0, np.linspace(-u.BAND, u.BAND, 11))
        assert np.max(np.abs(H - 1)) < 1e-13 and np.max(np.abs(u.tau_of(H, dH))) < 1e-22  # < 1e-10 ps


def test_os_out_matches_utils09():
    rng = np.random.default_rng(2)
    x = rng.standard_normal(8192) + 1j * rng.standard_normal(8192)
    cd = u.cd_nominal(150)
    y9 = u9.os_aligned(x, 128, 32, 150, 0.0)
    y = u.os_out(x, 128, 32, cd)
    m = min(y.size, y9.size) - 64
    assert np.max(np.abs(y[:m] - y9[:m])) < 1e-12


def test_tau_th_slope():
    cd = u.cd_nominal(200)
    f = np.linspace(-u.BAND, u.BAND, 5)
    slope = np.polyfit(f, u.tau_th(f, cd), 1)[0] * 1e21
    assert slope == pytest.approx(u.slope_th_ps_GHz(cd), rel=1e-12)
    assert u.slope_th_ps_GHz(cd) == pytest.approx(-1.6028, abs=1e-3)


def test_radix_float_identical():
    rng = np.random.default_rng(3)
    x = 0.25 * (rng.standard_normal(4096) + 1j * rng.standard_normal(4096))
    cd = u.cd_nominal(200)
    outs = [u.radix_float(x, cd, n) for n in u.RADIX]
    rms = np.sqrt(np.mean(np.abs(outs[0]) ** 2))
    for o in outs[1:]:
        assert np.max(np.abs(o - outs[0])) / rms < 1e-14


@pytest.mark.parametrize("lv", [(128, 32), (256, 64)])
def test_cd_max_R_le_V_matches_cd_os_check(lv):
    """Solo las versiones del hardware que acepta ``cd_os_check``; las otras (L, V) usan la misma cuenta."""
    L, V = lv
    cmax = u.cd_max_R_le_V(V)
    assert cd_os_check(u.cd_nominal(cmax).R, L, V) == (L, V)
    with pytest.raises(ValueError):
        cd_os_check(u.cd_nominal(cmax + 0.5).R, L, V)


def test_pulse_width_cd_zero_and_ideal_broadening():
    c0 = u.cd_nominal(0)
    m = u.pulse_widths(128, 32, c0)
    assert abs(m["err_pct"]) < 1e-9 and m["ensanch_ref"] == pytest.approx(1.0, abs=1e-6)
    m200 = u.pulse_widths(128, 32, u.cd_nominal(200))
    assert m200["ensanch_ref"] == pytest.approx(2.338, abs=1e-3)


# --------------------------------------------------------------------------
# E20.7 (D3.2f): bloque del golden y réplica bit a bit
# --------------------------------------------------------------------------
@pytest.mark.parametrize("cd", [u.cd_nominal(0), u.cd_nominal(200), u.corners_e12()[0]])
def test_golden_block_is_os_out(cd):
    rng = np.random.default_rng(4)
    x = rng.standard_normal(3000) + 1j * rng.standard_normal(3000)
    blk = u.golden_block(cd)
    assert (blk.L, blk.V) == (128, 32)
    assert np.max(np.abs(blk.process(x) - u.os_out(x, 128, 32, cd))) < 1e-12


def test_golden_fixed_aligned_full_length_and_no_saturation_at_rms020():
    """Señal común (X), 200 ps/nm, RMS 0,20: largo completo (también con un número entero de tramas),
    mismos enteros que ``fixed_out`` y sin saturaciones; SQNR ≥ 60 dB contra el bloque en flotante."""
    from emulador.quantization import quantize

    cd = u.cd_nominal(200)
    blk = u.golden_block(cd)
    x = u.pols()[0]
    assert x.size % (blk.L - blk.V) == 0  # caso borde: sin la cola de V/2 ceros faltarían las últimas muestras
    xq = quantize(u.scaled(x, 0.20), 16, 1)
    y, sat = u.golden_fixed(xq, blk)
    y2, ns2 = u.fixed_out(xq, cd)
    assert y.size == x.size and np.array_equal(y, y2)
    assert sum(sat.values()) == 0 and ns2 == 0
    assert u.ub.sqnr_db(y, blk.process(xq)) >= 60


def test_decision42_rms020_vs_peak095():
    """Decisión 42 (D3.3): con la señal común, RMS 0,20 no satura la salida de la CD a 200 ps/nm;
    escalar a pico 0,95 por componente (decisión 34) da RMS 0,340 y la salida pasa el fondo de escala."""
    X = u.pols()
    comp = lambda z: np.concatenate([z.real.ravel(), z.imag.ravel()])
    blk = u.golden_block(u.cd_nominal(200))
    x20 = u.scaled(X, 0.20)
    assert np.abs(comp(x20)).max() == pytest.approx(0.558, abs=1e-3)
    assert np.abs(comp(np.stack([blk.process(p) for p in x20]))).max() == pytest.approx(0.856, abs=1e-3)
    x95 = X * 0.95 / np.abs(comp(X)).max()
    assert np.sqrt(np.mean(comp(x95) ** 2)) == pytest.approx(0.340, abs=1e-3)
    assert np.abs(comp(np.stack([blk.process(p) for p in x95]))).max() == pytest.approx(1.457, abs=1e-3)


def test_d32g_criteria_128_32_at_200():
    """D3.2g (decisión 43): criterios de CD equivalente en (128, 32) a 200 ps/nm.

    NRMSE ≤ 1e-2 y EVM sin compensar a ±0,1 puntos de la de la CD ideal (con umbral; D3.2k: sin
    compensador); pendiente de τ y ensanchamiento promedio se informan en %. El ancho en la peor
    posición es solo observación."""
    c = u.cd_nominal(200)
    X = u.pols()
    assert u.err_worst(u.os_out(X, 128, 32, c), u.ref(X, c)) == pytest.approx(2.493e-3, rel=1e-3)
    assert u.err_worst(u.os_out(X, 128, 32, c), u.ref(X, c)) <= u.CRIT_NRMSE
    assert 100 * (u.slope_fit_ps_GHz(128, 32, c) / u.slope_th_ps_GHz(c) - 1) == pytest.approx(-0.0174, abs=1e-3)
    m = u.pulse_widths(128, 32, c)
    assert m["err_medio_pct"] == pytest.approx(0.343, abs=1e-3)
    assert m["err_pct"] == pytest.approx(5.634, abs=1e-3)  # peor posición: observación, no criterio
    for s in u.evm_signals():
        assert abs(u.evm(s, u.os_out(s.samples, 128, 32, c)) - u.evm(s, u.ref(s.samples, c))) <= u.CRIT_EVM_PTS
    assert not hasattr(u, "evm_pair")  # D3.2k: sin compensador en el análisis
    assert not hasattr(u, "CRIT_TAU_PCT") and not hasattr(u, "CRIT_WIDTH_PCT")
