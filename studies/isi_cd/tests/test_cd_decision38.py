"""CD del golden con (L, V) = (128, 32) contra el modelo del notebook 09 (D3.0, decisión 38).

La configuración a de E16 (overlap-save (128, 32), FFT radix-2² de 16 carriles,
W_d = 17 y W_c = 12) es la decidida por el equipo el 05/12/2026. El bloque
``ChromaticDispersion`` por defecto tiene que dar la misma salida en flotante que
el modelo del notebook 09 (``utils_09.os_hbar`` / ``os_apply`` y el grafo radix-2²
de ``utils_09d.os_float_mixed``) hasta el error numérico, y la réplica bit a bit
del núcleo (``cd_overlap_save_fixed``) los mismos enteros que la de 16 carriles
(``utils_09d.os_fixed_mixed``, T-E16f).

Las utilidades del notebook no son parte del paquete: se importan desde
``studies/isi_cd/notebooks/`` (si faltan, el test se saltea).
"""
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from emulador.blocks import ChromaticDispersion
from emulador.cd import cd_hbar, cd_overlap_save
from emulador.config import D_si, HardwareParams, S_si, Scenario
from emulador_fixed.cd_fft import cd_overlap_save_fixed
from emulador.metrics import nrmse
from emulador.quantization import quantize
from emulador.stimuli import comm_signal

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
u9 = pytest.importorskip("utils_09")
ub = pytest.importorskip("utils_09b")
ud = pytest.importorskip("utils_09d")

ESC = Scenario(Rs=60e9, sps=Fraction(6, 5))  # 72 GS/s, el escenario del notebook 09
CASES = [(0, 0.0), (10, 0.0), (100, 0.0), (200, 0.0), (200, 0.057)]  # (CD acumulada [ps/nm], S)
RMS = 0.20  # nivel común por canal real (decisión 42, D3.3)


def _pol(seed):
    """Una polarización DP-16QAM a 1,2 sps con RMS 0,20 por canal real (nivel común, decisión 42; antes 0,25)."""
    x = comm_signal(ESC, mod="qam16", n_symbols=3000, seed=seed).samples
    return x * RMS / np.sqrt(np.mean(x.real**2 + x.imag**2) / 2)


def _block(cd_ps_nm, S_ps):
    return ChromaticDispersion.from_scenario(ESC, D_ps_nm_km=u9.D_PS, length_km=cd_ps_nm / u9.D_PS, S_ps_nm2_km=S_ps)


def test_notebook09_scenario_matches():
    assert ESC.fs == u9.FS == 72e9 and ESC.wavelength == u9.LAM
    hw = HardwareParams()
    assert (hw.L_CD, hw.V_CD) == u9.OS_PAIRS[0] == (128, 32)
    assert hw.P_FFT == ud.LANES16 == 16


@pytest.mark.parametrize("cd_ps_nm, S_ps", CASES)
def test_float_block_matches_notebook09_config_a(cd_ps_nm, S_ps):
    """Bloque por defecto = modelo en flotante de la configuración a del notebook 09."""
    blk = _block(cd_ps_nm, S_ps)
    assert (blk.L, blk.V, blk.delay_samples) == (128, 32, 16)
    Hb = u9.os_hbar(128, 32, cd_ps_nm, S_ps)
    assert np.max(np.abs(blk.Hbar - Hb)) < 1e-13
    z = cd_ps_nm / u9.D_PS * 1e3
    assert np.max(np.abs(cd_hbar(96, u9.FS, D_si(u9.D_PS), u9.LAM, z, S_si(S_ps), V=32) - Hb)) < 1e-13

    x = np.stack([_pol(1), _pol(2)])  # X e Y
    n = x.shape[-1]
    ref = u9.os_apply(x, Hb, 32)
    y_hw = blk.process_hw(x)
    assert nrmse(y_hw, ref[..., :n]) < 1e-13
    assert nrmse(cd_overlap_save(x, blk.Hbar, 32), ref) < 1e-13
    assert nrmse(blk.process(x), u9.os_aligned(x, 128, 32, cd_ps_nm, S_ps)) < 1e-13
    # el grafo radix-2² en flotante (desplazamientos y ganancia de H̄ del plan) da lo mismo
    plan = ud.plan_for(128)
    for p in range(2):
        assert nrmse(cd_overlap_save(x[p], blk.Hbar, 32), ud.os_float_mixed(x[p], Hb, 32, plan)) < 1e-13


@pytest.mark.parametrize("cd_ps_nm, S_ps", [(10, 0.0), (200, 0.0), (200, 0.057)])
def test_fixed_matches_notebook09_16_lanes_bit_exact(cd_ps_nm, S_ps):
    """Réplica del núcleo con (128, 32) y (17, 12) = modelo de 16 carriles de E16 (T-E16f), bit a bit."""
    blk = _block(cd_ps_nm, S_ps)
    cfg = ub.cfg_for(17, 12)  # entrada y salida Q1.15, como el notebook 09
    plan = ud.plan_for(128)
    for seed in (3, 4):
        xq = quantize(_pol(seed), 16, 1)
        res = cd_overlap_save_fixed(xq, blk.Hbar, cfg, V=blk.V)
        y16, yi16, ns16 = ud.os_fixed_mixed(xq, blk.Hbar, 32, cfg, plan, Pf=ud.LANES16)
        y_c, yi_c, ns_c = ub.os_fixed(xq, blk.Hbar, 32, cfg)
        assert np.array_equal(res.y, y16) and np.array_equal(res.y_internal, yi16)
        assert np.array_equal(res.y, y_c) and np.array_equal(res.y_internal, yi_c)
        assert sum(res.saturations.values()) - res.saturations["in"] == ns16 == ns_c
