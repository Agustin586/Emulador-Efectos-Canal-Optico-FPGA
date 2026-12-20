"""D3.1g · Notebook 11, sección 9: recursos contra la CD de tres opciones (``utils_11``).

- La fórmula (B) de E4 con P = 12 da exactamente 1/4 de los DSP de T-E4 (P = 48).
- El K de cada CD sale de T-E3b del notebook 09 (escenario vigente, S = 0).
- Opción 1 (fusión) = la CD sola de E21; opción 2 = CD + ISI separadas de E21.
- En el punto de diseño (200 ps/nm, NRMSE ≤ 1e-2): 492, 708 y 792 DSP.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import utils_09 as u9  # noqa: E402
import utils_10 as u  # noqa: E402
import utils_11 as w  # noqa: E402

T_E3B = u9.OUT / "csv" / "T-E3b_K_fir_y_error_os.csv"
T_E4 = u9.OUT / "csv" / "T-E4_dsp_fir_por_cd.csv"
T_E21D = u.OUT / "csv" / "T-E21d_totales.csv"
T_118 = w.OUT / "csv" / "T-11.8_recursos.csv"


@pytest.fixture(scope="module")
def kfir():
    return w.k_fir_e3(T_E3B)


@pytest.fixture(scope="module")
def res():
    return w.resources_e21(T_E21D, T_118)


def test_fir_formula():
    # 2 polarizaciones · 12 · ⌈K/2⌉ · 3
    assert w.fir_cd_dsp(15) == 2 * 12 * 8 * 3 == 576
    assert w.fir_cd_dsp(1) == 72
    assert w.fir_cd_dsp(14) == w.fir_cd_dsp(13) == 504


def test_k_from_e3(kfir):
    assert sorted(kfir) == [float(c) for c in u9.CD_GRID]
    assert kfir[200.0] == {1e-2: 15, 1e-3: 27}
    assert kfir[800.0] == {1e-2: 39, 1e-3: 59}


def test_quarter_of_e4_p48(kfir):
    for r in w.read_csv(T_E4):
        k = kfir[float(r["CD ps/nm"])]
        for tol, col in ((1e-2, "B 0.01 P=48"), (1e-3, "B 0.001 P=48")):
            assert 4 * w.fir_cd_dsp(k[tol]) == int(r[col])


def test_design_point(kfir, res):
    d = w.dsp_options(200, kfir, res)
    assert (d["1"], d["2"], d["3 1e-2"]) == (492, 708, 792)
    assert res["fus"] == {"DSP": 492, "LUT": 28251, "FF": 50758}
    assert res["ISI"] == {"DSP": 216, "LUT": 18519, "FF": 23173}


def test_crossings(kfir, res):
    grid = u9.CD_GRID
    assert w.first_cd_above(grid, kfir, res, "3 1e-2", "1") == 25
    assert w.first_cd_above(grid, kfir, res, "3 1e-2", "2") == 150
    assert w.first_cd_above(grid, kfir, res, "2", "1") == 0
