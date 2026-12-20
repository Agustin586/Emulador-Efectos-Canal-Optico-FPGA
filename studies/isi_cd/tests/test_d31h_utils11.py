"""D3.1h · Notebook 11, sección 9b: G-E9a con la configuración vigente (P = 12) (``utils_11``).

- P = 48, 96 y 192 se leen de T-E9i del notebook 09; P = 12, de E21.
- El modelo de E16 / E21 (conteo D2.9, calibración D2.10, rotador variable medido en D2.13)
  reproduce T-E9i con P = 48, 96 y 192 (no tienen rotadores variables) y E21 con P = 12.
- Sin la pieza de D2.13, la CD con P = 12 da 29 991 LUT / 50 410 FF (116 rotadores variables).
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import utils_09 as u9  # noqa: E402
import utils_10 as u  # noqa: E402
import utils_11 as w  # noqa: E402

T_E9I = u9.OUT / "csv" / "T-E9i_recursos_vigentes_vs_P.csv"


@pytest.fixture(scope="module")
def groups():
    res = w.resources_e21(u.OUT / "csv" / "T-E21d_totales.csv", w.OUT / "csv" / "T-11.8_recursos.csv")
    return w.ge9a_groups(T_E9I, res)


@pytest.fixture(scope="module")
def cal():
    return u.calibration()


def test_groups(groups):
    assert groups[12]["CD"] == {"DSP": 492, "LUT": 28251, "FF": 50758}
    assert groups[12]["ISI"] == {"DSP": 216, "LUT": 18519, "FF": 23173}
    assert groups[48]["separadas"]["DSP"] == 2640 and groups[96]["separadas"]["DSP"] == 4560
    assert groups[192]["instancias"] == 2 and groups[192]["fusionadas"]["DSP"] == 5664
    for g in groups.values():
        assert g["fusionadas"] == g["CD"]
        # T-E9i redondea cada fila por separado: la suma puede diferir en 1
        assert all(abs(g["separadas"][k] - g["CD"][k] - g["ISI"][k]) <= 1 for k in w.KEYS3)


@pytest.mark.parametrize("P", w.P_GE9A)
def test_same_model(groups, cal, P):
    m = w.vigente_model(P, cal)
    for blk in ("CD", "ISI"):
        assert {k: round(m[blk][k]) for k in w.KEYS3} == groups[P][blk]
    assert m["rotadores variables"] == (116 if P == 12 else 0)
    assert m["carriles"] == w.P_FFT_OF[P]


def test_p12_without_d213(cal):
    m = w.vigente_model(12, cal, d213=False)
    assert {k: round(m["CD"][k]) for k in w.KEYS3} == {"DSP": 492, "LUT": 29991, "FF": 50410}
