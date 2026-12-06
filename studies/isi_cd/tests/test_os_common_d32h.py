"""D3.2h: los estudios usan el overlap-save del golden (una sola implementación).

``utils_09.os_apply`` es ``emulador.cd.cd_overlap_save`` y los H̄ de ``utils_09.os_hbar`` y
``utils_10.hbar`` son ``emulador.cd.cd_hbar``, bit a bit, para todas las (L, V) de E20.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import utils_09 as u9  # noqa: E402
import utils_10 as u  # noqa: E402
from emulador.cd import cd_hbar, cd_overlap_save  # noqa: E402
from emulador.config import D_si, S_si  # noqa: E402


@pytest.mark.parametrize("lv", u.CONFIGS)
def test_studies_use_golden_overlap_save(lv):
    L, V = lv
    cd = u.cd_nominal(200, S_ps=0.057)
    D, lam, z, S = cd.si()
    Hb = cd_hbar(L - V, u.FS, D, lam, z, S, V=V)
    assert np.array_equal(u.hbar(L, V, cd), Hb)
    assert np.array_equal(u9.os_hbar(L, V, 200, 0.057), cd_hbar(L - V, u9.FS, D_si(u9.D_PS), u9.LAM, u9.z_m(200), S_si(0.057), V=V))
    rng = np.random.default_rng(7)
    x = rng.standard_normal((2, 3001)) + 1j * rng.standard_normal((2, 3001))
    assert np.array_equal(u9.os_apply(x, Hb, V), cd_overlap_save(x, Hb, V))
    assert u9.os_apply is cd_overlap_save
