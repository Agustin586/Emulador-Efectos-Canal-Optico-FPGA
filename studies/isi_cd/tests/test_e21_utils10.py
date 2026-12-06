"""D3.2c · E21: el desglose pieza por pieza de la configuración decidida suma los totales de E16.

CD (128, 32), 16 carriles, radix-2², 2 polarizaciones: 492 DSP / 28 251 LUT / 50 758 FF.
ISI K = 12, entrada de 12, FFA 2-2-3: 216 DSP (y 18 519 LUT / 23 173 FF de T-E16).
Los factores de calibración salen de ``caracterizacion_lut/resultados.csv``, con el mismo conteo que E9.
"""
import csv
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))

import utils_10 as u  # noqa: E402


@pytest.fixture(scope="module")
def cal():
    return u.calibration()


def test_cd_total_is_e16(cal):
    rows, tot = u.breakdown_cd(cal)
    assert {q: round(tot[q]) for q in tot} == {"DSP": 492, "LUT": 28251, "FF": 50758}
    assert sum(r["DSP"] for r in rows) == 492


def test_isi_total_is_e16(cal):
    rows, tot = u.breakdown_isi(cal)
    assert {q: round(tot[q]) for q in tot} == {"DSP": 216, "LUT": 18519, "FF": 23173}


def test_piece_counts(cal):
    rows, _ = u.breakdown_cd(cal)
    n = {r["pieza"]: r["cantidad"] for r in rows}
    assert n["mariposas radix-2²"] == 7 * 8 * 4  # 7 capas, 8 mariposas por capa, 4 transformadas
    assert n["rotadores variables con ROM de 8 palabras"] == 29 * 4
    assert n["rotadores constantes en DSP"] == 4 * 4
    assert n["×H̄ (multiplicador complejo)"] == 16 * 2


def test_calibration_matches_e9_table(cal):
    """El conteo de cada pieza sintetizada es el de T-E9c (notebook 09)."""
    path = ROOT / "resultados" / "09_evidencias_cd_isi" / "csv" / "T-E9c_calibracion.csv"
    with open(path, newline="") as fh:
        e9 = {r["pieza"]: r for r in csv.DictReader(fh)}
    for c in cal["cal"]:
        r = e9[c["pieza"]]
        assert int(r["LUT conteo"]) == c["LUT conteo"] and int(r["LUT síntesis"]) == c["LUT síntesis"]
    assert cal["K"]["w8"] == pytest.approx(190 / 260)
    assert cal["ROTDSP"] == {"LUT": 0, "FF": 0, "DSP": 3}
    assert cal["ROTVAR"](8) == {"LUT": 9, "FF": 3, "DSP": 3}
