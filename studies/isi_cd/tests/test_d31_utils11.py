"""D3.1 · ISI en frecuencia contra FIR en el tiempo (``utils_11``, notebook 11).

- Con (128, 32) el H̄ de la CD de ``utils_11`` es el ``Hbar`` de ``ChromaticDispersion``.
- H_ISI en la grilla de 128 puntos es la DTFT exacta del perfil sin truncar (coincide con
  su FFT de 8192 puntos diezmada).
- F (ISI en frecuencia) está más cerca de la referencia que T (FIR de 12 coeficientes) en los
  9 perfiles, y F + CD cumple NRMSE ≤ 1e-2 a 200 ps/nm.
- Bypass: los cuatro modos salen con la misma latencia V/2; "ninguno" es el retardo exacto.
- Conmutación: las referencias conmutan; la fusión y las dos cascadas con el FIR difieren
  menos que 1e-2 (el overlap-save no es LTI: es periódicamente variante).
- Sección 7: h complejo (eco) rechazado por el modo hardware y exacto en frecuencia; un eco largo
  con 200 ps/nm no entra en V; Butterworth m = 8 necesita más de 12 coeficientes.
- D3.1b (sección 6b): la EVM de cada modo del bloque fusionado queda a ≤ 0,1 puntos de la
  referencia ideal, y "CD + ISI" con la CD compensada coincide con "ISI sola".
- D3.1c (G-11.1): la respuesta ideal interpolada pasa por las muestras del perfil; los 33
  coeficientes útiles de h̄ son el perfil plegado módulo L; el error de F es casi todo la parte
  periódicamente variante del overlap-save, no su parte LTI.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import utils_10 as u  # noqa: E402
import utils_11 as w  # noqa: E402

CASES = [(k, B) for k in w.PROFILES for B in w.B_RELS]


@pytest.fixture(scope="module")
def X():
    return u.pols()[:, :32768]


def test_cd_hbar_is_the_block():
    for cdv in (0, 200):
        c = u.cd_nominal(cdv)
        assert np.array_equal(u.golden_block(c).Hbar, w.hbar_cd(128, 32, c))


def test_H_isi_is_the_prototype_dtft():
    p = w.make_isi("bessel", 0.3)
    f = np.fft.fftfreq(128, 1 / w.FS)
    H8192 = np.fft.fft(p.h_ref)[:: 8192 // 128] * np.exp(2j * np.pi * f * p.sh / w.FS)
    assert np.max(np.abs(w.H_isi(p, f) - H8192)) < 1e-12


@pytest.mark.parametrize("kind,B", CASES)
def test_F_closer_than_T(X, kind, B):
    p = w.make_isi(kind, B)
    r = w.isi_ref(X, p)
    eT, eF = w.err(w.isi_T(X, p), r), w.err(w.isi_F(X, p), r)
    assert eF < eT <= w.TOL


@pytest.mark.parametrize("kind", w.PROFILES)
def test_fused_meets_nrmse_at_200(X, kind):
    p, c = w.make_isi(kind, 0.3), u.cd_nominal(200)
    assert w.err(w.fused(X, p, c), w.ref_cd_isi(X, p, c)) <= w.TOL


def test_bypass_modes_same_latency(X):
    x = X[0]
    p, c = w.make_isi("butter", 0.4), u.cd_nominal(100)
    h = w.V0 // 2
    none = w.os_raw(x, w.hbar_fused(128, 32, None, None), 32)
    assert np.max(np.abs(none[h : h + x.size - h] - x[: x.size - h])) < 1e-13  # retardo exacto V/2
    assert np.max(np.abs(w.os_raw(x, w.hbar_fused(128, 32, c, None), 32)[h:][: x.size - h]
                         - u.golden_block(c).process(x)[: x.size - h])) < 1e-12
    both = w.os_raw(x, w.hbar_fused(128, 32, c, p), 32)[h:][: x.size - h]
    assert np.max(np.abs(both - w.fused(x, p, c)[: x.size - h])) < 1e-12


def test_commutation(X):
    """Las referencias (LTI) conmutan; las implementaciones difieren del orden de su error.

    El overlap-save es periódicamente variante y trunca la respuesta: CD → ISI, ISI → CD y la
    fusión no son idénticos. Medido (Bessel B = 0,3; 200 ps/nm): diferencias de 2e-3 a 4e-3.
    """
    x = X[0]
    p, c = w.make_isi("bessel", 0.3), u.cd_nominal(200)
    r1, r2 = w.ref_cd_isi(x, p, c), w.isi_ref(u.ref(x, c), p)
    assert w.err(r1, r2) < 1e-4  # medido 8e-6: las colas del perfil sin truncar (8192) que se cortan en los bordes
    blk = u.golden_block(c)
    outs = [w.fused(x, p, c), w.isi_T(blk.process(x), p), blk.process(w.isi_T(x, p))]
    for i in range(3):
        for j in range(i + 1, 3):
            assert w.err(outs[i], outs[j]) <= w.TOL


def test_complex_profiles_rejected_by_hw_applied_in_frequency(X):
    """Eco con h complejo: el modo hardware lo rechaza; en frecuencia es exacto (entra en V)."""
    from emulador.blocks import ISI

    echoes = ((3, 0.35j), (7, -0.2 + 0.15j))
    with pytest.raises(ValueError, match="h real"):
        ISI(profile="echo", echoes=echoes)
    p = w.make_echo(echoes)
    assert w.err(w.isi_F(X, p), w.isi_ref(X, p)) < 1e-12
    assert w.err(w.isi_T(X, p), w.isi_ref(X, p)) < 1e-12


def test_long_echo_with_cd_exceeds_V(X):
    """El límite de la fusión es el largo: eco de 20 muestras cumple con 200 ps/nm, de 28 no."""
    c = u.cd_nominal(200)
    errs = {d: w.err(w.fused(X, p, c), w.ref_cd_isi(X, p, c)) for d in (20, 28) for p in [w.make_echo([(d, 0.5j)])]}
    assert errs[20] <= w.TOL < errs[28]


def test_high_order_needs_more_than_12_taps(X):
    """Butterworth m = 8, B = 0,3·Rs: el FIR de 12 no cumple 1e-2; en frecuencia sí."""
    p = w.make_isi("butter", 0.3, m=8, mode="explore")
    r = w.isi_ref(X, p)
    assert w.err(w.isi_T(X, p), r) > w.TOL > w.err(w.isi_F(X, p), r)


def test_mode_effect_table_6b():
    """D3.1b: por modo del bloque fusionado, la EVM queda a ≤ 0,1 puntos de la referencia ideal
    (sin compensar y tras compensar la CD), y "CD + ISI" compensada coincide con "ISI sola"."""
    sig = u.evm_signals()[0]
    rows, _ = w.mode_effect(sig, u.cd_nominal(200), w.make_isi("bessel", 0.4))
    assert [r["modo"] for r in rows] == list(w.MODES_6B)
    for r in rows:
        assert abs(r["Δ sin compensar (puntos)"]) <= w.EVM_PTS
        assert abs(r["Δ tras compensar (puntos)"]) <= w.EVM_PTS
    m = {r["modo"]: r for r in rows}
    assert abs(m["CD + ISI"]["EVM tras compensar la CD %"] - m["ISI sola"]["EVM sin compensar %"]) <= w.EVM_PTS
    assert abs(m["CD sola"]["EVM tras compensar la CD %"] - m["ninguna"]["EVM sin compensar %"]) <= w.EVM_PTS
    assert m["CD sola"]["EVM sin compensar %"] > 10 * m["CD sola"]["EVM tras compensar la CD %"]


def test_h_ideal_interpolates_the_samples():
    """D3.1c: la curva continua del ideal coincide con h_ref en los lags enteros."""
    for kind in w.PROFILES:
        p = w.make_isi(kind, 0.4)
        lags = np.arange(-20, 21)
        assert np.max(np.abs(w.h_ideal(p, lags) - p.h_ref[p.sh + lags])) < 1e-12


def test_hbar_taps_are_the_folded_profile():
    """D3.1c: h̄ = IFFT(H̄) en |lag| ≤ V/2 es el perfil plegado módulo L (sin CD)."""
    p = w.make_isi("butter", 0.4)
    lags, h = w.hbar_taps(p)
    assert np.array_equal(lags, np.arange(-16, 17))
    m = np.arange(-70, 70)  # cubre los 8192 coeficientes
    fold = np.array([np.sum(p.h_ref[(p.sh + l + 128 * m) % p.h_ref.size]
                            * ((p.sh + l + 128 * m >= 0) & (p.sh + l + 128 * m < p.h_ref.size))) for l in lags])
    assert np.max(np.abs(h - fold)) < 1e-12
    assert np.isrealobj(h)


@pytest.mark.parametrize("kind,B", [("gaussian", 0.4), ("bessel", 0.5), ("butter", 0.4)])
def test_F_error_is_mostly_periodic(X, kind, B):
    """D3.1c: la parte LTI de F (h_eff) queda ≥ 5 veces más cerca de la referencia que F entero:
    el error de F es la variación periódica del overlap-save (período L − V)."""
    p = w.make_isi(kind, B)
    r, yF, yI = w.isi_ref(X, p), w.isi_F(X, p), w.isi_F_lti(X, p)
    assert 5 * w.err(yI, r) < w.err(yF, r)
    assert abs(w.err(yF, yI) - w.err(yF, r)) < 0.2 * w.err(yF, r)


def test_energy_outside_window():
    """D3.1c: fracción de la energía del perfil fuera de |lag| ≤ V/2."""
    g, b = w.make_isi("gaussian", 0.4), w.make_isi("bessel", 0.5)
    assert 0 < w.energy_outside(g) < 1e-5 < w.energy_outside(b) < 1e-2
