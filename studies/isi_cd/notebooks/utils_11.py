"""Utilidades del notebook 11_isi_frecuencia_fusion_cd (tarea D3.1).

ISI aplicada en frecuencia, dentro del overlap-save (H̄ = H_CD · H_ISI), contra el FIR
en el tiempo de la propuesta (bloque ``ISI`` en modo hardware). Solo punto flotante.

NO es parte del núcleo ni lo modifica. Usa del golden: ``ChromaticDispersion`` (128, 32),
``ISI`` (modo hardware y exploración), ``cd_hbar``, ``cd_overlap_save``, ``cd_reference``
y ``prototype`` (perfil sin truncar del criterio (e)); de ``utils_10``: la señal común,
las configuraciones (L, V) de E20, las esquinas de E12, el pulso RRC y el ancho RMS.

Convención de alineación (la misma para todas las configuraciones):
  - el perfil sin truncar h_ref (8192 coeficientes, ``prototype``) se adelanta ``sh``
    muestras, de modo que su energía quede centrada en el lag 0; ``sh = o + c``, con o la
    ventana de 64 coeficientes de más energía (criterio (e)) y c el corrimiento dentro de
    ella que deja más energía en |lag| ≤ V/2 = 16;
  - referencia de la ISI: (h_ref * x)[n + sh] (``isi_ref``, por FFT de toda la señal);
  - T: el FIR del bloque, ``process_hw`` (causal), corrido c − start muestras (``isi_T``);
  - F: overlap-save con H̄[k] = H_ISI(f_k)·e^(−j2πk(V/2)/L), H_ISI = DTFT de h_ref adelantado
    ``sh`` (``H_isi``), alineado quitando V/2 (``os_apply``).
"""
from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve

import utils_10 as u
from emulador.blocks import ISI
from emulador.cd import cd_hbar, cd_overlap_save
from emulador.isi.profiles import E_WINDOW, _first_max, prototype
from emulador.metrics import nrmse

FS, RS, BAND = u.FS, u.RS, u.BAND
OUT = Path(__file__).resolve().parents[1] / "resultados" / "11_isi_frecuencia_fusion_cd"
L0, V0 = 128, 32  # configuración decidida (decisión 38)
PROFILES = ("gaussian", "bessel", "butter")
NAMES = {"gaussian": "gaussiano", "bessel": "Bessel", "butter": "Butterworth"}
B_RELS = (0.3, 0.4, 0.5)
CD_LIST = (0, 50, 100, 200)  # ps/nm
TOL = 1e-2  # decisión 27
EVM_PTS = 0.1  # decisión 43
EDGE = 1024  # muestras que se descartan por borde en el NRMSE
FIR_ERR_08 = 7.13e-3  # peor NRMSE del FIR con K = 12 (Bessel, B = 0,5; test_isi_d30b_notebooks)


# --------------------------------------------------------------------------
# Perfil de ISI: referencia, FIR (T) y respuesta en frecuencia (F)
# --------------------------------------------------------------------------
@dataclass
class Isi:
    """Un perfil de ISI con su referencia sin truncar y su alineación.

    - kind, B_rel, m: perfil, ancho de banda relativo a Rs y orden.
    - h_ref: perfil sin truncar (8192, energía unitaria); sh: adelanto que lo centra.
    - t0: índice de h_ref donde cae el primer coeficiente del FIR del bloque (o + start con
      el criterio (e)); blk: bloque ``ISI`` (None si no hay FIR).
    """

    kind: str
    B_rel: float
    m: int
    h_ref: np.ndarray
    sh: int
    t0: int
    blk: ISI | None
    name: str

    @property
    def c(self) -> int:
        """Centro del FIR respecto de su primer coeficiente (sh − t0)."""
        return self.sh - self.t0


def center_of(h_ref: np.ndarray, V: int = V0) -> int:
    """Adelanto sh que deja la mayor energía de h_ref en |lag| ≤ V/2, buscado en la ventana de 64 de más energía
    (criterio (e)); si varias posiciones empatan (una respuesta más corta que V), la del medio."""
    e = np.r_[0.0, np.cumsum(np.abs(h_ref) ** 2)]
    o = _first_max((e[E_WINDOW:] - e[:-E_WINDOW]) / e[-1])
    half = V // 2
    lo = max(o, half)
    win = np.array([e[min(s + half + 1, h_ref.size)] - e[s - half] for s in range(lo, o + E_WINDOW)]) / e[-1]
    best = np.flatnonzero(win >= win.max() - 1e-12)  # empate (respuesta más corta que V): el medio
    return lo + int(best[best.size // 2])


def make_isi(kind: str, B_rel: float, m: int = 4, mode: str = "hardware", K: int | None = None, V: int = V0) -> Isi:
    """Perfil (e) del golden: prototipo sin truncar, alineación y bloque ``ISI``."""
    h_ref = prototype(kind, B_rel * RS, FS, m)
    e = np.r_[0.0, np.cumsum(np.abs(h_ref) ** 2)]
    o = _first_max((e[E_WINDOW:] - e[:-E_WINDOW]) / e[-1])
    kw = {} if K is None else {"K": K}
    blk = ISI(profile=kind, B_rel=B_rel, order=m, mode=mode, **kw)
    name = f"{NAMES[kind]}{'' if kind == 'gaussian' else f' m = {m}'}, B = {B_rel:g}·Rs"
    return Isi(kind, B_rel, m, h_ref, center_of(h_ref, V), o + blk.start, blk, name)


N_REF = 8192  # largo del perfil sin truncar (``E_L_REF``)


def make_echo(echoes, K: int = 32) -> Isi:
    """Perfil de ecos con amplitudes complejas: la referencia es la misma h (finita, exacta).

    El FIR es el del bloque en exploración (h complejo); en modo hardware ``ISI`` lo rechaza.
    """
    blk = ISI(profile="echo", echoes=tuple(echoes), K=K, mode="explore")
    h_ref = np.zeros(N_REF, complex)
    t0 = N_REF // 2
    h_ref[t0 : t0 + blk.h.size] = blk.h
    return Isi("echo", float("nan"), 0, h_ref, center_of(h_ref), t0, blk, "eco complejo")


def make_measured(H, name: str, K: int = 32) -> Isi:
    """Perfil "medido" H(f) (función en Hz): referencia = IFFT de H en 8192 puntos, centrada; FIR de K del bloque."""
    f = np.fft.fftfreq(N_REF, 1 / FS)
    h_ref = np.fft.fftshift(np.fft.ifft(np.asarray(H(f), complex)))
    h_ref = h_ref / np.sqrt(np.sum(np.abs(h_ref) ** 2))
    blk = ISI(profile="measured", H_measured=H, K=K, mode="explore")
    return Isi("measured", float("nan"), 0, h_ref, center_of(h_ref), N_REF // 2 - K // 2, blk, name)


def isi_ref(x: np.ndarray, p: Isi) -> np.ndarray:
    """Referencia: perfil sin truncar por FFT de toda la señal, alineado (adelanto ``sh``)."""
    x = np.asarray(x, complex)
    n = x.shape[-1]
    y = fftconvolve(x, p.h_ref[(None,) * (x.ndim - 1)], axes=-1)
    return y[..., p.sh : p.sh + n]


def isi_T(x: np.ndarray, p: Isi) -> np.ndarray:
    """T: el FIR del bloque (``process_hw``, causal como el hardware), alineado con ``isi_ref``."""
    x = np.asarray(x, complex)
    n = x.shape[-1]
    off = p.sh - p.t0  # y_T[n] = z[n + off], z = FIR causal
    a, b = max(0, -off), max(0, off)
    xp = np.pad(x, [(0, 0)] * (x.ndim - 1) + [(a, b)])
    return p.blk.process_hw(xp)[..., off + a : off + a + n]


def H_isi(p: Isi, f: np.ndarray) -> np.ndarray:
    """H_ISI(f): DTFT del perfil sin truncar adelantado ``sh`` (respuesta exacta del perfil)."""
    n = np.arange(p.h_ref.size) - p.sh
    return np.exp(-2j * np.pi * np.outer(f, n) / FS) @ p.h_ref


def H_isi_T(p: Isi, f: np.ndarray) -> np.ndarray:
    """Respuesta en frecuencia del FIR T con la misma alineación."""
    blk, t0 = p.blk, p.t0
    lags = np.arange(blk.h.size) + t0 - p.sh
    return np.exp(-2j * np.pi * np.outer(f, lags) / FS) @ blk.h


# --------------------------------------------------------------------------
# Overlap-save: H̄ de la CD, de la ISI y fusionado
# --------------------------------------------------------------------------
def delay_hbar(L: int, V: int) -> np.ndarray:
    """H̄ del retardo puro V/2 (sin CD ni ISI): e^(−j2πk(V/2)/L)."""
    k = np.fft.fftfreq(L) * L
    return np.exp(-2j * np.pi * k * (V / 2) / L)


def hbar_cd(L: int, V: int, cd) -> np.ndarray:
    """H̄ de la CD (``cd_hbar`` del golden); con (128, 32) es el ``Hbar`` de ``ChromaticDispersion``."""
    if cd is None:
        return delay_hbar(L, V)
    D, lam, z, S = cd.si()
    return cd_hbar(L - V, FS, D, lam, z, S, V=V)


def hbar_isi(L: int, p: Isi | None) -> np.ndarray:
    """H_ISI en la grilla de L puntos (orden de ``np.fft``); 1 si no hay ISI."""
    if p is None:
        return np.ones(L, complex)
    return H_isi(p, np.fft.fftfreq(L, 1 / FS))


def hbar_fused(L: int, V: int, cd, p: Isi | None) -> np.ndarray:
    """H̄ = H_CD · H_ISI · e^(−j2πk(V/2)/L): la fusión (cd = None o p = None, el bypass de cada uno)."""
    return hbar_cd(L, V, cd) * hbar_isi(L, p)


def os_raw(x: np.ndarray, Hb: np.ndarray, V: int) -> np.ndarray:
    """Overlap-save del golden (``cd_overlap_save``) sin alinear: la salida sale V/2 muestras tarde."""
    return cd_overlap_save(x, Hb, V)


def os_apply(x: np.ndarray, Hb: np.ndarray, V: int) -> np.ndarray:
    """Overlap-save alineado: agrega V/2 ceros (como ``ChromaticDispersion.process``) y quita el retardo V/2."""
    x = np.asarray(x, complex)
    n = x.shape[-1]
    xp = np.pad(x, [(0, 0)] * (x.ndim - 1) + [(0, V // 2)])
    return cd_overlap_save(xp, Hb, V)[..., V // 2 : V // 2 + n]


def isi_F(x: np.ndarray, p: Isi, L: int = L0, V: int = V0) -> np.ndarray:
    """F: ISI en frecuencia, overlap-save con H̄ = H_ISI (CD = 0)."""
    return os_apply(x, hbar_fused(L, V, None, p), V)


def fused(x: np.ndarray, p: Isi | None, cd, L: int = L0, V: int = V0) -> np.ndarray:
    """F+CD: overlap-save con H̄ = H_CD · H_ISI."""
    return os_apply(x, hbar_fused(L, V, cd, p), V)


# --------------------------------------------------------------------------
# G-11.1 (D3.1c): respuesta al impulso de cada uno y partes del error de F
# --------------------------------------------------------------------------
def h_ideal(p: Isi, lags: np.ndarray) -> np.ndarray:
    """Perfil sin truncar en lags fraccionarios (muestras, lag 0 = adelanto ``sh``): interpolación
    limitada en banda de h_ref (IDFT de sus 8192 frecuencias); en lags enteros es h_ref[sh + lag]."""
    N = p.h_ref.size
    k = np.fft.fftfreq(N) * N
    Hd = np.fft.fft(p.h_ref)
    t = np.asarray(lags, float) + p.sh
    return (np.exp(2j * np.pi * np.outer(t, k) / N) @ Hd).real / N


def hbar_taps(p: Isi, L: int = L0, V: int = V0) -> tuple[np.ndarray, np.ndarray]:
    """Los V + 1 coeficientes útiles de h̄ = IFFT(H̄) de F (sin CD), con sus lags (−V/2 … V/2).

    h̄[n] es el perfil plegado módulo L, con el lag 0 en n = V/2 por el corrimiento de H̄.
    """
    hb = np.fft.ifft(hbar_fused(L, V, None, p)).real
    return np.arange(V + 1) - V // 2, hb[: V + 1]


def isi_F_lti(x: np.ndarray, p: Isi, L: int = L0, V: int = V0) -> np.ndarray:
    """Solo la parte invariante (LTI) de F: la respuesta promedio ``h_eff_hbar``, aplicada con la
    FFT de toda la señal. F − esto es la variación periódica del overlap-save (período L − V)."""
    x = np.asarray(x, complex)
    f = np.fft.fftfreq(x.shape[-1], 1 / FS)
    He = h_eff_hbar(hbar_fused(L, V, None, p), V, f)[0]
    return np.fft.ifft(np.fft.fft(x, axis=-1) * He, axis=-1)


def energy_outside(p: Isi, V: int = V0) -> float:
    """Fracción de la energía del perfil sin truncar fuera de |lag| ≤ V/2 (lo que F no aplica bien)."""
    n = np.arange(p.h_ref.size) - p.sh
    e = np.abs(p.h_ref) ** 2
    return float(e[np.abs(n) > V // 2].sum() / e.sum())


def ref_cd_isi(x: np.ndarray, p: Isi | None, cd) -> np.ndarray:
    """Referencia de la cascada: perfil sin truncar y CD ideal, los dos por FFT de toda la señal."""
    y = x if p is None else isi_ref(x, p)
    return y if cd is None else u.ref(y, cd)


def err(y: np.ndarray, r: np.ndarray) -> float:
    """NRMSE sin ``EDGE`` muestras por borde; la peor de las polarizaciones si hay más de una."""
    y, r = np.atleast_2d(y), np.atleast_2d(r)
    sl = slice(EDGE, -EDGE)
    return max(float(nrmse(a[sl], b[sl])) for a, b in zip(y, r))


def peak(y: np.ndarray) -> float:
    """Pico por componente (I y Q por separado)."""
    return float(max(np.abs(np.real(y)).max(), np.abs(np.imag(y)).max()))


def margin_db(pk: float, top: float = 0.95) -> float:
    return float(20 * np.log10(top / pk))


# --------------------------------------------------------------------------
# Respuesta efectiva del overlap-save con un H̄ cualquiera (como utils_10.h_eff)
# --------------------------------------------------------------------------
def h_eff_hbar(Hb: np.ndarray, V: int, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Parte invariante del overlap-save alineado con H̄ dado, y dH/dω (``utils_10.h_eff`` generalizado)."""
    L = Hb.size
    hb = np.fft.ifft(Hb)
    M = L - V
    k = np.arange(V - L + 1, L)
    w = (np.minimum(L - 1, k + L - 1) - np.maximum(V, k) + 1) / M
    lag = (k - V // 2) / FS
    E = np.exp(-2j * np.pi * np.outer(f, lag))
    a = w * hb[k % L]
    return E @ a, E @ (a * (-1j * lag))


def H_ref_deriv(p: Isi | None, cd, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """H y dH/dω de la referencia (perfil sin truncar × CD ideal)."""
    H, dH = np.ones(f.size, complex), np.zeros(f.size, complex)
    if p is not None:
        n = (np.arange(p.h_ref.size) - p.sh) / FS
        E = np.exp(-2j * np.pi * np.outer(f, n))
        H, dH = E @ p.h_ref, E @ (p.h_ref * (-1j * n))
    if cd is not None:
        Hc = u.H_cd(f, cd)
        tc = u.tau_th(f, cd)
        # d(Hc)/dω = −j·τ·Hc
        dH = dH * Hc + H * (-1j * tc * Hc)
        H = H * Hc
    return H, dH


def slope_ps_GHz(H: np.ndarray, dH: np.ndarray, f: np.ndarray) -> float:
    return float(np.polyfit(f, u.tau_of(H, dH), 1)[0] * 1e12 * 1e9)


def slope_err_pct(p: Isi | None, cd, L: int = L0, V: int = V0, nf: int = 2001) -> tuple[float, float, float]:
    """(pendiente de τ de la fusión, de la referencia, error %) en |f| ≤ (1 + β)·Rs/2."""
    f = np.linspace(-BAND, BAND, nf)
    se = slope_ps_GHz(*h_eff_hbar(hbar_fused(L, V, cd, p), V, f), f)
    sr = slope_ps_GHz(*H_ref_deriv(p, cd, f), f)
    return se, sr, 100 * (se / sr - 1)


def pulse_width_err(p: Isi | None, cd, L: int = L0, V: int = V0) -> dict:
    """Ancho RMS de un pulso aislado a la salida de la fusión contra la referencia, en las L − V posiciones."""
    N = u.N_PULSE
    M = L - V
    Hr = np.fft.fft(np.roll(np.pad(p.h_ref, (0, N - p.h_ref.size)), -p.sh)) if p is not None else np.ones(N)
    Hb = hbar_fused(L, V, cd, p)
    errs, s_ref = [], None
    for n0 in N // 2 + np.arange(M):
        x = u.rrc_pulse(int(n0))
        r = np.fft.ifft(np.fft.fft(x) * Hr)
        if cd is not None:
            r = u.ref(r, cd)
        s_ref = u.width(r)
        errs.append(100 * (u.width(os_apply(x, Hb, V)) / s_ref - 1))
    errs = np.array(errs)
    return {"sigma_ref_ps": s_ref * 1e12, "err_medio_pct": float(errs.mean()),
            "err_peor_pct": float(errs[np.argmax(np.abs(errs))])}


# --------------------------------------------------------------------------
# Efecto en el receptor: EVM, constelación y ojo
# --------------------------------------------------------------------------
SPS_EYE = 4  # el ojo se dibuja a 4 sps: 1,2 · 10/3


def evm(sig, y: np.ndarray, cd=None) -> float:
    """EVM (%) con ``recover`` del golden; con ``cd``, después de compensar con la CD inversa ideal."""
    from emulador.rx import recover

    z = y if cd is None else u.ref(y, cd, inverse=True)
    return 100 * recover(z, sig).evm


def rx_symbols(sig, y: np.ndarray, cd=None) -> np.ndarray:
    """Símbolos recibidos (ganancia compleja óptima), para la constelación."""
    from emulador.rx import recover

    z = y if cd is None else u.ref(y, cd, inverse=True)
    return recover(z, sig).symbols


def eye_4sps(y: np.ndarray, span: int = 64) -> tuple[np.ndarray, int]:
    """Señal a 4 sps (``resample_poly`` ×10/3) después del filtro adaptado, y la fase de muestreo (0 … 3).

    La fase es la de mayor potencia media en los instantes de símbolo (el ojo más abierto).
    """
    from scipy.signal import resample_poly

    from emulador.common import rrc_taps

    z = resample_poly(np.asarray(y), 10, 3)
    z = np.convolve(z, rrc_taps(u.ROLLOFF, span, SPS_EYE), mode="same")
    z = z / np.sqrt(np.mean(np.abs(z) ** 2))
    inner = z[span * SPS_EYE : -span * SPS_EYE]
    ph = int(np.argmax([np.mean(np.abs(inner[k::SPS_EYE]) ** 2) for k in range(SPS_EYE)]))
    return z, (ph + span * SPS_EYE) % SPS_EYE


MODES_6B = ("ninguna", "CD sola", "ISI sola", "CD + ISI")


def modes_6b(cd, p: Isi) -> dict:
    """Los cuatro modos del bloque fusionado: nombre → (cd o None, perfil o None)."""
    return {"ninguna": (None, None), "CD sola": (cd, None), "ISI sola": (None, p), "CD + ISI": (cd, p)}


def mode_effect(sig, cd, p: Isi, rms: float = 0.20) -> tuple[list[dict], dict]:
    """Sección 6b: efecto de cada modo del bloque fusionado sobre la polarización X de ``sig``.

    La entrada se escala a RMS ``rms`` por componente. Por modo: salida del overlap-save (128, 32)
    con ``hbar_fused`` (alineada) y referencia ideal (``ref_cd_isi``: ``isi_ref`` y ``cd_reference``);
    EVM sin compensar y después de la CD inversa ideal (en los modos sin CD, la misma). Devuelve
    las filas de la tabla y {modo: (x, y, referencia, cd)} para las figuras.
    """
    x = u.to_rms(np.asarray(sig.samples, complex), rms)
    rows, outs = [], {}
    for name, (c, q) in modes_6b(cd, p).items():
        y, r = fused(x, q, c), ref_cd_isi(x, q, c)
        e0, r0 = evm(sig, y), evm(sig, r)
        e1, r1 = (evm(sig, y, c), evm(sig, r, c)) if c is not None else (e0, r0)
        rows.append({"modo": name, "EVM sin compensar %": e0, "EVM tras compensar la CD %": e1,
                     "EVM ref. sin compensar %": r0, "EVM ref. tras compensar %": r1,
                     "Δ sin compensar (puntos)": e0 - r0, "Δ tras compensar (puntos)": e1 - r1})
        outs[name] = (x, y, r, c)
    return rows, outs


# --------------------------------------------------------------------------
# Sección 9 (D3.1g): recursos contra la CD de tres opciones (estimación, sin síntesis)
# --------------------------------------------------------------------------
P_IF = 12  # muestras complejas por ciclo y por polarización (decisión 38)
N_POL = 2
CD_DESIGN = 200  # ps/nm: CD máxima del rango (decisión 35); el hardware se dimensiona para ella
DEVICE = u.ub.DEVICE  # XCZU48DR: 4272 DSP, 425 280 LUT, 850 560 FF
CRIT_DSP = u.ub.CRIT["DSP"]  # 80 %: criterio práctico de diseño de E9, no del fabricante
OPTIONS_9 = ("1 · fusión (CD + ISI en frecuencia)", "2 · CD en frecuencia + ISI en el tiempo", "3 · CD e ISI en el tiempo")


def fir_cd_dsp(K: int, P: int = P_IF, n_pol: int = N_POL) -> int:
    """DSP de la CD como FIR complejo simétrico (S = 0) en el tiempo: fórmula (B) de E4.

    DSP = n_pol · P · ⌈K/2⌉ · 3 (⌈K/2⌉ multiplicadores complejos por muestra, por la
    simetría de los coeficientes; 3 DSP por multiplicador complejo, como ``cmul3``).
    """
    return n_pol * P * (-(-int(K) // 2)) * 3


def k_fir_e3(path: Path) -> dict[float, dict[float, int]]:
    """K mínimo del FIR (B) para cada CD y tolerancia, leído de T-E3b del notebook 09 (S = 0).

    Devuelve {CD ps/nm: {1e-2: K, 1e-3: K}}. E3 usa el escenario vigente (60 GBd, 1,2 sps,
    72 GS/s); los K no se recalculan.
    """
    out = {}
    for r in read_csv(path):
        if float(r["S"]) != 0.0:
            continue
        out[float(r["CD ps/nm"])] = {1e-2: int(r["K (B) 0.01"]), 1e-3: int(r["K (B) 0.001"])}
    return out


def resources_e21(path_totals: Path, path_t118: Path) -> dict[str, dict[str, int]]:
    """DSP, LUT y FF de la CD (128, 32) con 2 polarizaciones, de la ISI y de las opciones 1 y 2.

    De E21 (``T-E21d_totales.csv``: "CD (2 pol.)", "ISI", "CD + ISI separadas") y de T-11.8
    ("F+CD fusionadas", que es la CD sola: la fusión usa el hardware de la CD). Sin recalcular.
    """
    tot = {r["bloque"]: r for r in read_csv(path_totals)}
    t8 = {r["opción"]: r for r in read_csv(path_t118)}
    get = lambda r: {k: int(round(float(r[k]))) for k in ("DSP", "LUT", "FF")}
    res = {"CD": get(tot["CD (2 pol.)"]), "ISI": get(tot["ISI"]),
           "sep": get(tot["CD + ISI separadas"]), "fus": get(t8["F+CD fusionadas"])}
    assert res["fus"] == res["CD"], "la fusión tiene que ser el hardware de la CD sola"
    assert all(res["sep"][k] == res["CD"][k] + res["ISI"][k] for k in res["sep"])
    return res


def dsp_options(cd: float, kfir: dict, res: dict) -> dict:
    """DSP de las tres opciones a una CD de la grilla de E3 (la 3, con las dos tolerancias)."""
    k = kfir[float(cd)]
    return {"1": res["fus"]["DSP"], "2": res["sep"]["DSP"],
            "3 1e-2": fir_cd_dsp(k[1e-2]) + res["ISI"]["DSP"],
            "3 1e-3": fir_cd_dsp(k[1e-3]) + res["ISI"]["DSP"]}


def first_cd_above(grid, kfir: dict, res: dict, key: str, ref: str):
    """Primera CD de la grilla en la que la opción ``key`` cuesta más DSP que ``ref`` (None si nunca)."""
    for cd in grid:
        d = dsp_options(cd, kfir, res)
        if d[key] > d[ref]:
            return cd
    return None


# --------------------------------------------------------------------------
# Sección 9b (D3.1h): G-E9a del notebook 09 con un grupo más, P = 12 (configuración vigente)
# --------------------------------------------------------------------------
P_GE9A = (12, 48, 96, 192)  # muestras de entrada por ciclo y por polarización (misma definición que la G-E9a)
P_FFT_OF = {12: 16, 48: 64, 96: 128, 192: 128}  # carriles de la FFT (P = 192: 2 instancias de P = 96)
KEYS3 = ("DSP", "LUT", "FF")


def ge9a_groups(path_e9i: Path, res: dict) -> dict[int, dict]:
    """Grupos de la G-11.9b: P = 48, 96 y 192 leídos de T-E9i (notebook 09, sin recalcular); P = 12 de E21 (``res``).

    Cada grupo: {"CD", "ISI", "separadas", "fusionadas"} con DSP, LUT y FF, e "instancias".
    """
    rows = read_csv(path_e9i)
    blk = {"CD (128, 32), radix-2²": "CD", "ISI FFA, K = 12": "ISI", "CD + ISI separadas": "separadas",
           "CD + ISI fusionadas": "fusionadas"}
    out = {12: {"CD": dict(res["CD"]), "ISI": dict(res["ISI"]), "separadas": dict(res["sep"]),
                "fusionadas": dict(res["fus"]), "instancias": 1}}
    for r in rows:
        P = int(r["P"])
        g = out.setdefault(P, {"instancias": 2 if "2 instancias" in r["nota"] else 1})
        g[blk[r["bloque"]]] = {k: int(r[k]) for k in KEYS3}
        if "instancias" in r["nota"]:
            g["instancias"] = int(r["nota"].split()[0])
    assert sorted(out) == list(P_GE9A), sorted(out)
    return out


def vigente_model(P: int, cal: dict, d213: bool = True) -> dict:
    """CD (128, 32) radix-2² y la ISI FFA de menor ocupación con el modelo de E16 / E21 (conteo D2.9, calibración D2.10).

    d213: rotadores variables con la pieza medida en D2.13 (ROM de C palabras); sin ella, el conteo
    (2·W_c LUT). Como la G-E9a: para P > 96, la CD son P/96 instancias de P = 96 y la ISI una sola FFA
    con P. Solo para verificar.
    """
    import utils_09c as uc
    import utils_09d as ud

    n = P // 96 if P > 96 else 1
    cnt = ud.cd_count_mixed(P // n, 17, 12, ud.plan_for(L0), V0)
    t = ud.totals(cnt, cal["K"], cal["ROTDSP"], cal["ROTVAR"] if d213 else None)
    cd = {k: n * t[k] for k in KEYS3}
    isi = uc.best_isi_for(cd, uc.isi_options(P, cal["K"]))  # la ISI, una sola FFA con P (como la G-E9a)
    n_var = sum(r["DSP"] // 3 for r in cnt.rows if r["componente"] in ud.ROM_ROWS)
    return {"CD": cd, "ISI": {k: isi[k] for k in KEYS3}, "orden ISI": isi["orden"],
            "rotadores variables": n * n_var, "carriles": cnt.Pf, "instancias": n}


# --------------------------------------------------------------------------
# Sección 10 (D3.1k): radix de la FFT del bloque fusionado (flotante; recursos leídos de E17 y D2.13)
# --------------------------------------------------------------------------
RADIX_10 = ("radix-2² (vigente)", "radix-4 (4·4·4·2)", "radix-2")  # nombres de T-E17
BFLY_OF = {"radix-2² (vigente)": "bfly_W18", "radix-4 (4·4·4·2)": "bfly_r4_W17", "radix-2": "bfly_W18"}  # pieza medida
F_SYN, F_CLK = 375.0, 184.32  # MHz: reloj de las síntesis y reloj vigente (decisión 38)


def fft_calls(x: np.ndarray, Hb: np.ndarray, V: int = V0) -> tuple[np.ndarray, list]:
    """Salida de ``cd_overlap_save`` y lista de las FFT que llama: [(función, forma de la entrada)]."""
    from unittest import mock

    calls = []

    def spy(name, f):
        def g(a, *args, **kw):
            calls.append((name, np.shape(a)))
            return f(a, *args, **kw)
        return g

    with mock.patch.object(np.fft, "fft", spy("fft", np.fft.fft)), mock.patch.object(np.fft, "ifft", spy("ifft", np.fft.ifft)):
        y = cd_overlap_save(x, Hb, V)
    return y, calls


def shared_fft_outputs(x: np.ndarray, hbars: list, name: str = RADIX_10[0], V: int = V0) -> list[np.ndarray]:
    """Grafo DIF → ×H̄ → DIT con **una sola** FFT directa para todos los ``hbars``: solo cambia el producto por H̄.

    Mismos pasos que ``utils_09d.os_float_mixed``, con la DIF calculada una vez.
    """
    import utils_09d as ud

    plan = ud.DECOMPS_128[name]
    L, M = plan.L, plan.L - V
    x = np.asarray(x, complex)
    nb = -(-x.size // M)
    fr = np.pad(x, (V, nb * M - x.size))[np.arange(nb)[:, None] * M + np.arange(L)]
    s_f, s_i = ud.shifts(plan)
    ar = ud.FloatArith(L)
    Z = ud.transform(fr, plan, ar, s_f, inverse=False)
    return [ud.transform(Z * (np.asarray(H, complex)[ud.out_map(plan)] * ud.hbar_scale(plan)), plan, ar, s_i, inverse=True)[:, V:].reshape(-1)
            for H in hbars]


def radix_diff(x: np.ndarray, Hb: np.ndarray, name: str, V: int = V0) -> tuple[float, float]:
    """(máx. |Δ|, máx. |Δ|/RMS) entre el grafo de FFT ``name`` y ``cd_overlap_save`` (numpy.fft); la peor polarización."""
    import utils_09d as ud

    out = []
    for q in np.atleast_2d(x):
        ref = os_raw(q, Hb, V)
        d = float(np.max(np.abs(ud.os_float_mixed(q, Hb, V, ud.DECOMPS_128[name]) - ref)))
        out.append((d, d / float(np.sqrt(np.mean(np.abs(ref) ** 2)))))
    return max(a for a, _ in out), max(b for _, b in out)


def radix_table(dir09: Path) -> dict[str, dict]:
    """Datos de T-11.10 por radix, con 16 carriles, leídos del notebook 09 (sin recalcular).

    - T-E17 (E17, D2.12/D2.13): DSP, LUT, FF, rotadores en DSP y W8 por transformada, redondeos y SQNR.
    - T-E19: LUT y FF de la radix-4 si su mariposa lleva registro interno.
    - T-E19a: WNS de la mariposa a 375 MHz. A 184,32 MHz **no hay síntesis**: es una estimación, el WNS
      medido más la diferencia de período (el mismo retardo de la pieza).
    - Latencia: ``utils_09d.cd_count_mixed`` (la función de T-E16a, que solo publica la de la radix-2²).
    """
    import utils_09d as ud

    e17 = {r["descomposición"].replace(" ◀", ""): r for r in read_csv(dir09 / "T-E17_radix.csv")
           if r["carriles"] == "16" and r["L"] == "128"}
    e19 = {r["CD (2 polarizaciones)"]: r for r in read_csv(dir09 / "T-E19_efecto_d2_13.csv")}
    wns = {r["pieza"]: float(r["WNS ns"]) for r in read_csv(dir09 / "T-E19a_piezas_d2_13.csv")}
    dT = 1e3 / F_CLK - 1e3 / F_SYN
    out = {}
    for n in RADIX_10:
        r, q = e17[n], e19.get(f"E17 16 carriles: {n}", {})
        cnt = ud.cd_count_mixed(P_IF, 17, 12, ud.DECOMPS_128[n], V0)
        out[n] = {"DSP": int(r["DSP"]), "rotadores en DSP": int(r["rotadores en DSP"]), "LUT": int(r["LUT"]), "FF": int(r["FF"]),
                  "W8": r["W8 (const. / mux / var.)"],
                  "LUT reg": int(q["LUT con registro interno"]) if q.get("LUT con registro interno") else None,
                  "FF reg": int(q["FF con registro interno"]) if q.get("FF con registro interno") else None,
                  "WNS 375": wns[BFLY_OF[n]], "WNS 184 est.": wns[BFLY_OF[n]] + dT, "latencia": cnt.latency_cycles,
                  "carriles": cnt.Pf, "ciclos por bloque": cnt.C,
                  "redondeos": r["redondeos FFT / IFFT"], "SQNR": r["SQNR 0,20 / 0,25 [dB]"]}
    return out


# --------------------------------------------------------------------------
# Salidas
# --------------------------------------------------------------------------
def save_fig(fig, name: str) -> None:
    (OUT / "fig").mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "fig" / f"{name}.png", dpi=150, bbox_inches="tight")
    fig.savefig(OUT / "fig" / f"{name}.svg", bbox_inches="tight", metadata={"Date": None})


def save_csv(rows: list[dict], name: str) -> Path:
    (OUT / "csv").mkdir(parents=True, exist_ok=True)
    path = OUT / "csv" / f"{name}.csv"
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    return path


def save_meta(meta: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "meta.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False, default=float))


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


md_table = u.md_table
