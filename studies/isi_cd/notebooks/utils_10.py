"""Utilidades del notebook 10 (configuración decidida de la CD y la ISI): E20 (D3.2b) y E21 (D3.2c).

NO es parte del núcleo ni lo modifica. Reutiliza el overlap-save con L y V
cualesquiera del golden (``cd_hbar``, ``cd_overlap_save``; ``utils_09.os_apply`` es el mismo
desde D3.2h), los planes de FFT de ``utils_09d``
(radix-2², radix-2, radix-4) y el modelo bit a bit del núcleo (``emulador_fixed``).

E20 · ¿La CD emulada es la misma al cambiar (L, V) y el radix?
  - ``Cd``: una configuración física de la CD (D, S, λ, z), con su CD efectiva;
  - ``os_out``: overlap-save (L, V) alineado (sin el retardo V/2), en flotante;
  - ``ref``: CD ideal con la FFT de toda la señal (``cd_reference``), la referencia;
  - ``h_eff``: respuesta en frecuencia efectiva (exacta) del overlap-save: el
    promedio de las respuestas de las L − V posiciones de salida del bloque;
  - ``tau_th`` y ``tau_of``: retardo de grupo teórico y el de una respuesta;
  - ``pulse_widths``: ancho RMS de un pulso RRC aislado a la salida;
  - ``evm``: EVM en el receptor, sin compensar la CD (D3.2k: el análisis no usa compensador).
"""
from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np

import utils_08 as u8
import utils_09 as u9
import utils_09b as ub
import utils_09d as ud
from emulador.cd import cd_hbar, cd_R, cd_reference
from emulador.cd.physics import betas
from emulador.config import C, D_si, S_si
from emulador.metrics import nrmse, rms_width
from emulador.quantization import quantize
from emulador.rx import recover
from emulador.stimuli import comm_signal

ESC, FS, RS, LAM = u8.ESC, u8.FS, u8.RS, u8.LAM  # 60 GBd, 1,2 sps, 72 GS/s, 1550 nm
ROLLOFF = ESC.rolloff
D_PS = u9.D_PS  # 17 ps/nm/km
BAND = (1 + ROLLOFF) * RS / 2  # 33 GHz: banda de la señal
OUT = Path(__file__).resolve().parents[1] / "resultados" / "10_configuracion_decidida"

CONFIGS = ((64, 16), (128, 32), (128, 64), (256, 64), (256, 128), (384, 192), (512, 128))
DECIDED = (128, 32)
CD_GRID = (0, 25, 50, 100, 150, 200)  # ps/nm, rango decidido (decisión 35)
CD_MAX_SCAN = 800  # ps/nm: límite del barrido para buscar dónde se rompe cada (L, V)
CD_SCAN_STEP = 10
TOL = 1e-2  # decisión 27
RADIX = ("radix-2² (vigente)", "radix-2", "radix-4 (4·4·4·2)")
RMS_FIXED = (0.20, 0.25)
W_D_DEF, W_C_DEF = 17, 12  # decisión 36
EDGE = 256  # muestras que se descartan por borde (como E3)

# criterios de CD equivalente (decisión 43, D3.2g; criterio de EVM cambiado en D3.2k). Con umbral:
# NRMSE (decisión 27) y EVM sin compensar contra la de la CD ideal. Sin umbral, se informan en %:
# error de la pendiente de τ(f) y error del ensanchamiento promedio sobre las posiciones del pulso.
CRIT_NRMSE = 1e-2
CRIT_EVM_PTS = 0.1


# --------------------------------------------------------------------------
# Configuración física de la CD
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class Cd:
    """CD física: D [ps/(nm·km)], S [ps/(nm²·km)], λ [m], z [m]; ``name`` para tablas."""

    D_ps: float
    S_ps: float
    lam: float
    z: float
    name: str

    @property
    def cd_eff(self) -> float:
        """CD efectiva |D|·z·(λ/1550 nm)² en ps/nm (decisión 35)."""
        return abs(self.D_ps) * self.z / 1e3 * (self.lam / 1550e-9) ** 2

    @property
    def R(self) -> int:
        return cd_R(FS, D_si(self.D_ps), self.lam, self.z)

    def si(self) -> tuple[float, float, float, float]:
        return D_si(self.D_ps), self.lam, self.z, S_si(self.S_ps)


def cd_nominal(cd_ps_nm: float, S_ps: float = 0.0) -> Cd:
    """D = 17 ps/(nm·km) a 1550 nm, z = CD/D."""
    return Cd(D_PS, S_ps, LAM, cd_ps_nm / D_PS * 1e3, f"{cd_ps_nm:g} ps/nm" + (f", S = {S_ps:g}" if S_ps else ""))


def corners_e12() -> list[Cd]:
    """Las 6 esquinas de 10 km de E12 (``T-E12a``), con su D, S y λ."""
    path = u9.OUT / "csv" / "T-E12a_esquinas_10km_128_32.csv"
    out = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            D, S, z, lam = float(r["D ps/(nm·km)"]), float(r["S ps/(nm²·km)"]), float(r["z km"]), float(r["λ nm"])
            out.append(Cd(D, S, lam * 1e-9, z * 1e3, f"esquina D = {D:g}, S = {S:g}, λ = {lam:g} nm"))
    return out


def cases_0_200() -> list[Cd]:
    """Grilla 0 a 200 ps/nm (S = 0) más las esquinas de 10 km de E12."""
    return [cd_nominal(c) for c in CD_GRID] + corners_e12()


# --------------------------------------------------------------------------
# Overlap-save y referencia
# --------------------------------------------------------------------------
def hbar(L: int, V: int, cd: Cd) -> np.ndarray:
    """H̄[k] = H_CD(f_k)·exp(−j2πk(V/2)/L) en la grilla de L puntos: ``cd_hbar`` del golden (D3.2h)."""
    D, lam, z, S = cd.si()
    return cd_hbar(L - V, FS, D, lam, z, S, V=V)


def H_cd(f: np.ndarray, cd: Cd) -> np.ndarray:
    """H_CD(f) exacta en frecuencias arbitrarias (misma fórmula que ``cd_transfer``)."""
    D, lam, z, S = cd.si()
    b2, b3 = betas(D, lam, S)
    w = 2 * np.pi * np.asarray(f, float)
    return np.exp(-1j * (b2 / 2 * w**2 + b3 / 6 * w**3) * z)


def os_out(x: np.ndarray, L: int, V: int, cd: Cd) -> np.ndarray:
    """Overlap-save (L, V) en flotante, alineado con x (sin el retardo V/2)."""
    x = np.asarray(x, complex)
    n = x.shape[-1]
    xp = np.pad(x, [(0, 0)] * (x.ndim - 1) + [(0, V // 2)])
    return u9.os_apply(xp, hbar(L, V, cd), V)[..., V // 2 : V // 2 + n]


def ref(x: np.ndarray, cd: Cd, inverse: bool = False) -> np.ndarray:
    """CD ideal con la FFT de toda la señal; ``inverse`` = la CD inversa (D, S) → (−D, −S), o sea H*."""
    D, lam, z, S = cd.si()
    s = -1.0 if inverse else 1.0
    return cd_reference(x, FS, s * D, lam, z, s * S)


def pols() -> np.ndarray:
    """X e Y de la señal común del 08 (DP-16QAM, 72 GS/s, RMS ``utils_08.RMS_TARGET`` = 0,20 por canal real, decisión 42)."""
    ch = u8.common_signal()["channels"]
    return np.stack([ch[0] + 1j * ch[1], ch[2] + 1j * ch[3]])


def region(n: int) -> slice:
    """Segunda mitad sin EDGE muestras por borde (la medición de E3)."""
    return slice(n // 2 + EDGE, n - EDGE)


def err_worst(y: np.ndarray, r: np.ndarray) -> float:
    """NRMSE en ``region``, peor de las dos polarizaciones."""
    sl = region(y.shape[-1])
    return max(nrmse(y[p, sl], r[p, sl]) for p in range(y.shape[0]))


# --------------------------------------------------------------------------
# Respuesta en frecuencia efectiva y retardo de grupo
# --------------------------------------------------------------------------
def h_eff(L: int, V: int, cd: Cd, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Respuesta efectiva del overlap-save alineado y su derivada dH/dω.

    La salida en la posición i = V … L − 1 de la trama es un FIR con los
    coeficientes h̄[k mod L] en los lags k = i − L + 1 … i (h̄ = IFFT(H̄)). El
    bloque es periódicamente variante (período L − V); su parte invariante, la
    que ve una señal estacionaria, es el promedio de las L − V respuestas:
    H_eff(f) = Σ_k w_k·h̄[k mod L]·e^(−j2πfk/fs), con w_k la fracción de
    posiciones cuya ventana contiene el lag k. Se corre V/2 (alineación).
    """
    hb = np.fft.ifft(hbar(L, V, cd))
    M = L - V
    k = np.arange(V - L + 1, L)
    w = (np.minimum(L - 1, k + L - 1) - np.maximum(V, k) + 1) / M
    lag = (k - V // 2) / FS  # en segundos, ya alineado
    E = np.exp(-2j * np.pi * np.outer(f, lag))
    a = w * hb[k % L]
    H = E @ a
    dH = E @ (a * (-1j * lag))  # dH/dω
    return H, dH


def tau_of(H: np.ndarray, dH: np.ndarray) -> np.ndarray:
    """Retardo de grupo τ = −dφ/dω = −Im(H'/H), en s."""
    return -np.imag(dH / H)


def tau_th(f: np.ndarray, cd: Cd) -> np.ndarray:
    """τ(f) teórico: z·(β₂ω + β₃ω²/2). Con S = 0 es lineal en f, pendiente −D·z·λ²/c."""
    D, lam, z, S = cd.si()
    b2, b3 = betas(D, lam, S)
    w = 2 * np.pi * np.asarray(f, float)
    return z * (b2 * w + b3 * w**2 / 2)


def freq_metrics(L: int, V: int, cd: Cd, nf: int = 2001) -> dict:
    """Errores de la respuesta efectiva contra H_CD en |f| ≤ (1 + β)·Rs/2."""
    f = np.linspace(-BAND, BAND, nf)
    H, dH = h_eff(L, V, cd, f)
    Hid = H_cd(f, cd)
    t_e, t_t = tau_of(H, dH), tau_th(f, cd)
    span = np.max(np.abs(t_t))
    return {
        "mod_dB": float(np.max(np.abs(20 * np.log10(np.abs(H))))),
        "fase_rad": float(np.max(np.abs(np.angle(H * np.conj(Hid))))),
        "tau_err_ps": float(np.max(np.abs(t_e - t_t)) * 1e12),
        "tau_err_pct": float(100 * np.max(np.abs(t_e - t_t)) / span) if span > 0 else float("nan"),
        "tau_span_ps": float(span * 1e12),
    }


def slope_fit_ps_GHz(L: int, V: int, cd: Cd, nf: int = 2001) -> float:
    """Pendiente de la recta que mejor ajusta τ_eff(f) en la banda, en ps/GHz."""
    f = np.linspace(-BAND, BAND, nf)
    H, dH = h_eff(L, V, cd, f)
    return float(np.polyfit(f, tau_of(H, dH), 1)[0] * 1e12 * 1e9)


def slope_th_ps_GHz(cd: Cd) -> float:
    """Pendiente de τ(f) con S = 0: −D·z·λ²/c, en ps/GHz."""
    D, lam, z, _ = cd.si()
    return -D * z * lam**2 / C * 1e12 * 1e9


# --------------------------------------------------------------------------
# Ensanchamiento de un pulso aislado
# --------------------------------------------------------------------------
N_PULSE = 8192


def rrc_pulse(n0: int, N: int = N_PULSE) -> np.ndarray:
    """Un pulso RRC aislado (β = 0,1, 60 GBd) muestreado a 72 GS/s, centrado en n0: IFFT de G(f) exacta."""
    f = np.fft.fftfreq(N, 1 / FS)
    G = ud.rrc_spectrum(f, ROLLOFF) * np.exp(-2j * np.pi * f * n0 / FS)
    return np.fft.ifft(G)


def width(x: np.ndarray) -> float:
    """Ancho RMS (s) sobre las muestras, sin interpolar.

    Para una señal limitada a |f| ≤ 33 GHz, |t·x(t)|² ocupa 66 GHz < f_s = 72 GHz:
    la suma sobre las muestras es exactamente la integral (no hace falta interpolar).
    Interpolar por FFT agrega error: el del overlap-save tiene energía cerca de
    Nyquist, y el núcleo periódico de la interpolación la reparte por toda la
    ventana, donde t² la pondera mucho.
    """
    return rms_width(x, np.arange(x.size) / FS)


def pulse_widths(L: int, V: int, cd: Cd) -> dict:
    """Ancho RMS del pulso a la salida del bloque contra el de la CD ideal.

    El bloque es variante en el tiempo (período L − V): el pulso se pone en las
    L − V posiciones de un período de la trama y se informa el peor error y el
    promedio. ``_pos`` es la posición del centro del pulso, n₀ mod (L − V).
    """
    M = L - V
    n0s = N_PULSE // 2 + np.arange(M)
    errs, s_ref = [], None
    for n0 in n0s:
        x = rrc_pulse(int(n0))
        s_r = width(ref(x, cd))
        errs.append(100 * (width(os_out(x, L, V, cd)) / s_r - 1))
        s_ref = s_r
    s_in = width(rrc_pulse(N_PULSE // 2))
    errs = np.array(errs)
    pos = n0s % M
    o = np.argsort(pos)
    return {"sigma_in_ps": s_in * 1e12, "sigma_ref_ps": s_ref * 1e12, "ensanch_ref": s_ref / s_in,
            "err_pct": float(errs[np.argmax(np.abs(errs))]), "err_medio_pct": float(errs.mean()),
            "_pos": pos[o], "_errs": errs[o]}


# --------------------------------------------------------------------------
# Efecto en el receptor
# --------------------------------------------------------------------------
N_SYM_EVM = 8192
SEEDS_EVM = (11, 12)


def evm_signals() -> list:
    return [comm_signal(ESC, mod="qam16", n_symbols=N_SYM_EVM, seed=s) for s in SEEDS_EVM]


def evm(sig, y: np.ndarray) -> float:
    """EVM (%) de ``rx.recover`` sobre y, sin compensar la CD (el emulador no tiene compensador)."""
    return 100 * recover(y, sig).evm


# --------------------------------------------------------------------------
# Punto fijo y radix
# --------------------------------------------------------------------------
def scaled(x: np.ndarray, rms: float) -> np.ndarray:
    """La señal común con RMS ``rms`` por canal real (la escala de E5)."""
    return x * rms / u8.RMS_TARGET


def fixed_out(xq: np.ndarray, cd: Cd, L: int = 128, V: int = 32, W_d: int = 17, W_c: int = 12):
    """CD bit a bit del núcleo (``emulador_fixed``), alineada; devuelve (y, saturaciones).

    **Sin uso en el notebook 10 desde D3.2i** (el notebook es solo punto flotante). Se conserva
    porque respalda el test de la decisión 42 (RMS 0,20): ``test_e20_utils10.test_golden_fixed_aligned_full_length_and_no_saturation_at_rms020``
    la compara entero a entero con ``golden_fixed``. Pendiente: se mueve a
    ``emulador-fixed`` cuando empiece la etapa de punto fijo (GUIA_ISI_CD.md, §4).
    """
    from emulador_fixed import cd_overlap_save_fixed

    n = xq.shape[-1]
    xp = np.concatenate([xq, np.zeros(V // 2, complex)])  # V/2 ceros: salen las últimas muestras
    res = cd_overlap_save_fixed(xp, hbar(L, V, cd), ub.cfg_for(W_d, W_c), V=V)
    y = np.asarray(res.y)[V // 2 : V // 2 + n]
    return y, int(sum(res.saturations.values()) - res.saturations.get("in", 0))


def radix_float(x: np.ndarray, cd: Cd, name: str, L: int = 128, V: int = 32) -> np.ndarray:
    """Overlap-save en flotante con el grafo de FFT del plan ``name`` (salida cruda, retrasada V/2)."""
    return ud.os_float_mixed(x, hbar(L, V, cd), V, ud.DECOMPS_128[name])


def radix_fixed(xq: np.ndarray, cd: Cd, name: str, L: int = 128, V: int = 32, W_d: int = 17, W_c: int = 12):
    """El mismo en punto fijo con 16 carriles (salida DAC cruda, saturaciones).

    **Sin uso en el notebook 10 desde D3.2i** (el notebook es solo punto flotante). Se conserva
    porque respalda el test de la decisión 42 (RMS 0,20): reproduce la SQNR y las saturaciones por radix de E20.6 (RMS 0,25 contra 0,20)
    que eran su evidencia hasta D3.2i (commit ``b871920``). Ningún test la llama. Pendiente: se mueve a
    ``emulador-fixed`` cuando empiece la etapa de punto fijo (GUIA_ISI_CD.md, §4).
    """
    y, _, ns = ud.os_fixed_mixed(xq, hbar(L, V, cd), V, ub.cfg_for(W_d, W_c), ud.DECOMPS_128[name], Pf=ud.LANES16)
    return y, int(ns)


# --------------------------------------------------------------------------
# Límites
# --------------------------------------------------------------------------
def cd_max_R_le_V(V: int, step: float = 0.5, top: float = 8000.0) -> float:
    """Mayor CD (ps/nm, D = 17 a 1550 nm) con R ≤ V, la condición de ``cd_os_check``."""
    cds = np.arange(0.0, top + step, step)
    ok = [c for c in cds if cd_nominal(c).R <= V]
    return float(ok[-1])


def nrmse_at(X: np.ndarray, L: int, V: int, cd_ps_nm: float) -> float:
    c = cd_nominal(cd_ps_nm)
    return err_worst(os_out(X, L, V, c), ref(X, c))


def nrmse_cross(X: np.ndarray, L: int, V: int, start: int = 200, top: int = CD_MAX_SCAN) -> tuple | None:
    """Primera CD (ps/nm, resolución 1) con NRMSE > TOL, subiendo desde ``start``; None si no cruza hasta ``top``.

    Barrido de a CD_SCAN_STEP y refinamiento de a 1 ps/nm. Devuelve (última CD que
    cumple, primera que no, NRMSE en esa).
    """
    prev = start
    for c in range(start, top + 1, CD_SCAN_STEP):
        if nrmse_at(X, L, V, c) > TOL:
            for c1 in range(prev + 1, c + 1):
                e = nrmse_at(X, L, V, c1)
                if e > TOL:
                    return c1 - 1, c1, e
        prev = c
    return None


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


md_table = u8.md_table


# --------------------------------------------------------------------------
# E20.7 · El bloque del golden (ChromaticDispersion) y su réplica bit a bit
# --------------------------------------------------------------------------
def golden_block(cd: Cd):
    """``ChromaticDispersion`` del golden con los parámetros físicos de ``cd`` y (L, V) por defecto (128, 32)."""
    from emulador.blocks import ChromaticDispersion

    return ChromaticDispersion(fs=FS, D_ps_nm_km=cd.D_ps, wavelength_nm=cd.lam * 1e9, length_km=cd.z / 1e3,
                               S_ps_nm2_km=cd.S_ps)


def to_rms(x: np.ndarray, rms: float) -> np.ndarray:
    """Escala x para que cada canal real (I y Q) tenga RMS ``rms`` (la convención de la señal común)."""
    return x * rms / np.sqrt(np.mean(x.real**2 + x.imag**2) / 2)


def golden_fixed(xq: np.ndarray, blk, W_d: int = W_D_DEF, W_c: int = W_C_DEF) -> tuple[np.ndarray, dict]:
    """Réplica bit a bit del bloque (``emulador_fixed.cd_overlap_save_fixed``) con el H̄ del bloque, alineada (sin V/2).

    Entrada y salida Q1.15 (``utils_09b.cfg_for``). Devuelve (y, saturaciones por punto).

    **Sin uso en el notebook 10 desde D3.2i** (el notebook es solo punto flotante). Se conserva
    porque respalda el test de la decisión 42 (RMS 0,20): ``test_e20_utils10.test_golden_fixed_aligned_full_length_and_no_saturation_at_rms020``
    verifica que con RMS 0,20 no satura a 200 ps/nm y da SQNR ≥ 60 dB. Pendiente: se mueve a
    ``emulador-fixed`` cuando empiece la etapa de punto fijo (GUIA_ISI_CD.md, §4).
    """
    from emulador_fixed import cd_overlap_save_fixed

    n, h = xq.shape[-1], blk.delay_samples
    xp = np.concatenate([xq, np.zeros(h, complex)])  # como ``process``: V/2 ceros para que salgan las últimas muestras
    res = cd_overlap_save_fixed(xp, blk.Hbar, ub.cfg_for(W_d, W_c), V=blk.V)
    y = np.asarray(res.y)[h : h + n]
    assert y.size == n
    return y, dict(res.saturations)


# ==========================================================================
# E21 · Desglose de recursos de la configuración decidida (D3.2c)
# ==========================================================================
# Configuración decidida (decisiones 6, 36 y 38): CD overlap-save (128, 32), FFT radix-2² de 16 carriles,
# 2 polarizaciones, (W_d, W_c) = (17, 12), entrada de 12 muestras por ciclo; ISI con K = 12, FFA 2-2-3.
P_IN, W_D, W_C, K_ISI = 12, 17, 12, 12
FFA_ORDER = "2-2-3"
TOTAL_CD = {"DSP": 492, "LUT": 28251, "FF": 50758}  # T-E16, configuración a (notebook 09)
TOTAL_ISI_DSP = 216


def _model_piece(name: str, params: str) -> dict:
    """Conteo de cada pieza sintetizada (el mismo de la celda de calibración del notebook 09, E9)."""
    from emulador_fixed.cd_fft import twiddle_table

    wd_cal, wc_cal = 18, 16
    Wp = wd_cal + wc_cal - 1
    p = dict(zip(params.split()[::2], map(int, params.split()[1::2])))
    if name.startswith("add"):
        W = p["W"]
        return {"LUT": W + 1, "LUT MCM": W + 1, "FF": 2 * W + W + 1, "DSP": 0}
    if name.startswith("bfly_r4"):
        W, reg = p["W"], p["REG"]
        return {"LUT": 8 * (W + 1) + 8 * (W + 2), "LUT MCM": 8 * (W + 1) + 8 * (W + 2),
                "FF": 8 * W + 8 * (W + 2) + (8 * (W + 1) if reg else 0), "DSP": 0}
    if name.startswith("rotvar_rom"):
        C = int(name.split("_")[1].removeprefix("rom"))
        lut = 2 * p["WC"] * -(-C // 64)
        return {"LUT": lut, "LUT MCM": lut, "FF": 0, "DSP": 3}
    if name.startswith("bfly"):
        W = p["W"]
        return {"LUT": 4 * (W + 1), "LUT MCM": 4 * (W + 1), "FF": 4 * W + 4 * (W + 1), "DSP": 0}
    if name.startswith("rot_m"):
        base, mcm = ub.const_mult_adders(p["C"], p["S"])
        return {"LUT": 2 * base * Wp + 2 * Wp, "LUT MCM": 2 * mcm * Wp + 2 * Wp,
                "FF": 2 * wd_cal + 2 * (wd_cal + wc_cal + 1), "DSP": 0}
    if name.startswith("rot_w8"):
        wd, wc = p["WD"], p["WC"]
        mux = "mux" in name
        lut = 2 * (wd + 1) + 2 * (len(ub.csd(p["K"])) - 1) * (wd + wc - 1) + (2 * wd if mux else 0)
        return {"LUT": lut, "LUT MCM": lut, "FF": 2 * wd + 2 * (wd + wc + 1) + int(mux), "DSP": 0}
    if name == "cmul3":
        return {"LUT": 0, "LUT MCM": 0, "FF": None, "DSP": 3}
    if name.startswith("rotdsp"):
        return {"LUT": 0, "LUT MCM": 0, "FF": 0, "DSP": 3}
    raise ValueError(name)


# pieza sintetizada -> paso en el que se midió (caracterizacion_lut/README.md)
STEP_OF = {"add_W14": "D2.2", "add_W17": "D2.2", "add_W20": "D2.2", "bfly_W18": "D2.2", "rot_m16": "D2.2", "rot_m432": "D2.2",
           "rot_m2352": "D2.2", "rot_w8": "D2.2", "cmul3": "D2.2", "rotdsp_m2352": "D2.3", "rotdsp_m432_W17_12": "D2.3",
           "rot_w8_W17_12": "D2.10", "rot_w8mux_W17_12": "D2.10", "rotvar_rom8_W17_12": "D2.13", "rotvar_rom24_W17_12": "D2.13",
           "bfly_r4_W17": "D2.13", "bfly_r4reg_W17": "D2.13"}


def calibration() -> dict:
    """Factores síntesis / conteo y piezas medidas, desde ``caracterizacion_lut/resultados.csv`` (como E9 del 09).

    Devuelve {"K": factores, "ROTDSP": rotador constante en DSP medido, "ROTVAR": función C -> costo del
    rotador variable con ROM medido, "cal": filas (pieza, síntesis, conteo, paso)}.
    """
    rows = ub.read_calibration()
    if rows is None:
        raise FileNotFoundError("falta caracterizacion_lut/resultados.csv")
    cal = []
    for r in rows:
        m = _model_piece(r["caso"], r["parametros"])
        cal.append({"pieza": r["caso"], "módulo": r["modulo"], "parámetros": r["parametros"], "paso": STEP_OF.get(r["caso"], "?"),
                    "LUT síntesis": int(r["LUT"]), "LUT conteo": m["LUT"], "FF síntesis": int(r["FF"]), "FF conteo": m["FF"],
                    "DSP síntesis": int(r["DSP"]), "DSP conteo": m["DSP"], "WNS ns": float(r["WNS_ns"])})

    def ratio(sel, a, b):
        num, den = sum(c[a] for c in cal if sel(c["pieza"])), sum(c[b] for c in cal if sel(c["pieza"]))
        return num / den

    names = {c["pieza"] for c in cal}
    K = {"add": ratio(lambda n: n.startswith("add"), "LUT síntesis", "LUT conteo"),
         "bfly": ratio(lambda n: n.startswith("bfly_W"), "LUT síntesis", "LUT conteo"),
         "rot": ratio(lambda n: n.startswith("rot_m"), "LUT síntesis", "LUT conteo"),
         "w8": ratio(lambda n: n == "rot_w8_W17_12", "LUT síntesis", "LUT conteo"),
         "w8 mux": ratio(lambda n: n == "rot_w8mux_W17_12", "LUT síntesis", "LUT conteo"),
         "ff": ratio(lambda n: n.startswith(("add", "bfly_W", "rot_m")) or n == "rot_w8", "FF síntesis", "FF conteo"),
         "dsp": ratio(lambda n: n == "cmul3", "DSP síntesis", "DSP conteo")}
    if "bfly_r4_W17" in names:
        K["bfly r4"] = ratio(lambda n: n == "bfly_r4_W17", "LUT síntesis", "LUT conteo")
    rd = next(c for c in cal if c["pieza"] == "rotdsp_m432_W17_12")
    ROTDSP = {"LUT": rd["LUT síntesis"], "FF": rd["FF síntesis"], "DSP": rd["DSP síntesis"]}
    rv = {int(c["pieza"].split("_")[1].removeprefix("rom")): {"LUT": c["LUT síntesis"], "FF": c["FF síntesis"], "DSP": c["DSP síntesis"]}
          for c in cal if c["pieza"].startswith("rotvar_rom")}

    def ROTVAR(C):
        lo, hi = min(rv), max(rv)
        if C <= lo or C >= hi:
            return rv[lo if C <= lo else hi]
        t = (C - lo) / (hi - lo)
        return {q: rv[lo][q] + t * (rv[hi][q] - rv[lo][q]) for q in ("LUT", "FF", "DSP")}

    return {"K": K, "ROTDSP": ROTDSP, "ROTVAR": ROTVAR, "cal": cal}


def _qty(row: dict, cnt, n_pol: int = 2) -> tuple[int, str]:
    """Cantidad de piezas de una fila del conteo y su unidad."""
    import re

    nT = 2 * n_pol
    comp, note = row["componente"], row["nota"]
    if comp == "sumadores de mariposa":
        n_layers = int(re.match(r"(\d+) capas", note).group(1))
        return n_layers * cnt.Pf // 2 * nT, "mariposas radix-2"
    if comp.startswith("×H̄"):
        return cnt.Pf * n_pol, "multiplicadores complejos"
    if comp.startswith("retardos"):
        return len(cnt.fifos) * nT, "FIFO (una por capa con d ≥ 16 y transformada)"
    if comp.startswith("reordenamiento"):
        return n_pol, "uno por polarización"
    m = re.match(r"(\d+) por transformada", note)
    if m:
        return int(m.group(1)) * nT, "rotadores"
    return 0, ""


# fila del conteo -> (pieza en E21, fuente del costo por pieza, clave del factor de LUT o None)
CD_PIECES = {
    "sumadores de mariposa": ("mariposas radix-2²", "Vivado D2.2: bfly_W18 (calibración del conteo)", "bfly"),
    "rotadores constantes generales (en DSP)": ("rotadores constantes en DSP", "Vivado D2.3: rotdsp_m432_W17_12 (costo medido)", None),
    "rotadores variables (3 DSP)": ("rotadores variables con ROM de 8 palabras", "Vivado D2.13: rotvar_rom8_W17_12 (costo medido)", None),
    "rotadores W8": ("W8 constantes en LUT", "Vivado D2.10: rot_w8_W17_12 (calibración del conteo)", "w8"),
    "W8 variables (W8 + mux)": ("W8 variables en LUT (W8 + mux, con registro)", "Vivado D2.10: rot_w8mux_W17_12 (calibración del conteo)", "w8 mux"),
    "triviales alternantes (mux)": ("triviales alternantes (mux de ±j)", "conteo (2·W_d LUT de mux); sin pieza medida", None),
    "×H̄ (multiplicador complejo, 3 DSP)": ("×H̄ (multiplicador complejo)", "Vivado D2.2: cmul3 (calibración del conteo)", None),
    "retardos entre ciclos (primeras etapas)": ("FIFO entre ciclos (etapas con d ≥ 16)", "conteo en FF (2·d muestras de 2·W_d bits)", None),
    "reordenamiento de entrada (incluye solapamiento de 32)": ("reordenamiento de entrada y buffer de solapamiento (V = 32)",
                                                              "conteo (mux por bit y registros de antigüedad)", None),
    "reordenamiento de salida": ("reordenamiento de salida", "conteo (mux por bit y registros de antigüedad)", None),
}


def breakdown_cd(cal: dict) -> tuple[list[dict], dict]:
    """Desglose de la CD (2 pol.) pieza por pieza, con el mismo modelo que ``utils_09d.totals``.

    Devuelve (filas, total). Cada fila: cantidad, conteo por pieza, costo por pieza usado,
    factor de calibración, fuente y total calibrado.
    """
    K, ROTDSP, ROTVAR = cal["K"], cal["ROTDSP"], cal["ROTVAR"]
    cnt = ud.cd_count_mixed(P_IN, W_D, W_C, ud.plan_for(128), 32)
    rows = []
    for r in cnt.rows:
        if r["LUT"] == 0 and r["FF"] == 0 and r["DSP"] == 0:
            continue
        name, src, kkey = CD_PIECES[r["componente"]]
        n, unit = _qty(r, cnt)
        if r["componente"].endswith("(en DSP)") or r["componente"] in ud.ROM_ROWS:
            pc = ROTDSP if r["componente"].endswith("(en DSP)") else ROTVAR(cnt.C)
            n_rot = r["DSP"] // 3
            assert n_rot == n
            tot = {q: n_rot * pc[q] for q in ("DSP", "LUT", "FF")}
            per = dict(pc)
            fl = ff_ = fd = "medido"
        else:
            kl = K[kkey] if kkey else 1.0
            tot = {"LUT": r["LUT"] * kl, "FF": r["FF"] * K["ff"], "DSP": r["DSP"] * K["dsp"]}
            per = {q: r[q] / n for q in ("DSP", "LUT", "FF")}
            fl, ff_, fd = kl, K["ff"], K["dsp"]
        rows.append({"bloque": "CD", "pieza": name, "cantidad": n, "unidad": unit,
                     "DSP/pieza (conteo)": per["DSP"], "LUT/pieza (conteo)": per["LUT"], "FF/pieza (conteo)": per["FF"],
                     "factor LUT": fl, "factor FF": ff_, "factor DSP": fd, "fuente del costo": src,
                     "DSP": tot["DSP"], "LUT": tot["LUT"], "FF": tot["FF"]})
    for mname, label in (("H̄ doble buffer", "memoria de H̄ (doble buffer, 2·C palabras de 16 carriles)"),
                         ("bypass", "retardo del bypass (señal sin CD, mismo retardo que el bloque)")):
        opts = cnt.mem[mname]
        best = ub.best_mem(opts)
        lut = opts[best] if best in ("SRL (LUT)", "LUTRAM (LUT)") else 0
        ff = opts[best] if best == "FF" else 0
        assert best in ("SRL (LUT)", "LUTRAM (LUT)", "FF"), best
        rows.append({"bloque": "CD", "pieza": label, "cantidad": 1, "unidad": f"memoria en {best}",
                     "DSP/pieza (conteo)": 0, "LUT/pieza (conteo)": lut, "FF/pieza (conteo)": ff,
                     "factor LUT": 1.0, "factor FF": 1.0, "factor DSP": 1.0,
                     "fuente del costo": f"modelo de memoria (SRL 32, LUTRAM 64×7, FF): la de menor fracción del dispositivo",
                     "DSP": 0, "LUT": lut, "FF": ff})
    total = {q: sum(r[q] for r in rows) for q in ("DSP", "LUT", "FF")}
    ref = ud.totals(cnt, K, ROTDSP, ROTVAR)
    assert all(abs(total[q] - ref[q]) < 1e-6 for q in total), (total, ref)
    return rows, total


def breakdown_isi(cal: dict) -> tuple[list[dict], dict]:
    """Desglose de la ISI (4 canales reales, K = 12, entrada de 12 por ciclo, FFA 2-2-3), como ``utils_09c.isi_options``."""
    import utils_09c as uc

    K = cal["K"]
    t, err = ub.isi_ffa(P_IN, K_ISI, 2, 1)[FFA_ORDER]
    assert err < 1e-9
    n = uc.N_CH_ISI
    rows = [
        {"bloque": "ISI", "pieza": "subfiltros FFA: multiplicadores", "cantidad": n * t.mults, "unidad": f"{t.mults} por canal real",
         "DSP/pieza (conteo)": 1, "LUT/pieza (conteo)": 0, "FF/pieza (conteo)": 0, "factor LUT": 1.0, "factor FF": K["ff"],
         "factor DSP": K["dsp"], "fuente del costo": "Vivado D2.2: cmul3 (1 DSP por producto real)",
         "DSP": n * t.mults * K["dsp"], "LUT": 0, "FF": 0},
        {"bloque": "ISI", "pieza": "subfiltros FFA: registros de coeficientes", "cantidad": n * t.coefs, "unidad": "coeficientes de 18 bits",
         "DSP/pieza (conteo)": 0, "LUT/pieza (conteo)": 0, "FF/pieza (conteo)": 18, "factor LUT": 1.0, "factor FF": K["ff"],
         "factor DSP": K["dsp"], "fuente del costo": "conteo (18 FF por coeficiente) × factor FF de D2.2",
         "DSP": 0, "LUT": 0, "FF": n * t.coefs * 18 * K["ff"]},
    ]
    for lab_, widths in (("pre-sumas", t.pre), ("post-sumas", t.post)):
        rows.append({"bloque": "ISI", "pieza": f"FFA: {lab_} (sumador + registro)", "cantidad": n * len(widths),
                     "unidad": f"sumadores reales de {min(widths)} a {max(widths)} bits",
                     "DSP/pieza (conteo)": 0, "LUT/pieza (conteo)": sum(widths) / len(widths), "FF/pieza (conteo)": sum(widths) / len(widths),
                     "factor LUT": K["add"], "factor FF": K["ff"], "factor DSP": K["dsp"],
                     "fuente del costo": "Vivado D2.2: add_W14/17/20 (calibración del conteo)",
                     "DSP": 0, "LUT": n * sum(widths) * K["add"], "FF": n * sum(widths) * K["ff"]})
    total = {q: sum(r[q] for r in rows) for q in ("DSP", "LUT", "FF")}
    ref = next(o for o in uc.isi_options(P_IN, K) if (o["a"], o["b"], o["orden"]) == (2, 1, FFA_ORDER))
    assert all(abs(total[q] - ref[q]) < 1e-6 for q in total), (total, ref)
    return rows, total
