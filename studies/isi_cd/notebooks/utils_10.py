"""Utilidades del notebook 10 (configuración decidida de la CD y la ISI): E20 (D3.2b) y E21 (D3.2c).

NO es parte del núcleo ni lo modifica. Reutiliza el overlap-save con L y V
cualesquiera de ``utils_09`` (``os_apply``), los planes de FFT de ``utils_09d``
(radix-2², radix-2, radix-4) y el modelo bit a bit del núcleo (``emulador_fixed``).

E20 · ¿La CD emulada es la misma al cambiar (L, V) y el radix?
  - ``Cd``: una configuración física de la CD (D, S, λ, z), con su CD efectiva;
  - ``os_out``: overlap-save (L, V) alineado (sin el retardo V/2), en flotante;
  - ``ref``: CD ideal con la FFT de toda la señal (``cd_reference``), la referencia;
  - ``h_eff``: respuesta en frecuencia efectiva (exacta) del overlap-save: el
    promedio de las respuestas de las L − V posiciones de salida del bloque;
  - ``tau_th`` y ``tau_of``: retardo de grupo teórico y el de una respuesta;
  - ``pulse_widths``: ancho RMS de un pulso RRC aislado a la salida;
  - ``evm_pair``: EVM sin compensar y después de compensar con la CD inversa ideal.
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
from emulador.cd import cd_R, cd_reference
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
EDGE = 256  # muestras que se descartan por borde (como E3)

# criterios de la conclusión (explícitos, no se ajustan)
CRIT_NRMSE = 1e-2
CRIT_TAU_PCT = 1.0
CRIT_WIDTH_PCT = 1.0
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
    """H̄[k] = H_CD(f_k)·exp(−j2πk(V/2)/L) en la grilla de L puntos (como ``utils_09.os_hbar``)."""
    k = np.fft.fftfreq(L) * L
    return H_cd(np.fft.fftfreq(L, 1 / FS), cd) * np.exp(-2j * np.pi * k * (V / 2) / L)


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
    """X e Y de la señal común del 08 (DP-16QAM, 72 GS/s, RMS 0,25 por canal real)."""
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


def evm_pair(sig, y: np.ndarray, cd: Cd) -> tuple[float, float]:
    """(EVM sin compensar, EVM después de la CD inversa ideal), en %."""
    return 100 * recover(y, sig).evm, 100 * recover(ref(y, cd, inverse=True), sig).evm


# --------------------------------------------------------------------------
# Punto fijo y radix
# --------------------------------------------------------------------------
def scaled(x: np.ndarray, rms: float) -> np.ndarray:
    """La señal común con RMS ``rms`` por canal real (la escala de E5)."""
    return x * rms / u8.RMS_TARGET


def fixed_out(xq: np.ndarray, cd: Cd, L: int = 128, V: int = 32, W_d: int = 17, W_c: int = 12):
    """CD bit a bit del núcleo (``emulador_fixed``), alineada; devuelve (y, saturaciones)."""
    from emulador_fixed import cd_overlap_save_fixed

    res = cd_overlap_save_fixed(xq, hbar(L, V, cd), ub.cfg_for(W_d, W_c), V=V)
    n = xq.shape[-1]
    y = np.asarray(res.y)[V // 2 : V // 2 + n]
    return y, int(sum(res.saturations.values()) - res.saturations.get("in", 0))


def radix_float(x: np.ndarray, cd: Cd, name: str, L: int = 128, V: int = 32) -> np.ndarray:
    """Overlap-save en flotante con el grafo de FFT del plan ``name`` (salida cruda, retrasada V/2)."""
    return ud.os_float_mixed(x, hbar(L, V, cd), V, ud.DECOMPS_128[name])


def radix_fixed(xq: np.ndarray, cd: Cd, name: str, L: int = 128, V: int = 32, W_d: int = 17, W_c: int = 12):
    """El mismo en punto fijo con 16 carriles (salida DAC cruda, saturaciones)."""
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
