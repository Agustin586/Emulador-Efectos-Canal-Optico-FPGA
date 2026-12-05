"""Utilidades de E16, E17 y E18 del notebook 09 (tarea D2.12): FFT de 16 carriles, radix y sobremuestreo.

NO es parte del núcleo ni lo modifica. Generaliza ``utils_09c`` (descomposiciones
radix-2^k de L = 2^n) a FFT de **radix mixto** con una etapa **radix-3**
(L = 384 = 3·2⁷, como el grupo de CDC) y a mariposas de **r entradas**
(radix-4 y radix-8 "puros"), con la misma aritmética que
``emulador.fixed_point.cd_fft`` y el mismo modelo de recursos (D2.9, calibración
de D2.10).

Modelo de una FFT (``Plan``):
  - ``radices``: radix de cada etapa en el orden de la FFT DIF (2 o 3). La etapa t
    combina r_t operandos a distancia d_t = L/(r_0·…·r_t): consume el dígito de la
    entrada de peso d_t y deja en esa misma posición el dígito k_t de la salida
    (en el lugar). La salida queda en orden de dígitos invertidos (``out_map``);
    con todas las etapas radix-2 es el orden bit invertido del núcleo.
  - ``groups``: tamaños de los grupos de etapas, como ``utils_09c``. La fase de la
    DFT tiene un término n_t·k_l·L/(r_l·…·r_t) por cada par l < t; se aplica en
    una "frontera" b (rotación después de la etapa b) con l ≤ b < t: al final del
    grupo de l si l y t están en grupos distintos; dentro de un grupo, con la
    partición radix-2² del núcleo (R2 primero si el grupo es impar, después pares).
    Una etapa radix-3 es siempre un grupo de 1.
  - ``style``: "2" = una mariposa radix-2 (o radix-3) por etapa, con su registro
    y su redondeo (radix-2, 2², 2³, 2⁴: E13); "r" = una mariposa de 2^b entradas
    por grupo (radix-4 y radix-8 "puros"): las capas internas son exactas, las
    rotaciones internas (−j en radix-4; W8 en radix-8) van dentro de la mariposa
    sin saturar y hay un solo desplazamiento y redondeo por grupo.

Con ``style="2"`` y solo etapas radix-2, el resultado es bit a bit igual a
``utils_09c`` (y, con (1, 2, 2, 2), al núcleo). La IFFT DIT recorre las mismas
etapas al revés con el twiddle conjugado: entra en dígitos invertidos y sale en
orden natural.

Mariposa radix-3 (sin caracterizar): y0 = a + (b + c), y1,2 = a − (b + c)/2 ∓
j·(√3/2)·(b − c). Se calcula exacta con √3/2 en ``<W_c, 1>`` (AC_RND) y un solo
redondeo por salida (``AC_RND_CONV``, como las mariposas). Escalado: la etapa
radix-3 desplaza 1 bit en la FFT y 0 en la IFFT; las etapas radix-2 siguen la
"mitad + 1" de 2^n; como Σs = log₂L no es entero, la ganancia que falta va en
H̄ (``hbar_scale``: 2/3 con L = 384).

Plegado en P_FFT carriles: la posición j = i + P_FFT·c va al carril i y al ciclo
c, como E11 a E14. ``os_fixed_mixed(..., Pf=...)`` corre el mismo cálculo sobre la
grilla (ciclo, carril): las mariposas con d ≥ P_FFT combinan ciclos de un mismo
carril y las de d < P_FFT combinan carriles de un mismo ciclo; cada rotador lee
el exponente de la ROM de su carril indexada por el ciclo (``lane_roms``). Sirve
para mostrar que los bits no dependen del paralelismo.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

import numpy as np
from scipy import signal
from scipy.signal import resample_poly

import utils_08 as u8
import utils_09 as u9
import utils_09b as ub
import utils_09c as uc
from emulador.cd import cd_transfer
from emulador.config import D_si
from emulador.fixed_point.cd_fft import L_MAX, CdFixedConfig, scaling_default, twiddle_table
from emulador.fixed_point.integer import round_shift, saturate_int
from emulador.quantization import to_int

FS_REAL = 72e9  # tiempo real del escenario (60 GBd, 1,2 sps)
F_CLK = (375e6, 184.32e6)  # reloj calibrado (D2.2 a D2.10) y el del grupo de CDC
LANES16 = 16


# --------------------------------------------------------------------------
# Plan de la FFT (radix mixto)
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class Plan:
    """FFT DIF de radix mixto: radix por etapa, grupos para los twiddles y estilo de mariposa."""

    radices: tuple
    groups: tuple
    style: str = "2"

    def __post_init__(self):
        assert all(r in (2, 3) for r in self.radices), self.radices
        assert sum(self.groups) == len(self.radices), (self.groups, self.radices)
        assert self.style in ("2", "r"), self.style
        for s, b in self.spans:
            if any(self.radices[t] == 3 for t in range(s, s + b)):
                assert b == 1, "una etapa radix-3 es un grupo de 1"

    @property
    def L(self) -> int:
        return int(np.prod(self.radices))

    @property
    def n_st(self) -> int:
        return len(self.radices)

    @property
    def spans(self) -> list:
        return uc._spans(0, self.groups)

    @property
    def dist(self) -> list:
        out, p = [], 1
        for r in self.radices:
            p *= r
            out.append(self.L // p)
        return out

    def group_of(self, t: int) -> tuple:
        return uc._which(self.spans, t)

    def internal(self, t: int) -> bool:
        """Frontera t dentro de una mariposa de r entradas (solo con style "r")."""
        s, b = self.group_of(t)
        return self.style == "r" and t < s + b - 1

    def finishes(self, t: int, inverse: bool) -> bool:
        """La capa t cierra su mariposa (redondeo, desplazamiento y saturación)."""
        if self.style == "2" or self.radices[t] == 3:
            return True
        s, b = self.group_of(t)
        return t == (s if inverse else s + b - 1)


def p2(groups, style="2") -> Plan:
    return Plan((2,) * sum(groups), tuple(groups), style)


def with_r3(groups, style="2") -> Plan:
    """Etapa radix-3 primero (d = L/3: con 16 o 64 carriles combina ciclos de un mismo carril) y 2^n después."""
    return Plan((3,) + (2,) * sum(groups), (1,) + tuple(groups), style)


DECOMPS_128 = {
    "radix-2": p2((1,) * 7),
    "radix-4 (4·4·4·2)": p2((2, 2, 2, 1), "r"),
    "radix-4 (2·4·4·4)": p2((1, 2, 2, 2), "r"),
    "radix-2² (vigente)": p2((1, 2, 2, 2)),
    "radix-2² con la R2 al final (2²·2²·2²·2)": p2((2, 2, 2, 1)),
    "radix-8 (8·8·2)": p2((3, 3, 1), "r"),
    "radix-2³ (2³·2³·2)": p2((3, 3, 1)),
    "radix-2³ (2·2³·2³)": p2((1, 3, 3)),
    "radix-2⁴ (2⁴·2³)": p2((4, 3)),
    "radix-2⁴ (2³·2⁴)": p2((3, 4)),
}
BASE = "radix-2² (vigente)"
DECOMPS_384 = {
    "radix-3 + radix-2² (3·2·4·4·4)": with_r3((1, 2, 2, 2)),
    "radix-3 + radix-2 (3·2⁷)": with_r3((1,) * 7),
}


def plan_for(L: int) -> Plan:
    """FFT de E16: radix-2² del núcleo para 2^n; para 3·2^n, radix-3 primero y radix-2² después."""
    if L & (L - 1) == 0:
        return p2(uc._sub_split(int(math.log2(L))))
    assert L % 3 == 0 and (L // 3) & (L // 3 - 1) == 0, L
    return with_r3(uc._sub_split(int(math.log2(L // 3))))


def boundary(plan: Plan, l: int, t: int) -> int:
    """Frontera del término n_t·k_l (l < t), con la regla de ``utils_09c.term_boundary``."""
    assert l < t
    ga, gb = plan.group_of(l), plan.group_of(t)
    if ga != gb:
        return ga[0] + ga[1] - 1
    sub = uc._spans(ga[0], uc._sub_split(ga[1]))
    sa, sb = uc._which(sub, l), uc._which(sub, t)
    if sa != sb:
        return sa[0] + sa[1] - 1
    return l


@lru_cache(maxsize=None)
def exponents(plan: Plan) -> np.ndarray:
    """E[b, j] (mód. L): rotación W_L^E después de la etapa b, por posición j."""
    L, R, d = plan.L, plan.radices, plan.dist
    j = np.arange(L)
    dig = [(j // d[t]) % R[t] for t in range(plan.n_st)]
    E = np.zeros((plan.n_st, L), dtype=np.int64)
    for t in range(plan.n_st):
        for l in range(t):
            w = L // int(np.prod(R[l : t + 1]))
            E[boundary(plan, l, t)] += dig[t] * dig[l] * w
    E %= L
    E.setflags(write=False)
    return E


@lru_cache(maxsize=None)
def out_map(plan: Plan) -> np.ndarray:
    """La posición j de la salida de la FFT DIF tiene X[out_map[j]] (dígitos invertidos)."""
    L, R, d = plan.L, plan.radices, plan.dist
    j = np.arange(L)
    k = np.zeros(L, dtype=np.int64)
    e = 1
    for t in range(plan.n_st):
        k += ((j // d[t]) % R[t]) * e
        e *= R[t]
    k.setflags(write=False)
    return k


def shifts(plan: Plan) -> tuple[tuple, tuple]:
    """(s_f, s_i) por etapa: "mitad + 1" de 2^n en las radix-2; radix-3: 1 en la FFT, 0 en la IFFT."""
    n2 = sum(r == 2 for r in plan.radices)
    f2, i2 = scaling_default(1 << n2)
    it_f, it_i = iter(f2), iter(i2)
    s_f = tuple(1 if r == 3 else next(it_f) for r in plan.radices)
    s_i = tuple(0 if r == 3 else next(it_i) for r in plan.radices)
    return s_f, s_i


def hbar_scale(plan: Plan) -> float:
    """Ganancia que va en H̄ para que FFT → IFFT tenga ganancia 1: 2^(Σs)/L (1 con L = 2^n)."""
    s_f, s_i = shifts(plan)
    g = 2.0 ** (sum(s_f) + sum(s_i)) / plan.L
    assert g <= 1.0
    return g


# --------------------------------------------------------------------------
# Separar y juntar operandos (plano o plegado en carriles)
# --------------------------------------------------------------------------
def _split(a: np.ndarray, r: int, d: int, Pf: int | None) -> list:
    """Operandos m = 0 … r − 1 de las mariposas de distancia d.

    Plano: último eje = L. Plegado: últimos ejes (C, Pf): con d ≥ Pf los operandos
    son ciclos distintos de un mismo carril; con d < Pf, carriles de un mismo ciclo.
    """
    if Pf is None:
        v = a.reshape(a.shape[:-1] + (-1, r, d))
        return [v[..., m, :] for m in range(r)]
    C = a.shape[-2]
    if d >= Pf:
        dc = d // Pf
        v = a.reshape(a.shape[:-2] + (C // (r * dc), r, dc, Pf))
        return [v[..., m, :, :] for m in range(r)]
    assert Pf % (r * d) == 0, (Pf, r, d)
    v = a.reshape(a.shape[:-1] + (Pf // (r * d), r, d))
    return [v[..., m, :] for m in range(r)]


def _merge(outs: list, shape: tuple, d: int, Pf: int | None) -> np.ndarray:
    if Pf is None or d < Pf:
        return np.stack(outs, axis=-2).reshape(shape)
    return np.stack(outs, axis=-3).reshape(shape)


# --------------------------------------------------------------------------
# Aritmética
# --------------------------------------------------------------------------
class FloatArith:
    """Complejo, sin cuantizar (mismas operaciones): verificación y referencia."""

    def __init__(self, L: int):
        self.L = L
        self.saturations = 0

    def layer(self, z, r, d, Pf, inverse):
        ops = _split(z, r, d, Pf)
        w = np.exp((2j if inverse else -2j) * np.pi / r)
        outs = [sum(ops[m] * w ** (m * k % r) for m in range(r)) for k in range(r)]
        return _merge(outs, z.shape, d, Pf)

    def finish(self, z, s, extra=0):
        return z / 2.0**s

    def rotate(self, z, e, conj, sat=True):
        w = np.exp(-2j * np.pi * e / self.L)
        return z * (np.conj(w) if conj else w)


class IntArith:
    """(códigos I, códigos Q) en <W_d, 2>, como ``cd_fft._IntArith``; capas exactas y redondeo al cerrar la mariposa."""

    def __init__(self, cfg: CdFixedConfig, L: int):
        self.cfg, self.L, self.W = cfg, L, cfg.W_d
        if L_MAX % L == 0:
            wr, wi = twiddle_table(cfg.W_t, rounding=cfg.table_rounding)
            self.tr, self.ti = wr[:: L_MAX // L], wi[:: L_MAX // L]
        else:
            self.tr, self.ti = to_int(np.exp(-2j * np.pi * np.arange(L) / L), cfg.W_t, 1, rounding=cfg.table_rounding)
        self.k3 = int(to_int(np.array([np.sqrt(3) / 2]), cfg.W_t, 1, rounding=cfg.table_rounding)[0])
        self.F3 = cfg.W_t  # bits fraccionarios extra de la mariposa radix-3 exacta: (W_t − 1) de √3/2 y 1 de /2
        self.saturations = 0

    def _sat(self, k):
        k, n = saturate_int(k, self.W)
        self.saturations += n
        return k

    def layer(self, z, r, d, Pf, inverse):
        """Capa exacta: radix-2 devuelve (z, 0); radix-3 devuelve (z escalado, F3)."""
        outs = []
        opr, opi = _split(z[0], r, d, Pf), _split(z[1], r, d, Pf)
        if r == 2:
            outs = ([opr[0] + opr[1], opr[0] - opr[1]], [opi[0] + opi[1], opi[0] - opi[1]])
            return (_merge(outs[0], z[0].shape, d, Pf), _merge(outs[1], z[1].shape, d, Pf)), 0
        (ar, br, cr), (ai, bi, ci) = opr, opi
        F = self.F3
        t1r, t1i, t2r, t2i = br + cr, bi + ci, br - cr, bi - ci
        y0r, y0i = (ar + t1r) << F, (ai + t1i) << F
        mr, mi = (2 * ar - t1r) << (F - 1), (2 * ai - t1i) << (F - 1)  # (a − t1/2)·2^F
        sr, si = 2 * self.k3 * t2r, 2 * self.k3 * t2i  # (√3/2)·t2·2^F
        # FFT: y1 = m − j·s, y2 = m + j·s; IFFT: conjugado
        sg = -1 if inverse else 1
        y1r, y1i = mr + sg * si, mi - sg * sr
        y2r, y2i = mr - sg * si, mi + sg * sr
        outs = ([y0r, y1r, y2r], [y0i, y1i, y2i])
        return (_merge(outs[0], z[0].shape, d, Pf), _merge(outs[1], z[1].shape, d, Pf)), F

    def finish(self, z, s, extra=0):
        rnd = self.cfg.bf_rounding
        return tuple(self._sat(round_shift(c, s + extra, rnd)) for c in z)

    def rotate(self, z, e, conj, sat=True):
        L = self.L
        re, im = z[0].copy(), z[1].copy()
        a, b = z
        sat_f = self._sat if sat else (lambda k: k)
        triv = e % (L // 4) == 0
        k = (e // (L // 4)) % 4
        if conj:
            k = (-k) % 4
        for kk in (1, 2, 3):
            m = triv & (k == kk)
            if not np.any(m):
                continue
            am, bm = a[..., m], b[..., m]
            if kk == 1:
                re[..., m], im[..., m] = bm, sat_f(-am)
            elif kk == 2:
                re[..., m], im[..., m] = sat_f(-am), sat_f(-bm)
            else:
                re[..., m], im[..., m] = sat_f(-bm), am
        nt = ~triv
        if np.any(nt):
            c, dd = self.tr[e[nt]], self.ti[e[nt]]
            an, bn = a[..., nt], b[..., nt]
            pr, pi = (an * c + bn * dd, bn * c - an * dd) if conj else (an * c - bn * dd, an * dd + bn * c)
            F, rnd = self.cfg.W_t - 1, self.cfg.mul_rounding
            re[..., nt], im[..., nt] = sat_f(round_shift(pr, F, rnd)), sat_f(round_shift(pi, F, rnd))
        return re, im

    def mul_table(self, z, H):
        hr, hi = H
        pr, pi = z[0] * hr - z[1] * hi, z[0] * hi + z[1] * hr
        F, rnd = self.cfg.W_h - 1, self.cfg.mul_rounding
        return self._sat(round_shift(pr, F, rnd)), self._sat(round_shift(pi, F, rnd))


def _float_layer(ar, z, r, d, Pf, inverse):
    return ar.layer(z, r, d, Pf, inverse), 0


def transform(z, plan: Plan, ar, s, inverse: bool, Pf: int | None = None, roms=None):
    """FFT DIF (inverse=False) o IFFT DIT con el plan. Pf: plegado (últimos ejes (C, Pf)); roms: exponentes por carril."""
    E = exponents(plan) if roms is None else roms
    S = plan.n_st
    is_float = isinstance(ar, FloatArith)
    acc = 0  # desplazamiento acumulado dentro de una mariposa de r entradas
    order = range(S - 1, -1, -1) if inverse else range(S)
    for t in order:
        if inverse and t < S - 1:
            z = ar.rotate(z, E[t], conj=True, sat=not plan.internal(t))
        r, d = plan.radices[t], plan.dist[t]
        z, extra = _float_layer(ar, z, r, d, Pf, inverse) if is_float else ar.layer(z, r, d, Pf, inverse)
        acc += s[t]
        if plan.finishes(t, inverse):
            z = ar.finish(z, acc, extra)
            acc = 0
        if not inverse and t < S - 1:
            z = ar.rotate(z, E[t], conj=False, sat=not plan.internal(t))
    return z


def fft_float(x, plan: Plan):
    x = np.asarray(x, complex)
    return transform(x, plan, FloatArith(plan.L), [0] * plan.n_st, inverse=False)


def ifft_float(X, plan: Plan):
    X = np.asarray(X, complex)
    return transform(X, plan, FloatArith(plan.L), [0] * plan.n_st, inverse=True)


def check_float(plan: Plan, trials: int = 8, seed: int = 0) -> dict:
    """Error relativo máx. de la FFT contra np.fft.fft (en dígitos invertidos), de la IFFT y de FFT → IFFT."""
    L = plan.L
    rng = np.random.default_rng(seed)
    x = rng.standard_normal((trials, L)) + 1j * rng.standard_normal((trials, L))
    km = out_map(plan)
    Xr = np.fft.fft(x)[:, km]
    X = fft_float(x, plan)
    rel = lambda a, b: float(np.max(np.linalg.norm(a - b, axis=-1) / np.linalg.norm(b, axis=-1)))
    return {"FFT contra np.fft.fft (dígitos inv.)": rel(X, Xr), "IFFT contra np.fft (dígitos inv.)": rel(ifft_float(Xr, plan) / L, x),
            "FFT → IFFT": rel(ifft_float(X, plan) / L, x)}


def lane_roms(plan: Plan, Pf: int) -> np.ndarray:
    """ROM de cada carril: exponente por frontera, ciclo y carril (forma (S, C, Pf)), armada desde la tabla por carril."""
    E = exponents(plan)
    C = plan.L // Pf
    rom = np.zeros((plan.n_st, C, Pf), dtype=np.int64)
    for t in range(plan.n_st):
        for i in range(Pf):
            rom[t, :, i] = [E[t, i + Pf * c] for c in range(C)]
    return rom


def hbar_codes(Hbar: np.ndarray, plan: Plan, W_h: int, rounding: str):
    """H̄ en el orden del flujo (posición j -> H̄[out_map[j]]), con la ganancia de ``hbar_scale``, en <W_h, 1>."""
    return to_int(np.asarray(Hbar, complex)[out_map(plan)] * hbar_scale(plan), W_h, 1, rounding=rounding)


def os_fixed_mixed(x, Hbar, V: int, cfg: CdFixedConfig, plan: Plan, Pf: int | None = None):
    """Overlap-save en punto fijo con el plan (como ``utils_09c.os_fixed_decomp``).

    Pf = None: tramas planas. Pf = P_FFT: el mismo cálculo sobre la grilla (ciclo, carril):
    la entrada llega a P = P_FFT·(L − V)/L muestras por ciclo, las tramas se arman leyendo
    (ciclo, posición) del flujo, las mariposas combinan ciclos o carriles y los rotadores
    leen la ROM de su carril. Devuelve (y_DAC, y_interna, saturaciones).
    """
    x = np.asarray(x, complex)
    L = plan.L
    assert Hbar.size == L
    M = L - V
    s_f, s_i = shifts(plan)
    F_in, F_d, F_out = cfg.W_in - 1, cfg.W_d - 2, cfg.W_out - cfg.I_out
    xr, xi = to_int(x, cfg.W_in, 1, rounding=cfg.in_rounding)
    n = x.size
    nb = -(-n // M)
    sr, si_ = np.pad(xr, (V, nb * M - n + L)), np.pad(xi, (V, nb * M - n + L))
    ar = IntArith(cfg, L)
    hr, hi = hbar_codes(Hbar, plan, cfg.W_h, cfg.table_rounding)
    if Pf is None:
        idx = np.arange(nb)[:, None] * M + np.arange(L)
        z = (sr[idx] << (F_d - F_in), si_[idx] << (F_d - F_in))
        roms = None
        H = (hr, hi)
    else:
        C = L // Pf
        assert L % Pf == 0 and (M * Pf) % L == 0, (L, Pf, M)
        P = M * Pf // L  # muestras nuevas por ciclo
        ncyc = len(sr) // P
        stream_r, stream_i = sr[: ncyc * P].reshape(ncyc, P), si_[: ncyc * P].reshape(ncyc, P)
        pos = np.arange(nb)[:, None, None] * M + (np.arange(C)[:, None] * Pf + np.arange(Pf))[None]  # (nb, C, Pf)
        cyc, lane = np.divmod(pos, P)
        z = (stream_r[cyc, lane] << (F_d - F_in), stream_i[cyc, lane] << (F_d - F_in))
        roms = lane_roms(plan, Pf)
        H = (hr.reshape(C, Pf), hi.reshape(C, Pf))
    z = transform(z, plan, ar, s_f, inverse=False, Pf=Pf, roms=roms)
    z = ar.mul_table(z, H)
    z = transform(z, plan, ar, s_i, inverse=True, Pf=Pf, roms=roms)
    yr, yi = z[0].reshape(nb, L)[:, V:].reshape(-1), z[1].reshape(nb, L)[:, V:].reshape(-1)
    y_int = (yr + 1j * yi) * 2.0**-F_d
    orr, n1 = saturate_int(round_shift(yr, F_d - F_out, cfg.out_rounding), cfg.W_out)
    oi, n2 = saturate_int(round_shift(yi, F_d - F_out, cfg.out_rounding), cfg.W_out)
    return (orr + 1j * oi) * 2.0**-F_out, y_int, ar.saturations + n1 + n2


def os_float_mixed(x, Hbar, V: int, plan: Plan):
    """El mismo overlap-save en flotante con el plan (sin cuantizar; con la ganancia de H̄ y los desplazamientos)."""
    x = np.asarray(x, complex)
    L = plan.L
    M = L - V
    s_f, s_i = shifts(plan)
    n = x.size
    nb = -(-n // M)
    xp = np.pad(x, (V, nb * M - n))
    z = xp[np.arange(nb)[:, None] * M + np.arange(L)]
    ar = FloatArith(L)
    z = transform(z, plan, ar, s_f, inverse=False)
    z = z * (np.asarray(Hbar, complex)[out_map(plan)] * hbar_scale(plan))
    z = transform(z, plan, ar, s_i, inverse=True)
    return z[:, V:].reshape(-1)


# --------------------------------------------------------------------------
# Rotadores por carril y frontera
# --------------------------------------------------------------------------
def lane_table(plan: Plan, Pf: int) -> list[dict]:
    """Por frontera (no interna) y carril: clase (``utils_09c.lane_class``), valores y profundidad de la ROM."""
    E = exponents(plan)
    L, C = plan.L, plan.L // Pf
    out = []
    for t in range(plan.n_st - 1):
        if plan.internal(t):
            continue
        for i in range(Pf):
            vals = tuple(int(E[t, i + Pf * c]) for c in range(C))
            k = uc.lane_class(vals, L)
            out.append({"frontera": t, "carril": i, "clase": k, "valores": vals,
                        "distintos no triviales": len({v for v in vals if uc._vclass(v, L) in ("w8", "gen")})})
    return out


def internal_rotators(plan: Plan, Pf: int) -> dict:
    """Rotaciones dentro de las mariposas de r entradas, por transformada: fijas por cableado (W8 en LUT, triviales gratis)."""
    E = exponents(plan)
    L, C = plan.L, plan.L // Pf
    w8 = gen = 0
    for t in range(plan.n_st - 1):
        if not plan.internal(t):
            continue
        cls = [uc._vclass(int(e), L) for e in E[t]]
        w8 += cls.count("w8") // C
        gen += cls.count("gen") // C
    return {"w8": w8, "gen": gen}


def rot_by_boundary(plan: Plan, Pf: int) -> list[dict]:
    """Conteo de carriles por clase en cada frontera con rotación (y las internas de las mariposas de r entradas)."""
    tab = lane_table(plan, Pf)
    rows = []
    for t in range(plan.n_st - 1):
        if plan.internal(t):
            E = exponents(plan)
            cls = [uc._vclass(int(e), plan.L) for e in E[t]]
            rows.append({"frontera": t, "interna": True, "W8 fijos": cls.count("w8") // (plan.L // Pf)})
            continue
        sel = [r for r in tab if r["frontera"] == t]
        c = {k: sum(r["clase"] == k for r in sel) for k in uc.ROT_KINDS}
        rows.append({"frontera": t, "interna": False, **c,
                     "ROM máx. (valores no triviales por carril)": max(r["distintos no triviales"] for r in sel)})
    return rows


def rot_summary(plan: Plan, Pf: int) -> dict:
    """Conteo por transformada: clases, agregados (como ``utils_09c.rot_summary``) y redondeos por camino."""
    tab = lane_table(plan, Pf)
    c = {k: 0 for k in uc.ROT_KINDS}
    for r in tab:
        c[r["clase"]] += 1
    inn = internal_rotators(plan, Pf)
    c["w8"] += inn["w8"]
    c["gen"] += inn["gen"]
    c["triviales"] = c["triv"] + c["triv_mux"]
    c["W8"] = c["w8"] + c["w8_mux"] + c["var_w8"]
    c["constantes generales"] = c["gen"] + c["gen_mux"]
    c["variables"] = c["var"] + c["var_w8"]
    c["con multiplexor"] = c["triv_mux"] + c["w8_mux"] + c["gen_mux"] + c["var_w8"] + c["var"]
    c["rotadores en DSP"] = c["gen"] + c["gen_mux"] + c["var"]
    c["ROM máx."] = max((r["distintos no triviales"] for r in tab if r["clase"] in ("var", "var_w8")), default=0)
    E = exponents(plan)
    nontriv = [t for t in range(plan.n_st - 1) if any(uc._vclass(int(e), plan.L) in ("w8", "gen") for e in E[t])]
    s_f, s_i = shifts(plan)
    rnd = lambda s, inv: sum(1 for t in range(plan.n_st) if plan.finishes(t, inv) and (
        (sum(s[u] for u in range(plan.group_of(t)[0], plan.group_of(t)[0] + plan.group_of(t)[1])) if (plan.style == "r" and plan.radices[t] == 2) else s[t]) > 0
        or plan.radices[t] == 3))
    c["redondeos FFT"] = rnd(s_f, False) + len(nontriv)
    c["redondeos IFFT"] = rnd(s_i, True) + len(nontriv)
    c["fronteras no triviales"] = len(nontriv)
    return c


# --------------------------------------------------------------------------
# Recursos (modelo de utils_09c.cd_count_decomp generalizado)
# --------------------------------------------------------------------------
def fifo_list(plan: Plan, Pf: int, W_d: int) -> list[dict]:
    """Retardos entre ciclos por transformada: capas con d ≥ P_FFT; 2·(r − 1)·d muestras (modelo de E9: 2·d para radix-2)."""
    out = []
    for t, (r, d) in enumerate(zip(plan.radices, plan.dist)):
        if d >= Pf:
            words = 2 * (r - 1) * d
            out.append({"etapa": t, "radix": r, "d": d, "muestras": words, "ciclos": words // Pf, "bits": words * 2 * W_d})
    return out


def cd_count_mixed(P: int, W_d: int, W_c: int, plan: Plan, V: int, n_pol: int = 2, w8mux_reg: bool = True,
                   r_reg: bool = False) -> ub.CdCount:
    """Conteo de la CD (overlap-save) con el plan; mismos costos por pieza que ``utils_09c.cd_count_decomp``.

    n_pol: polarizaciones (2 en el emulador; 1 para comparar con CDC). Piezas nuevas (sin caracterizar):
    mariposa radix-3 (sumadores y ×√3/2 en CSD) y la ROM de los rotadores variables con más de 64 valores.
    r_reg (D2.13): mariposas de r entradas con un registro entre capas (el que pide la radix-4 a 375 MHz si
    no cierra en un ciclo); agrega la fila "registros internos de las mariposas de r entradas".
    """
    L = plan.L
    M = L - V
    assert M % P == 0 and L % (M // P) == 0, (P, L, V)
    Pf = L // (M // P)
    C = L // Pf
    nT = 2 * n_pol
    rows = []
    # mariposas radix-2: 2·Pf sumadores por capa; FF: un registro por mariposa (por capa con style "2", por grupo con "r").
    # D2.13: con style "r", las mariposas de r > 2 entradas van en su propia fila (se calibran con la radix-4 medida)
    lut_b = ff_b = lut_r = ff_r = 0
    for s, b in plan.spans:
        if plan.radices[s] == 3:
            continue
        if plan.style == "2" or b == 1:
            lut_b += b * 2 * Pf * (W_d + 1)
            ff_b += b * Pf * 2 * W_d
        else:
            lut_r += sum(2 * Pf * (W_d + 1 + m) for m in range(b))
            ff_r += Pf * 2 * W_d
    n2 = sum(r == 2 for r in plan.radices)
    if lut_b:
        rows.append({"componente": "sumadores de mariposa", "LUT": nT * lut_b, "FF": nT * ff_b, "DSP": 0,
                     "nota": f"{n2} capas radix-2, 2·{Pf} sumadores reales por capa"})
    if lut_r:
        rows.append({"componente": "sumadores de mariposa (r entradas)", "LUT": nT * lut_r, "FF": nT * ff_r, "DSP": 0,
                     "nota": "mariposas de r entradas: capas exactas y un registro por grupo"})
    if plan.style == "r" and r_reg:
        ff_i = sum(2 * Pf * (W_d + 1 + m) for s, b in plan.spans if plan.radices[s] == 2 for m in range(b - 1))
        rows.append({"componente": "registros internos de las mariposas de r entradas", "LUT": 0, "FF": nT * ff_i, "DSP": 0,
                     "nota": "un registro entre capas dentro de cada mariposa (D2.13)"})
    # mariposas radix-3 (sin caracterizar): una por carril (usada 1 de cada 3 ciclos), 12 sumadores y ×√3/2 en dos componentes
    n3 = sum(r == 3 for r in plan.radices)
    if n3:
        wr3 = int(to_int(np.array([np.sqrt(3) / 2]), W_c, 1, rounding="half_up")[0])
        Wp = W_d + W_c - 1
        rows.append({"componente": "mariposas radix-3: sumadores (sin caracterizar)", "LUT": nT * n3 * Pf * 12 * (W_d + 2),
                     "FF": nT * n3 * Pf * 3 * 2 * W_d, "DSP": 0, "nota": f"{Pf} mariposas por transformada (una por carril)"})
        rows.append({"componente": "mariposas radix-3: ×√3/2 (sin caracterizar)", "LUT": nT * n3 * Pf * 2 * (len(ub.csd(wr3)) - 1) * Wp,
                     "FF": 0, "DSP": 0, "nota": f"CSD de {wr3}: {len(ub.csd(wr3))} dígitos"})
    # rotadores
    wr, _ = twiddle_table(W_c)
    Wp = W_d + W_c - 1
    a8 = max(len(ub.csd(int(wr[512]))) - 1, 0)
    w8_lut = 2 * (W_d + 1) + 2 * a8 * Wp
    rom_lut = 2 * W_c * math.ceil(C / 64)
    acc = {k: {"LUT": 0, "FF": 0, "DSP": 0, "n": 0} for k in ("gen", "gen_mux", "var", "w8", "w8_mux", "var_w8", "triv_mux")}
    tab = lane_table(plan, Pf)
    inn = internal_rotators(plan, Pf)
    for r in tab:
        k = r["clase"]
        if k == "gen":
            acc[k]["DSP"] += 3
        elif k in ("gen_mux", "var"):
            acc[k]["DSP"] += 3
            acc[k]["LUT"] += rom_lut
        elif k == "w8":
            acc[k]["LUT"] += w8_lut
            acc[k]["FF"] += 2 * W_d
        elif k in ("w8_mux", "var_w8"):
            acc[k]["LUT"] += w8_lut + 2 * W_d
            acc[k]["FF"] += 2 * W_d + (ub.w8mux_reg_ff(W_d, W_c) if w8mux_reg else 0)
        elif k == "triv_mux":
            acc[k]["LUT"] += 2 * W_d
        else:
            continue
        acc[k]["n"] += 1
    acc["w8"]["LUT"] += inn["w8"] * w8_lut
    acc["w8"]["FF"] += inn["w8"] * 2 * W_d
    acc["w8"]["n"] += inn["w8"]
    acc["gen"]["DSP"] += inn["gen"] * 3
    acc["gen"]["n"] += inn["gen"]
    names = {"gen": "rotadores constantes generales (en DSP)",
             "gen_mux": "rotadores generales con mux contra 1 o trivial (3 DSP + mux de coeficiente)",
             "var": "rotadores variables (3 DSP)", "w8": "rotadores W8", "w8_mux": "W8 alternantes (W8 + mux de signo)",
             "var_w8": "W8 variables (W8 + mux)", "triv_mux": "triviales alternantes (mux)"}
    for k, name in names.items():
        a = acc[k]
        note = f"{a['n']} por transformada"
        if k == "var":
            note += f"; ROM de {C} palabras por carril" + (" (> 64: sin caracterizar)" if C > 64 else "")
        rows.append({"componente": name, "LUT": nT * a["LUT"], "FF": nT * a["FF"], "DSP": nT * a["DSP"], "nota": note})
    rows.append({"componente": "×H̄ (multiplicador complejo, 3 DSP)", "LUT": 0, "FF": 0, "DSP": n_pol * Pf * 3,
                 "nota": f"{Pf} por polarización"})
    fifos = fifo_list(plan, Pf, W_d)
    rows.append({"componente": "retardos entre ciclos (primeras etapas)", "LUT": 0, "FF": nT * sum(f["bits"] for f in fifos), "DSP": 0,
                 "nota": f"capas con d >= {Pf}: d = {[f['d'] for f in fifos]}"})
    lin, fin, lout, fout, lam_i, lam_o = ub.reorder_cost(P, Pf, L, V)
    rows.append({"componente": f"reordenamiento de entrada (incluye solapamiento de {V})", "LUT": n_pol * lin, "FF": n_pol * fin,
                 "DSP": 0, "nota": "mux por bit, entrada Q1.15 compleja"})
    rows.append({"componente": "reordenamiento de salida", "LUT": n_pol * lout, "FF": n_pol * fout, "DSP": 0, "nota": ""})
    # latencia (como utils_09c): 1 por mariposa (2 la radix-3); 4 por frontera con DSP; 1 por frontera con W8
    lat_st = 0
    for t in range(plan.n_st):
        if plan.finishes(t, False):
            lat_st += 2 if plan.radices[t] == 3 else 1
        ks = {r["clase"] for r in tab if r["frontera"] == t}
        if plan.internal(t):
            lat_st += 1 if any(uc._vclass(int(e), L) == "w8" for e in exponents(plan)[t]) else 0
        else:
            lat_st += 4 if ks & {"gen", "gen_mux", "var"} else (1 if ks & {"w8", "w8_mux", "var_w8"} else 0)
    cross = sum((r - 1) * d // Pf for r, d in zip(plan.radices, plan.dist) if d >= Pf)
    lat = lam_i + 2 * (lat_st + cross) + 4 + lam_o
    mem = {"H̄ doble buffer": ub.mem_options(Pf * 2 * ub.W_H, 2 * C)}
    depth = lat + math.ceil((V // 2) / P)
    mem["bypass"] = ub.mem_options(P * 2 * n_pol * 16, depth)
    mem["bypass_depth"] = depth
    cnt = ub.CdCount(P, W_d, W_c, rows, mem, lat)
    cnt.Pf, cnt.C, cnt.fifos = Pf, C, fifos
    return cnt


KCOMP = dict(uc.KCOMP)
KCOMP.update({"mariposas radix-3: sumadores (sin caracterizar)": "bfly", "mariposas radix-3: ×√3/2 (sin caracterizar)": "rot",
              "sumadores de mariposa (r entradas)": "bfly r4"})  # D2.13: K["bfly r4"] (si no está, K["bfly"])
ROM_ROWS = ("rotadores variables (3 DSP)",)  # D2.13: los generales con mux (2 coeficientes) siguen con el conteo


def totals(c: ub.CdCount, K: dict, ROTDSP: dict, ROTVAR=None) -> dict:
    """Totales calibrados (``utils_09c.calibrated``) más BRAM36 y URAM de las memorias.

    ROTVAR (D2.13): función C -> {"LUT", "FF", "DSP"} con el costo medido de un rotador variable con ROM de
    C palabras (incluye sus registros); si se da, reemplaza el conteo de la fila de rotadores variables.
    """
    lut = ff = dsp = 0.0
    for r in c.rows:
        if r["componente"].endswith("(en DSP)") or (ROTVAR is not None and r["componente"] in ROM_ROWS):
            n_rot = r["DSP"] // 3
            pc = ROTDSP if r["componente"].endswith("(en DSP)") else ROTVAR(c.C)
            lut += n_rot * pc["LUT"]; ff += n_rot * pc["FF"]; dsp += n_rot * pc["DSP"]
            continue
        k = KCOMP.get(r["componente"])
        kl = (K.get(k, K.get("bfly", 1.0)) if k == "bfly r4" else K.get(k, K.get("w8", 1.0) if k.startswith("w8") else 1.0)) if k else 1.0
        lut += r["LUT"] * kl
        ff += r["FF"] * K["ff"]
        dsp += r["DSP"] * K["dsp"]
    bram = uram = 0
    for name in ("H̄ doble buffer", "bypass"):
        opts = c.mem[name]
        best = ub.best_mem(opts)
        if best in ("SRL (LUT)", "LUTRAM (LUT)"):
            lut += opts[best]
        elif best == "FF":
            ff += opts[best]
        elif best == "BRAM36":
            bram += opts[best]
        else:
            uram += opts[best]
    return {"LUT": lut, "FF": ff, "DSP": dsp, "BRAM36": bram, "URAM": uram}


def isi_one_pol(o: dict) -> dict:
    """La ISI de una sola polarización (2 canales reales): la mitad de la de 4 canales."""
    return {k: o[k] / 2 for k in ("DSP", "LUT", "FF")} | {"BRAM36": 0, "URAM": 0}


# --------------------------------------------------------------------------
# E18: sobremuestreo
# --------------------------------------------------------------------------
RS = u9.RS
SPS18 = (Fraction(6, 5), Fraction(3, 2), 2, 4)
SPS_REF = 4


def sps_label(s) -> str:
    return f"{float(s):g}".replace(".", ",")


def rrc_spectrum(f: np.ndarray, beta: float = 0.1) -> np.ndarray:
    """|G(f)| del RRC continuo (G(0) = 1), f en Hz; cero fuera de (1 + β)·Rs/2."""
    a = np.abs(f) / RS
    lo, hi = (1 - beta) / 2, (1 + beta) / 2
    g = np.zeros_like(a)
    g[a <= lo] = 1.0
    m = (a > lo) & (a < hi)
    g[m] = np.sqrt(0.5 * (1 + np.cos(np.pi / beta * (a[m] - lo))))
    return g


def ideal_signal(symbols: np.ndarray, sps) -> np.ndarray:
    """Muestras a sps·Rs de la señal periódica s(t) = Σ a_k g(t − kT) con g el RRC ideal (limitada en banda a 0,55·Rs).

    s = IFFT(n · A[m mod n_sym] · G(f_m) / n_sym): las muestras de la misma señal continua a cualquier sps
    con fs > 1,1·Rs (sin normalizar: la potencia no depende de sps).
    """
    n_sym = symbols.size
    n = Fraction(n_sym) * Fraction(sps)
    assert n.denominator == 1, (n_sym, sps)
    n = int(n)
    fs = float(Fraction(RS) * Fraction(sps))
    m = np.rint(np.fft.fftfreq(n, 1 / n)).astype(np.int64)  # índice de armónico, con signo
    A = np.fft.fft(symbols)
    S = A[m % n_sym] * rrc_spectrum(m * RS / n_sym) / n_sym
    return np.fft.ifft(n * S), fs


def H_isi(f: np.ndarray, kind: str, m, B_rel: float) -> np.ndarray:
    """Respuesta del prototipo sin truncar (gaussiano o analógico), sin pre-retardo."""
    B = B_rel * RS
    if kind == "gaussian":
        return np.exp(-np.log(2) / 2 * f**2 / B**2)
    from emulador.isi.profiles import analog_prototype
    b, a = analog_prototype(kind, B, m)
    _, H = signal.freqs(b, a, worN=2 * np.pi * f)
    return H


def apply_effect(x: np.ndarray, fs: float, eff: tuple, pad: int = 0) -> np.ndarray:
    """Efecto ideal en frecuencia sobre toda la señal (circular; pad ceros por lado para la señal no periódica)."""
    xp = np.pad(x, (pad, pad))
    n = xp.size
    f = np.fft.fftfreq(n, 1 / fs)
    if eff[0] == "cd":
        H = cd_transfer(n, fs, D_si(u9.D_PS), u9.LAM, u9.z_m(eff[1]))
    elif eff[0] == "isi":
        H = H_isi(f, *eff[1:])
    else:
        H = np.ones(n)
    y = np.fft.ifft(np.fft.fft(xp) * H)
    return y[pad : pad + x.size] if pad else y


def fft_resample(x: np.ndarray, n_out: int) -> np.ndarray:
    """Interpolación ideal de una señal periódica limitada en banda (ceros en la FFT; sin componente en Nyquist)."""
    n = x.size
    X = np.fft.fft(x)
    Y = np.zeros(n_out, complex)
    h = (n + 1) // 2
    Y[:h] = X[:h]
    Y[n_out - (n - h):] = X[h:]
    return np.fft.ifft(Y) * n_out / n


def poly_to(x: np.ndarray, sps, sps_out: int = SPS_REF) -> np.ndarray:
    """resample_poly de sps a sps_out (factor racional)."""
    r = Fraction(sps_out) / Fraction(sps)
    return x if r == 1 else resample_poly(x, r.numerator, r.denominator)


def effect_name(eff) -> str:
    if eff[0] == "cd":
        return f"CD {eff[1]} ps/nm"
    if eff[0] == "isi":
        return f"ISI {u8.profile_name(eff[1], eff[2])}, B = {eff[3]:g}·Rs".replace(".", ",")
    return "sin efecto"
