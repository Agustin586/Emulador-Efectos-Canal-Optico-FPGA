"""Utilidades del notebook 12_anchos_fusion (tarea D3.5).

Anchos de palabra del bloque fusionado CD + ISI (H̄ = H_CD · H_ISI) en punto fijo.

NO es parte del núcleo ni lo modifica. Arma el overlap-save bit a bit con las piezas de
``emulador_fixed.cd_fft`` (``_transform`` y ``_IntArith``: mismas etapas, redondeos, escalado y
saturación) y agrega lo que ``cd_overlap_save_fixed`` no admite:
  - el formato de H̄ con bits enteros como parámetro, ``<W_h, I_h>`` (el núcleo fija I_h = 1);
  - W_d < 17 con entrada Q1.15: un redondeo ``AC_RND_CONV`` más, a la entrada;
  - contadores de saturación de las tablas de H̄ y de twiddles (el núcleo satura sin contarlas).
Con ``<18, 1>`` y W_d >= 17 da los mismos enteros que el núcleo (``tests/test_d35_utils12.py``).

La radix-4 4·4·4·2 usa ``utils_09d`` (modelo de estudio, no está en ``emulador-fixed``).
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from pathlib import Path
from unittest import mock

import numpy as np

import utils_09 as u9
import utils_09b as ub
import utils_09d as ud
import utils_10 as u
import utils_11 as w
from emulador.quantization import to_int
from emulador_fixed.cd_fft import (L_MAX, CdFixedConfig, _FloatArith, _IntArith, _transform, bitrev, fft_stages,
                                   scaling_default, twiddle_exponents, twiddle_table)
from emulador_fixed.integer import round_shift, saturate_int

OUT = Path(__file__).resolve().parents[1] / "resultados" / "12_anchos_fusion"
L, V = 128, 32
M = L - V
EDGE = 1024  # muestras que se descartan por borde al medir
WIDE_D, WIDE_C = 32, 30  # "el resto en flotante": error < −140 dB, con la misma aritmética entera
SEED_SHIFTS = (0, 2047, 4094)  # bits que se corren las 4 PRBS15 (como E5 del notebook 09)
RADIX4 = "radix-4 (4·4·4·2)"


# --------------------------------------------------------------------------
# Formatos
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class Fmt:
    """Anchos del bloque. ``comp``: cómo se compensa H̄ en Q1 (solo sección 2).

    "" = H̄ tal cual, en <W_h, I_h>. Con H̄/2 en <W_h, 1>: "prod" (×2 en el redondeo del producto),
    "ifft" (un desplazamiento menos en la primera etapa de la IFFT) o "out" (×2 a la salida).
    "mul": H̄/g en <W_h, 1> con g = máx. componente
    (apenas más, para que el máximo no caiga en +1), y ×g a la salida con un multiplicador <18, 2>.
    """

    W_d: int = 17
    W_c: int = 12
    W_h: int = 18
    I_h: int = 2
    W_in: int = 16
    W_out: int = 16
    comp: str = ""


BASE = Fmt()
WIDE = Fmt(W_d=WIDE_D, W_c=WIDE_C, W_h=WIDE_C, W_out=31)
NODES = ("entrada", "tabla de twiddles", "FFT", "tabla de H̄", "×H̄", "IFFT", "salida")


def table_sat(x: np.ndarray, W: int, I: int) -> np.ndarray:
    """Por entrada compleja: cuántas componentes saturan al redondear a <W, I> (``AC_RND``)."""
    a, b = to_int(x, W, I, rounding="half_up"), to_int(x, W + 8, I + 8, rounding="half_up")  # mismo paso, sin saturar
    return (a[0] != b[0]).astype(int) + (a[1] != b[1]).astype(int)


def twiddles_used() -> np.ndarray:
    """Índices de la tabla W_4096^m que leen las rotaciones no triviales con L = 128."""
    idx = set()
    for st in fft_stages(L):
        e = twiddle_exponents(st, L)
        if e is not None:
            e = e[(e >= 0) & (e % (st.M // 4) != 0)]
            idx |= set((e * (L_MAX // st.M)).tolist())
    return np.array(sorted(idx))


def twiddle_sats(W_c: int) -> tuple[int, int]:
    """(componentes saturadas que se usan, componentes saturadas que no se usan: el +1 y sus vecinos)."""
    s = table_sat(np.exp(-2j * np.pi * np.arange(L_MAX) / L_MAX), W_c, 1)
    used = int(s[twiddles_used()].sum())
    return used, int(s.sum()) - used


# --------------------------------------------------------------------------
# Señales y casos
# --------------------------------------------------------------------------
def signals(shifts=SEED_SHIFTS) -> tuple[np.ndarray, list[str]]:
    """Señal común (DP-16QAM, RRC 0,1, 60 GBd, 1,2 sps, RMS 0,20), X e Y por semilla: (2·S, n) y sus nombres."""
    xs, names = [], []
    for i, s in enumerate(shifts, 1):
        c = u9.signal_run(s)["channels"]
        xs += [c[0] + 1j * c[1], c[2] + 1j * c[3]]
        names += [f"X, semilla {i}", f"Y, semilla {i}"]
    return np.array(xs), names


@dataclass(frozen=True)
class Case:
    """Un perfil de ISI (None: sin ISI) y una CD, con su H̄ fusionado (``utils_11.hbar_fused``)."""

    kind: str | None
    B: float | None
    cd_name: str
    cd_eff: float
    cd: object
    H: np.ndarray

    @property
    def isi(self) -> str:
        return "sin ISI" if self.kind is None else f"{w.NAMES[self.kind]}, B = {self.B:g}".replace(".", ",")

    @property
    def name(self) -> str:
        return f"{self.isi}; {self.cd_name}".replace("0.", "0,").replace("3.5", "3,5")


def isi_profiles() -> dict:
    return {None: None} | {(k, B): w.make_isi(k, B) for k in w.PROFILES for B in w.B_RELS}


def make_cases(cds, profiles: dict) -> list[Case]:
    out = []
    for key, p in profiles.items():
        for c in cds:
            out.append(Case(*(key or (None, None)), c.name, c.cd_eff, c, w.hbar_fused(L, V, c, p)))
    return out


# --------------------------------------------------------------------------
# Overlap-save bit a bit
# --------------------------------------------------------------------------
class Sim:
    """Banco de prueba: señales fijas, FFT directa cacheada por formato (no depende de H̄).

    La referencia es el mismo overlap-save en flotante con la entrada ya en Q1.15 (``ref``);
    ``ref_raw``, con la entrada sin cuantizar.
    """

    def __init__(self, x: np.ndarray, names=None):
        self.x = np.atleast_2d(np.asarray(x, complex))
        self.names = names or [str(i) for i in range(len(self.x))]
        self.n = self.x.shape[1]
        self.nb = -(-(self.n + V // 2) // M)  # V/2 ceros al final: salen las últimas muestras
        self._fwd = {}
        kr, ki = to_int(self.x, 16, 1)
        self.xq = (kr + 1j * ki) * 2.0**-15
        self.Fq, self.Fr = np.fft.fft(self.frames(self.xq)), np.fft.fft(self.frames(self.x))

    def frames(self, a: np.ndarray) -> np.ndarray:
        p = np.pad(a, [(0, 0), (V, self.nb * M - self.n)])
        return p[:, np.arange(self.nb)[:, None] * M + np.arange(L)]

    def join(self, z: np.ndarray) -> np.ndarray:
        """Descarta el solapamiento, une y quita el retardo V/2."""
        return z[..., V:].reshape(z.shape[0], -1)[:, V // 2 : V // 2 + self.n]

    def ref(self, H, raw=False):
        return self.join(np.fft.ifft((self.Fr if raw else self.Fq) * H))

    # --- cadena entera
    def _arith(self, f: Fmt, plan):
        # W_in = 8: solo para pasar la validación W_d − 2 >= W_in − 1 del núcleo; la entrada la hace ``forward``
        cfg = CdFixedConfig(W_in=8, W_d=f.W_d, W_t=f.W_c, W_h=f.W_h)
        return _IntArith(cfg) if plan is None else ud.IntArith(cfg, L)

    def _tr(self, z, ar, s, inverse, plan):
        if plan is None:
            return _transform(z, L, ar, s, inverse=inverse)
        return ud.transform(z, plan, ar, s, inverse=inverse)

    def forward(self, f: Fmt, plan=None):
        """Entrada y FFT DIF: (z, saturaciones de la entrada, de la FFT)."""
        key = (f.W_d, f.W_c, f.W_in, None if plan is None else plan.groups + (plan.style,))
        if key not in self._fwd:
            k, kk = to_int(self.x, f.W_in, 1), to_int(self.x, f.W_in + 8, 9)
            n_in = sum(int(np.count_nonzero(a != b)) for a, b in zip(k, kk))
            sh = (f.W_d - 2) - (f.W_in - 1)
            z = []
            for c in k:
                c = self.frames(c)
                c, m = saturate_int(c << sh if sh >= 0 else round_shift(c, -sh, "half_even"), f.W_d)
                n_in += m
                z.append(c)
            ar = self._arith(f, plan)
            s_f = scaling_default(L)[0] if plan is None else ud.shifts(plan)[0]
            z = self._tr(tuple(z), ar, s_f, False, plan)
            if len(self._fwd) > 3:  # no acumular: cada espectro ocupa ~12 MB
                self._fwd.clear()
            self._fwd[key] = (z, n_in, ar.saturations)
        return self._fwd[key]

    def run(self, H: np.ndarray, f: Fmt = BASE, plan=None):
        """(y a la salida <W_out, 1>, y interna en <W_d, 2>, saturaciones por nodo)."""
        z, n_in, n_fft = self.forward(f, plan)
        ar = self._arith(f, plan)
        g = {"": 1.0, "mul": comp_max(np.asarray(H)) / (1 - 2.0**-17)}.get(f.comp, 2.0)
        I_h = 1 if f.comp else f.I_h
        Hp = np.asarray(H, complex)[bitrev(L) if plan is None else ud.out_map(plan)] / g
        hr, hi = to_int(Hp, f.W_h, I_h, rounding="half_up")
        F = f.W_h - I_h - (1 if f.comp == "prod" else 0)
        a, b = z
        re, im = a * hr - b * hi, a * hi + b * hr
        z = (ar._sat(round_shift(re, F, "half_up")), ar._sat(round_shift(im, F, "half_up")))
        n_h = ar.saturations
        s_i = list(scaling_default(L)[1] if plan is None else ud.shifts(plan)[1])
        if f.comp == "ifft":
            k = max(i for i, s in enumerate(s_i) if s)  # la IFFT recorre las etapas al revés: la primera que desplaza
            s_i[k] -= 1
        z = self._tr(z, ar, tuple(s_i), True, plan)
        n_i = ar.saturations - n_h
        Fd, Fo, n_o = f.W_d - 2, f.W_out - 1, 0
        out, inn = [], []
        gk = int(round(g * 2**16))  # ganancia de salida en <18, 2> (solo comp = "mul")
        for c in z:
            c = self.join(c)
            inn.append(c)
            if f.comp == "mul":
                c, sh = c * gk, Fd + 16 - Fo
            else:
                sh = Fd - Fo - (1 if f.comp == "out" else 0)
            c, m = saturate_int(round_shift(c, sh, "half_even") if sh >= 0 else c << -sh, f.W_out)
            n_o += m
            out.append(c)
        gi = g if f.comp in ("out", "mul") else 1.0
        y = (out[0] + 1j * out[1]) * 2.0**-Fo
        yi = (inn[0] + 1j * inn[1]) * 2.0**-Fd * gi
        sat = dict(zip(NODES, (n_in, twiddle_sats(f.W_c)[0], n_fft, int(table_sat(Hp, f.W_h, I_h).sum()), n_h, n_i, n_o)))
        return y, yi, sat

    def measure(self, case: Case, f: Fmt = BASE, plan=None) -> dict:
        """SQNR del caso (peor señal): a la salida, interna y contra la entrada sin cuantizar; saturaciones."""
        y, yi, sat = self.run(case.H, f, plan)
        sl = slice(EDGE, self.n - EDGE)
        r, rr = self.ref(case.H), self.ref(case.H, raw=True)
        s = [[ub.sqnr_db(a[k, sl], b[k, sl]) for k in range(len(y))] for a, b in ((y, r), (yi, r), (y, rr))]
        k = int(np.argmin(s[0]))
        return {"caso": case.name, "señal": self.names[k], "SQNR": s[0][k], "interna": min(s[1]), "sin cuantizar": min(s[2]),
                "sat": sat, "n_sat": sum(sat.values()), "case": case}


def sweep(sim: Sim, cases, f: Fmt = BASE, plan=None, workers: int = 12) -> list[dict]:
    """``measure`` en todos los casos (hilos: numpy libera el GIL)."""
    sim.forward(f, plan)
    with ThreadPoolExecutor(workers) as ex:
        return list(ex.map(lambda c: sim.measure(c, f, plan), cases))


def worst(rows: list[dict]) -> dict:
    """El caso de menor SQNR, con las saturaciones sumadas de todos los casos."""
    r = dict(min(rows, key=lambda q: q["SQNR"]))
    r["sat"] = {k: (max if k == "tabla de twiddles" else sum)(q["sat"][k] for q in rows) for k in NODES}
    r["n_sat"] = sum(r["sat"].values())
    return r


def sat_text(sat: dict) -> str:
    t = ", ".join(f"{k}: {v}" for k, v in sat.items() if v)
    return t or "0"


# --------------------------------------------------------------------------
# Rango de cada nodo (flotante, con el escalado del hardware)
# --------------------------------------------------------------------------
class _RangeArith(_FloatArith):
    """``_FloatArith`` que anota máximo y RMS por componente después de cada mariposa y de cada rotador."""

    def __init__(self, tag):
        super().__init__()
        self.tag, self.k, self.log = tag, 0, []

    def _add(self, name, z):
        self.log.append((name, comp_max(z), comp_rms(z)))

    def bfly(self, z, d, s):
        z = _FloatArith.bfly(z, d, s)
        self.k += 1
        self._add(f"{self.tag} {self.k}: mariposa", z)
        return z

    def rotate(self, z, e, M_, conj):
        z = _FloatArith.rotate(z, e, M_, conj)
        if not np.any((e > 0) & (e % (M_ // 4) != 0)):
            return z  # solo ±1 y ±j: no hay multiplicador
        k = self.k + 1 if conj else self.k  # en la IFFT el rotador va antes de la mariposa
        self._add(f"{self.tag} {k}: rotador", z)
        return z


def comp_max(z) -> float:
    return float(max(np.abs(z.real).max(), np.abs(z.imag).max()))


def comp_rms(z) -> float:
    return float(np.sqrt(np.mean(z.real**2 + z.imag**2) / 2))


def node_ranges(sim: Sim, case: Case, fwd=None):
    """[(nodo, máx. por componente, RMS por componente)] y la FFT directa, para reutilizarla."""
    s_f, s_i = scaling_default(L)
    if fwd is None:
        a = _RangeArith("FFT")
        fr = sim.frames(sim.xq)
        fwd = (_transform(fr, L, a, s_f, inverse=False), [("entrada", comp_max(sim.xq), comp_rms(sim.xq))] + a.log)
    z = fwd[0] * case.H[bitrev(L)]
    b = _RangeArith("IFFT")
    y = sim.join(_transform(z, L, b, s_i, inverse=True))
    h = [("H̄", comp_max(case.H), comp_rms(case.H))]
    return fwd[1] + h + [("×H̄", comp_max(z), comp_rms(z))] + b.log + [("salida", comp_max(y), comp_rms(y))], fwd


def int_bits(mx: float) -> int:
    """Bits enteros I (signo incluido) para que ±mx entre en [−2^(I−1), 2^(I−1))."""
    return max(1, int(np.floor(np.log2(mx))) + 2)


# --------------------------------------------------------------------------
# EVM del error de punto fijo
# --------------------------------------------------------------------------
def evm_fixed(case: Case, f: Fmt = BASE) -> dict:
    """EVM (%) en flotante y en fijo compensando solo la CD, y la del error fijo − flotante en los símbolos.

    Peor de las dos señales de ``utils_10.evm_signals`` (8192 símbolos), con RMS 0,20.
    """
    out = []
    for sig in u.evm_signals():
        sim = Sim(u.to_rms(np.asarray(sig.samples, complex), 0.20))
        y, _, _ = sim.run(case.H, f)
        r = sim.ref(case.H)
        a, b = w.rx_symbols(sig, r[0], case.cd), w.rx_symbols(sig, y[0], case.cd)
        out.append({"EVM flotante %": w.evm(sig, r[0], case.cd), "EVM fijo %": w.evm(sig, y[0], case.cd),
                    "EVM del error %": float(100 * np.sqrt(np.mean(np.abs(b - a) ** 2) / np.mean(np.abs(a) ** 2))),
                    "símbolos": (a, b)})
    return max(out, key=lambda q: q["EVM del error %"])


# --------------------------------------------------------------------------
# Costo (conteo D2.9, calibración D2.10 / D2.13; sin síntesis nueva)
# --------------------------------------------------------------------------
GROUPS = {"mariposas radix-2²": "mariposas", "rotadores constantes en DSP": "rotadores constantes",
          "rotadores variables con ROM de 8 palabras": "rotadores variables (ROM)", "W8 constantes en LUT": "W8 en LUT",
          "W8 variables en LUT (W8 + mux, con registro)": "W8 en LUT", "triviales alternantes (mux de ±j)": "triviales (mux)",
          "×H̄ (multiplicador complejo)": "×H̄", "FIFO entre ciclos (etapas con d ≥ 16)": "FIFO"}
GROUP_ORDER = ("mariposas", "rotadores variables (ROM)", "rotadores constantes", "W8 en LUT", "triviales (mux)", "×H̄", "FIFO",
               "resto (reordenamientos, memoria de H̄, bypass)")
KEYS = ("DSP", "LUT", "FF")


def cost(W_d: int, W_c: int, cal: dict) -> tuple[dict, dict]:
    """(costo por grupo, total) de la CD + ISI fusionada, con el desglose de E21 (``utils_10.breakdown_cd``).

    Con (17, 12) es E21 (492 / 28 251 / 50 758). Para otros anchos es una **estimación por conteo** con los
    mismos factores de calibración; la ROM medida a 13 bits se escala por (W_c + 1)/13.
    """
    k = (W_c + 1) / 13
    rv = lambda C: {q: v * (1 if q == "DSP" else k) for q, v in cal["ROTVAR"](C).items()}
    with mock.patch.multiple(u, W_D=W_d, W_C=W_c):
        rows, tot = u.breakdown_cd({**cal, "ROTVAR": rv})
    g = {n: dict.fromkeys(KEYS, 0.0) for n in GROUP_ORDER}
    for r in rows:
        for q in KEYS:
            g[GROUPS.get(r["pieza"], GROUP_ORDER[-1])][q] += r[q]
    return g, tot


def input_round_lut(W_d: int) -> int:
    """Cota de LUT del redondeo de la entrada (W_d < 17): un incrementador de W_d − 1 bits por canal real (48 por ciclo)."""
    return 48 * (W_d - 1) if W_d < 17 else 0


def fits_3dsp(W_data: int, W_coef: int) -> str:
    """Cómo entra (a + jb)(c + js) con 3 productos en 3 DSP48E2 (27 × 18, pre-sumador de 27 bits); "" si no entra.

    Productos: c·(a + b), a·(s − c), b·(c + s); las sumas tienen un bit más.
      - "coef. en B": a + b en el pre-sumador; s − c y c + s precalculados (W_coef + 1 <= 18).
      - "datos en B": a y b en el puerto de 18; s − c y c + s en el pre-sumador; c en el de 18.
    """
    if W_data + 1 <= 27 and W_coef + 1 <= 18:
        return "coef. en B"
    if W_data <= 18 and W_coef <= 18:
        return "datos en B"
    return ""


# --------------------------------------------------------------------------
# Salidas
# --------------------------------------------------------------------------
def save_fig(fig, name: str, sub: str = "", dpi: int = 130) -> Path:
    d = OUT / "fig" / sub
    d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"{name}.png", dpi=dpi)
    fig.savefig(d / f"{name}.svg", metadata={"Date": None})
    return d / f"{name}.png"


def save_csv(rows: list[dict], name: str) -> Path:
    with mock.patch.object(w, "OUT", OUT):
        return w.save_csv(rows, name)


def save_meta(meta: dict) -> None:
    with mock.patch.object(w, "OUT", OUT):
        w.save_meta(meta)
