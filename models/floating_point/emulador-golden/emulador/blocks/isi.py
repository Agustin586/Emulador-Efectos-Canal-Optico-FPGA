"""Bloque 01 - ISI genérica (Nivel 1)

En simple: la energía de cada símbolo se "chorrea" sobre los vecinos, como si el
canal tuviera memoria. Se modela con un filtro FIR de respuesta configurable.

Modelo:  y[n] = sum_{k=0}^{K-1} h[k] * x[n-k]   (taps a f_s)

Propuesta de hardware (decisiones 6 y 38; D3.0b): **4 FIR reales** (XI, XQ, YI,
YQ), así que h es real: con h real el FIR complejo de cada polarización son 2
FIR reales. **K = 12**, perfiles gaussiano, Bessel y Butterworth con **m = 4**,
**B de 0,3 a 0,5·Rs** (0,4 por defecto) y diseño por el **criterio (e)**
(mínimos cuadrados en frecuencia pesados por |H_RRC|², ``isi.design_e``).

Modos (``mode``):
  "hardware" (por defecto): lo que admite el FIR del hardware. Perfiles
      "gaussian", "bessel" y "butter" con 1,2 sps, K = 12, m = 4 y 0,3 <= B_rel <= 0,5
      (B >= 0,6·Rs no se puede representar a 1,2 sps: notebook 09, E18). Con
      "taps", "echo" o "measured" solo se aceptan h reales de hasta 12
      coeficientes (el bypass por defecto, [1], es uno). **Si h es complejo, lanza
      ValueError:** el FIR de hardware solo admite h real; esos perfiles se aplican
      en frecuencia (fusión con la CD, H̄ = H_CD · H_ISI, sin costo extra).
  "explore": exploración en flotante, sin esos límites (K hasta 32, cualquier m
      y B > 0, h complejo).

Parámetros:
  profile    : de dónde salen los taps (``emulador/isi/profiles.py``):
                 "gaussian" : pasa-bajos gaussiano con -3 dB en B = B_rel·Rs;
                 "bessel"   : Bessel de orden ``order`` con -3 dB en B (fase casi
                              lineal);
                 "butter"   : Butterworth de orden ``order``;
                 "taps"     : ``taps`` tal cual (por defecto, [1]: sin distorsión);
               fuera de la propuesta de hardware (exploración; h complejo):
                 "echo"     : camino principal + ``echoes``;
                 "measured" : respuesta medida ``H_measured``.
  design     : diseño de gaussian, bessel y butter: "e" (por defecto, criterio
               (e), h tal cual sale del ajuste) o "sampling" (muestreo en
               frecuencia y truncado, el diseño anterior; energía unitaria).
  mode       : "hardware" (por defecto) o "explore".
  taps       : coeficientes h[k] (profile="taps").
  Rs         : tasa de símbolos [Bd]; con sps da fs = Rs·sps. Por defecto 60 GBd.
  sps        : muestras por símbolo. Por defecto 6/5 = 1,2 (escenario de la decisión 38).
               En modo hardware, los perfiles diseñados desde B (gaussian, bessel,
               butter) exigen 1,2 sps (D3.0c): a 2 sps la banda de la señal,
               |f| <= (1 + β)·Rs/2, cubre solo el 55 % hasta Nyquist y el criterio (e)
               deja la ganancia fuera de banda sin controlar.
  rolloff    : roll-off del RRC del escenario (peso del criterio (e)).
  oob_eps    : peso fuera de banda del criterio (e), W = |H_RRC|² + ε para
               |f| > (1 + β)·Rs/2 (D3.0c). Solo en exploración; 0 (apagado) por defecto.
  B_rel      : ancho de banda a -3 dB relativo a Rs (B = B_rel·Rs); 0,4 por defecto.
  order      : orden m del filtro (4).
  K          : cantidad de taps; None -> 12. En hardware solo 12; en exploración
               hasta 32 (``K_rule`` queda como herramienta de análisis).
  echoes     : pares (d_i, a_i) del perfil "echo": retardo en muestras y
               amplitud compleja, |a_i| < 1.
  H_measured : respuesta medida del perfil "measured": función H(f) con f en Hz,
               o tabla (f, H).

Retardo (GUIA_ISI_CD.md §1, decisión 8):
  - ``delay_samples`` es el cursor k0 = argmax |h[k]|.
  - ``process_hw(x)`` es el FIR causal, como el hardware: la salida sale
    retrasada k0 muestras. Es la salida que se exporta para el RTL.
  - ``process(x)`` (y ``__call__``) devuelve la salida alineada: el cursor cae en
    la misma posición que en la entrada. Se rellena x con k0 ceros al final, se
    filtra y se descartan las primeras k0 muestras, así el largo se mantiene.
    El retardo fraccionario (si el cursor no está bien definido) no se corrige:
    le toca al receptor.
  - ``coefficients()`` devuelve {"h": h}. Con el criterio (e), ``start`` es la
    posición del ajuste (``design_e``), solo informativa.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np

from ..common import Block
from ..config import Scenario
from ..isi import analog, design_e, echo, gaussian, isi_apply, measured
from ..isi.profiles import K_MAX, K_MAX_EXPLORE

PROFILES = ("taps", "echo", "gaussian", "measured", "bessel", "butter")
DESIGNED = ("gaussian", "bessel", "butter")
MODES = ("hardware", "explore")
DESIGNS = ("e", "sampling")
B_REL_HW = (0.3, 0.5)  # rango de B/Rs en hardware (propuesta; B >= 0,6 no se representa a 1,2 sps, E18)
ORDER_HW = 4
SPS_HW = Fraction(6, 5)  # muestras por símbolo del FIR de hardware (decisión 38; D3.0c)
_ERR_COMPLEX = (
    "isi: el FIR de hardware (4 FIR reales) solo admite h real; los perfiles con h complejo "
    "(taps, echo, measured) se aplican en frecuencia, fusionados con la CD (H̄ = H_CD · H_ISI, "
    "sin costo extra). Para explorarlos en flotante: mode='explore'"
)


@dataclass
class ISI(Block):
    taps: np.ndarray = field(default_factory=lambda: np.array([1.0 + 0j]))
    profile: str = "taps"
    Rs: float = 60e9
    sps: int | Fraction = Fraction(6, 5)
    B_rel: float = 0.4
    order: int = ORDER_HW
    K: int | None = None
    echoes: tuple = ()
    H_measured: object = None
    mode: str = "hardware"
    design: str = "e"
    rolloff: float = 0.1
    oob_eps: float = 0.0
    name = "isi"

    def __post_init__(self):
        if self.profile not in PROFILES:
            raise ValueError(f"isi: perfil desconocido {self.profile!r} (opciones: {PROFILES})")
        if self.mode not in MODES:
            raise ValueError(f"isi: mode tiene que ser uno de {MODES}: {self.mode!r}")
        if self.design not in DESIGNS:
            raise ValueError(f"isi: design tiene que ser uno de {DESIGNS}: {self.design!r}")
        if self.Rs <= 0 or self.sps < 1 or self.B_rel <= 0:
            raise ValueError(f"isi: Rs, sps y B_rel tienen que ser positivos: {self.Rs!r}, {self.sps!r}, {self.B_rel!r}")
        hw = self.mode == "hardware"
        if self.oob_eps < 0:
            raise ValueError(f"isi: oob_eps >= 0: {self.oob_eps!r}")
        if hw and self.oob_eps != 0:
            raise ValueError("isi: el peso fuera de banda (oob_eps) es solo de exploración: mode='explore'")
        if hw and self.profile in DESIGNED:
            if abs(float(self.sps) - float(SPS_HW)) > 1e-12:
                raise ValueError(
                    f"isi: el FIR de hardware se diseña para 1,2 sps (escenario de la decisión 38, E18): sps = {self.sps!r}. "
                    "A otras tasas el criterio (e) no controla la ganancia fuera de (1 + β)·Rs/2; "
                    "para otras tasas, mode='explore'"
                )
            lo, hi = B_REL_HW
            if not (lo - 1e-12 <= self.B_rel <= hi + 1e-12):
                raise ValueError(
                    f"isi: en modo hardware B_rel tiene que estar entre {lo} y {hi}: {self.B_rel!r} "
                    "(B >= 0,6·Rs no se puede representar a 1,2 sps, notebook 09, E18); para otro B, mode='explore'"
                )
            if self.profile != "gaussian" and self.order != ORDER_HW:
                raise ValueError(f"isi: en modo hardware el orden es m = {ORDER_HW}: {self.order!r}; otro m, mode='explore'")
            if self.K is not None and self.K != K_MAX:
                raise ValueError(f"isi: en modo hardware K = {K_MAX} fijo: {self.K!r}; otro K, mode='explore'")
        self.start = None
        h = np.asarray(self._design(), dtype=complex)
        k_max = K_MAX if hw else K_MAX_EXPLORE
        if h.ndim != 1 or not (1 <= h.size <= k_max):
            raise ValueError(f"isi: taps tiene que ser 1-D con 1 <= K <= {k_max} (modo {self.mode}): forma {h.shape}")
        if hw and np.any(h.imag != 0):
            raise ValueError(_ERR_COMPLEX)
        self.h = h
        self.delay_samples = int(np.argmax(np.abs(h)))

    @classmethod
    def from_scenario(cls, esc: Scenario, **kw) -> ISI:
        """Toma Rs, sps y el roll-off del escenario; el resto de los campos va en ``kw``."""
        return cls(Rs=esc.Rs, sps=esc.sps, rolloff=esc.rolloff, **kw)

    def _design(self) -> np.ndarray:
        """Taps según ``profile`` y ``design``, en SI (fs = Rs·sps, B = B_rel·Rs)."""
        if self.profile == "taps":
            return self.taps
        if self.profile == "echo":
            return echo(self.echoes, K=self.K)
        fs = float(self.Rs * self.sps)
        B = self.B_rel * self.Rs
        K = self.K if self.K is not None else K_MAX
        k_max = K_MAX if self.mode == "hardware" else K_MAX_EXPLORE
        if not (1 <= K <= k_max):
            raise ValueError(f"isi: K tiene que cumplir 1 <= K <= {k_max} (modo {self.mode}): {K!r}")
        if self.profile == "measured":
            if self.H_measured is None:
                raise ValueError('isi: profile="measured" necesita H_measured')
            return measured(self.H_measured, fs, K)
        if self.design == "e":
            h, self.start, _ = design_e(self.profile, B, fs, self.Rs, self.order, K, self.rolloff, eps=self.oob_eps)
            return h
        if self.profile == "gaussian":
            return gaussian(B, fs, K)
        return analog(self.profile, B, fs, self.order, K)

    def process_hw(self, x: np.ndarray) -> np.ndarray:
        """FIR causal, retrasado ``delay_samples`` muestras (como el hardware)."""
        return isi_apply(x, self.h)

    def process(self, x: np.ndarray) -> np.ndarray:
        """FIR con la salida alineada (descuenta ``delay_samples``)."""
        k0 = self.delay_samples
        if k0 == 0:
            return isi_apply(x, self.h)
        pad = np.zeros(np.shape(x)[:-1] + (k0,), dtype=complex)
        return isi_apply(np.concatenate([x, pad], axis=-1), self.h)[..., k0:]

    def coefficients(self) -> dict[str, np.ndarray]:
        return {"h": self.h}
