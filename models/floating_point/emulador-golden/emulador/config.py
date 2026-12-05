"""Escenario de simulación, constantes y conversión de unidades.

Todo lo que depende de la velocidad del sistema (fs, Ts, el B de los perfiles de
ISI, R y N de la CD) se deriva de un único ``Scenario``: cambiar de 32 a 100 GBd no
requiere tocar ningún otro módulo (GUIA_ISI_CD.md §1, decisión 1).

CONVENCIONES (referencia_guia_ISI_CD.md §3):
  - Unidades SI en todo el cálculo interno: D en s/m^2, S en s/m^3, lambda y z en m,
    beta2 en s^2/m, beta3 en s^3/m. Las unidades de hoja de datos se convierten acá.
  - Señal: envolvente compleja en banda base, complex128; f es la desviación
    respecto de la portadora, en [-fs/2, fs/2).
  - Transformada: la de numpy.fft, X[k] = sum_n x[n] exp(-j 2 pi k n / L).
  - Eje de frecuencias: siempre np.fft.fftfreq(L, 1/fs); fftshift solo para graficar.
  - Signo de la CD: positivo, H_CD(f) = exp(+j pi D lambda^2 z f^2 / c)
    (GUIA_ISI_CD.md §1, decisión 2).
  - Retardos: cada bloque declara su retardo entero en muestras (``delay_samples``).
  - Aleatoriedad: np.random.default_rng(seed); nunca el estado global de numpy.

QUIÉN USA CADA ELEMENTO (explicado en notebooks/00_escenario_y_convenciones.ipynb):
  - C, D_si, S_si  : los bloques, para pasar sus campos de hoja de datos a SI, y
                     emulador/cd/, que calcula en SI.
  - Scenario       : el canal (Rs, sps, lambda, roll-off -> fs, Ts). Lo usan los
                     perfiles de ISI (B = B_rel·Rs), la CD (R, N), los estímulos,
                     el receptor y los meta.json de los vectores exportados.
  - HardwareParams : la implementación (P, f_clk, (L, V) de la CD), separada del
                     canal porque un mismo canal admite distinto hardware. Lo usan
                     el chequeo de la CD (cd_os_check) y el modelo bit a bit.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from fractions import Fraction
from numbers import Real
from typing import ClassVar

# --------------------------------------------------------------------------
# Constantes y conversión de unidades
# --------------------------------------------------------------------------
C = 299_792_458.0  # velocidad de la luz en el vacío [m/s] (exacta)


def D_si(D_ps_nm_km: float) -> float:
    """Parámetro de dispersión: ps/(nm·km) -> s/m^2.

    1 ps/(nm·km) = 1e-12 / (1e-9 · 1e3) = 1e-6 s/m^2  (17 ps/nm/km -> 1.7e-5 s/m^2).
    """
    return D_ps_nm_km * 1e-6


def S_si(S_ps_nm2_km: float) -> float:
    """Pendiente de dispersión: ps/(nm^2·km) -> s/m^3.

    1 ps/(nm^2·km) = 1e-12 / (1e-18 · 1e3) = 1e3 s/m^3  (0.057 ps/nm^2/km -> 57 s/m^3).
    """
    return S_ps_nm2_km * 1e3


# --------------------------------------------------------------------------
# Escenario del canal
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class Scenario:
    """Escenario de simulación. Por defecto: 32 GBd, 2 sps -> fs = 64 GSa/s.

    Rs         : tasa de símbolos [Bd], de 1 a 480 GBd.
    sps        : muestras por símbolo, racional entre 1 y 16 (inclusive) con
                 denominador <= 16 (B5.4). Los enteros quedan como int (1 a 16;
                 16 solo para análisis fino) y los no enteros como Fraction, como
                 la tasa del proyecto, 1,2 = 6/5 (``Fraction(6, 5)``; un float
                 como 1.2 se convierte a esa fracción con
                 ``limit_denominator(16)``). Con sps = p/q la señal se arma a
                 p = ``sps_num`` muestras por símbolo y se decima por
                 q = ``sps_den`` (``stimuli.shape``). Las cantidades en muestras
                 (retardos de la ISI, d, R y N de la CD) son siempre a fs.
    wavelength : longitud de onda de la portadora [m]: banda O (1285 a 1330 nm)
                 o banda C (1530 a 1565 nm), las de la fibra G.652.D (D2.2).
    rolloff    : roll-off del RRC, de 0.05 a 0.5.
    """

    Rs: float = 32e9
    sps: int | Fraction = 2
    wavelength: float = 1550e-9
    rolloff: float = 0.1

    SPS_MAX: ClassVar[int] = 16
    SPS_DOWN_MAX: ClassVar[int] = 16
    WAVELENGTH_BANDS: ClassVar[tuple[tuple[float, float], ...]] = ((1285e-9, 1330e-9), (1530e-9, 1565e-9))  # O y C

    def __post_init__(self):
        if not (1e9 <= self.Rs <= 480e9):
            raise ValueError(f"Rs fuera de rango (1 a 480 GBd): {self.Rs!r}")
        object.__setattr__(self, "sps", self._normalize_sps(self.sps))
        if not any(lo <= self.wavelength <= hi for lo, hi in self.WAVELENGTH_BANDS):
            raise ValueError(f"wavelength fuera de las bandas O (1285 a 1330 nm) y C (1530 a 1565 nm): {self.wavelength!r}")
        if not (0.05 <= self.rolloff <= 0.5):
            raise ValueError(f"rolloff fuera de rango (0.05 a 0.5): {self.rolloff!r}")

    @classmethod
    def _normalize_sps(cls, sps):
        """int de 1 a 16, o Fraction no entera en (1, 16) con denominador <= 16."""
        if isinstance(sps, bool) or not isinstance(sps, (Real, Fraction)):
            raise ValueError(f"sps tiene que ser un número: {sps!r}")
        f = Fraction(sps).limit_denominator(cls.SPS_DOWN_MAX)
        if abs(float(f) - float(sps)) > 1e-12 * float(sps):
            raise ValueError(f"sps tiene que ser racional con denominador <= {cls.SPS_DOWN_MAX}: {sps!r}")
        if not (1 <= f <= cls.SPS_MAX):
            raise ValueError(f"sps tiene que estar entre 1 y {cls.SPS_MAX}: {sps!r}")
        return int(f) if f.denominator == 1 else f

    @property
    def sps_up(self) -> int:
        """Muestras por símbolo con que se arma la señal (numerador de sps)."""
        return Fraction(self.sps).numerator

    @property
    def sps_down(self) -> int:
        """Factor de decimación después de armarla (denominador de sps; 1 si es entero)."""
        return Fraction(self.sps).denominator

    @property
    def sps_num(self) -> int:
        """Alias de ``sps_up``: numerador p de sps = p/q."""
        return self.sps_up

    @property
    def sps_den(self) -> int:
        """Alias de ``sps_down``: denominador q de sps = p/q."""
        return self.sps_down

    @property
    def fs(self) -> float:
        """Frecuencia de muestreo [Sa/s], exacta: float(Fraction(Rs)·sps)."""
        return float(Fraction(self.Rs) * Fraction(self.sps))

    @property
    def Ts(self) -> float:
        """Período de muestreo [s]."""
        return 1.0 / self.fs

    def to_dict(self) -> dict:
        """Parámetros y magnitudes derivadas, para los meta.json.

        Con sps racional, "sps" va como float y se agregan "sps_up" y "sps_down"
        (con sps entero el diccionario no cambia).
        """
        d = {**asdict(self), "fs": self.fs, "Ts": self.Ts}
        if self.sps_down != 1:
            d["sps"] = float(self.sps)
            d["sps_up"], d["sps_down"] = self.sps_up, self.sps_down
        return d


# --------------------------------------------------------------------------
# Parámetros de la implementación en hardware
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class HardwareParams:
    """Parámetros del hardware, separados del escenario (describen la
    implementación, no el canal). GUIA_ISI_CD.md §1, decisiones 7, 36 y 38.

    Decididos con el equipo el 05/12/2026 (decisión 38):

    P     : muestras complejas por ciclo y por polarización en la interfaz común
            de todos los bloques (12 por canal real XI, XQ, YI, YQ: 48 valores
            reales por ciclo). Reemplaza las 192 del documento común y la
            propuesta anterior de 48.
    f_clk : reloj del punto fijo y de la implementación, 184,32 MHz
            (P·f_clk = 2,21184 GS/s por polarización). ``F_CLK_ALT`` = 375 MHz
            queda documentado como factible: toda la caracterización en Vivado
            (D2.2, D2.10, D2.13) cierra a 2,667 ns.
    L_CD, V_CD : overlap-save de la CD, FFT de L puntos con V de solapamiento
            (L − V = 96 muestras nuevas por bloque, 8 ciclos por bloque). Es de
            SÍNTESIS, fijo en ejecución: en ejecución solo cambia H̄. Versiones
            admitidas (``CD_VERSIONS``): (128, 32) vigente; (256, 64), alternativa
            documentada (decisión 36); (1024, 512) y (4096, 2048), las de V = L/2
            de la decisión 30 (superada por la 38; se conservan para los
            escenarios largos de los hitos 3 a 5 y la réplica de C3.2).
    provisional : False desde la decisión 38 (antes, P y f_clk provisorios).

    Derivados: ``M_CD`` = L − V (muestras nuevas por bloque), ``P_FFT`` =
    P·L/(L − V) (carriles de la FFT: 16) y ``rate`` = P·f_clk.
    """

    CD_VERSIONS: ClassVar[tuple[tuple[int, int], ...]] = ((128, 32), (256, 64), (1024, 512), (4096, 2048))
    N_CD_VALUES: ClassVar[tuple[int, ...]] = (512, 2048)  # decisión 30 (V = N = L/2), superada por la 38
    F_CLK_ALT: ClassVar[float] = 375e6

    P: int = 12
    f_clk: float | None = 184.32e6
    L_CD: int = 128
    V_CD: int = 32
    provisional: bool = False

    def __post_init__(self):
        if isinstance(self.P, bool) or not isinstance(self.P, int) or self.P < 1:
            raise ValueError(f"P debe ser un entero >= 1: {self.P!r}")
        if (self.L_CD, self.V_CD) not in self.CD_VERSIONS:
            raise ValueError(f"(L_CD, V_CD) debe ser uno de {self.CD_VERSIONS}: {(self.L_CD, self.V_CD)!r}")
        if (self.P * self.L_CD) % self.M_CD or self.L_CD % self.P_FFT:
            raise ValueError(
                f"P = {self.P} no llena un número entero de carriles de la FFT que divida L = {self.L_CD} "
                f"(P·L/(L − V) = {self.P * self.L_CD / self.M_CD:g})"
            )
        if self.f_clk is not None and self.f_clk <= 0:
            raise ValueError(f"f_clk debe ser positiva: {self.f_clk!r}")

    @property
    def M_CD(self) -> int:
        """Muestras nuevas por bloque del overlap-save, L − V."""
        return self.L_CD - self.V_CD

    @property
    def P_FFT(self) -> int:
        """Carriles de la FFT de la CD: P·L/(L − V) (16 con la decisión 38)."""
        return self.P * self.L_CD // self.M_CD

    @property
    def rate(self) -> float | None:
        """Muestras por segundo y por polarización, P·f_clk (None sin reloj)."""
        return None if self.f_clk is None else self.P * self.f_clk

    def to_dict(self) -> dict:
        return {**asdict(self), "M_CD": self.M_CD, "P_FFT": self.P_FFT, "rate": self.rate}
