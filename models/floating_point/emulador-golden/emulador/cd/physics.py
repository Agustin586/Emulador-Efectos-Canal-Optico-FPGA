"""Física de la dispersión cromática (Ref. B.1, PDF Ec. 16 y 18).

Todo en SI: D en s/m², S en s/m³, λ y z en m, β₂ en s²/m, β₃ en s³/m, fs en Sa/s.
Las unidades de hoja de datos se convierten en ``config`` (``D_si``, ``S_si``).

    H_CD(ω) = exp[-j (β₂ ω²/2 + β₃ ω³/6) z]

    β₂ = -D λ² / (2π c)
    β₃ = (λ² / (2π c))² (S + 2D/λ)

Con β₃ = 0 queda H_CD(f) = exp(+j π D λ² z f² / c): convención de signo
positiva (GUIA_ISI_CD.md §1, decisión 2), sin el factor ½ de la guía original
(decisión 3). El compensador (CDC) usa H*.
"""
from __future__ import annotations

import numpy as np

from ..config import C, HardwareParams, Scenario


def betas(D: float, lam: float, S: float = 0.0) -> tuple[float, float]:
    """β₂ [s²/m] y β₃ [s³/m] a partir de D [s/m²], λ [m] y S [s/m³].

    Con S = 0 devuelve β₃ = 0 exacto (decisión 4): el modelo queda idéntico al
    de solo β₂, aunque el término 2D/λ no sea nulo.

    - D: coeficiente de dispersión cromática, s/m².
    - lam: longitud de onda, m.
    - S: pendiente de dispersión, s/m³.
    - return: (β₂, β₃) en s²/m y s³/m.

    Ejemplo (SMF, 1550 nm, 17 ps/(nm·km)): β₂ ≈ -2.17e-26 s²/m = -21,7 ps²/km.
    """
    k = lam**2 / (2 * np.pi * C)
    beta2 = -D * k
    beta3 = k**2 * (S + 2 * D / lam) if S != 0.0 else 0.0
    return beta2, beta3


def cd_transfer(L: int, fs: float, D: float, lam: float, z: float, S: float = 0.0) -> np.ndarray:
    """H_CD en la grilla de una FFT de L puntos, en el orden de ``np.fft``.

    - L: largo de la FFT, entero positivo.
    - fs: frecuencia de muestreo, Sa/s.
    - D: coeficiente de dispersión cromática, s/m².
    - lam: longitud de onda, m.
    - z: distancia de propagación, m.
    - S: pendiente de dispersión, s/m³.
    - return: array de forma (L,) con H_CD(ω) en la grilla de la FFT, orden de ``np.fft``. 

    ω = 2π · fftfreq(L, 1/fs). |H| = 1 (pasa-todo), H(z₁)·H(z₂) = H(z₁ + z₂) y
    H⁻¹ = H*. Con z = 0 da unos exactos.
    """
    w = 2 * np.pi * np.fft.fftfreq(L, d=1 / fs)
    b2, b3 = betas(D, lam, S)
    return np.exp(-1j * (b2 / 2 * w**2 + b3 / 6 * w**3) * z)


def cd_R(fs: float, D: float, lam: float, z: float) -> int:
    """Largo del chirp de la CD en muestras (Ref. B.2, PDF Ec. 26).

        R = 2 ⌊|D| λ² z / (2 c Ts²)⌋ + 1

    Es la cantidad de muestras que ocupa la respuesta al impulso dentro de la
    banda de Nyquist (Savory, 2008). Siempre impar; con z = 0 da 1.

    - fs: frecuencia de muestreo, Sa/s.
    - D: coeficiente de dispersión cromática, s/m² (se usa |D|).
    - lam: longitud de onda, m.
    - z: distancia de propagación, m.
    - return: R, entero impar >= 1.

    Ejemplo (64 GSa/s, SMF, 1550 nm, 100 km): R = 55.
    """
    Ts = 1 / fs
    return 2 * int(np.floor(abs(D) * lam**2 * z / (2 * C * Ts**2))) + 1


def cd_os_check(R: int, L: int | None = None, V: int | None = None) -> tuple[int, int]:
    """(L, V) del overlap-save: el chequeo que hace el host (decisiones 30, 36 y 38).

    (L, V) no se elige según R: es un parámetro de síntesis del hardware
    (``HardwareParams.CD_VERSIONS``), fijo en ejecución; por defecto, (128, 32)
    de la decisión 38. La función verifica que la versión exista y que el chirp
    entre en el solapamiento (R <= V: las V muestras de la trama anterior
    cubren la memoria del filtro).

    - R: largo del chirp en muestras (``cd_R``).
    - L, V: tamaño de la FFT y solapamiento; los dos None -> ``HardwareParams()``.
    - return: (L, V).

    Lanza ``ValueError`` si se da solo uno de L y V, si (L, V) no es una versión
    del hardware o si R > V.
    """
    if (L is None) != (V is None):
        raise ValueError(f"cd_os_check: L y V van juntos: L={L!r}, V={V!r}")
    if L is None:
        hw = HardwareParams()
        L, V = hw.L_CD, hw.V_CD
    if (L, V) not in HardwareParams.CD_VERSIONS:
        raise ValueError(f"cd_os_check: (L, V) tiene que ser uno de {HardwareParams.CD_VERSIONS}: {(L, V)!r}")
    if R > V:
        raise ValueError(f"cd_os_check: R = {R} no entra en el solapamiento V = {V} (L = {L})")
    return L, V


def cd_N(R: int, N_CD: int = 2048) -> int:
    """Chequeo de la decisión 30 (V = N = L/2), superada por la 38.

    Se conserva para los escenarios largos de los hitos 3 a 5 (64 GSa/s, hasta
    2000 km) y la réplica de C3.2: N_CD ∈ {512, 2048}, FFT de L = 2·N_CD. Es
    ``cd_os_check(R, 2·N_CD, N_CD)``. El hardware vigente usa (L, V) = (128, 32):
    ``cd_os_check(R)``.

    - R: largo del chirp en muestras (``cd_R``).
    - N_CD: 512 o 2048 (por defecto 2048, el de la decisión 30).
    - return: N = N_CD.

    Lanza ``ValueError`` si N_CD no es 512 ni 2048, o si R > N_CD.
    """
    if N_CD not in HardwareParams.N_CD_VALUES:
        raise ValueError(f"cd_N: N_CD tiene que ser uno de {HardwareParams.N_CD_VALUES} (decisión 30): {N_CD!r}")
    if R > N_CD:
        raise ValueError(f"cd_N: R = {R} no entra en N_CD = {N_CD}")
    return N_CD


def cd_summary(esc: Scenario, D: float, z: float, S: float = 0.0) -> dict:
    """Magnitudes derivadas de una configuración de CD (PDF Tabla 15).

    - esc: escenario (da fs, Rs y λ).
    - D: coeficiente de dispersión, s/m².
    - z: distancia de propagación, m.
    - S: pendiente de dispersión, s/m³.
    - return: dict en unidades de hoja de datos:
        beta2_ps2_km, beta3_ps3_km : β₂ y β₃.
        gd_slope_ps_GHz            : pendiente del retardo de grupo, -D λ² z / c.
        Dz_ps_nm                   : dispersión acumulada.
        R                          : largo del chirp en muestras (``cd_R``).
        N_fits_hw                  : R <= V de la versión vigente del hardware
                                     (``HardwareParams().V_CD`` = 32, decisión 38).
        L_D_km                     : longitud de dispersión T0² / |β₂| para un
                                     pulso con T0 = 1/Rs (inf si D = 0).

    Ejemplo (SSMF, 100 km, 32 GBd, 2 sps): β₂ = -21,7 ps²/km, pendiente
    -13,6 ps/GHz, R = 55, L_D ≈ 45 km.
    """
    lam = esc.wavelength
    b2, b3 = betas(D, lam, S)
    T0 = 1 / esc.Rs
    return {
        "beta2_ps2_km": b2 / 1e-27,  # 1 ps²/km = 1e-27 s²/m
        "beta3_ps3_km": b3 / 1e-39,  # 1 ps³/km = 1e-39 s³/m
        "gd_slope_ps_GHz": -D * lam**2 * z / C / 1e-21,  # 1 ps/GHz = 1e-21 s/Hz
        "Dz_ps_nm": D * z / 1e-3,  # 1 ps/nm = 1e-3 s/m
        "R": cd_R(esc.fs, D, lam, z),
        "N_fits_hw": cd_R(esc.fs, D, lam, z) <= HardwareParams().V_CD,
        "L_D_km": T0**2 / abs(b2) / 1e3 if b2 != 0.0 else np.inf,
    }
