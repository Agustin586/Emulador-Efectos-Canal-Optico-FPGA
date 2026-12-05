"""CD por bloques con overlap-save: el algoritmo que ejecuta la FPGA (Ref. B.4).

PDF §4.7.2, Ec. 27 y 28, Fig. 8. Se separa en dos funciones, como en hardware:

  - cd_hbar         : el host calcula una vez el filtro H̄ de L = N + V puntos.
  - cd_overlap_save : la FPGA procesa la señal en tramas de L muestras: V de la
                      trama anterior (solapamiento) y N = L − V nuevas.

H̄[k] = H_CD(2π f_k) · exp(-j 2π k (V/2) / L): la fase lineal centra el chirp
(no causal) en el solapamiento. Por eso la salida sale **retrasada V/2 muestras**.
Hace falta R <= V (``cd_os_check``) para que las V muestras que se descartan
cubran la memoria del filtro.

Versiones del hardware (``HardwareParams.CD_VERSIONS``, decisiones 30, 36 y 38):
**(L, V) = (128, 32) vigente** (N = 96 nuevas por bloque, FFT de 16 carriles,
12 muestras por ciclo); (256, 64) alternativa; (1024, 512) y (4096, 2048), las
de V = N = L/2 de la decisión 30, superada por la 38. Las funciones aceptan
cualquier (L, V) con V par y 0 < V < L; con ``V=None`` usan V = N (L = 2N), la
convención anterior, para que las llamadas de la decisión 30 sigan dando lo mismo.
"""
from __future__ import annotations

import numpy as np

from .physics import cd_transfer


def cd_hbar(N: int, fs: float, D: float, lam: float, z: float, S: float = 0.0, V: int | None = None) -> np.ndarray:
    """Filtro H̄ de L = N + V puntos para overlap-save, con retardo de V/2 (PDF Ec. 28).

        H̄[k] = H_CD(f_k) · exp(-j 2π k (V/2) / L),   k en el orden de ``np.fft``

    - N: muestras nuevas por bloque (L − V; 96 con la decisión 38).
    - fs, D, lam, z, S: como en ``cd_transfer`` (SI).
    - V: solapamiento, par (32 con la decisión 38); None -> V = N (L = 2N,
      decisión 30).
    - return: array complejo de forma (L,), en el orden de ``np.fft``, |H̄| = 1.

    Con (N, V) = (96, 32) es ``utils_09.os_hbar(128, 32, …)`` del notebook 09.
    """
    V = N if V is None else V
    if N < 1 or V < 2 or V % 2:
        raise ValueError(f"cd_hbar: N >= 1 y V par >= 2 (con V = None, N par): N={N!r}, V={V!r}")
    L = N + V
    k = np.fft.fftfreq(L) * L
    return cd_transfer(L, fs, D, lam, z, S) * np.exp(-2j * np.pi * k * (V / 2) / L)


def cd_overlap_save(x: np.ndarray, Hbar: np.ndarray, V: int | None = None) -> np.ndarray:
    """Overlap-save con FFT de L = len(H̄) puntos. La salida sale retrasada V/2 muestras.

    Por bloque b: trama [V muestras anteriores | N = L − V nuevas] (la primera
    trama va precedida por V ceros) -> FFT -> × H̄ -> IFFT -> se descartan las
    primeras V muestras y se entregan las N últimas.

    - x: señal de forma (..., n); opera sobre el último eje.
    - Hbar: filtro de ``cd_hbar`` con el mismo V, forma (L,).
    - V: solapamiento, par y 0 < V < L; None -> L/2 (decisión 30).
    - return: forma (..., nb·N), nb = ⌈n/N⌉ (la última trama se completa con
      ceros). y[n] corresponde a x[n - V/2].
    """
    x = np.asarray(x, dtype=complex)
    L = Hbar.shape[-1]
    V = L // 2 if V is None else V
    if V % 2 or not 0 < V < L:
        raise ValueError(f"cd_overlap_save: V tiene que ser par y 0 < V < L: L={L}, V={V!r}")
    N = L - V
    n = x.shape[-1]
    nb = -(-n // N)
    widths = [(0, 0)] * (x.ndim - 1) + [(V, nb * N - n)]
    xz = np.pad(x, widths)
    frames = xz[..., np.arange(nb)[:, None] * N + np.arange(L)]  # (..., nb, L)
    y = np.fft.ifft(np.fft.fft(frames, axis=-1) * Hbar, axis=-1)[..., V:]
    return y.reshape(x.shape[:-1] + (nb * N,))
