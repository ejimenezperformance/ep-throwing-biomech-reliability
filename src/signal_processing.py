"""Signal processing: gap filling, residual analysis, Butterworth low-pass filter.

Procesamiento de señal: relleno de huecos, análisis residual y filtro Butterworth.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import butter, filtfilt


def fill_gaps(x: np.ndarray, max_gap: int = 10) -> np.ndarray:
    """Cubic-spline fill of NaN gaps up to `max_gap` frames. Longer gaps stay NaN.

    Rellena huecos de hasta `max_gap` cuadros; los más largos se dejan como NaN.
    """
    x = np.asarray(x, dtype=float).copy()
    nan = np.isnan(x)
    if not nan.any() or (~nan).sum() < 4:
        return x  # nothing to fill, or too few samples to fit a spline
    idx = np.arange(len(x))
    spline = CubicSpline(idx[~nan], x[~nan])
    # find runs of NaN
    edges = np.diff(np.concatenate([[0], nan.astype(int), [0]]))
    starts, ends = np.where(edges == 1)[0], np.where(edges == -1)[0]
    for s, e in zip(starts, ends):
        interior = s > 0 and e < len(x)
        if interior and (e - s) <= max_gap:
            x[s:e] = spline(idx[s:e])
    return x


def butter_lowpass(x: np.ndarray, cutoff_hz: float, fs: float, order: int = 4) -> np.ndarray:
    """Zero-lag Butterworth low-pass (filtfilt). Order is effectively doubled.

    Filtro Butterworth pasa-bajos sin desfase (filtfilt).
    """
    if not 0 < cutoff_hz < fs / 2:
        raise ValueError("cutoff must be between 0 and Nyquist")
    b, a = butter(order // 2 if order > 2 else order, cutoff_hz / (fs / 2), btype="low")
    return filtfilt(b, a, np.asarray(x, dtype=float))


def residual_analysis(x: np.ndarray, fs: float, cutoffs: np.ndarray | None = None) -> tuple[float, np.ndarray, np.ndarray]:
    """Winter's residual analysis to choose the cutoff frequency.

    Returns (chosen_cutoff, cutoffs, residuals). The cutoff is where the residual
    curve meets the noise line fitted to the high-frequency (linear) tail.

    Análisis residual de Winter para elegir la frecuencia de corte.
    """
    x = np.asarray(x, dtype=float)
    if cutoffs is None:
        cutoffs = np.arange(1.0, min(30.0, fs / 2 - 1), 0.5)
    residuals = np.array([np.sqrt(np.mean((x - butter_lowpass(x, fc, fs)) ** 2)) for fc in cutoffs])
    tail = cutoffs >= cutoffs[int(len(cutoffs) * 0.6)]
    slope, intercept = np.polyfit(cutoffs[tail], residuals[tail], 1)
    # noise level = intercept; choose first cutoff whose residual <= intercept
    below = np.where(residuals <= intercept)[0]
    chosen = float(cutoffs[below[0]]) if len(below) else float(cutoffs[-1])
    return chosen, cutoffs, residuals
