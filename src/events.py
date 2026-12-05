"""Event handling and time normalization.

Manejo de eventos y normalización del tiempo (por ejemplo, foot strike → release = 0–100%).
"""
from __future__ import annotations

import numpy as np


def time_normalize(x: np.ndarray, start: int, end: int, n_points: int = 101) -> np.ndarray:
    """Resample x[start:end+1] to `n_points` (0–100% of the phase).

    Re-muestrea la fase entre dos eventos a `n_points` puntos.
    """
    if end <= start:
        raise ValueError("end must be after start")
    seg = np.asarray(x, dtype=float)[start : end + 1]
    old = np.linspace(0, 100, len(seg))
    new = np.linspace(0, 100, n_points)
    return np.interp(new, old, seg)


def detect_unloading(fz_rear: np.ndarray, fs: float, threshold_n: float = 20.0, min_ms: float = 30.0) -> int | None:
    """First sample where the rear-foot vertical force stays below `threshold_n`
    for at least `min_ms`. Input is the vertical GRF as a positive number (N).

    Primer cuadro en que el pie de atrás deja la plataforma (fuerza < umbral sostenida).
    In this dataset plate 2 is always the rear foot and the lead foot stays planted
    on plate 1, so rear-foot off is the main force-based event.
    """
    below = np.asarray(fz_rear) < threshold_n
    need = max(1, int(min_ms / 1000 * fs))
    run = 0
    for i, b in enumerate(below):
        run = run + 1 if b else 0
        if run >= need:
            return i - need + 1
    return None


def vertical_grf(fz_plate: np.ndarray) -> np.ndarray:
    """Plates report Fz negative for downward load; return it as positive GRF (N)."""
    return -np.asarray(fz_plate, dtype=float)


def frame_of(event_time_s: float, fs: float, first_frame_time_s: float = 0.0) -> int:
    """Convert an event time in seconds to a frame index."""
    return int(round((event_time_s - first_frame_time_s) * fs))
