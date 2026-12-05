"""Reliability: ICC(2,1), SEM and MDC95.

Fiabilidad: ICC(2,1), error estándar de medición (SEM) y cambio mínimo detectable (MDC95).

ICC(2,1) = two-way random effects, absolute agreement, single measurement
(Shrout & Fleiss 1979; reporting per Koo & Li 2016 — verify citations before publishing).
"""
from __future__ import annotations

import numpy as np


def icc_2_1(data: np.ndarray) -> float:
    """data: (n_subjects, k_sessions), no NaN."""
    Y = np.asarray(data, dtype=float)
    n, k = Y.shape
    grand = Y.mean()
    ss_rows = k * ((Y.mean(axis=1) - grand) ** 2).sum()
    ss_cols = n * ((Y.mean(axis=0) - grand) ** 2).sum()
    ss_total = ((Y - grand) ** 2).sum()
    ss_err = ss_total - ss_rows - ss_cols
    msr = ss_rows / (n - 1)
    msc = ss_cols / (k - 1)
    mse = ss_err / ((n - 1) * (k - 1))
    return float((msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n))


def sem(data: np.ndarray, icc: float | None = None) -> float:
    """SEM = SD_pooled * sqrt(1 - ICC)."""
    Y = np.asarray(data, dtype=float)
    icc = icc_2_1(Y) if icc is None else icc
    return float(Y.std(ddof=1) * np.sqrt(max(0.0, 1 - icc)))


def mdc95(sem_value: float) -> float:
    """MDC95 = 1.96 * sqrt(2) * SEM."""
    return float(1.96 * np.sqrt(2) * sem_value)


def bootstrap_icc_ci(data: np.ndarray, n_boot: int = 2000, seed: int = 0) -> tuple[float, float]:
    """95% CI for ICC(2,1), resampling subjects."""
    rng = np.random.default_rng(seed)
    Y = np.asarray(data, dtype=float)
    n = Y.shape[0]
    vals = [icc_2_1(Y[rng.integers(0, n, n)]) for _ in range(n_boot)]
    lo, hi = np.nanpercentile(vals, [2.5, 97.5])
    return float(lo), float(hi)


def classify(icc: float) -> str:
    """Koo & Li (2016) bands: <0.5 poor, 0.5–0.75 moderate, 0.75–0.9 good, >0.9 excellent."""
    if icc < 0.5:
        return "poor"
    if icc < 0.75:
        return "moderate"
    if icc < 0.9:
        return "good"
    return "excellent"
