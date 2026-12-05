"""Within-subject consistency and change detection (one subject, many sessions).

Consistencia intra-sujeto y detección de cambio (un sujeto, muchas sesiones).

ICC needs several subjects; with one subject we report:
- typical error (pooled within-session SD) and CV% per metric,
- MDC95 for a single throw and for a session mean,
- week 1 vs week 5 change (Welch t-test, Benjamini-Hochberg across metrics, Cohen's d),
  labelled CONFIRMED only if significant AND larger than the session-mean MDC95.
Usage: python -m src.within_subject results/kinematics_S1.csv DP
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

METRICS = ["mer_deg", "abd_at_mer_deg", "peak_pelvis_dps", "peak_trunk_dps", "peak_elbow_ext_dps",
           "peak_hum_ir_dps", "rear_off_ms", "peak_lead_vgrf_bw",
           "peak_elbow_varus_nm", "peak_shoulder_ir_nm", "elbow_varus_at_mer_nm",
           "shoulder_ir_at_mer_nm", "ball_speed_kmh"]


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1)
    return out


def summarize(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for m in METRICS:
        d = df[["session_idx", m]].dropna()
        g = d.groupby("session_idx")[m]
        n_per = g.size().mean()
        te = np.sqrt((g.var(ddof=1) * (g.size() - 1)).sum() / (g.size() - 1).sum())
        mean = d[m].mean()
        w1 = d[d.session_idx <= 3][m]
        w5 = d[d.session_idx >= 13][m]
        t, p = stats.ttest_ind(w5, w1, equal_var=False)
        sd_pooled = np.sqrt((w1.var(ddof=1) + w5.var(ddof=1)) / 2)
        rows.append(dict(
            metric=m, mean=mean, typical_error=te, cv_pct=100 * te / abs(mean),
            mdc95_single=1.96 * np.sqrt(2) * te,
            mdc95_session_mean=1.96 * np.sqrt(2) * te / np.sqrt(n_per),
            week1=w1.mean(), week5=w5.mean(), change=w5.mean() - w1.mean(),
            cohens_d=(w5.mean() - w1.mean()) / sd_pooled, p=p,
        ))
    out = pd.DataFrame(rows)
    out["q_bh"] = bh(out.p.values)
    out["label"] = np.where((out.q_bh < 0.05) & (out.change.abs() > out.mdc95_session_mean),
                            "CONFIRMED change", "no confirmed change")
    return out


if __name__ == "__main__":
    path, hand = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "DP")
    df = pd.read_csv(path)
    df = df[(df.hand == hand) & (~df.exclude_all) & df.mer_deg.notna() & (df.max_key_gap_pct <= 20)]
    res = summarize(df)
    base = os.path.basename(path).replace("kinematics_", "within_").replace(".csv", f"_{hand}.csv")
    res.to_csv(os.path.join(os.path.dirname(path), base), index=False)
    pd.set_option("display.width", 200)
    print(f"n throws = {len(df)}")
    print(res.round(2).to_string(index=False))
