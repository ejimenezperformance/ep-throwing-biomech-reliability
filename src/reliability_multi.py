"""Between-session reliability across subjects (dominant arm).

Fiabilidad entre sesiones con varios sujetos (brazo dominante).

Design: week 5 (sessions 13-15) is the most stable phase of practice, so its three
sessions are treated as test-retest-retest. For each metric: ICC(2,1) on session means
(subjects x 3 sessions), SEM, MDC95, and a subject-bootstrap 95% CI.
With few subjects the CI is wide; the README says so.
Usage: python -m src.reliability_multi results DP
"""
from __future__ import annotations

import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.reliability import icc_2_1, sem, mdc95, bootstrap_icc_ci, classify  # noqa: E402
from src.within_subject import METRICS  # noqa: E402

SKIP = {"rear_off_ms"}  # not comparable across subjects (stance differs), see DATA_AUDIT


def load(results_dir: str, hand: str) -> pd.DataFrame:
    frames = [pd.read_csv(f) for f in sorted(glob.glob(os.path.join(results_dir, "kinematics_S*.csv")))]
    df = pd.concat(frames, ignore_index=True)
    # normalise arm moments to body weight x height (%BW*H), from the paper's Table 1
    anth = pd.read_csv(os.path.join(os.path.dirname(results_dir.rstrip("/")) or ".", "data", "meta", "anthropometrics.csv"))
    df = df.merge(anth[["subject", "mass_kg", "height_cm"]], on="subject", how="left")
    bwh = df.mass_kg * 9.81 * df.height_cm / 100
    for c in ["peak_elbow_varus_nm", "peak_shoulder_ir_nm"]:
        df[c.replace("_nm", "_pct_bwh")] = 100 * df[c] / bwh
    return df[(df.hand == hand) & (~df.exclude_all) & df.mer_deg.notna() & (df.max_key_gap_pct <= 20)]


def table(df: pd.DataFrame) -> pd.DataFrame:
    wk5 = df[df.session_idx >= 13]
    rows = []
    for m in METRICS + ["peak_elbow_varus_pct_bwh", "peak_shoulder_ir_pct_bwh"]:
        if m in SKIP:
            continue
        mat = wk5.groupby(["subject", "session_idx"])[m].mean().unstack().dropna()
        if mat.shape[0] < 3:
            continue
        Y = mat.values
        icc = icc_2_1(Y)
        lo, hi = bootstrap_icc_ci(Y, n_boot=2000)
        s = sem(Y, icc)
        rows.append(dict(metric=m, n_subjects=Y.shape[0], grand_mean=Y.mean(), icc=icc, ci_low=lo, ci_high=hi,
                         band=classify(icc),
                         # Koo & Li (2016) judge reliability on the 95% CI, not the point estimate
                         band_ci=f"{classify(lo)} to {classify(hi)}", sem=s, mdc95=mdc95(s), mdc95_pct=100 * mdc95(s) / abs(Y.mean())))
    return pd.DataFrame(rows).sort_values("icc", ascending=False)


if __name__ == "__main__":
    res_dir, hand = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "DP")
    out = table(load(res_dir, hand))
    out.to_csv(os.path.join(res_dir, f"reliability_{hand}.csv"), index=False)
    pd.set_option("display.width", 200)
    print(out.round(2).to_string(index=False))
