"""Partial external check: Spearman correlations of ball speed with max shoulder ER and
peak humeral internal-rotation velocity, week 1 vs week 5, pooled across subjects.
Compared against the dataset authors' 2017 ISBS / KJSB report (see README).
Usage: python -m src.external_check results
"""
import glob
import os
import sys

import pandas as pd
from scipy.stats import spearmanr

res = sys.argv[1] if len(sys.argv) > 1 else "results"
d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(res, "kinematics_S*.csv")))])
d = d[~d.exclude_all & d.mer_deg.notna() & d.ball_speed_kmh.notna()]
rows = []
for hand in ("NDP", "DP"):
    for week, lo, hi in (("week1", 1, 3), ("week5", 13, 15)):
        x = d[(d.hand == hand) & d.session_idx.between(lo, hi)]
        for m in ("mer_deg", "peak_hum_ir_dps"):
            r = spearmanr(x[m], x.ball_speed_kmh)
            rows.append(dict(hand=hand, week=week, metric=m, n=len(x), rho=r.statistic, p=r.pvalue))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(res, "external_check.csv"), index=False)
print(out.round(4).to_string(index=False))
