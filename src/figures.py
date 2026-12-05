"""README figure: smallest real change (MDC95, % of mean) per metric, dominant arm.

Gráfico del README: cambio mínimo detectable por métrica (brazo dominante).
Usage: python -m src.figures results
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
import pandas as pd  # noqa: E402

NAVY, GOLD, PAPER, INK, MUTED = "#0B1B33", "#D4A53A", "#F5F3EC", "#0B1B33", "#5B6472"

LABELS = {
    "mer_deg": "Max shoulder ER",
    "ball_speed_kmh": "Ball speed (radar)",
    "abd_at_mer_deg": "Shoulder abduction at MER",
    "peak_lead_vgrf_bw": "Lead-leg vertical GRF",
    "peak_pelvis_dps": "Pelvis angular velocity",
    "peak_trunk_dps": "Trunk angular velocity",
    "peak_elbow_ext_dps": "Elbow extension velocity",
    "peak_elbow_varus_pct_bwh": "Elbow varus moment",
    "peak_shoulder_ir_pct_bwh": "Shoulder IR moment",
    "peak_hum_ir_dps": "Humeral IR velocity",
}


def _font(name: str) -> str:
    try:
        font_manager.findfont(name, fallback_to_default=False)
        return name
    except Exception:
        return "DejaVu Sans"


def main(res_dir: str) -> str:
    r = pd.read_csv(os.path.join(res_dir, "reliability_DP.csv"))
    r = r[r.metric.isin(LABELS)].copy()
    r["label"] = r.metric.map(LABELS)
    r = r.sort_values("mdc95_pct", ascending=True)

    plt.rcParams["font.family"] = _font("Poppins")
    fig, ax = plt.subplots(figsize=(9, 5.6), dpi=200)
    fig.patch.set_facecolor(PAPER)
    ax.set_facecolor(PAPER)

    y = range(len(r))
    ax.barh(list(y), r.mdc95_pct, height=0.6, color=NAVY)
    for yi, (v, icc) in enumerate(zip(r.mdc95_pct, r.icc)):
        ax.text(v + 0.6, yi, f"{v:.0f}%", va="center", fontsize=9, color=INK,
                bbox=dict(boxstyle="square,pad=0.15", fc=PAPER, ec="none"))
    ax.set_yticks(list(y))
    ax.set_yticklabels(r.label, fontsize=9.5, color=INK)

    for x, txt, ha, dx in ((10, "≤10%: usable for one athlete", "right", -0.5),
                           (20, "≤20%: large changes only", "left", 0.5)):
        ax.axvline(x, color=GOLD, lw=1.5, ls=(0, (4, 3)), zorder=0)
        ax.text(x + dx, len(r) - 0.45, txt, fontsize=8, color=INK, va="bottom", ha=ha)

    ax.set_xlim(0, max(45, r.mdc95_pct.max() + 6))
    ax.set_ylim(-0.6, len(r) + 0.15)
    ax.set_xlabel("Smallest real change for one thrower (MDC95, % of group mean)", fontsize=9, color=MUTED)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(axis="x", colors=MUTED, labelsize=8)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#D9D5CA", lw=0.6, zorder=-1)
    ax.set_axisbelow(True)

    fig.suptitle("Angles and ball speed catch small changes; arm loads need ~30%",
                 x=0.02, ha="left", fontsize=13, fontweight="bold", color=INK)
    fig.text(0.02, 0.905, "Dominant arm, 6 novice throwers, week-5 sessions as test–retest · ICC(2,1) on session means",
             fontsize=8.5, color=MUTED)
    fig.text(0.02, 0.015, "Data: Ozkaya et al. 2018, Scientific Data (CC0) · Emerson Performance · Emerson Jimenez",
             fontsize=7.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 0.9))
    out = os.path.join(res_dir, "figures", "mdc_dominant.png")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, facecolor=PAPER)
    return out


if __name__ == "__main__":
    print(main(sys.argv[1] if len(sys.argv) > 1 else "results"))
