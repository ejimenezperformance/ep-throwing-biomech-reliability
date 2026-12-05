"""Per-throw kinematic metrics for one subject.

Métricas cinemáticas por lanzamiento para un sujeto.
Usage: python -m src.run_kinematics data/raw/S1 R
(R = dominant arm is right; non-dominant throws use the other arm.)
"""
from __future__ import annotations

import glob
import re
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.io_c3d import read_c3d  # noqa: E402
from src.arm_kinetics import arm_inverse_dynamics  # noqa: E402
from src.events import detect_unloading, vertical_grf  # noqa: E402
from src.signal_processing import fill_gaps, butter_lowpass  # noqa: E402
from src.model import (ThrowModel, elbow_flexion, shoulder_ext_rotation, shoulder_abduction,  # noqa: E402
                       axial_velocity, segment_speed_about_own_y)

CUTOFF_HZ = 13.0  # residual analysis medians 11.5-14 Hz by segment (README, results/residual_analysis.csv)
KEY = ["LASI", "RASI", "LPSI", "RPSI", "C7", "T8", "STRN", "XIPH"]


def clean_markers(M: np.ndarray, fs: float) -> np.ndarray:
    M = M.copy()
    for j in range(M.shape[1]):
        for c in range(3):
            x = fill_gaps(M[:, j, c])
            M[:, j, c] = butter_lowpass(x, CUTOFF_HZ, fs) if not np.isnan(x).any() else x
    return M


def static_for(folder: str, hand: str) -> str | None:
    """Static calibration trial. Per the Trial Information key, N = anatomical position and
    D = Gates et al. (2016) pose (not dominant / non-dominant). Prefer N for both arms."""
    for tag in ("N", "D"):
        files = sorted(glob.glob(os.path.join(folder, f"*_static_*_{tag}.c3d")))
        if files:
            return files[-1]
    return None


def metrics_for(path: str, static: dict, arm: str, body_weight_n: float, swap: str = "auto") -> dict:
    tr = read_c3d(path)
    fs = tr["point_rate"]
    raw_gap = np.isnan(tr["markers"][:, :, 0])
    tr["markers"] = clean_markers(tr["markers"], fs)
    m = ThrowModel(static, arm, swap=swap).build(tr)
    ev = tr["events"]
    start = int(round(ev["Foot Strike"][0] * fs))
    rel = int(round(ev["Event"][0] * fs))
    w = slice(start, min(rel + 10, len(m["gh"])))

    ef = elbow_flexion(m["ejc"], m["gh"], m["wjc"])
    er = shoulder_ext_rotation(m["thorax"], m["humerus"], m["forearm"], m["sign"])
    ab = shoulder_abduction(m["thorax"], m["gh"], m["ejc"])
    pv = np.abs(axial_velocity(m["pelvis"], fs))
    tv = np.abs(axial_velocity(m["thorax"], fs))
    ext = -np.gradient(ef, 1 / fs)
    hir = np.abs(segment_speed_about_own_y(m["humerus"], fs))

    A, AL = tr["analog"], tr["analog_labels"]
    rear = vertical_grf(A[AL.index("Fz2")])
    lead = vertical_grf(A[AL.index("Fz1")])
    afs = tr["analog_rate"]
    off = detect_unloading(rear, afs)
    k = lambda arr: int(np.nanargmax(arr[w])) + start
    kp, kt, ke, km = k(pv), k(tv), k(ext), k(er)
    ms = lambda i: (i - rel) / fs * 1000

    # kinetics (throwing arm), window movement start -> release
    mass = body_weight_n / 9.81
    kin = arm_inverse_dynamics(m, mass, rel)
    # window: 100 ms before max external rotation up to the frame before release.
    # A window ending at MER + 20 ms cut off the true peak in subjects whose load keeps
    # rising until release (Subject 2); the release frame itself is excluded.
    w0 = max(start, km - int(0.100 * fs))
    win = slice(w0, rel)
    # varus = moment about the elbow floating axis, mirrored for the left arm
    varus = kin["elbow_varus_axis_moment"][win] * m["sign"]
    sh_ir = kin["shoulder_moment_h"][win, 1] * m["sign"]

    L = {l: i for i, l in enumerate(tr["labels"])}
    key_gap = max(raw_gap[w, L[c]].mean() for c in KEY) * 100
    return dict(
        mer_deg=er[km], mer_ms=ms(km), abd_at_mer_deg=ab[km],
        peak_pelvis_dps=pv[kp], peak_pelvis_ms=ms(kp),
        peak_trunk_dps=tv[kt], peak_trunk_ms=ms(kt),
        peak_elbow_ext_dps=ext[ke], peak_elbow_ext_ms=ms(ke),
        peak_hum_ir_dps=hir[k(hir)],
        p2d_sequence=bool(kp <= kt <= ke),
        rear_off_ms=None if off is None else (off / afs - rel / fs) * 1000,
        peak_lead_vgrf_bw=lead[int(start / fs * afs): int(rel / fs * afs) + 1].max() / body_weight_n,
        elbow_varus_at_mer_nm=float(kin["elbow_varus_axis_moment"][km] * m["sign"]),
        shoulder_ir_at_mer_nm=float(kin["shoulder_moment_h"][km, 1] * m["sign"]),
        peak_at_window_end=bool(int(np.nanargmax(varus)) >= len(varus) - 2),
        peak_elbow_varus_nm=float(np.nanmax(varus)),
        peak_elbow_varus_ms=(int(np.nanargmax(varus)) + w0 - rel) / fs * 1000,
        peak_shoulder_ir_nm=float(np.nanmax(sh_ir)),
        peak_shoulder_ir_ms=(int(np.nanargmax(sh_ir)) + w0 - rel) / fs * 1000,
        gh_score_rms_mm=m["gh_rms"] * 1000,
        static_label_fix=m["swapped_labels"],
        extension_sign_ok=m["extension_sign_ok"],
        max_key_gap_pct=key_gap,
    )


def main(folder: str, dominant_arm: str = "R") -> pd.DataFrame:
    other = "L" if dominant_arm == "R" else "R"
    rows = []
    for sess in sorted(glob.glob(os.path.join(folder, "*"))):
        if not os.path.isdir(sess):
            continue
        for hand in ("DP", "NDP"):
            sp = static_for(sess, hand)
            if sp is None:
                continue
            st = read_c3d(sp)
            A, AL = st["analog"], st["analog_labels"]
            bw = float((vertical_grf(A[AL.index("Fz1")]) + vertical_grf(A[AL.index("Fz2")])).mean())
            arm = dominant_arm if hand == "DP" else other
            files = sorted(glob.glob(os.path.join(sess, f"*_{hand}_*.c3d")))

            def run(swap):
                out = []
                for f in files:
                    name = os.path.basename(f)[:-4]
                    # tolerant of stray underscores in file names (e.g. S3_NDP_01__WO)
                    mt = re.match(r"S\d+_N?DP_(\d+)_+(.*)$", name)
                    num, tag = mt.group(1), mt.group(2)
                    row = dict(subject=os.path.basename(folder), session=os.path.basename(sess), hand=hand,
                               throw=int(num), tag=tag, warmup=tag.startswith("W"))
                    try:
                        row.update(metrics_for(f, st, arm, bw, swap=swap))
                    except Exception as e:  # keep going, log the failure
                        row["error"] = repr(e)
                    out.append(row)
                return out

            # epicondyle labels belong to the session's static trial, so decide per session:
            # swap only if most throws show elbow extension with the wrong sign.
            probe = run("no")
            ok = [r.get("extension_sign_ok") for r in probe if "extension_sign_ok" in r]
            if ok and sum(not v for v in ok) > len(ok) / 2:
                rows.extend(run("yes"))
            else:
                rows.extend(probe)
    df = pd.DataFrame(rows)
    info_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "trial_info.csv")
    if os.path.exists(info_path):
        info = pd.read_csv(info_path)
        info = info[info.subject == os.path.basename(folder.rstrip("/"))]
        assert not info.duplicated(["session", "hand", "throw"]).any(), "duplicate trial info rows"
        df = df.merge(info, on=["subject", "session", "hand", "throw"], how="left")
        df["exclude_all"] = df["exclude_all"].fillna(True).astype(bool)
        df["exclude_grf"] = df["exclude_grf"].fillna(False).astype(bool)
        df.loc[df.exclude_grf, ["peak_lead_vgrf_bw", "rear_off_ms"]] = np.nan
    else:
        df["exclude_all"] = df["warmup"]
    # session order: 1w1d < 1w2d < ... < 5w3d
    df["session_idx"] = df.session.str.extract(r"(\d)w(\d)d").astype(int).pipe(lambda x: (x[0] - 1) * 3 + x[1])
    return df


if __name__ == "__main__":
    folder = sys.argv[1]
    arm = sys.argv[2] if len(sys.argv) > 2 else "R"
    out = main(folder, arm)
    os.makedirs("results", exist_ok=True)
    out.to_csv(f"results/kinematics_{os.path.basename(folder.rstrip('/'))}.csv", index=False)
    print(out.head())
