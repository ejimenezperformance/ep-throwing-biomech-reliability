"""Marker model for the Ozkaya et al. (2018) marker set: segment frames for pelvis,
thorax, humerus and forearm of the throwing arm.

Modelo de marcadores: sistemas de coordenadas de pelvis, tórax, húmero y antebrazo.

Method / Método
- Anatomical landmarks only in the static trial (epicondyles ELL/ELM, wrist WRL/WRM)
  are rebuilt in each throw from the technical clusters (UP1-4, FR1-4) with a
  least-squares rigid transform (Söderkvist & Wedin).
- Glenohumeral center: functional, SCoRE-style (point fixed in both thorax and
  humerus frames), estimated per throw.
- Segment axes follow the ISB recommendations (Wu et al. 2005) in spirit:
  y = longitudinal (up / proximal), x = anterior, z = right. Verify the reference
  before publishing.
"""
from __future__ import annotations

import numpy as np

from .kinematics import angular_velocity


# ---------------------------------------------------------------- helpers
def unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def frame_from_axes(y_axis: np.ndarray, temp_z: np.ndarray) -> np.ndarray:
    """Right-handed frame with y given and z close to temp_z. Returns (n,3,3), columns x,y,z."""
    y = unit(y_axis)
    x = unit(np.cross(y, temp_z))
    z = np.cross(x, y)
    return np.stack([x, y, z], axis=-1)


def rigid_transform(A: np.ndarray, B: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Least-squares R, t with B ≈ R @ A + t. A, B: (k,3) with k >= 3 (NaN rows dropped)."""
    ok = ~(np.isnan(A).any(1) | np.isnan(B).any(1))
    A, B = A[ok], B[ok]
    if len(A) < 3:
        return np.full((3, 3), np.nan), np.full(3, np.nan)
    ca, cb = A.mean(0), B.mean(0)
    H = (A - ca).T @ (B - cb)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, cb - R @ ca


def rebuild_landmarks(static_cluster: np.ndarray, static_lm: np.ndarray, dyn_cluster: np.ndarray) -> np.ndarray:
    """static_cluster (k,3), static_lm (m,3), dyn_cluster (n,k,3) -> landmarks (n,m,3)."""
    out = np.full((dyn_cluster.shape[0], static_lm.shape[0], 3), np.nan)
    for i in range(dyn_cluster.shape[0]):
        R, t = rigid_transform(static_cluster, dyn_cluster[i])
        out[i] = (R @ static_lm.T).T + t
    return out


def cluster_frames(cluster: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Technical frame (R, origin) per frame for a marker cluster (n,k,3), relative to frame 0 geometry."""
    ref = np.nanmean(cluster, axis=0)
    n = cluster.shape[0]
    R = np.full((n, 3, 3), np.nan)
    t = np.full((n, 3), np.nan)
    for i in range(n):
        R[i], t[i] = rigid_transform(ref, cluster[i])
    return R, t


def score_center(R1, t1, R2, t2) -> tuple[np.ndarray, float]:
    """SCoRE: find p1 (in frame 1) and p2 (in frame 2) with R1 p1 + t1 = R2 p2 + t2 for all frames.
    Returns the joint center in the lab per frame (mean of both estimates) and RMS residual (m).
    """
    ok = ~(np.isnan(R1).any((1, 2)) | np.isnan(R2).any((1, 2)))
    A = np.concatenate([R1[ok], -R2[ok]], axis=2).reshape(-1, 6)
    b = (t2[ok] - t1[ok]).reshape(-1)
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    p1, p2 = sol[:3], sol[3:]
    c1 = np.einsum("nij,j->ni", R1, p1) + t1
    c2 = np.einsum("nij,j->ni", R2, p2) + t2
    rms = float(np.sqrt(np.nanmean(np.sum((c1 - c2) ** 2, axis=1))))
    return (c1 + c2) / 2, rms


# ---------------------------------------------------------------- model
class ThrowModel:
    """side: 'R' or 'L' (throwing arm)."""

    def __init__(self, static: dict, side: str, swap: str = "auto"):
        """swap: "auto" (detect per throw), "yes" (swap epicondyle labels), "no"."""
        self.side = side
        self.swap_mode = swap
        self.static = static
        self._idx = {l: i for i, l in enumerate(static["labels"])}
        self.swapped = []
        if swap == "yes":
            s_ = side
            i, j = self._idx[f"{s_}ELL"], self._idx[f"{s_}ELM"]
            self._idx[f"{s_}ELL"], self._idx[f"{s_}ELM"] = j, i
            self.swapped.append(f"{s_}ELL<->{s_}ELM")

    def _check_labels(self) -> list[str]:
        """QA: in the static trial the lateral landmark of each lateral/medial pair must lie
        on the lateral side of the thorax. Swapped labels are corrected and reported.
        Control: en la estática, el marcador lateral debe quedar del lado lateral del tórax."""
        s, sign = self.side, (1.0 if self.side == "R" else -1.0)
        right = self._s("STRN") - self._s("C7")
        up = (self._s("STRN") + self._s("C7")) / 2 - (self._s("XIPH") + self._s("T8")) / 2
        right = np.cross(right, up)
        right /= np.linalg.norm(right)
        fixed = []
        for lat, med in ((f"{s}ELL", f"{s}ELM"), (f"{s}WRL", f"{s}WRM")):
            if np.dot(self._s(lat) - self._s(med), right) * sign < 0:
                i, j = self._idx[lat], self._idx[med]
                self._idx[lat], self._idx[med] = j, i
                fixed.append(f"{lat}<->{med}")
        return fixed

    def _s(self, name):
        return np.nanmean(self.static["markers"][:, self._idx[name]], axis=0)

    def build(self, trial: dict, _retry: bool = True) -> dict:
        L = {l: i for i, l in enumerate(trial["labels"])}
        M = trial["markers"]
        g = lambda k: M[:, L[k]]
        s = self.side
        sign = 1.0 if s == "R" else -1.0

        # pelvis
        mid_asis = (g("LASI") + g("RASI")) / 2
        mid_psis = (g("LPSI") + g("RPSI")) / 2
        z_p = g("RASI") - g("LASI")
        x_p = mid_asis - mid_psis
        y_p = np.cross(z_p, x_p)
        pelvis = frame_from_axes(y_p, z_p)

        # thorax (IJ ≈ STRN, PX = XIPH)
        upper = (g("STRN") + g("C7")) / 2
        lower = (g("XIPH") + g("T8")) / 2
        y_t = upper - lower
        z_t = np.cross(g("STRN") - g("C7"), y_t)  # anterior x up -> right
        thorax = frame_from_axes(y_t, z_t)

        # throwing arm clusters
        up = M[:, [L[f"{s}UP{i}"] for i in range(1, 5)]]
        fr = M[:, [L[f"{s}FR{i}"] for i in range(1, 5)]]
        up_s = np.stack([self._s(f"{s}UP{i}") for i in range(1, 5)])
        fr_s = np.stack([self._s(f"{s}FR{i}") for i in range(1, 5)])
        el = rebuild_landmarks(up_s, np.stack([self._s(f"{s}ELL"), self._s(f"{s}ELM")]), up)
        wr = rebuild_landmarks(fr_s, np.stack([self._s(f"{s}WRL"), self._s(f"{s}WRM")]), fr)
        ell, elm = el[:, 0], el[:, 1]
        wrl, wrm = wr[:, 0], wr[:, 1]
        ejc = (ell + elm) / 2
        wjc = (wrl + wrm) / 2

        # GH centre: SCoRE between thorax and humerus cluster
        Rt_lab = thorax
        Rh_c, th_c = cluster_frames(up)
        gh, gh_rms = score_center(Rt_lab, upper, Rh_c, th_c)

        # humerus: y = EJC -> GH ; z ≈ lateral epicondyle direction (sign by side)
        z_h_temp = (ell - elm) * sign
        humerus = frame_from_axes(gh - ejc, z_h_temp)
        # forearm: y = WJC -> EJC ; z ≈ lateral (radial) wrist direction
        z_f_temp = (wrl - wrm) * sign
        forearm = frame_from_axes(ejc - wjc, z_f_temp)

        # hand: y = MC3 -> WJC ; z ≈ radial side (index metacarpal side) using MC3 vs MC5
        mc3, mc5 = g(f"{s}3MC"), g(f"{s}5MC")
        hand = frame_from_axes(wjc - mc3, (mc3 - mc5) * sign)

        # QA: elbow extension must be negative about the humerus flexion axis (z, right).
        # If the peak relative angular velocity is positive, the epicondyle labels in the
        # static trial are swapped: swap them and rebuild (checked on S1-S2, all sessions).
        w_rel = np.einsum("ni,ni->n", angular_velocity(forearm, trial["point_rate"]) - angular_velocity(humerus, trial["point_rate"]), humerus[:, :, 2])
        # look only at the 100 ms before ball release (elbow extension), not the follow-through
        fs_ = trial["point_rate"]
        rel_t = trial.get("events", {}).get("Event", [None])[0]
        if rel_t is not None:
            r = int(round(rel_t * fs_))
            seg = w_rel[max(0, r - int(0.1 * fs_)): r + 1]
        else:
            seg = w_rel
        peak = seg[np.nanargmax(np.abs(seg))]
        self.extension_sign_ok = bool(peak <= 0)
        if peak > 0 and _retry and self.swap_mode == "auto":
            i, j = self._idx[f"{s}ELL"], self._idx[f"{s}ELM"]
            self._idx[f"{s}ELL"], self._idx[f"{s}ELM"] = j, i
            self.swapped.append(f"{s}ELL<->{s}ELM")
            return self.build(trial, _retry=False)

        return dict(swapped_labels=",".join(self.swapped), extension_sign_ok=self.extension_sign_ok, pelvis=pelvis, thorax=thorax, humerus=humerus, forearm=forearm, hand=hand,
                    gh=gh, ejc=ejc, wjc=wjc, mc3=mc3, gh_rms=gh_rms,
                    ball=g("Ball") if "Ball" in L else None, fs=trial["point_rate"], sign=sign)


# ---------------------------------------------------------------- angles
def axial_velocity(R: np.ndarray, fs: float, axis_lab: int = 2) -> np.ndarray:
    """Angular velocity component about a lab axis (deg/s)."""
    return angular_velocity(R, fs)[:, axis_lab]


def segment_speed_about_own_y(R: np.ndarray, fs: float) -> np.ndarray:
    """Angular velocity about the segment's own long axis (deg/s)."""
    w = angular_velocity(R, fs)
    return np.einsum("ni,ni->n", w, R[:, :, 1])


def elbow_flexion(ejc, gh, wjc) -> np.ndarray:
    """Included-angle flexion: 0 = full extension (deg)."""
    a = unit(gh - ejc)
    b = unit(wjc - ejc)
    return 180.0 - np.degrees(np.arccos(np.clip(np.einsum("ni,ni->n", a, b), -1, 1)))


def shoulder_ext_rotation(thorax, humerus, forearm, sign: float) -> np.ndarray:
    """Shoulder external rotation (deg) as the angle of the forearm around the humeral
    long axis, measured from the thorax anterior direction projected on the plane
    perpendicular to the humerus. Common in throwing biomechanics; defined only when
    the elbow is flexed. Positive = external rotation (forearm moving back).
    """
    hy = humerus[:, :, 1]
    fa = -forearm[:, :, 1]  # elbow -> wrist
    ref = thorax[:, :, 0]   # thorax anterior
    proj = lambda v: unit(v - np.einsum("ni,ni->n", v, hy)[:, None] * hy)
    f_p, r_p = proj(fa), proj(ref)
    ang = np.degrees(np.arctan2(np.einsum("ni,ni->n", np.cross(r_p, f_p), hy), np.einsum("ni,ni->n", r_p, f_p)))
    return -ang * sign


def shoulder_abduction(thorax, gh, ejc) -> np.ndarray:
    """Elevation of the humerus relative to the thorax long axis (deg): 0 = arm down, 90 = horizontal."""
    down = -thorax[:, :, 1]
    return np.degrees(np.arccos(np.clip(np.einsum("ni,ni->n", down, unit(ejc - gh)), -1, 1)))
