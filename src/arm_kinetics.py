"""Throwing-arm inverse dynamics: hand (+ ball) -> forearm -> upper arm.

Dinámica inversa del brazo de lanzar: mano (+ pelota) -> antebrazo -> brazo.

Segment inertial parameters: de Leva (1996), female values (all participants are
female). Verified (docs/REFERENCES.md): mass fractions, COM positions, upper-arm radii
and the forearm sagittal/transverse radii. Not yet confirmed against the paper: forearm
longitudinal radius and hand radii (small effect on elbow and shoulder moments).
  upper arm 2.55 % mass, COM 57.54 % from shoulder, radii of gyration 27.8/26.0/14.8 %
  forearm   1.38 %,      COM 45.59 % from elbow,    radii 26.1/25.7/9.4 %
  hand      0.56 %,      COM 74.74 % from wrist (to MC3), radii 53.1/45.4/33.5 %
Radii order: (sagittal = about x, transverse = about z, longitudinal = about y).
Hand length runs from the wrist joint centre to the 3rd metacarpal marker (MC3),
the distal reference de Leva uses for the 74.74 % hand COM position.

Ball: 0.145 kg point mass at the MC3 marker until release, then removed.
Moments are the moment the proximal segment applies on the distal one.
Shoulder: humerus frame (y = long axis -> internal/external rotation).
Elbow: joint coordinate system — flexion axis (humerus z), floating varus/valgus axis,
forearm long axis. Signs are mirrored for the left arm (multiply by `sign`).
Peaks are taken in the arm-cocking window around max external rotation.
"""
from __future__ import annotations

import numpy as np

from .kinematics import angular_velocity
from .kinetics import segment_step

BALL_KG = 0.145
DE_LEVA_F = {
    "upper_arm": dict(mass=0.0255, com=0.5754, r=(0.278, 0.148, 0.260)),
    "forearm": dict(mass=0.0138, com=0.4559, r=(0.261, 0.094, 0.257)),
    "hand": dict(mass=0.0056, com=0.7474, r=(0.531, 0.335, 0.454)),
}


def _deriv(x: np.ndarray, fs: float) -> np.ndarray:
    return np.gradient(x, 1.0 / fs, axis=0)


def inertia_local(mass: float, length: float, r: tuple[float, float, float]) -> np.ndarray:
    """Principal moments about the COM in the segment frame (x, y=long, z)."""
    return np.diag([mass * (r[0] * length) ** 2, mass * (r[1] * length) ** 2, mass * (r[2] * length) ** 2])


def arm_inverse_dynamics(m: dict, body_mass: float, release_frame: int) -> dict:
    fs = m["fs"]
    n = len(m["gh"])
    zero = np.zeros((n, 3))
    segs = [  # (name, R, proximal joint, distal end)
        ("hand", m["hand"], m["wjc"], m["mc3"]),
        ("forearm", m["forearm"], m["ejc"], m["wjc"]),
        ("upper_arm", m["humerus"], m["gh"], m["ejc"]),
    ]
    F_dist, M_dist = zero.copy(), zero.copy()
    dist_point = None
    out = {}
    for name, R, prox, dist in segs:
        p = DE_LEVA_F[name]
        length = float(np.nanmedian(np.linalg.norm(dist - prox, axis=1)))
        mass = p["mass"] * body_mass
        com = prox + p["com"] * (dist - prox)
        acc = _deriv(_deriv(com, fs), fs)
        w = np.radians(angular_velocity(R, fs))
        alpha = _deriv(w, fs)
        I = inertia_local(mass, length, p["r"])
        if name == "hand":
            # ball as an external load at MC3 until release: force on hand = -m_ball (a - g)
            a_ball = _deriv(_deriv(dist, fs), fs)
            F_ball = -BALL_KG * (a_ball - np.array([0, 0, -9.81]))
            F_ball[release_frame + 1:] = 0
            F_dist, M_dist, dist_point = F_ball, zero.copy(), dist
        r_prox = prox - com
        r_dist = dist_point - com
        F_prox, M_prox = segment_step(mass, I, R, acc, w, alpha, r_prox, r_dist, F_dist, M_dist)
        out[name] = (F_prox, M_prox)
        # the next (more proximal) segment receives the reaction at this joint
        F_dist, M_dist, dist_point = -F_prox, -M_prox, prox

    H = m["humerus"]
    to_h = lambda v: np.einsum("nji,nj->ni", H, v)  # lab -> humerus frame
    # Joint coordinate system for the elbow (Grood & Suntay style):
    # e1 = humerus flexion axis (z), e3 = forearm long axis (y), e2 = e3 x e1 = floating
    # varus/valgus axis. Using the floating axis avoids mixing in forearm pronation.
    e1 = H[:, :, 2]
    e3 = m["forearm"][:, :, 1]
    e2 = np.cross(e3, e1)
    e2 /= np.linalg.norm(e2, axis=1, keepdims=True)
    M_el = out["forearm"][1]
    return dict(
        elbow_flexion_moment=np.einsum("ni,ni->n", M_el, e1),
        elbow_varus_axis_moment=np.einsum("ni,ni->n", M_el, e2),
        elbow_axial_moment=np.einsum("ni,ni->n", M_el, e3),
        elbow_moment_h=to_h(out["forearm"][1]),
        shoulder_moment_h=to_h(out["upper_arm"][1]),
        elbow_force_h=to_h(out["forearm"][0]),
        shoulder_force_h=to_h(out["upper_arm"][0]),
    )
