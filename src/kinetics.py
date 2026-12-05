"""Inverse dynamics (Newton-Euler), distal to proximal.

Dinámica inversa (Newton-Euler), de distal a proximal.

Plan:
1. Segment inertial parameters from anthropometrics (de Leva 1996 adjustments of
   Zatsiorsky-Seluyanov) — verify the table against the publisher before use.
2. Lower limb: start from the force plate (GRF + center of pressure) at the foot.
3. Throwing arm: start from the hand (ball mass as an external load until release).
4. Report joint moments normalized to body weight x height.

This module first implements the 2D/3D single-segment step, tested on a synthetic
pendulum with a known analytic answer, then chains segments.
"""
from __future__ import annotations

import numpy as np

G = np.array([0.0, 0.0, -9.81])


def segment_step(
    mass: float,
    I_local: np.ndarray,
    R: np.ndarray,
    com_acc: np.ndarray,
    omega: np.ndarray,
    alpha: np.ndarray,
    r_prox: np.ndarray,
    r_dist: np.ndarray,
    F_dist: np.ndarray,
    M_dist: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """One Newton-Euler step for a single segment (all vectors in the lab frame, per frame).

    mass: kg; I_local: (3,3) inertia about COM in the segment frame; R: (n,3,3) segment
    orientation; com_acc: (n,3) m/s^2; omega, alpha: (n,3) rad/s, rad/s^2;
    r_prox, r_dist: (n,3) vectors from COM to proximal / distal joint centers;
    F_dist, M_dist: (n,3) force and moment applied BY the distal segment (or ground) ON this one.

    Returns (F_prox, M_prox): force and moment the proximal segment applies on this one.
    """
    F_prox = mass * com_acc - mass * G - F_dist
    I_lab = np.einsum("nij,jk,nlk->nil", R, I_local, R)
    Iw = np.einsum("nij,nj->ni", I_lab, omega)
    dH = np.einsum("nij,nj->ni", I_lab, alpha) + np.cross(omega, Iw)
    M_prox = dH - M_dist - np.cross(r_dist, F_dist) - np.cross(r_prox, F_prox)
    return F_prox, M_prox
