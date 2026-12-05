"""Kinematics: segment coordinate systems, joint angles, angular velocity, kinematic sequence.

Cinemática: sistemas de coordenadas de segmentos, ángulos articulares, velocidad angular
y secuencia cinemática.
"""
from __future__ import annotations

import numpy as np


def segment_frame(origin: np.ndarray, axis_pt: np.ndarray, plane_pt: np.ndarray) -> np.ndarray:
    """Build a right-handed rotation matrix per frame from three points.

    origin, axis_pt, plane_pt: arrays (n_frames, 3).
    Primary axis = origin→axis_pt; the third point defines the plane.
    Returns (n_frames, 3, 3) with columns = segment x, y, z axes in the lab frame.
    """
    x = axis_pt - origin
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    tmp = plane_pt - origin
    z = np.cross(x, tmp)
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    y = np.cross(z, x)
    return np.stack([x, y, z], axis=2)


def relative_rotation(R_parent: np.ndarray, R_child: np.ndarray) -> np.ndarray:
    """Rotation of child relative to parent: R_parent^T @ R_child, per frame."""
    return np.einsum("nji,njk->nik", R_parent, R_child)


def cardan_xyz(R: np.ndarray) -> np.ndarray:
    """Cardan angles (X-Y-Z sequence) in degrees from rotation matrices (n,3,3).

    The sequence must match the joint convention (ISB recommendations). For the
    shoulder, ISB recommends Y-X-Y; implement that separately in `shoulder_angles`.
    """
    beta = np.arcsin(np.clip(R[:, 0, 2], -1, 1))
    alpha = np.arctan2(-R[:, 1, 2], R[:, 2, 2])
    gamma = np.arctan2(-R[:, 0, 1], R[:, 0, 0])
    return np.degrees(np.column_stack([alpha, beta, gamma]))


def angular_velocity(R: np.ndarray, fs: float) -> np.ndarray:
    """Angular velocity (deg/s) in the lab frame from rotation matrices via
    omega_skew = dR/dt @ R^T.
    """
    dR = np.gradient(R, 1.0 / fs, axis=0)
    W = np.einsum("nij,nkj->nik", dR, R)
    w = np.column_stack([W[:, 2, 1], W[:, 0, 2], W[:, 1, 0]])
    return np.degrees(w)


def kinematic_sequence(peaks: dict[str, np.ndarray], fs: float) -> dict:
    """Order and timing of peak angular speeds.

    peaks: {"pelvis": speed_series, "trunk": ..., "arm": ...}
    Returns peak frame, peak value, the observed order and whether it is proximal-to-distal.
    """
    expected = list(peaks.keys())
    info = {k: (int(np.nanargmax(v)), float(np.nanmax(v))) for k, v in peaks.items()}
    order = sorted(info, key=lambda k: info[k][0])
    return {
        "peak_frame": {k: info[k][0] for k in info},
        "peak_value": {k: info[k][1] for k in info},
        "order": order,
        "proximal_to_distal": order == expected,
        "lag_ms": {f"{a}->{b}": (info[b][0] - info[a][0]) / fs * 1000 for a, b in zip(expected, expected[1:])},
    }
