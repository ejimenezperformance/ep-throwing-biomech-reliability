"""Synthetic tests with known answers, in both directions.

Pruebas con datos sintéticos de respuesta conocida, en las dos direcciones.
"""
import numpy as np
import pytest

from src.signal_processing import fill_gaps, butter_lowpass, residual_analysis
from src.events import time_normalize
from src.kinematics import segment_frame, relative_rotation, angular_velocity, kinematic_sequence
from src.kinetics import segment_step
from src.reliability import icc_2_1, sem, mdc95

FS = 200.0
t = np.arange(0, 2, 1 / FS)


# --- signal processing ---
def test_fill_gaps_recovers_smooth_signal():
    x = np.sin(2 * np.pi * 1 * t)
    y = x.copy()
    y[100:105] = np.nan
    assert np.allclose(fill_gaps(y)[100:105], x[100:105], atol=1e-3)


def test_fill_gaps_leaves_long_gaps():
    y = np.sin(t)
    y[50:80] = np.nan
    assert np.isnan(fill_gaps(y, max_gap=10)[50:80]).all()


def test_lowpass_removes_noise_keeps_signal():
    clean = np.sin(2 * np.pi * 2 * t)
    noisy = clean + 0.2 * np.sin(2 * np.pi * 60 * t)
    out = butter_lowpass(noisy, 10, FS)
    assert np.abs(out - clean)[20:-20].max() < 0.02


def test_residual_cutoff_between_signal_and_noise():
    rng = np.random.default_rng(1)
    x = np.sin(2 * np.pi * 3 * t) + 0.05 * rng.standard_normal(len(t))
    fc, _, _ = residual_analysis(x, FS)
    assert 3 <= fc <= 25


# --- events ---
def test_time_normalize_endpoints():
    x = np.linspace(0, 10, 50)
    out = time_normalize(x, 10, 40)
    assert out[0] == pytest.approx(x[10]) and out[-1] == pytest.approx(x[40]) and len(out) == 101


# --- kinematics ---
def _rotating_frames(rate_dps):
    ang = np.radians(rate_dps) * t
    o = np.zeros((len(t), 3))
    ax = np.column_stack([np.cos(ang), np.sin(ang), np.zeros_like(t)])
    pl = np.column_stack([-np.sin(ang), np.cos(ang), np.zeros_like(t)])
    return segment_frame(o, ax, pl)


def test_angular_velocity_known_rate():
    w = angular_velocity(_rotating_frames(90), FS)
    assert np.allclose(w[5:-5, 2], 90, atol=0.5)


def test_relative_rotation_identity():
    R = _rotating_frames(45)
    rel = relative_rotation(R, R)
    assert np.allclose(rel, np.eye(3), atol=1e-9)


def _bump(center):
    return np.exp(-((np.arange(200) - center) ** 2) / 50)


def test_sequence_proximal_to_distal_detected():
    seq = kinematic_sequence({"pelvis": _bump(80), "trunk": _bump(100), "arm": _bump(120)}, FS)
    assert seq["proximal_to_distal"] and seq["lag_ms"]["pelvis->trunk"] == pytest.approx(100)


def test_sequence_out_of_order_detected():
    seq = kinematic_sequence({"pelvis": _bump(110), "trunk": _bump(100), "arm": _bump(120)}, FS)
    assert not seq["proximal_to_distal"]


# --- kinetics: static hanging segment must carry its own weight ---
def test_static_segment_balances_gravity():
    n = 10
    z = np.zeros((n, 3))
    R = np.repeat(np.eye(3)[None], n, axis=0)
    F, M = segment_step(2.0, np.eye(3) * 0.01, R, z, z, z,
                        np.tile([0, 0, 0.2], (n, 1)), np.tile([0, 0, -0.2], (n, 1)), z, z)
    assert np.allclose(F[:, 2], 2.0 * 9.81) and np.allclose(M, 0)


def test_horizontal_segment_needs_moment():
    n = 5
    z = np.zeros((n, 3))
    R = np.repeat(np.eye(3)[None], n, axis=0)
    r_prox = np.tile([-0.2, 0, 0], (n, 1))  # joint 0.2 m to the left of the COM
    F, M = segment_step(2.0, np.eye(3) * 0.01, R, z, z, z, r_prox, -r_prox, z, z)
    assert np.allclose(np.abs(M[:, 1]), 2.0 * 9.81 * 0.2)


# --- reliability ---
def test_icc_high_for_stable_subjects():
    rng = np.random.default_rng(0)
    true = rng.normal(100, 15, 20)
    data = true[:, None] + rng.normal(0, 1, (20, 3))
    assert icc_2_1(data) > 0.95


def test_icc_low_for_pure_noise():
    rng = np.random.default_rng(0)
    data = rng.normal(100, 15, (20, 3))
    assert icc_2_1(data) < 0.3


def test_mdc_grows_with_noise():
    rng = np.random.default_rng(0)
    true = rng.normal(100, 15, 20)[:, None]
    low = mdc95(sem(true + rng.normal(0, 1, (20, 3))))
    high = mdc95(sem(true + rng.normal(0, 8, (20, 3))))
    assert high > low


# --- force-based events ---
from src.events import detect_unloading, vertical_grf


def test_unloading_detected_at_known_frame():
    f = np.r_[np.full(500, 300.0), np.full(300, 0.0)]
    assert detect_unloading(f, 1000) == 500


def test_unloading_ignores_short_dip():
    f = np.r_[np.full(500, 300.0), np.full(10, 0.0), np.full(300, 300.0)]
    assert detect_unloading(f, 1000) is None


def test_vertical_grf_sign():
    assert vertical_grf(np.array([-500.0]))[0] == 500.0


def test_fill_gaps_almost_empty_marker_is_left_alone():
    y = np.full(100, np.nan)
    y[10] = 1.0
    assert np.isnan(fill_gaps(y)).sum() == 99


def test_rotating_rod_centripetal_force():
    """Rod spinning about a vertical pivot at constant omega: horizontal pivot force = m w^2 r."""
    n, fs, w, r, m = 400, 200.0, 2 * np.pi, 0.3, 1.5
    th = w * np.arange(n) / fs
    com = np.column_stack([r * np.cos(th), r * np.sin(th), np.zeros(n)])
    acc = np.gradient(np.gradient(com, 1 / fs, axis=0), 1 / fs, axis=0)
    R = np.stack([np.column_stack([np.cos(th), np.sin(th), 0 * th]),
                  np.column_stack([-np.sin(th), np.cos(th), 0 * th]),
                  np.tile([0, 0, 1.0], (n, 1))], axis=-1)
    omega = np.tile([0, 0, w], (n, 1))
    z = np.zeros((n, 3))
    F, M = segment_step(m, np.eye(3) * 0.01, R, acc, omega, z, -com, com, z, z)
    horiz = np.linalg.norm(F[5:-5, :2], axis=1)
    assert np.allclose(horiz, m * w ** 2 * r, rtol=1e-3)
    assert np.allclose(F[5:-5, 2], m * 9.81)
