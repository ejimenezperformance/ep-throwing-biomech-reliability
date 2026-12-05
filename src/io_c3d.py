"""Read C3D files: marker trajectories, force plates and events.

Leer archivos C3D: trayectorias de marcadores, force plates y eventos.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np


def read_c3d(path: str | Path) -> dict:
    """Return markers (n_frames, n_markers, 3) in meters, marker labels, rates,
    analog data and events. Missing markers become NaN.
    """
    import ezc3d  # imported here so the tests run without it

    c = ezc3d.c3d(str(path))
    pts = c["data"]["points"][:3]  # (3, n_markers, n_frames)
    resid = c["data"]["meta_points"]["residuals"][0]
    pts = np.where(resid[None] < 0, np.nan, pts)
    units = c["parameters"]["POINT"]["UNITS"]["value"][0]
    scale = 0.001 if units.lower() == "mm" else 1.0
    markers = np.transpose(pts, (2, 1, 0)) * scale

    events = {}
    ev = c["parameters"].get("EVENT", {})
    if "LABELS" in ev:
        times = np.asarray(ev["TIMES"]["value"])[1]
        for label, tm in zip(ev["LABELS"]["value"], times):
            events.setdefault(label.strip(), []).append(float(tm))

    return {
        "markers": markers,
        "labels": [s.strip() for s in c["parameters"]["POINT"]["LABELS"]["value"]],
        "point_rate": float(c["header"]["points"]["frame_rate"]),
        "analog": c["data"]["analogs"][0],
        "analog_labels": [s.strip() for s in c["parameters"]["ANALOG"]["LABELS"]["value"]],
        "analog_rate": float(c["header"]["analogs"]["frame_rate"]),
        "events": events,
    }


def gap_report(markers: np.ndarray, labels: list[str]) -> list[tuple[str, float]]:
    """Percent of missing frames per marker, sorted from worst to best."""
    pct = np.isnan(markers[:, :, 0]).mean(axis=0) * 100
    return sorted(zip(labels, pct.round(1)), key=lambda x: -x[1])
