# Pre-registered variables / Variables definidas de antemano

Fixed before analysis. Any change after seeing the data is logged in the README corrections section.
Fijadas antes del análisis. Cualquier cambio después de ver los datos se registra en el README.

Phases / Fases: movement start → rear-foot off → max shoulder external rotation (MER) → ball release.
(See `DATA_AUDIT.md`: these are stationary-stance throws, without a stride.)

| Variable | Event / Evento | Plane | Why / Por qué |
|---|---|---|---|
| Pelvis–trunk separation (°) | Rear-foot off | Transverse | Trunk sequencing |
| Shoulder abduction (°) | MER | Frontal | Arm slot at peak cocking |
| Max shoulder external rotation (°) | MER | — | Elastic loading of the shoulder |
| Peak pelvis angular velocity (°/s) | Start → release | Transverse | Kinematic sequence |
| Peak trunk angular velocity (°/s) | Start → release | Transverse | Kinematic sequence |
| Peak elbow extension velocity (°/s) | MER → release | Sagittal | Distal segment speed |
| Kinematic sequence order & timing | Start → release | — | Proximal-to-distal transfer |
| Peak lead-leg vertical GRF (BW) | Start → release | — | Lead-leg loading |
| Rear-foot off timing (ms before release) | — | — | Weight transfer timing |
| Peak elbow varus moment (Nm, %BW·H) | MER window | — | Elbow load (kinetics) |
| Peak shoulder internal rotation moment | MER window | — | Shoulder load (kinetics) |
| Ball speed (radar) | Release | — | Outcome |

**Excluded a priori / Excluidas de antemano:** ankle and knee internal/external rotation moments (transverse plane, foot planted) — mostly measurement and modeling noise.

**Removed after data audit / Eliminadas tras la auditoría (v0.2):** stride length and all "at front-foot contact" variables — the lead foot never leaves the plate in this dataset.

Literature for each variable is added to `docs/REFERENCES.md` only after verifying it against the publisher; DOI included only if confirmed.
