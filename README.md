# EP Throwing Biomechanics Reliability

**Decision question:** Which throwing biomechanics metrics are reliable enough to drive player-development decisions?

**Pregunta de decisión:** ¿Qué métricas biomecánicas del lanzamiento son lo bastante fiables para tomar decisiones de desarrollo de jugadores?

> Status: work in progress. Results will appear here (headline, key table and figure) once the pipeline runs on the full dataset.
> Estado: en construcción. Los resultados (titular, tabla clave y gráfico) aparecerán aquí cuando el pipeline corra con el dataset completo.

---

## Headline (6 of 7 subjects) / Titular (6 de 7 sujetos)

**Joint angles and ball speed can detect small changes in one thrower; arm loads have to change by about 30% before the change is real.**
**Los ángulos y la velocidad de la pelota detectan cambios pequeños en un lanzador; las cargas del brazo tienen que cambiar cerca de un 30% para que el cambio sea real.**

![Smallest real change per metric](results/figures/mdc_dominant.png)

Dominant arm, the three week-5 sessions as test–retest (ICC(2,1) on session means; S1, S2, S3, S5, S6, S7):

| Metric | ICC [95% CI] | MDC95 | MDC95 as % of mean | Individual decisions? |
|---|---|---|---|---|
| Max shoulder ER (°) | 0.98 [0.80, 0.99] | 7.3° | 6% | Yes |
| Ball speed, radar (km/h) | 0.95 [0.60, 0.99] | 4.6 km/h | 10% | Yes |
| Shoulder abduction at MER (°) | 0.96 [0.81, 0.98] | 9.0° | 10% | Yes |
| Peak lead-leg vertical GRF (BW) | 0.84 [0.46, 0.94] | 0.07 BW | 7% | Yes |
| Peak pelvis ang. vel. (°/s) | 0.98 [0.90, 0.99] | 56 °/s | 18% | Large changes only |
| Peak trunk ang. vel. (°/s) | 0.94 [0.74, 0.98] | 80 °/s | 17% | Large changes only |
| Peak elbow ext. vel. (°/s) | 0.88 [0.67, 0.92] | 245 °/s | 19% | Large changes only |
| Peak elbow varus moment (%BW·H) | 0.88 [0.53, 0.94] | 0.44 | 31% | Group trends only |
| Peak shoulder IR moment (%BW·H) | 0.88 [0.14, 0.96] | 0.46 | 33% | Group trends only |
| Peak humeral IR vel. (°/s) | 0.92 [−0.12, 0.96] | 494 °/s | 38% | Group trends only |

Following Koo & Li (2016), reliability is judged on the 95% CI rather than the point estimate: by that rule only pelvis velocity, max ER and shoulder abduction (lower bound ≥ 0.80) are at least "good"; most other metrics span "poor/moderate to excellent" (`band_ci` in `results/reliability_DP.csv`).

`CONFIRMED`: the MDC95 values. The ICCs are high partly because novice throwers differ a lot from each other, and with 6 subjects the subject-bootstrap CIs are wide, so the MDC95 is the number to use for decisions. Moments are normalised with each subject's mass and height from the paper's Table 1 (the force-plate body mass matches Table 1 within 0.1 kg for all six).

Non-dominant arm: lower reliability (elbow extension velocity ICC 0.49; ball speed MDC95 17% of the mean).

### Each thrower changed differently / Cada lanzador cambió distinto (week 1 → week 5, dominant arm)

| Subject | Hand | Ball speed (km/h) | Peak trunk vel. (°/s) | Max ER (°) | r trunk vs speed |
|---|---|---|---|---|---|
| S1 | R | 48.1 → 60.1 **C** | 373 → 502 **C** | 120 → 119 | 0.62 |
| S2 | L | 41.3 → 45.8 **C** | 367 → 412 **C** | 122 → 128 **C** | 0.20 |
| S3 | R | 44.8 → 36.3 **C** (slower) | 424 → 295 **C** | 125 → 120 **C** | 0.61 |
| S5 | R | 43.8 → 48.0 **C** | 267 → 422 **C** | 101 → 106 **C** | 0.35 |
| S6 | R | 44.3 → 46.2 | 609 → 584 | 96 → 103 **C** | 0.05 |
| S7 | R | 46.7 → 53.4 **C** | 537 → 609 **C** | 147 → 152 | 0.20 |

**C** = CONFIRMED change (Benjamini-Hochberg q < 0.05 and larger than that subject's session-mean MDC95). Correlations are across throws within each subject, not causal.

`INTERPRETATION`: four throwers got faster, one did not change and one got slower. In all 5 subjects whose ball speed changed, trunk speed moved in the same direction, but throw to throw it tracked ball speed well in only two (S1, S3). Practice moves people differently, and a metric that explains one athlete's velocity may not explain another's.

Event note: the dataset defines ball release as the frame when the ball–hand distance has grown 10%, i.e. slightly after the true release. This is why the elbow-extension peak can fall just after the labelled release and why many arm-load peaks fall on the last frame before it.

### External check / Verificación externa

The dataset authors published Spearman correlations between ball speed and peak kinematics for the first and last week (Ozkaya et al., ISBS Proceedings, 2017; journal version: Korean J Sport Biomech 27:19–23, DOI 10.5103/KJSB.2017.27.1.19). Only fragments of their results table could be read (the full text was not reachable), so this is a partial check, and the table's throwing hand is not fully clear from the readable text (the abstract mentions the non-dominant side).

| Correlation with ball speed | Authors, week 1 → last week | This repo, non-dominant arm | This repo, dominant arm |
|---|---|---|---|
| Max shoulder external rotation | NS → −0.18 (p = .005) | −0.07 (NS) → −0.33 (p < .001) | 0.19 → 0.18 |
| Peak shoulder internal-rotation velocity | −0.16 → 0.14 | 0.42 → 0.70 | 0.32 → 0.79 |

- Max ER: same pattern on the non-dominant arm (no relation in week 1, a negative one by the last week). `CONFIRMED` partial replication.
- Internal-rotation velocity: **not reproduced.** This repo measures the humerus's own spin about its long axis in the lab frame, which also carries trunk rotation; the authors most likely differentiated a shoulder joint angle. Different quantities, and this is also the noisiest metric here (CV > 20%). `INTERPRETATION`: the definition, not an error, is the likely cause, but this could not be checked without their full methods.

Script: `src/external_check.py`.

### Filter cutoff / Frecuencia de corte

Winter's residual analysis on 72 dominant throws (12 per subject, 3 axes of 2 markers per segment) gives median cutoffs of 14 Hz (hand), 13.5 Hz (upper arm), 13 Hz (forearm), 12.5 Hz (trunk) and 11.5 Hz (pelvis). A single 13 Hz low-pass is used for all markers (`results/residual_analysis.csv`).
Sensitivity on 45 throws (S1, S2, S5): with 10 Hz instead of 13 Hz, peak shoulder IR moment drops a median 7.9% and peak elbow extension velocity 7.1%; with 16 Hz they rise 3.6% and 4.0%. Max ER and trunk velocity change less than 0.5% (`results/cutoff_sensitivity.csv`). Arm-load values depend on the filter by a margin smaller than their MDC95 (about 30%).

**Subject 4 not included:** its archive (~0.4 GB) could not be transferred to the analysis environment. The exclusion is for a technical reason, not data quality; the pipeline runs on S4 unchanged (`python -m src.run_kinematics data/raw/S4 R`).
**El sujeto 4 no se incluye** porque su archivo no se pudo transferir; no es por calidad de datos.

## Data / Datos

Ozkaya G, Jung HR, Jeong IS, et al. *Three-dimensional motion capture data during repetitive overarm throwing practice.* Scientific Data 5:180272 (2018). DOI: 10.1038/sdata.2018.272

- License / Licencia: **CC0** (figshare, Springer Nature).
- 7 participants (novice throwers), 3 sessions/week for 5 weeks, 15 dominant + 15 non-dominant throws per session.
- 7 participantes (sin experiencia lanzando), 3 sesiones por semana durante 5 semanas, 15 lanzamientos con la mano dominante y 15 con la no dominante por sesión.
- Markers at 200 Hz, two AMTI force plates at 1000 Hz, labeled events (foot strike, ball release, foot off), radar ball speed per throw.

**Scope / Alcance:** the participants are novice throwers, not elite pitchers. This repo demonstrates the pipeline and the reliability method; it makes no claims about MLB pitchers.
Los participantes no son pitchers de élite. El repo demuestra el pipeline y el método de fiabilidad; no hace afirmaciones sobre pitchers de MLB.

Raw files are not committed (`.gitignore`). Download instructions: `docs/DATA.md`.

---

## Pipeline

| # | Module | What it does / Qué hace |
|---|--------|------------------------|
| 1 | `src/io_c3d.py` | Read C3D markers + force plates, report gaps / Leer C3D y reportar huecos |
| 2 | `src/signal_processing.py` | Gap fill, residual analysis, Butterworth low-pass / Relleno de huecos, análisis residual, filtro |
| 3 | `src/events.py` | Rear-foot off from force plate, time normalization / Eventos y normalización |
| 4 | `src/kinematics.py`, `src/model.py` | Segment frames (static calibration + SCoRE shoulder centre), joint angles, angular velocities, kinematic sequence / Cinemática |
| 5 | `src/kinetics.py`, `src/arm_kinetics.py` | Newton-Euler inverse dynamics, hand (+ ball) → forearm → upper arm, de Leva female inertial parameters / Dinámica inversa del brazo |
| 6 | `src/reliability.py` | ICC(2,1), SEM, MDC95 across sessions and throws / Fiabilidad |
| 7 | `src/run_kinematics.py`, `src/within_subject.py` | Per-throw metrics, within-subject consistency and change / Métricas por lanzamiento y cambio intra-sujeto |

Every module is tested on synthetic data with a known answer, in both directions (`tests/`).
Cada módulo se prueba con datos sintéticos de respuesta conocida, en las dos direcciones.

## Variable selection / Selección de variables

Variables are chosen **before** looking at the data, from the throwing literature, and listed in `docs/VARIABLES.md`. Transverse-plane moments at the ankle and knee are excluded a priori: with the foot on the ground those joints barely rotate in that plane, so their variance is mostly measurement and modeling noise.

Las variables se eligen **antes** de ver los datos y quedan listadas en `docs/VARIABLES.md`. Los momentos del plano transverso en tobillo y rodilla se excluyen de antemano porque su varianza es sobre todo ruido.

## Labels / Etiquetas

- `CONFIRMED`: comes from the data and the statistical test.
- `INTERPRETATION`: biomechanical reading or hypothesis.

## References / Referencias

All references are listed and checked in [`docs/REFERENCES.md`](docs/REFERENCES.md) (DOI included only when confirmed).

## Corrections log / Registro de correcciones

- **v0.2:** the C3D event labeled `Foot Strike` is movement start, not front-foot contact; the lead foot stays planted. Stride length and "at foot strike" variables were removed and phases redefined (`docs/DATA_AUDIT.md`).
  El evento `Foot Strike` es el inicio del movimiento, no el contacto del pie delantero. Se eliminaron las variables de zancada y se redefinieron las fases.

- **v0.4:** elbow varus was first read on the forearm-frame anterior axis, which mixes in forearm pronation and gave near-zero values at max external rotation. It now uses the elbow joint coordinate system floating axis (humerus flexion axis × forearm long axis).
  El varo del codo se medía en un eje que mezclaba la pronación; ahora usa el eje flotante del sistema articular del codo.

- **v0.5:** static trials `D`/`N` were read as dominant/non-dominant; the dataset key says `D` = Gates et al. (2016) pose and `N` = anatomical position. Both arms now calibrate from the anatomical static. This moved peak elbow varus from 14.0 to 16.3 Nm (calibration sensitivity, reported). Trial Information codes and radar ball speed are now merged.
  Las estáticas `D`/`N` no significan dominante/no dominante: `N` es la posición anatómica y ahora se usa para ambos brazos.

- **v0.6:** (1) the kinetic peak window ended at MER + 20 ms and cut off peaks in S2, whose load keeps rising until release; it now runs from MER − 100 ms to the frame before release. (2) Epicondyle labels were swapped in the S2 session `2w3d` static trial (elbow extension had the wrong sign); a per-session check now detects this from the throw itself and swaps the labels when most throws in the session fail it. A static-pose geometric check was tried first and dropped because it flagged correct sessions.
  (1) Se amplió la ventana del pico de carga hasta la liberación. (2) Se detectan etiquetas de epicóndilos invertidas en la estática de una sesión (S2, 2w3d) y se corrigen.

- **v0.7:** file-name parsing made tolerant of a stray double underscore (`S3_NDP_01__WO`). S3 and S7 added; multi-subject reliability (`src/reliability_multi.py`).

- **v1.1:** partial external check against the dataset authors' published correlations (max ER pattern reproduced; humeral internal-rotation velocity not reproduced, reported).
- **v1.0:** references checked against publishers/indexes; ICC bands now also reported on the 95% CI as Koo & Li recommend. Forearm longitudinal and hand radii of gyration (de Leva) remain unconfirmed and are flagged.
- **v0.9:** filter cutoff justified with residual analysis and a sensitivity check; README figure added.
- **v0.8:** S5 and S6 added. Arm moments also reported normalised to body weight × height using the paper's Table 1 (`data/meta/anthropometrics.csv`).

## Reproduce

```bash
pip install -r requirements.txt
pytest tests/
python -m src.trial_info data/meta/Trialinfo.xlsx
python -m src.run_kinematics data/raw/S1 R
python -m src.run_kinematics data/raw/S2 L
python -m src.within_subject results/kinematics_S1.csv DP
python -m src.reliability_multi results DP
python -m src.figures results
```

## Author / Autor

Emerson Jimenez · Emerson Performance · https://ejimenezperformance.github.io
