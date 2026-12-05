# Data audit — Subject 1 / Auditoría de datos — Sujeto 1

Run on `S1.rar` (450 throws + 2 static trials, 15 sessions `1w1d` … `5w3d`).

## Structure / Estructura
- Markers: 70 labels at 200 Hz, mm. Three unlabeled markers (`*67`–`*69`) are ignored.
- Force plates: 2 AMTI plates (type 2), 1000 Hz, channels `Fx1…Mz2`. Fz is negative for downward load.
- **Plate 1 = lead foot, plate 2 = rear foot** in every throw (checked on dominant and non-dominant throws).
- Body weight from static trials: 536 N.
- File names: `S1_{DP|NDP}_{nn}_{tag}.c3d`. Tags come from the Trial Information key: O ok, F force plate fail, P noisy force plate, M missing marker, S start event not selectable, W warm-up, B ball release not identified, L wrong leg-arm combination.
- Statics: `D` = Gates et al. (2016) pose, `N` = anatomical position (not dominant / non-dominant).
- Ball speed in the Trial Information file is in km/h: S1 median 53 km/h (14.8 m/s), consistent with the ball-marker speed after release (13–16 m/s on the throws checked).
- All 7 subjects: 3,149 throws listed; S3 has 15 throws with the wrong leg-arm combination (L); S7 has 78 throws with force-plate issues (F/P).

## Critical finding / Hallazgo crítico
**The event labeled `Foot Strike` is NOT front-foot contact.** The paper defines it as movement start. The lead foot stays planted on plate 1 for the whole throw (heel marker moves < 3 cm); there is no stride.

**El evento `Foot Strike` NO es el contacto del pie delantero**: es el inicio del movimiento. El pie delantero no se despega; no hay zancada.

Consequences / Consecuencias:
- Removed: stride length and every "at foot strike" variable.
- Phases are redefined with events that exist in these throws:
  movement start (`Foot Strike` label) → rear-foot off (plate 2, detected) → max shoulder external rotation (kinematics) → ball release (`Event` label).
- Rear-foot off was detected in 450/450 throws: median 123 ms before release (dominant) and 52 ms before release (non-dominant).
- Peak lead-leg vertical GRF is about 1.0 BW (dominant median 1.02), as expected for a throw without a stride. This is not comparable to pitching values.

## Data quality / Calidad
In the window movement start → release, the trunk, shoulder, hand and pelvis markers are essentially complete. 6 of 225 dominant throws have a key marker > 20% missing in that window; they are flagged, not silently filled.

# Subject 2 / Sujeto 2

- Throws **left-handed** (dominant = left arm), confirmed from hand-marker speed. Body weight 539 N.
- Plate 1 is the front plate and plate 2 the rear plate for both subjects (checked with plate corners and heel positions), so plate 1 = lead foot, plate 2 = rear foot holds.
- Stance differs from S1: in non-dominant throws S2 lifts the lead foot before release (a small step), and in many dominant throws the rear foot stays down until after release. "No stride" is therefore an S1 description, not a dataset-wide rule.
- Session `2w3d`, dominant arm: epicondyle labels `LELL`/`LELM` swapped in the static trial (elbow extension came out positive in all 15 throws). Detected and corrected automatically, see README v0.6.
- 3 throws fail to process (one without a `Foot Strike` event, one without force-plate channels, one other); they are logged in `results/kinematics_S2.csv`.

# Subjects 3 and 7 / Sujetos 3 y 7

- Both throw **right-handed**. Plate 1 = front (lead) and plate 2 = rear, same as S1-S2.
- S3: 5 throws fail to process (missing events or empty markers), logged. Rear foot leaves before release in only 16% of dominant throws.
- S7: 4 throws fail, logged. Highest shoulder ER of the group (median 147°), and the GH centre fit is less tight (median 21 mm RMS vs 11-15 mm for the others).
- No epicondyle label swaps detected in S3 or S7; 2 (S3) and 6 (S7) single throws keep a wrong-sign elbow extension and stay flagged in the CSV (`extension_sign_ok`).

# Subjects 5 and 6 / Sujetos 5 y 6

- Both right-handed (matches Table 1 of the paper). No epicondyle label swaps.
- S5: 0 processing errors. Heaviest subject (73.1 kg), lowest max ER of the group with S6 (about 100°).
- S6: 2 throws fail, logged. Ball speed did not change significantly over five weeks.

# Cross-check with the paper / Verificación con el paper
- Handedness from hand-marker speed matches Table 1 for all six processed subjects.
- Body mass from the force plates in the anatomical static matches Table 1 within 0.1 kg for all six.
- Event definitions (paper): movement start = trunk–hand distance +10% (`Foot Strike` label); ball release = ball–hand distance +10% (`General`/`Event`); end = closest hand–trunk distance after follow-through (`Foot Off`).
- The authors gap-filled markers between the start and end events in Vicon Nexus, so our gap fill only acts outside that window or where they could not fill.
