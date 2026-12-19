# AMS Heart - Gate 4 validation report (normal sinus rhythm animation)

Date: 2026-12-16. Gates 1, 2 and 3 are approved. Their masters stay untouched:
- Gate 3 (approved as is, no rescale): `04_High_Resolution_Master/AMS_Heart_LOD0_Master_v005.blend` and `_v005_uv.blend`
  (md5 of v005 re-checked unchanged after this stage), read-only copy in `14_Checkpoints/`.

Gate 4 candidate files:
- Animated scenes: the .blend files are 846 MB each, over the shared folder's 500 MB file limit (zstd saves almost
  nothing on vertex data). `08_Animation/` holds the motion fields, clock values and a README with the one-line rebuild
  (about 20 s, checked: the rebuilt file matches the rendered one). The beating four-chamber section is rebuilt from
  that file with the same Boolean method as the approved Gate 2/3 sections.
- Videos and stills: `10_Final_Renders/Gate4_v006/`
  - `AMS_Heart_Beating_NormalSinusRhythm_75BPM_v006.mp4` - 12.0 s, 1920x1080, 60 fps, 15 beats, front view.
  - `AMS_Heart_Cardiac_Cycle_SlowMotion_3x_v006.mp4` - 9.6 s, 1920x1080, 60 fps, 4 cycles at 3x slower, front-left view, phase labels.
  - `AMS_Heart_Beating_Section_FourChamber_v006.mp4` - 9.6 s, 1080x1260 (1080x1080 picture plus a label strip), 60 fps, 12 beats, phase labels.
  - Stills at end-diastole and end-systole; YouTube descriptions in `AMS_Heart_Gate4_YouTube_Descriptions.md`.
- Numbers: `AMS_Heart_Physiological_Parameters.json`; volume chart `AMS_Heart_Gate4_Volume_Curves.png`.
- Scripts: `13_Source_Code/ams_heart_motion.py`, `ams_heart_valve_motion.py`, `ams_heart_anim_fields_v006.py`,
  `ams_heart_anim_build_v006.py`, `ams_heart_anim_validate_v006.py`, `ams_heart_render_anim_v006.py`,
  `ams_heart_render_section_anim_v006.py`.

## How the heartbeat works
- One clock drives everything: the empty `AMS_Cardiac_Clock` holds keyframed properties (contract, twist, atrial,
  pulse, av_open, sl_open) on a 800 ms loop (75 BPM) with a Cycles modifier. Every shape key on every object reads
  one of these through a driver, so nothing can drift out of step.
- 60 fps, 48 frames per beat. Rest pose = end-diastole.
- Phases: atrial systole 0-100 ms; isovolumetric contraction 100-150; rapid ejection 150-270; reduced ejection 270-420;
  isovolumetric relaxation 420-500; rapid filling 500-620; diastasis 620-800. AV valves close (S1) at 100 ms,
  semilunar valves open at 150, close (S2) at 420, AV valves open at 500.
- Shape keys are additive deformation fields computed per vertex, not scaling:
  - Ventricles: longitudinal shortening (base descends toward a nearly fixed apex), circumferential shortening and
    radial wall thickening, weighted by region; RV bellows motion of the free wall toward the septum.
  - Torsion: base rotates -4 deg, apex +11 deg during ejection, then untwists early in relaxation.
  - Atria: shortening and appendage contraction in atrial systole; atria refill and stretch during ventricular systole.
  - Great vessels and coronary arteries/veins move as connected tubes that follow the tissue under them, with a small
    pressure pulse (main vessels 5 %, branches 3 % radius).
  - Valves: mitral and tricuspid leaflets hinge open toward the ventricle in diastole and close at S1; aortic and
    pulmonary cusps open toward the vessel in ejection and close at S2. Papillary muscles shorten with the wall and the
    chordae follow both ends.
  - Epicardial fat and valve crowns ride on the tissue under them.

## Measured results (from the model, not tuned after the fact)
Volumes are measured by taking the blood space of the rest model on a 0.8 mm grid and deforming it with the full motion.

| Chamber | Max (ml) | Min (ml) | Stroke (ml) | Ejection fraction |
|---|---|---|---|---|
| LV | 68.6 | 29.6 | 38.9 | 56.8 % (brief target about 58 %) |
| RV | 79.4 | 40.1 | 39.3 | 49.5 % |
| LA | 63.1 (end-systole) | 43.3 | 19.8 | 31 % emptying |
| RA | 62.4 (end-systole) | 44.2 | 18.2 | 29 % emptying |

- LV is largest at the end of atrial systole (frame 7, 100 ms) and smallest at end-systole (frame 26, about 420 ms),
  which matches the brief's timing. Atria are largest at end-systole and smallest after atrial contraction, as expected.
- Scaled to the brief's EDV of 120 ml, the LV stroke volume would be 68.2 ml (target about 70).
- LV and RV stroke volumes match within 1 %, so the two sides eject the same amount.
- Aorta volume ranges 73.9-86.4 ml and pulmonary trunk 44.8-55.6 ml over the beat (vessel pulse).
- Coronary arteries stay on the surface: change in gap to the tissue under them, median under 0.05 mm, 99th percentile
  0.91 mm, worst point 2.4 mm at end-systole.
- Compact LV wall keeps its volume: mean local volume ratio 0.98 at end-systole.

## Mesh quality during motion
Worst frame for each object (flipped triangles = faces turned inside out by the motion):
| Object | Worst flipped | Frame |
|---|---|---|
| Mitral anterior leaflet | 0.65 % | 34 (open) |
| Pulmonary cusps | 0.04-0.23 % | 13 (open) |
| Heart tissue | 0.16 % | 26 |
| Aortic cusps | 0.09-0.11 % | 13 |
| Cardiac veins, fat, coronary arteries, aortic crown | 0.07-0.09 % | 26 |
| Chordae | 0.01-0.05 % | 34 |
| All other valve parts and nodules | 0-0.005 % | - |

## Limits and open points (honest list)
1. Absolute size: the LV end-diastolic volume of the approved model is 68.6 ml, not 120 ml, because the Gate 3 model
   was approved at its current size with a fairly thick wall. Ejection fraction and timing match; absolute volumes do not.
2. Papillary muscles compress more than real muscle during systole (local volume ratio about 0.35).
3. The septal tricuspid leaflet opens only about 14 deg because it sits against the septum.
4. Chordal tips lag the opened leaflet edge: median 0.5-1.3 mm, 95th percentile 4.6 mm.
5. The aortic cusps move as rigid pieces with their crown; the crown itself deforms up to 4.6 mm from rigid, so the
   cusp-to-crown seam can open slightly at end-systole.
6. Semilunar cusps open about 40 deg, short of a full opening against the vessel wall.
7. Beating section: the cut-face texture is baked at rest, so its fibre pattern stretches with the wall.
8. Blood flow is not simulated; leaflets are driven by the clock, not by pressure.
9. No GPU on the cloud machine, so all rendering is on CPU at 16 samples with denoising: 1920x1080 for the outside
   views and 1080x1080 for the section. 4K animation was not attempted. Nothing was upscaled.
10. The front-left slow-motion view crops the tips of the three arch branches at the top of the frame.
11. No outside reviewer has checked the motion yet. Physiological targets come from the brief and standard textbook
    values; they were not re-checked against a specific cited source in this stage.
