# AMS Heart - Gate 4 validation report, rework v007 (normal sinus rhythm animation)

Date: 2026-12-18. Gates 1, 2 and 3 are approved; their masters are not changed (v007 is built from a copy of the
approved v005 master). The v006 report (`AMS_Heart_Validation_Report_Gate4.md`) still describes the motion model,
which v007 keeps; this report covers what changed and why.

## What the Gate 4 review asked for (2026-12-18, voice call)
1. Jitter and pixelated spots on the left atrium in the beating cross-section.
2. Vessels that looked oddly placed: check their anatomy.
3. Better heart-muscle detail.

## 1. Left atrium jitter in the beating section
Causes found in the v006 section, all fixed:

| Cause | v006 | v007 |
|---|---|---|
| The Boolean cut failed to close the cut face of the heart wall in some frames, so the inside of the atrial wall showed for one frame at a time | failed in frames 22, 25, 27, 28, 29 (cut area jumped from about 3,450 to 4,500 mm2) | closes in all 48 frames; cut area changes smoothly from 2,964 to 3,448 mm2 (`08_Animation/section_cap_check_v007.json`) |
| The pulmonary veins took only half the atrial motion and blended into the atrium over 2 mm, so the wall crumpled where they join | gain 0.5, 2 mm blend | gain 1.0, 10 mm blend, plus smoothing of the motion over a 12 mm zone at each junction (336,234 vertices; largest change 1.6 mm) |
| The cut-face texture was fixed in space while the wall moved through it, so pale outline strokes and fibre lines stood still and flickered against the moving edge | still texture | the texture moves with the wall: 48 frames, each made by mapping every point of the cut back to where it sits at rest (`ams_heart_section_warp_v007.py`) |
| Tiny slivers of fat and vessel were shaved off by the cut plane as the heart moved, appearing and vanishing frame to frame | present | pieces under 2.5 mm2 are removed after the cut |
| Pieces of the aortic arch and right pulmonary artery that lie behind the cut, with their link to the heart in front of it, floated on their own at the top of the section | present | removed in the section view only (the outside views keep them) |

Mesh folding during motion (heart tissue, worst frame 26) went down from 0.155 % to 0.135 % of triangles.

## 2. Vessel anatomy
The great vessels ran on much longer than in a heart specimen and in the reference sheets (REF_02), which show short
stubs. v007 cuts them square across their own axis and closes each wall with a clean ring:
- Brachiocephalic trunk, left common carotid and left subclavian arteries: kept 17-20 mm from the arch.
- Superior vena cava: trimmed by 8 mm. Right and left pulmonary arteries: trimmed by 11 mm and 19 mm.
- All four pulmonary veins: trimmed to stubs (about 20 mm removed from each).
- The inferior vena cava was left as approved: cutting it also cut through ventricle, fat and coronary vessels.
- Positions of the vessel origins were checked against the reference sheets and did not need moving: arch branches
  from right to left in the usual order, pulmonary trunk in front and left of the aorta, pulmonary veins into the
  back of the left atrium, SVC and IVC into the right atrium. Details in `08_Animation/AMS_Heart_LOD0_v007_trim_report.json`.

## 3. Heart-muscle detail
- Cut face: new bake with muscle bundles (fascicles) separated by thin connective-tissue lines, stronger fibre
  contrast, a deeper muscle red and softer, thinner lining bands (`ams_heart_section_textures_v007.py`).
- Outer surface: a fine fibre-direction bump on the endocardium, trabeculae and epicardium.
- Surface patterns now stay fixed to the tissue as it moves (they used to slide over the beating surface).

## Measured results (unchanged by the rework)
| Chamber | Max (ml) | Min (ml) | Stroke (ml) | Ejection fraction |
|---|---|---|---|---|
| LV | 68.6 | 29.6 | 38.9 | 56.8 % (brief target about 58 %) |
| RV | 79.4 | 40.1 | 39.3 | 49.5 % |
| LA | 63.1 | 43.3 | 19.8 | 31 % emptying |
| RA | 62.4 | 44.2 | 18.2 | 29 % emptying |
Coronary gap to the tissue under them: median under 0.05 mm, 99th percentile 0.92 mm, worst 2.4 mm at end-systole.

## Limits and open points
1. Absolute size is unchanged: LV end-diastolic volume 68.6 ml, not 120 ml (Gate 3 approved the current size).
2. The moving cut texture follows the wall in the cut plane; where the wall moves across the plane the colour is taken
   from the nearest point of the rest bake, so the pattern can drift by up to about 2.5 mm there.
3. Open points 2-6 and 8 of the v006 report still apply (papillary compression, septal leaflet opening, chordal lag,
   cusp-crown seam, 40 degree semilunar opening, no blood-flow simulation).
4. The vessel origins were compared with the user's reference sheets by eye, not measured against a cited atlas.
5. CPU rendering only: 1920x1080 for outside views, 1080x1080 for the section, 16 samples with denoising.
6. No outside reviewer has checked the motion.

## Checks run on the new renders
- Left atrium in the section video: the average frame-to-frame change in the atrium area had a spike at frames 22-23
  in v006 (14.5 and 13.8 grey levels); in v007 the change stays smooth across all 48 frames (1.1-2.8 around frames 22-30).
- Section cut area per frame: steady 2964-3448 mm2 over the beat; v006 jumped to about 4500 mm2 at frames 22, 25, 27-29.
- End-systole epicardial fat in the front view was compared with v006 frame 26: the same, not changed by the rework.
- Side-by-side picture: `10_Final_Renders/Gate4_v007/Compare_Section_Frame25_v006_vs_v007.png`.

## Outputs (10_Final_Renders/Gate4_v007/)
- AMS_Heart_Beating_NormalSinusRhythm_75BPM_v007.mp4 (12 s, 60 fps, 15 beats)
- AMS_Heart_Beating_Section_FourChamber_v007.mp4 (9.6 s, 60 fps)
- AMS_Heart_Cardiac_Cycle_SlowMotion_3x_v007.mp4 (9.6 s, 60 fps, 4 beats at one third speed)
- Stills at end-diastole and end-systole (front and section), volume curves, YouTube descriptions v007.
