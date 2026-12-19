# AMS Heart - final validation report (Gate 5: blood flow, ECG sync, final exports)

Model: AMS Anatomy organ 001, human heart. Built from scratch in Blender 5.3 Python; no downloaded meshes.
Date: 2026-12-18. Approved so far: Gate 1 (outer form), Gate 2 (inner anatomy), Gate 3 (detail and materials, kept at
model size), Gate 4 (normal sinus rhythm motion, v007). This report covers Stages 12 to 14 and asks for Gate 5.

**What this animation is.** It is an illustrative, rule-based teaching animation. The blood flow is kinematic (drops moved
along anatomical routes at speeds set by the model's own volume changes), not computational fluid dynamics. The ECG,
pressure curves and heart sounds are textbook-shaped and synthetic. The conduction overlay uses rule-based timing, not an
electrophysiology simulation. None of it is a clinically validated simulation. No outside expert has reviewed it.

## 1. One clock for everything (Stage 12)

All outputs read one 800 ms cycle (75 BPM, 48 frames per beat at 60 fps; 144 frames per beat in the 3x slow motion).
Time 0 is the start of atrial systole.

| Event | Time in cycle | Source of the value |
|---|---|---|
| P wave starts (SA node fires) | 690 ms (-110) | rule set for this model |
| Mitral / tricuspid close, S1 (M1 / T1) | 100 / 122 ms | approved Gate 4 clock |
| Aortic and pulmonary valves open | 150 ms | approved Gate 4 clock |
| QRS | 50 to 140 ms (90 ms wide), R peak 86 ms | corrected in this stage, see 1.1 |
| T wave peak / end | 340 / 430 ms | rule set for this model |
| Aortic close A2 / pulmonary close P2 (S2) | 420 / 440 ms | approved Gate 4 clock |
| Mitral and tricuspid open | 500 ms | approved Gate 4 clock |

ECG intervals: PR 160 ms, QRS 90 ms, QT 380 ms, QTc (Bazett) 425 ms. These sit in the usual adult reference ranges
(PR 120-200, QRS under 120 ms, QTc under about 450-460 ms; Surawicz 2009, recalled citation, to re-check).

Order checks on the timeline file: QRS starts 50 ms before S1, S2 falls 10 ms before the end of the T wave, ventricular
activation finishes before the outflow valves open. Valve open/close times measured from the model's own leaflet motion
match the clock within 0 to 7 ms (largest: pulmonary close 413 ms against 420 ms).

### 1.1 Correction made during this stage

The first timeline had a 48 ms QRS, too narrow for a normal adult. I widened ventricular activation to 50-140 ms (90 ms),
moved the P wave and atrial activation so the PR interval is 160 ms, rebuilt the conduction data and re-rendered the
conduction videos. The mechanical clock approved at Gate 4 was not changed.

## 2. Blood flow (illustrative)

- 43,561 drops on 20 routes: SVC and IVC to both pulmonary arteries; each of the four pulmonary veins to the descending
  aorta and the three arch branches. About 30,600 to 32,600 drops are shown per frame.
- Oxygen-poor blood (right side) is blue; oxygen-rich blood (left side) is red.
- **Drops that crossed a closed valve: 0** in all 144 frames.
- Right-left mixing: none by construction. Routes live on side-restricted voxel graphs, and every frame is also checked
  against the moving septa and walls. Intact septa, no shunts.
- Stroke volume carried by the drops: right 38.0 ml, left 37.4 ml (model chambers: LV 38.9 ml, RV 39.3 ml).
- Branch shares are teaching values, not measured: SVC 35 % / IVC 65 %; each pulmonary vein 25 %; RPA 55 % / LPA 45 %;
  descending aorta 70 %, brachiocephalic 15 %, left common carotid 7 %, left subclavian 8 %.
- To keep the loop seamless, drop positions are nudged at the loop joint by at most 2.4 voxel spacings.
- Drops hidden because they touch a wall: at most 0.37 % per frame; touching a valve leaflet: 2.5 to 5.7 %.

## 3. Conduction overlay

SA node, anterior, middle and posterior internodal pathways, Bachmann bundle, AV node, His bundle, right bundle branch,
left anterior, septal and posterior fascicles, and 83 Purkinje strands. Activation runs SA 690-695 ms, atria
692-770 ms, AV node 720-20 ms (the AV delay), His 20-35 ms, bundle branches 35-52 ms, Purkinje 45-85 ms, ventricular
muscle 50-140 ms, ventricular recovery 290-430 ms.

The internodal pathways are drawn as preferred routes. Anatomically they are not insulated tracts like the His bundle
(Anderson 2009, recalled citation, to re-check). The activation map is a rule-based spread along the wall, shaped to
follow the known sequence (septum first, apex before base; Durrer 1970, recalled citation, to re-check).

## 4. Physiology numbers at model size

The model is kept at its approved Gate 3 size (about 120 x 100 x 70 mm), so its volumes are smaller than an average adult
heart: LV end-diastolic volume 68.6 ml, LV ejection fraction 56.8 %, stroke volume about 39 ml, cardiac output 2.92 L/min
at 75 BPM. An average adult would have about 120 ml, 58 %, 70 ml and 5 L/min. The ejection fraction is in the normal
range; the volumes and output are low because of size, not function. During the two isovolumetric phases the model's
volumes still change by 0.7 to 1.6 ml. That is a geometry leak in the motion, and no drops move during those phases.

## 5. Exports (Stage 13)

| File | Size | Triangles | Checked |
|---|---|---|---|
| AMS_Heart_LOD0_Master.blend | 460 MiB | 15,309,640 | opened in 28 s |
| AMS_Heart_LOD1_Interactive.blend | 67 MiB | 1,537,849 | opened in 0.8 s, rendered |
| AMS_Heart_LOD2_Optimized.blend | 14 MiB | 309,421 | opened in 0.2 s, rendered |
| AMS_Heart_HighResolution.glb | 444 MiB | 15.3 M | imported in 33 s, 12 baked textures |
| AMS_Heart_Optimized.glb | 18.5 MiB | 308,670 | imported in 1.2 s, rendered with textures |
| AMS_Heart_Animated.glb | 27.5 MiB | 308,670 | imported in 1.1 s, 27 morph objects, beat plays |
| AMS_Heart_Animated.blend | about 850 MiB | 15.3 M | not in the shared folder; rebuilt from LOD0 and the saved motion fields in 27 s, motion identical to the export at frames 1, 13 and 26 |
| AMS_Heart_CrossSections.blend | about 850 MiB | 15.3 M | not in the shared folder; opened in 48 s; rebuild steps in the README (not re-run end to end) |

LOD1 keeps about 10 % and LOD2 about 2 % of the triangles. They were made from copies; LOD0 and every approved file are
unchanged. The LOD0 master is the approved v007 geometry with the motion removed (end diastole).

### What GLB cannot carry

- **No Draco compression.** The Blender build here has no Draco library, so the GLB files are uncompressed. The
  high-resolution GLB is 444 MiB; a Draco pass in a desktop Blender or gltf-transform would shrink it a lot.
- The procedural v007 materials (muscle fibre pattern, wet sheen layers) become baked 4K or 2K image textures.
- The live cross-section cut (Boolean plus the moving cut texture) does not export; the CrossSections .blend keeps it.
- The beat is baked to keyframes on 27 morph targets; the clock drivers do not export.
- Some atrial morph weights go below zero (down to -0.62). Most viewers handle this; a few clamp to 0 and would show a
  smaller atrial motion.
- Blood drops, conduction overlay, ECG and sound are video outputs, not part of the GLB.

## 6. Final QA (Stage 14)

- Registries: anatomical registry 240 rows (Gate 3 rows carried forward, plus 11 conduction paths, LV and RV Purkinje
  rows, and 20 blood-flow routes). Evidence registry 33 claims, each with the model value, reference range, source and
  how it was checked here. All citations are recalled from training knowledge and have not been re-read in this project.
- Open items still listed in the registry: SA nodal artery and the oblique vein of the left atrium are not built.
- Earlier open points that remain: papillary muscles squash more than real ones, chordae tips trail the leaflets a
  little, the aortic and pulmonary leaflets open about 40 degrees, and the cut texture can drift up to about 2.5 mm where
  the wall moves across the cut plane.
- Videos checked frame by frame on sample frames: blood flow frames 9, 34, 68, 88 and 104 (atrial contraction, ejection, late ejection, relaxation, filling) show blue drops only on the right, red only on the left, nothing outside the heart and closed valves holding; conduction frames checked at the P wave, QRS and T wave; all four videos are 12.0 s, 1920 x 1080, 60 fps, with sound. The blood flow render was interrupted by a machine restart at frame 128 and resumed at 129; the two sides of the join differ no more than neighbouring frames.
- No approved master was overwritten. Approved checkpoints for Gates 1 to 4 are in 14_Checkpoints.

## 7. Outputs

- Videos (10_Final_Renders/Gate5_v008): blood flow, four-chamber, 3x slow motion and real time; conduction system,
  3x slow motion and real time; a still for each; YouTube descriptions with timestamps, keywords and references.
- 08_Animation/Physiology_v008: timeline at 1 ms and per frame, consistency checks, Wiggers diagram, one-cycle heart sound.
- 12_Validation: this report, AMS_Heart_Anatomical_Registry.csv, AMS_Heart_Evidence_Registry.csv,
  AMS_Heart_Physiological_Parameters.json.
- 11_Exports/Final_v008: the files in section 5 that fit the shared folder, and a README with rebuild steps for the two
  large .blend files.
- 13_Source_Code: every script used.
