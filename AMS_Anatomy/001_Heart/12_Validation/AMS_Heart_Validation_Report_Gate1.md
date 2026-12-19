# AMS Heart - Gate 1 validation report (external heart, great vessels, coronaries)

Date: 2026-12-15. Master: `04_High_Resolution_Master/AMS_Heart_LOD0_Master.blend` (version v002; read-only copy in
`14_Checkpoints/AMS_Heart_LOD0_v002_Gate1_candidate.blend`, earlier v001 kept beside it). Raw numbers:
`AMS_Heart_Gate1_checks_v002.json` (v001: `AMS_Heart_Gate1_checks.json`).

## Change log
- v001: first Gate 1 candidate. The descending aorta was carried down to the diaphragm level; in the posterior render
  it covered the left atrium, the crux, the coronary sinus and the posterior interventricular groove.
- v002: descending aorta cut as a short specimen stub just below the arch (as in a dissected heart), field bounds
  tightened. Coronary, venous and fat paths unchanged. Gate 1 renders are from v002.

## How it was built
- Blender 5.3.1 as the Python module (bpy), Cycles on CPU. No GPU in this environment.
- All geometry generated from scratch by the scripts in `13_Source_Code` (no downloaded meshes):
  1. `ams_heart_field.py`: a blended signed-distance field. The ventricular mass comes from a radial map
     (LV profile + RV crescent, explicit interventricular grooves, flattened diaphragmatic surface, low-frequency
     organic variation); atria, appendages and great vessels are blended in with smooth unions; open vessel ends
     have real wall thickness and lumens.
  2. `ams_heart_paths.py`: coronary, venous and fat paths found on that surface (interventricular grooves from the
     map, AV groove from the atrial/ventricular crease).
  3. `ams_heart_build_master.py`: field sampled at 0.4 mm (68.8 M voxels), marching cubes.
  4. `ams_heart_blender_build.py`: Blender voxel remesh to clean quads (0.30 mm heart, 0.25 mm fat,
     0.12-0.14 mm vessels), tissue weights, vertex groups, materials, studio, cameras.
  5. `ams_heart_cleanup.py`, `ams_heart_validate_gate1.py`, `ams_heart_render_views.py`.

## Mesh checks (programmatic)
| Object | Quads | Non-manifold edges | Open edges | Connected parts |
|---|---|---|---|---|
| Heart surface + great vessels | 1,215,054 | 0 | 0 | 1 |
| Coronary arteries | 576,986 | 0 | 0 | 1 |
| Cardiac veins | 435,066 | 0 | 0 | 4 (anterior cardiac veins drain separately to RA; small cardiac vein separate) |
| Epicardial fat | 236,216 | 0 | 0 | 3 pads |
| **Total** | **~2.46 M quads (~4.9 M triangles)** | | | |

Fixes applied after inspection: tiny floating fragments (12 to 112 faces each) removed. Heart surface area 74,661 mm²,
enclosed volume 553 ml (solid, not hollow, so this is not a chamber volume).

## Anatomical rule checks (programmatic, on the heart surface)
| Rule | Result |
|---|---|
| RV forms most of the anterior ventricular surface | RV = 75.6% of front-facing ventricular projected area: pass |
| LV forms the apex | apex point is LV; last 8 mm of the apex 100% LV: pass |
| LV forms most of the left border | 72% of left-facing ventricular area is LV: pass |
| LA is the most posterior chamber | LA surface centroid y = +36 mm vs RA +12.6, ventricles -5.7: pass |
| Single smooth apex | apex tip spread 0.26 mm across angles (one tip, no double point): pass |

## Visual inspection of renders (by me, not an independent reviewer)
Checked anterior, posterior, right and left lateral views for the rules above, for floating parts,
and for the order of the arch branches. Earlier drafts were corrected for: mislabelled camera sides,
a bead-like right atrial appendage, a too-narrow LV strip on the anterior surface, over-bright lighting and
plastic-looking tissue.

## Classification of structures
- Reference-based approximations: overall dimensions, vessel diameters, chamber positions, right-dominant pattern.
- Procedural approximations: surface irregularity, fat distribution, coronary courses and branch points,
  appendage shapes.
- Not built yet: everything internal (Gate 2), septal perforators (they run inside the septum), sinoatrial
  nodal artery, oblique vein of the LA.
- Verified: nothing. No independent anatomical review has been done; this is not medical-grade.

## Known limits at Gate 1
- The solid is closed and the chambers are not hollow yet; cavities and walls come in Stage 4.
- Materials are preliminary procedural shaders (no baked 4K-8K texture maps, no UVs yet): Stage 8.
- Coronary arteries are thin relative to the view size and read as slightly "wire-like" where they leave the fat.
- Hardware: 4 CPU cores. Gate 1 renders are 2160 x 2700 at 96 samples with denoising, not 4K/8K.
