# AMS Heart - Gate 3 validation report (detail pass, materials, final static renders)

Date: 2026-12-16. Gates 1 and 2 were approved on 2026-12-16. Their masters stay untouched:
- Gate 1: `04_High_Resolution_Master/AMS_Heart_LOD0_Master.blend` (v002)
- Gate 2: `04_High_Resolution_Master/AMS_Heart_LOD0_Master_v003.blend` and `AMS_Heart_CrossSections_v003.blend`
- Read-only copies of both in `14_Checkpoints/` (`*_APPROVED_2026-12-16.blend`). Gate 2 scripts in
  `13_Source_Code/archive_v003_Gate2_approved/`.

Gate 3 candidate files:
- Master v005: `04_High_Resolution_Master/AMS_Heart_LOD0_Master_v005.blend`
  (read-only copy `14_Checkpoints/AMS_Heart_LOD0_v005_DetailPass_candidate_2026-12-16.blend`).
- Same model with UV layout `AMS_UV`: `04_High_Resolution_Master/AMS_Heart_LOD0_Master_v005_uv.blend`.
- Baked maps: `06_Textures/Baked_v005/` (12 maps, 4096 px).
- Renders: `10_Final_Renders/Gate3_v005/`. Numbers: `AMS_Heart_v005_measurements.json`.
- Registry: `AMS_Heart_Anatomical_Registry_Gate3.csv` (208 rows; Gate 2 rows kept, 21 new).

## Why v005
After Gate 2 the user sent three textbook-style reference sheets (external views; valves and coronaries; internal
anatomy), saved in `01_References/User_Reference_Sheets_2026-12-16/`. Compared with them, the Gate 2 model had too
few surface vessels, thin and smooth fat, sparse trabeculae and sparse chordae. v005 adds that detail as real geometry.
No mesh was downloaded or imported, and no detail is faked with textures alone.

## What changed (Stage 7 surface refinement)
| Area | Gate 2 (v003) | v005 |
|---|---|---|
| Named coronary arteries | 12 | 24 (adds septal perforators S1-S4, D3, OM3, 3 RV branches of LAD, 3 RV branches of RCA) |
| Named cardiac veins | 6 | 9 (adds anterior cardiac vein 3, left marginal vein, posterior vein of LV) |
| Small surface branches | none | 263 twigs (arterial about 3.24 m, venous about 1.19 m of centreline), trimmed so none run onto the great vessels |
| Epicardial fat | thin bands | lobulated fat in the AV and interventricular grooves, acute margin and root ring, 18.5 ml, with the main vessels lying in channels in the fat |
| Fine trabeculae | 110 main features | +187: LV 82 fine ridges and 12 bridges, RV 64 fine ridges and 9 bridges, RA 20 fine pectinate muscles |
| Chordae tendineae | mitral 104, tricuspid 85 segments | mitral 431, tricuspid 360 segments, with fan-shaped branching to the leaflet edges |
| Face count | about 5.1 M | 7.96 M (tissue 3.17 M, arteries 2.32 M, veins 1.32 M, fat 0.64 M, valves 0.52 M) |

## Materials (Stage 8)
- Separate procedural materials for ventricular and atrial epicardium, endocardium, trabecular endocardium,
  coronary arteries, cardiac veins, epicardial fat, great-vessel walls, valve leaflets, chordae and sectional
  myocardium. They use subsurface scattering, fibre-direction striation, layered bump, roughness variation and a wet
  clear coat. The procedural node trees are the master source.
- Two modes, switched by the view-layer property `ams_material_mode`: 0 = photoreal (master), 1 = colour-coded
  educational. Educational mode follows the sheets' palette: red aorta, pulmonary veins and coronary arteries; blue
  pulmonary trunk, venae cavae and cardiac veins; yellow fat.
- Baked exports (for app or LOD use): base colour, roughness and tangent normal for tissue, fat, arteries and veins at
  4096 px. **The 8K tissue bake ran out of memory twice (15 GB RAM, no GPU), including when run alone**, so 4K is the
  ceiling on this machine. The renders use the procedural materials, not the bakes.

## Renders (Stage 9)
Native 3840 x 2160, 48 samples, Cycles CPU with denoising. Nothing is upscaled.
- Photoreal, grey: anterior, posterior, left lateral, right lateral, superior, inferior, anterior-left three-quarter,
  coronary detail.
- Photoreal anterior on dark and on transparent backgrounds.
- Educational: anterior and posterior.
- Sections at 2160 x 2160, 40 samples (`Sections/`): four-chamber, mid short-axis, LVOT three-chamber, mitral apparatus.
  The other 12 Gate 2 section and valve views were not re-rendered; the cross-section scene can render them on request.
- Comparison sheets: `AMS_Heart_v005_Compare_External_vs_Reference.png` and `AMS_Heart_v005_Compare_Sections_Gate2_vs_v005.png`.
- About 3.6-5.6 minutes per 4K view and 4-9 minutes per section. **An 8K still was not attempted**: at about four times the 4K time and memory, the
  8K bake failure suggests it would not fit; it needs a machine with more memory or a GPU.

## Checks (Stage 10)
| Check | Result |
|---|---|
| LV free wall thickness | median 9.5 mm (p10 7.9, p90 13.0), same as Gate 2 |
| Interventricular septum | median 9.8 mm (p10 8.3, p90 10.5), same as Gate 2 |
| RV free wall | median 4.0 mm (p10 3.6, p90 6.1), same as Gate 2 |
| Left and right blood spaces | still separate: left (LV, LA, aorta) 192 ml, right (RV, RA, pulmonary trunk) 174 ml; 9 specks under 0.05 ml |
| Blood volumes by region | LV 68.5, RV 79.3, RA 50.1, LA 49.7 ml |
| Myocardial tissue | 230.7 ml on the measuring grid |
| Stray vessels | trim removed 9 twigs and cut 8 that ran onto the aorta or pulmonary trunk; checked in renders |

## The user's reference sheets compared with the model
The sheets' numbers are the user's targets. They have not been checked against a published source here.
| Measure | Sheet | Model v005 |
|---|---|---|
| Heart size | 115 x 85 x 60 mm, about 250 g | about 120 x 100 x 70 mm |
| LV end-diastolic volume | 90 ml | 68.5 ml (LV blood space) |
| RV wall | 3 mm | 4.0 mm median |
| Left main diameter | 4.0 mm | 4.5 mm |
| LAD | 3.2 mm | 3.7 mm at origin, tapering to 1.1 mm |
| LCx | 3.0 mm | 3.4 mm at origin |
| RCA | 3.2 mm | 3.9 mm at origin |
| PDA | 2.5 mm | 2.6 mm at origin |
| Valve annuli | aortic 21, pulmonary 22, mitral 28 x 34, tricuspid 34 x 29 mm | not measured in this pass |

The model is about 5-15% larger than the sheet in each direction and the LV cavity is smaller. A uniform rescale to
the sheet's outer size is possible, but it would make the walls and vessels thinner too, so it is left for the user to
decide.

## Known limits
- Compared side by side, the user's sheets still show more surface vessels, deeper red muscle and more fat than v005.
  v005 closes much of the gap but does not match the sheets' density.
- The LV fine trabeculae are subtle in the sections; the RV meshwork and the chordae fans show clearly.
- Valves are modelled closed (one static state). Opening is Gate 4 animation work.
- Fossa ovalis is thicker than real; LV cavity is small (see above).
- Fat (18.5 ml) is probably below a typical adult amount; the sheets show more.
- The colour boundary where myocardium meets the aortic and pulmonary roots is jagged at close range, because it
  follows mesh faces. It reads fine at full view but shows in tight crops.
- The RV free wall was raised at Gate 2, so the anterior view differs slightly from the Gate 1 renders.
- Compute: 15 GB RAM, 4 CPU cores, no GPU. 8K bakes and 8K renders do not fit; running two heavy jobs at once causes
  out-of-memory kills.
- No outside anatomist has reviewed the model.
