# AMS Heart - Gate 2 validation report (internal anatomy, valves, cross-sections)

Date: 2026-12-16. Gate 1 was approved on 2026-12-16; its master stays untouched at
`04_High_Resolution_Master/AMS_Heart_LOD0_Master.blend` (v002) with a read-only copy
`14_Checkpoints/AMS_Heart_LOD0_v002_Gate1_APPROVED_2026-12-16.blend`.

Gate 2 files:
- Master v003: `04_High_Resolution_Master/AMS_Heart_LOD0_Master_v003.blend`
  (read-only checkpoints `14_Checkpoints/AMS_Heart_LOD0_v003_Gate2_candidate.blend` and `..._v003b_...`).
- Cross-section scene: `04_High_Resolution_Master/AMS_Heart_CrossSections_v003.blend`. It links nothing destructively:
  every mesh carries an unapplied cut modifier, and the text block `AMS_switch_section.py` moves the cutters to any of
  the 16 planes stored in the scene.
- Cut-surface textures: `06_Textures/Section_Cut_Surfaces/` (16 PNGs at 0.1 mm per pixel + `section_planes.json`).
- Renders: `10_Final_Renders/Gate2_v003/`. Numbers: `AMS_Heart_Gate2_measurements.json`.
  Registry: `AMS_Heart_Anatomical_Registry_Gate2.csv` (184 structures, Gate 1 rows kept).

## Change log
- v003: hollow chambers, septa, great-vessel lumens, sinuses of Valsalva, coronary ostia, coronary sinus ostium,
  110 muscular features, 4 valves with chordae. One external change: the RV free wall was raised (RV_PEAK 16.5 to
  21.0 mm) because the RV cavity was only about 13 mm across at the base in the four-chamber cut (adult reference
  roughly 25-41 mm). The anterior RV surface therefore bulges a little more than in the approved Gate 1 renders.
- v003b: valve leaflet solids rebuilt without Blender's "even thickness" option, which had thrown a 25 mm spike out
  of a folded corner of the tricuspid posterior leaflet. All leaflet edges are now under 0.7 mm.

## How it was built (Stages 4-6)
All geometry is generated from scratch by the scripts in `13_Source_Code`; no meshes were downloaded or imported.
1. `ams_heart_internal.py`: cavity distance fields per chamber (LV, RV inflow/outflow, RA, LA, appendages), orifices
   (mitral, tricuspid), aortic and pulmonary roots with trefoil sinuses, coronary ostia and coronary sinus ostium.
   Guards keep a minimum wall to the epicardium; pair rules keep the left and right blood spaces apart, with thinned
   regions at the fossa ovalis and the membranous septum.
2. `ams_heart_features.py`: 110 muscular features on the cavity walls: LV papillary muscles (anterolateral; posteromedial
   with two heads), 26 apical trabeculae and 5 bridges; RV supraventricular crest, septomarginal trabecula, moderator band,
   anterior, posterior and conal papillary muscles, coarse trabeculae and bridges; RA crista terminalis, 11 pectinate
   muscles plus appendage pectinates, limbus of the fossa ovalis, Eustachian ridge; LA appendage pectinates.
   They are fused to the wall with a 1.6 mm fillet, so none floats.
3. `ams_heart_valves.py`: mitral (saddle annulus, anterior and posterior leaflets with scallop notches), tricuspid
   (septal, anterior, posterior leaflets), aortic and pulmonary cusps attached to the sinus wall, with lunulae and
   nodules of Arantius; branching chordae (trunk, branches, twigs; primary, secondary and tertiary orders).
4. `ams_heart_build_volumetric.py`: everything evaluated on a 0.4 mm grid (9.1 M points inside the heart), marching cubes.
5. `ams_heart_blender_build_v003.py`, `ams_heart_patch_leaflets.py`, `ams_heart_cleanup.py`: Blender objects, attributes
   (`cavity_id`, `muscular_feature`, endocardial weight), vertex groups `Endocardium_<chamber>`, materials.
6. `ams_heart_section_textures.py`, `ams_heart_render_sections.py`: cut-surface fibre textures and the section renders.

## Mesh checks (programmatic, v003b)
| Object | Faces | Open edges | Non-manifold edges | Parts | Notes |
|---|---|---|---|---|---|
| Heart tissue (all walls, septa, features, vessel walls) | 3,149,394 | 0 | 0 | 1 | encloses 229.6 ml of tissue; no internal void shells |
| Epicardial fat | 233,362 | 0 | 0 | 3 | |
| Coronary arteries | 591,888 | 0 | 0 | 2 | LCA and RCA trees |
| Cardiac veins | 438,966 | 0 | 0 | 4 | |
| 11 leaflets and cusps | 35,192-55,192 each | 0 | 0 | 1 each | |
| Chordae | 10,460 + 7,890 | 0 | 0 | 104 + 85 tubes | tubes overlap at branch points (not boolean-merged) |
| **Total** | **about 4.9 M** | | | | |

## Anatomical checks (programmatic)
| Check | Result |
|---|---|
| Left blood space (LA, LV, aorta) and right (RA, RV, pulmonary trunk) are separate | pass: two components, 192.3 ml and 174.0 ml on a 0.8 mm grid |
| No unintended communications (no ASD, VSD) | pass: no voxel path between sides; closest left-right gap 2.9 mm anywhere |
| Stray blood pockets | 9 single-voxel pockets under 0.05 ml on the 0.8 mm grid; none survives as a void in the 0.4 mm mesh |
| LV free wall, short-axis rays (256 rays, 6 levels) | median 9.5 mm (10th-90th percentile 7.9-12.6), thinning toward the apex (10.0 to 8.1). Reference 6-10 mm (Lang et al. 2015) |
| Interventricular septum (173 rays) | median 9.8 mm (8.1-10.5). Reference 6-10 mm |
| RV free wall (173 rays) | median 3.8 mm (3.6-6.0). Reference under 5 mm (Rudski et al. 2010) |
| LV wall much thicker than RV wall | pass: about 2.5 times |
| Fossa ovalis | thinner than the surrounding septum, but 3.7 mm on the 0.8 mm grid; a real fossa floor is about 1-2 mm |
| Mitral and tricuspid orifices open from atrium to ventricle | mitral 100% open; tricuspid 100% at the annulus, 68-77% just on the atrial side because of the wall guard |
| Leaflets inside tissue / leaflet-to-leaflet gaps | 0% of leaflet points inside tissue for all 11; every gap at least the leaflet thickness (mitral 1.2 mm, aortic 0.55 mm) |
| Chordae inside tissue | mitral 0%, tricuspid 0.3% (ends buried in papillary muscle or septum on purpose) |
| Chordae length / radius | mitral 2.9-16.8 mm, tricuspid up to 13.4 mm; radius 0.2-0.75 mm |
| Leaflet thickness | mitral anterior 1.0, posterior 0.9, tricuspid 0.7, aortic 0.55, pulmonary 0.45 mm |

Blood volumes inside the solid (0.8 mm grid): LV 68.7, RV 79.5, RA 49.7, LA 49.7 ml (aortic and pulmonary numbers
include the vessel lumens). The LV volume is below a typical adult end-diastolic volume (about 100-150 ml): the
ventricles read closer to an end-systolic or small heart. This is recorded, not hidden.

## Cross-sections and valve views (Section 17)
Eight anatomical planes (anterior cutaway, four-chamber, LV long axis two-chamber, LVOT three-chamber, RVOT
inflow/outflow, basal, mid-papillary and apical short axis) and eight valve views (atrial view and apparatus section of
the mitral and tricuspid valves; view from above and root section of the aortic and pulmonary valves).
Cuts are Boolean difference modifiers (Manifold solver), never applied. The chordae are clipped with a small Geometry
Nodes modifier instead, because their overlapping tubes make Boolean solvers throw spikes. Cut faces get their own
materials: myocardium with the fibre texture, fat, coronary, vein and valve tissue.

The fibre texture is model-based: helix angle +60 degrees at the endocardium to -60 degrees at the epicardium in the
ventricles (circumferential mid-wall), wall-parallel in the atria and vessels, drawn as line-integral convolution of fine
noise. It is not from diffusion-tensor data.

## External change check
`10_Final_Renders/Gate2_v003/AMS_Heart_Gate2_External_RV_Change_Before_After.png` puts the approved Gate 1 anterior
view beside the v003 master (1080 x 1350, 64 samples). The RV outflow sits a little higher and fuller; a conal branch now
shows over the RV outflow. A small red patch shows on the front between the aorta and the pulmonary trunk: it is where
the left coronary ostium lumen leaves the heart surface to meet the separate left main artery mesh, and the two do not
line up exactly. Same cause at the coronary sinus ostium (hidden under the vein). To be fixed when the coronary
lumens are joined (Stage 7).

## Visual inspection (by me, not an independent reviewer)
Test renders were checked before the final set. Fixed after inspection: over-bright lighting that washed the cut faces
pink; a memory failure (the Exact boolean solver needed over 7 GB, so all cuts now use Manifold); spikes on the chordae
(now clipped with Geometry Nodes); a 25 mm spike on the tricuspid posterior leaflet (v003b).

## Classification of structures
- Reference-based approximations: wall thicknesses, leaflet thicknesses, valve positions and orientation, chamber
  arrangement, papillary muscle positions.
- Procedural approximations: trabecular pattern, pectinate muscles, chordal branching, leaflet shapes and scallops,
  sinus shapes, fibre texture.
- Not built yet: conduction system, septal perforators, sinoatrial nodal artery, oblique vein of the LA, Thebesian veins,
  valve of the coronary sinus as a separate flap.
- Verified: nothing. No independent anatomical review; not medical-grade.

## Known limits at Gate 2
- LV cavity volume is small (see above).
- The fossa ovalis floor is thicker than real and the membranous septum is a thinned region, not a separate fibrous sheet.
- The coronary ostia lumens end at the separate artery meshes; the coronary sinus lumen does not run continuously through
  the vein mesh.
- Chordae are overlapping tubes, not one merged mesh; fine for rendering, to be merged before export.
- All four valves are modelled closed, a state they share only in the short isovolumic phases. Open states and
  deformation rigs come with animation (Gate 4).
- Materials are still procedural (no baked 4K-8K maps or UVs yet). Hardware: 4 CPU cores, 15 GB memory, no GPU;
  section renders are 1400 x 1400 at 48 samples with denoising.
