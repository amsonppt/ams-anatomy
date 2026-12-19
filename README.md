# AMS Anatomy

Individual 3D organ models for the AMS notes app, built from scratch in Blender with Python (no downloaded meshes).
Each organ lives in its own numbered folder and moves through review gates, from outer form to final exports.

## Organs

| # | Organ | Status |
|---|---|---|
| 001 | Heart | Gate 5 approved (2026-12-19): final exports, beating animation, blood flow and conduction videos |

## Folder layout (per organ)

| Folder | What it holds |
|---|---|
| `01_References` | Reference sheets the model is checked against |
| `02_Anatomical_Research` | Coordinate system and the reference dimensions used |
| `03_Geometry` | Generated surfaces and vessel paths (marching-cubes `.npz`, path `.pkl`) |
| `04_High_Resolution_Master` | Blender master files by version |
| `05_Materials` | Material files (empty so far) |
| `06_Textures` | Baked 4K textures and section-cut surfaces |
| `07_Rigging` | Rigging (empty so far) |
| `08_Animation` | Motion fields, physiology timeline, animation reports |
| `09_Rendered_Previews` | Previews (empty so far) |
| `10_Final_Renders` | Approved stills and videos for each gate |
| `11_Exports` | Final `.blend` LODs and `.glb` files for the app |
| `12_Validation` | Validation reports, anatomical and evidence registries |
| `13_Source_Code` | The Blender Python scripts that build, animate, render and export the model |
| `14_Checkpoints` | Approved and candidate snapshots at each gate, with manifests |

Start with `AMS_Anatomy/001_Heart/11_Exports/Final_v008/README.md` for the exported files, and
`AMS_Anatomy/001_Heart/12_Validation/AMS_Heart_Validation_Report.md` for what the model is and is not.

## Files not stored in this repository

GitHub refuses single files over 100 MiB, so these are kept in the project folder only (`.gitignore` lists them).

| File | Size |
|---|---|
| `001_Heart/11_Exports/Final_v008/AMS_Heart_LOD0_Master.blend` | 459.5 MiB |
| `001_Heart/11_Exports/Final_v008/AMS_Heart_HighResolution.glb` | 443.8 MiB |
| `001_Heart/04_High_Resolution_Master/AMS_Heart_LOD0_Master_v005_uv.blend` | 400.8 MiB |
| `001_Heart/14_Checkpoints/AMS_Heart_LOD0_v005_uv_Gate3_APPROVED_2026-12-16.blend` | 400.8 MiB |
| `001_Heart/04_High_Resolution_Master/AMS_Heart_LOD0_Master_v005.blend` | 321.9 MiB |
| `001_Heart/14_Checkpoints/AMS_Heart_LOD0_v005_Gate3_APPROVED_2026-12-16.blend` | 321.9 MiB |
| `001_Heart/14_Checkpoints/AMS_Heart_LOD0_v005_DetailPass_candidate_2026-12-16.blend` | 321.9 MiB |
| `001_Heart/04_High_Resolution_Master/AMS_Heart_CrossSections_v003.blend` | 195.8 MiB |
| `001_Heart/04_High_Resolution_Master/AMS_Heart_LOD0_Master_v003.blend` | 195.8 MiB |
| `001_Heart/14_Checkpoints/AMS_Heart_CrossSections_v003_Gate2_APPROVED_2026-12-16.blend` | 195.8 MiB |
| `001_Heart/14_Checkpoints/AMS_Heart_LOD0_v003b_Gate2_APPROVED_2026-12-16.blend` | 195.8 MiB |
| `001_Heart/14_Checkpoints/AMS_Heart_LOD0_v003b_Gate2_candidate.blend` | 195.8 MiB |
| `001_Heart/14_Checkpoints/AMS_Heart_LOD0_v003_Gate2_candidate.blend` | 195.8 MiB |
| `001_Heart/08_Animation/Motion_Fields_v006/AMS_HRT_Heart_Tissue_LOD0.npz` | 144.9 MiB |
| `001_Heart/08_Animation/Motion_Fields_v007/AMS_HRT_Heart_Tissue_LOD0.npz` | 130.9 MiB |
| `001_Heart/08_Animation/Motion_Fields_v006/AMS_HRT_Coronary_Arteries_LOD0.npz` | 106.3 MiB |
| `001_Heart/08_Animation/Motion_Fields_v007/AMS_HRT_Coronary_Arteries_LOD0.npz` | 106.3 MiB |

The lighter app-ready exports (`AMS_Heart_LOD1_Interactive.blend`, `AMS_Heart_LOD2_Optimized.blend`,
`AMS_Heart_Optimized.glb`, `AMS_Heart_Animated.glb`) are in the repository.
