# AMS Heart - final exports (v008, Gate 5)

Everything here is made from copies of the approved Gate 4 (v007) heart. No approved file was changed.

| File | Size | What it is |
|---|---|---|
| AMS_Heart_LOD0_Master.blend | 460 MiB | Full-detail master, 15,309,640 triangles, static at end diastole, procedural v007 materials |
| AMS_Heart_LOD1_Interactive.blend | 67 MiB | About 10 % of the triangles (1,537,849), for interactive use |
| AMS_Heart_LOD2_Optimized.blend | 14 MiB | About 2 % of the triangles (309,421), for mobile and web |
| AMS_Heart_HighResolution.glb | 444 MiB | LOD0 geometry with baked 4K textures, uncompressed |
| AMS_Heart_Optimized.glb | 18.5 MiB | LOD2 geometry with baked 2K textures |
| AMS_Heart_Animated.glb | 27.5 MiB | LOD2 geometry, 27 morph objects, one looping 0.8 s beat at 75 BPM |

## Two large .blend files are not stored here

`AMS_Heart_Animated.blend` (the beating heart) and `AMS_Heart_CrossSections.blend` (the four-chamber cut scene) are
about 850 MiB each even with compression, over this folder's 500 MiB file limit. Rebuild them with Blender 5.3 Python
from the 001_Heart folder:

```
# Animated: the approved v007 motion fields on the LOD0 master
python 13_Source_Code/ams_heart_anim_build_v006.py 11_Exports/Final_v008/AMS_Heart_LOD0_Master.blend \
       08_Animation/Motion_Fields_v007 AMS_Heart_Animated.blend

# Cross sections: cut scene on the animated file, then the moving cut texture
python 13_Source_Code/ams_heart_render_sections.py AMS_Heart_Animated.blend 06_Textures/Section_Cut_Surfaces \
       AMS_Heart_CrossSections_tmp.blend <preview_dir> 400 4 Four_Chamber
python 13_Source_Code/ams_heart_section_setup_v007.py AMS_Heart_CrossSections_tmp.blend \
       06_Textures/Section_Cut_Surfaces/Four_Chamber_v007_Beat/SEC_Four_Chamber_v007_0001.png AMS_Heart_CrossSections.blend
```

Tested on 2026-12-18: the Animated rebuild took 27 s and gave the same vertex positions as the exported file at frames 1, 13 and 26. The CrossSections steps are the ones used to make the approved section scene; they were not re-run end to end here.

The longer chain from the Gate 3 master is in `14_Checkpoints/Gate4_v007_APPROVED_2026-12-18/README_Gate4_v007.md`.

## What GLB cannot carry

- No Draco compression: the Blender build used here has no Draco library. Compress the high-resolution GLB later in a
  desktop Blender or with gltf-transform if size matters.
- Procedural materials become baked image textures (4K in the high-resolution file, 2K in the others).
- The live cross-section cut does not export; use the CrossSections .blend.
- The beat is baked keyframes on morph targets; the clock drivers stay in the .blend.
- Some atrial morph weights go below zero (down to -0.62). A few viewers clamp these to 0 and show less atrial motion.
- Blood flow, conduction, ECG and sound are in the videos, not in the GLB files.

Scripts: `13_Source_Code/ams_heart_export_v008.py` (steps lod0, lods, glb_hi, glb_opt, glb_anim, section, verify).
