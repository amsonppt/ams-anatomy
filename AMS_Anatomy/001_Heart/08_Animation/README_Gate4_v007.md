# AMS Heart - animated scenes, Gate 4 rework (v007, 2026-12-18)

v007 answers the Gate 4 review of v006: jitter on the left atrium in the beating section, vessels that looked oddly
placed, and a request for better heart-muscle detail. The approved Gate 3 master is not changed; v007 is built from it.

The animated .blend files are about 890 MB each and the static v007 file about 1.2 GB, over the shared folder's
500 MB file limit, so this folder keeps what is needed to rebuild them:

- `Motion_Fields_v007/` - per-object motion fields (made by `ams_heart_anim_fields_v007.py`).
- `clock_frames.json` - cardiac clock values for frames 1-49 (same clock as v006).
- `fields_report_v007.json`, `validation_v007.json` - field and validation numbers.
- `AMS_Heart_LOD0_v007_trim_report.json` - where each vessel was trimmed.
- `section_cap_check_v007.json` - cut-face area and longest edge for all 48 frames of the beating section.
- The moving cut texture is in `06_Textures/Section_Cut_Surfaces/Four_Chamber_v007_Beat/` (48 frames plus the rest bake).

Rebuild (Blender 5.3 Python, paths relative to 001_Heart):
```
python 13_Source_Code/ams_heart_trim_vessels_v007.py 04_High_Resolution_Master/AMS_Heart_LOD0_Master_v005_uv.blend AMS_Heart_LOD0_v007.blend
python 13_Source_Code/ams_heart_v007_materials.py AMS_Heart_LOD0_v007.blend AMS_Heart_LOD0_v007m.blend
python 13_Source_Code/ams_heart_anim_build_v006.py AMS_Heart_LOD0_v007m.blend 08_Animation/Motion_Fields_v007 AMS_Heart_Animated_v007.blend
python 13_Source_Code/ams_heart_render_sections.py AMS_Heart_Animated_v007.blend 06_Textures/Section_Cut_Surfaces \
       AMS_Heart_Animated_v007_Section.blend <preview_dir> 400 4 Four_Chamber
python 13_Source_Code/ams_heart_section_setup_v007.py AMS_Heart_Animated_v007_Section.blend \
       06_Textures/Section_Cut_Surfaces/Four_Chamber_v007_Beat/SEC_Four_Chamber_v007_0001.png AMS_Heart_Animated_v007_Section_b.blend
```
Each step was run once in this order to make the rendered files; the chain as a whole was not re-run from scratch.

To remake the fields or the cut texture instead of using the saved ones: `ams_heart_anim_cache_v006.py`,
`ams_heart_anim_fields_v007.py`, `ams_heart_section_textures_v007.py`, `ams_heart_section_warp_v007.py`.

Render: `ams_heart_render_anim_v006.py` (outside views), `ams_heart_render_section_anim_v007.py` (section);
encode with `ams_heart_encode_v006.py`.
