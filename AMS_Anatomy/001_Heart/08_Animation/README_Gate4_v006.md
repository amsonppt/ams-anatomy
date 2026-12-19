# AMS Heart - animated scenes (Gate 4 candidate, v006)

The two animated Blender scenes are 846 MB each. The shared project folder refuses files over 500 MB, and Blender's
zstd compression only brought them down by a few kB (they are almost all vertex and shape-key data). So this folder
keeps everything needed to rebuild them exactly, from the approved Gate 3 master, which is not changed:

- `Motion_Fields_v006/` - per-object motion fields (contract, twist, atrial, pulse, av_open, sl_open), one .npz per object.
- `clock_frames.json` - driver values of the shared cardiac clock for frames 1-49.
- `fields_report.json`, `validation_v006.json` - field and validation numbers.

Rebuild the beating heart (about 20 s; Blender 5.3 Python):
```
python 13_Source_Code/ams_heart_anim_build_v006.py \
  04_High_Resolution_Master/AMS_Heart_LOD0_Master_v005_uv.blend \
  08_Animation/Motion_Fields_v006 \
  AMS_Heart_Animated_v006.blend
```
Rebuild the beating four-chamber section from that file (same Boolean method as the approved Gate 2/3 sections):
```
python 13_Source_Code/ams_heart_render_sections.py AMS_Heart_Animated_v006.blend \
  06_Textures/Section_Cut_Surfaces AMS_Heart_Animated_v006_Section.blend <preview_dir> 1080 16 Four_Chamber
```
Render: `ams_heart_render_anim_v006.py` (outside views) and `ams_heart_render_section_anim_v006.py` (section);
encode with `ams_heart_encode_v006.py`.
