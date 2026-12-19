"""Stage 11: render the beating four-chamber section, one PNG per frame.
Uses AMS_Heart_Animated_v006_Section.blend, made by ams_heart_render_sections.py from the animated v006 file:
the same non-destructive Boolean cut and baked cut-surface texture as the approved Gate 3 sections, evaluated on
the moving shape keys at every frame (the plane is fixed in space, like an echo plane; the heart moves through it).
The cut-surface texture is baked at rest, so its fibre pattern does not follow the wall during the beat.
Usage: python ams_heart_render_section_anim_v006.py <section.blend> <out_dir> <res> <spp> <first> <last> [--stretch S] [--prefix P]
"""
import sys, os, time
import bpy
a = sys.argv[1:]
opts = {}; pos = []; i = 0
while i < len(a):
    if a[i].startswith('--'):
        opts[a[i][2:]] = a[i + 1]; i += 2
    else:
        pos.append(a[i]); i += 1
blend, out_dir, res, spp, f0, f1 = pos[:6]
res, spp, f0, f1 = int(res), int(spp), int(f0), int(f1)
stretch = float(opts.get('stretch', 1)); prefix = opts.get('prefix', 'sec')
bpy.ops.wm.open_mainfile(filepath=blend)
sc = bpy.context.scene
sc.render.resolution_x = sc.render.resolution_y = res; sc.render.resolution_percentage = 100
sc.cycles.samples = spp; sc.cycles.use_denoising = True; sc.cycles.denoiser = "OPENIMAGEDENOISE"
sc.render.fps = 60
if stretch != 1:
    clk = bpy.data.objects["AMS_Cardiac_Clock"]
    import bpy_extras.anim_utils as au
    ad = clk.animation_data
    cb = au.action_get_channelbag_for_slot(ad.action, ad.action_slot)
    for fc in cb.fcurves:
        for k in fc.keyframe_points:
            for attr in ("co", "handle_left", "handle_right"):
                v = getattr(k, attr); v.x = 1 + (v.x - 1) * stretch
os.makedirs(out_dir, exist_ok=True)
for f in range(f0, f1 + 1):
    fp = os.path.join(out_dir, f"{prefix}_{f:04d}.png")
    if os.path.exists(fp):
        continue
    t = time.time(); sc.frame_set(f); sc.render.filepath = fp
    bpy.ops.render.render(write_still=True)
    print("RENDERED section frame", f, round(time.time() - t), "s", flush=True)
