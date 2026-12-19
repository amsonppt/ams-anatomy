"""Stage 9: final static renders of the v005 master (Cycles CPU, OpenImageDenoise).

Adds the views the Gate 1 rig lacked (superior, inferior, coronary detail) as cameras that look at the heart centre,
and renders each requested view at the requested native resolution (no upscaling), in one material mode and one
background:
    mode  0 photoreal (primary master), 1 colour-coded educational
    bg    grey (studio world), dark (world at 12 %), transparent (film transparent, RGBA PNG)
The studio light rig is rotated about the vertical axis to follow each camera (same relative lighting for every view).

Usage: python ams_heart_render_final_v005.py <master.blend> <out_dir> <width> <height> <samples> <mode> <bg> <views,...> [lens]
"""
import sys, math, os, time
import bpy, mathutils

a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
blend, out_dir, W, Hh, S, mode, bg, views = a[0], a[1], int(a[2]), int(a[3]), int(a[4]), int(a[5]), a[6], a[7].split(",")
lens = float(a[8]) if len(a) > 8 else 105.0
bpy.ops.wm.open_mainfile(filepath=blend)
sc = bpy.context.scene
sc["ams_material_mode"] = mode
sc.view_layers[0]["ams_material_mode"] = mode
sc.render.engine = "CYCLES"
sc.cycles.device = "CPU"
sc.render.resolution_x, sc.render.resolution_y, sc.render.resolution_percentage = W, Hh, 100
sc.cycles.samples = S
sc.cycles.use_adaptive_sampling = True
sc.cycles.adaptive_threshold = 0.01
sc.cycles.use_denoising = True
sc.cycles.denoiser = "OPENIMAGEDENOISE"
sc.cycles.max_bounces = 8
sc.render.image_settings.file_format = "PNG"
sc.render.image_settings.color_depth = "16"
sc.render.film_transparent = (bg == "transparent")
sc.render.image_settings.color_mode = "RGBA" if bg == "transparent" else "RGB"
if bg == "dark":
    bgn = sc.world.node_tree.nodes["Background"]
    c = bgn.inputs["Color"].default_value
    bgn.inputs["Color"].default_value = (c[0] * 0.12, c[1] * 0.12, c[2] * 0.12, 1)

CTR = mathutils.Vector((0.0, 0.010, 0.040))


def add_cam(name, loc, target, up_axis="Y", lens_=None):
    if "CAM_" + name in bpy.data.objects:
        return
    cd = bpy.data.cameras.new("CAM_" + name)
    cam = bpy.data.objects.new("CAM_" + name, cd)
    sc.collection.objects.link(cam)
    cam.location = loc
    cam.rotation_euler = (mathutils.Vector(target) - cam.location).to_track_quat("-Z", up_axis).to_euler()
    cam["ams_lens"] = lens_ or 0.0


add_cam("Superior", CTR + mathutils.Vector((0, -0.12, 1.05)), CTR, "Y", 150.0)
add_cam("Inferior", CTR + mathutils.Vector((0, -0.12, -1.05)), CTR + mathutils.Vector((0, 0, -0.012)), "Y", 165.0)
tgt = mathutils.Vector((0.006, -0.02, 0.022))
d = mathutils.Vector((0.45, -0.78, 0.25)).normalized()
add_cam("Coronary_Detail", tgt + d * 0.95, tgt, "Z", 160.0)

lights = [o for o in sc.objects if o.type == "LIGHT"]
base = {o.name: o.location.copy() for o in lights}
os.makedirs(out_dir, exist_ok=True)
tag = {0: "Photoreal", 1: "Educational"}[mode]
for v in views:
    cam = bpy.data.objects["CAM_" + v]
    cam.data.lens = cam.get("ams_lens") or lens
    sc.camera = cam
    dv = cam.location - CTR
    yaw = math.atan2(dv.x, -dv.y) if abs(dv.z) < 0.8 * dv.length else 0.0
    R = mathutils.Matrix.Rotation(yaw, 3, "Z")
    for o in lights:
        o.location = CTR + R @ (base[o.name] - CTR)
        o.rotation_euler = (CTR - o.location).to_track_quat("-Z", "Y").to_euler()
    sc.render.filepath = os.path.join(out_dir, f"AMS_Heart_v005_{v}_{tag}_{bg}_{W}x{Hh}.png")
    t = time.time()
    bpy.ops.render.render(write_still=True)
    print(f"RENDERED {v} {tag} {bg} {W}x{Hh} {S}spp in {time.time() - t:.0f}s -> {sc.render.filepath}", flush=True)
