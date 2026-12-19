"""Render named views of the AMS heart master with Cycles (CPU).

Usage: python ams_heart_render_views.py <master.blend> <out_dir> <width> <height> <samples> <view,view,...> [lens]
The studio light rig is rotated about the vertical axis to follow each camera, so every view gets the same
lighting relative to the viewer (no view gets special lighting to hide geometry).
"""
import sys, math, os, time
import bpy, mathutils

a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
blend, out_dir, W, Hh, S, views = a[0], a[1], int(a[2]), int(a[3]), int(a[4]), a[5].split(",")
lens = float(a[6]) if len(a) > 6 else 125.0
bpy.ops.wm.open_mainfile(filepath=blend)
sc = bpy.context.scene
if os.environ.get("AMS_MODE") is not None:          # 0 photoreal, 1 colour-coded educational (v005 materials)
    sc["ams_material_mode"] = int(os.environ["AMS_MODE"])
    sc.view_layers[0]["ams_material_mode"] = int(os.environ["AMS_MODE"])
sc.render.resolution_x, sc.render.resolution_y = W, Hh
sc.render.resolution_percentage = 100
sc.cycles.samples = S
sc.cycles.use_adaptive_sampling = True
sc.cycles.adaptive_threshold = 0.01
sc.cycles.use_denoising = True
sc.cycles.denoiser = "OPENIMAGEDENOISE"
sc.cycles.max_bounces = 8
sc.render.threads_mode = "AUTO"
sc.render.image_settings.file_format = "PNG"
sc.render.image_settings.color_depth = "16"
CTR = mathutils.Vector((0.0, 0.010, 0.040))
lights = [o for o in sc.objects if o.type == "LIGHT"]
base = {o.name: o.location.copy() for o in lights}
os.makedirs(out_dir, exist_ok=True)
for v in views:
    cam = bpy.data.objects["CAM_" + v]
    cam.data.lens = lens
    sc.camera = cam
    d = (cam.location - CTR)
    yaw = math.atan2(d.x, -d.y)  # 0 for anterior camera (at -Y)
    R = mathutils.Matrix.Rotation(yaw, 3, "Z")
    for o in lights:
        o.location = CTR + R @ (base[o.name] - CTR)
        o.rotation_euler = (CTR - o.location).to_track_quat("-Z", "Y").to_euler()
    sc.render.filepath = os.path.join(out_dir, f"AMS_Heart_Gate1_{v}_{W}x{Hh}_{S}spp.png")
    t = time.time()
    bpy.ops.render.render(write_still=True)
    print(f"RENDERED {v} in {time.time()-t:.0f}s -> {sc.render.filepath}", flush=True)
