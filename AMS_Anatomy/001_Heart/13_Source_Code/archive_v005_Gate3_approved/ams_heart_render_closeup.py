"""Render a close-up of the intact master from any direction (inspection and detail renders).

Usage: python ams_heart_render_closeup.py <master.blend> <out.png> <W> <H> <samples> <tx,ty,tz mm> <dx,dy,dz> <dist_mm> [lens]
The camera sits at target + dir * dist and looks at the target. The studio lights turn with the camera about
the vertical axis, as in ams_heart_render_views.py.
"""
import sys, math, os, time
import bpy, mathutils

a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
blend, out, W, Hh, S = a[0], a[1], int(a[2]), int(a[3]), int(a[4])
tgt = mathutils.Vector([float(x) for x in a[5].split(",")]) * 0.001
dv = mathutils.Vector([float(x) for x in a[6].split(",")]).normalized()
dist = float(a[7]) * 0.001
lens = float(a[8]) if len(a) > 8 else 100.0
bpy.ops.wm.open_mainfile(filepath=blend)
sc = bpy.context.scene
sc.render.resolution_x, sc.render.resolution_y, sc.render.resolution_percentage = W, Hh, 100
sc.cycles.samples = S
sc.cycles.use_adaptive_sampling = True
sc.cycles.adaptive_threshold = 0.01
sc.cycles.use_denoising = True
sc.cycles.denoiser = "OPENIMAGEDENOISE"
sc.render.image_settings.file_format = "PNG"
sc.render.image_settings.color_depth = "16"
cd = bpy.data.cameras.new("CAM_Closeup"); cd.lens = lens; cd.clip_start = 0.002
cam = bpy.data.objects.new("CAM_Closeup", cd); sc.collection.objects.link(cam)
cam.location = tgt + dv * dist
cam.rotation_euler = (-dv).to_track_quat("-Z", "Y").to_euler()
sc.camera = cam
CTR = mathutils.Vector((0.0, 0.010, 0.040))
d = cam.location - CTR
yaw = math.atan2(d.x, -d.y)
R = mathutils.Matrix.Rotation(yaw, 3, "Z")
for o in [o for o in sc.objects if o.type == "LIGHT"]:
    o.location = CTR + R @ (o.location - CTR)
    o.rotation_euler = (CTR - o.location).to_track_quat("-Z", "Y").to_euler()
sc.render.filepath = out
os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
t = time.time()
bpy.ops.render.render(write_still=True)
print(f"RENDERED {out} in {time.time() - t:.0f}s", flush=True)
