"""Stage 8: UV-unwrap the main surfaces and bake the procedural photoreal materials to image maps.

The procedural node materials stay the source of truth (they carry both colour modes and resolution-free detail).
The baked maps are the portable version for other engines and for LOD work: base colour, roughness and a
tangent-space normal map (micro-relief, fibre striation, fat lobules) per object.

Usage: python ams_heart_bake_v005.py <master.blend> <out_dir> <size> <objects,...> [out_blend]
Writes <out_dir>/<object>_<Pass>_<size>.png and, if out_blend is given, a copy of the master with UV maps.
"""
import sys, os, time
import bpy

a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
src, out_dir, size, objs = a[0], a[1], int(a[2]), a[3].split(",")
out_blend = a[4] if len(a) > 4 else None
os.makedirs(out_dir, exist_ok=True)
bpy.ops.wm.open_mainfile(filepath=src)
sc = bpy.context.scene
sc["ams_material_mode"] = 0
sc.render.engine = "CYCLES"
sc.cycles.device = "CPU"
sc.render.bake.margin = 6
sc.render.bake.use_selected_to_active = False


def select_only(ob):
    for o in bpy.context.view_layer.objects:
        o.select_set(False)
    ob.select_set(True)
    bpy.context.view_layer.objects.active = ob


for name in objs:
    ob = bpy.data.objects[name]
    t0 = time.time()
    select_only(ob)
    if "AMS_UV" not in ob.data.uv_layers:
        ob.data.uv_layers.new(name="AMS_UV")
    ob.data.uv_layers.active = ob.data.uv_layers["AMS_UV"]
    bpy.ops.object.mode_set(mode="EDIT")
    bpy.ops.mesh.select_all(action="SELECT")
    bpy.ops.uv.smart_project(angle_limit=1.15, island_margin=0.0008, area_weight=1.0, scale_to_bounds=True)
    bpy.ops.object.mode_set(mode="OBJECT")
    print(name, "unwrapped", len(ob.data.polygons), "faces", round(time.time() - t0), "s", flush=True)
    for pas, typ, cs in (("BaseColor", "DIFFUSE", "sRGB"), ("Roughness", "ROUGHNESS", "Non-Color"),
                         ("Normal", "NORMAL", "Non-Color")):
        img = bpy.data.images.new(f"{name}_{pas}_{size}", size, size, alpha=False, float_buffer=(pas == "Normal"))
        img.colorspace_settings.name = cs
        nodes = []
        for sl in ob.material_slots:
            nt = sl.material.node_tree
            n = nt.nodes.new("ShaderNodeTexImage"); n.image = img
            nt.nodes.active = n; nodes.append((nt, n))
        sc.cycles.samples = 4 if typ == "NORMAL" else 1
        kw = {}
        if typ == "DIFFUSE":
            sc.render.bake.use_pass_direct = False; sc.render.bake.use_pass_indirect = False
            sc.render.bake.use_pass_color = True
        if typ == "NORMAL":
            sc.render.bake.normal_space = "TANGENT"
        t1 = time.time()
        bpy.ops.object.bake(type=typ)
        fp = os.path.join(out_dir, f"{name}_{pas}_{size}.png")
        img.filepath_raw = fp; img.file_format = "PNG"
        img.save()
        for nt, n in nodes:
            nt.nodes.remove(n)
        print(" baked", pas, round(time.time() - t1), "s ->", fp, flush=True)
if out_blend:
    for img in list(bpy.data.images):
        if img.name.startswith(tuple(objs)):
            bpy.data.images.remove(img)
    bpy.ops.wm.save_as_mainfile(filepath=out_blend, compress=True)
    print("saved", out_blend)
