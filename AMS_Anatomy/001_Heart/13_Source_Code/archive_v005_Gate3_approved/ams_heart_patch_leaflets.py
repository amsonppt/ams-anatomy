"""Rebuild the valve leaflet/cusp solids inside an existing master without re-meshing the heart.
Usage: blender-python ams_heart_patch_leaflets.py <in.blend> <valves.pkl> <out.blend>"""
import sys, pickle, numpy as np, bpy
a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
src, vp, dst = a[:3]
MM = 0.001
VR = pickle.load(open(vp, "rb"))
bpy.ops.wm.open_mainfile(filepath=src)
for name, dd in VR["surfaces"].items():
    ob = bpy.data.objects["AMS_HRT_" + name]
    S = np.asarray(dd["grid"]); nu, nv, _ = S.shape
    F = [(i * nv + j, (i + 1) * nv + j, (i + 1) * nv + j + 1, i * nv + j + 1) for i in range(nu - 1) for j in range(nv - 1)]
    me = bpy.data.meshes.new(ob.data.name + "_v003b"); me.from_pydata((S.reshape(-1, 3) * MM).tolist(), [], F); me.update()
    for mat in ob.data.materials: me.materials.append(mat)
    old = ob.data; ob.data = me
    m = ob.modifiers.new("s", "SOLIDIFY"); m.thickness = dd["thick"] * MM; m.offset = 0.0; m.use_even_offset = False
    m.use_quality_normals = True; m.thickness_clamp = 1.0
    ob.modifiers.new("ss", "SUBSURF").levels = 1
    bpy.context.view_layer.objects.active = ob
    for md in list(ob.modifiers):
        with bpy.context.temp_override(object=ob, active_object=ob):
            bpy.ops.object.modifier_apply(modifier=md.name)
    ob.data.shade_smooth()
    co = np.empty(len(ob.data.vertices) * 3); ob.data.vertices.foreach_get("co", co); co = co.reshape(-1, 3)
    ev = np.empty(len(ob.data.edges) * 2, int); ob.data.edges.foreach_get("vertices", ev); ev = ev.reshape(-1, 2)
    print(name, "faces", len(ob.data.polygons), "longest edge mm", round(float(np.linalg.norm(co[ev[:, 0]] - co[ev[:, 1]], axis=1).max() / MM), 2))
    bpy.data.meshes.remove(old)
bpy.ops.wm.save_as_mainfile(filepath=dst, compress=True)
print("saved", dst)
