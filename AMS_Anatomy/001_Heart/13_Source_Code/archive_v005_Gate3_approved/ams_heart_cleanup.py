"""Remove tiny disconnected fragments (< min_faces) from every mesh in the master and save as a new version."""
import sys, bpy, bmesh
a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
src, dst, min_faces = a[0], a[1], int(a[2]) if len(a) > 2 else 200
bpy.ops.wm.open_mainfile(filepath=src)
CORE = ("Heart_Tissue", "Epicardial_Fat", "Coronary_Arteries", "Cardiac_Veins")
# valve, chordae and nodule objects are built from many small separate parts on purpose: never cleaned
for ob in [o for o in bpy.data.objects if o.type == "MESH" and any(k in o.name for k in CORE)]:
    bm = bmesh.new(); bm.from_mesh(ob.data); bm.faces.ensure_lookup_table()
    seen, kill = set(), []
    for f in bm.faces:
        if f.index in seen: continue
        comp, stack = [f], [f]; seen.add(f.index)
        while stack:
            g = stack.pop()
            for e in g.edges:
                for h in e.link_faces:
                    if h.index not in seen:
                        seen.add(h.index); stack.append(h); comp.append(h)
        if len(comp) < min_faces: kill += comp
    if kill:
        vs = {v for f in kill for v in f.verts}
        bmesh.ops.delete(bm, geom=list(vs), context="VERTS")
        bm.to_mesh(ob.data); print(ob.name, "removed fragment faces:", len(kill))
    bm.free()
bpy.ops.wm.save_as_mainfile(filepath=dst, compress=True)
