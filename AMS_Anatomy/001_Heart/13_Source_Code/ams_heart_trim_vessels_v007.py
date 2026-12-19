"""v007 (Gate 4 rework, user feedback 2026-12-18: great vessels looked misplaced/too long vs reference sheets).
Shortens the great-vessel stubs of the approved v005 master to specimen-length cut ends, as in the user's reference
sheets: arch branches, SVC, IVC, pulmonary artery branches and the four pulmonary veins. Each vessel is cut by a plane
normal to its centreline; the hollow wall is capped with an annulus (outer + lumen loops). Nothing else changes.
Run: python ams_heart_trim_vessels_v007.py <master_v005_uv.blend (read-only)> <out_v007.blend>
"""
import sys, os, time, json
import numpy as np
import bpy, bmesh
from mathutils import Vector
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ams_heart_field as H

# cut rule: (component, axis, op, value): first centreline point (from the heart end) where coord op value
CUTS = [("Brachiocephalic_Trunk", 2, ">=", 114.0), ("Left_Common_Carotid", 2, ">=", 116.0),
        ("Left_Subclavian", 2, ">=", 114.0), ("Superior_Vena_Cava", 2, ">=", 92.0),
        ("Right_Pulmonary_Artery", 0, "<=", -48.0),
        ("Left_Pulmonary_Artery", 0, ">=", 40.0),  # IVC kept as approved: it runs along the diaphragmatic surface
        ("Right_Superior_Pulmonary_Vein", 0, "<=", -38.0), ("Right_Inferior_Pulmonary_Vein", 0, "<=", -38.0),
        ("Left_Superior_Pulmonary_Vein", 0, ">=", 42.0), ("Left_Inferior_Pulmonary_Vein", 0, ">=", 42.0)]
MARGIN = 6.0   # mm beyond vessel radius that counts as "this vessel"
COMPS = {c.name: c for c in H.COMPONENTS}

src, out = sys.argv[-2], sys.argv[-1]
bpy.ops.wm.open_mainfile(filepath=src)
t0 = time.time()
report = {}
planes = []
for nm, ax, op, val in CUTS:
    c = COMPS[nm]; pts, rad = c.pts, c.rad
    ok = pts[:, ax] >= val if op == ">=" else pts[:, ax] <= val
    i = int(np.argmax(ok)); assert ok[i]
    P = pts[i]; T = H.nrm(pts[min(i + 1, len(pts) - 1)] - pts[max(i - 1, 0)])
    seglen = np.linalg.norm(np.diff(pts, axis=0), axis=1); s = np.concatenate([[0], np.cumsum(seglen)])
    dist = pts[i:]
    ext = np.vstack([dist, dist[-1] + np.outer(np.arange(1, 13), H.nrm(pts[-1] - pts[-2]))])  # past the old end
    planes.append(dict(name=nm, P=P, T=T, R=float(rad[i:].max()), dist=ext, kept_len=float(s[i]), removed_len=float(s[-1] - s[i])))
    report[nm] = dict(cut_point_mm=[round(float(x), 1) for x in P], kept_centreline_mm=round(float(s[i]), 1),
                      removed_centreline_mm=round(float(s[-1] - s[i]), 1))

def region_masks(W, pl):
    d = (W - pl['P']) @ pl['T']
    kd = cKDTree(pl['dist']); dd, _ = kd.query(W, distance_upper_bound=pl['R'] + MARGIN + 2)
    near = dd < pl['R'] + MARGIN
    return d, near

for ob in [o for o in bpy.data.objects if o.type == 'MESH']:
    M = np.array(ob.matrix_world, float); Mi = np.linalg.inv(M)
    n = len(ob.data.vertices); co = np.empty(n * 3, np.float32); ob.data.vertices.foreach_get('co', co)
    W = (co.reshape(-1, 3).astype(float) @ M[:3, :3].T + M[:3, 3]) * 1000.0
    hits = []
    for pl in planes:
        d, near = region_masks(W, pl)
        k = int((near & (d > 0)).sum())
        if k: hits.append((pl['name'], k))
    if not hits:
        continue
    print('object', ob.name, 'hits', hits, flush=True)
    if ob.name != 'AMS_HRT_Heart_Tissue_LOD0':
        report.setdefault('_other_objects_touched', {})[ob.name] = hits
        continue
    bm = bmesh.new(); bm.from_mesh(ob.data)
    uv = bm.loops.layers.uv.active
    for pl in planes:
        bm.verts.ensure_lookup_table(); bm.faces.ensure_lookup_table()
        V = np.array([v.co[:] for v in bm.verts]); Wv = (V @ M[:3, :3].T + M[:3, 3]) * 1000.0
        d, near = region_masks(Wv, pl)
        # local plane
        Pl = Mi @ np.append(pl['P'] / 1000.0, 1.0); Tl = H.nrm(Mi[:3, :3] @ pl['T'])
        band = near & (np.abs(d) < 3.0)
        geom_f = list({f for i in np.nonzero(band)[0] for f in bm.verts[i].link_faces})
        geom = geom_f + list({e for f in geom_f for e in f.edges}) + list({v for f in geom_f for v in f.verts})
        bmesh.ops.bisect_plane(bm, geom=geom, plane_co=Vector(Pl[:3]), plane_no=Vector(Tl), dist=1e-7)
        bm.verts.ensure_lookup_table()
        V = np.array([v.co[:] for v in bm.verts]); Wv = (V @ M[:3, :3].T + M[:3, 3]) * 1000.0
        d, near = region_masks(Wv, pl)
        kill = [bm.verts[i] for i in np.nonzero(near & (d > 1e-4))[0]]
        bmesh.ops.delete(bm, geom=kill, context='VERTS')
        bm.verts.ensure_lookup_table()
        V = np.array([v.co[:] for v in bm.verts]); Wv = (V @ M[:3, :3].T + M[:3, 3]) * 1000.0
        d, near = region_masks(Wv, pl)
        onp = near & (np.abs(d) < 1e-3)
        bedges = [e for e in bm.edges if e.is_boundary and onp[e.verts[0].index] and onp[e.verts[1].index]]
        # loops
        adj = {}
        for e in bedges:
            for v in e.verts: adj.setdefault(v, []).append(e)
        seen, loops = set(), []
        for e in bedges:
            if e in seen: continue
            stack, comp = [e], []
            while stack:
                x = stack.pop()
                if x in seen: continue
                seen.add(x); comp.append(x)
                for v in x.verts: stack += [y for y in adj[v] if y not in seen]
            loops.append(comp)
        mat = bedges[0].link_faces[0].material_index if bedges else 0
        res = bmesh.ops.triangle_fill(bm, use_beauty=True, use_dissolve=False, edges=bedges, normal=Vector(Tl))
        newf = [g for g in res['geom'] if isinstance(g, bmesh.types.BMFace)]
        for f in newf:
            f.material_index = mat; f.smooth = True
            f.normal_update()
            if f.normal.dot(Vector(Tl)) < 0: f.normal_flip()
            if uv is not None:
                for lp in f.loops:
                    src_l = [l for l in lp.vert.link_loops if l.face not in newf]
                    if src_l: lp[uv].uv = src_l[0][uv].uv
        report[pl['name']].update(boundary_loops=len(loops), loop_sizes=sorted(len(l) for l in loops),
                                  removed_verts=len(kill), cap_tris=len(newf))
        print(pl['name'], 'loops', len(loops), sorted(len(l) for l in loops), 'removed', len(kill), 'cap', len(newf),
              round(time.time() - t0, 1), flush=True)
    bm.normal_update()
    nb = sum(1 for e in bm.edges if e.is_boundary); nm_ = sum(1 for e in bm.edges if len(e.link_faces) > 2)
    report['_tissue'] = dict(verts=len(bm.verts), faces=len(bm.faces), boundary_edges=nb, nonmanifold_edges=nm_)
    print('tissue', report['_tissue'], flush=True)
    bm.to_mesh(ob.data); bm.free(); ob.data.update()
bpy.ops.wm.save_as_mainfile(filepath=out, compress=False)
json.dump(report, open(os.path.splitext(out)[0] + '_trim_report.json', 'w'), indent=1)
print('saved', out, round(time.time() - t0, 1))
