"""Programmatic Gate 1 checks on the LOD0 master: mesh integrity + external anatomical rules.

Usage: python ams_heart_validate_gate1.py <master.blend> <out.json>
"""
import sys, os, json
import numpy as np
import bpy, bmesh

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ams_heart_field as H

a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
bpy.ops.wm.open_mainfile(filepath=a[0])
R = {"objects": {}, "anatomy": {}}

for ob in [o for o in bpy.data.objects if o.type == "MESH"]:
    bm = bmesh.new(); bm.from_mesh(ob.data)
    nonman = sum(1 for e in bm.edges if not e.is_manifold)
    boundary = sum(1 for e in bm.edges if e.is_boundary)
    bm.verts.ensure_lookup_table()
    # loose parts via linked faces
    seen = set(); parts = 0; sizes = []
    for f in bm.faces:
        if f.index in seen: continue
        parts += 1; stack = [f]; seen.add(f.index); n = 0
        while stack:
            g = stack.pop(); n += 1
            for e in g.edges:
                for h in e.link_faces:
                    if h.index not in seen:
                        seen.add(h.index); stack.append(h)
        sizes.append(n)
    co = np.array([v.co[:] for v in bm.verts]) * 1000
    tri_area = sum(f.calc_area() for f in bm.faces) * 1e6
    vol = bm.calc_volume(signed=True) * 1e9
    R["objects"][ob.name] = dict(vertices=len(bm.verts), faces=len(bm.faces), triangles_equiv=sum(len(f.verts) - 2 for f in bm.faces),
                                 non_manifold_edges=nonman, boundary_edges=boundary, connected_parts=parts,
                                 smallest_parts=sorted(sizes)[:5], surface_area_mm2=round(tri_area),
                                 enclosed_volume_ml=round(vol / 1000, 1),
                                 bbox_mm=[co.min(0).round(1).tolist(), co.max(0).round(1).tolist()])
    bm.free()

# ---- anatomical rules on the heart surface
hs = bpy.data.objects["AMS_HRT_Heart_Surface_LOD0"]
me = hs.data
n = len(me.polygons)
cen = np.empty(n * 3); me.polygons.foreach_get("center", cen); cen = cen.reshape(-1, 3) * 1000
nor = np.empty(n * 3); me.polygons.foreach_get("normal", nor); nor = nor.reshape(-1, 3)
area = np.empty(n); me.polygons.foreach_get("area", area); area *= 1e6
_, parts = H.field_points(cen, return_parts=True)
names = list(parts); D = np.stack([parts[k] for k in names], 1); lab = np.array(names)[np.argmin(D, 1)]
vent = (lab == "Ventricles") | (lab == "RV_Outflow_Tract")
u, rho, th = H.to_local(cen)
ant_g, post_g = H.groove_angles(u)
rel = H.ang_d(th, ant_g)
span = H.ang_d(post_g, ant_g)
is_rv = vent & ((((rel > 0) & (rel < span)) & (H.rv_height(u) > 0.5)) | (lab == "RV_Outflow_Tract"))
is_lv = vent & ~is_rv
facing_ant = nor @ np.array([0, -1.0, 0])
w = area * np.clip(facing_ant, 0, None)   # projected area onto the coronal plane (front-facing)
front = vent & (facing_ant > 0)
R["anatomy"]["RV_share_of_anterior_ventricular_projection"] = round(float(w[front & is_rv].sum() / w[front].sum()), 3)
# apex = ventricular point furthest along the long axis
iapex = np.argmax(np.where(vent, u, -1e9))
R["anatomy"]["apex_point_mm"] = cen[iapex].round(1).tolist()
R["anatomy"]["apex_formed_by"] = "LV" if is_lv[iapex] else "RV"
tip = vent & (u > u[iapex] - 8)
R["anatomy"]["LV_share_of_apical_8mm_cap_area"] = round(float(area[tip & is_lv].sum() / area[tip].sum()), 3)
# left border: ventricular faces with outward normal pointing to patient's left
left = vent & (nor[:, 0] > 0.6)
R["anatomy"]["LV_share_of_left_border_area"] = round(float(area[left & is_lv].sum() / area[left].sum()), 3)
# chamber centroid positions (from the generating components)
cy = {}
for k in ("Left_Atrium", "Right_Atrium", "Ventricles"):
    m = lab == k
    cy[k] = np.average(cen[m], axis=0, weights=area[m]).round(1).tolist()
R["anatomy"]["surface_centroids_mm"] = cy
R["anatomy"]["LA_is_most_posterior_chamber"] = bool(cy["Left_Atrium"][1] > max(cy["Right_Atrium"][1], cy["Ventricles"][1]))
# single apex: count local maxima of u over ventricular faces near the tip (coarse grid in theta)
uu = u[tip]; tt = th[tip]
bins = np.linspace(-np.pi, np.pi, 25)
mx = [uu[(tt >= bins[i]) & (tt < bins[i + 1])].max() if np.any((tt >= bins[i]) & (tt < bins[i + 1])) else np.nan for i in range(24)]
R["anatomy"]["apex_tip_spread_mm"] = round(float(np.nanmax(mx) - np.nanmin(mx)), 2)
json.dump(R, open(a[1], "w"), indent=2)
print(json.dumps(R, indent=2))
