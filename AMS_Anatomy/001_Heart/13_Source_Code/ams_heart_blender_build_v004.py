"""Assemble the AMS Heart LOD0 master scene, v004 (Stage 7: hollow coronary arteries and cardiac veins whose lumens
join the coronary ostia and the coronary sinus ostium, septal perforators, thinner fossa ovalis).

Usage: python ams_heart_blender_build_v004.py <prefix_of_npz> <paths.pkl> <out.blend> <features.pkl> <valves.pkl>
Scene units: metres. Axes: +X patient left, -Y anterior, +Z superior.
"""
import sys, os, pickle, math
import numpy as np
import bpy, bmesh, mathutils

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ams_heart_field as H
from ams_heart_tubes import tube_mesh

prefix, paths_pkl, out_blend, feats_pkl, valves_pkl = (sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:6])[:5]
import ams_heart_internal as I, ams_heart_features as FT
MM = 0.001

bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
scene.unit_settings.system = "METRIC"
scene.unit_settings.length_unit = "MILLIMETERS"


def coll(name, parent=None):
    c = bpy.data.collections.new(name)
    (parent or scene.collection).children.link(c)
    return c


ROOT = coll("AMS_Heart_001")
C_MYO = coll("Myocardium_Septa_and_Great_Vessel_Walls", ROOT)
C_VAL = coll("Valves_and_Subvalvular_Apparatus", ROOT)
C_FAT = coll("Epicardial_Adipose_Tissue", ROOT)
C_COR = coll("Coronary_Arteries", ROOT)
C_VEN = coll("Cardiac_Veins", ROOT)
C_RIG = coll("Studio", scene.collection)


def mesh_obj(name, V, F, collection):
    me = bpy.data.meshes.new(name)
    me.from_pydata((np.asarray(V) * MM).tolist(), [], [list(map(int, f)) for f in F])
    me.validate(); me.update()
    ob = bpy.data.objects.new(name, me)
    collection.objects.link(ob)
    return ob


def apply_mod(ob, typ, **kw):
    bpy.context.view_layer.objects.active = ob
    for o in bpy.context.view_layer.objects:
        o.select_set(o == ob)
    m = ob.modifiers.new(typ.lower(), typ)
    for k, v in kw.items():
        setattr(m, k, v)
    bpy.ops.object.modifier_apply(modifier=m.name)


def remesh(ob, voxel_mm, smooth_iter=0, smooth_fac=0.5):
    apply_mod(ob, "REMESH", mode="VOXEL", voxel_size=voxel_mm * MM, adaptivity=0.0, use_smooth_shade=True)
    if smooth_iter:
        apply_mod(ob, "SMOOTH", factor=smooth_fac, iterations=smooth_iter)
    for p in ob.data.polygons:
        pass
    ob.data.shade_smooth()


def verts_mm(ob):
    co = np.empty(len(ob.data.vertices) * 3, np.float32)
    ob.data.vertices.foreach_get("co", co)
    return co.reshape(-1, 3) / MM


def add_float_attr(ob, name, vals):
    a = ob.data.attributes.new(name, "FLOAT", "POINT")
    a.data.foreach_set("value", np.asarray(vals, np.float32))


def add_int_attr(ob, name, vals):
    a = ob.data.attributes.new(name, "INT", "POINT")
    a.data.foreach_set("value", np.asarray(vals, np.int32))


# ------------------------------------------------------------------ heart surface + great vessels
d = np.load(prefix + "_heart.npz")
heart = mesh_obj("AMS_HRT_Heart_Tissue_LOD0", d["v"], d["f"], C_MYO)
remesh(heart, 0.26, smooth_iter=1, smooth_fac=0.35)
Vh = verts_mm(heart)
print("heart verts", len(Vh), "faces", len(heart.data.polygons), flush=True)

# structure labels + smooth tissue weights from the generating field
_, parts = H.field_points(Vh, return_parts=True)
names = list(parts.keys())
D = np.stack([parts[n] for n in names], 1)
sid = np.argmin(D, 1)
groups = {"vent": [], "atria": [], "artery": [], "vein": []}
for i, c in enumerate(H.COMPONENTS):
    groups[c.group].append(i)
G = np.stack([D[:, idx].min(1) for idx in groups.values()], 1)
tau = 1.4
W = np.exp(-(G - G.min(1, keepdims=True)) / tau)
W /= W.sum(1, keepdims=True)
for j, g in enumerate(groups):
    add_float_attr(heart, "w_" + g, W[:, j])
add_int_attr(heart, "structure_id", sid)
heart["structure_names"] = names
for i, n in enumerate(names):
    vg = heart.vertex_groups.new(name=n)
    idx = np.nonzero(sid == i)[0].tolist()
    if idx:
        vg.add(idx, 1.0, "REPLACE")

# endocardial / luminal surface labels (Gate 2)
f_ext = H.field_points(Vh)
is_ext = np.abs(f_ext) < 0.35
CAVS = I.make_cavities()
FEATS = pickle.load(open(feats_pkl, "rb"))
Gc, _ = I.cavity_parts(Vh.astype(np.float32), CAVS)
gnames = list(Gc)
cav_id = np.stack([Gc[g] for g in gnames], 1).argmin(1)
Tf = FT.feature_field(Vh.astype(np.float32), FEATS)
add_float_attr(heart, "endo", (~is_ext).astype(np.float32))
add_float_attr(heart, "muscular_feature", np.clip(1.0 - Tf / 1.2, 0, 1) * (~is_ext))
add_int_attr(heart, "cavity_id", np.where(is_ext, -1, cav_id))
heart["cavity_names"] = gnames
for i, g in enumerate(gnames):
    vg = heart.vertex_groups.new(name="Endocardium_" + g)
    idx = np.nonzero((~is_ext) & (cav_id == i))[0].tolist()
    if idx:
        vg.add(idx, 1.0, "REPLACE")
print("endocardial verts", int((~is_ext).sum()), "of", len(Vh), flush=True)

# ------------------------------------------------------------------ epicardial fat
d = np.load(prefix + "_fat.npz")
fat = mesh_obj("AMS_HRT_Epicardial_Fat_LOD0", d["v"], d["f"], C_FAT)
remesh(fat, 0.25, smooth_iter=2, smooth_fac=0.5)

# ------------------------------------------------------------------ coronary arteries and cardiac veins
P = pickle.load(open(paths_pkl, "rb"))["paths"]


def runs(mask):
    out, i, n = [], 0, len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j < n and mask[j]:
                j += 1
            out.append((i, j))
            i = j
        else:
            i += 1
    return out


def near_other(pt, name, kind, r_self=0.0):
    """True when the lumen end at pt opens into another vessel's lumen (lumen tubes overlap)."""
    for k, q in P.items():
        if k == name or q["kind"] != kind:
            continue
        rl = q["r_lumen"]
        dd = np.linalg.norm(q["pts"] - pt, axis=1) - rl - 0.6 * r_self
        if (dd[rl > 0] < 0.0).any():
            return True
    return False


def build_tubes(name, Vs, Fs, off, pts, rr, nseg):
    V, F = tube_mesh(pts, rr, nseg=nseg)
    Vs.append(V)
    for f in F:
        f = tuple(x + off for x in f)
        Fs.append(f if f[2] != f[3] else f[:3])
    return off + len(V)


def vessel_system(kind, collection, obj_name, voxel, voxel_in):
    """Hollow vessel tree: union of outer tubes minus union of lumen tubes (Manifold boolean)."""
    names_k = [k for k, v in P.items() if v["kind"] == kind]
    Vo, Fo, oo, Vi, Fi, oi = [], [], 0, [], [], 0
    for k in names_k:
        q = P[k]
        a, b = q["outer_from"], q["outer_to"]
        oo = build_tubes(k, Vo, Fo, oo, q["pts"][a:b], q["r"][a:b], 20)
        for i0, i1 in runs(q["r_lumen"] > 0):
            if i1 - i0 < 4:
                continue
            # a free lumen end (not opening into another vessel and not beyond the outer wall) is pulled back 1 mm
            # so the vessel ends closed with a wall at its tip
            if i1 >= b and i1 == len(q["pts"]) and not near_other(q["pts"][i1 - 1], k, kind, q["r_lumen"][i1 - 1]):
                i1 = max(i0 + 3, i1 - 3)
            if i0 <= a and i0 == 0 and a == 0 and not near_other(q["pts"][0], k, kind, q["r_lumen"][0]):
                i0 = min(i1 - 3, i0 + 3)
            oi = build_tubes(k, Vi, Fi, oi, q["pts"][i0:i1], q["r_lumen"][i0:i1], 16)
    ob = mesh_obj(obj_name, np.vstack(Vo), Fo, collection)
    remesh(ob, voxel, smooth_iter=2, smooth_fac=0.5)
    lum = mesh_obj(obj_name + "_LUMEN_TMP", np.vstack(Vi), Fi, collection)
    remesh(lum, voxel_in, smooth_iter=1, smooth_fac=0.4)
    n_out = len(ob.data.polygons)
    bpy.context.view_layer.objects.active = ob
    for o in bpy.context.view_layer.objects:
        o.select_set(o == ob)
    m = ob.modifiers.new("lumen", "BOOLEAN"); m.operation = "DIFFERENCE"; m.object = lum
    m.solver = "MANIFOLD" if "MANIFOLD" in [e.identifier for e in m.bl_rna.properties["solver"].enum_items] else "EXACT"
    bpy.ops.object.modifier_apply(modifier=m.name)
    bpy.data.objects.remove(lum, do_unlink=True)
    # the boolean leaves an empty material slot; clear it so the vessel material lands in slot 0
    ob.data.materials.clear()
    ob.data.polygons.foreach_set("material_index", np.zeros(len(ob.data.polygons), np.int32))
    ob.data.shade_smooth()
    print(obj_name, "outer faces", n_out, "hollow faces", len(ob.data.polygons), flush=True)
    # label each vertex by nearest centreline, and mark the luminal (inner) surface
    Vv = verts_mm(ob)
    best = np.full(len(Vv), 1e9); lab = np.zeros(len(Vv), int); rr_at = np.zeros(len(Vv)); rl_at = np.zeros(len(Vv))
    for li, k in enumerate(names_k):
        C = P[k]["pts"][::2]; R = P[k]["r"][::2]; RL = P[k]["r_lumen"][::2]
        for c0 in range(0, len(C), 64):
            dd = np.linalg.norm(Vv[:, None, :] - C[None, c0:c0 + 64, :], axis=2)
            j = dd.argmin(1); dm = dd[np.arange(len(Vv)), j]
            m_ = dm < best; best[m_] = dm[m_]; lab[m_] = li
            rr_at[m_] = R[c0 + j[m_]]; rl_at[m_] = RL[c0 + j[m_]]
    lumen_surf = (rl_at > 0) & (best < 0.5 * (rr_at + rl_at))
    add_int_attr(ob, "structure_id", lab)
    add_float_attr(ob, "lumen", lumen_surf.astype(np.float32))
    ob["structure_names"] = names_k
    for li, k in enumerate(names_k):
        vg = ob.vertex_groups.new(name=k)
        idx = np.nonzero(lab == li)[0].tolist()
        if idx:
            vg.add(idx, 1.0, "REPLACE")
    return ob


cor = vessel_system("artery", C_COR, "AMS_HRT_Coronary_Arteries_LOD0", 0.12, 0.08)
ven = vessel_system("vein", C_VEN, "AMS_HRT_Cardiac_Veins_LOD0", 0.16, 0.10)

# ------------------------------------------------------------------ materials (photoreal mode, preliminary - Stage 8 refines)

def principled(mat):
    mat.use_nodes = True
    nt = mat.node_tree
    return nt, nt.nodes["Principled BSDF"]


def set_in(bsdf, name, val):
    if name in bsdf.inputs:
        bsdf.inputs[name].default_value = val


def bump_chain(nt, bsdf, scale_mm, strength, detail=6.0, voronoi_mm=None, vstrength=0.0):
    tc = nt.nodes.new("ShaderNodeTexCoord")
    nz = nt.nodes.new("ShaderNodeTexNoise")
    nz.inputs["Scale"].default_value = 1.0 / (scale_mm * MM)
    nz.inputs["Detail"].default_value = detail
    nt.links.new(tc.outputs["Object"], nz.inputs["Vector"])
    b = nt.nodes.new("ShaderNodeBump")
    b.inputs["Strength"].default_value = strength
    b.inputs["Distance"].default_value = 0.0004
    h = nz.outputs["Fac"]
    if voronoi_mm:
        vo = nt.nodes.new("ShaderNodeTexVoronoi")
        vo.feature = "SMOOTH_F1" if hasattr(vo, "feature") else vo.feature
        vo.inputs["Scale"].default_value = 1.0 / (voronoi_mm * MM)
        nt.links.new(tc.outputs["Object"], vo.inputs["Vector"])
        mx = nt.nodes.new("ShaderNodeMath"); mx.operation = "MULTIPLY_ADD"
        nt.links.new(vo.outputs["Distance"], mx.inputs[0]); mx.inputs[1].default_value = vstrength
        nt.links.new(nz.outputs["Fac"], mx.inputs[2])
        h = mx.outputs[0]
    nt.links.new(h, b.inputs["Height"])
    nt.links.new(b.outputs["Normal"], bsdf.inputs["Normal"])
    return tc, nz


def tissue_material():
    m = bpy.data.materials.new("AMS_MAT_Heart_Tissue_Photoreal")
    nt, bsdf = principled(m)
    cols = {"vent": (0.20, 0.034, 0.026, 1), "atria": (0.17, 0.030, 0.036, 1),
            "artery": (0.58, 0.36, 0.29, 1), "vein": (0.14, 0.035, 0.055, 1)}
    # base = ventricles; mix others by attribute weights
    cur = None
    rgb = nt.nodes.new("ShaderNodeRGB"); rgb.outputs[0].default_value = cols["vent"]; cur = rgb.outputs[0]
    for g in ("atria", "artery", "vein"):
        at = nt.nodes.new("ShaderNodeAttribute"); at.attribute_name = "w_" + g
        c = nt.nodes.new("ShaderNodeRGB"); c.outputs[0].default_value = cols[g]
        mx = nt.nodes.new("ShaderNodeMix"); mx.data_type = "RGBA"
        nt.links.new(at.outputs["Fac"], mx.inputs["Factor"])
        nt.links.new(cur, mx.inputs[6]); nt.links.new(c.outputs[0], mx.inputs[7])
        cur = mx.outputs[2]
    # organic colour variation
    tc = nt.nodes.new("ShaderNodeTexCoord")
    nz = nt.nodes.new("ShaderNodeTexNoise"); nz.inputs["Scale"].default_value = 1 / (9 * MM); nz.inputs["Detail"].default_value = 4
    nt.links.new(tc.outputs["Object"], nz.inputs["Vector"])
    hv = nt.nodes.new("ShaderNodeHueSaturation")
    vmap = nt.nodes.new("ShaderNodeMapRange"); vmap.inputs[3].default_value = 0.82; vmap.inputs[4].default_value = 1.12
    nt.links.new(nz.outputs["Fac"], vmap.inputs[0]); nt.links.new(vmap.outputs[0], hv.inputs["Value"])
    ae = nt.nodes.new("ShaderNodeAttribute"); ae.attribute_name = "endo"
    ce = nt.nodes.new("ShaderNodeRGB"); ce.outputs[0].default_value = (0.30, 0.062, 0.05, 1)
    me_ = nt.nodes.new("ShaderNodeMix"); me_.data_type = "RGBA"
    nt.links.new(ae.outputs["Fac"], me_.inputs["Factor"]); nt.links.new(cur, me_.inputs[6]); nt.links.new(ce.outputs[0], me_.inputs[7])
    cur = me_.outputs[2]
    nt.links.new(cur, hv.inputs["Color"])
    nt.links.new(hv.outputs["Color"], bsdf.inputs["Base Color"])
    set_in(bsdf, "Roughness", 0.44)
    set_in(bsdf, "Subsurface Weight", 0.22)
    set_in(bsdf, "Subsurface Radius", (1.0, 0.25, 0.15))
    set_in(bsdf, "Subsurface Scale", 0.0015)
    set_in(bsdf, "Coat Weight", 0.18)
    set_in(bsdf, "Coat Roughness", 0.22)
    set_in(bsdf, "Specular IOR Level", 0.45)
    bump_chain(nt, bsdf, 1.6, 0.18, detail=8, voronoi_mm=0.9, vstrength=0.6)
    return m


def simple_material(name, col, rough, sss, coat, bump_mm, bump_s, vor=None, vs=0.0, sss_r=(1.0, 0.4, 0.2)):
    m = bpy.data.materials.new(name)
    nt, bsdf = principled(m)
    set_in(bsdf, "Base Color", col)
    set_in(bsdf, "Roughness", rough)
    set_in(bsdf, "Subsurface Weight", sss)
    set_in(bsdf, "Subsurface Radius", sss_r)
    set_in(bsdf, "Subsurface Scale", 0.002)
    set_in(bsdf, "Coat Weight", coat)
    set_in(bsdf, "Coat Roughness", 0.15)
    bump_chain(nt, bsdf, bump_mm, bump_s, voronoi_mm=vor, vstrength=vs)
    return m


heart.data.materials.append(tissue_material())
fat.data.materials.append(simple_material("AMS_MAT_Epicardial_Fat_Photoreal", (0.74, 0.50, 0.17, 1), 0.36, 0.45, 0.2,
                                          2.0, 0.35, vor=1.4, vs=-0.8, sss_r=(1.0, 0.8, 0.4)))
cor.data.materials.append(simple_material("AMS_MAT_Coronary_Artery_Photoreal", (0.62, 0.07, 0.05, 1), 0.36, 0.2, 0.2, 0.8, 0.08))
ven.data.materials.append(simple_material("AMS_MAT_Cardiac_Vein_Photoreal", (0.10, 0.05, 0.14, 1), 0.34, 0.2, 0.2, 0.8, 0.06,
                                          sss_r=(0.6, 0.3, 0.6)))

# ------------------------------------------------------------------ valves, annuli, chordae, nodules (Gate 2)
VR = pickle.load(open(valves_pkl, "rb"))
m_leaf = simple_material("AMS_MAT_Valve_Leaflet_Photoreal", (0.80, 0.62, 0.46, 1), 0.38, 0.55, 0.35, 0.6, 0.05,
                         sss_r=(1.0, 0.7, 0.5))
m_chord = simple_material("AMS_MAT_Chordae_Tendineae_Photoreal", (0.86, 0.76, 0.62, 1), 0.33, 0.45, 0.4, 0.5, 0.03,
                          sss_r=(1.0, 0.8, 0.6))
m_ann = simple_material("AMS_MAT_Fibrous_Annulus_Photoreal", (0.78, 0.64, 0.50, 1), 0.42, 0.4, 0.2, 0.8, 0.05)
VCOLL = {}


def vcoll(valve):
    if valve not in VCOLL:
        VCOLL[valve] = coll(valve + "_Valve", C_VAL)
    return VCOLL[valve]


def grid_faces(nu, nv):
    F = []
    for i in range(nu - 1):
        for j in range(nv - 1):
            a = i * nv + j
            F.append((a, a + nv, a + nv + 1, a + 1))
    return F


VALVE_OBJS = []
for name, dd in VR["surfaces"].items():
    S = dd["grid"]
    nu, nv, _ = S.shape
    ob = mesh_obj("AMS_HRT_" + name, S.reshape(-1, 3), grid_faces(nu, nv), vcoll(dd["valve"]))
    apply_mod(ob, "SOLIDIFY", thickness=dd["thick"] * MM, offset=0.0, use_even_offset=False, use_quality_normals=True, thickness_clamp=1.0)  # even offset spiked at folded corners
    apply_mod(ob, "SUBSURF", levels=1, render_levels=1)
    ob.data.shade_smooth()
    ob.data.materials.append(m_leaf)
    ob["ams_thickness_mm"] = float(dd["thick"])
    VALVE_OBJS.append(ob)

for oname, tubes in VR["tubes"].items():
    valve = oname.split("_")[0]
    valve = {"Mitral": "Mitral", "Tricuspid": "Tricuspid", "Aortic": "Aortic", "Pulmonary": "Pulmonary"}[valve]
    Vs, Fs, off = [], [], 0
    for tn, pts, rr in tubes:
        closed = "Annulus" in oname
        V, F = tube_mesh(pts, np.asarray(rr, float), nseg=10 if not closed else 16)
        Vs.append(V)
        for f in F:
            f = tuple(x + off for x in f)
            Fs.append(f if f[2] != f[3] else f[:3])
        off += len(V)
    ob = mesh_obj("AMS_HRT_" + oname, np.vstack(Vs), Fs, vcoll(valve))
    ob.data.shade_smooth()
    ob.data.materials.append(m_chord if "Chordae" in oname else m_ann)
    ob["ams_tube_count"] = len(tubes)
    VALVE_OBJS.append(ob)

for nname, c, r in VR["blobs"]:
    bm = bmesh.new()
    bmesh.ops.create_uvsphere(bm, u_segments=20, v_segments=12, radius=1.0)
    me = bpy.data.meshes.new(nname)
    bm.to_mesh(me); bm.free()
    ob = bpy.data.objects.new("AMS_HRT_" + nname, me)
    vcoll("Aortic" if nname.startswith("Aortic") else "Pulmonary").objects.link(ob)
    ob.location = mathutils.Vector(c * MM)
    ob.scale = mathutils.Vector(r * MM)
    me.shade_smooth()
    me.materials.append(m_leaf)
    VALVE_OBJS.append(ob)
print("valve objects", len(VALVE_OBJS), sum(len(o.data.polygons) for o in VALVE_OBJS), flush=True)

# ------------------------------------------------------------------ registry metadata on objects
REG = {
    heart: ("HRT-0001", "Myocardial tissue volume boundary: epicardium, endocardium of all four chambers, septa, muscular features and great-vessel walls (single closed surface)"),
    fat: ("HRT-0100", "Epicardial adipose tissue"),
    cor: ("HRT-0200", "Coronary arterial tree, right dominant, hollow (wall and lumen), lumens joined to the aortic ostia"),
    ven: ("HRT-0300", "Cardiac venous system and coronary sinus, hollow, coronary sinus lumen opening into the right atrium"),
}
for ob, (uid, desc) in REG.items():
    ob["ams_uid"] = uid
    ob["ams_description"] = desc
    ob["ams_validation_status"] = "procedural approximation - Gate 3 review pending"
for ob in VALVE_OBJS:
    ob["ams_validation_status"] = "procedural approximation - Gate 3 review pending"

# ------------------------------------------------------------------ studio, cameras
world = bpy.data.worlds.new("AMS_Studio_Grey"); scene.world = world; world.use_nodes = True
bg = world.node_tree.nodes["Background"]; bg.inputs[0].default_value = (0.18, 0.18, 0.19, 1); bg.inputs[1].default_value = 0.25
CTR = mathutils.Vector((0.0, 0.010, 0.040))


def area(name, loc, size, energy, color=(1, 1, 1)):
    ld = bpy.data.lights.new(name, "AREA"); ld.size = size; ld.energy = energy; ld.color = color
    ob = bpy.data.objects.new(name, ld); C_RIG.objects.link(ob)
    ob.location = loc
    ob.rotation_euler = (CTR - mathutils.Vector(loc)).to_track_quat("-Z", "Y").to_euler()
    return ob


# lights are re-aimed per view by the render script; these are the anterior defaults
area("Key", (-0.35, -0.45, 0.45), 0.35, 22, (1.0, 0.97, 0.93))
area("Fill", (0.45, -0.35, 0.05), 0.5, 7, (0.92, 0.95, 1.0))
area("Rim", (0.15, 0.55, 0.35), 0.3, 16)
area("Under", (0.0, -0.2, -0.45), 0.4, 2.5)

VIEWS = {
    "Anterior": (0, -1, 0), "Posterior": (0, 1, 0), "Right_Lateral": (-1, 0, 0), "Left_Lateral": (1, 0, 0),
    "Anterior_Left_ThreeQuarter": (0.75, -1, 0.15), "Anterior_Right_ThreeQuarter": (-0.8, -1, 0.15),
}
for nm, dv in VIEWS.items():
    cam = bpy.data.cameras.new("CAM_" + nm); cam.lens = 100; cam.clip_start = 0.01
    co = bpy.data.objects.new("CAM_" + nm, cam); C_RIG.objects.link(co)
    dv = mathutils.Vector(dv).normalized()
    co.location = CTR + dv * 1.05
    co.rotation_euler = (-dv).to_track_quat("-Z", "Y").to_euler()
scene.camera = bpy.data.objects["CAM_Anterior"]

scene.render.engine = "CYCLES"
scene.cycles.device = "CPU"
scene.cycles.samples = 256
scene.cycles.use_denoising = True
scene.view_settings.view_transform = "AgX" if "AgX" in [v.identifier for v in scene.view_settings.bl_rna.properties["view_transform"].enum_items] else "Filmic"
scene.view_settings.look = "None"

tot = sum(len(o.data.polygons) for o in [heart, fat, cor, ven] + VALVE_OBJS)
scene["ams_polycount_faces"] = tot
print("TOTAL faces", tot, {o.name: len(o.data.polygons) for o in (heart, fat, cor, ven)}, flush=True)
bpy.ops.wm.save_as_mainfile(filepath=out_blend, compress=True)
print("saved", out_blend)
