"""Upgrade the v004 master to v005: the detail pass requested with the user's reference sheets (2026-12-16).

  * coronary arteries and cardiac veins rebuilt from ams_heart_paths_v005 (named branches + epicardial twigs);
  * epicardial fat replaced by ams_heart_fat_v005 (thicker, lobulated, vessel beds);
  * myocardial surface micro-relief: real vertex displacement (fbm, about 0.15 mm) plus fibre striations
    following the subepicardial helix (about 60 degrees to the circumference), auricular crinkles on the appendages;
  * Stage 8 material system: the tissue mesh split into material slots (ventricular and atrial epicardium,
    endocardium, trabecular myocardium, aortic and pulmonary arterial walls, systemic and pulmonary venous walls,
    vessel intima). Every material has two modes, read from the scene property "ams_material_mode":
    0 = photoreal (primary master), 1 = colour-coded educational (red oxygenated, blue deoxygenated).

Usage: python ams_heart_blender_upgrade_v005.py <v004.blend> <paths_v005.pkl> <fat.npz> <out.blend>
"""
import sys, os, pickle
import numpy as np
import bpy
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ams_heart_field as H
from ams_heart_tubes import tube_mesh

a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
src, paths_pkl, fat_npz, out_blend = a[:4]
MM = 0.001
bpy.ops.wm.open_mainfile(filepath=src)
scene = bpy.context.scene
P = pickle.load(open(paths_pkl, "rb"))["paths"]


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
    ob.data.shade_smooth()


def verts_mm(ob):
    co = np.empty(len(ob.data.vertices) * 3, np.float32)
    ob.data.vertices.foreach_get("co", co)
    return co.reshape(-1, 3) / MM


def attr(ob, name, vals, typ="FLOAT", domain="POINT"):
    if name in ob.data.attributes:
        ob.data.attributes.remove(ob.data.attributes[name])
    at = ob.data.attributes.new(name, typ, domain)
    at.data.foreach_set("value", np.asarray(vals, np.int32 if typ == "INT" else np.float32))


def get_attr(ob, name, n, typ=np.float32):
    v = np.empty(n, typ)
    ob.data.attributes[name].data.foreach_get("value", v)
    return v


# ============================================================================================ vessels
def runs(mask):
    out, i, n = [], 0, len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j < n and mask[j]:
                j += 1
            out.append((i, j)); i = j
        else:
            i += 1
    return out


def near_other(pt, name, kind, r_self=0.0):
    for k, q in P.items():
        if k == name or q["kind"] != kind or q.get("twig"):
            continue
        rl = q["r_lumen"]
        dd = np.linalg.norm(q["pts"] - pt, axis=1) - rl - 0.6 * r_self
        if (dd[rl > 0] < 0.0).any():
            return True
    return False


def build_tubes(Vs, Fs, off, pts, rr, nseg):
    V, F = tube_mesh(pts, rr, nseg=nseg)
    Vs.append(V)
    for f in F:
        f = tuple(x + off for x in f)
        Fs.append(f if f[2] != f[3] else f[:3])
    return off + len(V)


def vessel_system(kind, collection, obj_name, voxel, voxel_in):
    names_k = [k for k, v in P.items() if v["kind"] == kind]
    Vo, Fo, oo, Vi, Fi, oi = [], [], 0, [], [], 0
    for k in names_k:
        q = P[k]
        a_, b_ = q["outer_from"], q["outer_to"]
        nseg = 12 if q.get("twig") else 20
        oo = build_tubes(Vo, Fo, oo, q["pts"][a_:b_], q["r"][a_:b_], nseg)
        for i0, i1 in runs(q["r_lumen"] > 0):
            if i1 - i0 < 4:
                continue
            if i1 >= b_ and i1 == len(q["pts"]) and not near_other(q["pts"][i1 - 1], k, kind, q["r_lumen"][i1 - 1]):
                i1 = max(i0 + 3, i1 - 3)
            if i0 <= a_ and i0 == 0 and a_ == 0 and not near_other(q["pts"][0], k, kind, q["r_lumen"][0]):
                i0 = min(i1 - 3, i0 + 3)
            oi = build_tubes(Vi, Fi, oi, q["pts"][i0:i1], q["r_lumen"][i0:i1], 16)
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
    ob.data.materials.clear()
    ob.data.polygons.foreach_set("material_index", np.zeros(len(ob.data.polygons), np.int32))
    ob.data.shade_smooth()
    print(obj_name, "outer faces", n_out, "hollow faces", len(ob.data.polygons), flush=True)
    # label vertices by nearest centreline (KD-tree), mark the luminal surface
    Vv = verts_mm(ob)
    C, lab, R, RL = [], [], [], []
    for li, k in enumerate(names_k):
        C.append(P[k]["pts"]); lab.append(np.full(len(P[k]["pts"]), li)); R.append(P[k]["r"]); RL.append(P[k]["r_lumen"])
    C = np.vstack(C); lab = np.concatenate(lab); R = np.concatenate(R); RL = np.concatenate(RL)
    dist, j = cKDTree(C).query(Vv, k=1)
    L_ = lab[j]
    lumen = (RL[j] > 0) & (dist < 0.5 * (R[j] + RL[j]))
    twig = np.array([1.0 if P[names_k[l]].get("twig") else 0.0 for l in range(len(names_k))])[L_]
    attr(ob, "structure_id", L_, "INT"); attr(ob, "lumen", lumen.astype(np.float32)); attr(ob, "twig", twig)
    ob["structure_names"] = names_k
    for li, k in enumerate(names_k):
        if P[k].get("twig"):
            continue
        vg = ob.vertex_groups.new(name=k)
        idx = np.nonzero(L_ == li)[0].tolist()
        if idx:
            vg.add(idx, 1.0, "REPLACE")
    return ob


old = {n: bpy.data.objects[n] for n in ("AMS_HRT_Coronary_Arteries_LOD0", "AMS_HRT_Cardiac_Veins_LOD0")}
colls = {n: o.users_collection[0] for n, o in old.items()}
for o in old.values():
    me = o.data; bpy.data.objects.remove(o, do_unlink=True); bpy.data.meshes.remove(me)
cor = vessel_system("artery", colls["AMS_HRT_Coronary_Arteries_LOD0"], "AMS_HRT_Coronary_Arteries_LOD0", 0.12, 0.08)
ven = vessel_system("vein", colls["AMS_HRT_Cardiac_Veins_LOD0"], "AMS_HRT_Cardiac_Veins_LOD0", 0.14, 0.10)

# ============================================================================================ fat
fat = bpy.data.objects["AMS_HRT_Epicardial_Fat_LOD0"]
d = np.load(fat_npz)
fc = fat.users_collection[0]
me_old = fat.data
bpy.data.objects.remove(fat, do_unlink=True); bpy.data.meshes.remove(me_old)
fat = mesh_obj("AMS_HRT_Epicardial_Fat_LOD0", d["v"], d["f"], fc)
remesh(fat, 0.22, smooth_iter=2, smooth_fac=0.45)
print("fat faces", len(fat.data.polygons), flush=True)

# ============================================================================================ tissue relief
heart = bpy.data.objects["AMS_HRT_Heart_Tissue_LOD0"]
me = heart.data
nv = len(me.vertices)
Vh = verts_mm(heart)
sid = get_attr(heart, "structure_id", nv, np.int32)
endo = get_attr(heart, "endo", nv)
wv, wa = get_attr(heart, "w_vent", nv), get_attr(heart, "w_atria", nv)
names = list(heart["structure_names"])
NI = {n: i for i, n in enumerate(names)}
nrm = np.empty(nv * 3, np.float32); me.vertex_normals.foreach_get("vector", nrm); nrm = nrm.reshape(-1, 3)

u, rho, th = H.to_local(Vh.astype(np.float64))
beta = np.radians(60.0)
phase = u * np.cos(beta) - rho * th * np.sin(beta)          # constant along the subepicardial fibre direction
ext = endo < 0.5
myo = wv + wa
appendage = np.isin(sid, [NI["Right_Atrial_Appendage"], NI["Left_Atrial_Appendage"]])
NZ = H.ValueNoise(4242)
Q = Vh.astype(np.float32)
h = np.zeros(nv, np.float32)
lowf = NZ.fbm(Q, 3.2, 3).astype(np.float32)
fine = NZ(Q * 1.0 + 31.0, 0.9).astype(np.float32)
stri = np.sin(2 * np.pi * (phase + 0.6 * NZ(Q + 7.0, 2.5)) / 1.15).astype(np.float32)
h += np.where(ext, myo * (0.15 * lowf + 0.045 * stri * wv + 0.03 * fine), 0.0)
h += np.where(ext & appendage, 0.22 * NZ.fbm(Q * 1.0 + 3.0, 1.6, 2), 0.0)           # auricular crinkles
h += np.where(ext, (1 - myo) * 0.05 * lowf, 0.0)                                      # great-vessel walls: faint
h += np.where(~ext, 0.05 * lowf + 0.02 * fine, 0.0)                                   # endocardium: smooth, glossy
Vn = Vh + nrm * h[:, None]
me.vertices.foreach_set("co", (Vn * MM).astype(np.float32).ravel())
me.update()
attr(heart, "fibre_phase", phase.astype(np.float32))
attr(heart, "striation_mask", np.where(ext, np.clip(wv + 0.35 * wa, 0, 1), 0.15).astype(np.float32))
print("tissue relief: |h| p95", round(float(np.percentile(np.abs(h), 95)), 3), "mm", flush=True)

# ---------------------------------------------------------------------------- tissue material slots
SLOTS = ["Epicardium_Ventricular", "Epicardium_Atrial", "Endocardium", "Myocardium_Trabecular",
         "Arterial_Wall_Aortic", "Arterial_Wall_Pulmonary", "Venous_Wall_Systemic", "Venous_Wall_Pulmonary",
         "Vessel_Intima"]
AORTIC = [NI[n] for n in ("Aortic_Root", "Aorta", "Brachiocephalic_Trunk", "Left_Common_Carotid", "Left_Subclavian")]
PULM_A = [NI[n] for n in ("Pulmonary_Trunk", "Right_Pulmonary_Artery", "Left_Pulmonary_Artery")]
SYS_V = [NI[n] for n in ("Superior_Vena_Cava", "Inferior_Vena_Cava")]
PULM_V = [NI[n] for n in names if "Pulmonary_Vein" in n]
VENT = [NI["Ventricles"], NI["RV_Outflow_Tract"]]
cav = get_attr(heart, "cavity_id", nv, np.int32)
cnames = list(heart["cavity_names"])
mf = get_attr(heart, "muscular_feature", nv)
vslot = np.full(nv, 1, np.int32)
vslot[ext & np.isin(sid, VENT)] = 0
vslot[ext & np.isin(sid, AORTIC)] = 4
vslot[ext & np.isin(sid, PULM_A)] = 5
vslot[ext & np.isin(sid, SYS_V)] = 6
vslot[ext & np.isin(sid, PULM_V)] = 7
inner = ~ext
vessel_cav = np.isin(cav, [cnames.index("AO"), cnames.index("PA")])
vslot[inner] = 2
vslot[inner & (mf > 0.5)] = 3
vslot[inner & (vessel_cav | np.isin(sid, AORTIC + PULM_A + SYS_V + PULM_V))] = 8
npoly = len(me.polygons)
ls = np.empty(npoly, np.int32); me.polygons.foreach_get("loop_start", ls)
cv = np.empty(len(me.loops), np.int32); me.loops.foreach_get("vertex_index", cv)
fslot = vslot[cv[ls]]
print("tissue slots", {SLOTS[i]: int((fslot == i).sum()) for i in range(len(SLOTS))}, flush=True)

# ============================================================================================ materials
scene["ams_material_mode"] = 0          # 0 photoreal (primary), 1 colour-coded educational


def mode_mix(nt, photo, edu):
    """RGBA or float mix driven by the scene property ams_material_mode."""
    at = nt.nodes.new("ShaderNodeAttribute"); at.attribute_type = "VIEW_LAYER"; at.attribute_name = "ams_material_mode"
    if isinstance(photo, (tuple, list)):
        mx = nt.nodes.new("ShaderNodeMix"); mx.data_type = "RGBA"
        mx.inputs[6].default_value = photo; mx.inputs[7].default_value = edu
        nt.links.new(at.outputs["Fac"], mx.inputs["Factor"])
        return mx.outputs[2]
    mx = nt.nodes.new("ShaderNodeMix"); mx.data_type = "FLOAT"
    mx.inputs[2].default_value = photo; mx.inputs[3].default_value = edu
    nt.links.new(at.outputs["Fac"], mx.inputs["Factor"])
    return mx.outputs[0]


def S(bsdf, k, v):
    if k in bsdf.inputs:
        if hasattr(v, "is_linked") or type(v).__name__ == "NodeSocketFloat" or hasattr(v, "node"):
            bsdf.id_data.links.new(v, bsdf.inputs[k])
        else:
            bsdf.inputs[k].default_value = v


def make_mat(name, photo, edu, rough=(0.38, 0.36), coat=0.55, coat_rough=0.09, sss=0.12, sss_r=(1.0, 0.3, 0.18),
             spec=0.5, mottle=0.18, mottle_mm=7.0, bump_mm=0.45, bump_s=0.12, striation=0.0, lobule_mm=None,
             crease=0.35):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    bsdf = nt.nodes["Principled BSDF"]
    tc = nt.nodes.new("ShaderNodeTexCoord")
    col = mode_mix(nt, photo, edu)
    # organic colour mottling (value and slight hue shift)
    nz = nt.nodes.new("ShaderNodeTexNoise"); nz.inputs["Scale"].default_value = 1 / (mottle_mm * MM)
    nz.inputs["Detail"].default_value = 5; nt.links.new(tc.outputs["Object"], nz.inputs["Vector"])
    hs = nt.nodes.new("ShaderNodeHueSaturation")
    mr = nt.nodes.new("ShaderNodeMapRange"); mr.inputs[3].default_value = 1 - mottle; mr.inputs[4].default_value = 1 + mottle * 0.7
    nt.links.new(nz.outputs["Fac"], mr.inputs[0]); nt.links.new(mr.outputs[0], hs.inputs["Value"])
    nt.links.new(col, hs.inputs["Color"])
    out_col = hs.outputs["Color"]
    if crease:
        # darker colour in creases (Cycles pointiness)
        geo = nt.nodes.new("ShaderNodeNewGeometry")
        cr = nt.nodes.new("ShaderNodeMapRange"); cr.inputs[1].default_value = 0.42; cr.inputs[2].default_value = 0.56
        cr.inputs[3].default_value = 1 - crease; cr.inputs[4].default_value = 1.0
        nt.links.new(geo.outputs["Pointiness"], cr.inputs[0])
        mul = nt.nodes.new("ShaderNodeMix"); mul.data_type = "RGBA"; mul.blend_type = "MULTIPLY"
        mul.inputs["Factor"].default_value = 1.0
        nt.links.new(out_col, mul.inputs[6])
        cc = nt.nodes.new("ShaderNodeCombineColor")
        for i in range(3):
            nt.links.new(cr.outputs[0], cc.inputs[i])
        nt.links.new(cc.outputs[0], mul.inputs[7])
        out_col = mul.outputs[2]
    nt.links.new(out_col, bsdf.inputs["Base Color"])
    nt.links.new(mode_mix(nt, rough[0], rough[1]), bsdf.inputs["Roughness"])
    S(bsdf, "Subsurface Weight", sss); S(bsdf, "Subsurface Radius", sss_r); S(bsdf, "Subsurface Scale", 0.0012)
    S(bsdf, "Coat Weight", coat); S(bsdf, "Coat Roughness", coat_rough); S(bsdf, "Specular IOR Level", spec)
    # micro-relief: fine noise + optional fibre striations / fat lobules
    fn = nt.nodes.new("ShaderNodeTexNoise"); fn.inputs["Scale"].default_value = 1 / (bump_mm * MM)
    fn.inputs["Detail"].default_value = 8; nt.links.new(tc.outputs["Object"], fn.inputs["Vector"])
    hgt = fn.outputs["Fac"]
    if striation:
        ph = nt.nodes.new("ShaderNodeAttribute"); ph.attribute_name = "fibre_phase"
        mk = nt.nodes.new("ShaderNodeAttribute"); mk.attribute_name = "striation_mask"
        dn = nt.nodes.new("ShaderNodeTexNoise"); dn.inputs["Scale"].default_value = 1 / (2.0 * MM)
        nt.links.new(tc.outputs["Object"], dn.inputs["Vector"])
        add = nt.nodes.new("ShaderNodeMath"); add.operation = "MULTIPLY_ADD"
        nt.links.new(dn.outputs["Fac"], add.inputs[0]); add.inputs[1].default_value = 0.9
        nt.links.new(ph.outputs["Fac"], add.inputs[2])
        sn = nt.nodes.new("ShaderNodeMath"); sn.operation = "SINE"
        mul = nt.nodes.new("ShaderNodeMath"); mul.operation = "MULTIPLY"; mul.inputs[1].default_value = 2 * np.pi / 0.55
        nt.links.new(add.outputs[0], mul.inputs[0]); nt.links.new(mul.outputs[0], sn.inputs[0])
        sm = nt.nodes.new("ShaderNodeMath"); sm.operation = "MULTIPLY"
        nt.links.new(sn.outputs[0], sm.inputs[0]); nt.links.new(mk.outputs["Fac"], sm.inputs[1])
        mx = nt.nodes.new("ShaderNodeMath"); mx.operation = "MULTIPLY_ADD"
        nt.links.new(sm.outputs[0], mx.inputs[0]); mx.inputs[1].default_value = striation
        nt.links.new(hgt, mx.inputs[2]); hgt = mx.outputs[0]
    if lobule_mm:
        vo = nt.nodes.new("ShaderNodeTexVoronoi"); vo.inputs["Scale"].default_value = 1 / (lobule_mm * MM)
        nt.links.new(tc.outputs["Object"], vo.inputs["Vector"])
        mx = nt.nodes.new("ShaderNodeMath"); mx.operation = "MULTIPLY_ADD"
        nt.links.new(vo.outputs["Distance"], mx.inputs[0]); mx.inputs[1].default_value = -1.2
        nt.links.new(hgt, mx.inputs[2]); hgt = mx.outputs[0]
    b = nt.nodes.new("ShaderNodeBump"); b.inputs["Strength"].default_value = bump_s; b.inputs["Distance"].default_value = 0.0003
    nt.links.new(hgt, b.inputs["Height"]); nt.links.new(b.outputs["Normal"], bsdf.inputs["Normal"])
    nt.links.new(b.outputs["Normal"], bsdf.inputs["Coat Normal"]) if "Coat Normal" in bsdf.inputs else None
    m["ams_modes"] = "0 photoreal / 1 educational (scene property ams_material_mode)"
    return m


RED_O = (0.62, 0.035, 0.028, 1)      # educational: oxygenated
BLUE = (0.055, 0.13, 0.52, 1)        # educational: deoxygenated
MATS = {
    "Epicardium_Ventricular": make_mat("AMS_MAT_Epicardium_Ventricular", (0.22, 0.032, 0.024, 1), (0.42, 0.035, 0.028, 1),
                                       striation=0.25, bump_s=0.09, mottle=0.22),
    "Epicardium_Atrial": make_mat("AMS_MAT_Epicardium_Atrial", (0.24, 0.045, 0.038, 1), (0.46, 0.06, 0.05, 1),
                                  striation=0.15, bump_s=0.18, mottle=0.25),
    "Endocardium": make_mat("AMS_MAT_Endocardium", (0.40, 0.11, 0.09, 1), (0.55, 0.13, 0.11, 1), rough=(0.30, 0.30),
                            coat=0.65, coat_rough=0.06, sss=0.18, mottle=0.12, bump_s=0.06),
    "Myocardium_Trabecular": make_mat("AMS_MAT_Myocardium_Trabecular", (0.28, 0.045, 0.035, 1), (0.44, 0.05, 0.04, 1),
                                      rough=(0.34, 0.32), sss=0.15, mottle=0.18, bump_s=0.1, crease=0.5),
    "Arterial_Wall_Aortic": make_mat("AMS_MAT_Arterial_Wall_Aortic", (0.74, 0.55, 0.47, 1), RED_O, rough=(0.36, 0.34),
                                     sss=0.25, sss_r=(1.0, 0.55, 0.4), mottle=0.08, bump_s=0.05, crease=0.15),
    "Arterial_Wall_Pulmonary": make_mat("AMS_MAT_Arterial_Wall_Pulmonary", (0.72, 0.52, 0.46, 1), BLUE, rough=(0.36, 0.34),
                                        sss=0.25, sss_r=(1.0, 0.55, 0.4), mottle=0.08, bump_s=0.05, crease=0.15),
    "Venous_Wall_Systemic": make_mat("AMS_MAT_Venous_Wall_Systemic", (0.30, 0.10, 0.14, 1), BLUE, rough=(0.34, 0.34),
                                     sss=0.2, sss_r=(0.7, 0.35, 0.5), mottle=0.1, bump_s=0.05, crease=0.2),
    "Venous_Wall_Pulmonary": make_mat("AMS_MAT_Venous_Wall_Pulmonary", (0.36, 0.10, 0.10, 1), RED_O, rough=(0.34, 0.34),
                                      sss=0.2, mottle=0.1, bump_s=0.05, crease=0.2),
    "Vessel_Intima": make_mat("AMS_MAT_Vessel_Intima", (0.82, 0.66, 0.58, 1), (0.85, 0.55, 0.50, 1), rough=(0.28, 0.28),
                              coat=0.6, coat_rough=0.05, sss=0.2, mottle=0.06, bump_s=0.03, crease=0.1),
}
me.materials.clear()
for s_ in SLOTS:
    me.materials.append(MATS[s_])
me.polygons.foreach_set("material_index", fslot)
me.update()

fat.data.materials.append(make_mat("AMS_MAT_Epicardial_Fat", (0.80, 0.50, 0.10, 1), (0.95, 0.68, 0.10, 1),
                                   rough=(0.30, 0.30), coat=0.5, coat_rough=0.08, sss=0.25, sss_r=(1.0, 0.75, 0.35),
                                   mottle=0.15, mottle_mm=4.0, bump_mm=0.6, bump_s=0.12, lobule_mm=0.9, crease=0.3))
cor.data.materials.append(make_mat("AMS_MAT_Coronary_Artery", (0.42, 0.04, 0.03, 1), (0.78, 0.04, 0.03, 1),
                                   rough=(0.32, 0.30), coat=0.55, sss=0.2, mottle=0.08, bump_s=0.04, crease=0.15))
ven.data.materials.append(make_mat("AMS_MAT_Cardiac_Vein", (0.09, 0.035, 0.12, 1), (0.04, 0.10, 0.55, 1),
                                   rough=(0.30, 0.30), coat=0.55, sss=0.1, sss_r=(0.6, 0.35, 0.7), mottle=0.08,
                                   bump_s=0.04, crease=0.15))
# valves and subvalvular apparatus: mode-aware versions
VM = {"AMS_MAT_Valve_Leaflet_Photoreal": make_mat("AMS_MAT_Valve_Leaflet", (0.86, 0.72, 0.58, 1), (0.93, 0.80, 0.68, 1),
                                                  rough=(0.34, 0.34), coat=0.5, sss=0.45, sss_r=(1.0, 0.7, 0.5),
                                                  mottle=0.08, bump_s=0.04, crease=0.1),
      "AMS_MAT_Chordae_Tendineae_Photoreal": make_mat("AMS_MAT_Chordae_Tendineae", (0.90, 0.82, 0.70, 1),
                                                      (0.95, 0.88, 0.78, 1), rough=(0.3, 0.3), sss=0.4, mottle=0.05,
                                                      bump_s=0.02, crease=0.05),
      "AMS_MAT_Fibrous_Annulus_Photoreal": make_mat("AMS_MAT_Fibrous_Annulus", (0.80, 0.66, 0.54, 1),
                                                    (0.88, 0.74, 0.62, 1), rough=(0.4, 0.4), sss=0.35, mottle=0.06,
                                                    bump_s=0.04, crease=0.1)}
for o in bpy.data.objects:
    if o.type == "MESH":
        for i, sl in enumerate(o.material_slots):
            if sl.material and sl.material.name in VM:
                o.material_slots[i].material = VM[sl.material.name]
# blood (for later sections and animation; not assigned in the static master)
blood = make_mat("AMS_MAT_Blood", (0.25, 0.008, 0.006, 1), (0.35, 0.01, 0.01, 1), rough=(0.12, 0.12), coat=0.0,
                 sss=0.6, sss_r=(1.0, 0.1, 0.05), mottle=0.03, bump_s=0.0, crease=0.0)
blood.use_fake_user = True
for mname in [m.name for m in bpy.data.materials if m.users == 0 and not m.use_fake_user]:
    bpy.data.materials.remove(bpy.data.materials[mname])

tot = sum(len(o.data.polygons) for o in bpy.data.objects if o.type == "MESH")
print("TOTAL faces", tot, {o.name: len(o.data.polygons) for o in (heart, fat, cor, ven)}, flush=True)
heart["ams_version"] = "v005 detail pass (user reference sheets 2026-12-16)"
bpy.ops.wm.save_mainfile(filepath=out_blend, compress=False)
print("saved", out_blend)
