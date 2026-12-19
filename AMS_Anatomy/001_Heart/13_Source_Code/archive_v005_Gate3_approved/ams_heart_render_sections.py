"""Non-destructive cross-sections of the LOD0 master (Section 17) and valve close-ups (Gate 2).

Opens the master, adds cutter boxes (one per cut-surface material class) and Boolean DIFFERENCE modifiers
(Manifold solver, material transfer) to every anatomical mesh, never applying them. The cut face of the
myocardium takes a baked texture (fibre architecture approximation) mapped in the cutter's local space.
Saves AMS_Heart_CrossSections.blend (the master file is not modified) and renders every plane.

Usage: blender-python ams_heart_render_sections.py <master.blend> <tex_dir> <out_blend> <render_dir> <res> <samples> [names,...]
"""
import sys, os, json, math
import numpy as np
import bpy, mathutils

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
args = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
master, tex_dir, out_blend, rdir, RES, SPP = args[:6]
RES, SPP = int(RES), int(SPP)
ONLY = args[6].split(",") if len(args) > 6 and args[6] else None
MM = 0.001
meta = json.load(open(os.path.join(tex_dir, "section_planes.json")))
PL = meta["planes"]

bpy.ops.wm.open_mainfile(filepath=master)
scene = bpy.context.scene
root = bpy.data.collections["AMS_Heart_001"]
C_SEC = bpy.data.collections.new("Section_Cutters"); scene.collection.children.link(C_SEC)


def all_meshes(col):
    out = list(o for o in col.objects if o.type == "MESH")
    for c in col.children:
        out += all_meshes(c)
    return out


MESHES = all_meshes(root)


def classify(ob):
    n = ob.name
    if "Heart_Tissue" in n:
        return "tissue"
    if "Fat" in n:
        return "fat"
    if "Coronary_Arteries" in n:
        return "artery"
    if "Cardiac_Veins" in n:
        return "vein"
    if "Chordae" in n or "Annulus" in n:
        return "chord"
    return "leaflet"


def mat_plain(name, col, rough=0.55, sss=0.0):
    m = bpy.data.materials.new(name); m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = col
    b.inputs["Roughness"].default_value = rough
    if "Subsurface Weight" in b.inputs:
        b.inputs["Subsurface Weight"].default_value = sss
    return m


def mat_section(cutter, img_path, half):
    m = bpy.data.materials.new("AMS_MAT_Section_Myocardium"); m.use_nodes = True
    nt = m.node_tree; b = nt.nodes["Principled BSDF"]
    tc = nt.nodes.new("ShaderNodeTexCoord"); tc.object = cutter
    mp = nt.nodes.new("ShaderNodeMapping")
    s = 1.0 / (2 * half * MM)
    mp.inputs["Scale"].default_value = (s, s, 1)
    mp.inputs["Location"].default_value = (0.5, 0.5, 0)
    im = nt.nodes.new("ShaderNodeTexImage"); im.extension = "EXTEND"; im.interpolation = "Cubic"
    im.image = bpy.data.images.load(img_path, check_existing=True)
    nt.links.new(tc.outputs["Object"], mp.inputs["Vector"]); nt.links.new(mp.outputs["Vector"], im.inputs["Vector"])
    bc = nt.nodes.new("ShaderNodeBrightContrast")
    bc.inputs["Bright"].default_value = -0.02; bc.inputs["Contrast"].default_value = 0.9
    nt.links.new(im.outputs["Color"], bc.inputs["Color"]); nt.links.new(bc.outputs["Color"], b.inputs["Base Color"])
    b.inputs["Roughness"].default_value = 0.42
    if "Coat Weight" in b.inputs:
        b.inputs["Coat Weight"].default_value = 0.25
        b.inputs["Coat Roughness"].default_value = 0.3
    return m, im


def box(name, mat):
    me = bpy.data.meshes.new(name)
    W, D = 0.4, 0.4
    v = [(-W, -W, 0), (W, -W, 0), (W, W, 0), (-W, W, 0), (-W, -W, D), (W, -W, D), (W, W, D), (-W, W, D)]
    f = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    me.from_pydata(v, [], f); me.update()
    ob = bpy.data.objects.new(name, me); C_SEC.objects.link(ob)
    ob.data.materials.append(mat)
    ob.hide_render = True; ob.display_type = "WIRE"
    return ob


CUTMAT = {"fat": mat_plain("AMS_MAT_Section_Fat", (0.80, 0.58, 0.24, 1), 0.5, 0.2),
          "artery": mat_plain("AMS_MAT_Section_Coronary", (0.55, 0.10, 0.08, 1), 0.45),
          "vein": mat_plain("AMS_MAT_Section_Vein", (0.16, 0.06, 0.12, 1), 0.45),
          "leaflet": mat_plain("AMS_MAT_Section_Valve", (0.86, 0.70, 0.52, 1), 0.45, 0.2),
          "chord": mat_plain("AMS_MAT_Section_Chorda", (0.90, 0.80, 0.66, 1), 0.45)}
CUT = {k: box("CUT_" + k, m) for k, m in CUTMAT.items()}
CUT["tissue"] = box("CUT_tissue", CUTMAT["leaflet"])
sec_mat, sec_img = mat_section(CUT["tissue"], os.path.join(tex_dir, "SEC_Four_Chamber.png"), 72)
CUT["tissue"].data.materials[0] = sec_mat

def gn_plane_clip():
    """Chordae are many overlapping tubes (not one clean solid), which makes Boolean solvers throw spikes.
    They are clipped instead by deleting the points on the removed side of the cutter (non-destructive)."""
    ng = bpy.data.node_groups.new("AMS_GN_Section_Clip", "GeometryNodeTree")
    ng.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    ng.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    N = ng.nodes; Lk = ng.links
    gi = N.new("NodeGroupInput"); go = N.new("NodeGroupOutput")
    oi = N.new("GeometryNodeObjectInfo"); oi.transform_space = "ORIGINAL"; oi.inputs["Object"].default_value = CUT["chord"]
    inv = N.new("FunctionNodeInvertMatrix"); tp = N.new("FunctionNodeTransformPoint")
    pos = N.new("GeometryNodeInputPosition"); sep = N.new("ShaderNodeSeparateXYZ")
    cmp = N.new("FunctionNodeCompare"); cmp.data_type = "FLOAT"; cmp.operation = "GREATER_THAN"; cmp.inputs[1].default_value = 0.0
    dl = N.new("GeometryNodeDeleteGeometry"); dl.domain = "POINT"
    Lk.new(oi.outputs["Transform"], inv.inputs[0]); Lk.new(pos.outputs[0], tp.inputs["Vector"]); Lk.new(inv.outputs[0], tp.inputs["Transform"])
    Lk.new(tp.outputs[0], sep.inputs[0]); Lk.new(sep.outputs["Z"], cmp.inputs[0])
    Lk.new(gi.outputs[0], dl.inputs["Geometry"]); Lk.new(cmp.outputs[0], dl.inputs["Selection"]); Lk.new(dl.outputs[0], go.inputs[0])
    return ng


GN_CLIP = gn_plane_clip()
for ob in MESHES:
    k = classify(ob)
    if "Chordae" in ob.name:
        m = ob.modifiers.new("AMS_Section_Clip", "NODES"); m.node_group = GN_CLIP
        continue
    m = ob.modifiers.new("AMS_Section_Cut", "BOOLEAN")
    m.operation = "DIFFERENCE"; m.material_mode = "TRANSFER"; m.object = CUT[k]
    # Manifold solver for every object (Exact with self-intersection needed >7 GB on this 15 GB machine)
    m.solver = "MANIFOLD"

cam_d = bpy.data.cameras.new("CAM_Section"); cam_d.lens = 100; cam_d.clip_start = 0.005
cam = bpy.data.objects.new("CAM_Section", cam_d); C_SEC.objects.link(cam)
scene.camera = cam
lights = [o for o in bpy.data.objects if o.type == "LIGHT"]
E0 = {L.name: L.data.energy for L in lights}


def set_section(name):
    p = PL[name]
    ex, ey, n = (mathutils.Vector(p[k]) for k in ("ex", "ey", "n"))
    c = mathutils.Vector(p["c"]) * MM
    R = mathutils.Matrix((ex, ey, n)).transposed()
    for k, ob in CUT.items():
        ob.matrix_world = mathutils.Matrix.Translation(c) @ R.to_4x4()
    sec_img.image = bpy.data.images.load(os.path.join(tex_dir, f"SEC_{name}.png"), check_existing=True)
    mp = [nd for nd in sec_mat.node_tree.nodes if nd.type == "MAPPING"][0]
    s = 1.0 / (2 * p["half"] * MM)
    mp.inputs["Scale"].default_value = (s, s, 1)
    # camera on the removed side, looking along -n, up = ey
    tgt = mathutils.Vector(p["target"]) * MM
    dist = p["half"] * MM / math.tan(math.atan(18.0 / cam_d.lens))
    cam.location = tgt + n * dist
    cam.rotation_euler = (-n).to_track_quat("-Z", "Y").to_euler()
    q = (-n).to_track_quat("-Z", "Y")
    upv = q @ mathutils.Vector((0, 1, 0))
    ang = upv.angle(ey)
    if upv.cross(ey).dot(-n) < 0:
        ang = -ang
    cam.rotation_euler = (mathutils.Quaternion(-n, ang) @ q).to_euler()
    # lights: key from upper-left of the camera, fill from right, all on the open side
    exw, eyw = ex, ey
    rig = {"Key": (-0.7, 0.8, 1.0, 0.42), "Fill": (0.9, -0.2, 1.0, 0.16), "Rim": (0.2, 1.0, 0.25, 0.25), "Under": (0.0, -1.0, 0.6, 0.1)}
    for L in lights:
        if L.name in rig:
            a, b, cc, e = rig[L.name]
            pos = tgt + (exw * a + eyw * b + n * cc).normalized() * 0.45
            L.location = pos
            L.rotation_euler = (tgt - pos).to_track_quat("-Z", "Y").to_euler()
            L.data.energy = E0[L.name] * e
    scene["ams_active_section"] = name


scene.render.engine = "CYCLES"; scene.cycles.device = "CPU"
scene.cycles.samples = SPP; scene.cycles.use_denoising = True
scene.render.resolution_x = RES; scene.render.resolution_y = RES; scene.render.resolution_percentage = 100
scene.render.image_settings.file_format = "PNG"
scene.world.node_tree.nodes["Background"].inputs[1].default_value = 0.45

txt = bpy.data.texts.new("AMS_switch_section.py")
txt.write("# Run in Blender to switch the active cross-section without applying anything.\n"
          "# Planes are listed in the scene property 'ams_section_planes'.\n"
          "import bpy, mathutils, json\nscene = bpy.context.scene\nPL = json.loads(scene['ams_section_planes'])\n"
          "def set_section(name):\n    p = PL[name]\n    ex, ey, n = (mathutils.Vector(p[k]) for k in ('ex','ey','n'))\n"
          "    R = mathutils.Matrix((ex, ey, n)).transposed().to_4x4()\n    c = mathutils.Vector(p['c']) * 0.001\n"
          "    for ob in bpy.data.collections['Section_Cutters'].objects:\n        if ob.name.startswith('CUT_'):\n"
          "            ob.matrix_world = mathutils.Matrix.Translation(c) @ R\n    scene['ams_active_section'] = name\n"
          "set_section('Four_Chamber')\n")
scene["ams_section_planes"] = json.dumps(PL)

names = [n for n in PL if (ONLY is None or n in ONLY)]
set_section("Four_Chamber")
bpy.ops.wm.save_as_mainfile(filepath=out_blend, compress=True)
print("saved", out_blend, flush=True)
os.makedirs(rdir, exist_ok=True)
import time
for nm in names:
    t = time.time()
    set_section(nm)
    scene.render.filepath = os.path.join(rdir, f"AMS_Heart_Gate2_{nm}.png")
    bpy.ops.render.render(write_still=True)
    print("rendered", nm, round(time.time() - t), "s", flush=True)
