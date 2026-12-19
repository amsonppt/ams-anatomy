"""AMS Heart - Stage 12: render the conduction-system view ("glass heart"), one PNG per frame.

Scene: the approved v007 animated heart (AMS_Heart_Animated_v007.blend, read only; nothing is saved).
At render time only:
  * the cardiac clock is played 3x slower (144 frames per beat at 60 fps), the same clock as the blood-flow view;
  * the heart wall (AMS_HRT_Heart_Tissue_LOD0) keeps its shape keys and beat, but is shaded as clear glass with a
    soft rim, and every other object is hidden;
  * the wall glows where it is being activated: each wall vertex carries its activation time act_ms and its
    repolarisation time rep_ms (from ams_heart_conduction_v008.py); the glow is a front exp(-dt/25 ms) right after
    activation, then a faint tint until repolarisation;
  * the conduction pathways (SA node, internodal pathways, Bachmann bundle, AV node, His bundle, bundle branches,
    Purkinje network) are thin tubes that light up as the impulse passes (front exp(-dt/12 ms)); they move with the
    wall (inverse-distance blend of the nearest wall vertices' motion fields, same clock values as the wall).
This is an illustrative, rule-based activation sequence timed to the synthetic ECG, not an electrophysiology
simulation.

usage: python ams_heart_render_conduction_v008.py <animated.blend> <conduction.npz> <cache.npz> <fields.npz>
                                                  <clock144.json> <out_dir> <res> <spp> <first> <last>
"""
import sys, os, json, time, math
import numpy as np
import bpy, bmesh, mathutils
from scipy.spatial import cKDTree
import bpy_extras.anim_utils as au

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
blend, cond_f, cache_f, fields_f, clock_f, out_dir, res, spp, f0, f1 = argv[:10]
res, spp, f0, f1 = int(res), int(spp), int(f0), int(f1)
STRETCH, MM, T_CYC = 3, 0.001, 800.0
TISSUE = "AMS_HRT_Heart_Tissue_LOD0"
MODES = ("contract", "twist", "atrial", "pulse")
os.makedirs(out_dir, exist_ok=True)

bpy.ops.wm.open_mainfile(filepath=blend)
sc = bpy.context.scene
sc.render.resolution_x = sc.render.resolution_y = res; sc.render.resolution_percentage = 100
sc.cycles.samples = spp; sc.cycles.use_denoising = True; sc.cycles.denoiser = "OPENIMAGEDENOISE"
sc.cycles.transparent_max_bounces = 48; sc.cycles.max_bounces = 48
sc.render.film_transparent = False; sc.render.fps = 60

# ---- slow clock (same stretch as the blood-flow view)
clk = bpy.data.objects["AMS_Cardiac_Clock"]; ad = clk.animation_data
cb = au.action_get_channelbag_for_slot(ad.action, ad.action_slot)
for fc in cb.fcurves:
    for k in fc.keyframe_points:
        for attr in ("co", "handle_left", "handle_right"):
            v = getattr(k, attr); v.x = 1 + (v.x - 1) * STRETCH
    fc.update()
CLK = json.load(open(clock_f))["values"]

# ---- hide everything but the wall
tis = bpy.data.objects[TISSUE]
for o in sc.objects:
    if o.type in ("MESH", "CURVE", "POINTCLOUD", "VOLUME") and o.name != TISSUE:
        o.hide_render = True
for o in sc.objects:
    if o.type == "LIGHT":
        o.hide_render = True
w = sc.world or bpy.data.worlds.new("W"); sc.world = w; w.use_nodes = True
bg = w.node_tree.nodes.get("Background")
bg.inputs["Color"].default_value = (0.006, 0.008, 0.014, 1); bg.inputs["Strength"].default_value = 1.0

# ---- activation attributes on the wall
C = np.load(cond_f, allow_pickle=True)
me = tis.data
nv = len(me.vertices)
assert nv == len(C["act_ms"]), (nv, len(C["act_ms"]))
# vessel walls (great arteries and veins) carry no myocardium in this model: no glow there
_cz = np.load(cache_f)
myo = np.clip(1.0 - np.maximum(_cz["w_artery"], _cz["w_vein"]), 0, 1).astype(np.float32)
assert len(myo) == nv
if "myo" in me.attributes:
    me.attributes.remove(me.attributes["myo"])
me.attributes.new("myo", "FLOAT", "POINT").data.foreach_set("value", myo)
for nm in ("act_ms", "rep_ms"):
    if nm in me.attributes:
        me.attributes.remove(me.attributes[nm])
    a = me.attributes.new(nm, "FLOAT", "POINT"); a.data.foreach_set("value", C[nm].astype(np.float32))

def node(nt, t, **kw):
    n = nt.nodes.new(t)
    for k, v in kw.items():
        setattr(n, k, v)
    return n

def math_(nt, op, a=None, b=None):
    n = nt.nodes.new("ShaderNodeMath"); n.operation = op
    for i, v in enumerate((a, b)):
        if v is None:
            continue
        if isinstance(v, (int, float)):
            n.inputs[i].default_value = v
        else:
            nt.links.new(v, n.inputs[i])
    return n.outputs[0]

def delta_since(nt, tnow, act):
    """floored-mod(t - act, 800): ms since this point was last activated."""
    d = math_(nt, "SUBTRACT", tnow, act)
    return math_(nt, "FLOORED_MODULO", d, T_CYC)

# glass wall material
gm = bpy.data.materials.new("AMS_Glass_Activation"); gm.use_nodes = True
nt = gm.node_tree; nt.nodes.clear()
out = node(nt, "ShaderNodeOutputMaterial")
tnow = node(nt, "ShaderNodeValue", name="T_NOW", label="T_NOW"); tnow.outputs[0].default_value = 0.0
att = node(nt, "ShaderNodeAttribute", attribute_name="act_ms"); rep = node(nt, "ShaderNodeAttribute", attribute_name="rep_ms")
dt = delta_since(nt, tnow.outputs[0], att.outputs["Fac"])
front = math_(nt, "EXPONENT", math_(nt, "MULTIPLY", dt, -1 / 25.0))
dur = math_(nt, "SUBTRACT", rep.outputs["Fac"], att.outputs["Fac"])
plateau = math_(nt, "LESS_THAN", dt, dur)
lw = node(nt, "ShaderNodeLayerWeight"); lw.inputs["Blend"].default_value = 0.35
rim = math_(nt, "POWER", lw.outputs["Facing"], 1.6)
alpha = math_(nt, "ADD", math_(nt, "MULTIPLY", rim, 0.42), 0.035)
transp = node(nt, "ShaderNodeBsdfTransparent")
em_rim = node(nt, "ShaderNodeEmission"); em_rim.inputs["Color"].default_value = (0.95, 0.62, 0.62, 1)
nt.links.new(math_(nt, "MULTIPLY", rim, 0.55), em_rim.inputs["Strength"])
mix = node(nt, "ShaderNodeMixShader"); nt.links.new(alpha, mix.inputs[0])
nt.links.new(transp.outputs[0], mix.inputs[1]); nt.links.new(em_rim.outputs[0], mix.inputs[2])
em_act = node(nt, "ShaderNodeEmission"); em_act.inputs["Color"].default_value = (1.0, 0.62, 0.18, 1)
strength = math_(nt, "ADD", math_(nt, "MULTIPLY", front, 0.22), math_(nt, "MULTIPLY", plateau, 0.02))
myo_at = node(nt, "ShaderNodeAttribute", attribute_name="myo")
nt.links.new(math_(nt, "MULTIPLY", strength, myo_at.outputs["Fac"]), em_act.inputs["Strength"])
add = node(nt, "ShaderNodeAddShader"); nt.links.new(mix.outputs[0], add.inputs[0]); nt.links.new(em_act.outputs[0], add.inputs[1])
nt.links.new(add.outputs[0], out.inputs["Surface"])
for slot in tis.material_slots:
    slot.material = gm
TNOW_WALL = tnow

# ---- conduction tubes
P = np.load(cache_f)["P"].astype(np.float64)
F = np.load(fields_f)
tree = cKDTree(P)
names, parts = list(C["names"]), list(C["parts"])
NSEG = 8
verts, faces, vact, vpart = [], [], [], []
PART_ID = {p: i for i, p in enumerate(sorted(set(parts)))}
for i in range(len(names)):
    pts = C[f"pts_{i}"].astype(np.float64); act = C[f"act_{i}"]; rad = C[f"rad_{i}"]
    if len(pts) < 2:
        continue
    tang = np.gradient(pts, axis=0); tang /= np.linalg.norm(tang, axis=1, keepdims=True) + 1e-9
    up = np.array([0, 0, 1.0]) if abs(tang[0][2]) < 0.9 else np.array([1.0, 0, 0])
    nrm = np.cross(tang[0], up); nrm /= np.linalg.norm(nrm)
    base = len(verts)
    for j in range(len(pts)):
        if j:
            nrm = nrm - (nrm @ tang[j]) * tang[j]; nrm /= np.linalg.norm(nrm) + 1e-12
        bn = np.cross(tang[j], nrm)
        for s in range(NSEG):
            a = 2 * math.pi * s / NSEG
            verts.append(pts[j] + rad[j] * (math.cos(a) * nrm + math.sin(a) * bn))
            vact.append(float(act[j])); vpart.append(PART_ID[parts[i]])
    for j in range(len(pts) - 1):
        for s in range(NSEG):
            a0 = base + j * NSEG + s; a1 = base + j * NSEG + (s + 1) % NSEG
            faces.append((a0, a1, a1 + NSEG, a0 + NSEG))
    # end caps
    faces.append(tuple(base + s for s in range(NSEG))[::-1])
    faces.append(tuple(base + (len(pts) - 1) * NSEG + s for s in range(NSEG)))
V0 = np.array(verts)
tm = bpy.data.meshes.new("AMS_Conduction_System_v008")
tm.from_pydata((V0 * MM).tolist(), [], faces)
for p in tm.polygons:
    p.use_smooth = True
a = tm.attributes.new("act_ms", "FLOAT", "POINT"); a.data.foreach_set("value", np.array(vact, np.float32))
tob = bpy.data.objects.new("AMS_Conduction_System_v008", tm); sc.collection.objects.link(tob)
print("tubes", len(names), "paths", len(V0), "verts", flush=True)

# motion of the tubes: inverse-distance blend of the 8 nearest wall vertices
dd, ii = tree.query(V0, k=8)
wgt = 1.0 / (dd + 0.5) ** 2; wgt /= wgt.sum(1, keepdims=True)
DT = {m: (F[m][ii] * wgt[..., None]).sum(1) for m in MODES}

cm = bpy.data.materials.new("AMS_Conduction_Glow"); cm.use_nodes = True
nt = cm.node_tree; nt.nodes.clear()
out = node(nt, "ShaderNodeOutputMaterial")
tn2 = node(nt, "ShaderNodeValue", name="T_NOW", label="T_NOW")
at2 = node(nt, "ShaderNodeAttribute", attribute_name="act_ms")
dt2 = delta_since(nt, tn2.outputs[0], at2.outputs["Fac"])
fr2 = math_(nt, "EXPONENT", math_(nt, "MULTIPLY", dt2, -1 / 12.0))
tail = math_(nt, "EXPONENT", math_(nt, "MULTIPLY", dt2, -1 / 90.0))
em_b = node(nt, "ShaderNodeEmission"); em_b.inputs["Color"].default_value = (0.95, 0.72, 0.28, 1)
nt.links.new(math_(nt, "ADD", math_(nt, "ADD", math_(nt, "MULTIPLY", tail, 1.2), 0.45),
                   math_(nt, "MULTIPLY", fr2, 0.0)), em_b.inputs["Strength"])
em_f = node(nt, "ShaderNodeEmission"); em_f.inputs["Color"].default_value = (1.0, 0.97, 0.85, 1)
nt.links.new(math_(nt, "MULTIPLY", fr2, 14.0), em_f.inputs["Strength"])
add2 = node(nt, "ShaderNodeAddShader"); nt.links.new(em_b.outputs[0], add2.inputs[0]); nt.links.new(em_f.outputs[0], add2.inputs[1])
nt.links.new(add2.outputs[0], out.inputs["Surface"])
tob.data.materials.append(cm)
TNOW_TUBE = tn2

# ---- camera
cam = bpy.data.objects["CAM_Anterior"]
cam.data.lens = 1.95 * float(cam.get("ams_lens") or 105.0)   # the heart fills the square frame
cam.data.sensor_fit = "AUTO"
sc.camera = cam

for f in range(f0, f1 + 1):
    fp = os.path.join(out_dir, f"condB_{f:04d}.png")
    if os.path.exists(fp):
        continue
    t0 = time.time()
    sc.frame_set(f)
    k = f - 1
    tms = float(CLK["phase_ms"][k])
    TNOW_WALL.outputs[0].default_value = tms; TNOW_TUBE.outputs[0].default_value = tms
    X = V0 + sum(float(CLK[m][k]) * DT[m] for m in MODES)
    tm.vertices.foreach_set("co", (X * MM).ravel().astype(np.float32)); tm.update()
    sc.render.filepath = fp
    bpy.ops.render.render(write_still=True)
    print(f"RENDERED conduction frame {f} t {tms:.0f} ms in {time.time() - t0:.0f}s", flush=True)
