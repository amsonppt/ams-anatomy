"""AMS Heart - Stage 12: render the beating four-chamber section with the illustrative blood flow, one PNG per frame.

Scene: the approved v007 section scene (AMS_Heart_Animated_v007_Section_b.blend: non-destructive Boolean cut,
moving cut-surface texture). Added at render time only, nothing is saved into the approved files:
  * the clock is played 3x slower (144 frames per beat at 60 fps), and the cut texture uses the 144-frame
    sequence made by ams_heart_section_warp_v008.py from the same clock;
  * two point clouds (oxygen-rich = left heart, red; oxygen-poor = right heart, blue-violet) from
    bloodflow_particles_v008.npz, drawn as small drops stretched along their direction of travel. Only drops in a
    14 mm slab just behind the cut plane are shown, so they are seen inside the opened chambers.
Writes flowA_0001.png ... and flowA_labels.json (screen positions of the chamber labels).

  * drops are also hidden outside the cut outline of the heart (largest piece of the rest cut mask, holes filled,
    grown by 3 mm), so a
    vessel lumen that runs past the edge of the cut texture cannot show drops with no wall around them.
usage: python ams_heart_render_flow_v008.py <section.blend> <particles.npz> <seq144_first.png> <out_dir> <res> <spp>
                                            <first> <last> <rest_mask.npz>
"""
import sys, os, json, time, math
import numpy as np
import bpy, mathutils
from bpy_extras.object_utils import world_to_camera_view
import bpy_extras.anim_utils as au

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
blend, parts_f, seq_first, out_dir, res, spp, f0, f1, mask_f = argv[:9]
res, spp, f0, f1 = int(res), int(spp), int(f0), int(f1)
STRETCH = 3
MM = 0.001
os.makedirs(out_dir, exist_ok=True)

bpy.ops.wm.open_mainfile(filepath=blend)
sc = bpy.context.scene
sc.render.resolution_x = sc.render.resolution_y = res; sc.render.resolution_percentage = 100
sc.cycles.samples = spp; sc.cycles.use_denoising = True; sc.cycles.denoiser = "OPENIMAGEDENOISE"
sc.render.fps = 60

# ---- slow clock
clk = bpy.data.objects["AMS_Cardiac_Clock"]; ad = clk.animation_data
cb = au.action_get_channelbag_for_slot(ad.action, ad.action_slot)
for fc in cb.fcurves:
    for k in fc.keyframe_points:
        for attr in ("co", "handle_left", "handle_right"):
            v = getattr(k, attr); v.x = 1 + (v.x - 1) * STRETCH
    fc.update()

# ---- 144-frame cut texture
n_seq = 0
for im in bpy.data.images:
    if im.name == "SEC_Four_Chamber_v007_Beat":
        im.filepath = seq_first; im.reload()
for m in bpy.data.materials:
    if m.node_tree is None:
        continue
    for n in m.node_tree.nodes:
        if n.type == "TEX_IMAGE" and n.image is not None and n.image.name == "SEC_Four_Chamber_v007_Beat":
            n.image_user.frame_duration = 144; n.image_user.frame_start = 1; n.image_user.use_cyclic = True
            n_seq += 1
print("cut texture sequence nodes:", n_seq, flush=True)

# ---- plane and camera
planes = json.load(open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "06_Textures",
                                     "Section_Cut_Surfaces", "section_planes.json")))["planes"]["Four_Chamber"]
pc, pn = np.array(planes["c"], float), np.array(planes["n"], float)
pex, pey, phalf = np.array(planes["ex"], float), np.array(planes["ey"], float), float(planes["half"])
from scipy import ndimage as _nd
_tm = np.load(mask_f)["tissue"]; NPX = _tm.shape[0]; PX = 2 * phalf / NPX
_lab, _n = _nd.label(_tm)
_main = _lab == (1 + int(np.argmax(_nd.sum(_tm, _lab, range(1, _n + 1)))))   # the heart itself; drops a detached vessel
# ring (the descending aorta piece removed from the section view in v007) so no drops float outside the visible cut
OUTLINE = _nd.binary_dilation(_nd.binary_fill_holes(_main), iterations=int(round(3.0 / PX)))
print("outline mask", NPX, "px", round(float(OUTLINE.mean()), 3), flush=True)
cam = sc.camera
cam_side = np.sign((np.array(cam.location) / MM - pc) @ pn)
print("camera on side", cam_side, "of the plane", flush=True)

# ---- particles
D = np.load(parts_f)
X, VEL, VIS, SIDE = D["X"], D["vel"].astype(np.float32), D["vis"].astype(np.float32), D["side"]
R = float(D["radius_mm"])
NF = X.shape[0]

def drop_mesh(name):
    bm_me = bpy.data.meshes.new(name + "_shape")
    import bmesh
    bm = bmesh.new(); bmesh.ops.create_uvsphere(bm, u_segments=10, v_segments=6, radius=1.0)
    bm.to_mesh(bm_me); bm.free()
    for p in bm_me.polygons:
        p.use_smooth = True
    return bm_me

def blood_material(name, col, emit):
    m = bpy.data.materials.new(name); m.use_nodes = True
    nt = m.node_tree; b = nt.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = (*col, 1)
    b.inputs["Roughness"].default_value = 0.28
    b.inputs["Specular IOR Level"].default_value = 0.6
    b.inputs["Emission Color"].default_value = (*col, 1)
    b.inputs["Emission Strength"].default_value = emit
    return m

shape = drop_mesh("AMS_Blood_Drop")
CLOUDS = {}
for sd, nm, col, em in ((2, "AMS_Blood_OxygenRich_Left", (0.62, 0.015, 0.02), 0.35),
                        (1, "AMS_Blood_OxygenPoor_Right", (0.04, 0.12, 0.62), 0.35)):
    idx = np.flatnonzero(SIDE == sd)
    me = bpy.data.meshes.new(nm + "_pts"); me.vertices.add(len(idx))
    me.attributes.new("drop_scale", "FLOAT", "POINT"); me.attributes.new("drop_dir", "FLOAT_VECTOR", "POINT")
    ob = bpy.data.objects.new(nm, me); sc.collection.objects.link(ob)
    mat = blood_material(nm + "_Mat", col, em)
    # geometry nodes: a stretched drop on every point
    ng = bpy.data.node_groups.new(nm + "_GN", "GeometryNodeTree")
    ng.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    ng.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    N_ = ng.nodes; L_ = ng.links
    gi = N_.new("NodeGroupInput"); go = N_.new("NodeGroupOutput")
    inst = N_.new("GeometryNodeInstanceOnPoints")
    obj = N_.new("GeometryNodeObjectInfo")
    shape_ob = bpy.data.objects.new(nm + "_DropShape", shape); shape_ob.hide_render = True; shape_ob.hide_viewport = True
    sc.collection.objects.link(shape_ob)
    obj.inputs["Object"].default_value = shape_ob
    sca = N_.new("GeometryNodeInputNamedAttribute"); sca.data_type = "FLOAT"; sca.inputs["Name"].default_value = "drop_scale"
    dirn = N_.new("GeometryNodeInputNamedAttribute"); dirn.data_type = "FLOAT_VECTOR"; dirn.inputs["Name"].default_value = "drop_dir"
    align = N_.new("FunctionNodeAlignRotationToVector"); align.axis = "X"
    vlen = N_.new("ShaderNodeVectorMath"); vlen.operation = "LENGTH"
    st = N_.new("ShaderNodeMapRange"); st.inputs["From Min"].default_value = 0.0; st.inputs["From Max"].default_value = 1.6
    st.inputs["To Min"].default_value = 1.0; st.inputs["To Max"].default_value = 2.6; st.clamp = True
    comb = N_.new("ShaderNodeCombineXYZ")
    mulx = N_.new("ShaderNodeMath"); mulx.operation = "MULTIPLY"
    sv = N_.new("ShaderNodeVectorMath"); sv.operation = "SCALE"
    rad = R * MM
    rr = N_.new("ShaderNodeValue"); rr.outputs[0].default_value = rad
    rmul = N_.new("ShaderNodeMath"); rmul.operation = "MULTIPLY"
    setm = N_.new("GeometryNodeSetMaterial"); setm.inputs["Material"].default_value = mat
    L_.new(gi.outputs[0], inst.inputs["Points"])
    L_.new(obj.outputs["Geometry"], inst.inputs["Instance"])
    L_.new(dirn.outputs["Attribute"], align.inputs["Vector"])
    L_.new(align.outputs["Rotation"], inst.inputs["Rotation"])
    L_.new(dirn.outputs["Attribute"], vlen.inputs[0])
    L_.new(vlen.outputs["Value"], st.inputs["Value"])
    L_.new(sca.outputs["Attribute"], rmul.inputs[0]); L_.new(rr.outputs[0], rmul.inputs[1])
    L_.new(st.outputs["Result"], mulx.inputs[0]); L_.new(rmul.outputs[0], mulx.inputs[1])
    L_.new(mulx.outputs[0], comb.inputs["X"]); L_.new(rmul.outputs[0], comb.inputs["Y"]); L_.new(rmul.outputs[0], comb.inputs["Z"])
    L_.new(comb.outputs["Vector"], inst.inputs["Scale"])
    L_.new(inst.outputs["Instances"], setm.inputs["Geometry"])
    L_.new(setm.outputs["Geometry"], go.inputs[0])
    mod = ob.modifiers.new("Drops", "NODES"); mod.node_group = ng
    CLOUDS[sd] = (ob, me, idx)

def set_frame_particles(fi):
    x = X[fi]
    depth = (x - pc) @ pn * (-cam_side)            # > 0: behind the cut plane (inside the kept half)
    slab = np.clip(np.minimum(depth - 0.4, 14.0 - depth) / 1.5, 0, 1)
    a = (x - pc) @ pex; b = (x - pc) @ pey
    col = ((a + phalf) / PX - 0.5).astype(int); row = ((phalf - b) / PX - 0.5).astype(int)
    ok = (col >= 0) & (col < NPX) & (row >= 0) & (row < NPX)
    inside = np.zeros(len(x), bool); inside[ok] = OUTLINE[row[ok], col[ok]]
    vis = VIS[fi] * slab * inside
    for sd, (ob, me, idx) in CLOUDS.items():
        me.vertices.foreach_set("co", (x[idx] * MM).ravel().astype(np.float32))
        me.attributes["drop_scale"].data.foreach_set("value", vis[idx].astype(np.float32))
        me.attributes["drop_dir"].data.foreach_set("vector", VEL[fi][idx].ravel().astype(np.float32))
        me.update()
    return int((vis > 0.05).sum())

# ---- chamber label positions on screen (rest pose)
# most interior blood point of each chamber on the cut plane (from blood_domain.npz)
LAB = {"RA": [-36.03, 11.45, 22.73], "RV": [-29.34, -6.78, -3.15], "LA": [-0.03, 10.71, 15.97], "LV": [8.07, 3.78, 5.25]}
lab_xy = {}
for k, p in LAB.items():
    p = np.array(p); p = p - ((p - pc) @ pn) * pn
    co = world_to_camera_view(sc, cam, mathutils.Vector(p * MM))
    lab_xy[k] = [round(co.x, 4), round(1 - co.y, 4)]
json.dump(lab_xy, open(os.path.join(out_dir, "flowA_labels.json"), "w"))
print("labels", lab_xy, flush=True)

for f in range(f0, f1 + 1):
    fp = os.path.join(out_dir, f"flowA_{f:04d}.png")
    if os.path.exists(fp):
        continue
    t = time.time()
    sc.frame_set(f)
    nv = set_frame_particles(f - 1)
    sc.render.filepath = fp
    bpy.ops.render.render(write_still=True)
    print(f"RENDERED flow frame {f} drops {nv} in {time.time() - t:.0f}s", flush=True)
