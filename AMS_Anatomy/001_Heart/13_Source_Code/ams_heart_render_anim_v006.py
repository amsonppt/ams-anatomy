"""Stage 11: render the animated heart v006 (Cycles CPU + OpenImageDenoise), one PNG per frame.

Usage: python ams_heart_render_anim_v006.py <v006.blend> <out_dir> <W> <H> <spp> <mode> <bg> <view> <first> <last>
                                            [--stretch S] [--section NAME] [--lens L] [--prefix P]
  view       camera name without CAM_ (Anterior, Anterior_Left_ThreeQuarter, ...) or 'Section' with --section
  --stretch  slow motion: the cardiac clock is played S times slower (S = 4 -> one beat over 192 frames at 60 fps)
  --section  fixed cutting plane (as an echocardiography plane: the heart moves through it). The removed half is
             made transparent in the shaders and the inside of the cut walls is drawn in a flat section colour.
             This is a render-time cut: no cap mesh is created and the master geometry is not changed.
"""
import sys, os, math, time, json
import bpy, mathutils

a = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
opts = {}
pos = []
i = 0
while i < len(a):
    if a[i].startswith('--'):
        opts[a[i][2:]] = a[i + 1]; i += 2
    else:
        pos.append(a[i]); i += 1
blend, out_dir, W, Hh, S, mode, bg, view, f0, f1 = pos[:10]
W, Hh, S, mode, f0, f1 = int(W), int(Hh), int(S), int(mode), int(f0), int(f1)
stretch = float(opts.get('stretch', 1))
prefix = opts.get('prefix', 'frame')
bpy.ops.wm.open_mainfile(filepath=blend)
sc = bpy.context.scene
sc["ams_material_mode"] = mode
sc.view_layers[0]["ams_material_mode"] = mode
sc.render.engine = "CYCLES"
sc.cycles.device = "CPU"
sc.render.resolution_x, sc.render.resolution_y, sc.render.resolution_percentage = W, Hh, 100
sc.cycles.samples = S
sc.cycles.use_adaptive_sampling = True
sc.cycles.adaptive_threshold = 0.02
sc.cycles.use_denoising = True
sc.cycles.denoiser = "OPENIMAGEDENOISE"
sc.cycles.max_bounces = 6
sc.cycles.transparent_max_bounces = 64
sc.render.use_persistent_data = False
sc.render.image_settings.file_format = "PNG"
sc.render.image_settings.color_depth = "8"
sc.render.film_transparent = (bg == "transparent")
sc.render.image_settings.color_mode = "RGBA" if bg == "transparent" else "RGB"
if bg == "dark":
    bgn = sc.world.node_tree.nodes["Background"]
    c = bgn.inputs["Color"].default_value
    bgn.inputs["Color"].default_value = (c[0] * 0.12, c[1] * 0.12, c[2] * 0.12, 1)

# ---------------------------------------------------------------- slow motion: stretch the clock in time
clock = bpy.data.objects["AMS_Cardiac_Clock"]
if stretch != 1:
    act = clock.animation_data.action
    try:
        fcs = act.fcurves
    except AttributeError:
        from bpy_extras import anim_utils
        fcs = anim_utils.action_get_channelbag_for_slot(act, clock.animation_data.action_slot).fcurves
    for fc in fcs:
        for kp in fc.keyframe_points:
            for p in (kp.co, kp.handle_left, kp.handle_right):
                p.x = 1 + (p.x - 1) * stretch
        fc.update()

CTR = mathutils.Vector((0.0, 0.010, 0.040))
lights = [o for o in sc.objects if o.type == "LIGHT"]
MM = 0.001

if view == 'Section':
    tex = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), '06_Textures', 'Section_Cut_Surfaces',
                       'section_planes.json')
    p = json.load(open(tex))['planes'][opts['section']]
    ex, ey, n = (mathutils.Vector(p[k]) for k in ('ex', 'ey', 'n'))
    c = mathutils.Vector(p['c']) * MM
    CAP = {'Tissue': (0.36, 0.045, 0.05), 'Fat': (0.80, 0.62, 0.28), 'Coronary': (0.50, 0.04, 0.05),
           'Veins': (0.22, 0.07, 0.16)}
    done = set()
    for ob in sc.objects:
        if ob.type != 'MESH':
            continue
        cap = next((v for k, v in CAP.items() if k in ob.name), (0.88, 0.80, 0.70))
        for slot in ob.material_slots:
            m = slot.material
            if m is None or m.name in done:
                continue
            done.add(m.name)
            nt = m.node_tree
            outn = next(nd for nd in nt.nodes if nd.type == 'OUTPUT_MATERIAL' and nd.is_active_output)
            if not outn.inputs['Surface'].links:
                continue
            src = outn.inputs['Surface'].links[0].from_socket
            geo = nt.nodes.new('ShaderNodeNewGeometry')
            sub = nt.nodes.new('ShaderNodeVectorMath'); sub.operation = 'SUBTRACT'
            sub.inputs[1].default_value = c
            dot = nt.nodes.new('ShaderNodeVectorMath'); dot.operation = 'DOT_PRODUCT'
            dot.inputs[1].default_value = n
            gt = nt.nodes.new('ShaderNodeMath'); gt.operation = 'GREATER_THAN'; gt.inputs[1].default_value = 0.0
            capb = nt.nodes.new('ShaderNodeBsdfPrincipled')
            capb.inputs['Base Color'].default_value = (*cap, 1)
            capb.inputs['Roughness'].default_value = 0.55
            mix1 = nt.nodes.new('ShaderNodeMixShader')
            tr = nt.nodes.new('ShaderNodeBsdfTransparent')
            mix2 = nt.nodes.new('ShaderNodeMixShader')
            L = nt.links
            L.new(geo.outputs['Position'], sub.inputs[0])
            L.new(sub.outputs['Vector'], dot.inputs[0])
            L.new(dot.outputs['Value'], gt.inputs[0])
            L.new(geo.outputs['Backfacing'], mix1.inputs['Fac'])
            L.new(src, mix1.inputs[1])
            L.new(capb.outputs['BSDF'], mix1.inputs[2])
            L.new(gt.outputs['Value'], mix2.inputs['Fac'])
            L.new(mix1.outputs['Shader'], mix2.inputs[1])
            L.new(tr.outputs['BSDF'], mix2.inputs[2])
            L.new(mix2.outputs['Shader'], outn.inputs['Surface'])
            # displacement would push the cut edge around: keep the bump only
            m.displacement_method = 'BUMP'
    cd = bpy.data.cameras.new('CAM_Section')
    cd.lens = float(opts.get('lens', 100)); cd.clip_start = 0.005
    cam = bpy.data.objects.new('CAM_Section', cd)
    sc.collection.objects.link(cam)
    tgt = mathutils.Vector(p['target']) * MM
    dist = p['half'] * MM / math.tan(math.atan(18.0 / cd.lens)) * (W / Hh if W > Hh else 1) ** 0
    cam.location = tgt + n * dist
    q = (-n).to_track_quat("-Z", "Y")
    upv = q @ mathutils.Vector((0, 1, 0))
    ang = upv.angle(ey)
    if upv.cross(ey).dot(-n) < 0:
        ang = -ang
    cam.rotation_euler = (mathutils.Quaternion(-n, ang) @ q).to_euler()
    sc.camera = cam
    E0 = {L_.name: L_.data.energy for L_ in lights}
    rig = {"Key": (-0.7, 0.8, 1.0, 0.42), "Fill": (0.9, -0.2, 1.0, 0.16), "Rim": (0.2, 1.0, 0.25, 0.25),
           "Under": (0.0, -1.0, 0.6, 0.1)}
    for L_ in lights:
        if L_.name in rig:
            aa, bb, cc, e = rig[L_.name]
            ps = tgt + (ex * aa + ey * bb + n * cc).normalized() * 0.45
            L_.location = ps
            L_.rotation_euler = (tgt - ps).to_track_quat("-Z", "Y").to_euler()
            L_.data.energy = E0[L_.name] * e
    tag = 'Section_' + opts['section']
else:
    cam = bpy.data.objects["CAM_" + view]
    cam.data.lens = float(opts.get('lens', cam.get("ams_lens") or 105.0))
    sc.camera = cam
    base = {o.name: o.location.copy() for o in lights}
    dv = cam.location - CTR
    yaw = math.atan2(dv.x, -dv.y) if abs(dv.z) < 0.8 * dv.length else 0.0
    R = mathutils.Matrix.Rotation(yaw, 3, "Z")
    for o in lights:
        o.location = CTR + R @ (base[o.name] - CTR)
        o.rotation_euler = (CTR - o.location).to_track_quat("-Z", "Y").to_euler()
    tag = view

os.makedirs(out_dir, exist_ok=True)
for f in range(f0, f1 + 1):
    out = os.path.join(out_dir, f"{prefix}_{f:04d}.png")
    if os.path.exists(out):
        continue
    sc.frame_set(f)
    sc.render.filepath = out
    t = time.time()
    bpy.ops.render.render(write_still=True)
    print(f"RENDERED {tag} frame {f} phase {clock['phase_ms']:.0f} ms in {time.time() - t:.0f}s", flush=True)
