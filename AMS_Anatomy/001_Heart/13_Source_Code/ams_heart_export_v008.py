"""AMS Heart - Stage 13: final .blend deliverables, LOD1 / LOD2 and the three GLB files.

The approved files are only read. Every output is a new file.
Steps (run one per process, they are memory heavy; 15 GB machine):
  lod0      <animated_v007.blend> <out_dir>
            -> AMS_Heart_Animated.blend  (the approved v007 beating heart, compressed copy)
            -> AMS_Heart_LOD0_Master.blend (same geometry with the shape keys and the clock removed: static, end diastole)
            -> work/lod0_keys.npz (shape-key offsets of every object, for the morph targets of the animated GLB)
  lods      <out_dir>/AMS_Heart_LOD0_Master.blend <out_dir>
            -> AMS_Heart_LOD1_Interactive.blend (~10 % of the triangles), AMS_Heart_LOD2_Optimized.blend (~2 %)
            (Decimate, collapse; small parts keep a floor of triangles; UVs kept; LOD0 never touched)
  glb_hi    <LOD0.blend> <baked_dir> <out.glb>   high resolution, baked 4K textures (JPEG), Draco geometry
  glb_opt   <LOD2.blend> <baked_dir> <out.glb>   web/mobile, 2K textures, no Draco
  glb_anim  <LOD2.blend> <baked_dir> <lod0_keys.npz> <clock_frames.json> <out.glb>
            LOD2 geometry with one morph target per motion mode, transferred from LOD0 by nearest vertex, and one
            48-frame (0.8 s, 75 BPM) looping animation of the morph weights sampled from the approved clock
  section   <section.blend> <out_dir>   -> AMS_Heart_CrossSections.blend (compressed copy of the approved section scene)
  verify    <file> ...                  re-open each .blend / import each .glb in a clean session and report
"""
import sys, os, json, time, resource
import numpy as np
import bpy

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
step, args = argv[0], argv[1:]
WORK = "/home/user/work/v008/exp"
BAKED = ("AMS_HRT_Heart_Tissue_LOD0", "AMS_HRT_Epicardial_Fat_LOD0", "AMS_HRT_Coronary_Arteries_LOD0",
         "AMS_HRT_Cardiac_Veins_LOD0")
FLAT = {"Valve_Leaflet": ((0.93, 0.87, 0.76), 0.45), "Fibrous_Annulus": ((0.92, 0.89, 0.80), 0.5),
        "Chordae_Tendineae": ((0.95, 0.93, 0.86), 0.4)}

def rss():
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2)

def log(*a):
    print(f"[{time.strftime('%H:%M:%S')} rss {rss()} GB]", *a, flush=True)

def meshes():
    return [o for o in bpy.data.objects if o.type == "MESH"]

def tris(o):
    return sum(len(p.vertices) - 2 for p in o.data.polygons)

def save(path):
    bpy.ops.wm.save_as_mainfile(filepath=path, compress=True, copy=True)
    log("saved", os.path.basename(path), round(os.path.getsize(path) / 2 ** 20), "MiB")


if step == "lod0":
    src, out = args
    os.makedirs(out, exist_ok=True)
    bpy.ops.wm.open_mainfile(filepath=src)
    save(os.path.join(out, "AMS_Heart_Animated.blend"))
    keys = {}
    for o in meshes():
        sk = o.data.shape_keys
        if not sk:
            continue
        n = len(o.data.vertices)
        b = np.empty(n * 3, np.float32); sk.key_blocks[0].data.foreach_get("co", b)
        keys[o.name + "|BASIS"] = b.reshape(-1, 3)
        for kb in sk.key_blocks[1:]:
            a = np.empty(n * 3, np.float32); kb.data.foreach_get("co", a)
            keys[o.name + "|" + kb.name] = (a.reshape(-1, 3) - keys[o.name + "|BASIS"]).astype(np.float32)
        # static master: drop drivers and shape keys, keep the end-diastolic basis
        if sk.animation_data:
            sk.animation_data_clear()
        o.shape_key_clear()
    np.savez(os.path.join(WORK, "lod0_keys.npz"), **keys)
    clk = bpy.data.objects.get("AMS_Cardiac_Clock")
    if clk:
        bpy.data.objects.remove(clk)
    bpy.context.scene.frame_start, bpy.context.scene.frame_end = 1, 1
    save(os.path.join(out, "AMS_Heart_LOD0_Master.blend"))
    log("LOD0 triangles", sum(tris(o) for o in meshes()))

elif step == "lods":
    src, out = args
    rep = {}
    for tag, ratio, floor in (("LOD1_Interactive", 0.10, 2000), ("LOD2_Optimized", 0.02, 400)):
        bpy.ops.wm.open_mainfile(filepath=src)
        tot0 = tot1 = 0
        for o in meshes():
            t0 = tris(o)
            r = min(1.0, max(ratio, floor / max(t0, 1)))
            if r < 0.999:
                m = o.modifiers.new("AMS_Decimate", "DECIMATE"); m.decimate_type = "COLLAPSE"; m.ratio = r
                m.use_collapse_triangulate = True
                with bpy.context.temp_override(object=o, active_object=o, selected_objects=[o]):
                    bpy.ops.object.modifier_apply(modifier=m.name)
            t1 = tris(o); tot0 += t0; tot1 += t1
            o.name = o.name.replace("_LOD0", "_" + tag.split("_")[0])
            o.data.name = o.name
        save(os.path.join(out, f"AMS_Heart_{tag}.blend"))
        rep[tag] = dict(tris_before=tot0, tris_after=tot1)
        log(tag, tot0, "->", tot1)
    json.dump(rep, open(os.path.join(WORK, "lods_report.json"), "w"), indent=1)

elif step in ("glb_hi", "glb_opt", "glb_anim"):
    src, baked = args[0], args[1]
    out_glb = args[-1]
    bpy.ops.wm.open_mainfile(filepath=src)
    sc = bpy.context.scene
    tex_px = 4096 if step == "glb_hi" else 2048
    # export-friendly materials: Principled + baked image textures (the procedural .blend materials do not carry
    # into glTF); small parts get flat colours
    imgs = {}
    def img(name, colour):
        fp = os.path.join(baked, name)
        im = bpy.data.images.load(fp, check_existing=True)
        im.colorspace_settings.name = "sRGB" if colour else "Non-Color"
        if im.size[0] > tex_px:
            im.scale(tex_px, tex_px)
        return im
    for o in meshes():
        base = None
        for b in BAKED:
            if o.name.startswith(b.replace("_LOD0", "")):
                base = b
        nm = o.name
        if base:
            m = bpy.data.materials.new("GLB_" + base.replace("AMS_HRT_", "").replace("_LOD0", "")); m.use_nodes = True
            nt = m.node_tree; P = nt.nodes["Principled BSDF"]
            uv = nt.nodes.new("ShaderNodeUVMap"); uv.uv_map = o.data.uv_layers[0].name if o.data.uv_layers else "AMS_UV"
            tb = nt.nodes.new("ShaderNodeTexImage"); tb.image = img(f"{base}_BaseColor_4096.png", True)
            tr = nt.nodes.new("ShaderNodeTexImage"); tr.image = img(f"{base}_Roughness_4096.png", False)
            tn = nt.nodes.new("ShaderNodeTexImage"); tn.image = img(f"{base}_Normal_4096.png", False)
            nm_ = nt.nodes.new("ShaderNodeNormalMap"); nm_.uv_map = uv.uv_map
            for t_ in (tb, tr, tn):
                nt.links.new(uv.outputs["UV"], t_.inputs["Vector"])
            nt.links.new(tb.outputs["Color"], P.inputs["Base Color"])
            nt.links.new(tr.outputs["Color"], P.inputs["Roughness"])
            nt.links.new(tn.outputs["Color"], nm_.inputs["Color"]); nt.links.new(nm_.outputs["Normal"], P.inputs["Normal"])
            o.data.materials.clear(); o.data.materials.append(m)
            o.data.polygons.foreach_set("material_index", np.zeros(len(o.data.polygons), np.int32))
        else:
            key = next((k for k in FLAT if k in (o.data.materials[0].name if o.data.materials and o.data.materials[0] else "")), "Valve_Leaflet")
            col, rough = FLAT[key]
            m = bpy.data.materials.get("GLB_" + key) or bpy.data.materials.new("GLB_" + key); m.use_nodes = True
            P = m.node_tree.nodes["Principled BSDF"]
            P.inputs["Base Color"].default_value = (*col, 1); P.inputs["Roughness"].default_value = rough
            o.data.materials.clear(); o.data.materials.append(m)
        o.data.polygons.foreach_set("use_smooth", np.ones(len(o.data.polygons), bool))
    for o in list(bpy.data.objects):
        if o.type in ("CAMERA", "LIGHT", "EMPTY"):
            bpy.data.objects.remove(o)
    anim = step == "glb_anim"
    if anim:
        from scipy.spatial import cKDTree
        K = np.load(args[2]); clk = json.load(open(args[3]))
        frames = clk["frames"] if isinstance(clk, dict) else clk
        frames = frames[:48]
        names0 = sorted({k.split("|")[0] for k in K.files})
        for o in meshes():
            src0 = next((n for n in names0 if n.replace("_LOD0", "") == o.name.replace("_LOD2", "").replace("_LOD1", "")), None)
            if src0 is None:
                log("no keys for", o.name); continue
            B0 = K[src0 + "|BASIS"]
            n = len(o.data.vertices); co = np.empty(n * 3, np.float32); o.data.vertices.foreach_get("co", co); co = co.reshape(-1, 3)
            _, nn = cKDTree(B0).query(co)
            o.shape_key_add(name="Basis", from_mix=False)
            for kname in [k.split("|")[1] for k in K.files if k.startswith(src0 + "|") and not k.endswith("|BASIS")]:
                kb = o.shape_key_add(name=kname.replace("K_", ""), from_mix=False)
                kb.slider_min, kb.slider_max = -1.0, 1.0
                kb.data.foreach_set("co", (co + K[src0 + "|" + kname][nn]).ravel())
            sk = o.data.shape_keys
            for fi, fr in enumerate(frames):
                for kb in sk.key_blocks[1:]:
                    if kb.name in fr:
                        kb.value = float(fr[kb.name]); kb.keyframe_insert("value", frame=fi + 1)
        sc.frame_start, sc.frame_end = 1, 48
        sc.render.fps = 60
        log("morph targets added")
    kw = dict(filepath=out_glb, export_format="GLB", use_selection=False, export_apply=False,
              export_image_format="JPEG", export_image_quality=90, export_yup=True,
              export_texcoords=True, export_normals=True, export_materials="EXPORT",
              export_animations=anim, export_morph=anim, export_morph_normal=False,
              export_draco_mesh_compression_enable=(step == "glb_hi"),
              export_draco_mesh_compression_level=6, export_draco_position_quantization=14,
              export_draco_normal_quantization=10, export_draco_texcoord_quantization=12)
    if anim:
        kw.update(export_animation_mode="SCENE", export_force_sampling=True, export_frame_range=True,
                  export_anim_single_armature=True)
    try:
        bpy.ops.export_scene.gltf(**kw)
    except TypeError as e:
        log("option not accepted:", e); raise
    log("wrote", os.path.basename(out_glb), round(os.path.getsize(out_glb) / 2 ** 20, 1), "MiB")

elif step == "section":
    src, out = args
    bpy.ops.wm.open_mainfile(filepath=src)
    save(os.path.join(out, "AMS_Heart_CrossSections.blend"))

elif step == "verify":
    rep = {}
    for fp in args:
        bpy.ops.wm.read_factory_settings(use_empty=True)
        t0 = time.time()
        if fp.endswith(".glb"):
            bpy.ops.import_scene.gltf(filepath=fp)
        else:
            bpy.ops.wm.open_mainfile(filepath=fp)
        ms = meshes()
        r = dict(size_MiB=round(os.path.getsize(fp) / 2 ** 20, 1), objects=len(ms),
                 triangles=int(sum(tris(o) for o in ms)),
                 shape_key_objects=sum(1 for o in ms if o.data.shape_keys),
                 materials=len({m.name for o in ms for m in o.data.materials if m}),
                 images=len([i for i in bpy.data.images if i.size[0] > 0]),
                 actions=len(bpy.data.actions), open_s=round(time.time() - t0, 1))
        rep[os.path.basename(fp)] = r
        log("OPENED", os.path.basename(fp), r)
    jf = os.path.join(WORK, "verify_report.json")
    old = json.load(open(jf)) if os.path.exists(jf) else {}
    old.update(rep); json.dump(old, open(jf, "w"), indent=1)
