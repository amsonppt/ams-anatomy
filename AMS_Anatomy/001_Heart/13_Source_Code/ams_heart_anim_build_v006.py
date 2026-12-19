"""Stage 11, step 3: build the animated heart v006 from the approved Gate 3 master (never modified).
Run:  python ams_heart_anim_build_v006.py <master_v005.blend> <fields_dir> <out_v006.blend>

* every moving mesh gets relative shape keys, one per motion mode (contract, twist, atrial, pulse, av_open, sl_open);
* one empty, AMS_Cardiac_Clock, holds the cardiac-cycle waveforms as keyframed custom properties with a Cycles
  modifier (800 ms = 48 frames at 60 fps); every shape key value is driven by that clock, so every structure
  shares one clock;
* the scene runs at 60 fps; frames 1-48 are one seamless cycle.
"""
import sys, os
import numpy as np
import bpy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ams_heart_motion as MO

master, fdir, out = sys.argv[-3:]
bpy.ops.wm.open_mainfile(filepath=master)
scene = bpy.context.scene
FPS = MO.P['FPS']
T = MO.P['T_MS']
FR_PER_CYCLE = int(round(T / 1000 * FPS))          # 48
scene.render.fps = FPS
scene.render.fps_base = 1.0
scene.frame_start, scene.frame_end = 1, FR_PER_CYCLE


def ms_to_frame(ms):
    return 1.0 + ms / 1000.0 * FPS


# ------------------------------------------------------------------ clock
clock = bpy.data.objects.new('AMS_Cardiac_Clock', None)
scene.collection.objects.link(clock)
clock.empty_display_type = 'SPHERE'
clock.empty_display_size = 0.004
clock.hide_render = True
clock['bpm'] = 60000.0 / T
clock['cycle_ms'] = T
for name in list(MO.WAVES) + ['phase_ms']:
    clock[name] = 0.0
    clock.id_properties_ui(name).update(min=-1.0 if name == 'atrial' else 0.0, max=T if name == 'phase_ms' else 1.0)
for name, pts in MO.WAVES.items():
    for ms, v in pts:
        clock[name] = float(v)
        clock.keyframe_insert(data_path='["%s"]' % name, frame=ms_to_frame(ms))
clock['phase_ms'] = 0.0
clock.keyframe_insert(data_path='["phase_ms"]', frame=ms_to_frame(0))
clock['phase_ms'] = T
clock.keyframe_insert(data_path='["phase_ms"]', frame=ms_to_frame(T))


def fcurves_of(idblock):
    act = idblock.animation_data.action
    try:
        return act.fcurves
    except AttributeError:
        from bpy_extras import anim_utils
        return anim_utils.action_get_channelbag_for_slot(act, idblock.animation_data.action_slot).fcurves


for fc in fcurves_of(clock):
    lin = fc.data_path == '["phase_ms"]'
    for kp in fc.keyframe_points:
        kp.interpolation = 'LINEAR' if lin else 'BEZIER'
        kp.handle_left_type = kp.handle_right_type = 'AUTO_CLAMPED'
    fc.modifiers.new('CYCLES')
    fc.update()

# ------------------------------------------------------------------ shape keys
KEY_ORDER = ['contract', 'twist', 'atrial', 'pulse', 'av_open', 'sl_open']
summary = {}
for o in bpy.data.objects:
    if o.type != 'MESH':
        continue
    fp = os.path.join(fdir, o.name + '.npz')
    if not os.path.exists(fp):
        continue
    F = np.load(fp)
    M3 = np.array(o.matrix_world, float)[:3, :3]
    Minv = np.linalg.inv(M3)
    me = o.data
    n = len(me.vertices)
    co = np.empty(n * 3, np.float32)
    me.vertices.foreach_get('co', co)
    co = co.reshape(-1, 3)
    if me.shape_keys is None:
        o.shape_key_add(name='Basis_EndDiastole', from_mix=False)
    made = []
    for k in KEY_ORDER:
        if k not in F.files:
            continue
        d = F[k].astype(float)
        if np.abs(d).max() < 1e-3:          # < 1 micrometre: nothing to animate
            continue
        dl = (d / 1000.0) @ Minv.T           # mm world -> object local
        kb = o.shape_key_add(name='K_' + k, from_mix=False)
        kb.data.foreach_set('co', (co + dl).astype(np.float32).ravel())
        kb.slider_min = -1.0 if k == 'atrial' else 0.0
        kb.slider_max = 1.0
        kb.value = 0.0
        fc = kb.driver_add('value')
        drv = fc.driver
        drv.type = 'AVERAGE'
        var = drv.variables.new()
        var.name = k
        var.type = 'SINGLE_PROP'
        var.targets[0].id_type = 'OBJECT'
        var.targets[0].id = clock
        var.targets[0].data_path = '["%s"]' % k
        for m in list(fc.modifiers):
            fc.modifiers.remove(m)
        made.append(k)
    me.shape_keys.use_relative = True
    summary[o.name] = made
    print('keys', o.name, made, flush=True)

# record the motion model in the file for traceability
txt = bpy.data.texts.new('AMS_Heart_Motion_Model_v006.txt')
txt.write('AMS Heart v006 cardiac cycle\n')
txt.write('Rest geometry = end-diastole (Gate 3 approved master v005, unchanged).\n')
txt.write('Clock: AMS_Cardiac_Clock, 75 BPM, 800 ms = %d frames at %d fps, frames 1-%d loop.\n' % (FR_PER_CYCLE, FPS, FR_PER_CYCLE))
for nm, a, b in MO.PHASES:
    txt.write('  %-30s %4d-%4d ms  frames %.1f-%.1f\n' % (nm, a, b, ms_to_frame(a), ms_to_frame(b)))
txt.write('Parameters: %r\n' % (MO.P,))
for k, v in summary.items():
    txt.write('%s: %s\n' % (k, ', '.join(v)))

scene.frame_set(1)
bpy.ops.wm.save_as_mainfile(filepath=out, compress=True)
print('saved', out)
