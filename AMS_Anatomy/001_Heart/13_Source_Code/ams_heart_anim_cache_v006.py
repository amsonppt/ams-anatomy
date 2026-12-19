"""Stage 11, step 1: read the approved Gate 3 master (read-only) and cache, per mesh object, the world-space
rest coordinates (mm), triangles, local<->world matrices, and the soft region weights used by the motion model.
Run:  python ams_heart_anim_cache_v006.py <master.blend> <cache_dir>
Nothing is written to the master file.
"""
import sys, os, time
import numpy as np
import bpy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ams_heart_motion as MO

master, cache = sys.argv[-2], sys.argv[-1]
os.makedirs(cache, exist_ok=True)
bpy.ops.wm.open_mainfile(filepath=master)
t0 = time.time()
for o in bpy.data.objects:
    if o.type != 'MESH':
        continue
    me = o.data
    n = len(me.vertices)
    co = np.empty(n * 3, np.float32)
    me.vertices.foreach_get('co', co)
    co = co.reshape(-1, 3)
    M = np.array(o.matrix_world, float)
    W = (co.astype(float) @ M[:3, :3].T + M[:3, 3]) * 1000.0          # mm, world
    me.calc_loop_triangles()
    tri = np.empty(len(me.loop_triangles) * 3, np.int32)
    me.loop_triangles.foreach_get('vertices', tri)
    Wt, D, APP = MO.region_weights(W.astype(np.float32))
    np.savez(os.path.join(cache, o.name + '.npz'), P=W.astype(np.float32), tri=tri.reshape(-1, 3), M=M,
             **{'w_' + k: v for k, v in Wt.items()}, **{'d_' + k: v for k, v in D.items()},
             **{'app_' + k: v for k, v in APP.items()})
    print('cached', o.name, n, 'verts', round(time.time() - t0, 1), 's', flush=True)
print('done', round(time.time() - t0, 1))
