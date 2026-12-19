"""Stage 11 validation (numpy): chamber volumes over the cycle, ejection fractions, myocardial volume,
triangle flips and edge stretch per object, coronary attachment.
Run: python ams_heart_anim_validate_v006.py <cache_dir> <fields_dir> <clock_frames.json> <grid.npz> <out.json>
Positions at a frame are rest + sum_k value_k(frame) * displacement_k, exactly what Blender's relative shape keys do.
"""
import sys, os, json, glob
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ams_heart_field as H
import ams_heart_motion as MO

cache, fdir, clockj, grid, outp = sys.argv[1:6]
CK = json.load(open(clockj))['frames'][:48]
MODES = ['contract', 'twist', 'atrial', 'pulse']
PRE = 'AMS_HRT_'
out = {'frames': [c['frame'] for c in CK], 'phase_ms': [c['phase_ms'] for c in CK]}

# ---------------- chamber volumes from the blood grid
g = np.load(grid)
lab, t, fs, lo, res = g['lab'], g['t'], g['fs'], g['lo'], float(g['res'])
blood = (t > 0) & (fs < 0)
names = list(g['names'])


def fields_at(P):
    W, D, A = MO.region_weights(P.astype(np.float32))
    F = MO.mode_fields(P, W, D, A)
    F['pulse'] = MO.pulse_field(P, W)
    return F


h = 0.3
vol = {}
for i, nm in enumerate(names):
    P = lo + np.argwhere(blood & (lab == i)) * res
    J = {m: np.zeros((len(P), 3, 3)) for m in MODES}
    for k in range(3):
        e = np.zeros(3); e[k] = h
        Fa, Fb = fields_at(P + e), fields_at(P - e)
        for m in MODES:
            J[m][:, :, k] = (Fa[m] - Fb[m]) / (2 * h)
    v = []
    for c in CK:
        A = np.eye(3)[None] + sum(c[m] * J[m] for m in MODES)
        v.append(float(np.linalg.det(A).sum() * res ** 3 / 1000))
    vol[nm] = v
    print('volume', nm, round(min(v), 1), round(max(v), 1), flush=True)
out['chamber_volume_ml'] = vol
ef = {}
for nm in ['LV', 'RV', 'LA', 'RA']:
    v = np.array(vol[nm])
    ef[nm] = dict(max_ml=round(v.max(), 1), min_ml=round(v.min(), 1), stroke_ml=round(v.max() - v.min(), 1),
                  ejection_fraction_pct=round(100 * (v.max() - v.min()) / v.max(), 1),
                  frame_of_max=int(np.argmax(v) + 1), frame_of_min=int(np.argmin(v) + 1))
out['ejection'] = ef
lv = np.array(vol['LV'])
out['lv_stroke_volume_scaled_to_EDV_120ml'] = round(float(120 * (lv.max() - lv.min()) / lv.max()), 1)

# ---------------- mesh checks
check_frames = [5, 13, 19, 26, 31, 34, 40]
mesh = {}
for fp in sorted(glob.glob(os.path.join(fdir, PRE + '*.npz'))):
    nm = os.path.basename(fp)[:-4]
    z = np.load(os.path.join(cache, nm + '.npz'))
    P, tri = z['P'].astype(float), z['tri']
    F = np.load(fp)
    keys = [k for k in F.files]
    a0 = np.cross(P[tri[:, 1]] - P[tri[:, 0]], P[tri[:, 2]] - P[tri[:, 0]])
    ar0 = np.linalg.norm(a0, axis=1)
    ok = ar0 > 1e-9
    E = np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    if len(E) > 3_000_000:
        E = E[np.random.default_rng(0).choice(len(E), 3_000_000, replace=False)]
    l0 = np.linalg.norm(P[E[:, 0]] - P[E[:, 1]], axis=1)
    res_o = {}
    for f in check_frames:
        c = CK[f - 1]
        Q = P + sum(c[k] * F[k] for k in keys)
        a1 = np.cross(Q[tri[:, 1]] - Q[tri[:, 0]], Q[tri[:, 2]] - Q[tri[:, 0]])
        flip = (np.sum(a0 * a1, 1) <= 0) & ok
        l1 = np.linalg.norm(Q[E[:, 0]] - Q[E[:, 1]], axis=1)
        st = l1[l0 > 1e-6] / l0[l0 > 1e-6]
        res_o[f] = dict(flipped_triangles=int(flip.sum()), flipped_pct=round(float(100 * flip.mean()), 4),
                        edge_ratio_p01=round(float(np.percentile(st, 0.1)), 3),
                        edge_ratio_p999=round(float(np.percentile(st, 99.9)), 3))
    mesh[nm] = res_o
    worst = max(res_o.values(), key=lambda r: r['flipped_pct'])
    print('mesh', nm, worst, flush=True)
out['mesh_checks_by_frame'] = mesh

# ---------------- coronary attachment at end-systole (frame 26) and in atrial systole (frame 5)
zt = np.load(os.path.join(cache, PRE + 'Heart_Tissue_LOD0.npz'))
Ft = np.load(os.path.join(fdir, PRE + 'Heart_Tissue_LOD0.npz'))
zc = np.load(os.path.join(cache, PRE + 'Coronary_Arteries_LOD0.npz'))
Fc = np.load(os.path.join(fdir, PRE + 'Coronary_Arteries_LOD0.npz'))
rng = np.random.default_rng(1)
sel = rng.choice(len(zc['P']), 150000, replace=False)
att = {}
for f in [1, 5, 26, 34]:
    c = CK[f - 1]
    Pt = zt['P'] + sum(c[k] * Ft[k] for k in Ft.files)
    Pc = zc['P'][sel] + sum(c[k] * Fc[k][sel] for k in Fc.files)
    d, _ = cKDTree(Pt).query(Pc)
    att[f] = d
d0, _ = cKDTree(zt['P']).query(zc['P'][sel])
out['coronary_gap_change_mm'] = {f: dict(p50=round(float(np.percentile(np.abs(v - d0), 50)), 3),
                                         p99=round(float(np.percentile(np.abs(v - d0), 99)), 3),
                                         max=round(float(np.abs(v - d0).max()), 3)) for f, v in att.items()}
print('coronary', out['coronary_gap_change_mm'])
json.dump(out, open(outp, 'w'), indent=1)
print('ejection', ef)
