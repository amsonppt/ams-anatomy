"""v007 (Gate 4 rework): same as v006 plus (1) veins take the full atrial motion at the venoatrial junctions
(VEIN_ATRIAL_GAIN 1.0, 10 mm decay) and (2) the tissue motion is smoothed over the mesh in every venoatrial junction zone
(within 12 mm of both a vein and an atrium), which removes the crumpled band where the pulmonary veins and
venae cavae join the atria (the cause of the cut-surface failures in the beating section).
Stage 11, step 2: compute every motion mode (mm, world space) for every mesh object from the v006 cache.
Run:  python ams_heart_anim_fields_v006.py <cache_dir> <fields_dir> <report.json> <grid_npz>
Modes: contract, twist, atrial, pulse (all objects), av_open (mitral / tricuspid leaflets + chordae),
sl_open (aortic / pulmonary cusps + nodules).
"""
import sys, os, json, glob, time
import numpy as np
from scipy.interpolate import RegularGridInterpolator
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ams_heart_motion as MO
import ams_heart_valve_motion as VM
MO.P['VEIN_ATRIAL_GAIN'] = 1.0
MO.P['VEIN_ATRIAL_ATTACH_MM'] = 10.0
JUNCTION_MM, SMOOTH_ITERS = 12.0, 80

cache, out, rep_path, grid = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
PRE = 'AMS_HRT_'
g = np.load(grid)
ax = [g['lo'][i] + np.arange(g['t'].shape[i]) * float(g['res']) for i in range(3)]
TSDF = RegularGridInterpolator(ax, g['t'], bounds_error=False, fill_value=50.0)


def load(name):
    z = np.load(os.path.join(cache, PRE + name + '.npz'))
    W = {k[2:]: z[k] for k in z.files if k.startswith('w_')}
    D = {k[2:]: z[k] for k in z.files if k.startswith('d_')}
    A = {k[4:]: z[k] for k in z.files if k.startswith('app_')}
    return z['P'].astype(float), W, D, A


VALVES = {
    'mitral': ('av', 'Mitral_Annulus', ['Mitral_Anterior_Leaflet', 'Mitral_Posterior_Leaflet'], None,
               'Mitral_Chordae_Tendineae'),
    'tricuspid': ('av', 'Tricuspid_Annulus', ['Tricuspid_Anterior_Leaflet', 'Tricuspid_Posterior_Leaflet',
                                              'Tricuspid_Septal_Leaflet'], None, 'Tricuspid_Chordae_Tendineae'),
    'aortic': ('sl', 'Aortic_Valve_Annulus_Crown', ['Aortic_Valve_Left_Coronary_Cusp', 'Aortic_Valve_Right_Coronary_Cusp',
                                                    'Aortic_Valve_Non_Coronary_Cusp'], 'Aortic_Root', None),
    'pulmonary': ('sl', 'Pulmonary_Valve_Annulus_Crown', ['Pulmonary_Valve_Anterior_Cusp', 'Pulmonary_Valve_Left_Cusp',
                                                          'Pulmonary_Valve_Right_Cusp'], 'Pulmonary_Trunk', None),
}

t0 = time.time()
report = {'parameters': MO.P, 'valves': {}, 'objects': {}}
names = sorted(os.path.basename(f)[len(PRE):-4] for f in glob.glob(os.path.join(cache, PRE + '*.npz')))
fields = {}
for nm in names:
    if 'Nodule' in nm:
        continue
    P, W, D, A = load(nm)
    F = MO.mode_fields(P, W, D, A)
    if (W['artery'] > 1e-3).any():
        F['pulse'] = MO.pulse_field(P, W)
    fields[nm] = F
    print('modes', nm, len(P), round(time.time() - t0, 1), flush=True)

tissue_P = load('Heart_Tissue_LOD0')[0]

# ---- v007: smooth the tissue motion over the mesh in the venoatrial junction zones (Jacobi Laplacian, rest fixed)
import scipy.sparse as sp
_z = np.load(os.path.join(cache, PRE + 'Heart_Tissue_LOD0.npz'))
_tri = _z['tri']; _D = {k[2:]: _z[k] for k in _z.files if k.startswith('d_')}
_mask = (_D['vein'] < JUNCTION_MM) & (np.minimum(_D['la'], _D['ra']) < JUNCTION_MM)
_n = len(tissue_P)
_r = np.concatenate([_tri[:, 0], _tri[:, 1], _tri[:, 2], _tri[:, 1], _tri[:, 2], _tri[:, 0]])
_c = np.concatenate([_tri[:, 1], _tri[:, 2], _tri[:, 0], _tri[:, 0], _tri[:, 1], _tri[:, 2]])
_A = sp.csr_matrix((np.ones(len(_r), np.float32), (_r, _c)), shape=(_n, _n)); _A.data[:] = 1.0
_deg = np.asarray(_A.sum(1)).ravel(); _Ln = sp.diags(1.0 / np.maximum(_deg, 1)) @ _A
_idx = np.nonzero(_mask)[0]
_Lm = _Ln[_idx]
report['junction_smoothing'] = {'vertices': int(len(_idx)), 'iterations': SMOOTH_ITERS, 'zone_mm': JUNCTION_MM, 'max_change_mm': {}}
for m in list(fields['Heart_Tissue_LOD0']):
    X = fields['Heart_Tissue_LOD0'][m].astype(np.float64)
    X0 = X[_idx].copy()
    for _ in range(SMOOTH_ITERS):
        X[_idx] = _Lm @ X
    report['junction_smoothing']['max_change_mm'][m] = round(float(np.linalg.norm(X[_idx] - X0, axis=1).max()), 3)
    fields['Heart_Tissue_LOD0'][m] = X.astype(np.float32)
print('junction smoothing', report['junction_smoothing'], round(time.time() - t0, 1), flush=True)

# coatings ride on the heart wall: epicardial fat takes the motion of the tissue surface under it
# (inverse-distance mean of the 8 nearest tissue vertices), so it cannot drift off the myocardium
from scipy.spatial import cKDTree
_tk = cKDTree(tissue_P)
RIDE_ON_TISSUE = ['Epicardial_Fat_LOD0', 'Aortic_Valve_Annulus_Crown', 'Pulmonary_Valve_Annulus_Crown']
for nm in RIDE_ON_TISSUE:  # semilunar cusps and crowns ride with their root wall (their own opening is added below)
    if nm not in fields:
        continue
    Pf = load(nm)[0]
    d, ii = _tk.query(Pf, k=8)
    w = 1.0 / np.maximum(d, 0.05); w /= w.sum(1, keepdims=True)
    fields[nm] = {m: np.einsum('nk,nkd->nd', w, fields['Heart_Tissue_LOD0'][m][ii].astype(float)).astype(np.float32)
                  for m in fields['Heart_Tissue_LOD0']}
    # smooth over ~2 mm so a thick fat pad moves as one piece instead of shearing between its layers
    _fk = cKDTree(Pf); dd, jj = _fk.query(Pf, k=48)
    gw = np.exp(-(dd / 1.2) ** 2); gw /= gw.sum(1, keepdims=True)
    for m in fields[nm]:
        X = fields[nm][m].astype(float)
        for _ in range(4):
            X = np.einsum('nk,nkd->nd', gw, X[jj])
        fields[nm][m] = X.astype(np.float32)
    print('fat follows tissue', nm, 'max dist to tissue %.1f mm' % d[:, 0].max(), flush=True)
for v, (kind, ring, leaves, tube, chord) in VALVES.items():
    R = load(ring)[0]
    n = VM.flow_dir(kind, R, tube)
    key = 'av_open' if kind == 'av' else 'sl_open'
    allP, allD = [], []
    report['valves'][v] = {'flow_direction': n.round(3).tolist(), 'leaflets': {}}
    for lf in leaves:
        P = load(lf)[0]
        Dv, info = VM.open_field(P, R, n, kind, sdf=TSDF, clear_mm=0.5, tri=np.load(os.path.join(cache, PRE + lf + '.npz'))['tri'])
        s1 = TSDF(P + Dv)
        info['opened_vertices_inside_wall_pct'] = round(float(100 * ((s1 < -0.5) & (TSDF(P) >= -0.5)).mean()), 3)
        report['valves'][v]['leaflets'][lf] = info
        fields[lf][key] = Dv
        allP.append(P); allD.append(Dv)
        print('open', lf, info, round(time.time() - t0, 1), flush=True)
    allP, allD = np.vstack(allP), np.vstack(allD)
    if chord:
        Pc = load(chord)[0]
        tri_c = np.load(os.path.join(cache, PRE + chord + '.npz'))['tri']
        fields[chord][key] = VM.chord_field(Pc, allP, allD, tissue_P, tri=tri_c)
    else:
        for lf in leaves:
            nod = lf + '_Nodule_of_Arantius'
            Pn = load(nod)[0]
            Pl = load(lf)[0]
            fields[nod] = {m: VM.follow_nearest(Pn, Pl, d) for m, d in fields[lf].items()}

# semilunar cusps move with their root as one rigid piece per mode (best-fit rotation + translation of the
# annulus crown, Kabsch), so the thin cusps cannot tear; their own opening is added in the valve loop below
def _kabsch(X, Y):
    cx, cy = X.mean(0), Y.mean(0)
    U, S_, Vt = np.linalg.svd((X - cx).T @ (Y - cy))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    Rm = Vt.T @ np.diag([1, 1, d]) @ U.T
    return Rm, cy - Rm @ cx
report['semilunar_rigid_residual_mm'] = {}
for crown, prefix in [('Aortic_Valve_Annulus_Crown', 'Aortic_Valve_'), ('Pulmonary_Valve_Annulus_Crown', 'Pulmonary_Valve_')]:
    Xc = load(crown)[0]
    cusps = [n for n in fields if n.startswith(prefix) and n != crown and 'Nodule' not in n]
    res = {}
    for m in list(fields[crown]):
        Yc = Xc + fields[crown][m].astype(float)
        Rm, tv = _kabsch(Xc, Yc)
        res[m] = round(float(np.linalg.norm(Xc @ Rm.T + tv - Yc, axis=1).max()), 3)
        for cn in cusps:
            Pc_ = load(cn)[0]
            fields[cn][m] = (Pc_ @ Rm.T + tv - Pc_).astype(np.float32)
    report['semilunar_rigid_residual_mm'][crown] = res
    print('rigid cusps', crown, cusps, 'crown residual max (mm)', res, flush=True)

for nm, F in fields.items():
    np.savez(os.path.join(out, PRE + nm + '.npz'), **{k: v.astype(np.float32) for k, v in F.items()})
    report['objects'][PRE + nm] = {k: round(float(np.linalg.norm(v, axis=1).max()), 2) for k, v in F.items()}
json.dump(report, open(rep_path, 'w'), indent=1)
print('done', round(time.time() - t0, 1))
