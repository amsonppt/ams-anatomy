"""AMS Heart - Stage 12, step 3: the cardiac conduction system as an illustrative overlay, and an activation map.

The paths follow textbook anatomy (Anderson & Ho; Gray's Anatomy 42nd ed.; Netter), placed with the same landmark
frame as the model (ams_heart_field / ams_heart_internal / ams_heart_features):
  SA node        top of the crista terminalis at the SVC-RA junction (subepicardial, ~8 x 3 mm)
  internodal     anterior (with Bachmann's bundle to the LA roof), middle (Wenckebach, behind the SVC to the limbus
                 of the fossa ovalis) and posterior (Thorel, down the crista terminalis to the Eustachian ridge and
                 the coronary sinus ostium) - drawn as preferential routes; they are not discrete insulated tracts
  AV node        apex of Koch's triangle: between the coronary sinus ostium and the septal tricuspid annulus
  His bundle     through the central fibrous body to the crest of the muscular septum below the membranous septum
  left bundle    a sheet on the LV septal surface: anterior, septal and posterior fascicles to the papillary muscles
  right bundle   down the RV septal surface, through the septomarginal trabecula and the moderator band to the
                 anterior papillary muscle
  Purkinje       subendocardial network over both ventricles, sparse at the base
Atrial and subendocardial paths are projected onto the model's own endocardium and set 0.5 mm into the wall.

Activation times (ms in the Stage 12 cycle; 0 = start of atrial systole, the P wave starts at -110 = 690):
  taken from ams_heart_physiology_v008.ACTIVATION_MS, spread along each path by arc length.
Myocardial activation map (per Heart_Tissue vertex): atria from the SA node at 1.0 mm/ms; ventricles from the
Purkinje network (endocardium first), apex before base, septum before the free walls (illustrative, not a solved
eikonal model). Repolarisation is timed to the T wave.

usage: python ams_heart_conduction_v008.py <blood_domain.npz> <cache_dir> <out.npz>
"""
import sys, os, json
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates, gaussian_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ams_heart_internal as I
import ams_heart_features as FE
from ams_heart_field import nrm, E1, M, to_local
from ams_heart_physiology_v008 import ACTIVATION_MS

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
dom_f, cache_dir, out_f = argv[:3]
rng = np.random.default_rng(31)
L, lv_r, rv_sep, rv_free, rv_mid = FE.L, FE.lv_r, FE.rv_sep, FE.rv_free, FE.rv_mid
CYC = 800.0

D = np.load(dom_f)
lo, vox, shape = D["lo"].astype(float), float(D["vox"]), tuple(int(x) for x in D["shape"])
grp = D["grp"]; blood = D["blood"]
GRP = ["RA", "RV", "PA", "LA", "LV", "AO"]

c = np.load(os.path.join(cache_dir, "AMS_HRT_Heart_Tissue_LOD0.npz"))
P, TRI = c["P"].astype(np.float64), c["tri"]
fn = np.cross(P[TRI[:, 1]] - P[TRI[:, 0]], P[TRI[:, 2]] - P[TRI[:, 0]])
VN = np.zeros_like(P)
for k in range(3):
    np.add.at(VN, TRI[:, k], fn)
VN /= np.linalg.norm(VN, axis=1, keepdims=True) + 1e-12
q = np.round((P + 0.9 * VN - lo) / vox).astype(int)
okq = np.all((q >= 0) & (q < np.array(shape)), 1)
facing = -np.ones(len(P), int)
qq = q[okq]
inb = blood[qq[:, 0], qq[:, 1], qq[:, 2]]
facing[np.flatnonzero(okq)[inb]] = grp[qq[inb, 0], qq[inb, 1], qq[inb, 2]]
WALL = {g: np.flatnonzero(facing == GRP.index(g)) for g in ("RA", "RV", "LA", "LV")}
TREE = {g: cKDTree(P[ix]) for g, ix in WALL.items()}
print("endocardial vertices", {g: len(v) for g, v in WALL.items()}, flush=True)

def resample(pts, h=0.5):
    pts = np.asarray(pts, float)
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    n = max(int(d[-1] / h) + 1, 2)
    s = np.linspace(0, d[-1], n)
    return np.stack([np.interp(s, d, pts[:, k]) for k in range(3)], 1)

def catmull(ctrl, h=0.5):
    ctrl = np.asarray(ctrl, float)
    if len(ctrl) < 3:
        return resample(ctrl, h)
    ext = np.vstack([2 * ctrl[0] - ctrl[1], ctrl, 2 * ctrl[-1] - ctrl[-2]])
    out = []
    for i in range(1, len(ext) - 2):
        p0, p1, p2, p3 = ext[i - 1:i + 3]
        t = np.linspace(0, 1, 24, endpoint=False)[:, None]
        out.append(0.5 * ((2 * p1) + (-p0 + p2) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t ** 2 + (-p0 + 3 * p1 - 3 * p2 + p3) * t ** 3))
    out.append(ctrl[-1][None])
    return resample(np.concatenate(out), h)

def on_wall(pts, chamber, depth=0.5, smooth=3.0):
    """project onto the chamber's endocardium and set 'depth' mm into the wall"""
    pts = np.asarray(pts, float)
    _, k = TREE[chamber].query(pts)
    v = WALL[chamber][k]
    x = P[v] - depth * VN[v]
    x = np.stack([gaussian_filter1d(x[:, j], smooth, mode="nearest") for j in range(3)], 1)
    return resample(x, 0.5)

PATHS = []      # dict(name, part, pts, r0, r1, t0, t1)
def add(name, part, pts, r0, r1, t0, t1):
    PATHS.append(dict(name=name, part=part, pts=np.asarray(pts, float), r0=r0, r1=r1, t0=t0, t1=t1))

def window(part):
    a, b = ACTIVATION_MS[part]
    return a % CYC if a < 0 else a, b % CYC if b < 0 else b

# ------------------------------------------------------------------ atria
svc, ivc = I.COMPS["Superior_Vena_Cava"].pts, I.COMPS["Inferior_Vena_Cava"].pts
rac = I.COMPS["Right_Atrium"].c
s_m = svc[np.argmin(np.linalg.norm(svc - rac, axis=1))]
i_m = ivc[np.argmin(np.linalg.norm(ivc - rac, axis=1))]
raa_c = np.mean([e.c for e in I.COMPS["Right_Atrial_Appendage"].items], 0)
lat = nrm(np.array([-1.0, -0.15, 0.0])); ant = nrm(raa_c - rac)
SA = on_wall([s_m + 3 * ant + 2 * lat + d * (s_m - rac) / np.linalg.norm(s_m - rac) for d in (2.0, -1.0, -4.0, -7.0)],
             "RA", depth=0.9)
sa_a, sa_b = window("SA node")
add("SA_node", "SA node", SA, 1.5, 1.1, sa_a, sa_b)
sa0 = SA[len(SA) // 2]
# AV node in Koch's triangle
tv_sep_dir = nrm((M - I.TV_C) - ((M - I.TV_C) @ I.AX_TV) * I.AX_TV)
S_tv = I.TV_C + 13.0 * tv_sep_dir
AVN_c = S_tv + 0.45 * (I.CS_END - S_tv) - 4.0 * I.AX_TV
AVN = on_wall([AVN_c + 3.0 * nrm(I.CS_END - S_tv), AVN_c, AVN_c - 3.5 * nrm(I.CS_END - S_tv)], "RA", depth=0.9)
a0, a1 = window("Internodal pathways")
fossa = I.FOSSA_C; ivs_n = nrm(I.IAS_NORMAL)
add("Anterior_internodal_pathway", "Internodal pathways",
    on_wall(catmull([sa0, rac + 10 * ant + 6 * nrm(s_m - rac), rac + 6 * ant - 2 * lat + 0.4 * (fossa - rac), fossa + 5 * ant - 3 * ivs_n, AVN[0]]), "RA"),
    0.55, 0.55, a0, a1)
add("Middle_internodal_pathway", "Internodal pathways",
    on_wall(catmull([sa0, s_m - 4 * ant, rac + 0.6 * (fossa - rac) + 5 * nrm(s_m - rac) - 4 * ant, fossa - 6 * nrm(s_m - rac), AVN[0]]), "RA"),
    0.5, 0.5, a0 + 2, a1)
cr = [p for p in FE.ra_features(np.random.default_rng(0))[0] if p.name == "RA_Crista_Terminalis"][0].tube.pts
add("Posterior_internodal_pathway", "Internodal pathways",
    on_wall(catmull([sa0] + list(cr[len(cr) // 3::max(len(cr) // 6, 1)]) + [i_m + 4 * ant, I.CS_END + 3 * ant, AVN[0]]), "RA"),
    0.5, 0.5, a0 + 4, a1 + 6)
la = I.COMPS["Left_Atrium"]; lac = la.c
laa_c = np.mean([e.c for e in I.COMPS["Left_Atrial_Appendage"].items], 0)
bb_ra = on_wall(catmull([sa0, rac + 9 * ant + 8 * nrm(s_m - rac), rac + 0.7 * (lac - rac) + 9 * nrm(s_m - rac)]), "RA")
bb_la = on_wall(catmull([rac + 0.7 * (lac - rac) + 9 * nrm(s_m - rac), lac + 0.4 * (laa_c - lac) + 6 * nrm(s_m - rac), laa_c]), "LA")
a_la = window("Atrial myocardium (left)")
add("Bachmann_bundle", "Internodal pathways", np.vstack([bb_ra, bb_la[1:]]), 0.6, 0.45, a0, a_la[0] + 20)
add("AV_node", "AV node", AVN, 1.2, 1.0, *window("AV node"))

# ------------------------------------------------------------------ His and bundle branches
def mid_sep(u, th):
    return L(u, 0.5 * (lv_r(u, th) + rv_sep(u, th)), th)
his = catmull([AVN[-1], mid_sep(-2.0, 48), mid_sep(2.0, 40), mid_sep(6.0, 37)])
add("Bundle_of_His", "Bundle of His", his, 1.0, 0.9, *window("Bundle of His"))
bif = his[-1]
def lv_wall(u, th, d=0.6):
    return L(u, lv_r(u, th) + d, th)
lbb = window("Left bundle branch")
fasc = {"Left_anterior_fascicle": [(8, 36), (20, 18), (33, -20), (46, -66), (58, -95)],
        "Left_septal_fascicle": [(8, 42), (18, 55), (30, 62), (42, 66)],
        "Left_posterior_fascicle": [(8, 46), (18, 78), (32, 104), (46, 122), (58, 128)]}
for nm, ctrl in fasc.items():
    pts = np.vstack([bif, on_wall(catmull([lv_wall(u, t) for u, t in ctrl]), "LV")])
    add(nm, "Left bundle branch", resample(pts), 0.75, 0.5, lbb[0], lbb[1])
rbb = window("Right bundle branch")
sb = [L(u, rv_sep(u, t) - 0.6, t) for u, t in ((8, 30), (13, 22), (22, 27), (30, 31), (36, 34))]
mb = [f for f in FE.rv_features(np.random.default_rng(0)) if f.name == "RV_Moderator_Band"][0].tube.pts
add("Right_bundle_branch", "Right bundle branch", resample(np.vstack([bif, catmull(sb), mb])), 0.7, 0.55, rbb[0], rbb[1])

# ------------------------------------------------------------------ Purkinje networks
pk = window("Purkinje network")
ends_lv = [PATHS[i]["pts"][-1] for i in range(len(PATHS)) if PATHS[i]["part"] == "Left bundle branch"]
n_pk = 0
for th in np.arange(-170, 190, 17.0):
    u0 = 70 + rng.uniform(-4, 3)
    us = np.linspace(u0, 18 + rng.uniform(0, 10), 7)
    ths = th + np.cumsum(np.r_[0, rng.uniform(-6, 6, 6)])
    pts = on_wall(catmull([lv_wall(u, t) for u, t in zip(us, ths)]), "LV", depth=0.45)
    t0 = pk[0] + 4 * (1 - abs(((th + 180) % 360) - 180) / 180)
    add(f"LV_Purkinje_{n_pk:02d}", "Purkinje network", pts, 0.32, 0.18, t0, pk[1]); n_pk += 1
    for b in range(2):                         # short side branches
        j = rng.integers(len(pts) // 4, 3 * len(pts) // 4)
        u_b, r_b, th_b = (x[0] for x in to_local(pts[j:j + 1]))
        thb = np.degrees(th_b) + rng.choice([-1, 1]) * rng.uniform(8, 14)
        br = on_wall(catmull([pts[j], lv_wall(u_b - rng.uniform(5, 9), thb)]), "LV", depth=0.45, smooth=1.5)
        frac = j / len(pts)
        add(f"LV_Purkinje_{n_pk:02d}b", "Purkinje network", br, 0.2, 0.15, t0 + frac * (pk[1] - t0), pk[1] + 6); n_pk += 1
for i, e in enumerate(ends_lv):                # fascicle ends to the apex
    u_e, _, th_e = (x[0] for x in to_local(e[None]))
    add(f"LV_Purkinje_link_{i}", "Purkinje network",
        on_wall(catmull([e, lv_wall(min(u_e + 10, 72), np.degrees(th_e))]), "LV", depth=0.45), 0.3, 0.25, pk[0], pk[0] + 8)
for th in np.arange(-10, 150, 16.0):
    for wall, f in (("free", 0.97), ("sep", 0.03)):
        if wall == "sep" and th < 30:
            continue
        u0 = 50 + rng.uniform(-5, 6)
        us = np.linspace(u0, 14 + rng.uniform(0, 10), 6)
        ths = th + np.cumsum(np.r_[0, rng.uniform(-6, 6, 5)])
        pts = on_wall(catmull([rv_mid(u, t, f) for u, t in zip(us, ths)]), "RV", depth=0.45)
        add(f"RV_Purkinje_{n_pk:02d}", "Purkinje network", pts, 0.3, 0.18, pk[0] + 3, pk[1] + 2); n_pk += 1
print("paths", len(PATHS), "Purkinje strands", n_pk, flush=True)

# arc-length activation along each path
for p in PATHS:
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p["pts"], axis=0), axis=1))]
    f = d / max(d[-1], 1e-6)
    t1 = p["t1"] if p["t1"] >= p["t0"] else p["t1"] + CYC
    p["act"] = (p["t0"] + f * (t1 - p["t0"])) % CYC
    p["rad"] = p["r0"] + f * (p["r1"] - p["r0"])
    p["len_mm"] = float(d[-1])

# ------------------------------------------------------------------ myocardial activation map
u, rr, th = to_local(P)
w_ra, w_la, w_vent = c["w_ra"], c["w_la"], c["w_vent"]
act = np.full(len(P), np.nan)
d_sa = np.linalg.norm(P - sa0, axis=1)
atr = (w_ra + w_la) > w_vent
ra_side = w_ra >= w_la
ra0, ra1 = ACTIVATION_MS["Atrial myocardium (right)"]; la0, la1 = ACTIVATION_MS["Atrial myocardium (left)"]
act_atr = (ra0 + d_sa / 1.0)
act_atr = np.where(ra_side, np.clip(act_atr, ra0, ra1), np.clip(act_atr + 8, la0, la1))
# ventricles: endocardium first (Purkinje), apex -> base, septum early (left to right), posterobasal last
pk_pts = np.concatenate([p["pts"] for p in PATHS if p["part"] in ("Purkinje network", "Left bundle branch", "Right bundle branch")])
pk_act = np.concatenate([p["act"] for p in PATHS if p["part"] in ("Purkinje network", "Left bundle branch", "Right bundle branch")])
dd, kk = cKDTree(pk_pts).query(P, workers=4)
act_v = pk_act[kk] + dd / 0.6                   # transmural spread ~0.6 mm/ms
v0, v1 = ACTIVATION_MS["Ventricular myocardium"]
raw_lo, raw_hi = np.percentile(act_v[w_vent > 0.5], [0.5, 99.5])
print("raw ventricular activation", round(float(raw_lo), 1), round(float(raw_hi), 1), flush=True)
# spread the earliest-to-latest order over the full QRS window (total ventricular activation about 80-90 ms)
act_v = v0 + (act_v - raw_lo) / max(raw_hi - raw_lo, 1e-6) * (v1 - v0)
act_v = np.clip(act_v, v0, v1)
act = np.where(atr, act_atr % CYC, act_v)
# repolarisation: endocardial/apical regions repolarise later than epicardial/basal (illustrative), within the T wave
rep_a, rep_b = ACTIVATION_MS["Ventricular repolarisation"]
rep = rep_a + (rep_b - rep_a) * np.clip(0.35 + 0.5 * (u / 80.0) - 0.25 * (dd / 12.0), 0, 1)
rep = np.where(atr, (act + 110) % CYC, rep)      # atrial repolarisation hidden in the QRS
print("activation ms: atria", round(float(np.nanmin(act_atr)), 1), "to", round(float(np.nanmax(act_atr)), 1),
      "ventricles", round(float(act_v.min()), 1), "to", round(float(act_v.max()), 1), flush=True)

np.savez_compressed(out_f, act_ms=act.astype(np.float32), rep_ms=rep.astype(np.float32),
                    names=np.array([p["name"] for p in PATHS]), parts=np.array([p["part"] for p in PATHS]),
                    **{f"pts_{i}": p["pts"].astype(np.float32) for i, p in enumerate(PATHS)},
                    **{f"act_{i}": p["act"].astype(np.float32) for i, p in enumerate(PATHS)},
                    **{f"rad_{i}": p["rad"].astype(np.float32) for i, p in enumerate(PATHS)})
summary = {p["name"]: dict(part=p["part"], length_mm=round(p["len_mm"], 1),
                           activation_ms=[round(float(p["act"][0]), 1), round(float(p["act"][-1]), 1)])
           for p in PATHS if not p["name"].startswith(("LV_Purkinje", "RV_Purkinje"))}
summary["Purkinje strands"] = n_pk
json.dump(summary, open(os.path.splitext(out_f)[0] + "_summary.json", "w"), indent=1)
print("DONE", flush=True)
