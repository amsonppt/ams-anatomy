"""Wall thickness and blood-space checks for v005 (Gate 2 method plus the fine trabeculae field).
Usage: python ams_heart_measure_v005.py <feats.pkl> <feats_fine.pkl> <grid_out.npz>"""
import sys, time, json, pickle, numpy as np
sys.path.insert(0, "/mnt/project-files/AMS_Anatomy/001_Heart/13_Source_Code")
import ams_heart_internal as I, ams_heart_field as H, ams_heart_features as F
from scipy import ndimage
from multiprocessing import Pool
feats = pickle.load(open(sys.argv[1], "rb")); FINE = pickle.load(open(sys.argv[2], "rb"))
CAVS = I.make_cavities()
def ev(P):
    t, G, fs, T = F.tissue_with_features(P, CAVS, feats)
    C = np.minimum.reduce(list(G.values())); C2 = H.smax(C, -T, F.FEAT_K); C2 = H.smax(C2, -F.feature_field(P, FINE), 0.5); t = np.maximum(fs, -C2)
    names = list(G); D = np.stack([G[g] for g in names], 1)
    return t.astype(np.float32), fs.astype(np.float32), D.argmin(1).astype(np.int8), names
out = {}
# ---------------- wall thickness along short-axis rays
us = [15, 25, 35, 45, 55, 65]; ths = np.arange(0, 360, 5); rh = np.arange(0, 60, 0.1)
U, TH, R = np.meshgrid(us, ths, rh, indexing="ij")
P = H.from_local(U.ravel().astype(float), R.ravel(), np.radians(TH.ravel()))
with Pool(4) as pool:
    res = pool.map(ev, np.array_split(P, 16))
t = np.concatenate([r[0] for r in res]); fs = np.concatenate([r[1] for r in res]); lab = np.concatenate([r[2] for r in res]); names = res[0][3]
sh = U.shape; t = t.reshape(sh); fs = fs.reshape(sh); lab = lab.reshape(sh)
iLV, iRV = names.index("LV"), names.index("RV")
W = {"LV_free": [], "IVS": [], "RV_free": []}
for a, u in enumerate(us):
    for b, th in enumerate(ths):
        tt, ff, ll = t[a, b], fs[a, b], lab[a, b]
        st = np.where(ff > 0, 3, np.where(tt < 0, 0, np.where(ll == iLV, 1, np.where(ll == iRV, 2, 4))))  # 0 tissue 1 LV 2 RV 3 out 4 other blood
        if st[0] != 1: continue
        ext = np.argmax(st == 3)
        if ext == 0: continue
        lastLV = np.where(st[:ext] == 1)[0].max()
        rv = np.where(st[lastLV:ext] == 2)[0]
        def lastrun(i1):
            j = i1 - 1; n = 0
            while j >= 0 and st[j] == 0: n += 1; j -= 1
            return n * 0.1
        if len(rv):
            fr = lastLV + rv[0]
            W["IVS"].append((u, th, round((fr - lastLV - 1) * 0.1, 1)))
            W["RV_free"].append((u, th, round(lastrun(ext), 1)))
        elif (st[lastLV:ext] == 4).any():
            continue
        else:
            W["LV_free"].append((u, th, round(lastrun(ext), 1)))
for k, v in W.items():
    a = np.array([x[2] for x in v])
    out[k] = {"n_rays": len(v), "median_mm": float(np.median(a)), "p10": float(np.percentile(a, 10)), "p90": float(np.percentile(a, 90)), "min": float(a.min()), "max": float(a.max()),
              "by_level_median": {str(u): float(np.median([x[2] for x in v if x[0] == u])) for u in us if any(x[0] == u for x in v)}}
    print(k, out[k], flush=True)
# ---------------- blood-space connectivity on a 0.8 mm grid, features included
res_ = 0.8
lo, hi = np.array(H.BOUNDS[0], float), np.array(H.BOUNDS[1], float)
xs = [np.arange(lo[i], hi[i] + res_, res_) for i in range(3)]
X, Y, Z = np.meshgrid(*xs, indexing="ij"); sh = X.shape
G3 = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1).astype(np.float32)
t0 = time.time()
with Pool(4) as pool:
    res = pool.map(ev, np.array_split(G3, 64))
t = np.concatenate([r[0] for r in res]).reshape(sh); fs = np.concatenate([r[1] for r in res]).reshape(sh); lab = np.concatenate([r[2] for r in res]).reshape(sh)
print("grid", round(time.time() - t0), "s", flush=True)
blood = (fs < 0) & (t >= 0)
cc, nc = ndimage.label(blood)
sizes = ndimage.sum(np.ones_like(cc), cc, range(1, nc + 1)) * res_ ** 3 / 1000
comps = []
for k in np.argsort(-sizes)[:6]:
    m = cc == k + 1
    comps.append({"ml": round(float(sizes[k]), 2), "groups": sorted(set(names[i] for i in np.unique(lab[m])))})
out["blood_components"] = {"count": int(nc), "largest": comps, "n_under_0.05ml": int((sizes < 0.05).sum())}
out["blood_volume_ml_by_group"] = {g: round(float((blood & (lab == i)).sum() * res_ ** 3 / 1000), 1) for i, g in enumerate(names)}
out["tissue_ml_grid"] = round(float(((fs < 0) & (t < 0)).sum() * res_ ** 3 / 1000), 1)
print(json.dumps(out["blood_components"]), out["blood_volume_ml_by_group"], out["tissue_ml_grid"], flush=True)
np.savez_compressed(sys.argv[3], t=t, fs=fs, lab=lab, names=np.array(names), lo=lo, res=res_)
json.dump(out, open("/mnt/project-files/AMS_Anatomy/001_Heart/12_Validation/AMS_Heart_v005_measurements.json", "w"), indent=1)
