"""Build the volumetric LOD0 geometry (Gate 2): myocardial tissue with hollow chambers, septa, vessel lumens and
muscular features, plus the epicardial fat, via marching cubes.

    tissue = max(external_field, -smax(cavities, -features))
The external field is the Gate 1 field (same noise and vessel cut ends); the cavity and feature fields are
evaluated only where the external field is inside the heart, in parallel.

Usage: python ams_heart_build_volumetric.py <res_mm> <paths.pkl> <features.pkl> <out_prefix>
Writes <out_prefix>_heart.npz (single tissue surface: epicardium + endocardium + vessel walls),
       <out_prefix>_fat.npz, <out_prefix>_grid_meta.npz
"""
import sys, time, pickle, numpy as np
from multiprocessing import Pool
from skimage.measure import marching_cubes
import ams_heart_field as H
import ams_heart_internal as I
import ams_heart_features as FT

res = float(sys.argv[1]); paths = pickle.load(open(sys.argv[2], "rb")); FEATS = pickle.load(open(sys.argv[3], "rb"))
out = sys.argv[4]
# v005: optional fine feature set (ams_heart_features_fine.py) united with a small fillet so sub-millimetre ridges survive
FINE = pickle.load(open(sys.argv[5], "rb")) if len(sys.argv) > 5 else []
FINE_K = 0.5
CAVS = I.make_cavities()


def work(P):
    f, G, fs, T = FT.tissue_with_features(P, CAVS, FEATS)
    names = list(G)
    D = np.stack([G[g] for g in names], 1)
    C = D.min(1)
    C2 = H.smax(C, -T, FT.FEAT_K)
    if FINE:
        Tf = FT.feature_field(P, FINE)
        C2 = H.smax(C2, -Tf, FINE_K)
    return (-C2).astype(np.float32), D.argmin(1).astype(np.int8)


if __name__ == "__main__":
    t0 = time.time()
    f_ext, (xs, ys, zs) = H.field_grid(res)
    print("external field", f_ext.shape, round(time.time() - t0, 1), "s", flush=True)
    inside = np.nonzero(f_ext < 0.05)
    P = np.stack([xs[inside[0]], ys[inside[1]], zs[inside[2]]], 1).astype(np.float32)
    print("points inside", len(P), flush=True)
    chunks = [P[a:a + 150000] for a in range(0, len(P), 150000)]
    with Pool(4) as pool:
        outs = pool.map(work, chunks, chunksize=1)
    negC = np.concatenate([o[0] for o in outs])
    lab = np.concatenate([o[1] for o in outs])
    print("cavities + features", round(time.time() - t0, 1), "s", flush=True)
    f = f_ext.copy()
    f[inside] = np.maximum(f_ext[inside], negC)
    # v004: channels in the myocardium for intramural vessels (septal perforators), radius = vessel radius + 0.08 mm
    lo0 = np.array([xs[0], ys[0], zs[0]])
    for name, q in paths["paths"].items():
        if not q.get("channel"):
            continue
        Pp = np.asarray(q["pts"], float); rr = np.asarray(q["r"], float) + 0.08
        sel = np.unique(np.r_[np.arange(0, len(Pp), 3), len(Pp) - 1])
        tb = H.Tube(name, "channel", Pp[sel], rr[sel], k=0, step=0.3)
        b0, b1 = tb.bbox()
        i0 = np.clip(((b0 - 2 - lo0) / res).astype(int), 0, np.array(f.shape) - 1)
        i1 = np.clip(((b1 + 2 - lo0) / res).astype(int) + 2, 0, np.array(f.shape))
        s_ = tuple(slice(a, b) for a, b in zip(i0, i1))
        X, Y, Z = np.meshgrid(xs[s_[0]], ys[s_[1]], zs[s_[2]], indexing="ij")
        d = tb.sdf(np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)).reshape(X.shape)
        f[s_] = np.maximum(f[s_], -d)
        print("channel", name, round(float((d < 0).sum() * res ** 3), 1), "mm3", flush=True)
    v, fc, _, _ = marching_cubes(f, 0.0, spacing=(res,) * 3, allow_degenerate=False)
    v += np.array([xs[0], ys[0], zs[0]])
    np.savez(out + "_heart.npz", v=v.astype(np.float32), f=fc.astype(np.int32))
    print("tissue mesh", v.shape, fc.shape, round(time.time() - t0, 1), "s", flush=True)
    vox = res ** 3 / 1000.0
    np.savez(out + "_grid_meta.npz", tissue_ml=float((f < 0).sum() * vox), solid_ml=float((f_ext < 0).sum() * vox))
    print("tissue volume ml", round(float((f < 0).sum() * vox), 1), "solid ml", round(float((f_ext < 0).sum() * vox), 1))

    # --- epicardial fat (as Gate 1, clipped against the external surface)
    fat = np.full(f.shape, 1e3, np.float32)
    lo = np.array([xs[0], ys[0], zs[0]])
    NZ = H.ValueNoise(77)
    for name, (Pp, (r0, r1)) in paths["fat"].items():
        Pp = np.asarray(Pp, float)
        if len(Pp) < 3:
            continue
        tb = H.Tube(name, "fat", Pp[:: max(1, len(Pp) // 40)], np.linspace(r0, r1, 8), k=0, step=1.0)
        b0, b1 = tb.bbox()
        i0 = np.clip(((b0 - 4 - lo) / res).astype(int), 0, np.array(f.shape) - 1)
        i1 = np.clip(((b1 + 4 - lo) / res).astype(int) + 2, 0, np.array(f.shape))
        s = tuple(slice(a, b) for a, b in zip(i0, i1))
        X, Y, Z = np.meshgrid(xs[s[0]], ys[s[1]], zs[s[2]], indexing="ij")
        Q = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
        d = tb.sdf(Q).reshape(X.shape)
        fat[s] = H.smin(fat[s], d, 2.5)
    band = np.abs(fat) < 3.5
    idx = np.nonzero(band)
    Q = np.stack([xs[idx[0]], ys[idx[1]], zs[idx[2]]], 1)
    lump = 1.1 * NZ.fbm(Q, 5.5, 3) + 0.35 * NZ(Q * 1.7 + 5, 1.6)
    fat[idx] -= lump.astype(np.float32)
    fat = np.maximum(fat, -f_ext - 0.45)
    v2, f2, _, _ = marching_cubes(fat, 0.0, spacing=(res,) * 3, allow_degenerate=False)
    v2 += lo
    np.savez(out + "_fat.npz", v=v2.astype(np.float32), f=f2.astype(np.int32))
    print("fat mesh", v2.shape, f2.shape, round(time.time() - t0, 1), "s", flush=True)
