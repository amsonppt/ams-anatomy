"""Build the LOD0 master geometry: heart surface (incl. great vessels) and epicardial fat, via marching cubes.
Usage: python ams_heart_build_master.py <res_mm> <paths.pkl> <out_prefix>
"""
import sys, time, pickle, numpy as np
from skimage.measure import marching_cubes
import ams_heart_field as H

res = float(sys.argv[1]); paths = pickle.load(open(sys.argv[2], "rb")); out = sys.argv[3]
t0 = time.time()
f, (xs, ys, zs) = H.field_grid(res)
print("heart field", round(time.time() - t0, 1), "s", flush=True)
v, fc, _, _ = marching_cubes(f, 0.0, spacing=(res,) * 3, allow_degenerate=False)
v += np.array([xs[0], ys[0], zs[0]])
np.savez(out + "_heart.npz", v=v.astype(np.float32), f=fc.astype(np.int32))
print("heart mesh", v.shape, fc.shape, round(time.time() - t0, 1), "s", flush=True)

# --- epicardial fat: lobulated tubes along grooves, clipped to the outside of the heart
fat = np.full(f.shape, 1e3, np.float32)
lo = np.array([xs[0], ys[0], zs[0]])
NZ = H.ValueNoise(77)
for name, (P, (r0, r1)) in paths["fat"].items():
    P = np.asarray(P, float)
    if len(P) < 3:
        continue
    tb = H.Tube(name, "fat", P[:: max(1, len(P) // 40)], np.linspace(r0, r1, 8), k=0, step=1.0)
    b0, b1 = tb.bbox()
    i0 = np.clip(((b0 - 4 - lo) / res).astype(int), 0, np.array(f.shape) - 1)
    i1 = np.clip(((b1 + 4 - lo) / res).astype(int) + 2, 0, np.array(f.shape))
    s = tuple(slice(a, b) for a, b in zip(i0, i1))
    X, Y, Z = np.meshgrid(xs[s[0]], ys[s[1]], zs[s[2]], indexing="ij")
    Q = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
    d = tb.sdf(Q).reshape(X.shape)
    fat[s] = H.smin(fat[s], d, 2.5)
    print("  fat +", name, flush=True)
band = np.abs(fat) < 3.5
idx = np.nonzero(band)
Q = np.stack([xs[idx[0]], ys[idx[1]], zs[idx[2]]], 1)
lump = 1.1 * NZ.fbm(Q, 5.5, 3) + 0.35 * NZ(Q * 1.7 + 5, 1.6)
fat[idx] -= lump.astype(np.float32)
fat = np.maximum(fat, -f - 0.45)   # keep fat on/just under the epicardial surface
v2, f2, _, _ = marching_cubes(fat, 0.0, spacing=(res,) * 3, allow_degenerate=False)
v2 += lo
np.savez(out + "_fat.npz", v=v2.astype(np.float32), f=f2.astype(np.int32))
print("fat mesh", v2.shape, f2.shape, round(time.time() - t0, 1), "s", flush=True)
