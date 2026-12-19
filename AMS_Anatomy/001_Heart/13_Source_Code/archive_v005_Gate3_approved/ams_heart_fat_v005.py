"""v005 epicardial adipose tissue: thicker groove fat, fat along the proximal branches, rounded lobules.

Changes from v004 (user reference sheets, 2026-12-16):
  * atrioventricular and interventricular groove fat thicker (AV 7-8 mm, IV 6 mm at the base tapering to 2 mm);
  * new fat along the proximal diagonals, obtuse marginals, right marginal, PDA and the larger veins, and a band on
    the atrial side of the right AV groove;
  * lobulation from a jittered-cell (Worley F1) pattern, about 2.6 mm lobules, so the fat reads as rounded lobules;
  * a height cap near the main coronary vessels, so they sit in a shallow fat bed and stay partly visible, instead of
    being buried. Fat never enters the myocardium (clipped 0.45 mm outside the external surface).

Usage: python ams_heart_fat_v005.py <res_mm> <paths_v005.pkl> <out_prefix>    -> <out_prefix>_fat.npz
"""
import sys, time, pickle
import numpy as np
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes
import ams_heart_field as H

res = float(sys.argv[1]); d = pickle.load(open(sys.argv[2], "rb")); out = sys.argv[3]
paths, fat_paths = d["paths"], dict(d["fat"])
t0 = time.time()

# --- fat path set
RADII = {"AV_groove_right": (8.0, 7.2), "AV_groove_left": (7.4, 6.2), "AV_groove_post": (7.2, 6.8),
         "AIV_groove": (6.6, 2.0), "PIV_groove": (6.0, 1.8), "Acute_margin": (4.6, 1.4), "Root_ring": (7.0, 6.2)}
FAT_SCALE = 1.2      # v005b: first v005 fat read too thin against the user's sheet (13.7 ml)
for k, rr in RADII.items():
    fat_paths[k] = (fat_paths[k][0], (rr[0] * FAT_SCALE, rr[1] * FAT_SCALE))


def prox(name, frac, r0, r1):
    q = paths[name]
    S = q["surf"]
    n = max(3, int(len(S) * frac))
    fat_paths["Along_" + name] = (S[:n], (r0 * FAT_SCALE, r1 * FAT_SCALE))


for nm, fr, r0, r1 in [("Diagonal_Branch_D1", 0.55, 4.2, 1.4), ("Diagonal_Branch_D2", 0.45, 3.6, 1.2),
                       ("Obtuse_Marginal_OM1", 0.6, 4.6, 1.5), ("Obtuse_Marginal_OM2", 0.5, 4.0, 1.3),
                       ("Obtuse_Marginal_OM3", 0.4, 3.4, 1.2), ("Right_Marginal_Artery", 0.7, 4.4, 1.4),
                       ("Posterior_Descending_Artery", 0.8, 4.8, 1.6), ("Posterolateral_Branch", 0.6, 4.0, 1.4),
                       ("Left_Marginal_Vein", 0.55, 4.0, 1.3), ("Posterior_Vein_of_LV", 0.55, 4.2, 1.4),
                       ("Middle_Cardiac_Vein", 0.9, 4.6, 2.0), ("Conus_Branch", 0.8, 3.0, 1.4),
                       ("RV_Branch_of_RCA_1", 0.45, 3.4, 1.2), ("RV_Branch_of_RCA_2", 0.45, 3.4, 1.2)]:
    if nm in paths:
        prox(nm, fr, r0, r1)
# atrial side of the right AV groove (fat over the base of the right atrium)
S = fat_paths["AV_groove_right"][0]
u, rho, th = H.to_local(np.asarray(S, float))
fat_paths["RA_base_band"] = (H.project_to_surface(H.from_local(u - 4.5, rho + 1.5, th), 3), (5.0, 4.2))

# --- grid and external field
f_ext, (xs, ys, zs) = H.field_grid(res)
print("external field", f_ext.shape, round(time.time() - t0, 1), "s", flush=True)
lo = np.array([xs[0], ys[0], zs[0]])
fat = np.full(f_ext.shape, 1e3, np.float32)
# fat only exists in a shell around the epicardium: evaluate the tube fields there only (a full-bbox evaluation of the
# AV-groove rings at 0.3 mm took >8 min single-threaded)
shell = np.nonzero((f_ext > -1.5) & (f_ext < 13.0))
QS = np.stack([xs[shell[0]], ys[shell[1]], zs[shell[2]]], 1).astype(np.float32)
FS = np.full(len(QS), 1e3, np.float32)
print("shell points", len(QS), flush=True)
for name, (Pp, (r0, r1)) in fat_paths.items():
    Pp = np.asarray(Pp, float)
    if len(Pp) < 3:
        continue
    tb = H.Tube(name, "fat", Pp[:: max(1, len(Pp) // 50)], np.linspace(r0, r1, 10), k=0, step=0.8)
    b0, b1 = tb.bbox()
    m = np.nonzero(np.all((QS >= b0 - 4) & (QS <= b1 + 4), axis=1))[0]
    if len(m) == 0:
        continue
    dd = tb.sdf(QS[m])
    FS[m] = H.smin(FS[m], dd, 2.8)
fat[shell] = FS
print("fat tubes", len(fat_paths), round(time.time() - t0, 1), "s", flush=True)

# --- lobulation in the band around the fat surface
band = np.abs(fat) < 3.0
idx = np.nonzero(band)
Q = np.stack([xs[idx[0]], ys[idx[1]], zs[idx[2]]], 1).astype(np.float32)


def worley_f1(P, cell, seed):
    rng = np.random.default_rng(seed)
    J = rng.random((32, 32, 32, 3)).astype(np.float32)
    g = np.floor(P / cell).astype(np.int64)
    best = np.full(len(P), 1e9, np.float32)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                c = g + np.array([dx, dy, dz])
                fp = (c + J[c[:, 0] % 32, c[:, 1] % 32, c[:, 2] % 32]) * cell
                best = np.minimum(best, np.linalg.norm(P - fp, axis=1))
    return best


NZ = H.ValueNoise(77)
F1 = worley_f1(Q, 2.6, 5) / 2.6
F1b = worley_f1(Q * 1.0 + 11.0, 1.3, 9) / 1.3
lobe = 1.05 * (1 - np.clip(F1, 0, 1) ** 2) + 0.35 * (1 - np.clip(F1b, 0, 1) ** 2) + 0.35 * NZ.fbm(Q, 6.0, 2)
fat[idx] -= (lobe - 0.75).astype(np.float32)
print("lobules", len(Q), round(time.time() - t0, 1), "s", flush=True)

# --- height cap near the main (non-twig) coronary vessels: they sit in a shallow fat bed
main = [q for q in paths.values() if not q.get("twig") and not q.get("channel")]
VP = np.vstack([q["pts"] for q in main]); VR = np.concatenate([q["r"] for q in main])
kt = cKDTree(VP)
band2 = fat < 2.0
idx2 = np.nonzero(band2)
Q2 = np.stack([xs[idx2[0]], ys[idx2[1]], zs[idx2[2]]], 1)
dist, j = kt.query(Q2, k=1, distance_upper_bound=14.0)
ok = np.isfinite(dist)
h = f_ext[idx2]                                   # approx. height above the epicardium
r = VR[np.where(ok, j, 0)]
cap = 0.62 * r + 1.1 * np.maximum(dist - r, 0) + 0.15      # v005b: steeper bed walls, thicker fat beside the vessel
cap = np.where(ok, cap, 1e3)
fat[idx2] = np.maximum(fat[idx2], (h - cap).astype(np.float32))
# keep the vessels free of fat (0.2 mm clearance)
inner = np.nonzero(fat < 0.5)
QI = np.stack([xs[inner[0]], ys[inner[1]], zs[inner[2]]], 1).astype(np.float32)
FI = fat[inner]
for q in main:
    tb = H.Tube("v", "c", q["pts"][:: 2], q["r"][:: 2] + 0.2, k=0, step=0.4)
    b0, b1 = tb.bbox()
    m = np.nonzero(np.all((QI >= b0 - 1) & (QI <= b1 + 1), axis=1))[0]
    if len(m):
        FI[m] = np.maximum(FI[m], -tb.sdf(QI[m]))
    # v005b: open a slot from the vessel to the fat surface (outward, along the epicardial normal), so a vessel that
    # runs deep in a groove lies in a visible channel instead of a closed tunnel
    pp = q["pts"][:: 2]; rr_ = q["r"][:: 2]
    nn = H.surface_normal(pp)
    for kk in (1.3, 2.6, 4.0, 5.5):
        tb2 = H.Tube("s", "c", pp + nn * (kk * rr_)[:, None], rr_ * 0.85 + 0.15, k=0, step=0.4)
        b0, b1 = tb2.bbox()
        m = np.nonzero(np.all((QI >= b0 - 1) & (QI <= b1 + 1), axis=1))[0]
        if len(m):
            FI[m] = H.smax(FI[m], -tb2.sdf(QI[m]), 0.4)
fat[inner] = FI
fat = np.maximum(fat, -f_ext - 0.45)
print("vessel beds", round(time.time() - t0, 1), "s", flush=True)
v2, f2, _, _ = marching_cubes(fat, 0.0, spacing=(res,) * 3, allow_degenerate=False)
v2 += lo
np.savez(out + "_fat.npz", v=v2.astype(np.float32), f=f2.astype(np.int32))
vol = float((fat < 0).sum() * res ** 3 / 1000)
print("fat mesh", v2.shape, f2.shape, "volume ml", round(vol, 1), round(time.time() - t0, 1), "s", flush=True)
