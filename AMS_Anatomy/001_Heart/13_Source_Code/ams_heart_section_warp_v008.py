"""AMS Heart v008: same as ams_heart_section_warp_v007.py, but uses every frame of the clock file (144 for the 3x slow-motion beat).
AMS Heart v007 (Gate 4 rework): make the four-chamber cut texture move with the beating wall.

Why: in v006 the cut-surface texture was fixed to the (still) section cutter, so the fibre streaks and the pale
endocardial / epicardial outline strokes stayed put while the walls moved through them. On the thin left-atrial wall
this read as flickering, pixelated lines (the user's Gate 4 note).

What it does, for each of the 48 frames of one beat:
  * displacement of the tissue at frame f:  d_f(R) = sum_m clock_m(f) * F_m(R)   (same fields and clock as the
    shape keys, so the texture follows the geometry exactly up to interpolation),
  * for every point X of the cut plane (coarse grid, then upsampled) find the rest point R with R + d_f(R) = X
    (nearest-vertex inverse, then fixed-point refinement R <- X - d_f(R)),
  * project R onto the plane, look the colour up in the rest-pose bake (SEC_Four_Chamber_v007_rest.png); if the
    projection falls just outside the baked tissue (out-of-plane motion) the nearest tissue pixel is used.
Writes SEC_Four_Chamber_v007_0001.png ... _0048.png, used as a cyclic image sequence by the section scene.

usage: python ams_heart_section_warp_v007.py <cache.npz> <fields.npz> <clock_frames.json> <rest.png> <rest_mask.npz>
                                             <section_planes.json> <out_dir> [step_px=6]
"""
import sys, os, json, numpy as np
from PIL import Image
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates, distance_transform_edt, gaussian_filter

cache_fp, fields_fp, clock_fp, rest_fp, mask_fp, planes_fp, out_dir = sys.argv[1:8]
STEP = int(sys.argv[8]) if len(sys.argv) > 8 else 6
MODES = ["contract", "twist", "atrial", "pulse"]
K = 8                       # neighbours for inverse-distance weighting
NEAR_MM = 2.5               # beyond this from any tissue vertex the displacement fades to zero

P = np.load(cache_fp)["P"].astype(np.float64)              # rest positions, mm (world)
F = np.load(fields_fp)
clock = json.load(open(clock_fp))["frames"]
meta = json.load(open(planes_fp))
px = meta["px_mm"]; pl = meta["planes"]["Four_Chamber"]
c, ex, ey, nn = (np.array(pl[k], float) for k in ("c", "ex", "ey", "n"))
half = pl["half"]
rest = np.asarray(Image.open(rest_fp).convert("RGB")).astype(np.float32)
tissue = np.load(mask_fp)["tissue"]
N = rest.shape[0]
assert N == int(round(2 * half / px)), (N, half, px)

# nearest tissue pixel for every pixel (used when a projected rest point lands in a cavity)
_, (ni, nj) = distance_transform_edt(~tissue, return_indices=True)

# vertices that can reach the plane during the beat
rel = P - c
dn = rel @ nn
win = (np.abs(dn) < 22) & (np.abs(rel @ ex) < half + 15) & (np.abs(rel @ ey) < half + 15)
idx = np.where(win)[0]
Pr = P[idx]
D = {m: F[m][idx].astype(np.float64) for m in MODES if m in F.files}
print("vertices near the plane:", len(idx), flush=True)
rest_tree = cKDTree(Pr)

# plane grid (pixel centres of the bake), coarse
kpx = np.arange(STEP // 2, N, STEP)                         # coarse samples at these full-res pixel indices
sg = kpx
a_of = (kpx + 0.5) * px - half                              # column j  -> a
b_of = half - (kpx + 0.5) * px                              # row r     -> b (row 0 = top, +ey), as in the bake
A, B = np.meshgrid(a_of, b_of, indexing="xy")
X = c + A.ravel()[:, None] * ex + B.ravel()[:, None] * ey


def idw(tree, pts, vals, q):
    dist, j = tree.query(q, k=K, workers=4)
    w = 1.0 / np.maximum(dist, 0.05) ** 2
    v = (vals[j] * w[..., None]).sum(1) / w.sum(1)[:, None]
    return v, dist[:, 0]


os.makedirs(out_dir, exist_ok=True)
report = []
ii_full, jj_full = np.mgrid[0:N, 0:N].astype(np.float32)
for fr in clock:
    f = fr["frame"]
    d = sum(fr[m] * D[m] for m in D)                          # mm, rest-indexed
    deformed_tree = cKDTree(Pr + d)
    d0, dmin = idw(deformed_tree, None, d, X)
    fade = np.exp(-(np.maximum(dmin - NEAR_MM, 0) / 1.5) ** 2)[:, None]
    R = X - d0 * fade
    for _ in range(3):                                        # fixed point: R = X - d(R)
        dR, _d = idw(rest_tree, None, d, R)
        R = X - dR * fade
    ra = (R - c) @ ex; rb = (R - c) @ ey
    # rest bake pixel coordinates (col from a, row from b with row 0 at +half)
    col = (ra + half) / px - 0.5
    row = (half - rb) / px - 0.5
    g = len(sg)
    col = gaussian_filter(col.reshape(g, g), 0.6); row = gaussian_filter(row.reshape(g, g), 0.6)
    # upsample the coarse map to full resolution (coarse sample k sits at full pixel STEP//2 + k*STEP)
    cc = (jj_full - STEP // 2) / STEP; rr = (ii_full - STEP // 2) / STEP
    colF = map_coordinates(col, [rr, cc], order=1, mode="nearest")
    rowF = map_coordinates(row, [rr, cc], order=1, mode="nearest")
    # land on tissue: if the looked-up pixel is not tissue but the output pixel will show tissue, snap to nearest
    ri = np.clip(np.rint(rowF).astype(int), 0, N - 1); ci = np.clip(np.rint(colF).astype(int), 0, N - 1)
    off = ~tissue[ri, ci]
    snapped = off & (np.hypot(ni[ri, ci] - rowF, nj[ri, ci] - colF) < 25)      # within 2.5 mm
    rowF = np.where(snapped, ni[ri, ci], rowF); colF = np.where(snapped, nj[ri, ci], colF)
    out = np.stack([map_coordinates(rest[..., k], [rowF, colF], order=1, mode="nearest") for k in range(3)], -1)
    fn = os.path.join(out_dir, f"SEC_Four_Chamber_v007_{f:04d}.png")
    Image.fromarray(np.clip(out, 0, 255).astype(np.uint8)).save(fn)
    shift = np.hypot(col - kpx[None, :], row - kpx[:, None]) * px
    report.append({"frame": f, "max_shift_mm": float(shift.max()), "mean_shift_tissue_mm": float(shift[shift > 0.05].mean()) if (shift > 0.05).any() else 0.0})
    print(report[-1], flush=True)
json.dump({"step_px": STEP, "k": K, "near_mm": NEAR_MM, "frames": report}, open(os.path.join(out_dir, "warp_report.json"), "w"), indent=1)
