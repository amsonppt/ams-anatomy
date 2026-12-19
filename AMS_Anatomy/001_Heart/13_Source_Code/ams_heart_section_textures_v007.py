"""v007 (Gate 4 rework, muscle detail): same model as ams_heart_section_textures.py, for the beating four-chamber
section only, with muscle bundles (fascicles) separated by thin connective-tissue septa, stronger fibre contrast and a
deeper muscle red. Writes SEC_Four_Chamber_v007_rest.png (rest pose); ams_heart_section_warp_v007.py then moves it
with the wall for every frame. The Gate 2/3 textures are not changed.

Bake the cut-surface texture for each section plane (myocardial fibre architecture approximation).

For every pixel of a plane that lies in tissue:
  depth  = transmural position 0 (endocardium) .. 1 (epicardium) = Cend / (Cend + Cepi)
  ventricles: helix angle runs from +60 deg (endocardium) to -60 deg (epicardium) around the LV long axis
              (circumferential at mid-wall), the classic helical arrangement; fibres = cos(a) e_circ + sin(a) e_long
  atria, vessel walls: fibres parallel to the wall in the section (concentric/lamellar look)
The fibre direction projected into the plane drives a line-integral-convolution of fine noise, so in-plane
fibres read as streaks and fibres crossing the plane read as stippled dots. This is a model-based
visualisation (no diffusion-tensor data), documented as a procedural approximation.

Usage: python ams_heart_section_textures.py <features.pkl> <out_dir> [px_mm]
"""
import sys, os, json, pickle, numpy as np
from multiprocessing import Pool
from PIL import Image
from scipy.ndimage import gaussian_filter, map_coordinates
import ams_heart_field as H
import ams_heart_internal as I
import ams_heart_features as FT
import ams_heart_sections as S

FEATS = pickle.load(open(sys.argv[1], "rb"))
OUT = sys.argv[2]
PX = float(sys.argv[3]) if len(sys.argv) > 3 else 0.08
CAVS = I.make_cavities()


def bake(pl):
    half = pl["half"]
    n = int(round(2 * half / PX))
    s = (np.arange(n) + 0.5) * PX - half
    A, B = np.meshgrid(s, s[::-1], indexing="xy")           # row 0 = top (+ey)
    P = (pl["c"] + A.ravel()[:, None] * pl["ex"] + B.ravel()[:, None] * pl["ey"]).astype(np.float32)
    fext = H.field_points(P)
    inside = fext < 0.6
    Q = P[inside]
    f, G, fs, T = FT.tissue_with_features(Q, CAVS, FEATS)
    C = np.minimum.reduce(list(G.values()))
    C2 = H.smax(C, -T, FT.FEAT_K)                           # distance-like to the nearest cavity/endocardium
    cend = np.full(len(P), 30.0, np.float32); cepi = np.full(len(P), 0.0, np.float32)
    cend[inside] = np.maximum(C2, 0)
    cepi[inside] = np.maximum(-fext[inside], 0)
    depth = (cend / np.maximum(cend + cepi, 1e-3)).reshape(n, n)
    tissue = np.zeros(len(P), bool); tissue[inside] = f < 0
    tissue = tissue.reshape(n, n)
    # fibre direction
    u, rho, th = H.to_local(P)
    rad = (P - H.M) - np.outer(P @ H.E1 - H.M @ H.E1, H.E1)
    rad /= np.maximum(np.linalg.norm(rad, axis=1, keepdims=True), 1e-6)
    ecirc = np.cross(H.E1, rad)
    a = np.radians(60.0 - 120.0 * depth.ravel())
    fib = np.cos(a)[:, None] * ecirc + np.sin(a)[:, None] * H.E1
    fx, fy = fib @ pl["ex"], fib @ pl["ey"]
    # atria and vessel walls: wall-parallel in-plane direction from the depth gradient
    gy, gx = np.gradient(gaussian_filter(depth, 2.0))
    gx, gy = gx.ravel(), -gy.ravel()
    wx, wy = -gy, gx
    wn = np.maximum(np.hypot(wx, wy), 1e-9)
    vent = np.clip((u - 0.0) / 6.0, 0, 1) * (u < 84)
    fx = vent * fx + (1 - vent) * 0.9 * wx / wn
    fy = vent * fy + (1 - vent) * 0.9 * wy / wn
    kin = np.clip(np.hypot(fx, fy), 0, 1)
    dx, dy = fx / np.maximum(kin, 1e-6), fy / np.maximum(kin, 1e-6)
    # line integral convolution of fine noise
    rng = np.random.default_rng(3)
    noise = gaussian_filter(rng.standard_normal((n, n)), 0.9)
    Lpx = (0.25 + 2.6 * kin ** 2) / PX                       # streak half-length in pixels
    K = 14
    acc = np.zeros(n * n)
    jj, ii = np.meshgrid(np.arange(n), np.arange(n), indexing="xy")
    jj, ii = jj.ravel().astype(np.float32), ii.ravel().astype(np.float32)
    for k in range(-K, K + 1):
        t = k / K * Lpx
        acc += map_coordinates(noise, [ii - t * dy, jj + t * dx], order=1, mode="reflect") * (1 - abs(k) / (K + 1))
    acc = acc.reshape(n, n)
    acc = (acc - acc[tissue].mean()) / (acc[tissue].std() + 1e-6) if tissue.any() else acc
    # v007: fascicles. A coarse noise (~0.9 mm cells) smeared along the fibres by the same line integral; its zero
    # crossings become thin septa between bundles (perimysium), its sign gives bundle-to-bundle shade
    coarse = gaussian_filter(np.random.default_rng(7).standard_normal((n, n)), 0.45 / PX)
    acc2 = np.zeros(n * n)
    Lp2 = 2.6 / PX                                         # long smear: bundles stretched along the fibres
    for k in range(-K, K + 1):
        t = k / K * Lp2
        acc2 += map_coordinates(coarse, [ii - t * dy, jj + t * dx], order=1, mode="reflect") * (1 - abs(k) / (K + 1))
    acc2 = acc2.reshape(n, n)
    acc2 /= (acc2[tissue].std() + 1e-9) if tissue.any() else 1.0
    septa = np.exp(-(acc2 / 0.07) ** 2)                      # thin lines where the bundle field crosses zero
    bundle = np.tanh(acc2 / 0.8)
    # colour
    base = np.array([0.36, 0.065, 0.055])
    col = np.ones((n, n, 3)) * base
    mod = (1.0 + 0.19 * np.tanh(acc / 1.2)) * (1.0 + 0.07 * bundle)
    col *= mod[..., None]
    col = col * (1 - 0.22 * septa[..., None]) + 0.22 * septa[..., None] * np.array([0.50, 0.20, 0.17])
    endo = np.clip(1 - depth / 0.025, 0, 1)[..., None]       # v007: thinner, softer lining band
    col = col * (1 - 0.30 * endo) + 0.30 * endo * np.array([0.62, 0.26, 0.22])
    epi = np.clip((depth - 0.975) / 0.025, 0, 1)[..., None]
    col = col * (1 - 0.35 * epi) + 0.35 * epi * np.array([0.55, 0.30, 0.20])
    atr = (1 - vent.reshape(n, n))[..., None]
    col = col * (1 - 0.25 * atr) + 0.25 * atr * np.array([0.34, 0.075, 0.08])
    col[~tissue] = base * 0.92
    img = (np.clip(col, 0, 1) ** (1 / 2.2) * 255).astype(np.uint8)
    os.makedirs(OUT, exist_ok=True)
    fn = os.path.join(OUT, f"SEC_{pl['name']}_v007_rest.png")
    Image.fromarray(img).save(fn)
    np.savez_compressed(fn[:-4] + '_mask.npz', tissue=tissue)
    return pl["name"], n, float(tissue.mean())


if __name__ == "__main__":
    pls = [p for p in S.planes() if p["name"] == "Four_Chamber"]
    for p in pls:
        print("baked", bake(p), flush=True)
