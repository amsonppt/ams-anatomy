"""AMS Heart - Stage 12, step 1: the rest-pose blood domain as a voxel grid.

blood voxel  = outside the Heart_Tissue mesh (nearest-surface normal test on the approved mesh)
               AND inside one of the designed cavities/lumens (ams_heart_internal.cavity_parts < 0).
side label   = 'L' (LA, LV, aorta) or 'R' (RA, RV, pulmonary artery), from the nearest cavity group.
dist         = distance to the nearest blood-domain boundary (mm), from a Euclidean distance transform.
The valve leaflets are not part of the domain test (they are thin, separate meshes and move); the flow
animation checks them frame by frame instead.

usage: python ams_heart_blood_domain_v008.py <cache_dir> <out.npz> [voxel_mm=0.75]
"""
import sys, os, time
import numpy as np
from scipy.ndimage import distance_transform_edt, binary_opening

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ams_heart_internal as I

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
cache_dir, out = argv[0], argv[1]
VOX = float(argv[2]) if len(argv) > 2 else 0.75

import bpy  # noqa: F401  (gives mathutils)
from mathutils.bvhtree import BVHTree
from mathutils import Vector

t0 = time.time()
d = np.load(os.path.join(cache_dir, "AMS_HRT_Heart_Tissue_LOD0.npz"))
P, tri = d["P"].astype(np.float64), d["tri"]
lo, hi = P.min(0) - 2, P.max(0) + 2
print("tissue verts", len(P), "tris", len(tri), "bounds", lo.round(1), hi.round(1), flush=True)
bvh = BVHTree.FromPolygons(P.tolist(), tri.tolist(), all_triangles=True)
print("bvh", round(time.time() - t0), "s", flush=True)

xs = np.arange(lo[0], hi[0], VOX); ys = np.arange(lo[1], hi[1], VOX); zs = np.arange(lo[2], hi[2], VOX)
shape = (len(xs), len(ys), len(zs))
print("grid", shape, np.prod(shape), flush=True)
cavs = I.make_cavities()
GROUPS = ["RA", "RV", "PA", "LA", "LV", "AO"]
cav_ok = np.zeros(shape, bool)
grp = np.full(shape, -1, np.int8)
for i, x in enumerate(xs):
    Y, Z = np.meshgrid(ys, zs, indexing="ij")
    Q = np.stack([np.full(Y.size, x), Y.ravel(), Z.ravel()], 1).astype(np.float32)
    G, fs = I.cavity_parts(Q, cavs)
    allg = np.stack([G[g] if g in G else np.full(len(Q), 1e3, np.float32) for g in GROUPS], 1)
    m = allg.min(1)
    cav_ok[i] = (m < 0).reshape(Y.shape)
    grp[i] = np.where(m < 0, allg.argmin(1), -1).reshape(Y.shape)
    if i % 40 == 0:
        print("cavity slab", i, "/", len(xs), round(time.time() - t0), "s", flush=True)
print("cavity voxels", int(cav_ok.sum()), flush=True)

# outside-tissue test only where a cavity says blood could be
idx = np.argwhere(cav_ok)
outside = np.zeros(len(idx), bool)
gap = np.zeros(len(idx), np.float32)
for k, (i, j, l) in enumerate(idx):
    p = Vector((xs[i], ys[j], zs[l]))
    co, nrm, fi, dist = bvh.find_nearest(p)
    if co is None:
        outside[k] = True; gap[k] = 99
        continue
    outside[k] = (p - co).dot(nrm) > 0
    gap[k] = dist
    if k % 500000 == 0:
        print("tissue test", k, "/", len(idx), round(time.time() - t0), "s", flush=True)
blood = np.zeros(shape, bool)
ii = idx[outside]
blood[ii[:, 0], ii[:, 1], ii[:, 2]] = True
blood = binary_opening(blood, iterations=1)           # drop single-voxel slivers
dist = distance_transform_edt(blood) * VOX
side = np.full(shape, 0, np.int8)                       # 0 none, 1 right, 2 left
side[(grp >= 0) & (grp <= 2) & blood] = 1
side[(grp >= 3) & blood] = 2
np.savez_compressed(out, lo=lo, vox=VOX, shape=np.array(shape), blood=blood, dist=dist.astype(np.float16),
                    side=side, grp=grp)
print("blood voxels", int(blood.sum()), "volume ml", round(blood.sum() * VOX ** 3 / 1000, 1),
      "right ml", round((side == 1).sum() * VOX ** 3 / 1000, 1), "left ml", round((side == 2).sum() * VOX ** 3 / 1000, 1),
      "time", round(time.time() - t0), "s", flush=True)
