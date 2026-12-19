"""Trim v005 epicardial twigs that grew onto the great vessels (aortic root, aorta, pulmonary trunk and arteries,
caval and pulmonary veins). Small coronary twigs belong to the cardiac surface; on the great-vessel walls they read
as loose strands. Each twig is cut at its first point that lies on a great vessel; twigs shorter than 3 mm after the
cut, and twigs whose start no longer touches a kept vessel, are removed (repeated until stable).
Usage: python ams_heart_paths_v005_trim.py <paths_v005.pkl> <out.pkl>
"""
import sys, pickle, numpy as np
from scipy.spatial import cKDTree
import ams_heart_field as H

d = pickle.load(open(sys.argv[1], "rb")); P = d["paths"]
GVN = ("Aortic_Root", "Aorta", "Brachiocephalic_Trunk", "Left_Common_Carotid", "Left_Subclavian", "Pulmonary_Trunk",
       "Right_Pulmonary_Artery", "Left_Pulmonary_Artery", "Superior_Vena_Cava", "Inferior_Vena_Cava")
tw = [k for k, q in P.items() if q.get("twig")]
X = np.vstack([P[k]["pts"] for k in tw])
_, parts = H.field_points(X, return_parts=True)
pn = list(parts); D = np.stack([parts[n] for n in pn], 1); sid = D.argmin(1)
gv = np.array([(n in GVN or "Pulmonary_Vein" in n) for n in pn])[sid]
o = 0; cut = 0; removed = []
for k in tw:
    q = P[k]; n = len(q["pts"]); b = gv[o:o + n]; o += n
    if b.any():
        i = int(np.argmax(b))
        L = np.linalg.norm(np.diff(q["pts"][:max(i, 1)], axis=0), axis=1).sum() if i > 1 else 0.0
        if L < 3.0:
            removed.append(k); continue
        for key in ("pts", "r", "r_lumen", "surf"):
            if key in q and hasattr(q[key], "__len__") and len(q[key]) == n:
                q[key] = q[key][:i]
        if "outer_to" in q:
            q["outer_to"] = min(q["outer_to"], i)
        cut += 1
for k in removed:
    del P[k]
# drop twigs left without a parent vessel at their start
while True:
    keys = list(P)
    allp = np.vstack([P[k]["pts"] for k in keys]); own = np.concatenate([[i] * len(P[k]["pts"]) for i, k in enumerate(keys)])
    kt = cKDTree(allp); drop = []
    for i, k in enumerate(keys):
        q = P[k]
        if not q.get("twig"):
            continue
        idx = kt.query_ball_point(q["pts"][0], float(q["r"][0]) + 1.2)
        if not any(own[j] != i for j in idx):
            drop.append(k)
    if not drop:
        break
    for k in drop:
        del P[k]
    removed += drop
print("twigs cut", cut, "removed", len(removed), "kept twigs", sum(1 for q in P.values() if q.get("twig")))
pickle.dump(d, open(sys.argv[2], "wb"))
