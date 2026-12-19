"""v005 coronary and cardiac-vein network: denser epicardial branching (Stage 7 detail pass, user reference 2026-12-16).

Starts from the v004 paths (hollow main trees, septal perforators) and adds:
  * named branches: Diagonal D3, Obtuse marginal OM3, right-ventricular branches of the LAD and the RCA,
    the left marginal vein and the posterior vein of the left ventricle;
  * first-order and second-order epicardial twigs, grown on the ventricular surface in the (u, theta) frame.
    Each twig leaves its parent at 30-60 degrees, runs toward the apex with a gentle random meander, tapers, and
    stops on reaching the atrioventricular groove, the apex, or another vessel.
Twigs are modelled as solid vessels (no lumen): they are under about 1.9 mm in diameter. Every twig is generated
from a fixed seed, so the network is reproducible. Pattern stays right dominant.

Usage: python ams_heart_paths_v005.py <paths_v004b.pkl> <out_paths_v005.pkl>
"""
import sys, pickle
import numpy as np
from scipy.spatial import cKDTree
import ams_heart_field as H
import ams_heart_paths as PT

SEED = 20261216
L = H.L_LV
d = pickle.load(open(sys.argv[1], "rb"))
paths = d["paths"]
phis, ug = d["extra"]["phis"], d["extra"]["ug"]
rng = np.random.default_rng(SEED)


def groove_u(th):
    t = np.degrees(np.asarray(th, float))
    t = np.where(t < -80, t + 360, t)
    return np.interp(np.radians(t), phis, ug)


def rad(u, th):
    sc = np.ndim(u) == 0 and np.ndim(th) == 0
    u = np.atleast_1d(np.asarray(u, float)); th = np.atleast_1d(np.asarray(th, float)) * np.ones_like(u)
    r = np.maximum(PT.F_radius(np.clip(u, 0, L), th), 6.0)
    return float(r[0]) if sc else r


def approx3(u, th):
    u = np.atleast_1d(u); th = np.atleast_1d(th)
    return H.from_local(u, rad(u, th), th)


def finish(name, ut, r, kind, start_pt=None, frac=None):
    """(u, th) samples -> surface centreline, offset outward by frac * r. Optional exact start point (parent axis)."""
    u, th = ut[:, 0], ut[:, 1]
    S = PT.surf_ut(u, th, extra=8.0)
    S = PT.resample(PT.smooth_path(S, 2), 0.4)
    S = H.project_to_surface(S, iters=3)
    rr = np.interp(np.linspace(0, 1, len(S)), np.linspace(0, 1, len(r)), r)
    frac = (0.38 if kind == "artery" else 0.30) if frac is None else frac
    # where the twig crosses a vessel of the other kind, it dips beneath it into the subepicardium
    other = 1 if kind == "artery" else 0
    sel = [i for i, kk in enumerate(occ_kind) if kk[0] == other]
    fr = np.full(len(S), frac)
    if sel:
        X = np.vstack([occ_real[i] for i in sel]); R = np.concatenate([occ_r[i] for i in sel])
        dd, jj = cKDTree(X).query(S, k=1)
        cross = dd < rr + R[jj] + 0.5
        if cross.any():
            w = np.convolve(cross.astype(float), np.ones(9) / 9, mode="same")
            fr = frac + (-1.3 - frac) * np.clip(w * 2.2, 0, 1)
    P = S + H.surface_normal(S) * (rr * fr)[:, None]
    if start_pt is not None:
        # blend the first 2 mm toward the parent's axis so the twig grows out of the parent wall
        n = min(len(P) - 1, 5)
        w = np.linspace(1, 0, n + 1)[:, None] ** 1.5
        P[: n + 1] = w * start_pt[None] + (1 - w) * P[: n + 1]
    paths[name] = dict(pts=P, r=rr, kind=kind, surf=S, outer_from=0, outer_to=len(P),
                       r_lumen=np.zeros(len(P)), twig=True)
    return P, rr


# ---------------------------------------------------------------------------------------------- collision index
occ_pts, occ_r, occ_id, occ_kind, occ_real = [], [], [], [], []
OWNER = {}


def occupy(P, r, name):
    u, rho, th = H.to_local(np.asarray(P, float))
    occ_pts.append(approx3(u, th)); occ_r.append(np.asarray(r, float)); occ_real.append(np.asarray(P, float))
    OWNER.setdefault(name, len(OWNER)); occ_id.append(np.full(len(P), OWNER[name]))
    occ_kind.append(np.full(len(P), 0 if paths[name]["kind"] == "artery" else 1))


for k, q in paths.items():
    if q.get("channel"):
        continue
    occupy(q["pts"], q["r"], k)


def grow(u0, th0, a0, length, r0, r1, kind, tree, tree_r, parent, wander=0.10, pull=0.03, step=0.8):
    """Grow a twig in (u, arc) space. a = angle from +u (apexward), positive toward +theta."""
    pts = [(u0, th0)]; a = a0; u, th = u0, th0
    n = int(length / step)
    for i in range(n):
        a += rng.normal(0, wander)
        a -= pull * np.sign(a) * min(abs(a), 1.0)          # gentle pull toward the apex direction
        u2 = u + np.cos(a) * step
        th2 = th + np.sin(a) * step / rad(u, th)
        if u2 > L - 1.5:
            break
        if u2 < u and u2 < groove_u(th2) + 1.2:      # heading back up onto the atria
            break
        x = approx3(u2, th2)[0]
        rr = r0 + (r1 - r0) * (i + 1) / n
        if i * step > 1.5 and tree is not None:
            idx = tree.query_ball_point(x, rr + 2.5)
            hit = False
            for j in idx:
                if TID[j] == OWNER[parent] and i * step < 9.0:
                    continue                          # leaving the parent: ignore it for the first 9 mm
                if TKIND[j] != (0 if kind == "artery" else 1):
                    continue                          # arteries and veins may cross (the twig dips beneath)
                if np.linalg.norm(x - tree.data[j]) < rr + tree_r[j] + 0.6:
                    hit = True; break
            if hit:
                break
        u, th = u2, th2
        pts.append((u, th))
    return np.array(pts)


TID = TKIND = None


def rebuild_tree():
    global TID, TKIND
    X = np.vstack(occ_pts); R = np.concatenate(occ_r); TID = np.concatenate(occ_id); TKIND = np.concatenate(occ_kind)
    return cKDTree(X), R


def path_ut(P):
    u, rho, th = H.to_local(np.asarray(P, float))
    return u, np.unwrap(th)


# ---------------------------------------------------------------------------------------------- named branches
def named(name, parent, s_frac, side, length, r0, r1, kind, a_off=None):
    q = paths[parent]
    i = int(s_frac * (len(q["pts"]) - 1))
    u, th = path_ut(q["pts"])
    t_u, t_s = np.gradient(u)[i], np.gradient(th)[i] * rad(u[i], th[i])
    base = np.arctan2(t_s, t_u)
    a0 = base + side * np.radians(a_off if a_off is not None else 45)
    if np.cos(a0) < 0:
        a0 = base - side * np.radians(a_off if a_off is not None else 45)
    T, TR = rebuild_tree()
    ut = grow(u[i], th[i], a0, length, r0, r1, kind, T, TR, parent, wander=0.05, pull=0.02)
    if len(ut) < 4:
        print("named branch too short", name, len(ut)); return
    P, rr = finish(name, ut, np.linspace(r0, r1, len(ut)), kind, start_pt=q["pts"][i])
    paths[name]["twig"] = False
    occupy(P, rr, name)
    print(f"{name:36s} len={np.linalg.norm(np.diff(P, axis=0), axis=1).sum():5.1f} mm  r {r0}-{r1}")


named("Diagonal_Branch_D3", "Left_Anterior_Descending_Artery", 0.55, -1, 26, 0.85, 0.35, "artery", 40)
named("Obtuse_Marginal_OM3", "Left_Circumflex_Artery", 0.88, -1, 34, 0.85, 0.35, "artery", 70)
named("RV_Branch_of_LAD_1", "Left_Anterior_Descending_Artery", 0.24, +1, 22, 0.7, 0.32, "artery", 55)
named("RV_Branch_of_LAD_2", "Left_Anterior_Descending_Artery", 0.40, +1, 18, 0.6, 0.3, "artery", 50)
named("RV_Branch_of_RCA_1", "Right_Coronary_Artery", 0.33, +1, 30, 0.9, 0.35, "artery", 70)
named("RV_Branch_of_RCA_2", "Right_Coronary_Artery", 0.42, +1, 32, 0.85, 0.35, "artery", 70)
named("RV_Branch_of_RCA_3", "Right_Coronary_Artery", 0.50, +1, 34, 0.8, 0.32, "artery", 75)
named("RV_Branch_of_LAD_3", "Left_Anterior_Descending_Artery", 0.62, +1, 22, 0.55, 0.3, "artery", 55)
named("Anterior_Cardiac_Vein_3", "Right_Coronary_Artery", 0.38, +1, 36, 0.9, 0.4, "vein", 60)
named("Left_Marginal_Vein", "Great_Cardiac_Vein", 0.62, -1, 44, 1.3, 0.45, "vein", 75)
named("Posterior_Vein_of_LV", "Coronary_Sinus", 0.12, -1, 46, 1.4, 0.45, "vein", 80)

# ---------------------------------------------------------------------------------------------- epicardial twigs
PARENTS = [k for k, q in paths.items() if not q.get("channel") and k not in ("Left_Main_Coronary_Artery",)
           and q["r"].max() >= 0.6]
n1 = n2 = 0
first_order = []
for k in PARENTS:
    q = paths[k]
    kind = q["kind"]
    P = q["pts"]; r = q["r"]
    u, th = path_ut(P)
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    spacing = 4.6 if kind == "artery" else 6.0
    s = rng.uniform(3, spacing)
    side = 1 if rng.random() < 0.5 else -1
    while s < seg[-1] - 3:
        i = int(np.searchsorted(seg, s))
        s += spacing * rng.uniform(0.7, 1.35)
        side = -side if rng.random() < 0.75 else side
        if u[i] < groove_u(th[i]) - 4.5 or u[i] > L - 8 or rng.random() < 0.15:
            continue
        t_u, t_s = np.gradient(u)[i], np.gradient(th)[i] * rad(u[i], th[i])
        base = np.arctan2(t_s, t_u)
        a0 = base + side * np.radians(rng.uniform(32, 60))
        if np.cos(a0) < -0.2:                       # do not grow back toward the base
            a0 = base - side * np.radians(rng.uniform(32, 60))
            if np.cos(a0) < -0.2:
                continue
        pr = float(r[i])
        r0 = float(np.clip(0.62 * pr, 0.36, 0.95)); r1 = 0.30 if kind == "artery" else 0.34
        length = float(np.clip(rng.normal(12 + 10 * pr, 5), 8, 40))
        T, TR = rebuild_tree()
        ut = grow(u[i], th[i], a0, length, r0, r1, kind, T, TR, k)
        if len(ut) < 7:
            continue
        name = f"Twig_{'A' if kind == 'artery' else 'V'}1_{k[:18]}_{n1:03d}"
        Pt, rr = finish(name, ut, np.linspace(r0, r1, len(ut)), kind, start_pt=P[i])
        occupy(Pt, rr, name)
        first_order.append((name, kind))
        n1 += 1

second_order = []
for name, kind in first_order:
    q = paths[name]
    P = q["pts"]; r = q["r"]
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    if seg[-1] < 10:
        continue
    u, th = path_ut(P)
    for _ in range(rng.integers(1, 4)):
        sp = rng.uniform(0.3, 0.7) * seg[-1]
        i = int(np.searchsorted(seg, sp))
        t_u, t_s = np.gradient(u)[i], np.gradient(th)[i] * rad(u[i], th[i])
        base = np.arctan2(t_s, t_u)
        side = 1 if rng.random() < 0.5 else -1
        a0 = base + side * np.radians(rng.uniform(30, 55))
        if np.cos(a0) < -0.2:
            a0 = base - side * np.radians(rng.uniform(30, 55))
        r0 = float(max(0.32, 0.8 * r[i])); r1 = 0.28 if kind == "artery" else 0.31
        T, TR = rebuild_tree()
        ut = grow(u[i], th[i], a0, float(rng.uniform(6, 16)), r0, r1, kind, T, TR, name, wander=0.13)
        if len(ut) < 6:
            continue
        nm = f"Twig_{'A' if kind == 'artery' else 'V'}2_{n2:03d}"
        Pt, rr = finish(nm, ut, np.linspace(r0, r1, len(ut)), kind, start_pt=P[i])
        occupy(Pt, rr, nm)
        second_order.append((nm, kind))
        n2 += 1

# third order: short terminal twigs from the longer second-order twigs
n3 = 0
for name, kind in second_order:
    q = paths[name]; P = q["pts"]; r = q["r"]
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    if seg[-1] < 8 or rng.random() < 0.35:
        continue
    u, th = path_ut(P)
    i = int(np.searchsorted(seg, rng.uniform(0.35, 0.65) * seg[-1]))
    base = np.arctan2(np.gradient(th)[i] * rad(u[i], th[i]), np.gradient(u)[i])
    side = 1 if rng.random() < 0.5 else -1
    a0 = base + side * np.radians(rng.uniform(30, 55))
    if np.cos(a0) < -0.2:
        a0 = base - side * np.radians(rng.uniform(30, 55))
    T, TR = rebuild_tree()
    ut = grow(u[i], th[i], a0, float(rng.uniform(4, 9)), 0.30, 0.27, kind, T, TR, name, wander=0.15)
    if len(ut) < 5:
        continue
    nm = f"Twig_{'A' if kind == 'artery' else 'V'}3_{n3:03d}"
    Pt, rr = finish(nm, ut, np.linspace(0.30, 0.27, len(ut)), kind, start_pt=P[i])
    occupy(Pt, rr, nm)
    n3 += 1
print("third-order twigs", n3)

tot = {"artery": 0.0, "vein": 0.0}
for k, q in paths.items():
    if q.get("twig"):
        tot[q["kind"]] += float(np.linalg.norm(np.diff(q["pts"], axis=0), axis=1).sum())
print("first-order twigs", n1, "second-order twigs", n2, "twig length mm", {k: round(v) for k, v in tot.items()})
d["paths"] = paths
d["v005"] = dict(seed=SEED, n_first=n1, n_second=n2, twig_length_mm=tot)
pickle.dump(d, open(sys.argv[2], "wb"))
