"""Stage 7 (v004) coronary and cardiac-vein paths, derived from the approved v003 paths.

Changes from v003:
  * Left main and right coronary arteries start inside the aortic root: their lumen centreline now begins in the
    sinus of Valsalva, runs through the coronary ostium channel in the aortic wall and joins the epicardial path
    smoothly. The outer wall starts 1 mm inside the aortic wall (key 'outer_from'), so the ostium is covered.
  * The coronary sinus lumen continues through the coronary sinus ostium into the right atrium (key 'outer_to').
  * Four septal perforator arteries leave the LAD and run inside the interventricular septum (mid-wall).
    They also carve a matching channel in the myocardium (key 'channel').
Every vessel gets a lumen radius (key 'r_lumen', 0 where the vessel is too thin for a lumen).

Usage: python ams_heart_paths_v004.py <paths_v003.pkl> <paths_v004.pkl>
Units mm, LPS axes.
"""
import sys, pickle
import numpy as np
import ams_heart_field as H
import ams_heart_internal as I

LUMEN_RATIO = {"artery": 0.75, "vein": 0.82}
MIN_WALL = {"artery": 0.20, "vein": 0.16}
MIN_LUMEN_R = {"artery": 0.32, "vein": 0.45}


def resample(P, step=0.5):
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    s = np.concatenate([[0], np.cumsum(seg)])
    n = max(3, int(s[-1] / step))
    t = np.linspace(0, s[-1], n)
    return np.stack([np.interp(t, s, P[:, i]) for i in range(3)], 1), t, s


def smooth_head(P, n, it=6):
    P = P.copy()
    for _ in range(it):
        P[1:n] = 0.25 * P[0:n - 1] + 0.5 * P[1:n] + 0.25 * P[2:n + 1]
    return P


def lumen_radii(r, kind):
    rl = np.minimum(LUMEN_RATIO[kind] * r, r - MIN_WALL[kind])
    return np.where(rl >= MIN_LUMEN_R[kind], rl, 0.0)


def ostium_lines():
    C = I.make_cavities()
    out = {}
    for c in C:
        if "Ostium" in c.name:
            out[c.name] = np.asarray(c.t.pts, float)
    return out


def first_exit(P, sign=+1):
    """Index along P where the external field changes from inside (f<0) to outside (f>0)."""
    f = H.field_points(P.astype(np.float32)).astype(float)
    for i in range(1, len(f)):
        if f[i - 1] < 0 <= f[i]:
            return i
    return None


def join_ostium(path, ost, r_first, kind):
    """Prepend the ostium centreline (from inside the aortic lumen) to an artery path."""
    P = np.asarray(path["pts"], float)
    # drop artery points that lie behind the ostium end (within 1.5 mm of it)
    k = int(np.argmax(np.linalg.norm(P - ost[-1], axis=1) > 2.0))
    full = np.vstack([ost[:-1], P[k:]])
    full, t, _ = resample(H.catmull(full, 0.5), 0.4)
    nh = int(np.searchsorted(t, 9.0))
    full = smooth_head(full, max(nh, 3))
    r_old = np.asarray(path["r"], float)
    s_old = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])
    # radius: constant along the ostium, then the old taper by arc length from the old start
    i_ex = first_exit(full)
    s_new = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(full, axis=0), axis=1))])
    s_rel = np.clip(s_new - s_new[i_ex], 0, None)
    r = np.interp(s_rel, s_old, r_old)
    outer_from = int(np.searchsorted(s_new, s_new[i_ex] - 1.0))
    return full, r, outer_from, i_ex


def perforators(lad):
    """Septal perforators: from the LAD into the mid-wall of the interventricular septum."""
    out = {}
    L = H.L_LV
    for i, (u0, du, dth, r0) in enumerate([(13, 10, 38, 1.0), (23, 11, 46, 0.9), (34, 10, 42, 0.8), (46, 9, 34, 0.65)]):
        ant = H.groove_angles(np.array([u0]))[0][0]
        S = H.from_local(np.array([u0]), np.array([0.0]), np.array([ant]))[0]
        # nearest LAD centreline point to the groove at this level
        j = int(np.argmin(np.linalg.norm(lad - S, axis=1) + 0 * lad[:, 0]))
        # use the actual groove point on the LAD
        u_l, rho_l, th_l = [a[0] for a in H.to_local(lad[j:j + 1])]
        n = 14
        uu = np.linspace(u_l, u_l + du, n)
        th = th_l + np.radians(np.r_[2.0, np.linspace(6.0, dth, n - 1)])
        Rs = H.lv_profile(uu) * I.local_r_ell(uu, th)
        rho = Rs - 6.0
        rho[0] = Rs[0] - 1.5
        pts = H.from_local(uu, rho, th)
        P = np.vstack([lad[j], pts])
        P, t, _ = resample(H.catmull(P, 0.5), 0.4)
        r = np.interp(t, [0, 1.5, t[-1]], [r0, r0 * 0.9, 0.32])
        out[f"Septal_Perforator_S{i + 1}"] = (P, r)
    return out


def main(src, dst):
    D = pickle.load(open(src, "rb"))
    paths = D["paths"]
    ost = ostium_lines()
    new = {}
    for name, p in paths.items():
        q = dict(p)
        q["pts"] = np.asarray(p["pts"], float)
        q["r"] = np.asarray(p["r"], float)
        q["outer_from"], q["outer_to"] = 0, len(q["pts"])
        new[name] = q
    report = {}
    for name, on in (("Left_Main_Coronary_Artery", "Left_Coronary_Ostium_Lumen"),
                     ("Right_Coronary_Artery", "Right_Coronary_Ostium_Lumen")):
        full, r, of, iex = join_ostium(new[name], ost[on], new[name]["r"][0], "artery")
        new[name].update(pts=full, r=r, outer_from=of, outer_to=len(full))
        report[name] = dict(n=len(full), outer_from=of, exit=iex, start=full[0].round(2).tolist())
    # coronary sinus begins where the great cardiac vein ends (continuous vein, radius grows over ~12 mm)
    cs = new["Coronary_Sinus"]
    g = new["Great_Cardiac_Vein"]
    P0 = np.asarray(cs["pts"], float)
    k0 = int(np.argmax(np.linalg.norm(P0 - g["pts"][-1], axis=1) > 3.0))
    Pj = np.vstack([g["pts"][-4:], P0[k0:]])
    Pj, tj, _ = resample(H.catmull(Pj, 0.5), 0.4)
    Pj = smooth_head(Pj, max(int(np.searchsorted(tj, 10.0)), 3))
    rj = np.interp(tj, [0, 12.0, tj[-1]], [g["r"][-1], cs["r"][min(k0 + 8, len(cs["r"]) - 1)], cs["r"][-1]])
    cs.update(pts=Pj, r=rj)
    report["Coronary_Sinus_join"] = dict(start=Pj[0].round(2).tolist(), gcv_end=g["pts"][-1].round(2).tolist())
    # coronary sinus: continue the lumen through its ostium into the right atrium
    o = ost["Coronary_Sinus_Ostium_Lumen"][::-1]          # from the CS end towards the RA
    P = np.asarray(cs["pts"], float)
    k = len(P) - int(np.argmax(np.linalg.norm(P[::-1] - o[0], axis=1) > 2.0))
    full = np.vstack([P[:k], o[1:]])
    full, t, _ = resample(H.catmull(full, 0.5), 0.4)
    nt = len(full) - int(np.searchsorted(t, t[-1] - 9.0))
    full = full[::-1]; full = smooth_head(full, max(nt, 3)); full = full[::-1]
    s_old = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])
    s_new = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(full, axis=0), axis=1))])
    r = np.interp(s_new, s_old, cs["r"])
    rev = first_exit(full[::-1])                         # RA lumen -> wall -> outside, counted from the RA end
    i_ex = len(full) - rev
    outer_to = int(np.searchsorted(s_new, s_new[i_ex] + 1.0))
    cs.update(pts=full, r=r, outer_from=0, outer_to=min(outer_to, len(full)))
    report["Coronary_Sinus"] = dict(n=len(full), outer_to=cs["outer_to"], exit=int(i_ex))
    # septal perforators
    lad = new["Left_Anterior_Descending_Artery"]["pts"]
    for name, (P, r) in perforators(lad).items():
        new[name] = dict(pts=P, r=r, kind="artery", surf=P, outer_from=0, outer_to=len(P), channel=True)
    for name, q in new.items():
        q["r_lumen"] = lumen_radii(q["r"], q["kind"])
        if name.startswith("Anterior_Cardiac_Vein"):
            q["r_lumen"] = np.zeros_like(q["r"])     # small veins draining straight into the RA: modelled solid
    D["paths"] = new
    D["v004"] = report
    pickle.dump(D, open(dst, "wb"))
    for k, v in report.items():
        print(k, v)
    for k, q in new.items():
        L = np.linalg.norm(np.diff(q["pts"], axis=0), axis=1).sum()
        lum = (q["r_lumen"] > 0).mean()
        print(f"{k:34s} {q['kind']:6s} len={L:6.1f} r={q['r'].max():.2f}-{q['r'].min():.2f} lumen {lum*100:4.0f}%")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
