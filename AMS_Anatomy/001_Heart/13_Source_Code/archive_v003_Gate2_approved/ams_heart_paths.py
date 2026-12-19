"""Coronary artery, cardiac vein and epicardial-fat paths, derived from the heart field itself.

Grooves are taken from the ventricular radial map (interventricular grooves) and from the crease between
the atrial and ventricular parts of the field (atrioventricular groove). Pattern: right-dominant.
Units mm, LPS axes. Output: dict name -> {'pts': (N,3) centreline, 'r': (N,) radius, 'kind': ...}
"""
import numpy as np
import ams_heart_field as H

ATRIA = ("Right_Atrium", "Right_Atrial_Appendage", "Left_Atrium", "Left_Atrial_Appendage")
VENT = ("Ventricles", "RV_Outflow_Tract")


def F_radius(u, th):
    return H._lookup(H.RAD_F, np.asarray(u, float), np.asarray(th, float))


def surf_ut(u, th, extra=6.0):
    """Surface point(s) of the heart along the short-axis ray (u, theta) - nearest to the ventricular map."""
    u = np.atleast_1d(np.asarray(u, float)); th = np.atleast_1d(np.asarray(th, float)) * np.ones_like(u)
    o = H.M[None, :] + u[:, None] * H.E1[None, :]
    d = np.cos(th)[:, None] * H.E2 + np.sin(th)[:, None] * H.E3
    rmax = F_radius(u, th) + extra
    hit = np.full(len(u), np.nan); prev = None
    for k in range(int(extra / 0.25) + 40):
        t = rmax - k * 0.25
        f = H.field_points(o + d * t[:, None]).astype(float)
        if prev is not None:
            m = np.isnan(hit) & (prev > 0) & (f <= 0)
            a = prev[m] / (prev[m] - f[m] + 1e-12)
            hit[m] = t[m] + 0.25 - a * 0.25
        prev = f
    hit = np.where(np.isnan(hit), F_radius(u, th), hit)
    return o + d * hit[:, None]


def smooth_path(P, it=3):
    P = P.copy()
    for _ in range(it):
        P[1:-1] = 0.25 * P[:-2] + 0.5 * P[1:-1] + 0.25 * P[2:]
    return P


def resample(P, step=0.6):
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    s = np.concatenate([[0], np.cumsum(seg)])
    n = max(3, int(s[-1] / step))
    t = np.linspace(0, s[-1], n)
    return np.stack([np.interp(t, s, P[:, i]) for i in range(3)], 1)


def av_groove(phis, u_lo=-12.0, u_hi=12.0):
    """For each short-axis angle phi, u of the crease between atria and ventricles on the surface."""
    us = np.arange(u_lo, u_hi, 0.5)
    out = np.full(len(phis), np.nan)
    for j, ph in enumerate(phis):
        P = surf_ut(us, np.full_like(us, ph), extra=14.0)
        _, parts = H.field_points(P, return_parts=True)
        da = np.min([parts[n] for n in ATRIA], 0)
        dv = np.min([parts[n] for n in VENT], 0)
        g = da - dv
        near = np.minimum(np.abs(da), np.abs(dv)) < 4.0
        sc = np.where((np.sign(g[:-1]) != np.sign(g[1:])) & near[:-1])[0]
        if len(sc):
            i = sc[-1]
            out[j] = us[i] + 0.5 * g[i] / (g[i] - g[i + 1] + 1e-9)
    return out


def interp_nan(y):
    y = y.copy(); x = np.arange(len(y)); m = ~np.isnan(y)
    y[~m] = np.interp(x[~m], x[m], y[m])
    return y


def offset_out(P, r, frac=0.55):
    n = H.surface_normal(P)
    return P + n * (np.asarray(r)[:, None] * frac)


def make_paths():
    paths = {}
    ant = lambda u: H.groove_angles(u)[0]
    post = lambda u: H.groove_angles(u)[1]
    L = H.L_LV
    # --- AV groove (coronary sulcus) as a function of phi, sampled all round
    phis = np.radians(np.arange(-80, 281, 5.0))
    ug = interp_nan(av_groove(phis))
    ug = np.convolve(np.pad(ug, 2, mode="edge"), np.ones(5) / 5, mode="valid")
    def groove_u(phi_deg):
        return np.interp(np.radians(phi_deg), phis, ug)

    def av_path(p0, p1, du=0.0, n=None):
        ph = np.linspace(p0, p1, n or int(abs(p1 - p0) / 1.5) + 2)
        return surf_ut(groove_u(ph) + du, np.radians(ph), extra=14.0)

    # --- interventricular grooves
    ua = np.arange(3.0, L - 3, 1.0)
    ant_pts = surf_ut(ua, ant(ua))
    up = np.arange(2.0, L - 14, 1.0)
    post_pts = surf_ut(up, post(up))
    apex = surf_ut(np.array([L - 0.5]), np.array([np.radians(40)]))

    def tube(name, P, r0, r1, kind, frac=None, smooth=3):
        frac = (0.42 if kind == "artery" else 0.32) if frac is None else frac
        P = resample(smooth_path(np.asarray(P, float), smooth))
        P = H.project_to_surface(P, iters=3)
        r = np.linspace(r0, r1, len(P))
        paths[name] = dict(pts=offset_out(P, r, frac), r=r, kind=kind, surf=P)

    # Aortic root landmarks (from the field definition)
    root_c = np.array([-13.0, -6.0, 37.0])
    # LEFT MAIN: left-posterior sinus -> behind pulmonary trunk -> bifurcation at top of anterior groove
    lad_top = ant_pts[0]
    lcx_start = av_path(-62, -62, n=1)[0]
    bif = 0.5 * (lad_top + lcx_start) + np.array([0, 0, 2.0])
    lm_o = root_c + 15.0 * H.nrm([0.85, 0.35, -0.1])
    lm = np.vstack([lm_o, 0.55 * lm_o + 0.45 * bif + np.array([0, 2, 1]), bif])
    tube("Left_Main_Coronary_Artery", H.project_to_surface(H.catmull(lm, 1.0), 2), 2.25, 2.15, "artery", frac=0.7, smooth=1)
    # LAD: anterior IV groove, wraps the apex onto the diaphragmatic surface
    ua2 = np.arange(L - 12.0, L - 2.0, 1.0)
    wrap = surf_ut(np.array([L - 6.0, L - 11.0]), np.array([np.radians(70), post(L - 11.0)]))
    lad = np.vstack([bif, ant_pts, apex, wrap])
    tube("Left_Anterior_Descending_Artery", lad, 1.85, 0.55, "artery")
    # LCx: left AV groove, from the bifurcation round to the posterior (non-dominant: ends before the crux)
    lcx = np.vstack([bif, av_path(-62, -150, du=0.3)])
    tube("Left_Circumflex_Artery", lcx, 1.7, 0.75, "artery")
    # Diagonals from LAD over the anterolateral LV wall
    for i, (u0, du, dth, r0) in enumerate([(18, 34, -55, 1.25), (38, 30, -45, 1.0)]):
        uu = np.linspace(u0, u0 + du, 20)
        tt = ant(uu) + np.radians(np.linspace(0, dth, 20)) * np.linspace(0.2, 1, 20) ** 0.7
        tube(f"Diagonal_Branch_D{i+1}", surf_ut(uu, tt), r0, 0.45, "artery")
    # Obtuse marginals from LCx down the left border
    for i, (ph0, th1, r0) in enumerate([(-95, -100, 1.2), (-125, -128, 1.0)]):
        u0 = groove_u(ph0)
        uu = np.linspace(u0 + 1, 55 - 10 * i, 22)
        tt = np.radians(np.linspace(ph0, th1, 22))
        tube(f"Obtuse_Marginal_OM{i+1}", surf_ut(uu, tt), r0, 0.45, "artery")
    # RCA: right sinus -> right AV groove -> crux; continues as PDA (right dominant)
    rca_o = root_c + 15.5 * H.nrm([-0.35, -0.9, -0.15])
    rca_av = av_path(22, 140)
    crux_u = groove_u(post(0.0) * 180 / np.pi)
    rca = np.vstack([rca_o, 0.5 * rca_o + 0.5 * rca_av[0] + np.array([-1, -3, 0]), rca_av])
    tube("Right_Coronary_Artery", rca, 1.95, 1.35, "artery")
    pda = np.vstack([rca_av[-1], surf_ut(np.arange(max(crux_u, 2) + 2, L - 16, 1.0), post(np.arange(max(crux_u, 2) + 2, L - 16, 1.0)) + np.radians(3))])
    tube("Posterior_Descending_Artery", pda, 1.3, 0.5, "artery")
    plb = np.vstack([av_path(140, 172), surf_ut(np.linspace(groove_u(172) + 3, 34, 14), np.radians(np.linspace(172, 180, 14)))])
    tube("Posterolateral_Branch", plb, 1.1, 0.5, "artery")
    rm_u0 = groove_u(92)
    uu = np.linspace(rm_u0 + 1, 60, 30)
    tube("Right_Marginal_Artery", surf_ut(uu, np.radians(np.linspace(92, 100, 30))), 1.15, 0.45, "artery")
    # Conus branch (small, onto the infundibulum)
    tube("Conus_Branch", np.vstack([rca[1], surf_ut(np.linspace(4, 12, 8), np.radians(np.linspace(-2, -22, 8)))]), 0.8, 0.4, "artery")
    # --- veins
    gcv_lad = surf_ut(ua[:-8], ant(ua[:-8]) - 4.2 / np.maximum(F_radius(ua[:-8], ant(ua[:-8])), 8))[::-1]
    gcv_av = av_path(-58, -175, du=-2.6)
    tube("Great_Cardiac_Vein", np.vstack([gcv_lad, gcv_av]), 1.3, 2.9, "vein")
    cs = av_path(-175, 128, du=-2.6) if False else av_path(185, 128, du=-2.8)
    cs_end = H.project_to_surface(np.array([[-27.0, 22.0, 3.0]]), 3)
    tube("Coronary_Sinus", np.vstack([cs, cs_end]), 4.0, 4.8, "vein", frac=0.35)
    mcv_u = np.arange(L - 18, max(crux_u, 2) + 1, -1.0)
    mcv = surf_ut(mcv_u, post(mcv_u) - 4.0 / np.maximum(F_radius(mcv_u, post(mcv_u)), 8))
    tube("Middle_Cardiac_Vein", np.vstack([mcv, cs[-3]]), 1.1, 2.4, "vein")
    scv = av_path(95, 132, du=-2.5)
    tube("Small_Cardiac_Vein", scv, 0.9, 1.5, "vein")
    # anterior cardiac veins over the RV (drain into RA directly)
    for i, th0 in enumerate([30, 55]):
        uu = np.linspace(38 - 6 * i, groove_u(th0) + 1, 18)
        tube(f"Anterior_Cardiac_Vein_{i+1}", surf_ut(uu, np.radians(np.full(18, th0) + np.linspace(0, 8, 18))), 0.7, 1.1, "vein")
    # --- fat paths (centred on the surface)
    fat = {}
    fat["AV_groove_right"] = (av_path(10, 150), (6.0, 5.4))
    fat["AV_groove_left"] = (av_path(-75, -180), (5.6, 4.8))
    fat["AV_groove_post"] = (av_path(150, 180), (5.2, 5.0))
    fat["AIV_groove"] = (np.vstack([bif, ant_pts]), (4.6, 1.6))
    fat["PIV_groove"] = (post_pts, (4.4, 1.4))
    fat["Acute_margin"] = (surf_ut(np.linspace(rm_u0, 48, 20), np.radians(np.linspace(92, 98, 20))), (2.8, 0.8))
    fat["Root_ring"] = (np.vstack([paths["Left_Main_Coronary_Artery"]["surf"], rca[:2]]), (6.0, 5.5))
    return paths, fat, dict(phis=phis, ug=ug)


if __name__ == "__main__":
    import pickle, sys
    paths, fat, extra = make_paths()
    for k, v in paths.items():
        print(f"{k:34s} n={len(v['pts']):4d} len={np.linalg.norm(np.diff(v['pts'],axis=0),axis=1).sum():6.1f} mm")
    pickle.dump(dict(paths=paths, fat=fat, extra=extra), open(sys.argv[1], "wb"))
