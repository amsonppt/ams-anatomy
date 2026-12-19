"""AMS Anatomy - Organ 001 Heart - Stage 5: valves, annuli and chordae tendineae.

Every leaflet / cusp is built as its own parametric mid-surface (closed-valve state) and later
solidified to a set thickness in Blender, so each valve is a separate deformable assembly.

  Mitral     anterior + posterior leaflets on a saddle-shaped annulus, curved coaptation line,
             posterior scallops (P1-P3) as clefts, primary (marginal), secondary (rough-zone / strut)
             and tertiary (basal) chordae to both papillary muscle groups.
  Tricuspid  anterior, posterior and septal leaflets, Y-shaped coaptation, chordae from the anterior,
             posterior and conal papillary muscles and directly from the septum.
  Aortic     right, left and non-coronary cusps hinged on a crown-shaped (U) attachment in the
  Pulmonary  sinus root, with lunulae, nodules of Arantius and commissures at the sinotubular level.
             (no chordae)
Leaflets are separated by a small gap (thickness + clearance) so they coapt without intersecting.
Shapes and sizes are reference-based approximations, not measurements.
"""
import numpy as np
import ams_heart_internal as I
from ams_heart_field import nrm, catmull, interp_radius, to_local, E1, M

CLEAR = 0.25      # clearance between opposing leaflet surfaces (mm)


def _frame_from(o, ant_world):
    """Orifice frame: ex along the major (commissural) axis, ey towards ant_world, ez atrium->ventricle."""
    ex, ez = o.e1, o.a
    ey = np.cross(ez, ex)
    v = ant_world - o.c
    if v @ ey < 0:
        ey = -ey
    return ex, ey, ez


def _inplane_normal(T, ez, toward):
    n = np.cross(ez, T)
    n = n / np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-9)
    s = np.sign(np.sum(n * toward, axis=-1, keepdims=True))
    s[s == 0] = 1
    return n * s


def _grad(X):
    T = np.gradient(X, axis=0)
    return T / np.maximum(np.linalg.norm(T, axis=1, keepdims=True), 1e-9)


def _surface(A, K, KE, ez_billow, billow, vb=0.78, nb=34, nr=12):
    """A: annulus points (n,3); K: coaptation edge top (n,3); KE: free edge (n,3).
    Body from A to K with billow; rough/coaptation zone straight from K to KE."""
    n = len(A)
    w = np.linspace(0, 1, nb)
    body = (A[:, None, :] * (1 - w)[None, :, None] + K[:, None, :] * w[None, :, None]
            + (billow[:, None] * np.sin(np.pi * w)[None, :])[..., None] * ez_billow[None, None, :])
    r = np.linspace(0, 1, nr + 1)[1:]
    rough = K[:, None, :] * (1 - r)[None, :, None] + KE[:, None, :] * r[None, :, None]
    return np.concatenate([body, rough], axis=1)


# ----------------------------------------------------------------------------- mitral
def mitral(cavs, nu=150):
    o = [c for c in cavs if c.name == "Mitral_Orifice"][0]
    ex, ey, ez = _frame_from(o, I.AO_ANN)
    c, ra, rb, hs = o.c, o.ra * 0.985, o.rb * 0.985, 2.0
    t_a, t_p = 1.0, 0.9
    g = 0.5 * (t_a + t_p) + CLEAR

    def ann(phi):
        return (c + np.outer(ra * np.cos(phi), ex) + np.outer(rb * np.sin(phi), ey)
                + np.outer(hs * np.cos(2 * phi), ez))

    def coapt(s):
        x = s * ra * 0.90
        y = -0.40 * rb * np.sqrt(np.clip(1 - s * s, 0, 1))
        z = 1.0 + 8.5 * np.power(np.clip(1 - s * s, 0, 1), 0.7)
        return c + np.outer(x, ex) + np.outer(y, ey) + np.outer(z, ez)

    d = (g / ra) * 0.9
    out = {}
    for name, ph0, ph1, side, thick, bill in (("Mitral_Anterior_Leaflet", d, np.pi - d, +1, t_a, 2.6),
                                               ("Mitral_Posterior_Leaflet", np.pi + d, 2 * np.pi - d, -1, t_p, 1.6)):
        phi = np.linspace(ph0, ph1, nu)
        s = np.clip(np.cos(phi) / np.cos(d), -1, 1)
        A = ann(phi)
        K = coapt(s)
        T = _grad(K)
        n_ant = _inplane_normal(T, ez, np.tile(ey, (nu, 1)))
        # offset along the anterior axis, scaled so the separation normal to the coaptation curve is g/2
        K = K + side * 0.5 * g * np.outer(1.0 / np.maximum(n_ant @ ey, 0.35), ey)
        env = np.power(np.clip(1 - s * s, 0, 1), 0.6)
        hc = 1.0 + 5.0 * env
        if side < 0:       # posterior scallops: clefts between P1/P2 and P2/P3
            notch = np.exp(-((s - 0.34) / 0.07) ** 2) + np.exp(-((s + 0.34) / 0.07) ** 2)
            hc = hc * (1 - 0.8 * notch)
            K = K - np.outer(0.6 * notch, ez)
        KE = K + np.outer(hc, ez)
        billow = bill * np.sqrt(np.clip(1 - s * s, 0, 1))
        S = _surface(A, K, KE, -ez, billow)
        out[name] = {"grid": S, "thick": thick, "valve": "Mitral", "s": s}
    ring = ann(np.linspace(0, 2 * np.pi, 241)[:-1])
    return out, ring, (c, ex, ey, ez)


# ----------------------------------------------------------------------------- tricuspid
def tricuspid(cavs, nu=110):
    o = [c for c in cavs if c.name == "Tricuspid_Orifice"][0]
    ex, ey, ez = o.e1, np.cross(o.a, o.e1), o.a
    c, ra, rb = o.c, o.ra * 0.985, o.rb * 0.985
    t = 0.7
    g = t + CLEAR

    def ang(v):
        v = v - (v @ ez) * ez
        return np.arctan2(v @ ey, v @ ex)

    def ann(psi):
        return (c + np.outer(ra * np.cos(psi), ex) + np.outer(rb * np.sin(psi), ey)
                + np.outer(0.9 * np.sin(2 * psi), ez))

    psi_sep = ang(M - c)
    psi_ant = ang(np.array([0.0, -1.0, 0.0]))
    # septal leaflet ~115 deg centred on the septum; anterior ~140 deg; posterior the rest (~105 deg)
    c1, c2 = psi_sep - np.radians(57), psi_sep + np.radians(58)
    plus_mid = psi_sep + np.radians(58 + 70)
    minus_mid = psi_sep - np.radians(57 + 70)
    dplus = abs(np.angle(np.exp(1j * (plus_mid - psi_ant))))
    dminus = abs(np.angle(np.exp(1j * (minus_mid - psi_ant))))
    if dplus < dminus:     # anterior leaflet runs counter-clockwise from c2
        comms = [c1, c2, c2 + np.radians(140)]
        names = ["Tricuspid_Septal_Leaflet", "Tricuspid_Anterior_Leaflet", "Tricuspid_Posterior_Leaflet"]
    else:
        comms = [c1 - np.radians(140), c1, c2]
        names = ["Tricuspid_Anterior_Leaflet", "Tricuspid_Septal_Leaflet", "Tricuspid_Posterior_Leaflet"]
    comms = np.unwrap(comms)
    comms = list(comms) + [comms[0] + 2 * np.pi]
    K0 = c + 7.0 * ez + 1.5 * nrm((M - c) - ((M - c) @ ez) * ez)
    Q = [c + 0.88 * (ann(np.array([p]))[0] - c - ((ann(np.array([p]))[0] - c) @ ez) * ez) + 2.0 * ez for p in comms]
    out = {}
    d = (g / ra) * 0.9
    for i, name in enumerate(names):
        p0, p1 = comms[i] + d, comms[i + 1] - d
        s = np.linspace(0, 1, nu)
        psi = p0 + s * (p1 - p0)
        A = ann(psi)
        h = s < 0.5
        K = np.where(h[:, None], Q[i][None] * (1 - 2 * s[:, None]) + K0[None] * (2 * s[:, None]),
                     K0[None] * (2 - 2 * s[:, None]) + Q[i + 1][None] * (2 * s[:, None] - 1))
        mid = ann(np.array([0.5 * (p0 + p1)]))[0]
        T = _grad(K)
        n_side = _inplane_normal(T, ez, (mid - K))
        K = K + 0.5 * g * n_side
        hc = 1.0 + 4.0 * np.power(np.sin(np.pi * s), 0.6)
        KE = K + np.outer(hc, ez)
        billow = 1.6 * np.power(np.sin(np.pi * s), 0.5)
        S = _surface(A, K, KE, -ez, billow)
        out[name] = {"grid": S, "thick": t, "valve": "Tricuspid", "s": s}
    ring = ann(np.linspace(0, 2 * np.pi, 241)[:-1])
    return out, ring, (c, ex, ey, ez, K0)


def onto_wall(root, z, phi, dr):
    """Point on the actual lumen wall (first tissue hit marching outward from the root axis) + dr."""
    import ams_heart_features as FT
    z, phi = np.atleast_1d(z).astype(float), np.atleast_1d(phi).astype(float)
    rs = np.linspace(4.0, root.prof_r.max() * (1 + root.amp) + 2.0, 90)
    base = root.c0 + np.outer(z, root.a)
    dirs = np.outer(np.cos(phi), root.b1) + np.outer(np.sin(phi), root.b2)
    P = (base[:, None, :] + rs[None, :, None] * dirs[:, None, :]).reshape(-1, 3).astype(np.float32)
    f, G, fs = I.tissue_points(P, _cavs())
    f = f.reshape(len(z), len(rs))
    hit = np.argmax(f < 0, axis=1)
    hit[~(f < 0).any(1)] = len(rs) - 1
    r = rs[hit] - (rs[1] - rs[0]) * 0.5 + dr
    return base + r[:, None] * dirs


_CV = None


def _cavs():
    global _CV
    if _CV is None:
        _CV = I.make_cavities()
    return _CV


# ----------------------------------------------------------------------------- semilunar
def semilunar(root, prefix, cusp_names, t=0.55, zc_frac=0.82, zk_frac=0.60, pocket=3.0, lun_d=4.0, nu=100):
    a = root.a
    g = t + CLEAR + 0.12
    Lz = root.Lz
    zc, zn = zc_frac * Lz, 0.6
    K0 = root.c0 + zk_frac * Lz * a
    sin_c = [root.phi0 + np.radians(120) * k for k in range(3)]
    out, crown, nod = {}, [], []
    for i, name in enumerate(cusp_names):
        ps = sin_c[i]
        cl, cr = ps - np.radians(60), ps + np.radians(60)
        Ctop_l = onto_wall(root, np.array([zc]), np.array([cl]), -1.0)[0]
        Ctop_r = onto_wall(root, np.array([zc]), np.array([cr]), -1.0)[0]
        s = np.linspace(0, 1, nu)
        dphi = np.radians(1.2)
        phi = cl + dphi + s * (cr - cl - 2 * dphi)
        zU = zn + (zc - zn) * np.power(np.abs(np.cos(np.pi * s)), 1.4)
        U = onto_wall(root, zU, phi, -0.2)
        crown.append(root.point(zU, phi, 0.4))
        E = np.where((s < 0.5)[:, None], Ctop_l[None] * (1 - 2 * s[:, None]) + K0[None] * (2 * s[:, None]),
                     K0[None] * (2 - 2 * s[:, None]) + Ctop_r[None] * (2 * s[:, None] - 1))
        sin_dir = root.point(np.array(zc * 0.5), np.array(ps)) - (root.c0 + zc * 0.5 * a)
        T = _grad(E)
        n_side = _inplane_normal(T, a, np.tile(sin_dir, (nu, 1)))
        E = E + 0.5 * g * n_side
        lun = lun_d * np.power(np.sin(np.pi * s), 0.8)
        E_low = E - np.outer(lun, a)
        sag = pocket * np.power(np.sin(np.pi * s), 0.7)
        S = _surface(U, E_low, E, -a, sag, nb=34, nr=10)
        out[f"{prefix}_{name}"] = {"grid": S, "thick": t, "valve": prefix.replace("_Valve", ""), "s": s}
        # nodule of Arantius: small thickening at the centre of the free edge, on the cusp's aortic face
        nod.append((f"{prefix}_{name}_Nodule_of_Arantius", E[nu // 2] - 0.4 * lun_d * a + 0.3 * n_side[nu // 2],
                    np.array([1.3, 1.0, 1.0])))
    crown = np.vstack(crown)
    return out, crown, nod, K0


# ----------------------------------------------------------------------------- chordae
def _tube_path(p0, p1, bend, rng, r0, r1, n=10):
    mid = 0.5 * (p0 + p1) + bend
    pts = catmull(np.array([p0, mid, p1]), max(np.linalg.norm(p1 - p0) / n, 0.3))
    return pts, interp_radius([r0, 0.5 * (r0 + r1), r1], len(pts))


def chord_trees(origins, targets, rng, prefix, r_trunk=(0.65, 0.5), r_branch=(0.42, 0.34), r_twig=(0.28, 0.2), fan=True):
    """origins: list of (name, point, spread_dir). targets: (k,3) free-edge/rough points in order along the edge.
    Each target pair is reached by a branch that splits into twigs; branches of one cluster share a trunk."""
    tubes = []
    lab = np.argmin([[np.linalg.norm(tp - o[1]) for o in origins] for tp in targets], axis=1)
    for oi, (oname, O, sd) in enumerate(origins):
        idx = np.where(lab == oi)[0]
        if len(idx) == 0:
            continue
        # split into clusters of ~5 consecutive targets (each cluster gets its own trunk)
        groups = np.array_split(idx, max(1, int(np.ceil(len(idx) / 5))))
        for gi, gidx in enumerate(groups):
            if len(gidx) == 0:
                continue
            P = targets[gidx]
            cen = P.mean(0)
            O2 = O + rng.normal(0, 0.6, 3) + 0.8 * sd
            B1 = O2 + 0.55 * (cen - O2)
            pts, rr = _tube_path(O2, B1, rng.normal(0, 0.5, 3), rng, *r_trunk)
            tubes.append((f"{prefix}_{oname}_trunk{gi}", pts, rr))
            for j in range(0, len(P), 2):
                pair = P[j:j + 2]
                pc = pair.mean(0)
                B2 = B1 + 0.62 * (pc - B1)
                pts, rr = _tube_path(B1, B2, rng.normal(0, 0.4, 3), rng, *r_branch)
                tubes.append((f"{prefix}_{oname}_br{gi}_{j}", pts, rr))
                for k, tp in enumerate(pair):
                    pts, rr = _tube_path(B2, tp, rng.normal(0, 0.25, 3), rng, *r_twig, n=8)
                    tubes.append((f"{prefix}_{oname}_tw{gi}_{j}_{k}", pts, rr))
                    if not fan:
                        continue
                    # v005: each twig fans into fine filaments that insert beside it on the leaflet (the fan-shaped
                    # chordal insertions seen on specimens and on the user's reference sheet)
                    ti = gidx[j + k]
                    F0 = pts[int(0.68 * (len(pts) - 1))]
                    for nb in (ti - 1, ti + 1):
                        if 0 <= nb < len(targets) and np.linalg.norm(targets[nb] - tp) < 7.0:
                            for s_, side in ((0.33, "a"), (0.62, "b")):
                                q = tp + s_ * (targets[nb] - tp)
                                fp, fr = _tube_path(F0, q, rng.normal(0, 0.12, 3), rng, r_twig[1] * 0.8, r_twig[1] * 0.6, n=6)
                                tubes.append((f"{prefix}_{oname}_fan{gi}_{j}_{k}_{nb}{side}", fp, fr))
    return tubes


def build_all(feats, seed=7):
    rng = np.random.default_rng(seed)
    cavs = I.make_cavities()
    F = {f.name: f for f in feats}
    res = {"surfaces": {}, "tubes": {}, "blobs": [], "frames": {}}
    # ---- mitral
    mv, ring, (c, ex, ey, ez) = mitral(cavs)
    res["surfaces"].update(mv)
    res["tubes"]["Mitral_Annulus"] = [("Mitral_Annulus", np.vstack([ring, ring[:1]]), np.full(len(ring) + 1, 1.3))]
    res["frames"]["Mitral"] = (c, ex, ey, ez)
    tip = lambda n: F[n].tube.pts[-1]
    al = tip("LV_Anterolateral_Papillary_Muscle")
    pm1, pm2 = tip("LV_Posteromedial_Papillary_Muscle_Head_1"), tip("LV_Posteromedial_Papillary_Muscle_Head_2")
    origins = [("ALPM", al, -ez), ("PMPM_head1", pm1, -ez), ("PMPM_head2", pm2, -ez)]
    tg = []
    for nm in ("Mitral_Anterior_Leaflet", "Mitral_Posterior_Leaflet"):
        S = mv[nm]["grid"]
        idx = np.arange(4, S.shape[0] - 4, 4)                # v005: denser (was every 6th row)
        tg.append(S[idx, -1, :] + 0.5 * ez)                  # primary: free edge
    tubes = chord_trees(origins, np.vstack(tg), rng, "Mitral_Primary")
    # secondary (strut) chordae to the anterior leaflet rough zone and posterior leaflet body
    sec = []
    for nm, rows in (("Mitral_Anterior_Leaflet", (30,)), ("Mitral_Posterior_Leaflet", (24,))):
        S = mv[nm]["grid"]
        for r in rows:
            for i in np.linspace(25, S.shape[0] - 26, 4).astype(int):
                sec.append(S[i, r, :] + 0.6 * ez)
    tubes += chord_trees(origins, np.array(sec), rng, "Mitral_Secondary", r_trunk=(0.75, 0.6), r_branch=(0.55, 0.45),
                         r_twig=(0.4, 0.3), fan=False)
    # tertiary (basal) chordae: posterior leaflet base to the adjacent LV wall
    Sp = mv["Mitral_Posterior_Leaflet"]["grid"]
    for k, i in enumerate(np.linspace(20, Sp.shape[0] - 21, 4).astype(int)):
        p = Sp[i, 6, :] + 0.5 * ez
        u, rho, th = to_local(p[None])
        w = from_wall(u[0] + 9.0, th[0], "LV")
        pts, rr = _tube_path(w, p, rng.normal(0, 0.3, 3), rng, 0.45, 0.3)
        tubes.append((f"Mitral_Tertiary_{k}", pts, rr))
    res["tubes"]["Mitral_Chordae_Tendineae"] = tubes
    # ---- tricuspid
    tv, ring, (c, ex, ey, ez, K0) = tricuspid(cavs)
    res["surfaces"].update(tv)
    res["tubes"]["Tricuspid_Annulus"] = [("Tricuspid_Annulus", np.vstack([ring, ring[:1]]), np.full(len(ring) + 1, 1.1))]
    res["frames"]["Tricuspid"] = (c, ex, ey, ez)
    origins = [("APM", tip("RV_Anterior_Papillary_Muscle"), -ez), ("PPM", tip("RV_Posterior_Papillary_Muscle"), -ez),
               ("Conal", tip("RV_Conal_Papillary_Muscle"), -ez)]
    tg = []
    for nm in ("Tricuspid_Anterior_Leaflet", "Tricuspid_Posterior_Leaflet"):
        S = tv[nm]["grid"]
        tg.append(S[np.arange(4, S.shape[0] - 4, 5), -1, :] + 0.4 * ez)   # v005: denser (was every 7th row)
    tubes = chord_trees(origins, np.vstack(tg), rng, "Tricuspid")
    # septal leaflet: chordae from its nearest papillary muscles near the commissures and directly from the septum
    S = tv["Tricuspid_Septal_Leaflet"]["grid"]
    sep_t = S[np.arange(4, S.shape[0] - 4, 5), -1, :] + 0.4 * ez
    sep_origins = []
    for k, p in enumerate(sep_t[2:-2:2]):
        u, rho, th = to_local(p[None])
        sep_origins.append((f"Septal{k}", from_wall(u[0] + 7.0, th[0], "RV_sep"), np.zeros(3)))
    tubes += chord_trees(origins + sep_origins, sep_t, rng, "Tricuspid_Septal", r_trunk=(0.5, 0.4))
    res["tubes"]["Tricuspid_Chordae_Tendineae"] = tubes
    # ---- semilunar
    ar = [c for c in cavs if c.name == "Aortic_Root_Sinus_Lumen"][0]
    av, crown, nod, k0 = semilunar(ar, "Aortic_Valve", ["Right_Coronary_Cusp", "Left_Coronary_Cusp", "Non_Coronary_Cusp"],
                                   t=0.55, zc_frac=0.80, zk_frac=0.58, pocket=3.2, lun_d=4.2)
    # check cusp naming against the coronary ostia (right sinus is centred on the RCA origin by construction)
    res["surfaces"].update(av)
    res["blobs"] += nod
    res["tubes"]["Aortic_Valve_Annulus_Crown"] = [("Aortic_Valve_Annulus_Crown", np.vstack([crown, crown[:1]]),
                                                    np.full(len(crown) + 1, 0.8))]
    res["frames"]["Aortic"] = (ar.c0, ar.b1, ar.b2, ar.a)
    pr = [c for c in cavs if c.name == "Pulmonary_Root_Sinus_Lumen"][0]
    pv, crown, nod, k0 = semilunar(pr, "Pulmonary_Valve", ["Anterior_Cusp", "Left_Cusp", "Right_Cusp"],
                                   t=0.45, zc_frac=0.85, zk_frac=0.62, pocket=2.8, lun_d=3.6)
    res["surfaces"].update(pv)
    res["blobs"] += nod
    res["tubes"]["Pulmonary_Valve_Annulus_Crown"] = [("Pulmonary_Valve_Annulus_Crown", np.vstack([crown, crown[:1]]),
                                                      np.full(len(crown) + 1, 0.7))]
    res["frames"]["Pulmonary"] = (pr.c0, pr.b1, pr.b2, pr.a)
    return res


def from_wall(u, th, kind):
    """Point 1 mm inside the wall at local (u, theta radians)."""
    from ams_heart_features import lv_r, rv_sep, L
    thd = np.degrees(th)
    if kind == "LV":
        return L(u, lv_r(u, thd) + 1.0, thd)
    return L(u, rv_sep(u, thd) + 0.4, thd)
