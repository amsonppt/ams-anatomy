"""AMS Anatomy - Organ 001 Heart - Stages 4-6: muscular internal features.

Adds tissue to the chamber cavities of ams_heart_internal:
  LV  papillary muscles (anterolateral single head, posteromedial two heads), fine apical trabeculae
  RV  supraventricular crest, septomarginal trabecula (septal band), moderator band, anterior /
      posterior / septal(conal) papillary muscles, coarse trabeculae with free bridges
  RA  crista terminalis, pectinate muscles (lateral wall and appendage), limbus of the fossa ovalis,
      Eustachian valve ridge
  LA  pectinate muscles inside the appendage only (body stays smooth)
Every feature is a tapered tube (spline centreline + radius list). Wall-hugging ridges are placed by
projecting their centreline onto the chamber's endocardial surface, then sinking it so that it
protrudes a set fraction of its radius. Features are united with the tissue by a smooth union, so
papillary muscles and bridges grow out of the wall with fillets (no floating parts).
Positions and sizes are reference-based approximations, not measurements.
"""
import numpy as np
import ams_heart_internal as I
from ams_heart_field import (F32, nrm, smin, smax, from_local, to_local, lv_profile, _lookup, RAD_F, Tube, E1, E2,
                             E3, M)

FEAT_K = 1.6          # fillet radius of feature-to-wall union (mm)


def L(u, rho, th):
    return from_local(np.array([u], float), np.array([rho], float), np.array([np.radians(th)]))[0]


def lv_r(u, th):
    c = I.LVCavity()
    return float(c.r(np.array([u]))[0] * I.local_r_ell(np.array([u]), np.radians(th))[0])


def rv_sep(u, th):
    return float(lv_profile(np.array([u]))[0] * I.local_r_ell(np.array([u]), np.radians(th))[0] + 0.4)


def rv_free(u, th):
    return float(_lookup(RAD_F, np.array([u]), np.array([np.radians(th)]))[0] - I.RVCavity.wall)


class Feature:
    def __init__(self, name, group, kind, ctrl, radii, step=0.7):
        self.name, self.group, self.kind = name, group, kind
        self.tube = Tube(name, group, np.asarray(ctrl, float), list(radii), k=0, step=step)
        lo, hi = self.tube.bbox()
        self.lo, self.hi = lo - FEAT_K, hi + FEAT_K

    def sdf(self, P):
        return self.tube.sdf(P)


# ----------------------------------------------------------------------------- wall projection
_CAVS = None


def cavs():
    global _CAVS
    if _CAVS is None:
        _CAVS = I.make_cavities()
    return _CAVS


def group_field(P, group):
    G, fs = I.cavity_parts(np.asarray(P, F32), cavs())
    return G[group].astype(float)


def project(P, group, iters=6, h=0.25):
    """Move points onto the group's endocardial surface. Returns points and outward (into-wall) normals."""
    P = np.asarray(P, float).copy()
    for _ in range(iters):
        g0 = group_field(P, group)
        grad = np.stack([(group_field(P + h * e, group) - group_field(P - h * e, group)) / (2 * h)
                         for e in np.eye(3)], 1)
        n = grad / np.maximum(np.linalg.norm(grad, axis=1, keepdims=True), 1e-6)
        P = P - g0[:, None] * n
    return P, n


def ridge(name, group, guess, radii, protrude=0.65, kind="ridge"):
    """Ridge lying on the endocardium along a guessed path (points inside the cavity near the wall)."""
    guess = np.asarray(guess, float)
    # densify the guess so that the projected path follows the wall curvature
    dense = []
    for a, b in zip(guess[:-1], guess[1:]):
        for s in np.linspace(0, 1, 5, endpoint=False):
            dense.append(a + s * (b - a))
    dense.append(guess[-1])
    dense = np.array(dense)
    rr = np.interp(np.linspace(0, 1, len(dense)), np.linspace(0, 1, len(radii)), radii)
    W, n = project(dense, group)
    ctrl = W + n * (rr * (1.0 - protrude))[:, None]   # sink into the wall, protruding protrude*r
    return Feature(name, group, kind, ctrl, rr)


# ----------------------------------------------------------------------------- LV
def lv_features(rng):
    F = []
    # papillary muscles: bases on the free wall in the apical half, tips toward the mitral commissures
    # anterolateral (single head, under the anterolateral commissure, theta ~ -100 deg)
    th = -98.0
    F.append(Feature("LV_Anterolateral_Papillary_Muscle", "LV", "papillary",
                     [L(64, lv_r(64, th) + 2.5, th), L(56, lv_r(56, th) - 3.0, th + 2), L(46, lv_r(46, th) - 7.5, th + 4),
                      L(37, 10.5, th + 5), L(33.5, 9.8, th + 5)], [5.8, 5.6, 4.9, 3.8, 2.6]))
    # posteromedial (two heads, under the posteromedial commissure, theta ~ 128 deg)
    th = 128.0
    base = [L(65, lv_r(65, th) + 2.5, th), L(57, lv_r(57, th) - 3.0, th - 2), L(49, lv_r(49, th) - 7.0, th - 3)]
    F.append(Feature("LV_Posteromedial_Papillary_Muscle_Trunk", "LV", "papillary", base, [6.2, 6.0, 5.4]))
    F.append(Feature("LV_Posteromedial_Papillary_Muscle_Head_1", "LV", "papillary",
                     [base[-1], L(41, 11.5, th - 10), L(35.5, 10.5, th - 13)], [4.6, 3.6, 2.5]))
    F.append(Feature("LV_Posteromedial_Papillary_Muscle_Head_2", "LV", "papillary",
                     [base[-1], L(42, 11.5, th + 6), L(36.5, 10.8, th + 9)], [4.3, 3.4, 2.4]))
    # fine trabeculae carneae: apical two fifths, mostly longitudinal, some oblique, plus a few bridges
    n = 0
    for th0 in np.arange(-180, 180, 13.0):
        if -125 < th0 < -75 or 105 < th0 < 150:      # leave room around papillary muscle bases
            continue
        u0 = 44 + rng.uniform(0, 8)
        u1 = 73 + rng.uniform(-1, 1.5)
        k = 6
        us = np.linspace(u0, u1, k)
        ths = th0 + np.cumsum(np.r_[0, rng.uniform(-6, 6, k - 1)]) + np.linspace(0, rng.uniform(-14, 14), k)
        g = [L(u, lv_r(u, t) - 1.5, t) for u, t in zip(us, ths)]
        r = rng.uniform(0.75, 1.25)
        F.append(ridge(f"LV_Trabecula_{n:02d}", "LV", g, [r * 0.8, r, r, r * 0.9], protrude=0.7, kind="trabecula"))
        n += 1
    for i in range(5):   # free-running bridges across apical recesses
        th0 = rng.uniform(-180, 180)
        if -125 < th0 < -75 or 105 < th0 < 150:
            th0 += 60
        u = rng.uniform(58, 68)
        a = L(u, lv_r(u, th0) + 0.6, th0)
        b = L(u + rng.uniform(-3, 3), lv_r(u, th0 + 38) + 0.6, th0 + 38)
        mid = 0.5 * (a + b) + 0.0
        mu, mr, mt = to_local(mid[None])
        mid = L(mu[0], mr[0] * 0.92, np.degrees(mt[0]))
        F.append(Feature(f"LV_Trabecular_Bridge_{i}", "LV", "trabecula", [a, mid, b], [1.0, 0.8, 1.0]))
    return F


# ----------------------------------------------------------------------------- RV
def rv_mid(u, th, f=0.5):
    return L(u, rv_sep(u, th) + f * (rv_free(u, th) - rv_sep(u, th)), th)


def rv_features(rng):
    F = []
    # supraventricular crest: thick muscular ridge on the roof between tricuspid inflow and the infundibulum
    crest_sep = L(3.0, rv_sep(3, 18) + 1.0, 18)
    crest_mid = rv_mid(-1.5, 22, 0.5)
    crest_par = L(2.0, rv_free(2, 26) - 1.0, 26)
    F.append(Feature("RV_Supraventricular_Crest", "RV", "crest", [crest_sep, crest_mid, crest_par], [4.2, 4.6, 4.2]))
    # septomarginal trabecula (septal band) down the septal surface to the moderator band origin
    sb = [L(u, rv_sep(u, t) + 0.6, t) for u, t in ((4, 18), (13, 22), (22, 27), (30, 31), (36, 34))]
    F.append(ridge("RV_Septomarginal_Trabecula", "RV", sb, [3.4, 3.2, 3.0, 3.0, 3.1], protrude=0.6, kind="band"))
    sb_end = F[-1].tube.pts[-1]
    # anterior papillary muscle on the anterior free wall
    th_a = 22.0
    apm_base = L(47, rv_free(47, th_a) + 2.0, th_a)
    apm_tip = rv_mid(24, 30, 0.62)
    F.append(Feature("RV_Anterior_Papillary_Muscle", "RV", "papillary",
                     [apm_base, rv_mid(40, 25, 0.75), rv_mid(31, 28, 0.66), apm_tip], [5.0, 4.4, 3.4, 2.4]))
    # moderator band: free muscular bridge from the septal band to the anterior papillary muscle base
    mb_end = rv_mid(44, th_a, 0.9)
    F.append(Feature("RV_Moderator_Band", "RV", "band",
                     [sb_end, rv_mid(39, 28, 0.35), rv_mid(42, 25, 0.65), mb_end], [3.0, 2.6, 2.6, 3.0]))
    # posterior (inferior) papillary muscle
    th_p = 112.0
    F.append(Feature("RV_Posterior_Papillary_Muscle", "RV", "papillary",
                     [L(42, rv_free(42, th_p) + 2.0, th_p), rv_mid(33, th_p - 4, 0.65), rv_mid(22, th_p - 8, 0.55)],
                     [4.0, 3.2, 2.1]))
    # conal (septal) papillary muscle of Lancisi: small, high on the septum below the crest
    F.append(Feature("RV_Conal_Papillary_Muscle", "RV", "papillary",
                     [L(9, rv_sep(9, 30) - 1.5, 30), L(7, rv_sep(7, 32) + 4.0, 32)], [2.2, 1.4]))
    # coarse trabeculae (free wall and lower septum), u > 16, with a few free bridges
    n = 0
    for th0 in np.arange(-15, 145, 9.5):
        for wall in ("free", "sep"):
            if wall == "sep" and (th0 < 40 or rng.uniform() < 0.4):
                continue
            u0 = (20 if wall == "free" else 34) + rng.uniform(0, 10)
            us = np.linspace(u0, min(u0 + rng.uniform(18, 30), 66), 5)
            ths = th0 + np.cumsum(np.r_[0, rng.uniform(-7, 7, 4)])
            f = 0.88 if wall == "free" else 0.12
            g = [rv_mid(u, t, f) for u, t in zip(us, ths)]
            r = rng.uniform(1.2, 2.1)
            F.append(ridge(f"RV_Trabecula_{n:02d}", "RV", g, [r * 0.8, r, r * 1.05, r * 0.85], protrude=0.7,
                           kind="trabecula"))
            n += 1
    for i, (u, t) in enumerate(((50, 60), (55, 85), (47, 100), (58, 40), (52, 125), (60, 70))):
        a = L(u, rv_sep(u, t) - 0.6, t)
        b = L(u + rng.uniform(-4, 4), rv_free(u, t + rng.uniform(-10, 10)) + 0.6, t + rng.uniform(-10, 10))
        F.append(Feature(f"RV_Trabecular_Bridge_{i}", "RV", "trabecula", [a, 0.5 * (a + b), b], [1.6, 1.3, 1.6]))
    return F


# ----------------------------------------------------------------------------- atria
def ra_features(rng):
    F = []
    svc, ivc = I.COMPS["Superior_Vena_Cava"].pts, I.COMPS["Inferior_Vena_Cava"].pts
    # vessel mouths: the end of each caval tube nearest the RA centre
    rac = I.COMPS["Right_Atrium"].c
    s_m = svc[np.argmin(np.linalg.norm(svc - rac, axis=1))]
    i_m = ivc[np.argmin(np.linalg.norm(ivc - rac, axis=1))]
    raa = I.COMPS["Right_Atrial_Appendage"].items
    raa_c = np.mean([e.c for e in raa], 0)
    lat = nrm(np.array([-1.0, -0.15, 0.0]))     # right lateral (patient right = -X)
    ant = nrm(raa_c - rac)
    # crista terminalis: from the anterior margin of the SVC mouth, down the lateral wall, to the IVC mouth
    g = [s_m + 3 * ant + 2 * lat, rac + 0.55 * (s_m - rac) + 9 * lat + 4 * ant, rac + 12 * lat + 3 * ant,
         rac + 0.55 * (i_m - rac) + 9 * lat + 3 * ant, i_m + 4 * ant + 3 * lat]
    F.append(ridge("RA_Crista_Terminalis", "RA", g, [2.2, 3.0, 3.2, 2.8, 2.0], protrude=0.6, kind="crista"))
    cr = F[-1].tube.pts
    # pectinate muscles: parallel comb ridges from the crista forward over the lateral wall into the appendage
    for i, s in enumerate(np.linspace(0.08, 0.86, 11)):
        p0 = cr[int(s * (len(cr) - 1))]
        tgt = raa[i % len(raa)].c
        q = [p0 + f * (tgt - p0) + (1 - abs(2 * f - 1)) * 4 * lat for f in (0.0, 0.3, 0.6, 0.85, 1.0)]
        r = rng.uniform(0.9, 1.35)
        F.append(ridge(f"RA_Pectinate_Muscle_{i:02d}", "RA", q, [r * 1.25, r, r, r * 0.8], protrude=0.75,
                       kind="pectinate"))
    # pectinates inside the appendage lobes (follow each lobe's long axis on its wall)
    k = 0
    for e in raa:
        ax = e.R[:, np.argmax(e.r)] if hasattr(e, "R") and e.R is not None else nrm(e.c - rac)
        for j in range(3):
            off = nrm(np.cross(ax, [0.3, 0.5, 0.8])) * np.cos(j * 2.1) + nrm(np.cross(ax, np.cross(ax, [0.3, 0.5, 0.8]))) * np.sin(j * 2.1)
            q = [e.c - 0.8 * max(e.r) * ax + 0.5 * off, e.c + 0.5 * off, e.c + 0.8 * max(e.r) * ax + 0.5 * off]
            r = rng.uniform(0.7, 1.0)
            F.append(ridge(f"RAA_Pectinate_Muscle_{k:02d}", "RA", q, [r, r * 1.1, r * 0.8], protrude=0.75,
                           kind="pectinate"))
            k += 1
    return F, s_m, i_m


def fossa_features(rng):
    """Limbus (raised horseshoe rim) around the fossa ovalis on the RA side, plus the Eustachian ridge."""
    F = []
    c = I.FOSSA_C
    # septal normal: from the RA cavity centre towards the LA cavity centre
    nrm_s = nrm(I.IAS_NORMAL)
    a = nrm(np.cross(nrm_s, [0, 0, 1.0]))
    b = np.cross(nrm_s, a)
    ang = np.radians(np.linspace(-130, 200, 16))     # open below (towards the IVC)
    ring = [c + 7.0 * (np.cos(t) * a + np.sin(t) * b) - 2.5 * nrm_s for t in ang]
    F.append(ridge("RA_Limbus_Fossa_Ovalis", "RA", ring, [1.4, 2.0, 2.3, 2.3, 2.0, 1.4], protrude=0.6, kind="limbus"))
    return F


def eustachian(i_m):
    rac = I.COMPS["Right_Atrium"].c
    tv = I.TV_C
    a = i_m + 0.35 * (tv - i_m)
    side = nrm(np.cross(tv - i_m, [0, 0, 1.0]))
    g = [a - 9 * side, a, a + 9 * side]
    return [ridge("RA_Eustachian_Valve_Ridge", "RA", g, [0.8, 1.3, 0.8], protrude=0.8, kind="valve_remnant")]


def la_features(rng):
    F = []
    lac = I.COMPS["Left_Atrium"].c
    k = 0
    for e in I.COMPS["Left_Atrial_Appendage"].items:
        ax = nrm(e.c - lac)
        for j in range(3):
            off = nrm(np.cross(ax, [0.2, 0.3, 0.9])) * np.cos(j * 2.1) + nrm(np.cross(ax, np.cross(ax, [0.2, 0.3, 0.9]))) * np.sin(j * 2.1)
            q = [e.c - 0.7 * max(e.r) * ax + 0.5 * off, e.c + 0.5 * off, e.c + 0.75 * max(e.r) * ax + 0.5 * off]
            r = rng.uniform(0.6, 0.9)
            F.append(ridge(f"LAA_Pectinate_Muscle_{k:02d}", "LA", q, [r, r * 1.1, r * 0.8], protrude=0.75,
                           kind="pectinate"))
            k += 1
    return F


def make_features(seed=20261216):
    rng = np.random.default_rng(seed)
    F = []
    F += lv_features(rng)
    F += rv_features(rng)
    raf, s_m, i_m = ra_features(rng)
    F += raf
    F += fossa_features(rng)
    F += eustachian(i_m)
    F += la_features(rng)
    return F


def feature_field(P, feats):
    """Union sdf of all features (negative inside muscle). Bbox-culled."""
    T = np.full(len(P), 1e3, F32)
    for f in feats:
        m = np.all((P >= f.lo) & (P <= f.hi), axis=1)
        if m.any():
            T[m] = smin(T[m], f.sdf(P[m]), 0.6)
    return T


def tissue_with_features(P, cavs_, feats):
    f, G, fs = I.tissue_points(P, cavs_)
    C = np.minimum.reduce(list(G.values()))
    T = feature_field(P, feats)
    C2 = smax(C, -T, FEAT_K)            # features remove cavity (= add tissue), with fillets
    return np.maximum(fs, -C2), G, fs, T
