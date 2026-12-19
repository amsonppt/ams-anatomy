"""AMS Anatomy - Organ 001 Heart - implicit-field generator (Stage 2-3, external anatomy).

Everything here is built from scratch: no external meshes. The heart surface is the zero level set of a
blended signed-distance field assembled from anatomically placed components (ventricular mass from a
radial map, atria, appendages, great vessels). Units: millimetres. Axes: +X patient left, +Y posterior,
+Z superior (LPS).
"""
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

F32 = np.float32

# ----------------------------------------------------------------------------- helpers

def nrm(v):
    v = np.asarray(v, dtype=np.float64)
    return v / np.linalg.norm(v)


def smin(a, b, k):
    if k <= 0:
        return np.minimum(a, b)
    h = np.maximum(k - np.abs(a - b), 0.0) / k
    return np.minimum(a, b) - h * h * k * 0.25


def smax(a, b, k):
    return -smin(-a, -b, k)


class ValueNoise:
    """Smooth 3D value noise (quintic interpolation) on a periodic random lattice."""

    def __init__(self, seed, n=64):
        rng = np.random.default_rng(seed)
        self.t = rng.random((n, n, n)).astype(F32) * 2 - 1
        self.n = n

    def __call__(self, P, scale):
        q = P / scale
        i0 = np.floor(q).astype(np.int64)
        f = (q - i0).astype(F32)
        w = f * f * f * (f * (f * 6 - 15) + 10)
        n = self.n
        out = 0
        for dx in (0, 1):
            wx = w[:, 0] if dx else 1 - w[:, 0]
            for dy in (0, 1):
                wy = w[:, 1] if dy else 1 - w[:, 1]
                for dz in (0, 1):
                    wz = w[:, 2] if dz else 1 - w[:, 2]
                    v = self.t[(i0[:, 0] + dx) % n, (i0[:, 1] + dy) % n, (i0[:, 2] + dz) % n]
                    out = out + v * wx * wy * wz
        return out

    def fbm(self, P, scale, octaves=3, gain=0.5):
        s, a, tot, norm = scale, 1.0, 0, 0
        for _ in range(octaves):
            tot = tot + a * self(P + 17.3 * a, s)
            norm += a
            s *= 0.5
            a *= gain
        return tot / norm


def catmull(points, step=1.0):
    """Centripetal-ish Catmull-Rom resample of control points with ~step mm spacing. Returns (N,3)."""
    P = np.asarray(points, dtype=np.float64)
    P = np.vstack([2 * P[0] - P[1], P, 2 * P[-1] - P[-2]])
    out = []
    for i in range(1, len(P) - 2):
        p0, p1, p2, p3 = P[i - 1], P[i], P[i + 1], P[i + 2]
        n = max(2, int(np.linalg.norm(p2 - p1) / step))
        t = np.linspace(0, 1, n, endpoint=False)[:, None]
        t2, t3 = t * t, t * t * t
        out.append(0.5 * ((2 * p1) + (-p0 + p2) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t2 + (-p0 + 3 * p1 - 3 * p2 + p3) * t3))
    out.append(P[-2][None])
    return np.vstack(out)


def interp_radius(ctrl_r, n):
    ctrl_r = np.asarray(ctrl_r, dtype=np.float64)
    x = np.linspace(0, 1, len(ctrl_r))
    return np.interp(np.linspace(0, 1, n), x, ctrl_r)


# ----------------------------------------------------------------------------- frame & landmarks
M = np.array([0.0, 10.0, 15.0])          # mitral annulus centre
E1 = nrm([0.55, -0.45, -0.70])            # base -> apex
_a = np.array([0.0, -1.0, 0.0])
E2 = nrm(_a - _a.dot(E1) * E1)            # anterior in short axis
E3 = np.cross(E1, E2)                      # right / inferior
L_LV = 82.0
U_MIN = -11.0


def to_local(P):
    d = P - M
    u = d @ E1
    x = d @ E2
    y = d @ E3
    rho = np.sqrt(x * x + y * y)
    th = np.arctan2(y, x)  # radians, 0 = anterior
    return u, rho, th


def from_local(u, rho, th):
    u = np.atleast_1d(u)
    return M + u[:, None] * E1 + (rho * np.cos(th))[:, None] * E2 + (rho * np.sin(th))[:, None] * E3


# ----------------------------------------------------------------------------- ventricular radial map
NU, NT = 480, 720
U_AX = np.linspace(U_MIN, L_LV + 2, NU)
T_AX = np.linspace(-np.pi, np.pi, NT, endpoint=False)


def lv_profile(u):
    t = np.clip(u / L_LV, 0, 1)
    R = 28.5 * (1.0 + 0.06 * np.sin(np.pi * np.clip(t * 1.7, 0, 1)))  # widest a little below the base
    r = R * np.power(np.clip(1 - np.power(t, 2.35), 0, 1), 0.5)
    cap = np.where(u < 0, np.sqrt(np.clip(1 - (u / -U_MIN) ** 2, 0, 1)), 1.0)
    r0 = 28.5
    return np.where(u < 0, r0 * cap, r)


def ang_d(a, b):
    return (a - b + np.pi) % (2 * np.pi) - np.pi


def groove_angles(u):
    """Anterior and posterior interventricular groove angles (rad) as functions of u."""
    t = np.clip(u / L_LV, 0, 1)
    ant = np.radians(-26 + 12 * t ** 1.5)     # moves slightly rightward toward the apical notch
    post = np.radians(150 - 20 * t ** 1.5)
    return ant, post


RV_PEAK = 21.0


def rv_height(u):
    t = np.clip(u / 74.0, 0, 1)
    base = np.where(u < 0, np.sqrt(np.clip(1 - (u / -U_MIN) ** 2, 0, 1)), 1.0)
    # v003 (Gate 2 correction): RV free-wall height raised from 16.5 to 21.0 mm so that the RV cavity in the
    # four-chamber section reaches a plausible basal diameter (was ~13 mm, reference 25-41 mm).
    return RV_PEAK * np.power(np.clip(1 - t ** 1.8, 0, 1), 0.75) * base


def build_radial_map(seed=3):
    U, T = np.meshgrid(U_AX, T_AX, indexing="ij")
    R = lv_profile(U)
    ant, post = groove_angles(U)
    # RV crescent between the anterior and posterior grooves (going through theta ~ +50 deg)
    span_c = 0.5 * (ant + post)
    half = 0.5 * (post - ant)
    d = ang_d(T, span_c)
    s = np.clip(1 - (np.abs(d) / half), 0, 1)
    # profile: rises over ~25 deg from the groove, broad plateau, acute margin pushed toward inferior side
    rise = 1 - np.power(1 - np.clip(s / 0.32, 0, 1), 2.2)
    skew = 1.0 + 0.10 * np.sin(d)          # slightly fuller toward the acute (right/inferior) margin
    H = rv_height(U) * rise * skew
    F = R + H
    # explicit groove depressions (arc-length gaussian, ~3 mm wide, ~1.6 mm deep, fading toward apex)
    tt = np.clip(U / L_LV, 0, 1)
    gdepth = 1.6 * (1 - tt ** 3)
    for g in (ant, post):
        arc = ang_d(T, g) * np.maximum(R, 5)
        F = F - gdepth * np.exp(-(arc / 3.2) ** 2)
    # obtuse margin of the LV is rounded; LV slightly elliptical in short axis
    F = F * (1 + 0.035 * np.cos(2 * (T - np.radians(200))) * (1 - tt))
    # gentle organic irregularity (low frequency)
    rng = np.random.default_rng(seed)
    nz = gaussian_filter(rng.standard_normal(F.shape), sigma=(18, 28), mode=("nearest", "wrap"))
    nz = nz / (np.abs(nz).max() + 1e-9)
    F = F + 0.9 * nz * (1 - tt ** 2)
    # soften crease: blur in arc-length a little
    F = gaussian_filter(F, sigma=(1.5, 2.5), mode=("nearest", "wrap"))
    F = np.maximum(F, 0)
    dFu = np.gradient(F, U_AX, axis=0)
    dFt = np.gradient(F, T_AX[1] - T_AX[0], axis=1)
    return F.astype(F32), dFu.astype(F32), dFt.astype(F32)


RAD_F, RAD_DU, RAD_DT = build_radial_map()


def _lookup(tab, u, th):
    iu = (u - U_AX[0]) / (U_AX[1] - U_AX[0])
    it = (th - T_AX[0]) / (T_AX[1] - T_AX[0])
    iu = np.clip(iu, 0, NU - 1)
    return map_coordinates(tab, [iu, it], order=1, mode="grid-wrap")


def ventricle_parts(P):
    """Returns (sdf_ventricles, s_rv) where s_rv in [0,1] says how much of the local radius is RV."""
    u, rho, th = to_local(P)
    F = _lookup(RAD_F, u, th)
    Fu = _lookup(RAD_DU, u, th)
    Ft = _lookup(RAD_DT, u, th)
    corr = 1.0 / np.sqrt(1 + Fu * Fu + (Ft / np.maximum(rho, 0.6 * F + 1.0)) ** 2)  # v003: bounded deep inside
    d = (rho - F) * corr
    # apex / base caps
    d = np.maximum(d, u - (L_LV + 1.5))
    d = np.maximum(d, U_MIN - u)
    return d.astype(F32), u, rho, th


# ----------------------------------------------------------------------------- primitives

class Prim:
    name = "prim"
    group = "other"
    k = 4.0

    def bbox(self):
        raise NotImplementedError

    def sdf(self, P):
        raise NotImplementedError


class Ventricles(Prim):
    name, group, k = "Ventricles", "vent", 0.0

    def __init__(self, diaphragm_z):
        self.dz = diaphragm_z

    def bbox(self):
        return np.array([-60, -70, -70.0]), np.array([75, 60, 50.0])

    def sdf(self, P):
        d, u, rho, th = ventricle_parts(P)
        # flattened diaphragmatic surface (tilted plane, lower anteriorly-left near apex)
        n = nrm([0.12, 0.18, -1.0])
        plane = (P - np.array([0, 0, self.dz])) @ n
        d = smax(d, plane.astype(F32), 9.0)
        return d


class Ellipsoid(Prim):
    def __init__(self, name, group, c, r, rot=None, k=4.0):
        self.name, self.group, self.k = name, group, k
        self.c = np.asarray(c, float)
        self.r = np.asarray(r, float)
        self.R = np.eye(3) if rot is None else rot

    def bbox(self):
        e = np.max(self.r) + 2
        return self.c - e, self.c + e

    def sdf(self, P):
        q = (P - self.c) @ self.R
        k0 = np.linalg.norm(q / self.r, axis=1)
        k1 = np.linalg.norm(q / (self.r * self.r), axis=1)
        return (k0 * (k0 - 1.0) / np.maximum(k1, 1e-6)).astype(F32)


def rot_z(deg):
    a = np.radians(deg)
    return np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])


def rot_x(deg):
    a = np.radians(deg)
    return np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])


def rot_y(deg):
    a = np.radians(deg)
    return np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])


class Tube(Prim):
    """Spline tube with varying radius. Optional open (cut + lumen) far end."""

    def __init__(self, name, group, ctrl, radii, k=4.0, step=1.0, open_end=False, wall=1.5,
                 open_len=14.0, flat=None):
        self.name, self.group, self.k = name, group, k
        self.pts = catmull(ctrl, step)
        self.rad = interp_radius(radii, len(self.pts))
        self.open_end = open_end
        self.wall = wall
        self.open_len = open_len
        self.flat = flat  # (axis_vector, factor): squash cross-section along a direction

    def bbox(self):
        r = self.rad.max() + 2
        return self.pts.min(0) - r, self.pts.max(0) + r

    def seg_sdf(self, P, a, b, ra, rb):
        ba = b - a
        pa = P - a
        h = np.clip(pa @ ba / ba.dot(ba), 0, 1)
        dd = pa - h[:, None] * ba
        if self.flat is not None:
            v, f = self.flat
            comp = dd @ v
            dd = dd + ((1.0 / f) - 1.0) * comp[:, None] * v[None, :]
        return np.linalg.norm(dd, axis=1) - (ra + (rb - ra) * h)

    def sdf(self, P, lumen=False):
        d = np.full(len(P), 1e3, F32)
        pts, rad = self.pts, self.rad
        for i in range(len(pts) - 1):
            a, b = pts[i], pts[i + 1]
            rr = max(rad[i], rad[i + 1]) + 2
            lo = np.minimum(a, b) - rr
            hi = np.maximum(a, b) + rr
            m = np.all((P >= lo) & (P <= hi), axis=1)
            if not m.any():
                continue
            ra, rb = rad[i], rad[i + 1]
            if lumen:
                ra, rb = ra - self.wall, rb - self.wall
            d[m] = np.minimum(d[m], self.seg_sdf(P[m], a, b, ra, rb))
        if self.open_end:
            t_end = nrm(pts[-1] - pts[-2])
            cut = (P - pts[-1]) @ t_end
            d = np.maximum(d, cut.astype(F32))
        return d

    def lumen_sdf(self, P):
        """Inner lumen only along the last open_len mm, extended beyond the cut."""
        pts = self.pts
        seglen = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        s = np.concatenate([[0], np.cumsum(seglen)])
        i0 = np.searchsorted(s, s[-1] - self.open_len)
        sub = Tube.__new__(Tube)
        sub.__dict__.update(self.__dict__)
        t_end = nrm(pts[-1] - pts[-2])
        sub.pts = np.vstack([pts[i0:], pts[-1] + t_end * 6.0])
        sub.rad = np.concatenate([self.rad[i0:], [self.rad[-1]]])
        sub.open_end = False
        d = sub.sdf(P, lumen=True)
        # lumen starts at i0: blunt start
        t0 = nrm(sub.pts[1] - sub.pts[0])
        d = np.maximum(d, ((sub.pts[0] - P) @ t0).astype(F32))
        return d


class Lobes(Prim):
    """Chain of overlapping ellipsoids along a path (appendage-like, crenellated)."""

    def __init__(self, name, group, centers, radii, flat=0.7, k=3.0, seed=0, normal=None):
        self.name, self.group, self.k = name, group, k
        self.items = []
        C = np.asarray(centers, float)
        for i, c in enumerate(C):
            t = nrm(C[min(i + 1, len(C) - 1)] - C[max(i - 1, 0)])
            nvec = nrm(normal) if normal is not None else nrm(np.cross(t, [0, 0, 1]))
            nvec = nrm(nvec - nvec.dot(t) * t)
            b = np.cross(t, nvec)
            R = np.stack([t, b, nvec], axis=1)
            r = radii[i]
            self.items.append(Ellipsoid(name, group, c, [r * 1.15, r, r * flat], R))
        self.inner_k = 5.0

    def bbox(self):
        los, his = zip(*[e.bbox() for e in self.items])
        return np.min(los, 0), np.max(his, 0)

    def sdf(self, P):
        d = None
        for e in self.items:
            v = e.sdf(P)
            d = v if d is None else smin(d, v, self.inner_k)
        return d


# ----------------------------------------------------------------------------- anatomy assembly

def make_components():
    C = []
    # diaphragmatic plane height: set a little above the lowest point of the ventricular mass
    C.append(Ventricles(diaphragm_z=-50.0))
    # RV outflow tract / infundibulum (smooth, conical)
    C.append(Tube("RV_Outflow_Tract", "vent", [(-8, -28, 8), (-6, -32, 20), (-2, -30, 31), (2, -25, 40)],
                  [15, 15, 14, 13], k=9.0))
    # Right atrium body (right border) + slight posterior tilt
    C.append(Ellipsoid("Right_Atrium", "atria", (-36, 9, 19), (18, 20, 25), rot_x(-12) @ rot_y(-10), k=3.5))
    # Right atrial appendage: broad triangular lobe over the aortic root
    C.append(Lobes("Right_Atrial_Appendage", "atria",
                   [(-37, -3, 27), (-31, -12, 31), (-24, -18, 34), (-17, -22, 36), (-12, -24, 37)],
                   [12.5, 11, 9.0, 6.8, 4.5], flat=0.42, k=3.0, normal=(-0.35, -1.0, 0.25)))
    # Left atrium (posterior)
    C.append(Ellipsoid("Left_Atrium", "atria", (2, 34, 26), (27, 17, 19), rot_z(-4), k=3.5))
    # Left atrial appendage: hooked, crenellated, to the left of the pulmonary trunk
    C.append(Lobes("Left_Atrial_Appendage", "atria",
                   [(22, 24, 35), (32, 13, 35), (35, 1, 33), (30, -9, 30), (22, -14, 28)],
                   [9.0, 9.5, 8.5, 7.0, 5.0], flat=0.55, k=2.5, normal=(1.0, -0.35, 0.25)))
    # Aortic root (blends into LV base) + ascending aorta, arch, descending aorta
    C.append(Tube("Aortic_Root", "artery", [(-3, 6, 14), (-8, -1, 24), (-11, -4, 30), (-13, -6, 37), (-15, -7, 45)],
                  [11, 13, 15.5, 16, 14.2], k=6.0))
    C.append(Tube("Aorta", "artery",
                  [(-15, -7, 45), (-18, -8, 62), (-16, -4, 80), (-8, 8, 92), (6, 28, 96), (16, 48, 90),
                   (19, 64, 74), (20, 68, 54)],
                  # v002: descending aorta cut as a short specimen stub below the arch (was carried to z=-48,
                  # which hid the left atrium, crux and posterior interventricular groove in the posterior view)
                  [14.2, 14.5, 14, 13, 12.5, 12, 11.5, 11], k=1.0, step=1.5, open_end=True, wall=2.0,
                  open_len=16))
    # arch branches (right to left)
    C.append(Tube("Brachiocephalic_Trunk", "artery", [(-8, 9, 96), (-14, 6, 112), (-22, 2, 128), (-27, 0, 140)],
                  [8, 7, 6.6, 6.4], k=3.0, open_end=True, wall=1.3, open_len=10))
    C.append(Tube("Left_Common_Carotid", "artery", [(2, 21, 100), (4, 22, 118), (5, 23, 138)],
                  [5.2, 4.6, 4.4], k=2.5, open_end=True, wall=1.0, open_len=10))
    C.append(Tube("Left_Subclavian", "artery", [(11, 34, 98), (18, 39, 116), (25, 42, 135)],
                  [6.0, 5.4, 5.2], k=2.5, open_end=True, wall=1.1, open_len=10))
    # pulmonary trunk from the infundibulum, bifurcation, branch arteries
    C.append(Tube("Pulmonary_Trunk", "artery", [(2, -25, 40), (5, -17, 55), (7, -4, 64), (8, 4, 67)],
                  [13, 13, 12.5, 12], k=4.0))
    C.append(Tube("Right_Pulmonary_Artery", "artery", [(8, 4, 67), (-8, 22, 64), (-30, 30, 62), (-60, 33, 60)],
                  [10.5, 10, 9.5, 9.2], k=3.0, open_end=True, wall=1.2, open_len=12))
    C.append(Tube("Left_Pulmonary_Artery", "artery", [(8, 4, 67), (24, 16, 72), (44, 26, 72), (58, 31, 70)],
                  [10.5, 10, 9.4, 9.0], k=3.0, open_end=True, wall=1.2, open_len=12))
    # systemic veins
    C.append(Tube("Superior_Vena_Cava", "vein", [(-42, 8, 34), (-44, 5, 58), (-45, 3, 80), (-45, 3, 100)],
                  [10.5, 10, 10, 10], k=5.0, open_end=True, wall=1.0, open_len=12))
    C.append(Tube("Inferior_Vena_Cava", "vein", [(-34, 16, 4), (-33, 22, -14), (-32, 25, -36)],
                  [11.5, 11.5, 11.5], k=5.0, open_end=True, wall=1.0, open_len=12))
    # pulmonary veins (two right, two left)
    C.append(Tube("Right_Superior_Pulmonary_Vein", "vein", [(-14, 37, 33), (-30, 43, 38), (-48, 47, 41), (-58, 49, 42)],
                  [8.0, 7.5, 7.2, 7.0], k=4.0, open_end=True, wall=1.0, open_len=8))
    C.append(Tube("Right_Inferior_Pulmonary_Vein", "vein", [(-14, 40, 17), (-30, 46, 13), (-46, 50, 11), (-56, 52, 10)],
                  [8.0, 7.5, 7.0, 6.8], k=4.0, open_end=True, wall=1.0, open_len=8))
    C.append(Tube("Left_Superior_Pulmonary_Vein", "vein", [(20, 38, 35), (36, 44, 40), (52, 48, 42), (60, 50, 43)],
                  [8.0, 7.4, 7.0, 6.8], k=4.0, open_end=True, wall=1.0, open_len=8))
    C.append(Tube("Left_Inferior_Pulmonary_Vein", "vein", [(20, 40, 18), (36, 46, 14), (50, 50, 12), (58, 52, 11)],
                  [7.6, 7.0, 6.6, 6.4], k=4.0, open_end=True, wall=1.0, open_len=8))
    return C


COMPONENTS = make_components()
NOISE = ValueNoise(11)
NOISE2 = ValueNoise(29)
BOUNDS = (np.array([-72.0, -60.0, -55.0]), np.array([72.0, 86.0, 146.0]))


def surface_noise(P):
    """Low-amplitude organic surface variation (mm)."""
    return (0.45 * NOISE.fbm(P, 14.0, 3) + 0.12 * NOISE2(P, 3.5)).astype(F32)


# ----------------------------------------------------------------------------- field evaluation

def field_points(P, comps=COMPONENTS, with_noise=True, return_parts=False):
    """Full heart field at arbitrary points (no bbox shortcuts). P: (N,3) mm."""
    P = np.asarray(P, F32)
    parts = {}
    f = None
    for c in comps:
        d = c.sdf(P)
        parts[c.name] = d
        f = d if f is None else smin(f, d, c.k)
    for c in comps:
        if isinstance(c, Tube) and c.open_end:
            f = np.maximum(f, -c.lumen_sdf(P))
    if with_noise:
        f = f + surface_noise(P)
    if return_parts:
        return f, parts
    return f


def field_grid(res, comps=COMPONENTS, bounds=BOUNDS, log=print):
    lo, hi = bounds
    xs = np.arange(lo[0], hi[0] + res, res, dtype=F32)
    ys = np.arange(lo[1], hi[1] + res, res, dtype=F32)
    zs = np.arange(lo[2], hi[2] + res, res, dtype=F32)
    shape = (len(xs), len(ys), len(zs))
    log(f"grid {shape} = {np.prod(shape)/1e6:.1f} M voxels @ {res} mm")
    f = np.full(shape, 1e3, F32)

    def sl(c):
        b0, b1 = c.bbox()
        m = c.k + 3
        i0 = np.clip(((b0 - m - lo) / res).astype(int), 0, np.array(shape) - 1)
        i1 = np.clip(((b1 + m - lo) / res).astype(int) + 2, 0, np.array(shape))
        return tuple(slice(a, b) for a, b in zip(i0, i1))

    def pts(s):
        X, Y, Z = np.meshgrid(xs[s[0]], ys[s[1]], zs[s[2]], indexing="ij")
        return np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)

    for c in comps:
        s = sl(c)
        P = pts(s)
        d = c.sdf(P).reshape(f[s].shape)
        f[s] = smin(f[s], d, c.k) if c.k > 0 else np.minimum(f[s], d)
        log(f"  + {c.name}")
    for c in comps:
        if isinstance(c, Tube) and c.open_end:
            lt = Tube.__new__(Tube); lt.__dict__.update(c.__dict__)
            s = sl(c)
            P = pts(s)
            d = c.lumen_sdf(P).reshape(f[s].shape)
            f[s] = np.maximum(f[s], -d)
    # surface noise only in the narrow band
    band = np.abs(f) < 3.0
    idx = np.nonzero(band)
    P = np.stack([xs[idx[0]], ys[idx[1]], zs[idx[2]]], 1)
    f[idx] += surface_noise(P)
    return f, (xs, ys, zs)


def grad_points(P, h=0.25, fn=field_points):
    g = np.zeros_like(P, dtype=np.float64)
    for i in range(3):
        e = np.zeros(3); e[i] = h
        g[:, i] = (fn(P + e) - fn(P - e)) / (2 * h)
    return g


def project_to_surface(P, iters=6, fn=field_points):
    P = np.asarray(P, np.float64).copy()
    for _ in range(iters):
        f = fn(P).astype(np.float64)
        g = grad_points(P, fn=fn)
        gn2 = np.maximum((g * g).sum(1), 1e-6)
        P = P - (f / gn2)[:, None] * g
    return P


def surface_normal(P, fn=field_points):
    g = grad_points(P, fn=fn)
    return g / np.linalg.norm(g, axis=1, keepdims=True)


def ray_surface(origin, direction, rmax=80.0, fn=field_points, step=0.5):
    """Outermost surface hit along rays origin + t*dir, marching inward from rmax. Vectorised over rays."""
    origin = np.atleast_2d(origin).astype(np.float64)
    direction = np.atleast_2d(direction).astype(np.float64)
    if len(origin) == 1 and len(direction) > 1:
        origin = np.repeat(origin, len(direction), 0)
    hit = np.full(len(direction), np.nan)
    prev = None
    for t in np.arange(rmax, 0, -step):
        f = fn(origin + direction * t).astype(np.float64)
        if prev is not None:
            m = np.isnan(hit) & (prev > 0) & (f <= 0)
            a = prev[m] / (prev[m] - f[m] + 1e-12)
            hit[m] = t + step - a * step
        prev = f
    return origin + direction * np.nan_to_num(hit, nan=0.0)[:, None], hit
