"""AMS Anatomy - Organ 001 Heart - Stage 4: volumetric internal chamber reconstruction.

Turns the approved external field (ams_heart_field, Gate 1 v002) into a volumetric organ:
    tissue = max(external_solid, -cavities)
Cavities are designed per chamber in the LV local frame (u along base->apex, rho, theta) or as
ellipsoids/tubes, then constrained so that
  * every chamber keeps a minimum wall to the epicardial surface (guard against perforation),
  * the right and left heart never communicate (septa keep a set thickness; thin only at the
    fossa ovalis and the membranous septum),
  * atria and ventricles communicate only through the tricuspid and mitral orifices,
  * the aortic and pulmonary lumens connect to their ventricles only at the valve rings.
Units mm, LPS axes (+X patient left, +Y posterior, +Z superior). All dimensions are reference-based
approximations (see 02_Anatomical_Research), not measurements.
"""
import numpy as np
import ams_heart_field as H
from ams_heart_field import (F32, nrm, smin, smax, to_local, from_local, E1, E2, E3, M, L_LV, lv_profile,
                             groove_angles, rv_height, _lookup, RAD_F, RAD_DU, RAD_DT, Tube, Ellipsoid, Lobes,
                             ValueNoise, catmull)

COMPS = {c.name: c for c in H.COMPONENTS}


# ----------------------------------------------------------------------------- external solid (no lumen cut, no noise)

def solid_field(P):
    f = None
    for c in H.COMPONENTS:
        d = c.sdf(P)
        f = d if f is None else smin(f, d, c.k)
    return f


# ----------------------------------------------------------------------------- landmarks (approximate)
M_MV = M - 5.0 * E2                       # mitral orifice centre: a little posterior of the frame origin
AX_MV = nrm(E1 * 1.0 + 0.10 * E2)         # mitral flow axis (atrium -> ventricle)
AO_ANN = np.array([-8.0, -1.0, 24.0])     # aortic basal ring centre (cusp nadirs)
AO_STJ = np.array([-15.0, -7.0, 45.0])    # sinotubular junction centre
AX_AO = nrm(AO_STJ - AO_ANN)


def _tv_centre():
    u, rho, th = -3.0, 35.5, np.radians(64.0)
    return from_local(np.array([u]), np.array([rho]), np.array([th]))[0]


TV_C = _tv_centre()                        # tricuspid orifice centre
AX_TV = nrm(E1 * 1.0 - 0.25 * nrm(np.cross(E1, np.cross(TV_C - M, E1))))
PV_C = np.array([1.5, -26.0, 39.0])        # pulmonary valve (top of infundibulum)


def local_r_ell(u, th):
    t = np.clip(u / L_LV, 0, 1)
    return 1 + 0.035 * np.cos(2 * (th - np.radians(200))) * (1 - t)


# ----------------------------------------------------------------------------- cavity primitives

class Cav:
    """Cavity: sdf(P) negative inside. group = side/compartment label."""
    name = "cav"
    group = "?"

    def bbox(self):
        raise NotImplementedError


class LVCavity(Cav):
    name, group = "LV_Cavity", "LV"
    Lc, Rc, u_top = 77.5, 20.0, -3.0

    def r(self, u):
        t = np.clip(u / self.Lc, 0, 1)
        return self.Rc * np.power(np.clip(1 - np.power(t, 2.2), 0, 1), 0.5)

    def bbox(self):
        pts = from_local(np.array([-6, 0, 40, 78.0]), np.array([0, 0, 0, 0.0]), np.zeros(4))
        return pts.min(0) - 26, pts.max(0) + 26

    def sdf(self, P):
        u, rho, th = to_local(P)
        r = self.r(u) * local_r_ell(u, th)
        du = 1e-2
        dr = (self.r(u + du) - self.r(u - du)) / (2 * du)
        d = (rho - r) / np.sqrt(1 + dr * dr)
        d = smax(d, (self.u_top - u).astype(F32), 7.0)
        return d.astype(F32)


class RVCavity(Cav):
    """Crescent between the septum (LV outer radius) and the RV free wall (outer map minus wall)."""
    name, group = "RV_Cavity", "RV"
    wall = 3.6

    def bbox(self):
        return np.array([-60, -70, -55.0]), np.array([60, 40, 40.0])

    def sdf(self, P):
        u, rho, th = to_local(P)
        F = _lookup(RAD_F, u, th)
        Fu = _lookup(RAD_DU, u, th)
        Rs = lv_profile(u) * local_r_ell(u, th) + 0.4
        corr = 1.0 / np.sqrt(1 + Fu * Fu)
        d_out = (rho - (F - self.wall)) * corr
        d_in = Rs - rho
        d = np.maximum(d_out, d_in)
        d = np.maximum(d, -4.5 - u)          # roof near the AV junction (opened by the tricuspid orifice)
        return d.astype(F32)


class TubeCav(Cav):
    def __init__(self, name, group, ctrl, radii, step=0.8, ext_start=0.0, ext_end=0.0, trefoil=None):
        self.name, self.group = name, group
        P = np.asarray(ctrl, float)
        if ext_start:
            P = np.vstack([P[0] - ext_start * nrm(P[1] - P[0]), P])
            radii = [radii[0]] + list(radii)
        if ext_end:
            P = np.vstack([P, P[-1] + ext_end * nrm(P[-1] - P[-2])])
            radii = list(radii) + [radii[-1]]
        self.t = Tube(name, group, P, radii, k=0, step=step)
        self.trefoil = trefoil

    def bbox(self):
        return self.t.bbox()

    def sdf(self, P):
        d = self.t.sdf(P)
        return d.astype(F32)


class EllCav(Cav):
    def __init__(self, name, group, c, r, rot=None):
        self.name, self.group = name, group
        self.e = Ellipsoid(name, group, c, r, rot)

    def bbox(self):
        return self.e.bbox()

    def sdf(self, P):
        return self.e.sdf(P)


class LobeCav(Cav):
    def __init__(self, name, group, lobes, shrink, k=4.0):
        self.name, self.group = name, group
        self.items = [Ellipsoid(name, group, e.c, np.maximum(e.r - shrink, 1.0), e.R) for e in lobes.items]
        self.k = k

    def bbox(self):
        los, his = zip(*[e.bbox() for e in self.items])
        return np.min(los, 0), np.max(his, 0)

    def sdf(self, P):
        d = None
        for e in self.items:
            v = e.sdf(P)
            d = v if d is None else smin(d, v, self.k)
        return d


class OrificeCav(Cav):
    """Elliptic cylinder orifice (valve ring) around centre c, axis a, semi-axes (ra along e_major, rb), half-height h."""

    def __init__(self, name, group, c, a, e_major, ra, rb, h, h_atr=None):
        self.name, self.group = name, group
        self.h_atr = h if h_atr is None else h_atr
        self.c, self.a = np.asarray(c, float), nrm(a)
        e1 = np.asarray(e_major, float)
        e1 = nrm(e1 - e1.dot(self.a) * self.a)
        self.e1, self.e2 = e1, np.cross(self.a, e1)
        self.ra, self.rb, self.h = ra, rb, h

    def bbox(self):
        r = max(self.ra, self.rb, self.h, self.h_atr) + 3
        return self.c - r, self.c + r

    def radial(self, P):
        q = P - self.c
        x, y, z = q @ self.e1, q @ self.e2, q @ self.a
        k = np.sqrt((x / self.ra) ** 2 + (y / self.rb) ** 2) + 1e-9
        return (k - 1) * min(self.ra, self.rb), z

    def sdf(self, P):
        rr, z = self.radial(P)
        zc = 0.5 * (self.h - self.h_atr)
        hh = 0.5 * (self.h + self.h_atr)
        return np.maximum(rr, np.abs(z - zc) - hh).astype(F32)


class SinusRootCav(Cav):
    """Arterial root lumen with three sinuses (trefoil bulge between the basal ring and the STJ).
    z along the root axis from c0; radius = profile(z) * (1 + amp * bump(z) * lobes(phi))."""

    def __init__(self, name, group, c0, c1, prof_z, prof_r, phi0, amp, ext=(2.0, 2.0)):
        self.name, self.group = name, group
        self.c0, self.c1 = np.asarray(c0, float), np.asarray(c1, float)
        self.a = nrm(self.c1 - self.c0)
        self.Lz = float(np.linalg.norm(self.c1 - self.c0))
        b = np.cross(self.a, [0.0, 0.0, 1.0]) if abs(self.a[2]) < 0.9 else np.cross(self.a, [1.0, 0, 0])
        self.b1 = nrm(b)
        self.b2 = np.cross(self.a, self.b1)
        self.prof_z, self.prof_r = np.asarray(prof_z, float), np.asarray(prof_r, float)
        self.phi0, self.amp, self.ext = phi0, amp, ext

    def frame_angle(self, v):
        v = np.asarray(v, float) - np.dot(v, self.a) * self.a
        return float(np.arctan2(v @ self.b2, v @ self.b1))

    def radius(self, z, phi):
        zeta = np.clip(z / self.Lz, 0, 1)
        r = np.interp(zeta, self.prof_z, self.prof_r)
        bump = np.power(np.sin(np.pi * zeta), 1.3)
        lobes = 0.5 + 0.5 * np.cos(3.0 * (phi - self.phi0))
        return r * (1.0 + self.amp * bump * lobes)

    def point(self, z, phi, dr=0.0):
        r = self.radius(np.asarray(z, float), np.asarray(phi, float)) + dr
        return (self.c0 + np.multiply.outer(z, self.a) + np.multiply.outer(r * np.cos(phi), self.b1)
                + np.multiply.outer(r * np.sin(phi), self.b2))

    def bbox(self):
        r = self.prof_r.max() * (1 + self.amp) + 3
        p = np.vstack([self.c0 - self.ext[0] * self.a, self.c1 + self.ext[1] * self.a])
        return p.min(0) - r, p.max(0) + r

    def sdf(self, P):
        q = P - self.c0
        z = q @ self.a
        x, y = q @ self.b1, q @ self.b2
        rr = np.sqrt(x * x + y * y)
        R = self.radius(z, np.arctan2(y, x))
        d = (rr - R) * 0.92
        d = np.maximum(d, np.maximum(-self.ext[0] - z, z - self.Lz - self.ext[1]))
        return d.astype(F32)


# ----------------------------------------------------------------------------- chamber definitions

def vessel_lumen(name, group, wall, ext_end=6.0, ext_start=0.0, ctrl=None, radii=None):
    c = COMPS[name]
    pts = np.asarray(ctrl if ctrl is not None else c.pts, float)
    rad = np.asarray(radii if radii is not None else c.rad, float)
    if ctrl is None:  # c.pts is already resampled: thin it to control-like spacing
        idx = np.unique(np.r_[np.arange(0, len(pts), 6), len(pts) - 1])
        pts, rad = pts[idx], rad[idx]
    return TubeCav(name + "_Lumen", group, pts, list(np.maximum(rad - wall, 1.0)), ext_start=ext_start, ext_end=ext_end)


# ----------------------------------------------------------------------------- arterial roots and ostia
LM_START = np.array([4.8, 0.9, 38.0])      # left main coronary origin (Gate 1 path start)
RCA_START = np.array([-17.8, -26.4, 29.4])   # right coronary origin (v003 path start)
CS_END = np.array([-23.1, 25.5, 3.9])       # coronary sinus end at the right atrium
PV_TOP = np.array([5.0, -17.0, 55.0])


def aortic_root():
    a = SinusRootCav("Aortic_Root_Sinus_Lumen", "AO", AO_ANN, AO_STJ, [0, 0.3, 0.55, 0.8, 1.0],
                     [10.8, 12.0, 12.4, 12.2, 12.0], 0.0, 0.14, ext=(2.0, 3.0))
    a.phi0 = a.frame_angle(RCA_START - AO_ANN)      # right coronary sinus centred on the RCA origin
    return a


def pulmonary_root():
    p = SinusRootCav("Pulmonary_Root_Sinus_Lumen", "PA", PV_C, PV_C + 15.0 * nrm(PV_TOP - PV_C), [0, 0.4, 0.8, 1.0],
                     [10.3, 10.9, 10.9, 10.8], 0.0, 0.08, ext=(1.5, 2.0))
    p.phi0 = p.frame_angle(np.array([0.0, -1.0, 0.0]))   # anterior sinus faces anteriorly
    return p


def make_cavities():
    C = []
    # ---- ventricles
    C.append(LVCavity())
    C.append(RVCavity())
    # RV outflow tract (smooth infundibulum) up to the pulmonary valve
    C.append(TubeCav("RVOT_Cavity", "RV", [(-9, -24, 4), (-8, -28, 8), (-6, -32, 20), (-2, -30.5, 31), PV_C],
                     [10.5, 11.0, 11.0, 10.6, 10.2]))
    # LV outflow tract: from the anterior-basal LV cavity to the aortic basal ring
    lvot_lo = M + 9.0 * E1 + 6.0 * E2
    C.append(TubeCav("LVOT_Cavity", "LV", [lvot_lo, 0.5 * (lvot_lo + AO_ANN) + 1.5 * E2, AO_ANN], [11.0, 10.6, 10.6]))
    # ---- atria
    ra = COMPS["Right_Atrium"]
    C.append(EllCav("RA_Cavity", "RA", ra.c + np.array([1.0, 1.0, 0.0]), ra.r - 2.2, ra.R))
    C.append(LobeCav("RAA_Cavity", "RA", COMPS["Right_Atrial_Appendage"], 1.9, k=4.0))
    # RA vestibule down to the tricuspid orifice
    C.append(TubeCav("RA_Vestibule", "RA", [ra.c + np.array([2.0, -2.0, -6.0]), TV_C - 6.0 * AX_TV, TV_C - 1.0 * AX_TV],
                     [12.0, 12.5, 12.5]))
    la = COMPS["Left_Atrium"]
    C.append(EllCav("LA_Cavity", "LA", la.c, la.r - 2.4, la.R))
    C.append(LobeCav("LAA_Cavity", "LA", COMPS["Left_Atrial_Appendage"], 1.6, k=3.0))
    C.append(TubeCav("LA_Vestibule", "LA", [la.c + np.array([-1.0, -6.0, -3.0]), M_MV - 7.0 * AX_MV, M_MV - 1.0 * AX_MV],
                     [13.5, 14.0, 14.0]))
    # ---- valve orifices (opened through the fibrous annulus; leaflets are separate meshes)
    C.append(OrificeCav("Mitral_Orifice", "LV", M_MV, AX_MV, np.cross(AX_MV, AO_ANN - M_MV), 15.0, 11.5, 4.5, h_atr=11.0))
    C.append(OrificeCav("Tricuspid_Orifice", "RV", TV_C, AX_TV, np.cross(AX_TV, TV_C - M), 15.5, 12.0, 4.5, h_atr=10.0))
    # ---- great vessel lumens (continuous through the whole vessel, open at the cut ends)
    C.append(aortic_root())
    C.append(pulmonary_root())
    # coronary ostia: short lumens from the left and right sinuses into the coronary artery origins
    ar = C[-2]
    # v004 (Stage 7): ostium radius = coronary lumen radius (outer radius x LUMEN_RATIO), so the hollow artery joins it
    for nm, tgt, rr in (("Left_Coronary_Ostium_Lumen", LM_START, 1.70), ("Right_Coronary_Ostium_Lumen", RCA_START, 1.46)):
        phi = ar.frame_angle(tgt - ar.c0)
        p0 = ar.point(0.55 * ar.Lz, phi, -2.0)
        C.append(TubeCav(nm, "AO", [p0, 0.5 * (p0 + tgt), tgt], [rr, rr, rr * 0.95], ext_end=1.0))
    # coronary sinus ostium: opening in the RA floor between the IVC and the tricuspid orifice
    ivc = COMPS["Inferior_Vena_Cava"].pts
    i_m = ivc[np.argmin(np.linalg.norm(ivc - COMPS["Right_Atrium"].c, axis=1))]
    cs_in = i_m + 0.45 * (TV_C - i_m) + np.array([0.0, 3.0, 2.0])
    # v004 (Stage 7): fossa ovalis depression on the RA side, so the septal rule thins the fossa floor to ~1.1-1.5 mm
    zf = nrm(IAS_NORMAL); xf = nrm(np.cross(zf, [0, 0, 1.0])); yf = np.cross(zf, xf)
    C.append(EllCav("Fossa_Ovalis_Depression", "RA", FOSSA_C - 2.65 * zf, (6.5, 7.5, 4.2), np.stack([xf, yf, zf], 1)))
    C.append(TubeCav("Coronary_Sinus_Ostium_Lumen", "RA", [cs_in, 0.5 * (cs_in + CS_END), CS_END], [4.6, 4.4, 4.0], ext_end=2.0))
    C.append(vessel_lumen("Aorta", "AO", 2.0, ext_end=6.0, ext_start=1.0))
    for n in ("Brachiocephalic_Trunk", "Left_Common_Carotid", "Left_Subclavian"):
        C.append(vessel_lumen(n, "AO", COMPS[n].wall, ext_end=6.0, ext_start=2.0))
    C.append(TubeCav("Pulmonary_Trunk_Lumen", "PA", [PV_C - 1.0 * nrm(np.array([5, -17, 55.0]) - PV_C), PV_C, (5, -17, 55), (7, -4, 64), (8, 4, 67)],
                     [10.2, 10.4, 11.0, 10.6, 10.2]))
    for n in ("Right_Pulmonary_Artery", "Left_Pulmonary_Artery"):
        C.append(vessel_lumen(n, "PA", 1.4, ext_end=6.0, ext_start=2.0))
    for n in ("Superior_Vena_Cava", "Inferior_Vena_Cava"):
        C.append(vessel_lumen(n, "RA", 1.2, ext_end=6.0, ext_start=3.0))
    for n in ("Right_Superior_Pulmonary_Vein", "Right_Inferior_Pulmonary_Vein",
              "Left_Superior_Pulmonary_Vein", "Left_Inferior_Pulmonary_Vein"):
        C.append(vessel_lumen(n, "LA", 1.1, ext_end=6.0, ext_start=3.0))
    return C


# compartments and which may touch
SIDE = {"RA": "R", "RV": "R", "PA": "R", "LA": "L", "LV": "L", "AO": "L"}
OPEN_VESSEL = {"AO", "PA"}
GUARD_W = {"LV": 2.5, "RV": 2.4, "RA": 1.6, "LA": 1.7}   # min wall to epicardium (vessel lumens unguarded)


# ----------------------------------------------------------------------------- combination rules
# (target group, against group, minimum separating tissue thickness in mm)
PAIR_RULES = [("RA", "RV", 3.5), ("LA", "LV", 3.5), ("LA", "AO", 2.4), ("RA", "PA", 2.5), ("RV", "PA", 0.0)]
SEP_RL = 3.2              # right-left separation (atrial septum thickness where the cavities meet)


ROOT_GUARD = {"Aortic_Root_Sinus_Lumen": 1.3, "Pulmonary_Root_Sinus_Lumen": 1.3}


def is_open_lumen(c):
    return c.name.endswith("_Lumen")


def septal_thickness(P):
    """Right/left separating thickness map: thin at the fossa ovalis and the membranous septum."""
    t = np.full(len(P), SEP_RL, F32)
    for c, (r0, r1), tmin in ((FOSSA_C, FOSSA_R, 1.1), (MEMB_C, MEMB_R, 1.5)):
        d = np.linalg.norm(P - c, axis=1)
        w = np.clip((r1 - d) / (r1 - r0), 0, 1)
        w = w * w * (3 - 2 * w)
        t = t * (1 - w) + tmin * w
    return t


FOSSA_C = np.array([-16.7, 10.3, 12.35])  # v004: mid-septum centre of the RA-LA contact, away from the epicardium
FOSSA_R = (5.0, 8.0)
IAS_NORMAL = np.array([0.972, 0.232, -0.027])  # v004: RA -> LA, normal of the septal contact (interior part)
MEMB_C = AO_ANN + np.array([-1.0, 5.0, -6.0])
MEMB_R = (3.0, 6.0)


ORIF_SIDE = {"Mitral_Orifice": ("L", "LV", "LA"), "Tricuspid_Orifice": ("R", "RV", "RA")}


def cavity_parts(P, cavs, fs=None):
    """Per-group cavity sdf after guards and separation rules."""
    if fs is None:
        fs = solid_field(P)
    G, OR = {}, {}
    for c in cavs:
        d = c.sdf(P)
        if not is_open_lumen(c):
            d = np.maximum(d, fs + GUARD_W.get(c.group, 2.0))
        elif c.name in ROOT_GUARD:
            d = np.maximum(d, fs + ROOT_GUARD[c.name])
        if isinstance(c, OrificeCav):
            OR[c.name] = d
            continue
        G[c.group] = d if c.group not in G else smin(G[c.group], d, 2.5)
    for tgt, ag, t in PAIR_RULES:
        if t > 0 and tgt in G and ag in G:
            G[tgt] = np.maximum(G[tgt], t - G[ag])
    # valve orifices join the atrium and ventricle on their own side
    for n, d in OR.items():
        side, v, a = ORIF_SIDE[n]
        G[v] = smin(G[v], d, 3.0)
        G[a] = smin(G[a], d, 3.0)
    left = np.minimum.reduce([G[g] for g in G if SIDE.get(g) == "L"])
    tsep = septal_thickness(P)
    for g in list(G):
        if SIDE.get(g) == "R":
            G[g] = np.maximum(G[g], tsep - left)
    return G, fs


def tissue_points(P, cavs, noise=False):
    G, fs = cavity_parts(P, cavs)
    C = np.minimum.reduce(list(G.values()))
    f = np.maximum(fs, -C)
    return f, G, fs
