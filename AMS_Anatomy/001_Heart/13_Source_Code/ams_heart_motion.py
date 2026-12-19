"""AMS Heart - Stage 11 cardiac-cycle motion model (pure numpy, no Blender).

Everything here is an illustrative kinematic model, not a biomechanical simulation.
Units: mm, ms. Frame: the cardiac frame of ams_heart_field (M, E1 base->apex, E2 anterior, E3 = E1 x E2).
Rest geometry (the Gate 3 master) is taken as END-DIASTOLE: valves closed, ventricles relaxed, no twist.

Motion is split into independent modes. Each mode is a displacement field evaluated at the rest position;
in Blender each mode becomes one relative shape key and the shared clock drives its value:
  contract : ventricular contraction at end-systole (c = 1): longitudinal shortening (base descends toward a
             nearly fixed apex), circumferential shortening, near-incompressible radial wall thickening,
             RV free-wall bellows motion; atria, AV plane and great-vessel roots are pulled with the base.
  twist    : LV torsion at end-systole (tau = 1): apex counter-clockwise, base clockwise as seen from the apex.
  atrial   : atrial contraction (a = 1, negative values = atrial reservoir expansion).
  pulse    : great-artery wall expansion at peak pressure (p = 1).
  av_open  : mitral and tricuspid leaflets fully open (built in the Blender script from leaflet geometry).
  sl_open  : aortic and pulmonary cusps fully open.
"""
import numpy as np
import ams_heart_field as H

F32 = np.float32

# ----------------------------------------------------------------------------- parameters (documented)
P = dict(
    T_MS=800.0,                 # 75 BPM
    FPS=60,
    LONG_SHORT=0.15,            # LV long-axis shortening fraction at end-systole (base descent ~12 mm)
    EPI_SHORT=0.092,            # LV epicardial radial shortening fraction
    RV_BELLOWS=0.32,            # fraction of RV crescent height lost at end-systole
    RV_WALL_THICKEN=0.35,       # RV free-wall thickening fraction
    BASE_RADIAL=0.30,           # fraction of the radial motion kept at the AV plane
    CAVITY_POW=1.6,             # radial profile for structures inside the LV cavity (papillary muscles)
    TWIST_BASE_DEG=-4.0,        # base rotation at end-systole (clockwise seen from apex)
    TWIST_APEX_DEG=11.0,        # apex rotation at end-systole (counter-clockwise seen from apex)
    ATRIAL_SHORT=0.11,          # atrial body radial contraction fraction (a = 1)
    APPENDAGE_SHORT=0.17,       # appendage contraction fraction
    ATRIAL_ROOF_U=-45.0,        # above this u (toward the base) the atria are pulled with the base
    VESSEL_ATTACH_MM=15.0,      # decay length of base pull along the great vessels
    PULSE_MAIN=0.05,            # radial expansion of aorta / pulmonary trunk / branch PAs at p = 1
    PULSE_BRANCH=0.03,          # arch branches
    BLEND_MM=2.0,               # soft region blending width
)

# ----------------------------------------------------------------------------- shared clock waveforms
# Phase times (ms) from the start of the P wave. Wiggers-style timing at 75 BPM (representative values):
PHASES = [
    ("Atrial systole", 0, 100),
    ("Isovolumetric contraction", 100, 150),
    ("Rapid ejection", 150, 270),
    ("Reduced ejection", 270, 420),
    ("Isovolumetric relaxation", 420, 500),
    ("Rapid filling", 500, 620),
    ("Reduced filling (diastasis)", 620, 800),
]
EVENTS = {"AV valves close (S1)": 100, "Semilunar valves open": 150, "Semilunar valves close (S2)": 420,
          "AV valves open": 500}

# Each waveform: list of (ms, value). Periodic over T_MS (value at 0 must equal value at 800).
WAVES = {
    # ventricular contraction state: 0 = end-diastole, 1 = end-systole. Mirrors (EDV - V) / SV.
    "contract": [(0, 0.20), (50, 0.12), (100, 0.0), (125, 0.01), (150, 0.03), (200, 0.36), (270, 0.72),
                 (340, 0.92), (420, 1.0), (460, 0.99), (500, 0.97), (560, 0.62), (620, 0.30), (700, 0.23),
                 (800, 0.20)],
    "twist": [(0, 0.03), (100, 0.0), (150, 0.15), (270, 0.62), (420, 1.0), (460, 0.80), (500, 0.55),
              (560, 0.22), (650, 0.06), (800, 0.03)],
    "atrial": [(0, 0.0), (40, 0.55), (80, 1.0), (110, 0.45), (150, 0.0), (300, -0.40), (450, -0.62),
               (500, -0.60), (560, -0.12), (650, 0.0), (800, 0.0)],
    "pulse": [(0, 0.06), (100, 0.02), (150, 0.0), (230, 0.82), (300, 1.0), (400, 0.80), (420, 0.74),
              (440, 0.80), (600, 0.35), (800, 0.06)],
    "av_open": [(0, 0.70), (30, 1.0), (80, 0.85), (100, 0.0), (500, 0.0), (530, 1.0), (620, 0.85),
                (700, 0.65), (800, 0.70)],
    "sl_open": [(0, 0.0), (150, 0.0), (172, 1.0), (300, 0.95), (400, 0.72), (420, 0.0), (800, 0.0)],
}


def wave(name, t_ms):
    pts = np.array(WAVES[name], float)
    t = np.mod(np.asarray(t_ms, float), P["T_MS"])
    return np.interp(t, pts[:, 0], pts[:, 1])


def smooth_wave(name, t_ms, k=6):
    """Monotone-cubic (PCHIP) smooth version used for previews; Blender uses auto-clamped Bezier keys."""
    from scipy.interpolate import PchipInterpolator
    pts = np.array(WAVES[name], float)
    f = PchipInterpolator(pts[:, 0], pts[:, 1])
    return f(np.mod(np.asarray(t_ms, float), P["T_MS"]))


# ----------------------------------------------------------------------------- helpers
def smoothstep(a, b, x):
    t = np.clip((x - a) / (b - a), 0, 1)
    return t * t * (3 - 2 * t)


def lv_wall(u):
    # median measured LV wall ~10 mm at the base falling to ~8.4 mm toward the apex (v005 measurements)
    return 10.5 - 2.6 * np.clip(u / 65.0, 0, 1)


def region_weights(Pts, chunk=400000):
    """Soft weights per group: vent, RA (body+appendage), LA (body+appendage), artery, vein. Plus the raw
    group distances (mm, signed) for other uses."""
    names = {"vent": ["Ventricles", "RV_Outflow_Tract"],
             "ra": ["Right_Atrium", "Right_Atrial_Appendage"],
             "la": ["Left_Atrium", "Left_Atrial_Appendage"],
             "artery": ["Aortic_Root", "Aorta", "Brachiocephalic_Trunk", "Left_Common_Carotid", "Left_Subclavian",
                        "Pulmonary_Trunk", "Right_Pulmonary_Artery", "Left_Pulmonary_Artery"],
             "vein": ["Superior_Vena_Cava", "Inferior_Vena_Cava", "Right_Superior_Pulmonary_Vein",
                      "Right_Inferior_Pulmonary_Vein", "Left_Superior_Pulmonary_Vein",
                      "Left_Inferior_Pulmonary_Vein"]}
    comps = {c.name: c for c in H.COMPONENTS}
    out = {g: np.empty(len(Pts), F32) for g in names}
    app = {"ra": np.empty(len(Pts), F32), "la": np.empty(len(Pts), F32)}
    for s in range(0, len(Pts), chunk):
        X = np.asarray(Pts[s:s + chunk], F32)
        for g, ns in names.items():
            d = None
            for n in ns:
                v = comps[n].sdf(X)
                d = v if d is None else np.minimum(d, v)
            out[g][s:s + chunk] = d
        app["ra"][s:s + chunk] = comps["Right_Atrial_Appendage"].sdf(X)
        app["la"][s:s + chunk] = comps["Left_Atrial_Appendage"].sdf(X)
    D = np.stack([out[g] for g in names], 1)
    dmin = D.min(1, keepdims=True)
    W = np.exp(-(D - dmin) / P["BLEND_MM"])
    W /= W.sum(1, keepdims=True)
    W = {g: W[:, i].astype(F32) for i, g in enumerate(names)}
    return W, out, app


# ----------------------------------------------------------------------------- ventricular mapping
def vent_map(Pts, c=1.0):
    """Ventricular contraction mapping (rest -> state c). Returns mapped points (N,3)."""
    u, rho, th = H.to_local(np.asarray(Pts, float))
    L = H.L_LV
    lam = 1.0 - P["LONG_SHORT"] * c
    # apex nearly fixed; every level shortens toward it; above the base plane (u < 0) the same descent
    # as the base is applied as a translation (aortic root, AV junction, atria move with the base)
    u2 = np.where(u < L, L - (L - np.maximum(u, 0.0)) * lam + np.minimum(u, 0.0), u)
    R = H.lv_profile(u)
    R = np.maximum(R, 1e-3)
    F = np.maximum(H._lookup(H.RAD_F, u, th), R)
    Hh = F - R
    R2 = R * (1 - P["EPI_SHORT"] * c)
    F2 = R2 + Hh * (1 - P["RV_BELLOWS"] * c)
    re = np.maximum(R - lv_wall(u), 0.35 * R)
    # endocardial radius at state c: incompressible wall where possible, but never shrinking the cavity
    # radius below 50 % (keeps the mapping one-to-one near the apex, where the cavity is tiny)
    re2_inc = np.sqrt(np.maximum(R2 ** 2 - (R ** 2 - re ** 2) / lam, 0.0))
    re2 = np.maximum(re2_inc, re * (1 - 0.5 * c))
    rho2 = rho.copy()
    # LV compact wall (and septum): max of the incompressible map and the linear map; both rise with rho,
    # so the result stays one-to-one and equals re2 at the endocardium and R2 at the LV outer radius
    m = (rho >= re) & (rho <= R)
    inc = np.sqrt(np.maximum(R2[m] ** 2 - (R[m] ** 2 - rho[m] ** 2) / lam, 0.0))
    lin = re2[m] + (rho[m] - re[m]) * (R2[m] - re2[m]) / np.maximum(R[m] - re[m], 1e-3)
    rho2[m] = np.maximum(inc, lin)
    # inside the LV cavity: papillary muscles and trabeculae follow the endocardium
    m = rho < re
    dl = re[m] - re2[m]
    rho2[m] = rho[m] - dl * np.power(rho[m] / re[m], P["CAVITY_POW"])
    # RV region between the LV outer radius and the RV free-wall epicardium (piecewise-linear in the depth
    # below the RV epicardium: the free wall thickens, the RV cavity takes up the rest of the bellows motion)
    m = (rho > R) & (rho <= F)
    dd = F[m] - rho[m]
    hh = np.maximum(Hh[m], 1e-3)
    hh2 = np.maximum(F2[m] - R2[m], 1e-3)
    tw = np.minimum(4.2, 0.45 * hh)
    s1 = np.minimum(1 + P["RV_WALL_THICKEN"] * c * smoothstep(3, 10, hh), 0.85 * hh2 / tw)
    dd2 = np.where(dd < tw, dd * s1, tw * s1 + (dd - tw) * (hh2 - tw * s1) / np.maximum(hh - tw, 1e-3))
    rho2[m] = F2[m] - dd2
    # outside the epicardium (fat, coronary vessels): keep the offset from the moving surface
    m = rho > F
    rho2[m] = F2[m] + (rho[m] - F[m])
    # apex: no radial motion at the very tip; base: the AV ring and outflow tracts contract only a little
    # (annular area change ~10-20 %), most radial thickening happens mid-ventricle
    fade = (1 - smoothstep(0.84, 1.02, u / L)) * (P["BASE_RADIAL"] + (1 - P["BASE_RADIAL"]) * smoothstep(-4.0, 18.0, u))
    rho2 = rho + (rho2 - rho) * fade
    return H.from_local(u2, rho2, th)


def vent_twist(Pts, tau=1.0):
    u, rho, th = H.to_local(np.asarray(Pts, float))
    s = np.clip(u / H.L_LV, 0, 1)
    phi = np.radians(P["TWIST_BASE_DEG"] + (P["TWIST_APEX_DEG"] - P["TWIST_BASE_DEG"]) * s) * tau
    return H.from_local(u, rho, th + phi)


def base_pull_factor(u):
    """How much of the basal descent a point above the AV plane follows (atria, roots)."""
    return np.clip((u - P["ATRIAL_ROOF_U"]) / (-P["ATRIAL_ROOF_U"]), 0, 1)


def base_descent(c=1.0):
    return H.L_LV * P["LONG_SHORT"] * c   # descent of the base plane (u = 0) toward the apex


# ----------------------------------------------------------------------------- full mode fields
RA_C = np.array([-36.0, 9.0, 19.0])
LA_C = np.array([2.0, 34.0, 26.0])
RAA_C = np.array([-24.0, -12.0, 33.0])
LAA_C = np.array([30.0, 5.0, 32.0])


def mode_fields(Pts, W, D, APP, attach=None):
    """Displacement fields (N,3) for the modes contract, twist, atrial, pulse at full amplitude."""
    Pts = np.asarray(Pts, float)
    u, rho, th = H.to_local(Pts)
    # --- ventricles
    dv_c = vent_map(Pts, 1.0) - Pts
    dv_t = vent_twist(Pts, 1.0) - Pts
    # --- base-pulled structures (atria, AV plane, vessel roots): descend along E1 and rotate with the base
    bp = base_pull_factor(u)
    # vessels: decay along the vessel with the distance from the cardiac chambers
    dist_heart = np.minimum(np.minimum(D["vent"], D["ra"]), D["la"])
    att = np.exp(-np.maximum(dist_heart, 0) / P["VESSEL_ATTACH_MM"])
    if attach is not None:
        att = attach
    da_c = (base_descent(1.0) * bp)[:, None] * H.E1[None, :]
    rot_b = np.radians(P["TWIST_BASE_DEG"]) * bp
    da_t = H.from_local(u, rho, th + rot_b) - Pts
    # great vessels move as tubes: every cross-section takes the motion of its own centreline point,
    # so a vessel translates and bends with the base but never balloons or shears across its width
    vc_c, vc_t, vc_a, vidx = vessel_rigid_fields(Pts, W)
    # --- atrial contraction toward the chamber centres (appendages contract more)
    in_ra = D["ra"] <= D["la"]
    cen = np.where(in_ra[:, None], RA_C[None, :], LA_C[None, :])
    app_d = np.where(in_ra, APP["ra"], APP["la"])
    body_d = np.where(in_ra, D["ra"], D["la"])
    is_app = smoothstep(1.5, -1.5, app_d - body_d)       # 1 where the appendage dominates
    acen = np.where(in_ra[:, None], RAA_C[None, :], LAA_C[None, :])
    datr = (cen - Pts) * P["ATRIAL_SHORT"] * (1 - is_app)[:, None] + (acen - Pts) * P["APPENDAGE_SHORT"] * is_app[:, None]
    # --- assemble
    wv, wa, wr, wl, wvn = W["vent"], W["artery"], W["ra"], W["la"], W["vein"]
    w_atr = wr + wl
    w_ves = wa + wvn
    contract = wv[:, None] * dv_c + w_atr[:, None] * da_c + w_ves[:, None] * vc_c
    twist = wv[:, None] * dv_t + w_atr[:, None] * da_t + w_ves[:, None] * vc_t
    atrial = w_atr[:, None] * datr + wvn[:, None] * vc_a
    return {"contract": contract.astype(F32), "twist": twist.astype(F32), "atrial": atrial.astype(F32)}


_VESSEL_CL = None


def _vessel_centerlines(step=0.5):
    """Densified centreline nodes of every artery and vein tube, with the motion of each node."""
    global _VESSEL_CL
    if _VESSEL_CL is not None:
        return _VESSEL_CL
    nodes, is_vein = [], []
    for c in H.COMPONENTS:
        if isinstance(c, H.Tube) and c.group in ("artery", "vein"):
            pts = np.asarray(c.pts, float)
            seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
            s = np.concatenate([[0], np.cumsum(seg)])
            ss = np.arange(0, s[-1] + 1e-9, step)
            q = np.stack([np.interp(ss, s, pts[:, d]) for d in range(3)], 1)
            nodes.append(q); is_vein.append(np.full(len(q), c.group == "vein"))
    Q = np.vstack(nodes); iv = np.concatenate(is_vein)
    Wq, Dq, Aq = region_weights(Q)
    dist = np.minimum(np.minimum(Dq["vent"], Dq["ra"]), Dq["la"])
    att = np.exp(-np.maximum(dist, 0) / P["VESSEL_ATTACH_MM"])
    u, rho, th = H.to_local(Q)
    bp = base_pull_factor(u)
    qc = (base_descent(1.0) * bp * att)[:, None] * H.E1[None, :]
    qt = (H.from_local(u, rho, th + np.radians(P["TWIST_BASE_DEG"]) * bp) - Q) * att[:, None]
    in_ra = Dq["ra"] <= Dq["la"]
    cen = np.where(in_ra[:, None], RA_C[None, :], LA_C[None, :])
    # v006: veins took half the atrial motion (VEIN_ATRIAL_GAIN 0.5) with the general 15 mm decay; v007 uses the full
    # atrial motion at the venoatrial junction with its own decay (see ams_heart_anim_fields_v007.py)
    att_a = np.exp(-np.maximum(dist, 0) / P.get("VEIN_ATRIAL_ATTACH_MM", P["VESSEL_ATTACH_MM"]))
    qa = (cen - Q) * P["ATRIAL_SHORT"] * (att_a * P.get("VEIN_ATRIAL_GAIN", 0.5) * iv)[:, None]
    from scipy.spatial import cKDTree
    _VESSEL_CL = (cKDTree(Q), qc, qt, qa)
    return _VESSEL_CL


def vessel_rigid_fields(Pts, W):
    kd, qc, qt, qa = _vessel_centerlines()
    n = len(Pts)
    oc = np.zeros((n, 3)); ot = np.zeros((n, 3)); oa = np.zeros((n, 3))
    m = (W["artery"] + W["vein"]) > 1e-4
    idx = np.full(n, -1)
    if m.any():
        # mean over the 4 nearest nodes: smooth along the vessel, still uniform across its width
        _, ii = kd.query(Pts[m], k=4)
        oc[m] = qc[ii].mean(1); ot[m] = qt[ii].mean(1); oa[m] = qa[ii].mean(1)
        idx[m] = ii[:, 0]
    return oc, ot, oa, idx


def artery_centerlines():
    out = []
    for c in H.COMPONENTS:
        if isinstance(c, H.Tube) and c.group == "artery":
            amp = P["PULSE_BRANCH"] if c.name in ("Brachiocephalic_Trunk", "Left_Common_Carotid",
                                                  "Left_Subclavian") else P["PULSE_MAIN"]
            out.append((c.name, c.pts.astype(float), amp))
    return out


def pulse_field(Pts, W, chunk=300000):
    """Radial expansion of the great arteries about their centrelines."""
    from scipy.spatial import cKDTree
    Pts = np.asarray(Pts, float)
    cl = artery_centerlines()
    allp = np.vstack([p for _, p, _ in cl])
    amps = np.concatenate([np.full(len(p), a) for _, p, a in cl])
    # densify
    dense, damp = [], []
    for _, p, a in cl:
        for i in range(len(p) - 1):
            t = np.linspace(0, 1, 8, endpoint=False)[:, None]
            dense.append(p[i] + t * (p[i + 1] - p[i]))
            damp.append(np.full(8, a))
        dense.append(p[-1:])
        damp.append([a])
    dense = np.vstack(dense)
    damp = np.concatenate(damp)
    tree = cKDTree(dense)
    out = np.zeros_like(Pts, dtype=F32)
    m = W["artery"] > 1e-3
    idx = np.nonzero(m)[0]
    for s in range(0, len(idx), chunk):
        ii = idx[s:s + chunk]
        _, j = tree.query(Pts[ii])
        out[ii] = ((Pts[ii] - dense[j]) * damp[j][:, None] * W["artery"][ii][:, None]).astype(F32)
    return out
