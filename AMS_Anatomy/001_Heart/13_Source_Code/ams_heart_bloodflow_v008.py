"""AMS Heart - Stage 12, step 2: illustrative blood-flow particles, kept inside the blood spaces.

THIS IS AN ILLUSTRATIVE KINEMATIC FLOW MODEL, NOT A CFD SIMULATION. It is built so that it can be checked:
  * routes  : centre lines through the rest-pose blood domain (blood_domain.npz), found by a shortest path that is
              restricted to ONE side (right = RA/RV/pulmonary artery, left = LA/LV/aorta) and pulled to the middle of
              the lumen (cost ~ 1/distance-to-wall^2). The two sides share no voxel, so no route crosses a septum.
  * speed   : particles move along a route in a 'volume coordinate' psi (ml): dpsi/dt = Q(segment, t), where Q is
              taken from the Stage 12 timeline volumes (ml/s, model size):
                 AV inflow  Q_AV = max(dV_ventricle/dt, 0) while the AV valve is open, else 0
                 ejection   Q_EJ = max(-dV_ventricle/dt, 0) while the semilunar valve is open, else 0
                 veins      Q_IN = dV_atrium/dt + Q_AV
                 atrium     blend Q_IN -> Q_AV along the atrium;  ventricle blend Q_AV -> Q_EJ
                 arteries   Q_EJ*exp(-x/40 mm) + mean flow*(1-exp(-x/40 mm))   (arterial compliance, simplified)
              so the flow is exactly zero AT a closed valve and no particle can pass a closed valve.
              dpsi/ds = A_eff/w: tubes use pi*r^2, chambers are scaled to their real voxel volume, w = flow share
              of the branch (inlets SVC 35 % / IVC 65 %, PVs 25 % each; outlets RPA 55 %/LPA 45 %;
              brachiocephalic 15 %, left carotid 7 %, left subclavian 8 %, descending aorta 70 %).
  * lateral : each streamline keeps a fixed offset inside the largest ball that fits the lumen at that point,
              with a parabolic speed factor (1.25 - 0.5 rho^2).
  * loop    : particles sit on a lattice that repeats every stroke volume, so frame 144 joins frame 1 exactly.
  * motion  : rest positions are moved with the approved Stage 11 motion fields (inverse-distance weights from
              the nearest tissue vertices), and every frame is checked against the deformed tissue wall and the
              deformed valve leaflets and chordae; any particle that would touch them is hidden, and counted.

usage: python ams_heart_bloodflow_v008.py <blood_domain.npz> <cache_dir> <fields_dir> <timeline_1ms.json>
                                          <clock144.json> <out_dir>
"""
import sys, os, json, time
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates, gaussian_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ams_heart_internal as I

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
dom_f, cache_dir, fields_dir, tl_f, clock_f, out_dir = argv[:6]
os.makedirs(out_dir, exist_ok=True)
rng = np.random.default_rng(8)
T0 = time.time()
def log(*a):
    print(f"[{time.time() - T0:6.0f} s]", *a, flush=True)

# ------------------------------------------------------------------ domain
D = np.load(dom_f)
lo, vox, shape = D["lo"].astype(float), float(D["vox"]), tuple(int(x) for x in D["shape"])
blood, side, grp = D["blood"], D["side"], D["grp"]
dist = D["dist"].astype(np.float32)
GRP = ["RA", "RV", "PA", "LA", "LV", "AO"]
def to_ijk(x):
    return (np.asarray(x, float) - lo) / vox
def dist_at(x):
    c = to_ijk(x).T
    return map_coordinates(dist, c, order=1, mode="constant", cval=0.0)
flat_blood = np.flatnonzero(blood.ravel())
centres = lo + vox * np.stack(np.unravel_index(flat_blood, shape), 1)
log("blood voxels", len(flat_blood))

# ------------------------------------------------------------------ graphs, one per side
GRAPH = {}
for s in (1, 2):
    sel = flat_blood[side.ravel()[flat_blood] == s]
    idx = -np.ones(np.prod(shape), np.int64); idx[sel] = np.arange(len(sel))
    ijk = np.stack(np.unravel_index(sel, shape), 1)
    dd = dist.ravel()[sel]
    rows, cols, ws = [], [], []
    for ax in range(3):
        nb = ijk.copy(); nb[:, ax] += 1
        ok = nb[:, ax] < shape[ax]
        nf = np.ravel_multi_index(nb[ok].T, shape)
        j = idx[nf]; good = j >= 0
        a = np.flatnonzero(ok)[good]; b = j[good]
        dm = 0.5 * (dd[a] + dd[b])
        w = vox * (0.02 + 1.0 / (dm + 0.3) ** 2)
        rows += [a, b]; cols += [b, a]; ws += [w, w]
    G = csr_matrix((np.concatenate(ws), (np.concatenate(rows), np.concatenate(cols))), shape=(len(sel), len(sel)))
    pts = lo + vox * ijk
    deep = dd >= 1.5
    GRAPH[s] = dict(G=G, pts=pts, dd=dd, grp=grp.ravel()[sel], tree=cKDTree(pts[deep]), deep=np.flatnonzero(deep))
    log("graph side", s, len(sel), "nodes")

def snap(x, s):
    g = GRAPH[s]
    _, k = g["tree"].query(np.asarray(x, float))
    return int(g["deep"][k])

def extreme(s, gname, origin, axis, dmin=3.0):
    g = GRAPH[s]
    m = (g["grp"] == GRP.index(gname)) & (g["dd"] >= dmin)
    cand = np.flatnonzero(m)
    proj = (g["pts"][cand] - origin) @ axis
    return g["pts"][cand[np.argmax(proj)]]

C = I.COMPS
def vend(name, which):
    p = np.asarray(C[name].pts, float)
    return p[0] if which == 0 else p[-1]

# vessel ends: v007 trim cut points (see ams_heart_trim_vessels_v007.py); IVC and descending aorta untrimmed
CUT = {"BCT": [-15.3, 5.4, 114.7], "LCC": [3.9, 21.9, 117.0], "LSA": [17.3, 38.6, 114.1],
       "SVC": [-45.0, 2.9, 92.1], "RPA": [-48.7, 32.1, 60.7], "LPA": [40.7, 24.5, 72.2],
       "RSPV": [-38.3, 45.0, 39.6], "RIPV": [-38.4, 48.2, 11.8], "LSPV": [42.4, 45.7, 41.0], "LIPV": [42.5, 48.0, 13.0]}
CUT = {k: np.array(v) for k, v in CUT.items()}
E1, E2, M = I.E1, I.E2, I.M
WP = dict(CUT)
WP.update({
    "SVC_in": vend("Superior_Vena_Cava", 0), "IVC_end": vend("Inferior_Vena_Cava", -1), "IVC_in": vend("Inferior_Vena_Cava", 0),
    "RA_c": C["Right_Atrium"].c + np.array([1.0, 1.0, 0.0]), "TV": I.TV_C, "PVv": I.PV_C,
    "RVOT1": np.array([-8.0, -28, 8]), "RVOT2": np.array([-6.0, -32, 20]),
    "PAT1": np.array([5.0, -17, 55]), "PAT2": np.array([8.0, 4, 67]),
    "RSPV_in": vend("Right_Superior_Pulmonary_Vein", 0), "RIPV_in": vend("Right_Inferior_Pulmonary_Vein", 0),
    "LSPV_in": vend("Left_Superior_Pulmonary_Vein", 0), "LIPV_in": vend("Left_Inferior_Pulmonary_Vein", 0),
    "LA_c": np.asarray(C["Left_Atrium"].c, float), "MV": I.M_MV,
    "LV_in": M + 30.0 * E1 - 6.0 * E2, "LV_out": M + 30.0 * E1 + 7.0 * E2, "LVOT": M + 9.0 * E1 + 6.0 * E2,
    "AOv": I.AO_ANN, "STJ": I.AO_STJ, "DESC": vend("Aorta", -1),
})
WP["RV_apex"] = extreme(1, "RV", I.TV_C, E1)
WP["LV_apex"] = extreme(2, "LV", M, E1)
for k in ("SVC_in", "IVC_in", "IVC_end", "DESC", "RSPV_in", "LSPV_in"):
    log("waypoint", k, np.round(WP[k], 1))

INLET_SHARE = {"SVC": 0.35, "IVC": 0.65, "RSPV": 0.25, "RIPV": 0.25, "LSPV": 0.25, "LIPV": 0.25}
OUTLET_SHARE = {"RPA": 0.55, "LPA": 0.45, "DESC": 0.70, "BCT": 0.15, "LCC": 0.07, "LSA": 0.08}
RIGHT_CORE = ["RA_c", "TV", "RV_apex", "RVOT1", "RVOT2", "PVv", "PAT1", "PAT2"]
LEFT_CORE = ["LA_c", "MV", "LV_in", "LV_apex", "LV_out", "LVOT", "AOv", "STJ"]
ROUTES = []
for inl, pre in (("SVC", ["SVC", "SVC_in"]), ("IVC", ["IVC_end", "IVC_in"])):
    for out in ("RPA", "LPA"):
        ROUTES.append(dict(name=f"{inl}_{out}", side=1, inlet=inl, outlet=out, wps=pre + RIGHT_CORE + [out],
                           entry=pre[-1], av="TV", sl="PVv", atrium="RA", ventricle="RV"))
for inl in ("RSPV", "RIPV", "LSPV", "LIPV"):
    for out in ("DESC", "BCT", "LCC", "LSA"):
        ROUTES.append(dict(name=f"{inl}_{out}", side=2, inlet=inl, outlet=out, wps=[inl, inl + "_in"] + LEFT_CORE + [out],
                           entry=inl + "_in", av="MV", sl="AOv", atrium="LA", ventricle="LV"))

# ------------------------------------------------------------------ shortest paths
SEG = {}
def seg_path(a, b, s):
    key = (a, b)
    if key in SEG:
        return SEG[key]
    g = GRAPH[s]
    ia, ib = snap(WP[a], s), snap(WP[b], s)
    dmat, pred = dijkstra(g["G"], indices=ia, return_predecessors=True)
    if not np.isfinite(dmat[ib]):
        raise RuntimeError(f"no path {a}->{b}")
    path = [ib]
    while path[-1] != ia:
        path.append(pred[path[-1]])
    SEG[key] = g["pts"][path[::-1]]
    return SEG[key]

def resample(P, h=0.5):
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    n = max(int(d[-1] / h) + 1, 2)
    s = np.linspace(0, d[-1], n)
    return np.stack([np.interp(s, d, P[:, k]) for k in range(3)], 1), s

for R in ROUTES:
    raw, marks = [], {}
    for a, b in zip(R["wps"][:-1], R["wps"][1:]):
        p = seg_path(a, b, R["side"])
        marks[a] = sum(len(x) for x in raw)
        raw.append(p if not raw else p[1:])
    raw = np.concatenate(raw)
    P, s = resample(raw, 0.5)
    # smooth toward the middle, then pull back anywhere smoothing left the lumen
    sm = np.stack([gaussian_filter1d(P[:, k], 6.0, mode="nearest") for k in range(3)], 1)
    for _ in range(6):
        bad = dist_at(sm) < np.minimum(1.2, 0.6 * dist_at(P) + 0.2)
        if not bad.any():
            break
        bad = np.convolve(bad.astype(float), np.ones(9), "same") > 0
        sm[bad] = 0.5 * (sm[bad] + P[bad])
    P, s = resample(sm, 0.5)
    r = dist_at(P)
    R["P"], R["s"], R["r"] = P, s, r
    # waypoint positions along the route
    def at(name):
        return int(np.argmin(np.linalg.norm(P - WP[name], axis=1)))
    R["i_entry"], R["i_av"], R["i_sl"] = at(R["entry"]), at(R["av"]), at(R["sl"])
    assert R["i_entry"] < R["i_av"] < R["i_sl"], R["name"]
log("routes", len(ROUTES), "min wall clearance on centre lines mm",
    round(min(float(R["r"].min()) for R in ROUTES), 2))

# ------------------------------------------------------------------ branch shares by which routes pass a point
for sd in (1, 2):
    rs = [R for R in ROUTES if R["side"] == sd]
    trees = [cKDTree(R["P"]) for R in rs]
    for R in rs:
        n = len(R["P"]); w = np.ones(n)
        near = np.stack([t.query(R["P"])[0] < 1.6 for t in trees], 1)          # (n, routes)
        ins = np.array([INLET_SHARE[x["inlet"]] for x in rs]); outs = np.array([OUTLET_SHARE[x["outlet"]] for x in rs])
        inl_names = [x["inlet"] for x in rs]; out_names = [x["outlet"] for x in rs]
        for i in range(n):
            if i < R["i_entry"]:
                w[i] = sum(INLET_SHARE[nm] for nm in set(np.array(inl_names)[near[i]]))
            elif i > R["i_sl"]:
                w[i] = sum(OUTLET_SHARE[nm] for nm in set(np.array(out_names)[near[i]]))
        R["w"] = np.clip(gaussian_filter1d(w, 4.0), 0.05, 1.0)

# ------------------------------------------------------------------ chamber volumes (voxels assigned to route points)
for sd, (atr, ven) in ((1, ("RA", "RV")), (2, ("LA", "LV"))):
    rs = [R for R in ROUTES if R["side"] == sd]
    allP = np.concatenate([R["P"] for R in rs])
    lab = np.concatenate([np.where(np.arange(len(R["P"])) < R["i_entry"], 0,
                          np.where(np.arange(len(R["P"])) <= R["i_av"], 1,
                          np.where(np.arange(len(R["P"])) <= R["i_sl"], 2, 3))) for R in rs])
    sel = side.ravel()[flat_blood] == sd
    _, k = cKDTree(allP).query(centres[sel])
    vv = vox ** 3
    V = {1: float((lab[k] == 1).sum()) * vv, 2: float((lab[k] == 2).sum()) * vv}
    log("chamber volume from voxels (rest pose) ml", atr, round(V[1] / 1000, 1), ven, round(V[2] / 1000, 1))
    for R in rs:
        A = np.pi * np.maximum(R["r"], 0.6) ** 2
        ds = np.gradient(R["s"])
        for regi, (i0, i1) in ((1, (R["i_entry"], R["i_av"])), (2, (R["i_av"], R["i_sl"]))):
            m = slice(i0, i1 + 1)
            kap = V[regi] / float((A[m] * ds[m]).sum())
            A[m] *= kap
            R.setdefault("kappa", {})[regi] = round(kap, 2)
        R["A"] = A
        R["psi"] = np.r_[0, np.cumsum(0.5 * (A[1:] / R["w"][1:] + A[:-1] / R["w"][:-1]) * np.diff(R["s"]))] / 1000.0  # ml
        R["V_atr"], R["V_ven"] = V[1] / 1000, V[2] / 1000

# ------------------------------------------------------------------ flows from the timeline (1 ms)
TL = json.load(open(tl_f))
T = 800
def ddt(v):
    v = np.asarray(v, float)
    return (np.roll(v, -1) - np.roll(v, 1)) / 2.0            # ml per ms
op = {k: np.asarray(v, float) for k, v in TL["valve_open"].items()}
FLOW = {}
for sd, (atr, ven, av, sl) in ((1, ("RA", "RV", "tricuspid", "pulmonary")), (2, ("LA", "LV", "mitral", "aortic"))):
    dV = ddt(TL["volume"][ven]); dA = ddt(TL["volume"][atr])
    qav = np.maximum(dV, 0) * op[av]
    qej = np.maximum(-dV, 0) * op[sl]
    sv = float(qej.sum())
    qav *= sv / qav.sum()
    qin = dA + qav
    FLOW[sd] = dict(av=qav, ej=qej, inn=qin, mean=sv / T, sv=sv, av_open=op[av] > 0.5, sl_open=op[sl] > 0.5)
    log("side", sd, "stroke volume ml", round(sv, 2))

def q_table(R):
    F = FLOW[R["side"]]
    n = len(R["P"]); Q = np.zeros((n, T))
    i_e, i_a, i_s = R["i_entry"], R["i_av"], R["i_sl"]
    for i in range(n):
        if i <= i_e:
            Q[i] = F["inn"]
        elif i <= i_a:
            a = (i - i_e) / max(i_a - i_e, 1)
            Q[i] = F["inn"] * (1 - a) + F["av"] * a
        elif i <= i_s:
            f = (i - i_a) / max(i_s - i_a, 1)
            Q[i] = F["av"] * (1 - f) + F["ej"] * f
        else:
            x = R["s"][i] - R["s"][i_s]
            e = np.exp(-x / 40.0)
            Q[i] = F["ej"] * e + F["mean"] * (1 - e)
    return Q

# ------------------------------------------------------------------ particles on a repeating lattice
NSTREAM = {1: 520, 2: 620}
QPER = 7                       # particles per stroke volume along one streamline
R_PART = 0.62                  # particle radius, mm
parts = []                     # per route block
for sd in (1, 2):
    rs = [R for R in ROUTES if R["side"] == sd]
    wts = np.array([INLET_SHARE[R["inlet"]] * OUTLET_SHARE[R["outlet"]] for R in rs]); wts /= wts.sum()
    pick = rng.choice(len(rs), NSTREAM[sd], p=wts)
    for ri, R in enumerate(rs):
        nst = int((pick == ri).sum())
        if nst == 0:
            continue
        sv = FLOW[sd]["sv"]
        rho = 0.85 * np.sqrt(rng.random(nst)); th = rng.random(nst) * 2 * np.pi
        fac = 1.25 - 0.5 * rho ** 2
        phi = rng.random(nst)
        dpsi = fac * sv / QPER
        kmax = (R["psi"][-1] / dpsi).astype(int) + 2
        sid, kk = [], []
        for j in range(nst):
            ks = np.arange(-QPER - 1, kmax[j] + 1)
            sid.append(np.full(len(ks), j)); kk.append(ks)
        sid = np.concatenate(sid); kk = np.concatenate(kk)
        psi0 = (kk + phi[sid]) * dpsi[sid]
        parts.append(dict(R=R, sid=sid, k=kk, psi0=psi0, fac=fac[sid], rho=rho[sid], th=th[sid],
                          dpsi=dpsi[sid], side=sd))
log("particles", sum(len(p["psi0"]) for p in parts))

NF = 144
tf = np.arange(NF) * T / NF                  # ms of each slow-motion frame (1x frame f = slow frame 3(f-1)+1)
crossings = 0
for B in parts:
    R = B["R"]; Q = q_table(R); psiR = R["psi"]
    F = FLOW[B["side"]]
    psi_av, psi_sl = psiR[R["i_av"]], psiR[R["i_sl"]]
    psi = B["psi0"].copy(); traj = np.zeros((NF, len(psi))); G = np.zeros(len(psi)); gtraj = np.zeros((NF, len(psi)))
    avc = np.zeros(NF, bool); slc = np.zeros(NF, bool)
    fi = 0
    for t in range(T):
        while fi < NF and tf[fi] <= t:
            traj[fi] = psi; gtraj[fi] = G; avc[fi] = not F["av_open"][t]; slc[fi] = not F["sl_open"][t]; fi += 1
        # Q (ml per ms) at each particle, interpolated over the route samples (constant beyond the ends); dt = 1 ms
        new = psi + np.interp(psi, psiR, Q[:, t]) * B["fac"]
        # never across a closed valve
        if not F["av_open"][t]:
            m = (psi < psi_av) & (new >= psi_av); crossings += int(m.sum()); new[m] = psi_av - 1e-4
        if not F["sl_open"][t]:
            m = (psi < psi_sl) & (new >= psi_sl); crossings += int(m.sum()); new[m] = psi_sl - 1e-4
        G += np.abs(new - psi)
        psi = new
    # loop closure: particle k must end where particle k+QPER started. The small mismatch is spread over the
    # particle's own motion (so a particle that is standing still - e.g. against a closed valve - is not moved).
    target = B["psi0"] + QPER * B["dpsi"]
    corr = target - psi
    B["corr_max"] = float(np.abs(corr / B["dpsi"])[np.abs(B["psi0"] - psiR[-1] / 2) < psiR[-1] / 2].max(initial=0.0))
    frac = gtraj / np.maximum(G, 1e-9)[None, :]
    traj = traj + frac * corr[None, :]
    # re-apply the closed-valve rule after the correction
    for fi in range(NF):
        if avc[fi]:
            m = (traj[fi] > psi_av - 1e-3) & (traj[fi] - frac[fi] * corr < psi_av); traj[fi, m] = psi_av - 1e-3
        if slc[fi]:
            m = (traj[fi] > psi_sl - 1e-3) & (traj[fi] - frac[fi] * corr < psi_sl); traj[fi, m] = psi_sl - 1e-3
    B["traj"] = traj
log("valve-crossing attempts clamped while closed (should be 0):", crossings)
log("largest loop correction for particles inside a route at frame 1 (lattice spacings):", round(max(B["corr_max"] for B in parts), 3))

# ------------------------------------------------------------------ rest positions
def frames_of(P):
    t = np.gradient(P, axis=0); t /= np.linalg.norm(t, axis=1, keepdims=True) + 1e-12
    n = np.zeros_like(P); b = np.zeros_like(P)
    a = np.cross(t[0], [0, 0, 1.0]);
    if np.linalg.norm(a) < 1e-3:
        a = np.cross(t[0], [1.0, 0, 0])
    n[0] = a / np.linalg.norm(a)
    for i in range(1, len(P)):
        v = n[i - 1] - t[i] * (n[i - 1] @ t[i]); n[i] = v / np.linalg.norm(v)
    b = np.cross(t, n)
    return t, n, b
for R in ROUTES:
    R["T"], R["N"], R["B"] = frames_of(R["P"])

ALL_REST, VIS, SIDE_ID, TANG = [], [], [], []
for B in parts:
    R = B["R"]; psiR = R["psi"]; sR = R["s"]
    tr = B["traj"]
    inside = (tr >= 0) & (tr <= psiR[-1])
    s = np.interp(tr, psiR, sR)
    def iv(arr):
        return np.stack([np.interp(s, sR, arr[:, k]) for k in range(3)], -1)
    c = iv(R["P"]); n = iv(R["N"]); b = iv(R["B"]); tg = iv(R["T"])
    r = np.interp(s, sR, R["r"])
    lat = B["rho"][None, :] * np.maximum(r - R_PART - 0.35, 0.0)
    x = c + lat[..., None] * (np.cos(B["th"])[None, :, None] * n + np.sin(B["th"])[None, :, None] * b)
    # fade-in/out over the first and last 3 mm of each route (blood enters/leaves at the cut vessel ends)
    fade = np.clip(np.minimum(s, sR[-1] - s) / 3.0, 0, 1) * inside
    ALL_REST.append(x); VIS.append(fade); SIDE_ID.append(np.full(tr.shape[1], B["side"])); TANG.append(tg)
X0 = np.concatenate(ALL_REST, 1).astype(np.float32)         # (NF, N, 3) rest-space mm
VIS = np.concatenate(VIS, 1).astype(np.float32)
SIDE_ID = np.concatenate(SIDE_ID).astype(np.int8)
NP = X0.shape[1]
log("particle rest positions", X0.shape)

# ------------------------------------------------------------------ deform with the Stage 11 motion fields
CL = json.load(open(clock_f))["values"]
MODES = ["contract", "twist", "atrial", "pulse"]
cm = {m: np.asarray(CL[m], float) for m in MODES + ["av_open", "sl_open"]}
tc = np.load(os.path.join(cache_dir, "AMS_HRT_Heart_Tissue_LOD0.npz"))
PT, TRI = tc["P"].astype(np.float32), tc["tri"]
FT = np.load(os.path.join(fields_dir, "AMS_HRT_Heart_Tissue_LOD0.npz"))
DT = {m: FT[m] for m in MODES}
# vertex normals (rest)
fn = np.cross(PT[TRI[:, 1]] - PT[TRI[:, 0]], PT[TRI[:, 2]] - PT[TRI[:, 0]])
VN = np.zeros_like(PT)
for k in range(3):
    np.add.at(VN, TRI[:, k], fn)
VN /= np.linalg.norm(VN, axis=1, keepdims=True) + 1e-12
# wall vertices that face a blood space
wd = dist_at(PT + 0.9 * VN)
wall = np.flatnonzero(wd > 0.05)
log("wall vertices facing blood", len(wall))
WP_, WN_ = PT[wall], VN[wall]
WD = {m: DT[m][wall] for m in MODES}
wtree = cKDTree(WP_)
K = 12
Xd = np.empty_like(X0)
for f in range(NF):
    dd, ii = wtree.query(X0[f], k=K, workers=4)
    w = 1.0 / (dd + 0.5) ** 2; w /= w.sum(1, keepdims=True)
    disp = np.zeros((NP, 3), np.float32)
    for m in MODES:
        disp += cm[m][f] * np.einsum("nk,nkd->nd", w, WD[m][ii])
    Xd[f] = X0[f] + disp
log("deformed")

# valves and chordae (they move with av_open / sl_open as well)
VALVE_OBJS = sorted(n[:-4] for n in os.listdir(cache_dir) if ("Valve" in n or "Mitral" in n or "Tricuspid" in n) and n.endswith(".npz"))
VP, VD = [], {m: [] for m in MODES + ["av_open", "sl_open"]}
for nm in VALVE_OBJS:
    c = np.load(os.path.join(cache_dir, nm + ".npz")); f = np.load(os.path.join(fields_dir, nm + ".npz"))
    VP.append(c["P"].astype(np.float32))
    for m in VD:
        VD[m].append(f[m] if m in f.files else np.zeros_like(c["P"], np.float32))
VP = np.concatenate(VP); VD = {m: np.concatenate(v) for m, v in VD.items()}
log("valve/chordae vertices", len(VP))

hidden_wall = np.zeros(NF); hidden_valve = np.zeros(NF); shown = np.zeros(NF)
OK = np.ones((NF, NP), bool)
for f in range(NF):
    Wt = WP_ + sum(cm[m][f] * WD[m] for m in MODES)
    tr_ = cKDTree(Wt)
    dd, ii = tr_.query(Xd[f], k=1, workers=4)
    sgn = np.einsum("nd,nd->n", Xd[f] - Wt[ii], WN_[ii])
    bad_w = (sgn < R_PART * 0.8) | (dd < R_PART * 0.8)
    Vt = VP + sum(cm[m][f] * VD[m] for m in VD)
    dv, _ = cKDTree(Vt).query(Xd[f], k=1, workers=4)
    bad_v = dv < R_PART + 0.35
    vis = VIS[f] > 0
    hidden_wall[f] = (bad_w & vis).sum(); hidden_valve[f] = (bad_v & vis & ~bad_w).sum(); shown[f] = vis.sum()
    OK[f] = ~(bad_w | bad_v)
log("containment check done")
VIS_FINAL = VIS * OK

# velocity direction in the deformed frames (for stretching the drops along the flow)
Vel = (np.roll(Xd, -1, 0) - np.roll(Xd, 1, 0)) * 0.5        # mm per slow frame
np.savez_compressed(os.path.join(out_dir, "bloodflow_particles_v008.npz"),
                    X=Xd.astype(np.float32), vel=Vel.astype(np.float16), vis=VIS_FINAL.astype(np.float16),
                    side=SIDE_ID, radius_mm=np.float32(R_PART), t_ms=tf)
routes_out = {R["name"]: dict(side="right" if R["side"] == 1 else "left", length_mm=round(float(R["s"][-1]), 1),
                               route_volume_ml=round(float(R["psi"][-1]), 1),
                               min_clearance_mm=round(float(R["r"].min()), 2), chamber_scale=R["kappa"],
                               centre_line=np.round(R["P"][::4], 2).tolist()) for R in ROUTES}
stats = dict(
    note="Illustrative kinematic flow, not CFD. Positions in mm, world space, Gate 3 size.",
    particles=int(NP), frames=NF, stroke_volume_ml={"right": round(FLOW[1]["sv"], 2), "left": round(FLOW[2]["sv"], 2)},
    chamber_volume_rest_ml={"RA": round(ROUTES[0]["V_atr"], 1), "RV": round(ROUTES[0]["V_ven"], 1),
                            "LA": round(ROUTES[-1]["V_atr"], 1), "LV": round(ROUTES[-1]["V_ven"], 1)},
    valve_crossings_while_closed=int(crossings),
    loop_correction_max_lattice_spacings=round(max(B["corr_max"] for B in parts), 3),
    hidden_touching_wall_pct=[round(100 * a / max(b, 1), 2) for a, b in zip(hidden_wall, shown)],
    hidden_touching_valve_pct=[round(100 * a / max(b, 1), 2) for a, b in zip(hidden_valve, shown)],
    shown_per_frame=[int(x) for x in shown],
    branch_shares=dict(inlets=INLET_SHARE, outlets=OUTLET_SHARE),
    right_left_mixing="none by construction: routes live on side-restricted voxel graphs; every frame is also checked "
                      "against the deformed septal and wall surfaces",
)
json.dump(stats, open(os.path.join(out_dir, "bloodflow_stats_v008.json"), "w"), indent=1)
json.dump(routes_out, open(os.path.join(out_dir, "bloodflow_routes_v008.json"), "w"))
log("hidden wall % max", max(stats["hidden_touching_wall_pct"]), "valve % max", max(stats["hidden_touching_valve_pct"]))
log("DONE")
