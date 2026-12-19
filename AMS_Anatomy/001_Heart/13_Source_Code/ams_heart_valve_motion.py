"""AMS Heart - Stage 11 valve opening fields (pure numpy / scipy, works on the v006 cache).

Each leaflet or cusp opens by rotating about its own attachment line (hinge), strip by strip:
  * hinge = leaflet vertices within HINGE_MM of the annulus / crown mesh;
  * every leaflet vertex belongs to its nearest hinge point; the strip of vertices that share a hinge point
    turns rigidly (thickness and belly shape are kept) about the local hinge tangent;
  * the strip turns toward the forward-flow direction n by KAPPA of the angle between its chord and n
    (KAPPA = 1 would lay the leaflet exactly parallel to the flow); angles are smoothed along the hinge;
  * AV valves (mitral, tricuspid): n points from the annulus toward the apex;
    semilunar valves (aortic, pulmonary): n points downstream along the root centreline.
Chordae: a chord point moves by t times the opening displacement of its nearest leaflet point, where
t = d_tissue / (d_tissue + d_leaflet) (0 at the papillary tip, 1 at the leaflet), so the chords stay attached.
Nodules of Arantius follow the nearest cusp point.
"""
import numpy as np
from scipy.spatial import cKDTree
import ams_heart_field as H

KAPPA = {"av": 0.82, "sl": 0.70}  # sl lowered from 0.80: thin cupped cusps fold past ~45 deg with this hinge model
MAX_DEG = 105.0
HINGE_MM = 0.9
TAN_MM = 3.0
SMOOTH_MM = 3.0


def pca_normal(X):
    c = X.mean(0)
    w, v = np.linalg.eigh(np.cov((X - c).T))
    return c, v[:, 0], v[:, 2]          # centre, smallest-variance axis, largest-variance axis


def rodrigues(r, k, ang):
    """rotate vectors r (N,3) about unit axes k (N,3) by angles ang (N,)"""
    c, s = np.cos(ang)[:, None], np.sin(ang)[:, None]
    return r * c + np.cross(k, r) * s + k * (np.sum(k * r, 1, keepdims=True)) * (1 - c)


def tube_dir(name, near):
    for c in H.COMPONENTS:
        if c.name == name:
            p = c.pts
            i = int(np.argmin(np.linalg.norm(p - near, axis=1)))
            i = min(i, len(p) - 2)
            d = p[min(i + 3, len(p) - 1)] - p[i]
            return d / np.linalg.norm(d)
    raise KeyError(name)


def flow_dir(kind, ring, root_tube=None):
    c, nrm, _ = pca_normal(ring)
    if kind == "av":
        return nrm if nrm @ H.E1 > 0 else -nrm
    t = tube_dir(root_tube, c)
    return nrm if nrm @ t > 0 else -nrm


def _gauss_periodic_free(y, sig_bins):
    """Gaussian smoothing of a sampled curve (non-periodic, edge-padded) along its first axis."""
    from scipy.ndimage import gaussian_filter1d
    return gaussian_filter1d(y, sig_bins, axis=0, mode='nearest')


def open_field(P, ring, n, kind, sdf=None, clear_mm=0.3, kappa=None, bin_deg=1.0, sigma_deg=5.0, tri=None):
    """Opening displacement (mm) for leaflet vertices P (N,3) attached to ring vertices.

    The hinge is described as a smooth curve h(phi) of the angle phi round the valve's flow axis; every vertex
    turns rigidly with the hinge section at its own phi (pivot h(phi), axis = hinge tangent, angle(phi)), so the
    displacement is a continuous function of position and the leaflet does not tear or fold.
    """
    n = n / np.linalg.norm(n)
    dr, il = cKDTree(P).query(ring)
    hinge = np.unique(il[dr <= dr.min() + HINGE_MM + 0.6])
    Hp = P[hinge]
    rc = ring.mean(0)
    e1 = Hp.mean(0) - rc
    e1 -= (e1 @ n) * n
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    ang_of = lambda X: np.arctan2((X - rc) @ e2, (X - rc) @ e1)
    ph_h = ang_of(Hp)
    ph_v = ang_of(P)
    lo_, hi_ = ph_h.min(), ph_h.max()
    nb = max(int(np.degrees(hi_ - lo_) / bin_deg), 4)
    edges = np.linspace(lo_, hi_, nb + 1)
    cen = 0.5 * (edges[:-1] + edges[1:])
    bh = np.clip(np.digitize(ph_h, edges) - 1, 0, nb - 1)
    curve = np.zeros((nb, 3)); cnt = np.zeros(nb)
    np.add.at(curve, bh, Hp); np.add.at(cnt, bh, 1)
    good = cnt > 0
    for d in range(3):
        curve[:, d] = np.interp(cen, cen[good], curve[good, d] / cnt[good])
    sig = sigma_deg / bin_deg
    curve = _gauss_periodic_free(curve, sig)
    tan = np.gradient(curve, axis=0)
    tan = _gauss_periodic_free(tan, sig)
    tan /= np.maximum(np.linalg.norm(tan, axis=1, keepdims=True), 1e-9)
    # hinge coordinate of every vertex: harmonic extension of the hinge angle over the leaflet surface
    # (a leaflet point belongs to the part of the hinge it hangs from, also near commissures and the free edge)
    if tri is not None:
        ph_v = harmonic_extend(len(P), tri, hinge, ph_h, init=np.clip(ph_v, lo_, hi_))
    bv = np.clip(np.digitize(np.clip(ph_v, lo_, hi_), edges) - 1, 0, nb - 1)
    R0 = P - curve[bv]
    dist = np.linalg.norm(R0, axis=1)
    alpha = np.full(nb, np.nan)
    for i in range(nb):
        m = np.nonzero(bv == i)[0]
        if len(m) < 3:
            continue
        j = m[np.argmax(dist[m])]
        e = tan[i]
        ch = R0[j] - (R0[j] @ e) * e
        npj = n - (n @ e) * e
        if np.linalg.norm(ch) < 1.0:
            continue
        alpha[i] = np.arctan2(np.cross(ch, npj) @ e, ch @ npj) * np.linalg.norm(npj)
    ok = ~np.isnan(alpha)
    alpha = np.interp(cen, cen[ok], alpha[ok])
    alpha = _gauss_periodic_free(alpha, sig)
    ang = np.clip((KAPPA[kind] if kappa is None else kappa) * alpha, -np.radians(MAX_DEG), np.radians(MAX_DEG))

    # continuous per-vertex quantities by interpolation in phi
    phc = np.clip(ph_v, cen[0], cen[-1])
    piv = np.stack([np.interp(phc, cen, curve[:, d]) for d in range(3)], 1)
    ax = np.stack([np.interp(phc, cen, tan[:, d]) for d in range(3)], 1)
    ax /= np.maximum(np.linalg.norm(ax, axis=1, keepdims=True), 1e-9)
    R = P - piv
    scale = np.ones(nb)
    reduced = 0
    if sdf is not None:
        s0 = sdf(P)
        raw = np.ones(nb)
        for it in range(30):
            sc_v = np.interp(phc, cen, scale)
            Rn = rodrigues(R, ax, np.interp(phc, cen, ang) * sc_v)
            s1 = sdf(piv + Rn)
            bad = (s1 < -clear_mm) & (s0 >= -clear_mm) & (np.linalg.norm(R, axis=1) > 1.5)
            if not bad.any():
                break
            raw[np.unique(bv[bad])] *= 0.85
            from scipy.ndimage import minimum_filter1d
            scale = _gauss_periodic_free(minimum_filter1d(raw, max(int(sig), 1), mode='nearest'), sig / 2)
        reduced = int((scale < 0.999).sum())
    a_v = np.interp(phc, cen, ang * scale)
    Rn = rodrigues(R, ax, a_v)
    disp = smooth_on_points(P, Rn - R, radius=0.5, iters=2)
    if kind == 'sl':
        # cusp belly: wide smoothing removes local folding of the thin cupped cusp; the hinge band (<1 mm)
        # keeps the exact hinge rotation so the cusp stays attached to the root wall
        dh = cKDTree(ring).query(P)[0]
        wide = smooth_on_points(P, disp.copy(), radius=1.8, iters=10)
        s = np.clip((dh - 1.0) / 3.0, 0, 1); s = (s * s * (3 - 2 * s))[:, None]
        disp = (1 - s) * disp + s * wide
    disp = disp.astype(np.float32)
    info = dict(sections=int(nb), mean_open_deg=round(float(np.degrees(np.abs(ang * scale)).mean()), 1),
                max_open_deg=round(float(np.degrees(np.abs(ang * scale)).max()), 1),
                sections_reduced_for_wall_contact=reduced)
    return disp, info


def harmonic_extend(nv, tri, fixed_idx, fixed_val, init=None):
    """Solve the graph Laplace equation on the mesh with Dirichlet values on fixed_idx (natural boundary elsewhere)."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve
    E = np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    E = np.unique(np.sort(E, 1), axis=0)
    A = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(nv, nv))
    A = (A + A.T).tocsr()
    deg = np.asarray(A.sum(1)).ravel()
    Lap = sp.diags(deg) - A
    fixed = np.zeros(nv, bool); fixed[fixed_idx] = True
    free = ~fixed
    x = np.zeros(nv) if init is None else init.astype(float).copy()
    x[fixed_idx] = fixed_val
    # vertices in components that touch no fixed vertex keep their initial value
    from scipy.sparse.csgraph import connected_components
    ncomp, lab = connected_components(A, directed=False)
    has = np.zeros(ncomp, bool); has[lab[fixed]] = True
    solve = free & has[lab]
    Lff = Lap[solve][:, solve]
    rhs = -Lap[solve][:, fixed] @ x[fixed]
    x[solve] = spsolve(Lff.tocsc(), rhs)
    return x


def smooth_on_points(P, D, radius=0.7, iters=4):
    """Average the displacement over neighbours (Jacobi iterations): removes seams between hinge strips
    while keeping the leaflet's thickness (both faces of the thin leaflet move together)."""
    nb = cKDTree(P).query_ball_point(P, radius)
    idx = np.concatenate([np.asarray(n, np.int64) for n in nb])
    cnt = np.array([len(n) for n in nb])
    row = np.repeat(np.arange(len(P)), cnt)
    for _ in range(iters):
        acc = np.zeros_like(D)
        np.add.at(acc, row, D[idx])
        D = acc / cnt[:, None]
    return D


def chord_field(Pc, leaflet_P, leaflet_D, tissue_P, tri=None, graph_iters=40):
    """Chordae follow their leaflet at the tip and stay fixed at the papillary end (t = share of the way to the leaflet).
    The raw field changes too fast across short chords, so it is smoothed along the chord mesh itself (graph Laplacian),
    which keeps each tube section moving together; the price is that tips can lag the leaflet when the valve is wide open."""
    tl = cKDTree(leaflet_P)
    dl, il = tl.query(Pc)
    tt = cKDTree(tissue_P)
    dt, _ = tt.query(Pc)
    t = dt / np.maximum(dt + dl, 1e-6)
    D = leaflet_D[il] * t[:, None]
    if tri is None:
        return smooth_on_points(Pc, D, radius=1.6, iters=10).astype(np.float32)
    import scipy.sparse as sp
    E = np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    A = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(len(Pc), len(Pc)))
    A = ((A + A.T) > 0).astype(float).tocsr()
    deg = np.maximum(np.asarray(A.sum(1)).ravel(), 1)
    for _ in range(graph_iters):
        D = 0.5 * D + 0.5 * (A @ D) / deg[:, None]
    return D.astype(np.float32)


def follow_nearest(Pn, src_P, src_D, k=40):
    """Small bodies (nodules of Arantius) move as one piece with the cusp region around them."""
    _, i = cKDTree(src_P).query(Pn.mean(0), k=k)
    return np.repeat(src_D[i].mean(0)[None], len(Pn), 0)
