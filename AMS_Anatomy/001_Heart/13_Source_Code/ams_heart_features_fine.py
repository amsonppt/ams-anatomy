"""AMS Anatomy - Organ 001 Heart - Stage 7 detail pass: fine trabeculae carneae.

The Gate 2 features (ams_heart_features.py) carry the large muscular structures and ~45 coarse ridges, united with the
wall by a 1.6 mm fillet. That fillet blurs anything thinner than ~1 mm, so the fine meshwork seen on specimens and on the
user's reference sheet (dense LV apical trabeculation, RV meshwork between the coarse trabeculae) is built here as a
second feature set, united with a much smaller fillet (FINE_K) in ams_heart_build_volumetric.py.

  LV  ~80 short fine ridges in the apical and inferolateral two fifths (r 0.55-0.95 mm), mostly longitudinal with oblique
      cross-links, plus small free bridges across apical recesses
  RV  ~60 fine ridges between the coarse trabeculae on the free wall and apical septum, plus small bridges
  RA  fine secondary pectinate branches between the main pectinate muscles
Positions and sizes are reference-based approximations, not measurements.
Usage: python ams_heart_features_fine.py <out.pkl> [seed]
"""
import sys, pickle
import numpy as np
from ams_heart_features import (Feature, ridge, L, lv_r, rv_mid, rv_sep, rv_free, to_local)

FINE_K = 0.5          # fillet radius of fine features (mm)


def _pap_lv(th):
    return -128 < th < -72 or 102 < th < 153


def lv_fine(rng):
    F, n = [], 0
    for i in range(82):
        for _ in range(20):
            th0 = rng.uniform(-180, 180)
            u0 = rng.uniform(40, 70)
            if not (_pap_lv(th0) and u0 < 66):
                break
        length = rng.uniform(6, 17)
        oblique = rng.uniform() < 0.35
        dth = rng.uniform(-35, 35) if oblique else rng.uniform(-10, 10)
        u1 = min(u0 + length * (0.55 if oblique else 1.0), 76)
        k = 4
        us = np.linspace(u0, u1, k)
        ths = th0 + np.linspace(0, dth, k) + np.r_[0, rng.normal(0, 2.5, k - 2), 0]
        g = [L(u, lv_r(u, t) - 1.0, t) for u, t in zip(us, ths)]
        r = rng.uniform(0.55, 0.95)
        try:
            F.append(ridge(f"LV_Fine_Trabecula_{n:02d}", "LV", g, [r * 0.7, r, r * 0.9, r * 0.6], protrude=0.8,
                           kind="trabecula_fine"))
            n += 1
        except Exception:
            pass
    for i in range(12):
        th0 = rng.uniform(-180, 180)
        if _pap_lv(th0):
            th0 += 70
        u = rng.uniform(56, 72)
        span = rng.uniform(14, 26)
        a = L(u, lv_r(u, th0) + 0.4, th0)
        b = L(u + rng.uniform(-2.5, 2.5), lv_r(u, th0 + span) + 0.4, th0 + span)
        mu, mr, mt = to_local((0.5 * (a + b))[None])
        mid = L(mu[0], mr[0] * 0.95, np.degrees(mt[0]))
        r = rng.uniform(0.5, 0.75)
        F.append(Feature(f"LV_Fine_Bridge_{i:02d}", "LV", "trabecula_fine", [a, mid, b], [r * 1.2, r * 0.8, r * 1.2],
                         step=0.4))
    return F


def rv_fine(rng):
    F, n = [], 0
    for i in range(64):
        wall = "free" if rng.uniform() < 0.72 else "sep"
        th0 = rng.uniform(-15, 140)
        if wall == "sep" and th0 < 40:
            th0 += 50
        u0 = rng.uniform(22 if wall == "free" else 36, 62)
        length = rng.uniform(7, 16)
        dth = rng.uniform(-22, 22)
        k = 4
        us = np.linspace(u0, min(u0 + length, 67), k)
        ths = th0 + np.linspace(0, dth, k)
        f = 0.9 if wall == "free" else 0.1
        g = [rv_mid(u, t, f) for u, t in zip(us, ths)]
        r = rng.uniform(0.5, 0.9)
        try:
            F.append(ridge(f"RV_Fine_Trabecula_{n:02d}", "RV", g, [r * 0.7, r, r * 0.9, r * 0.6], protrude=0.72,
                           kind="trabecula_fine"))
            n += 1
        except Exception:
            pass
    for i in range(9):
        t = rng.uniform(30, 130)
        u = rng.uniform(44, 62)
        a = L(u, rv_free(u, t) + 0.5, t)
        b = L(u + rng.uniform(-3, 3), rv_free(u, t + rng.uniform(12, 22)) + 0.5, t + rng.uniform(12, 22))
        mu, mr, mt = to_local((0.5 * (a + b))[None])
        mid = L(mu[0], 0.5 * (mr[0] + rv_sep(mu[0], np.degrees(mt[0]))) * 0.9 + 0.1 * mr[0], np.degrees(mt[0]))
        r = rng.uniform(0.6, 0.9)
        F.append(Feature(f"RV_Fine_Bridge_{i:02d}", "RV", "trabecula_fine", [a, mid, b], [r * 1.2, r * 0.8, r * 1.2],
                         step=0.4))
    return F


def ra_fine(rng, coarse):
    """Thin secondary pectinates: short ridges between neighbouring main pectinate muscles."""
    F = []
    pm = [f for f in coarse if f.name.startswith("RA_Pectinate_Muscle_")]
    for i, (a, b) in enumerate(zip(pm[:-1], pm[1:])):
        pa, pb = a.tube.pts, b.tube.pts
        for j, s in enumerate((0.35, 0.65)):
            p = pa[int(s * (len(pa) - 1))]
            q = pb[int((s + rng.uniform(-0.12, 0.12)) * (len(pb) - 1))]
            r = rng.uniform(0.4, 0.6)
            try:
                F.append(ridge(f"RA_Fine_Pectinate_{i:02d}_{j}", "RA", [p, 0.5 * (p + q), q], [r, r * 0.8, r],
                               protrude=0.75, kind="pectinate_fine"))
            except Exception:
                pass
    return F


def make_fine(coarse, seed=20261216 + 7):
    rng = np.random.default_rng(seed)
    return lv_fine(rng) + rv_fine(rng) + ra_fine(rng, coarse)


if __name__ == "__main__":
    out = sys.argv[1]
    coarse = pickle.load(open("/home/user/work/v004/feats_v004.pkl", "rb"))
    F = make_fine(coarse, int(sys.argv[2]) if len(sys.argv) > 2 else 20261223)
    pickle.dump(F, open(out, "wb"))
    from collections import Counter
    print(len(F), Counter(f.name.split("_")[0] + "_" + f.name.split("_")[2] for f in F))
