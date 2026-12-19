"""AMS Anatomy - Organ 001 Heart - Section 17: cross-section planes (shared by texture baking and Blender).

Each plane: centre c, in-plane axes ex, ey, normal n = ex x ey. The half-space on the +n side is removed by a
non-destructive Boolean, and the camera looks along -n at the cut face. View-up is ey.
"""
import numpy as np
import ams_heart_internal as I
from ams_heart_field import nrm, E1, E2, E3, M
from ams_heart_features import L


def _plane(name, c, n, up, half=62.0, dist=None, target=None, label=""):
    n = nrm(n)
    ey = nrm(np.asarray(up, float) - np.dot(up, n) * n)
    ex = np.cross(ey, n)
    return {"name": name, "c": np.asarray(c, float), "ex": ex, "ey": ey, "n": n, "half": half,
            "target": np.asarray(target if target is not None else c, float), "dist": dist, "label": label}


def planes():
    P = []
    up = np.array([0.0, 0, 1])
    # anterior coronal cutaway (anterior walls removed): camera in front
    P.append(_plane("Anterior_Cutaway", (0, 4, 15), (0, -1, 0), up, half=75, target=(2, 4, 12),
                    label="Anterior cutaway (coronal cut, anterior walls removed)"))
    # four-chamber plane: contains the LV long axis and the tricuspid centre
    tv = I.TV_C - M
    ey4 = nrm(tv - tv.dot(E1) * E1)
    n4 = np.cross(E1, ey4)
    if n4[1] > 0:
        n4 = -n4
    P.append(_plane("Four_Chamber", M + 20 * E1, n4, -E1, half=72, label="Four-chamber section"))
    # LV two-chamber long axis (perpendicular to the four-chamber plane, through the LV axis)
    n2 = ey4 if ey4[0] < 0 else -ey4
    P.append(_plane("LV_Long_Axis_Two_Chamber", M + 20 * E1, -n2, -E1, half=72, label="LV long axis (two-chamber) section"))
    # LVOT / three-chamber: contains the LV axis and the aortic annulus
    ao = I.AO_ANN - M
    eyl = nrm(ao - ao.dot(E1) * E1)
    nl = np.cross(E1, eyl)
    if nl[1] > 0:
        nl = -nl
    P.append(_plane("LVOT_Three_Chamber", M + 15 * E1, nl, -E1, half=72, label="LVOT (three-chamber) long axis section"))
    # RV inflow-outflow (RVOT): plane through the tricuspid centre, the pulmonary valve and the RV body
    a, b, c3 = I.TV_C, I.PV_C, L(45, 40.0, 55)
    nr = nrm(np.cross(b - a, c3 - a))
    if nr[1] > 0:
        nr = -nr
    P.append(_plane("RVOT_Inflow_Outflow", (a + b + c3) / 3, nr, b - c3, half=70, label="RV inflow and outflow (RVOT) section"))
    # short axis: camera on the apical side looking towards the base (echo convention)
    for nm, u in (("Short_Axis_Basal", 8.0), ("Short_Axis_Mid_Papillary", 38.0), ("Short_Axis_Apical", 60.0)):
        P.append(_plane(nm, M + u * E1, E1, -E2, half=58 if u < 30 else 50, label=nm.replace("_", " ") + f" (u = {u:.0f} mm)"))
    return P


def valve_views():
    """Close-up planes/cameras for each valve: atrial or arterial en-face view and an apparatus section."""
    V = []
    cavs = I.make_cavities()
    mo = [c for c in cavs if c.name == "Mitral_Orifice"][0]
    to = [c for c in cavs if c.name == "Tricuspid_Orifice"][0]
    ar = [c for c in cavs if c.name == "Aortic_Root_Sinus_Lumen"][0]
    pr = [c for c in cavs if c.name == "Pulmonary_Root_Sinus_Lumen"][0]
    # mitral, surgeon's (atrial) view: cut 5 mm on the atrial side of the annulus, look along the flow axis
    V.append(_plane("Valve_Mitral_Atrial_View", mo.c - 5.0 * mo.a, -mo.a, I.AO_ANN - mo.c, half=26, target=mo.c + 3 * mo.a,
                    label="Mitral valve, atrial (surgical) view"))
    # mitral apparatus: plane through the flow axis and the commissural axis (shows both papillary muscles)
    n = np.cross(mo.a, mo.e1)
    if n @ (I.AO_ANN - mo.c) < 0:
        n = -n
    V.append(_plane("Valve_Mitral_Apparatus_Section", mo.c + 18 * mo.a, n, -mo.a, half=34, label="Mitral apparatus section (leaflets, chordae, papillary muscles)"))
    V.append(_plane("Valve_Tricuspid_Atrial_View", to.c - 5.0 * to.a, -to.a, I.PV_C - to.c, half=26, target=to.c + 3 * to.a,
                    label="Tricuspid valve, atrial view"))
    n = np.cross(to.a, to.e1)
    if n[1] > 0:
        n = -n
    V.append(_plane("Valve_Tricuspid_Apparatus_Section", to.c + 18 * to.a, n, -to.a, half=36, label="Tricuspid apparatus section"))
    # aortic: en-face from the aorta (cut just above the STJ), and a longitudinal root section
    V.append(_plane("Valve_Aortic_From_Above", ar.c0 + (ar.Lz + 3.0) * ar.a, ar.a, (0, -1, 0), half=22, target=ar.c0 + 0.6 * ar.Lz * ar.a,
                    label="Aortic valve from above (closed cusps, coronary ostia)"))
    lm = I.LM_START - ar.c0
    n = nrm(np.cross(ar.a, lm - lm.dot(ar.a) * ar.a))
    if n[1] > 0:
        n = -n
    V.append(_plane("Valve_Aortic_Root_Section", ar.c0 + 0.5 * ar.Lz * ar.a, n, ar.a, half=26, label="Aortic root longitudinal section"))
    V.append(_plane("Valve_Pulmonary_From_Above", pr.c0 + (pr.Lz + 2.0) * pr.a, pr.a, (0, 1, 0), half=20, target=pr.c0 + 0.6 * pr.Lz * pr.a,
                    label="Pulmonary valve from above"))
    n = nrm(np.cross(pr.a, [1.0, 0, 0]))
    if n[1] > 0:
        n = -n
    V.append(_plane("Valve_Pulmonary_Root_Section", pr.c0 + 0.5 * pr.Lz * pr.a, n, pr.a, half=24, label="Pulmonary root longitudinal section"))
    return V
