"""AMS Heart - Stage 12: one shared cardiac-cycle timeline for ECG, pressures, volumes, valves, flow and sounds.

Everything runs on the Stage 11 clock (ams_heart_motion): 75 BPM, 800 ms, t = 0 at the start of atrial systole.
All curves are REPRESENTATIVE TEXTBOOK SHAPES (Wiggers diagram style), not patient data and not a simulation.
Chamber volumes are the model's own measured volumes (validation_v007.json), not the brief's 120 ml targets.

usage: python ams_heart_physiology_v008.py <validation_v007.json> <out_dir>
writes: timeline_1ms.json, timeline_frames.json (48 frames), heart_sounds_cycle.wav, Wiggers chart PNG,
        consistency_checks.json
"""
import sys, os, json, wave as wavmod
import numpy as np
from scipy.interpolate import PchipInterpolator

T = 800.0
FPS = 60
NF = 48

PHASES = [("Atrial systole", 0, 100), ("Isovolumetric contraction", 100, 150), ("Rapid ejection", 150, 270),
          ("Reduced ejection", 270, 420), ("Isovolumetric relaxation", 420, 500), ("Rapid filling", 500, 620),
          ("Diastasis (reduced filling)", 620, 800)]
EVENTS = {"AV valves close (S1: M1, T1)": 100, "Semilunar valves open": 150,
          "Semilunar valves close (S2: A2, P2)": 420, "AV valves open": 500}

# ----------------------------------------------------------------------------- pressures (mmHg), periodic keyframes
PRESS = {
    "LV": [(0, 6), (60, 10), (80, 10.3), (100, 10.5), (125, 40), (150, 80.5), (200, 111), (250, 120), (300, 117), (380, 105),
           (420, 98), (450, 55), (480, 22), (500, 11), (530, 3), (620, 3.5), (700, 4.5), (800, 6)],
    "Aorta": [(0, 84), (100, 81), (150, 80), (200, 108), (250, 118), (300, 116), (380, 104), (420, 98), (432, 92),
              (447, 97), (520, 94), (650, 88), (800, 84)],
    "LA": [(0, 7), (60, 11), (80, 10.8), (100, 10.4), (125, 9.5), (200, 4), (300, 6), (420, 10), (480, 12), (500, 11.5), (560, 6),
           (650, 6), (800, 7)],
    "RV": [(0, 3), (60, 4.5), (100, 5.6), (125, 9), (150, 11.5), (230, 25), (300, 24), (420, 15.9), (435, 11),
           (450, 8.5), (480, 7.0), (500, 5.4), (530, 2.2), (620, 2), (800, 3)],
    "Pulmonary artery": [(0, 13), (100, 11.5), (150, 11), (230, 24), (300, 23), (420, 16.2), (432, 14.6), (447, 15.2),
                         (600, 13.5), (800, 13)],
    "RA": [(0, 4), (60, 7), (100, 5.5), (125, 5.5), (200, 2), (420, 5), (480, 6), (500, 5.6), (560, 3), (800, 4)],
}


def periodic_pchip(keys):
    k = np.array(keys, float)
    x = np.r_[k[:-1, 0] - T, k[:, 0], k[1:, 0] + T]
    y = np.r_[k[:-1, 1], k[:, 1], k[1:, 1]]
    f = PchipInterpolator(x, y)
    return lambda t: f(np.mod(np.asarray(t, float), T))


PF = {k: periodic_pchip(v) for k, v in PRESS.items()}

# ----------------------------------------------------------------------------- ECG (lead II-like), mV
# P wave onset at about -110 ms (electro-mechanical delay before atrial systole), PR 160 ms, QRS 50-140 ms (90 ms),
# Q onset to S1 50 ms, T wave ends about 430 ms (QT about 380 ms, QTc Bazett about 425 ms; S2 falls just before the T wave ends).
# v008b: the first v008 timing had a 48 ms QRS, too narrow for a normal adult (about 80-100 ms); widened and shifted 20 ms earlier.
ECG_WAVES = [("P", -65, 18, 18, 0.15), ("Q", 58, 6, 6, -0.08), ("R", 86, 9, 9, 1.25), ("S", 112, 8, 10, -0.28),
             ("T", 340, 45, 28, 0.32)]


def ecg(t):
    t = np.asarray(t, float)
    y = np.zeros_like(t)
    for _, c, sl, sr, a in ECG_WAVES:
        for sh in (-T, 0.0, T):
            d = t - (c + sh)
            s = np.where(d < 0, sl, sr)
            y += a * np.exp(-0.5 * (d / s) ** 2)
    return y


ECG_EVENTS = {"P wave onset": -110 % T, "QRS onset": 50, "R peak": 86, "QRS end": 140, "T peak": 340, "T end": 430}

# ----------------------------------------------------------------------------- electrical activation (conduction overlay)
ACTIVATION_MS = {  # start, end of depolarisation for each part (mech clock, may be negative = previous cycle)
    "SA node": (-110, -105), "Atrial myocardium (right)": (-108, -55), "Atrial myocardium (left)": (-90, -30),
    "Internodal pathways": (-108, -80), "AV node": (-80, 20), "Bundle of His": (20, 35),
    "Right bundle branch": (35, 52), "Left bundle branch": (35, 50), "Purkinje network": (45, 85),
    "Ventricular myocardium": (50, 140), "Ventricular repolarisation": (290, 430),
}

# ----------------------------------------------------------------------------- heart sounds
SOUNDS = [  # (name, ms, base Hz, decay ms, duration ms, relative amplitude)
    ("M1", 100, 70.0, 22.0, 90.0, 1.0), ("T1", 122, 62.0, 22.0, 80.0, 0.6),
    ("A2", 420, 105.0, 12.0, 55.0, 0.85), ("P2", 440, 95.0, 12.0, 50.0, 0.45),
]


def heart_sound_track(duration_s, stretch=1.0, sr=44100, seed=4):
    """Sounds placed on the (possibly slowed) clock. Pitch is kept; only timing is stretched."""
    rng = np.random.default_rng(seed)
    n = int(round(duration_s * sr))
    y = np.zeros(n)
    cyc_s = T / 1000.0 * stretch
    k = 0
    while k * cyc_s < duration_s + 1:
        for name, ms, f0, tau, dur, amp in SOUNDS:
            t0 = k * cyc_s + ms / 1000.0 * stretch
            i0 = int(t0 * sr)
            m = int(dur / 1000.0 * sr * (1 + 0.5 * (stretch > 1)))
            if i0 >= n or i0 + m <= 0:
                continue
            tt = np.arange(m) / sr
            env = (1 - np.exp(-tt / 0.004)) * np.exp(-tt / (tau / 1000.0 * (1 + 0.6 * (stretch > 1))))
            sig = (np.sin(2 * np.pi * f0 * tt) + 0.55 * np.sin(2 * np.pi * 2.03 * f0 * tt + 0.7)
                   + 0.30 * np.sin(2 * np.pi * 3.1 * f0 * tt + 1.3))
            noise = rng.standard_normal(m)
            noise = np.convolve(noise, np.ones(40) / 40, mode="same")
            seg = amp * env * (sig + 0.35 * noise / (np.abs(noise).max() + 1e-9))
            a, b = max(i0, 0), min(i0 + m, n)
            y[a:b] += seg[a - i0:b - i0]
        k += 1
    y /= (np.abs(y).max() + 1e-9)
    return (0.7 * y).astype(np.float64)


def write_wav(path, y, sr=44100):
    d = (np.clip(y, -1, 1) * 32767).astype("<i2")
    with wavmod.open(path, "wb") as w:
        w.setnchannels(1); w.setsampwidth(2); w.setframerate(sr); w.writeframes(d.tobytes())


# ----------------------------------------------------------------------------- valves and flow
def valve_states(t):
    """1 = open. Pressure-derived: an AV valve is open when atrial > ventricular pressure,
    a semilunar valve when ventricular > arterial pressure (with the event times as guards)."""
    t = np.mod(np.asarray(t, float), T)
    mitral = (PF["LA"](t) > PF["LV"](t)).astype(float)
    tricuspid = (PF["RA"](t) > PF["RV"](t)).astype(float)
    aortic = (PF["LV"](t) > PF["Aorta"](t)).astype(float)
    pulmonary = (PF["RV"](t) > PF["Pulmonary artery"](t)).astype(float)
    return dict(mitral=mitral, tricuspid=tricuspid, aortic=aortic, pulmonary=pulmonary)


def main(val_json, out):
    os.makedirs(out, exist_ok=True)
    V = json.load(open(val_json))
    ph = np.array(V["phase_ms"], float)
    vols = {k: np.array(v, float) for k, v in V["chamber_volume_ml"].items()}
    t1 = np.arange(0, 800, 1.0)
    vol1 = {}
    for k, v in vols.items():
        x = np.r_[ph - T, ph, ph + T]; y = np.r_[v, v, v]
        vol1[k] = PchipInterpolator(x, y)(t1)
    flow1 = {k: -np.gradient(v, t1) * 1000.0 for k, v in vol1.items()}   # ml/s; + = chamber emptying
    pr1 = {k: f(t1) for k, f in PF.items()}
    vs1 = valve_states(t1)
    e1 = ecg(t1)
    phase_name = [next(p[0] for p in PHASES if p[1] <= t < p[2]) for t in t1]

    # ---- consistency checks between the pressure-derived valve timing and the clock's events
    def edges(x):
        d = np.diff(np.r_[x[-1], x])
        return [int(t1[i]) for i in np.where(d > 0)[0]], [int(t1[i]) for i in np.where(d < 0)[0]]
    checks = {}
    for vname, (o_ev, c_ev) in {"mitral": (500, 100), "tricuspid": (500, 100), "aortic": (150, 420),
                                "pulmonary": (150, 420)}.items():
        op, cl = edges(vs1[vname])
        checks[vname] = {"opens_ms": op, "closes_ms": cl, "clock_open_ms": o_ev, "clock_close_ms": c_ev,
                         "max_error_ms": max([min(abs(o - o_ev), 800 - abs(o - o_ev)) for o in op] +
                                             [min(abs(c - c_ev), 800 - abs(c - c_ev)) for c in cl])}
    # ventricular volume must not change much while all valves are shut (isovolumetric phases)
    iso = {}
    for side, vk in (("left", "LV"), ("right", "RV")):
        for nm, a, b in (("isovolumetric contraction", 100, 150), ("isovolumetric relaxation", 420, 500)):
            iso[f"{side} {nm}"] = round(float(np.ptp(vol1[vk][a:b])), 2)
    checks["volume_change_ml_during_isovolumetric_phases"] = iso
    checks["ecg"] = {"PR_ms": 160, "QRS_ms": 90, "QT_ms": 380, "QTc_Bazett_ms": round(380 / np.sqrt(0.8), 0),
                     "Q_onset_to_S1_ms": 50, "S2_vs_T_end_ms": 420 - 430}
    sv = {k: round(float(vol1[k].max() - vol1[k].min()), 1) for k in ("LV", "RV")}
    checks["stroke_volume_ml_model"] = sv
    checks["cardiac_output_l_per_min_model"] = round(sv["LV"] * 75 / 1000, 2)
    checks["note"] = ("Isovolumetric volume change is the model's kinematic leakage, not flow: no blood is moved "
                      "across a closed valve in the flow animation.")

    tl = {"units": {"time": "ms from start of atrial systole", "pressure": "mmHg", "volume": "ml (model)",
                    "flow": "ml/s (+ = chamber emptying)", "ecg": "mV (lead II-like, synthetic)"},
          "source": "Representative textbook (Wiggers) shapes tied to the AMS Stage 11 clock; not patient data.",
          "phases": PHASES, "events_ms": EVENTS, "ecg_events_ms": ECG_EVENTS, "ecg_waves": ECG_WAVES,
          "activation_ms": ACTIVATION_MS, "sounds": SOUNDS, "pressure_keyframes": PRESS,
          "t_ms": t1.tolist(), "ecg": np.round(e1, 4).tolist(),
          "pressure": {k: np.round(v, 2).tolist() for k, v in pr1.items()},
          "volume": {k: np.round(v, 2).tolist() for k, v in vol1.items()},
          "flow": {k: np.round(v, 1).tolist() for k, v in flow1.items()},
          "valve_open": {k: v.astype(int).tolist() for k, v in vs1.items()}, "phase": phase_name}
    json.dump(tl, open(os.path.join(out, "timeline_1ms.json"), "w"))
    fr = {"fps": FPS, "frames": list(range(1, NF + 1)), "t_ms": [i * 1000 / FPS for i in range(NF)]}
    idx = [int(round(t)) % 800 for t in fr["t_ms"]]
    for key, src in (("ecg", {"ecg": e1}), ("pressure", pr1), ("volume", vol1), ("flow", flow1)):
        fr[key] = {k: [round(float(v[i]), 3) for i in idx] for k, v in src.items()}
    fr["valve_open"] = {k: [int(v[i]) for i in idx] for k, v in vs1.items()}
    fr["phase"] = [phase_name[i] for i in idx]
    json.dump(fr, open(os.path.join(out, "timeline_frames.json"), "w"), indent=0)
    json.dump(checks, open(os.path.join(out, "consistency_checks.json"), "w"), indent=1)
    write_wav(os.path.join(out, "heart_sounds_one_cycle.wav"), heart_sound_track(0.8))
    chart(t1, e1, pr1, vol1, flow1, vs1, os.path.join(out, "AMS_Heart_Wiggers_Timeline_v008.png"))
    print(json.dumps(checks, indent=1))


def chart(t1, e1, pr1, vol1, flow1, vs1, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(6, 1, figsize=(13, 15), sharex=True,
                           gridspec_kw={"height_ratios": [3, 1.6, 1.6, 1.4, 1.1, 0.9]})
    cols = ["#f2f2f2", "#e3e3e3"]
    for a in ax:
        for i, (n, s, e) in enumerate(PHASES):
            a.axvspan(s, e, color=cols[i % 2], zorder=0)
        for t in (100, 150, 420, 500):
            a.axvline(t, color="#888", lw=0.8, ls="--", zorder=1)
    ax[0].plot(t1, pr1["Aorta"], color="#c0392b", lw=2, label="Aorta")
    ax[0].plot(t1, pr1["LV"], color="#7b1f1f", lw=2, label="Left ventricle")
    ax[0].plot(t1, pr1["LA"], color="#e67e22", lw=2, label="Left atrium")
    ax[0].set_ylabel("Left heart pressure (mmHg)"); ax[0].legend(loc="center right", fontsize=9)
    ax[1].plot(t1, pr1["Pulmonary artery"], color="#2471a3", lw=2, label="Pulmonary artery")
    ax[1].plot(t1, pr1["RV"], color="#1b4f72", lw=2, label="Right ventricle")
    ax[1].plot(t1, pr1["RA"], color="#5dade2", lw=2, label="Right atrium")
    ax[1].set_ylabel("Right heart (mmHg)"); ax[1].legend(loc="upper right", fontsize=9)
    ax[2].plot(t1, vol1["LV"], color="#7b1f1f", lw=2, label="LV (model)")
    ax[2].plot(t1, vol1["RV"], color="#1b4f72", lw=2, label="RV (model)")
    ax[2].set_ylabel("Volume (ml)"); ax[2].legend(loc="upper right", fontsize=9)
    ax[3].plot(t1, e1, color="#111", lw=1.6)
    ax[3].set_ylabel("ECG (mV)")
    snd = heart_sound_track(0.8, sr=8000)
    ax[4].plot(np.arange(len(snd)) / 8.0, snd, color="#333", lw=0.6)
    ax[4].set_ylabel("Heart sounds")
    for n, ms in (("S1", 100), ("S2", 420)):
        ax[4].text(ms + 8, 0.8, n, fontsize=11, transform=ax[4].get_xaxis_transform())
    for i, (k, c) in enumerate((("mitral", "#e67e22"), ("aortic", "#c0392b"), ("tricuspid", "#5dade2"),
                                ("pulmonary", "#2471a3"))):
        ax[5].fill_between(t1, i, i + 0.8 * vs1[k], step="mid", color=c)
        ax[5].text(805, i + 0.2, k, fontsize=9)
    ax[5].set_yticks([]); ax[5].set_ylabel("Valve open")
    ax[5].set_xlabel("Time from start of atrial systole (ms), one beat at 75 BPM")
    ax[0].set_title("AMS Anatomy heart: one cardiac cycle on the shared animation clock\n"
                    "(representative textbook pressures, ECG and sounds; volumes from the AMS model)")
    for i, (n, s, e) in enumerate(PHASES):
        ax[0].text((s + e) / 2, 128, n.replace(" (reduced filling)", "").replace(" ", "\n", 1), ha="center",
                   va="bottom", fontsize=8)
    ax[0].set_ylim(0, 145)
    ax[-1].set_xlim(0, 800)
    fig.tight_layout()
    fig.savefig(path, dpi=130)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
