"""AMS Heart - Stage 12: put the rendered frames next to a synced physiology panel and encode 60 fps MP4s with sound.

Layout (1920 x 1080): the 1080 x 1080 render on the left, a panel on the right with
  * the cardiac phase and the time in the 800 ms cycle (75 BPM),
  * the synthetic ECG (P, QRS, T), left-heart pressures (LV, aorta, LA) and ventricular volumes, each with a moving
    cursor, from the shared Stage 12 timeline (timeline_1ms.json),
  * the open or closed state of the four valves, S1 and S2 markers,
  * a legend that states what is illustrative.
The heart sounds (synthetic S1 and S2) are placed on the same clock and muxed into the MP4.

usage: python ams_heart_overlay_v008.py <frames_dir> <prefix> <labels.json|-> <slow|1x> <loops> <view A|B>
                                        <timeline_1ms.json> <out.mp4>
  slow : frames 1..144 are one beat (3x slower, 2.4 s per beat)
  1x   : frames 1, 4, 7, ... 142 are one beat in real time (0.8 s per beat)
"""
import sys, os, json, subprocess, tempfile, shutil, importlib.util
import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

frames_dir, prefix, labels_f, mode, loops, view, tl_f, out_mp4 = sys.argv[1:9]
loops = int(loops)
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("phys", os.path.join(HERE, "ams_heart_physiology_v008.py"))
PH = importlib.util.module_from_spec(spec); spec.loader.exec_module(PH)

TL = json.load(open(tl_f))
T = 800.0
t = np.arange(800)
ecg = np.array(TL["ecg"]); pr = {k: np.array(v) for k, v in TL["pressure"].items()}
vol = {k: np.array(v) for k, v in TL["volume"].items()}
vo = {k: np.array(v) for k, v in TL["valve_open"].items()}
phase = TL["phase"]

W, H, SQ = 1920, 1080, 1080
PW = W - SQ
FD = "/usr/share/fonts/opentype/inter/"
fnt = lambda w, s: ImageFont.truetype(FD + {"r": "Inter-Regular.otf", "m": "Inter-Medium.otf",
                                            "s": "Inter-SemiBold.otf", "b": "Inter-Bold.otf"}[w], s)
BG = (13, 15, 21)
TITLE = {"A": ("Blood flow through the heart", "Four-chamber cut, beating, synced to the ECG"),
         "B": ("The heart's conduction system", "From the SA node to the Purkinje network, synced to the ECG")}[view]
STRETCH = 3 if mode == "slow" else 1

# ---------------------------------------------------------------- static panel charts (drawn once)
CH = dict(x0=70, x1=PW - 40)
BOX = {"ecg": (282, 430), "p": (482, 692), "v": (740, 875)}
fig = plt.figure(figsize=(PW / 100, H / 100), dpi=100)
fig.patch.set_facecolor(np.array(BG) / 255)

def ax_at(key):
    y0, y1 = BOX[key]
    a = fig.add_axes([CH["x0"] / PW, 1 - y1 / H, (CH["x1"] - CH["x0"]) / PW, (y1 - y0) / H])
    a.set_facecolor(np.array(BG) / 255)
    for s in a.spines.values():
        s.set_color("#3a3f4c")
    a.tick_params(colors="#9aa0ad", labelsize=10)
    a.set_xlim(0, 800)
    a.grid(color="#262a35", lw=0.6)
    return a

a1 = ax_at("ecg"); a1.plot(t, ecg, color="#4ade80", lw=1.6); a1.set_xticklabels([])
a1.set_ylabel("mV", color="#9aa0ad", fontsize=10)
for nm, x, y in (("P", 735, 0.22), ("QRS", 50, 1.15), ("T", 340, 0.42)):
    a1.text(x, y, nm, color="#bbf7d0", fontsize=11, ha="center")
a1.set_ylim(-0.4, 1.55)
a2 = ax_at("p")
for k, c, lab in (("LV", "#f87171", "Left ventricle"), ("Aorta", "#fb923c", "Aorta"), ("LA", "#f9a8d4", "Left atrium")):
    a2.plot(t, pr[k], color=c, lw=1.7, label=lab)
a2.set_ylabel("mmHg", color="#9aa0ad", fontsize=10); a2.set_xticklabels([]); a2.set_ylim(0, 135)
a2.legend(loc="upper right", fontsize=9, facecolor="#161922", edgecolor="#3a3f4c", labelcolor="#d4d7de")
a3 = ax_at("v")
a3.plot(t, vol["LV"], color="#f87171", lw=1.7, label="Left ventricle")
a3.plot(t, vol["RV"], color="#a78bfa", lw=1.7, label="Right ventricle")
a3.set_ylabel("ml (model)", color="#9aa0ad", fontsize=10)
a3.legend(loc="lower right", fontsize=9, facecolor="#161922", edgecolor="#3a3f4c", labelcolor="#d4d7de")
for a in (a1, a2, a3):
    for e in (100, 150, 420, 500):
        a.axvline(e, color="#3a3f4c", lw=0.8, ls="--")
tmp = tempfile.mkdtemp()
fig.savefig(os.path.join(tmp, "panel.png"), dpi=100, facecolor=fig.get_facecolor())
plt.close(fig)
PANEL = Image.open(os.path.join(tmp, "panel.png")).convert("RGB").resize((PW, H))

xpix = lambda ms: SQ + CH["x0"] + ms / T * (CH["x1"] - CH["x0"])
EVENTS = {100: "S1: mitral and tricuspid valves close", 150: "Aortic and pulmonary valves open",
          420: "S2: aortic and pulmonary valves close", 500: "Mitral and tricuspid valves open"}
LAB_NAMES = {"RA": "Right atrium", "RV": "Right ventricle", "LA": "Left atrium", "LV": "Left ventricle"}
labels = json.load(open(labels_f)) if labels_f != "-" else {}

seq = list(range(1, 145)) if mode == "slow" else list(range(1, 145, 3))
n_beat = len(seq)
out_dir = os.path.join(tmp, "f"); os.makedirs(out_dir)
cache = {}
for k in range(n_beat * loops):
    fno = seq[k % n_beat]
    ms = (k % n_beat) * T / n_beat
    if fno not in cache:
        im = Image.open(os.path.join(frames_dir, f"{prefix}_{fno:04d}.png")).convert("RGB")
        assert im.size == (SQ, SQ), im.size
        cache[fno] = im
    c = Image.new("RGB", (W, H), BG); c.paste(cache[fno], (0, 0)); c.paste(PANEL, (SQ, 0))
    d = ImageDraw.Draw(c, "RGBA")
    # titles
    d.text((SQ + 40, 34), TITLE[0], font=fnt("s", 34), fill=(240, 242, 246))
    sub = TITLE[1] + ("  |  3x slow motion" if STRETCH == 3 else "  |  real time")
    d.text((SQ + 40, 82), sub, font=fnt("r", 19), fill=(160, 166, 178))
    # phase
    ph = phase[int(ms) % 800]
    d.text((SQ + 40, 128), ph, font=fnt("m", 30), fill=(255, 255, 255))
    d.text((SQ + 40, 170), f"{ms:3.0f} ms of 800  |  75 beats per minute", font=fnt("r", 19), fill=(190, 194, 204))
    ev = [e for e in EVENTS if 0 <= ms - e < 45]
    if ev:
        d.text((SQ + 40, 204), EVENTS[ev[0]], font=fnt("m", 20), fill=(255, 205, 110))
    # chart titles
    d.text((SQ + CH["x0"], BOX["ecg"][0] - 26), "ECG (synthetic, lead II style)", font=fnt("m", 16), fill=(200, 204, 212))
    d.text((SQ + CH["x0"], BOX["p"][0] - 26), "Left-heart pressures (textbook shapes)", font=fnt("m", 16), fill=(200, 204, 212))
    d.text((SQ + CH["x0"], BOX["v"][0] - 26), "Ventricular volumes (this model); time axis in ms", font=fnt("m", 16), fill=(200, 204, 212))
    # cursor
    x = xpix(ms)
    for y0, y1 in BOX.values():
        d.line((x, y0, x, y1), fill=(255, 255, 255, 200), width=2)
    i = int(ms) % 800
    yy = BOX["ecg"][0] + (1 - (ecg[i] + 0.4) / 1.95) * (BOX["ecg"][1] - BOX["ecg"][0])
    d.ellipse((x - 5, yy - 5, x + 5, yy + 5), fill=(74, 222, 128))
    # S1 / S2 flash
    for e, nm in ((100, "S1"), (420, "S2")):
        dt = (ms - e) % 800
        if dt < 70:
            a = int(255 * (1 - dt / 70))
            d.text((xpix(e) + 8, BOX["ecg"][0] + 8), nm, font=fnt("b", 26), fill=(255, 205, 110, a))
    # valves
    y = 948
    d.text((SQ + 40, y - 28), "Valves", font=fnt("m", 16), fill=(200, 204, 212))
    for j, (k_, nm) in enumerate((("mitral", "Mitral"), ("tricuspid", "Tricuspid"), ("aortic", "Aortic"), ("pulmonary", "Pulmonary"))):
        op = vo[k_][i] > 0.5
        x0 = SQ + 40 + j * 196
        d.rounded_rectangle((x0, y, x0 + 182, y + 40), radius=20,
                            fill=(34, 120, 74, 255) if op else (52, 56, 66, 255))
        d.text((x0 + 91, y + 20), f"{nm}: {'open' if op else 'closed'}", font=fnt("m", 16),
               fill=(235, 255, 240) if op else (170, 174, 184), anchor="mm")
    # legend
    y = 1000
    if view == "A":
        d.ellipse((SQ + 40, y + 4, SQ + 56, y + 20), fill=(200, 30, 36)); d.text((SQ + 64, y), "Oxygen-rich blood (left heart)", font=fnt("r", 17), fill=(220, 222, 228))
        d.ellipse((SQ + 360, y + 4, SQ + 376, y + 20), fill=(50, 100, 230)); d.text((SQ + 384, y), "Oxygen-poor blood (right heart)", font=fnt("r", 17), fill=(220, 222, 228))
        d.text((SQ + 40, y + 34), "Colours are a teaching code. The flow is an illustrative model, not a fluid simulation.", font=fnt("r", 15), fill=(150, 156, 168))
    else:
        d.line((SQ + 40, y + 12, SQ + 70, y + 12), fill=(240, 185, 70), width=4); d.text((SQ + 80, y), "Conduction pathways", font=fnt("r", 17), fill=(220, 222, 228))
        d.ellipse((SQ + 300, y + 4, SQ + 316, y + 20), fill=(255, 170, 60)); d.text((SQ + 324, y), "Wall being activated", font=fnt("r", 17), fill=(220, 222, 228))
        d.text((SQ + 40, y + 34), "Rule-based activation timed to the synthetic ECG, not an electrophysiology simulation.", font=fnt("r", 15), fill=(150, 156, 168))
    # chamber labels (view A)
    for kk, (fx, fy) in labels.items():
        px, py = fx * SQ, fy * SQ
        tx = LAB_NAMES.get(kk, kk)
        bb = d.textbbox((px, py), tx, font=fnt("m", 18), anchor="mm")
        d.rounded_rectangle((bb[0] - 9, bb[1] - 5, bb[2] + 9, bb[3] + 5), radius=10, fill=(10, 12, 18, 150))
        d.text((px, py), tx, font=fnt("m", 18), fill=(255, 255, 255), anchor="mm")
    c.save(os.path.join(out_dir, f"o_{k + 1:05d}.png"), compress_level=1)

dur = n_beat * loops / 60.0
y = PH.heart_sound_track(dur, stretch=STRETCH)
wav = os.path.join(tmp, "s.wav"); PH.write_wav(wav, y)
cmd = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", "60", "-i", os.path.join(out_dir, "o_%05d.png"), "-i", wav,
       "-c:v", "libx264", "-preset", "slow", "-crf", "17", "-pix_fmt", "yuv420p", "-c:a", "aac", "-b:a", "160k",
       "-shortest", "-movflags", "+faststart", out_mp4]
subprocess.run(cmd, check=True)
shutil.copy(os.path.join(out_dir, f"o_{min(n_beat * loops, n_beat // 6 + 1):05d}.png"), out_mp4[:-4] + "_still.png")
shutil.rmtree(tmp)
print("WROTE", out_mp4, f"{dur:.1f} s", flush=True)
