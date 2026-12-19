"""AMS Anatomy heart, Stage 14: final registries and physiological parameters (v008).

Writes into 12_Validation/:
  AMS_Heart_Anatomical_Registry.csv     Gate 3 registry carried forward, statuses updated through Gate 4, plus the
                                        Stage 12 conduction paths and blood-flow routes
  AMS_Heart_Evidence_Registry.csv       every numeric or morphological claim the model relies on, with its source,
                                        how it was checked in this project and how confident we are
  AMS_Heart_Physiological_Parameters.json  final parameters (previous file kept as ..._Gate4.json)

Sources are cited from standard texts and guidelines as recalled; none was re-read inside this project, so each row
says "recalled citation, to re-check". Nothing here is presented as verified against imaging or patient data.

usage: python ams_heart_stage14_docs_v008.py <heart_dir> <work_v008_dir>
"""
import sys, os, csv, json, shutil

H, W = sys.argv[1], sys.argv[2]
VAL = os.path.join(H, "12_Validation")
PHYS = os.path.join(H, "08_Animation", "Physiology_v008")
DATE = "2026-12-18"

# ------------------------------------------------------------------ anatomical registry
rows = list(csv.DictReader(open(os.path.join(VAL, "AMS_Heart_Anatomical_Registry_Gate3.csv"))))
fields = list(rows[0].keys())
out = []
for r in rows:
    r = dict(r)
    if r["uid"] == "TBD" and r["name"].startswith("Conduction system"):
        continue                                   # built in Stage 12, listed below
    if r["animation_dependencies"].startswith("cardiac-cycle clock"):
        r["animation_dependencies"] = "AMS_Cardiac_Clock shape keys (Gate 4 v007, 75 BPM)"
    elif r["animation_dependencies"].startswith("must follow epicardial"):
        r["animation_dependencies"] = "follows epicardial motion (Gate 4 v007)"
    st = r["validation_status"]
    if r["uid"] != "TBD":
        st = (st.replace("Gate 2 review pending", "approved at Gate 2 (2026-12-16)")
                .replace("awaiting Gate 3", "approved at Gate 3 (2026-12-16)"))
        st += "; motion approved at Gate 4 (2026-12-18)"
    else:
        st = "not built (open item)"
    r["validation_status"] = st
    out.append(r)

cond = json.load(open(os.path.join(W, "conduction_v008_summary.json")))
CONNECT = {"SA node": "RA wall at the SVC junction (crista terminalis)", "Internodal pathways": "SA node; AV node; LA (Bachmann)",
           "AV node": "Koch's triangle; Bundle of His", "Bundle of His": "AV node; bundle branches",
           "Left bundle branch": "Bundle of His; LV Purkinje network", "Right bundle branch": "Bundle of His; moderator band; RV Purkinje network"}
SIDE = {"SA node": "right", "Internodal pathways": "bilateral", "AV node": "midline", "Bundle of His": "midline",
        "Left bundle branch": "left", "Right bundle branch": "right"}
n = 0
for name, v in cond.items():
    if not isinstance(v, dict):
        continue
    n += 1
    out.append(dict(uid=f"HRT-0900.{n:02d}", name=name.replace("_", " ") + f" ({v['length_mm']} mm)",
                    parent="HRT-0900 Cardiac conduction system (Stage 12 overlay)", laterality=SIDE.get(v["part"], ""),
                    system="cardiovascular (conduction)", connected=CONNECT.get(v["part"], ""),
                    blender_object="conduction overlay tubes, built at render time by ams_heart_render_conduction_v008.py "
                                   "(not part of the LOD0 master)",
                    material="emission overlay (gold path, white activation front)",
                    animation_dependencies=f"activation {v['activation_ms'][0]}-{v['activation_ms'][1]} ms on the 800 ms clock; "
                                           "moves with the heart tissue motion fields",
                    reference_sources="Anderson RH et al., Clin Anat 2009 (conduction anatomy); Durrer D et al., Circulation 1970 "
                                      "(activation order); recalled, to re-check",
                    validation_status="illustrative overlay, rule-based timing; Gate 5 review pending"))
for side, k in (("LV", "left"), ("RV", "right")):
    n += 1
    out.append(dict(uid=f"HRT-0900.{n:02d}", name=f"{side} Purkinje network (subendocardial strands)",
                    parent="HRT-0900 Cardiac conduction system (Stage 12 overlay)", laterality=k,
                    system="cardiovascular (conduction)", connected=f"{'left' if k == 'left' else 'right'} bundle branch; {side} endocardium",
                    blender_object="conduction overlay tubes (render time)", material="emission overlay",
                    animation_dependencies="activation 45-85 ms; myocardium 50-140 ms (QRS 90 ms)",
                    reference_sources="Durrer D et al., Circulation 1970; recalled, to re-check",
                    validation_status=f"illustrative overlay; {cond.get('Purkinje strands', '')} strands in both ventricles; Gate 5 review pending"))

routes = json.load(open(os.path.join(W, "flow", "bloodflow_routes_v008.json")))
NAMES = {"SVC": "superior vena cava", "IVC": "inferior vena cava", "RPA": "right pulmonary artery", "LPA": "left pulmonary artery",
         "RSPV": "right superior pulmonary vein", "RIPV": "right inferior pulmonary vein", "LSPV": "left superior pulmonary vein",
         "LIPV": "left inferior pulmonary vein", "DESC": "descending aorta", "BCT": "brachiocephalic trunk",
         "LCC": "left common carotid artery", "LSA": "left subclavian artery"}
for i, (k, v) in enumerate(routes.items(), 1):
    a, b = k.split("_")
    via = ("RA, tricuspid valve, RV, pulmonary valve, pulmonary trunk" if v["side"] == "right"
           else "LA, mitral valve, LV, aortic valve, ascending aorta and arch")
    out.append(dict(uid=f"HRT-1000.{i:02d}", name=f"Blood-flow route: {NAMES[a]} to {NAMES[b]}",
                    parent="HRT-1000 Blood-flow routes (Stage 12 overlay)", laterality=v["side"] + " heart",
                    system="cardiovascular (blood flow)", connected=via,
                    blender_object="particle drops on the four-chamber section (render time, ams_heart_render_flow_v008.py)",
                    material="emission drops: red = oxygen-rich (left), blue = oxygen-poor (right), teaching code",
                    animation_dependencies="valve open state and chamber volumes from the 800 ms clock; drops never cross a closed valve",
                    reference_sources="standard circulation pathway (Gray's Anatomy; Guyton and Hall); recalled, to re-check",
                    validation_status=f"illustrative kinematic flow, not CFD; route length {v['length_mm']} mm, "
                                      f"narrowest clearance {v['min_clearance_mm']} mm; Gate 5 review pending"))
with open(os.path.join(VAL, "AMS_Heart_Anatomical_Registry.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(out)
print("anatomical registry rows", len(out))

# ------------------------------------------------------------------ evidence registry
chk = json.load(open(os.path.join(PHYS, "consistency_checks.json")))
fl = json.load(open(os.path.join(W, "flow", "bloodflow_stats_v008.json")))
R = "recalled citation, not re-read in this project; to re-check"
LANG = "Lang RM et al. Recommendations for cardiac chamber quantification by echocardiography in adults. J Am Soc Echocardiogr 2015;28:1-39"
RUD = "Rudski LG et al. Guidelines for the echocardiographic assessment of the right heart in adults. J Am Soc Echocardiogr 2010;23:685-713"
HAG = "Hager A et al. Diameters of the thoracic aorta throughout life as measured with helical CT. J Thorac Cardiovasc Surg 2002;123:1060-6"
DOD = "Dodge JT et al. Lumen diameter of normal human coronary arteries. Circulation 1992;86:232-46"
GRAY = "Standring S (ed). Gray's Anatomy, 42nd edition, 2020: thorax, heart"
NET = "Netter FH. Atlas of Human Anatomy: heart plates"
GUY = "Hall JE, Hall ME. Guyton and Hall Textbook of Medical Physiology, 14th edition: cardiac cycle (Wiggers diagram)"
DUR = "Durrer D et al. Total excitation of the isolated human heart. Circulation 1970;41:899-912"
AND = "Anderson RH et al. The anatomy of the cardiac conduction system. Clin Anat 2009;22:99-113"
ECGS = "AHA/ACCF/HRS recommendations for the standardization and interpretation of the ECG (Surawicz B et al., Circulation 2009) and standard ECG texts"
USR = "User reference sheets, 01_References/User_Reference_Sheets_2026-12-16"
ev = [
    # id, category, claim, model value, reference value or range, source, how checked, confidence, status
    ("Overall size", "Whole heart length x width x depth", "about 120 x 100 x 70 mm", "about 120 x 85-90 x 60 mm", GRAY,
     "measured on the mesh bounding box; compared by eye with the user's sheet (115 x 85 x 60 mm)", "medium", "larger than typical in width and depth; kept by the user at Gate 3"),
    ("Chamber size", "LV length, mitral plane to apex", "82 mm", "80-90 mm", LANG, "measured on the model", "medium", "within range"),
    ("Wall thickness", "LV septum and posterior wall, end-diastole", "9-10 mm", "6-10 mm (men), 6-9 mm (women)", LANG, "measured in Gate 2 sections", "high for range", "within range"),
    ("Wall thickness", "RV free wall", "4 mm", "under 5 mm", RUD, "measured in Gate 2 sections", "high for range", "within range"),
    ("Great vessels", "Aortic root at the sinuses (outer)", "about 32 mm", "29-37 mm", LANG, "measured on the model", "medium", "within range"),
    ("Great vessels", "Ascending / descending aorta (outer)", "about 29 / 22 mm", "under 37 / 20-25 mm", HAG, "measured on the model", "medium", "within range"),
    ("Great vessels", "Pulmonary trunk", "about 26 mm", "under 29 mm", "CT normal values in standard radiology texts", "measured on the model", "medium", "within range"),
    ("Great vessels", "SVC / IVC", "about 20 / 22 mm", "15-22 mm", "echo and CT normal values in standard texts", "measured on the model", "low-medium", "within range"),
    ("Great vessels", "Pulmonary veins at their openings", "about 14-15 mm", "10-16 mm", "CT pulmonary vein mapping literature", "measured on the model", "low-medium", "within range"),
    ("Coronaries", "Left main / proximal LAD / LCx / RCA", "about 4.4 / 3.6 / 3.4 / 3.8 mm", "3-5 mm", DOD, "measured on the model", "medium", "within range"),
    ("Coronaries", "Dominance pattern", "right dominant", "right dominant in about 70-80 % of people", GRAY, "checked visually: PDA from the RCA", "medium", "chosen pattern"),
    ("Morphology", "RV forms most of the front surface; LV forms the apex and left border", "yes", "standard anatomy", GRAY + "; " + NET, "checked in Gate 1 renders", "high", "approved Gate 1"),
    ("Morphology", "Arch branches right to left: brachiocephalic, left common carotid, left subclavian", "yes", "usual pattern (about 70-80 %)", GRAY, "checked in Gate 1 and v007 renders", "high", "approved Gate 1"),
    ("Morphology", "Four pulmonary veins into the back of the left atrium", "yes", "usual pattern", GRAY, "checked in Gate 1 and v007 renders", "high", "approved"),
    ("Morphology", "Vessel stubs and origins compared with the user's sheets", "trimmed in v007", "short stubs as in a specimen", USR, "compared by eye, not measured against an atlas", "medium", "approved Gate 4"),
    ("Valves", "Three cusps for aortic and pulmonary valves; mitral two leaflets; tricuspid three", "yes", "standard anatomy", GRAY, "checked in Gate 2 valve views", "high", "approved Gate 2"),
    ("Cycle", "Heart rate", "75 BPM (800 ms)", "60-100 BPM resting", GUY, "set by the clock", "high", "brief target"),
    ("Cycle", "Phase timing (atrial systole, isovolumetric contraction, ejection, relaxation, filling)",
     "0-100, 100-150, 150-420, 420-500, 500-800 ms", "textbook Wiggers proportions at 75 BPM", GUY, "valve opening times derived from the pressure curves match the clock within 0-7 ms", "medium", "illustrative"),
    ("Volumes", "LV end-diastolic / end-systolic volume", "68.6 / 29.6 ml", "brief target 120 / 50 ml; adult range about 62-150 / 21-61 ml", LANG,
     "measured from the model's cavities in every frame", "high (measured)", "below the brief target because of model size (Gate 3 choice)"),
    ("Volumes", "LV ejection fraction", "56.8 %", "52-72 % (men), 54-74 % (women); brief target about 58 %", LANG, "measured", "high (measured)", "within range"),
    ("Volumes", "Stroke volume LV / RV", f"{chk['stroke_volume_ml_model']['LV']} / {chk['stroke_volume_ml_model']['RV']} ml", "equal on both sides; about 70 ml in an adult", GUY, "measured; sides differ by 0.4 ml", "high (measured)", "matched sides; absolute value low because of model size"),
    ("Volumes", "Cardiac output", f"{chk['cardiac_output_l_per_min_model']} L/min", "about 4-8 L/min in an adult", GUY, "stroke volume x 75 BPM", "high (measured)", "low because of model size"),
    ("Pressures", "LV / aortic pressure", "about 120 / 80 mmHg peak and diastolic", "about 120/80 mmHg", GUY, "textbook shapes drawn on the clock, not computed", "medium", "illustrative"),
    ("Pressures", "RV / pulmonary artery pressure", "about 25 / 10-15 mmHg", "about 25/10 mmHg", GUY, "textbook shapes drawn on the clock, not computed", "medium", "illustrative"),
    ("ECG", "PR interval", f"{chk['ecg']['PR_ms']} ms", "120-200 ms", ECGS, "set in the synthetic ECG", "high for range", "within range"),
    ("ECG", "QRS duration", f"{chk['ecg']['QRS_ms']} ms", "about 80-100 ms (under 110-120 ms)", ECGS, "set in the synthetic ECG; first v008 draft was 48 ms and was corrected", "high for range", "within range"),
    ("ECG", "QT / QTc (Bazett)", f"{chk['ecg']['QT_ms']} / {int(chk['ecg']['QTc_Bazett_ms'])} ms", "QTc under about 440-460 ms", ECGS, "computed from the synthetic ECG", "high for range", "within range"),
    ("ECG and sounds", "S1 after QRS onset; S2 near the end of the T wave",
     f"Q to S1 {chk['ecg']['Q_onset_to_S1_ms']} ms; S2 {abs(chk['ecg']['S2_vs_T_end_ms'])} ms before T end", "S1 shortly after the R wave; S2 at about the end of T", GUY, "checked on the timeline plot", "medium", "consistent"),
    ("Conduction", "Activation order: SA node, atria, AV node delay, His, bundle branches, Purkinje, septum before free walls, apex before base",
     "as listed", "standard sequence", DUR + "; " + AND, "checked on the conduction timing plot and video", "medium", "illustrative, rule based"),
    ("Conduction", "Total ventricular activation", "90 ms (50-140 ms)", "about 60-90 ms (isolated heart), QRS 80-100 ms", DUR, "set by rescaling the rule-based map to the QRS window", "medium", "illustrative"),
    ("Conduction", "Path anatomy: SA node at the SVC-RA junction, AV node in Koch's triangle, His through the central fibrous body, left bundle as three fascicles, right bundle through the moderator band",
     "as listed", "standard anatomy", AND + "; " + GRAY, "placed on the model's own walls; layout checked on a plot", "medium", "illustrative"),
    ("Blood flow", "Pathways: venae cavae to RA, RV, pulmonary trunk; pulmonary veins to LA, LV, aorta", "20 routes", "standard circulation", GRAY + "; " + GUY,
     "every drop tested against the closed-valve state in every frame", "high (checked)", f"{fl['valve_crossings_while_closed']} crossings of a closed valve"),
    ("Blood flow", "Volume moved per beat left / right", f"{fl['stroke_volume_ml']['left']} / {fl['stroke_volume_ml']['right']} ml", "equal to stroke volume", GUY,
     "drops are moved by the measured chamber volume changes", "medium", "illustrative kinematic flow, not a fluid simulation"),
]
with open(os.path.join(VAL, "AMS_Heart_Evidence_Registry.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["evidence_id", "category", "claim", "model_value", "reference_value_or_range", "source", "source_status",
                "how_checked_in_this_project", "confidence", "status"])
    for i, e in enumerate(ev, 1):
        w.writerow([f"EV-{i:03d}", e[0], e[1], e[2], e[3], e[4], R if "User reference" not in e[4] else "user-supplied images",
                    e[5], e[6], e[7]])
print("evidence rows", len(ev))

# ------------------------------------------------------------------ physiological parameters
pp = os.path.join(VAL, "AMS_Heart_Physiological_Parameters.json")
old = os.path.join(VAL, "AMS_Heart_Physiological_Parameters_Gate4.json")
if not os.path.exists(old):
    shutil.copy(pp, old)
P = json.load(open(old))
tl = json.load(open(os.path.join(PHYS, "timeline_1ms.json")))
P["model"] = "AMS_Heart_Animated (v007 motion, approved Gate 4) with Stage 12 v008 physiology, conduction and blood flow"
P["date"] = DATE
P["stage12"] = {
    "note": "Representative textbook pressures, a synthetic ECG and synthetic heart sounds tied to the same 800 ms clock. "
            "Volumes are the model's own. Not patient data, not a fluid or electrophysiology simulation.",
    "events_ms": tl["events_ms"], "ecg_events_ms": tl["ecg_events_ms"], "activation_ms": tl["activation_ms"],
    "heart_sounds": [dict(name=s[0], ms=s[1]) for s in tl["sounds"]],
    "pressure_keyframes_mmHg": tl["pressure_keyframes"],
    "consistency_checks": chk,
    "blood_flow": {k: fl[k] for k in ("particles", "frames", "stroke_volume_ml", "chamber_volume_rest_ml",
                                      "valve_crossings_while_closed", "loop_correction_max_lattice_spacings")},
}
json.dump(P, open(pp, "w"), indent=1)
print("DONE")
