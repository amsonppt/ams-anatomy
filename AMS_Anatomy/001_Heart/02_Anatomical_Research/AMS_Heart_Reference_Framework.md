# AMS Anatomy, Organ 001 Heart: reference and coordinate framework (Stage 1)

Status: working framework for Gate 1. Every number below is a **reference-based approximation** recalled from standard
texts and guidelines. None has been measured from imaging in this project, and none is presented as verified.
Each value should be re-checked against the named source before it is called final.

## 1. Coordinate system

- Units: model data in metres in Blender (1 BU = 1 m); design scripts work in millimetres and scale by 0.001.
- Axes (patient-based, same as DICOM LPS):
  - +X = patient's **left**
  - +Y = **posterior** (so -Y is anterior; Blender's Front view looks at the anterior surface)
  - +Z = **superior**
- Origin: a design origin about 10 mm anterior and 15 mm inferior to the mitral annulus centre.
  Landmark `M` (mitral annulus centre) = (0, 10, 15) mm.
- Ventricular local frame (used for the ventricular mass and the grooves):
  - e1 = long axis, base to apex = normalize(0.55, -0.45, -0.70): left, anterior, inferior.
  - e2 = anterior direction projected perpendicular to e1.
  - e3 = e1 x e2 (points to the patient's right and inferior).
  - Short-axis angle theta: 0 deg = anterior, about 70 deg = right, about 115 deg = inferior (diaphragmatic),
    about 180 deg = posterior, about 250 deg = left (obtuse margin).
- Apex = M + 82 mm along e1, about (45, -27, -43) mm.

## 2. Representative adult dimensions used (approximate)

| Structure | Value used | Typical reference range | Source (to re-check) | Confidence |
|---|---|---|---|---|
| Whole heart length x width x depth | ~120 x 100 x 70 mm | ~120 x 85-90 x 60 mm | Gray's Anatomy (42nd ed.), thorax chapter | medium; width slightly generous |
| LV length, mitral plane to apex (external) | 82 mm | 80-90 mm | ASE/EACVI chamber quantification (Lang et al., JASE 2015) | medium |
| LV external short-axis diameter (mid) | ~58 mm | cavity 42-58 mm + walls | Lang et al. 2015 | medium |
| LV wall (septum, posterior wall), end-diastole | 9-10 mm (Stage 4) | 6-10 mm (men) | Lang et al. 2015 | high for range |
| RV free wall | 4 mm (Stage 4) | < 5 mm | Rudski et al., ASE RV guideline, JASE 2010 | high for range |
| Aortic root at sinuses (outer) | ~32 mm | 29-37 mm | Lang et al. 2015; Hager et al. 1994 (CT) | medium |
| Ascending aorta (outer) | ~29 mm | < 37 mm | as above | medium |
| Descending thoracic aorta (outer) | ~22 mm | 20-25 mm | Hager et al. 1994 | medium |
| Pulmonary trunk | ~26 mm | < 29 mm | CT normal values, common radiology texts | medium |
| Right / left pulmonary artery | ~20 / ~19 mm | 15-20 mm | as above | low-medium |
| SVC / IVC | ~20 / ~22 mm | 15-22 mm | echo/CT normal values | low-medium |
| Pulmonary veins at ostia | ~14-15 mm | 10-16 mm | CT pulmonary vein mapping literature | low-medium |
| Aortic wall thickness | 2 mm | 1.5-2.5 mm | histology texts | medium |
| Left main coronary | ~4.4 mm | 4-5 mm | Dodge et al., Circulation 1992 | medium |
| Proximal LAD / LCx / RCA | ~3.6 / 3.4 / 3.8 mm | 3-4 mm | Dodge et al. 1992 | medium |
| Coronary sinus | ~9 mm | 6-12 mm | anatomy texts | low-medium |

## 3. Morphology rules applied (Gray's, Netter's Atlas, Ho SY cardiac morphology texts)

- RV forms most of the sternocostal (anterior) surface; LV forms the apex and most of the left border (obtuse margin).
- RV is crescentic around the LV in short axis; it stops short of the apex.
- LA is the most posterior chamber; four pulmonary veins enter it, two each side.
- RA forms the right border between SVC and IVC; the RA appendage overlaps the aortic root.
- LA appendage hooks anteriorly over the left AV groove, to the left of the pulmonary trunk.
- Pulmonary trunk is anterior and left of the aortic root; RPA passes behind the ascending aorta and SVC;
  LPA passes over the left main bronchus.
- Arch branches, right to left: brachiocephalic trunk, left common carotid, left subclavian.
- Diaphragmatic surface is flattened (both ventricles, mostly LV).
- Coronary pattern chosen: **right dominant** (~70-80% of people): the RCA gives the posterior descending artery
  in the posterior interventricular groove and posterolateral branches beyond the crux.

## 4. Reference library still to collect (01_References)

No image files have been downloaded yet. The brief's own reference images were not attached to this task.
For Stage 4 onward the plan is to log, in `AMS_Heart_Evidence_Registry.csv`: source, structure, measurement
definition, confidence and limitations, for: CT/MRI four-chamber and short-axis sections, cadaveric dissections,
valve dissections, coronary angiography, and myocardial fibre architecture.

## 5. Known limits of this framework

- Values are typical, not patient-specific, and were not independently reviewed.
- Positions of landmarks were set by hand to satisfy the morphology rules above; they are design choices.
