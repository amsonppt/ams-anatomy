# AMS Anatomy

Open 3D models of human organs for anatomy learning, built from scratch in Blender with Python.
No downloaded or scanned meshes are used: every surface, vessel, valve and motion field is generated
by the scripts in this repository and checked against published anatomy and physiology references.

The models are made for the AMS anatomy notes app, and they are free to reuse in teaching, apps,
videos and research under the licenses below.

## What's here

| # | Organ | Status |
|---|---|---|
| 001 | Heart | Complete through Gate 5 (2026-12-19) |

### 001 Heart

- **Outer anatomy:** chambers, great vessels, coronary arteries and cardiac veins, epicardial fat.
- **Inner anatomy:** all four valves with leaflets and chordae, papillary muscles, septa, and
  standard echocardiography section planes (four-chamber, long-axis, short-axis and valve views).
- **Motion:** one normal sinus rhythm beat at 75 BPM, with valve opening and closing timed to a single clock.
- **Physiology overlays (in the videos):** illustrative blood flow, conduction, a synthetic ECG,
  pressure and volume curves, and heart sounds.
- **Exports for apps and the web:** `.glb` files and lighter `.blend` levels of detail.

The animation is an illustrative, rule-based teaching model. Blood flow is kinematic, not computational
fluid dynamics, and the ECG, pressures and sounds are textbook-shaped and synthetic. It is not a clinically
validated simulation. See `AMS_Anatomy/001_Heart/12_Validation/AMS_Heart_Validation_Report.md` for what
was checked and how, and `AMS_Heart_Evidence_Registry.csv` for each value and its source.

## Using the files

| You want | Use |
|---|---|
| A light model for a web page or app | `11_Exports/Final_v008/AMS_Heart_Optimized.glb` (2K textures) |
| The beating heart in a glTF viewer | `11_Exports/Final_v008/AMS_Heart_Animated.glb` (morph targets, 0.8 s loop) |
| An editable model in Blender | `11_Exports/Final_v008/AMS_Heart_LOD1_Interactive.blend` or `AMS_Heart_LOD2_Optimized.blend` |
| Full-detail masters (up to 460 MiB) | Not in this repository yet, see Large files below |
| Rendered stills and videos | `10_Final_Renders/` |
| To rebuild or change the model | `13_Source_Code/` (Blender 5.3 Python scripts) |

All paths above are inside `AMS_Anatomy/001_Heart/`. The exports folder has its own README
with triangle counts and what glTF can and can't carry.

## Folder layout (per organ)

| Folder | What it holds |
|---|---|
| `01_References` | Notes on the references used (the reference sheets themselves are kept outside this repository) |
| `02_Anatomical_Research` | Coordinate system and the reference dimensions used |
| `03_Geometry` | Generated surfaces and vessel paths (marching-cubes `.npz`, path `.pkl`) |
| `04_High_Resolution_Master` | Blender master files by version |
| `05_Materials` | Material files (empty so far) |
| `06_Textures` | Baked 4K textures and section-cut surfaces |
| `07_Rigging` | Rigging (empty so far) |
| `08_Animation` | Motion fields, physiology timeline, animation reports |
| `09_Rendered_Previews` | Previews (empty so far) |
| `10_Final_Renders` | Approved stills and videos for each gate |
| `11_Exports` | Final `.blend` levels of detail and `.glb` files |
| `12_Validation` | Validation reports, anatomical and evidence registries |
| `13_Source_Code` | Python scripts that build, animate, render and export the model |
| `14_Checkpoints` | Approved and candidate snapshots at each gate, with manifests |

## How each organ is built

Each organ moves through review gates, and nothing goes forward until the gate is approved:

1. **Gate 1:** outer form and proportions
2. **Gate 2:** inner anatomy and section views
3. **Gate 3:** surface detail and materials
4. **Gate 4:** motion
5. **Gate 5:** physiology overlays and final exports

## Large files

GitHub limits single files in a repository to 100 MiB. 17 files are above that size: the full-detail
`.blend` masters and their checkpoints (196 to 460 MiB), the 444 MiB high-resolution GLB, and four
motion-field `.npz` files. They are not in this repository yet, and `.gitignore` lists their paths.
Everything in `11_Exports/Final_v008/` except `AMS_Heart_LOD0_Master.blend` and `AMS_Heart_HighResolution.glb`
is here, and the scripts in `13_Source_Code/` rebuild the rest.

## Roadmap

The heart is the first organ. More organs will follow in the same numbered folder structure, each going
through the same five gates.

## License

- **Code** (`AMS_Anatomy/*/13_Source_Code/`): MIT License, see [`LICENSE`](LICENSE).
- **Models, data, textures, renders, videos and documentation** (everything else): Creative Commons Attribution 4.0 International, see [`LICENSE-ASSETS.md`](LICENSE-ASSETS.md).

Suggested credit: "AMS Anatomy" by AMS (github.com/amsonppt/ams-anatomy), licensed under CC BY 4.0.
