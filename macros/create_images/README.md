# Macros for generation of instrument images

Geant4 macros that render the POWTEX detector to images with the `TSG_OFFSCREEN` viewer (no
display needed). Run them from the project root, for example:

```bash
./Powtex macros/create_images/vis_3q.mac
```

| Macro | View | Mantle modules (`mantleModules <first> <count>`) | Writes |
|---|---|---|---|
| `vis_3q.mac` | Three-quarter view from below the midplane, into the ring opening | 6, 22 | `powtex_3q.png/.pdf` |
| `vis_axial.mac` | Down the beam axis: 24 phi sectors, five SUMO rings | 6, 22 | `powtex_axial.png/.pdf` |
| `vis_cad_view.mac` | Camera of the CAD figure (`kammer_mit_wechsler-1.jpg`) | 0, 17 | `powtex_cad_view.png/.pdf` |
| `vis_full_below.mac` | From just under the midplane, frontal endcap nearly face-on | 4, 22 | `powtex_under_view_full.png/.pdf` |
| `vis_side_view.mac` | Across the beam axis, an endcap on each side of the barrel | 0, 17 | `powtex_side_view.png/.pdf` |

The PNG is 2500 × 2500 px; the PDF is vector output from gl2ps.

Shared files, each run with `/control/execute`:

| File | Used for |
|---|---|
| `shared_setup.mac` | Opens the viewer, draws the geometry, sets culling, background, style, up vector and frame size. Runs first. |
| `../trajectories_detected.mac` | Fires the beam and draws the tracks of N detected neutrons (N is set by `/powtex/vis/detectedToDraw` there). Runs after the camera is set. |
| `shared_export.mac` | Flushes and writes `data/images/{image_name}.png/.pdf`. The macro sets the name first with `/control/alias image_name <name>`. |

A new view is a copy of one `vis_*.mac` with its own projection, dolly, light, viewpoint and
`image_name`. The order setup → camera and light → trajectories → export gives byte-identical
images to the older orders, so the camera and light commands may come before or after the
trajectories.

## Before running

- Each macro sets all four `/powtex/detector/` commands before `/run/initialize`, so the
  geometry does not depend on the defaults in `include/DetectorConfig.hh`: the Mantle modules in
  the table above (`mantleModules <first> <count>`) and all 24 sectors of both endcaps. Leaving out modules opens the Mantle ring so the camera sees inside.
  To show another part, change these commands (`/powtex/detector/endcapSectors` and
  `enableMantle`/`enableEndcap` too); no rebuild is needed. The camera of each macro is framed
  for its window, so another window may need a new projection angle or dolly distance.
- Each macro runs `isotrop_reduced.dat` through `macros/trajectories_detected.mac` until N
  neutrons are detected (N is set there by `/powtex/vis/detectedToDraw`) and draws their tracks. This overwrites `data/intermediate_files/myfile_info.txt`,
  `MantleLookupTablePowtex.txt` and `SumoLookupTablePowtex.txt` (same folder).
- Images are written to `data/images/` (gitignored except its `.gitkeep`).

## Notes

- The viewer hides every volume with a density below 0.01 g/cm³ (the `culling density` line in
  `shared_setup.mac`). This hides the ~2.0 M Ar-CO₂ gas voxels and leaves only the aluminium
  and B₄C structure, which makes rendering fast. The gas stays hidden in partial builds too,
  so it never shows in a cutaway.
- Colours are set in `src/PowtexConstruction.cc`. Macro commands cannot address POWTEX
  volumes, because their names contain spaces.
- `/vis/viewer/zoomTo` does nothing in `TSG_OFFSCREEN`. Change the framing with the
  perspective field angle and `/vis/viewer/dollyTo`.
- Use the PNG for anything transparent. gl2ps has no depth buffer and draws transparent
  surfaces in the wrong order.
