# Endcap Sensitive-Volume Geometry — Master Reference

## Purpose

`sumo_envelope.json` (produced by `extract_envelope.py`, sourced from
`../SUMO files/POWTEX SUMOx - Voxelpositionen Rev 04.12.2018.xlsx`) is the primary
deliverable of this rework: the **sensitive volume** of each of the 5 SUMO module types,
represented as its 8 outer corners. This document is the recipe for turning those 40
corner points into the full per-cassette voxel geometry, and the placement/frame
conventions needed to assemble a whole endcap.

**This recipe is what the C++ builds today.** It was written ahead of the detector-construction
rework; that rework landed in commit `1da041c` (2026-07-28), and `SumoVoxelGrid` /
`EndcapDetectorBuilder` / `DetectorConfig.hh` now follow it. Read the sections below as a
description of the current construction, not as a proposal.

**Terminology.** "Sensitive volume" here means the abstract 3D region in space designated
as sensitive to neutron detection — not the gas, not any specific material. Its division
into physical structures (converter, cathode, gas, wall margins, ...) is a detector-
construction decision, entirely out of scope for this document and for `sumo_envelope.json`.

## Why the envelope alone is sufficient

Prior approach: `POWTEXsumo.xml` was fitted with an analytic per-module shape model
(linear `gas_height(S)`, bilinear `strip_arc(S,a)`) and each of the 23 cassettes was placed
with an individually Kabsch-fit rigid transform `(R, t)` onto that one shared shape. This
could not express the true per-cassette wire-pitch fan and left a documented ~1.2 mm
shape-model residual — no amount of `(R,t)` tuning could remove it, because the *shape*,
not the placement, was the wrong knob.

Verified in `../verify/reconstruct_voxelmap_from_xlsx.ipynb` and
`../verify/sumo_provenance_and_shape.ipynb` (full derivation there; summarized in
`../geometry_from_xlsx.md`): every one of the XML's 94,208 voxel corners is an **exact
trilinear cell** of the module's 8 sensitive-volume corners. So the fan is not extra
information to fit — it is what falls out of trilinear-subdividing a general (non-box)
hexahedral envelope. 40 corner points regenerate the whole voxel map to XML storage
rounding (see the residual table in `sumo_envelope.json`'s `_provenance.verify_residuals_mm`,
reproduced by running `extract_envelope.py`).

## The trilinear recipe

Given a module's 8 corners (keyed `VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR` — see index
convention below), build the **node lattice**:

```
N(i, j, k) = trilinear(corners, i/16, j/16, k/Nc)     i, j = 0..16,  k = 0..Nc
```

where `Nc = n_planes` (2 anode planes per physical cassette) and `trilinear` is the
standard 3-linear interpolation of the 8 corner vectors at parameters `(u, v, w) ∈ [0,1]³`.

- **Voxel shape**: voxel `(strip s, wire a, plane e)`'s 8 corners are the 8 adjacent nodes
  `(s..s+1, a..a+1, e..e+1)`. This is the `G4GenericTrap` input — 8 corner points, no
  fitting.
- **Voxel center**: the cell center, i.e. `trilinear(corners, (s+½)/16, (a+½)/16, (e+½)/Nc)`
  — equivalently the mean of the 8 shape corners above.
- **Cassette** `k` occupies planes `e ∈ {2k, 2k+1}` (two anode planes per physical
  cassette).

This recipe requires **no per-module fit parameters** (no `strip_step`, `wire_step`,
`gas_height_slope`, `strip_arc_b*` — all superseded) and **no per-cassette placement
transform** (all 23 cassettes' exact voxels fall directly out of one set of 8 corners per
module, already in world coordinates — see Placement below).

Reference implementation of `trilinear` / the node-lattice construction:
`../verify/reconstruct_from_xlsx.py` (`trilinear`, `reconstruct_shape_nodes`,
`reconstruct_centers`) — reuse this logic (or a direct C++ port of the same 8-term
weighted sum) rather than re-deriving it.

## Corner-index convention

The 8 corners are named by octant (German, from the xlsx):

| token | meaning | grid axis | index 0 | index 1 |
|---|---|---|---|---|
| V / H | Vorne / Hinten (front/back) | strip `s` | V → s=0 | H → s=15 |
| I / A | Innen / Außen (inner/outer) | wire `a` | I → a=0 | A → a=15 |
| L / R | Links / Rechts (left/right) | plane `e` | L → e=0 | R → e=Nc−1 |

So `VIL` = (s=0, a=0, e=0), `HAR` = (s=15, a=15, e=Nc−1), etc. — the 8 corners of the
`(strip, wire, plane)` index cube.

## Frame and world placement

`sumo_envelope.json`'s corners are already in the **world (Geant4/Mantid) frame — beam=z,
up=y** — for the **phi=0, forward-endcap reference sector**. This is the single rotation
`R_SUMOROT = Ry(+90°)·Rx(-90°)` applied once to the CDT xlsx/XML beam=x reference-sector
corners (see `_provenance.R_SUMOROT` in the JSON; matches
`../verify/sumo_provenance_and_shape.ipynb` §1).

To build a full endcap from the one reference sector per module type:

- **24 azimuthal copies**: `phi_i = -60° + i·12°`, `i = 0..23`. World rotation for copy
  `i` is `Rz(-phi_i)` about the beam axis (SUMO local x-axis maps to world −z after
  `R_SUMOROT`, so the phi sweep is a pure world-z rotation of the whole reference-sector
  geometry — apply it to every corner/node, not per-cassette).
- **Forward endcap** (`C0`): no extra rotation.
- **Backward endcap** (`C1`): additional `Ry(180°)` about the world y-axis, applied after
  the phi rotation, on top of the same reference-sector geometry.

Because the envelope already gives every voxel's exact world-frame position and shape for
the reference sector, **no per-cassette `(R, t)` fit is needed** — the old
`cassette_placement_table.json` / Kabsch step is fully superseded. Only the shared
`(phi tiling) × (forward/backward)` transforms remain, exactly the `placement` block of
`sumo_envelope.json`.

## Two xlsx defects, avoided by choice of sheet

The workbook holds the envelope corners twice, and the two copies do not agree:

- The per-type **`Sumo{t}` sheets' hand-typed "Eckpunkte" tables** (Table 3, rows 24–31)
  carry two transcription defects. **SUMO5**: the `VIR` and `VAL` cells are transposed, each
  holding the other's true value to <0.01 mm — an unambiguous copy-paste error, ~158 mm if
  left alone. **SUMO4**: all 8 corners carry a uniform ~0.44 mm rigid offset vs. the
  authoritative XML (std ≈ 0.01 mm across the 8 corners — a genuine offset, not a
  recoverable swap).
- The **`Main` sheet's local corner block**, put through that sheet's own live
  rotation-matrix and translation formulas, carries **neither** defect.

`extract_envelope.py:86` therefore reads the Main sheet
(`reconstruct_from_xlsx.read_envelope_main`), so nothing needs patching: SUMO4's offset and
SUMO5's swap simply are not present in the source it uses. `read_envelope()` — the
`Sumo{t}`-sheet reader — is still available for provenance work and takes
`correct_SUMO5=True` (default) to undo the transposition; it has no fix for SUMO4, which is
the reason the Main sheet is preferred.

Full derivation of both defects: `../geometry_from_xlsx.md` §3,
`../verify/reconstruct_voxelmap_from_xlsx.ipynb` §4–7 and §12.

## Verification

Re-running `python extract_envelope.py` regenerates `sumo_envelope.json` and re-asserts,
against `POWTEXsumo.xml`, that the trilinear reconstruction matches the authoritative voxel
map for **all five types** — ≤0.02 mm centers, ≤0.03 mm shapes (measured: ≤0.0083 mm and
≤0.0155 mm, i.e. XML storage rounding). The residual table is stored in
`sumo_envelope.json`'s `_provenance.verify_residuals_mm` and printed to stdout.

`../verify/verify_grid_from_header.py` is the same check one step further downstream: it
reads the generated `include/endcap/SumoEnvelopeData.hh` and compares against the XML, so it
catches a header that no longer matches its JSON.

## How the C++ took this up (commit `1da041c`, 2026-07-28)

`SumoVoxelGrid` generates each cassette's exact 16×16×2 `G4GenericTrap` sensitive voxels
directly from 8 corners (per module type, not per cassette — the fan is implicit in the
trilinear cells), and `EndcapDetectorBuilder` imprints one reference-sector module assembly
per phi copy + forward/backward, with no per-cassette placement transform. The trilinear sum
is at `src/endcap/SumoVoxelGrid.cc:98-113` (`LocalCorner`).

`SumoModuleConfig` shrank to five fields — `N`, `cassettes`, `n_planes`, `corners`,
`cassette_gap`. Every analytic field this document anticipated replacing is gone:
`strip_step`, `wire_step`, `side_step`, `gas_height_0/slope`, `arc_b0/bS/ba/bSa`,
`r0/z_center/center_phi/cassette_pitch/strip_tilt/azimuthal_tilt`, the `placement[8]` Kabsch
table, and `gas_side_margin_outer`.

How each sensitive voxel is divided into physical structures (gas, B₄C converter, Al
cathode/haube, clearance margins) is `EndcapDetectorBuilder`'s carve-out chain, documented
and proved constant-thickness in `../../../thickness_proof.md`. The five numerical
clearances that survived (`gas_side_margin_inner`, `gas_conv_gap`, `gas_wire_margin`,
`gas_strip_margin`, `wall_seam`, all 1 µm) are verified by
`../verify/verify_constant_thickness.py` (gas clearances), `../verify/check_wall_closure.py`
(`wall_seam`) and `macros/check_endcap_overlaps_census.mac`.

## See also

- `sumo_info.md` — high-level plain-language SUMO architecture primer.
- `../geometry_from_xlsx.md` — the full provenance write-up (xlsx = XML source; the
  per-module rotation matrices are redundant; the cassette fan; the trilinear
  reconstruction and its two workbook defects).
- `../README.md` — entry point for the whole folder: which model is built, what is history.
- `legacy/` — the superseded analytic-fit / Kabsch-placement pipeline (`sumo_cassette.py`,
  `sumo_placement.py`, `extract_cassette_table.py`, `sumo_cassette_params.json`,
  `cassette_placement_table.json`, `endcap_placement.json`, `cassette_geometry.md`),
  retained for provenance only. One piece of it is still imported:
  `sumo_placement.to_world` / `phi_angles`, used by `../verify/sumo_compare.py` — see
  `legacy/README.md`.
