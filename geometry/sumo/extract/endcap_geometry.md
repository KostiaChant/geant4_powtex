# Endcap Sensitive-Volume Geometry — Master Reference

## Purpose

`sumo_envelope.json` (produced by `extract_envelope.py`, sourced from
`../SUMO files/POWTEX SUMOx - Voxelpositionen Rev 04.12.2018.xlsx`) is the primary
deliverable of this rework: the **sensitive volume** of each of the 5 SUMO module types,
represented as its 8 outer corners. This document is the recipe for turning those 40
corner points into the full per-cassette voxel geometry, and the placement/frame
conventions needed to assemble a whole endcap. It is written for the *future* session that
reworks the Geant4 detector construction (`SumoVoxelGrid` / `EndcapDetectorBuilder` /
`DetectorConfig.hh`); no C++ is changed by this extraction rework itself.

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

## Known xlsx defects (already handled in `sumo_envelope.json`)

- **SUMO5**: the `VIR` and `VAL` corner cells are transposed in the workbook (each holds
  the other's true value to <0.01 mm — an unambiguous copy-paste error, ~158 mm if
  uncorrected). `extract_envelope.py` applies the swap
  (`reconstruct_from_xlsx.correct_envelope`) before emitting.
- **SUMO4**: all 8 corners carry a uniform ~0.44 mm rigid offset vs. the authoritative XML
  in the source xlsx sheet (std ≈ 0.01 mm across the 8 corners — a genuine small offset,
  not a recoverable swap). Left uncorrected in `sumo_envelope.json` and flagged in
  `_provenance.known_uncorrected_defect`; sub-mm on a ~1 m detector re-binned into discrete
  voxels.

Full derivation of both defects: `../geometry_from_xlsx.md` §3,
`../verify/reconstruct_voxelmap_from_xlsx.ipynb` §4–7.

## Verification

Re-running `python extract_envelope.py` regenerates `sumo_envelope.json` and re-asserts,
against `POWTEXsumo.xml`, that the trilinear reconstruction from the (corrected) envelope
matches the authoritative voxel map: SUMO1/2/3/5 to ≤0.02 mm (centers and shapes), SUMO4 to
≤0.5 mm (the known uncorrected offset). The residual table is stored in
`sumo_envelope.json`'s `_provenance.verify_residuals_mm` and printed to stdout.

## Pointer for the future Geant4 session

`sumo_envelope.json` + this recipe let `SumoVoxelGrid` generate each cassette's exact
16×16×2 `G4GenericTrap` sensitive voxels directly from 8 corners (per module type, not per
cassette — the fan is implicit in the trilinear cells), and let `EndcapDetectorBuilder`
imprint one reference-sector module assembly per phi copy + forward/backward, with no
per-cassette placement transform. This will replace `SumoModuleConfig`'s analytic fields
(`strip_step`, `wire_step`, `side_step`, `gas_height_0/slope`, `arc_b0/bS/ba/bSa`, the
superseded `r0/z_center/center_phi/cassette_pitch/strip_tilt/azimuthal_tilt`, and the
`placement[8]` Kabsch table) with the 8-corner envelope. How each sensitive voxel is then
divided into physical structures (gas, B₄C converter, Al cathode/haube, clearance margins)
— and the resulting `gas_side_margin_outer` re-tune against
`macros/check_endcap_overlaps_census.mac` — is that session's work, not this document's.

## See also

- `sumo_info.md` — high-level plain-language SUMO architecture primer.
- `../geometry_from_xlsx.md` — the full provenance write-up (xlsx = XML source; the
  per-module rotation matrices are redundant; the cassette fan; the trilinear
  reconstruction and its two workbook defects).
- `legacy/` — the superseded analytic-fit / Kabsch-placement pipeline (`sumo_cassette.py`,
  `sumo_placement.py`, `extract_cassette_table.py`, `sumo_cassette_params.json`,
  `cassette_placement_table.json`, `endcap_placement.json`, `cassette_geometry.md`),
  retained for provenance. `sumo_cassette.py`/`sumo_placement.py`/`sumo_cassette_params.json`
  additionally remain the live basis for the still-active
  `../verify/sumo_compare.py` overlap-census tool, which validates the *current*
  (pre-rework) C++ construction — see `legacy/README.md`.
