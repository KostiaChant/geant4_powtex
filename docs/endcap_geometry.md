# Endcap (SUMO) geometry

The POWTEX endcaps are two rings of detectors, one at each end of the Mantel cylinder, along
the cylinder axis. Each ring has 24 identical sectors around the beam axis. One sector holds
five module types, SUMO1 to SUMO5, with 2, 3, 4, 6 and 8 cassettes. The smallest module sits
nearest to the axis, the biggest farthest from it.

A SUMO cassette works like a Mantel segment: an aluminium housing ("Haube") with an aluminium
middle cathode, every inner wall coated with the same B₄C converter, and anode wires dividing
the gas into voxels. The middle cathode is divided into 16 strips, and the anode wires divide
the gas on each side of the cathode into 16 voxels, so a cassette has 2 × 16 × 16 voxels. The
aluminium and B₄C thicknesses are assumed to be the same as in the Mantel segments.

Contents: [What the C++ builds](#what-the-c-builds) ·
[Where the numbers come from](#where-the-numbers-come-from) ·
[The trilinear recipe](#the-trilinear-recipe) ·
[Corner-index convention](#corner-index-convention) ·
[Frame and world placement](#frame-and-world-placement) ·
[Checks](#checks)

## What the C++ builds

Each module type is described by **8 corner points**: the corners of its sensitive volume, in
world coordinates. The shape they span is a box with uneven, non-parallel sides. The builder
splits it into a 16 × 16 grid of strips × wires per cathode side, and two sides per cassette,
by linear interpolation along all three edge directions (*trilinear* interpolation). Every gas
voxel is one cell of that split.

Nothing is fitted, and no cassette needs its own rotation: the slight fan-out from one
cassette to the next follows from the uneven shape by itself. Five module types × 8 corners
= **40 points** produce all 11,776 voxels of one sector, both their centres and their shapes.

"Sensitive volume" means the region designated as sensitive to neutrons, not the gas or any
specific material. How each voxel is divided into gas, B₄C converter, Al cathode/haube and
clearance margins is `EndcapDetectorBuilder`'s job; the walls it builds are proved to have
constant thickness in [`../plans/thickness_proof.md`](../plans/thickness_proof.md).

| To read about | Go to |
|---|---|
| why 40 corners are enough (measured against the old Mantid file) | [`../plans/geometry_from_xlsx.md`](../plans/geometry_from_xlsx.md) |
| what else the CDT files contain | [`../plans/SUMO_files_review.md`](../plans/SUMO_files_review.md) |
| how the walls are built, and their constant thickness | [`../plans/thickness_proof.md`](../plans/thickness_proof.md) |
| the Python checks and how to run them | [`../python_helper_scripts/README.md`](../python_helper_scripts/README.md) |
| the C++ code | `src/endcap/SumoVoxelGrid.cc`, `src/endcap/EndcapDetectorBuilder.cc`, `include/DetectorConfig.hh` |

## Where the numbers come from

```
data/POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods   CDT workbook   (not in git)
      │   python_helper_scripts/ods_to_envelope_header.py   — reads the corner formulas on the "Main" sheet
      ▼
include/endcap/SumoEnvelopeData.hh    the corners as C++ constants   (in git)
```

> **The workbook is not in git.** It is supplied material, listed in `.gitignore`. On a
> fresh clone you therefore cannot regenerate the header. The comment in
> `SumoEnvelopeData.hh` calls the workbook the "source of truth", but on any machine
> without it the **header itself is the source**. Do not edit it by hand anyway: it is
> meant to be regenerated.

**One correction was made to the workbook by hand.** In Rev 16Sep2026, cell `Main!G121`
(SUMO5, corner `VIR`, value `Yv`) reads +61.661. This is a sign typo: it bends two faces of
SUMO5 by 11 and 34 mm. The copy in `data/` has it corrected to −61.661.

The Mantid file `POWTEXsumo.xml` and every script and note that compared against it were
removed on 2026-10-19 (issue #4); they are in git up to commit `f325bbd`.

### Two errors in the workbook, avoided by reading a different sheet

Each module type has its own sheet, `Sumo1` … `Sumo5`, with a hand-typed table of corners
("Eckpunkte", rows 24–31). Two of these tables are wrong:

- **SUMO5:** the values of corners `VIR` and `VAL` are swapped (~158 mm if left alone).
- **SUMO4:** all corners are shifted by the same ~0.44 mm.

The `Main` sheet holds the same corners as a local block plus its own live rotation and
translation formulas, and has neither error. So `ods_to_envelope_header.py` reads the `Main`
sheet, and nothing needs patching. Checked against the 2018 revision, this reproduced the old
Mantid file to within 0.0083 mm (voxel centres) and 0.0155 mm (voxel shapes) for all five
types. Details in [`../plans/geometry_from_xlsx.md`](../plans/geometry_from_xlsx.md), section
"Three defects in the workbook".

## The trilinear recipe

Given a module's 8 corners (keyed `VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR` — see the
corner-index convention below), build the **node lattice**:

```
N(i, j, k) = trilinear(corners, i/16, j/16, k/Nc)     i, j = 0..16,  k = 0..Nc
```

where `Nc = n_planes` (2 anode planes per physical cassette) and `trilinear` is the standard
3-linear interpolation of the 8 corner vectors at parameters `(u, v, w) ∈ [0,1]³`.

- **Voxel shape**: voxel `(strip s, wire a, plane e)`'s 8 corners are the 8 adjacent nodes
  `(s..s+1, a..a+1, e..e+1)`. This is the `G4GenericTrap` input — 8 corner points, no
  fitting.
- **Voxel center**: the cell center, i.e. `trilinear(corners, (s+½)/16, (a+½)/16, (e+½)/Nc)`
  — equivalently the mean of the 8 shape corners above.
- **Cassette** `k` occupies planes `e ∈ {2k, 2k+1}` (two anode planes per physical
  cassette).

The recipe needs **no per-module fit parameters** and **no per-cassette placement
transform**: all 23 cassettes' voxels follow from one set of 8 corners per module, already in
world coordinates (see placement below).

The C++ trilinear sum is `LocalCorner` in `src/endcap/SumoVoxelGrid.cc`; independent Python
copies are in `python_helper_scripts/check_wall_closure.py`,
`python_helper_scripts/verify_constant_thickness.py` and `python_helper_scripts/sumo_voxel_map.py`.

## Corner-index convention

The 8 corners are named by octant (German, from the workbook):

| token | meaning | grid axis | index 0 | index 1 |
|---|---|---|---|---|
| V / H | Vorne / Hinten (front/back) | strip `s` | V → s=0 | H → s=15 |
| I / A | Innen / Außen (inner/outer) | wire `a` | I → a=0 | A → a=15 |
| L / R | Links / Rechts (left/right) | plane `e` | L → e=0 | R → e=Nc−1 |

So `VIL` = (s=0, a=0, e=0), `HAR` = (s=15, a=15, e=Nc−1), etc. — the 8 corners of the
`(strip, wire, plane)` index cube. Header order is `i*4 + j*2 + k` for
(i, j, k) = (strip, wire, plane) in {0, 1}.

## Frame and world placement

The corners in `SumoEnvelopeData.hh` are already in the **world (Geant4) frame — beam=z,
up=y** — for the **phi=0, forward-endcap reference sector**. `ods_to_envelope_header.py`
applies the single rotation `LOCAL_TO_WORLD = Ry(+90°)·Rx(-90°)` once to the workbook's
beam=x corners.

To build a full endcap from the one reference sector per module type:

- **24 azimuthal copies**: `phi_i = -60° + i·12°`, `i = 0..23`. World rotation for copy
  `i` is `Rz(-phi_i)` about the beam axis (SUMO local x-axis maps to world −z after
  `LOCAL_TO_WORLD`, so the phi sweep is a pure world-z rotation of the whole reference-sector
  geometry — apply it to every corner/node, not per cassette).
- **Frontal endcap** (`_EF_`): no extra rotation.
- **Rear endcap** (`_ER_`): additional `Ry(180°)` about the world y-axis, applied after
  the phi rotation, on top of the same reference-sector geometry.

Only these shared `(phi tiling) × (forward/backward)` transforms remain, set by `phi_start` /
`phi_step` / `n_sectors` in `SumoConfig` (`include/DetectorConfig.hh`).

## Checks

None of the checks runs a simulation; how to run them is in
[`../python_helper_scripts/README.md`](../python_helper_scripts/README.md).

- `check_wall_closure.py` — the main check of the current construction: rebuilds the intended
  solids from the corners and compares them with the solids the C++ built, then measures the
  seams between walls and caps on the built solids.
- `verify_constant_thickness.py` — walls and gaps have the intended thickness everywhere
  (the numbers behind `thickness_proof.md`).
- `sumo_voxel_map.py` — recomputes every voxel centre from the workbook and compares it with
  `SumoLookupTablePowtex.txt`, so it covers workbook → header → C++. Without the workbook it
  falls back to the header and covers header → C++ only. The other two checks do not compare
  the header with the workbook.

The five 1 µm clearances in `SumoConfig` (`gas_side_margin_inner`, `gas_conv_gap`,
`gas_wire_margin`, `gas_strip_margin`, `wall_seam`) are verified by
`verify_constant_thickness.py` (gas clearances), `check_wall_closure.py` (`wall_seam`) and
`macros/check_endcap_overlaps_census.mac`.

**Overlap check in Geant4.** `macros/check_endcap_overlaps_census.mac` runs Geant4's own
overlap check on the endcap. Some of the overlaps it reports are not real: Geant4 11.4.2
misjudges whether a point lies inside some slightly twisted `G4GenericTrap` solids. Before
treating a reported overlap as a geometry error, test the reported point against the exact
solid.
