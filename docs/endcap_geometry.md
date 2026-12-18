# Endcap (SUMO) geometry

The POWTEX endcaps are two rings of detectors, one at each end of the Mantle cylinder, along
the cylinder axis. Each ring has 24 identical sectors, 12° apart, around the beam axis; they
span 288° centre to centre, and the remaining 84° (behind the instrument housing) are left
empty. One sector holds five SUMO modules, SUMO1 to SUMO5, with 2, 3, 4, 6 and 8 cassettes. 
SUMO1 is the smallest and is placed nearest to the axis, SUMO5 is the largest and is placed farthest from the axis.

A SUMO cassette works like a Mantle segment: an aluminium housing ("Haube") with an aluminium
middle cathode, every inner wall coated with the same B₄C converter, and anode wires dividing
the gas into voxels. The middle cathode is divided into 16 strips, and the anode wires divide
the gas on each side of the cathode into 16 voxels, so a cassette has 2 × 16 × 16 voxels
(`n_strips`, `n_wires` in `SumoConfig`). The
aluminium and B₄C thicknesses are assumed to be the same as in the Mantle segments.

Contents: [What the C++ builds](#what-the-c-builds) ·
[Where the numbers come from](#where-the-numbers-come-from) ·
[The trilinear recipe](#the-trilinear-recipe) ·
[Corner-index convention](#corner-index-convention) ·
[Frame and world placement](#frame-and-world-placement) ·
[Checks](#checks)

## What the C++ builds

Each SUMO module is described by **8 corner points**: the corners of its sensitive volume, in
world coordinates. The shape they span is a box with uneven, non-parallel sides. The builder
splits it into a 16 × 16 grid of strips × wires per cathode side, and two sides per cassette,
by linear interpolation along all three edge directions (*trilinear* interpolation). Every gas
voxel is one cell of that split.

Nothing is fitted, and no cassette needs its own rotation: the slight fan-out from one
cassette to the next follows from the uneven shape by itself. Five SUMO module types × 8 corners
= **40 points** produce all 11,776 voxels of one sector, both their centres and their shapes.

"Sensitive volume" means the region designated as sensitive to neutrons, not the gas or any
specific material. How each voxel is divided into gas, B₄C converter, Al cathode/haube and
clearance margins is `EndcapDetectorBuilder`'s job; the walls it builds are proved to have
constant thickness in [`thickness_proof.md`](thickness_proof.md).

| To read about | Go to |
|---|---|
| how the walls are built, and their constant thickness | [`thickness_proof.md`](thickness_proof.md) |
| the Python checks and how to run them | [`../python_helper_scripts/README.md`](../python_helper_scripts/README.md) |
| the C++ code | `src/endcap/SumoWorldCorners.cc`, `src/endcap/SumoVoxelGrid.cc`, `src/endcap/EndcapDetectorBuilder.cc`, `include/DetectorConfig.hh` |

## Where the numbers come from

```
data/POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods     CDT workbook (not in git)
  │  python_helper_scripts/ods_to_workbook_header.py        run by hand, reads sheet "Main"
  ▼
include/endcap/SumoWorkbookData.hh                          workbook values unchanged (in git):
  │                                                         local corners, origin, Xs/Ys/Zs points
  ├──► Python checks: read_headers.read_envelope            same corners, raw SUMO module matrix
  │
  │  src/endcap/SumoWorldCorners.cc                         during detector construction:
  │                                                         rectify the rotation, then
  │                                                         Ry(+90°)·Rx(−90°) to beam = z
  ▼
8 world-frame corners per SUMO module type
  │  SumoVoxelGrid / EndcapDetectorBuilder
  ▼
SumoLookupTablePowtex.txt, SumoSolidDump.txt                compared with the Python checks
```

> **The workbook is not in git.** It is supplied material, listed in `.gitignore`. On a
> fresh clone you therefore cannot regenerate the header. Its comment calls the workbook
> the "source of truth", but on any machine without it the **header itself is the
> source**. Do not edit it by hand anyway: it is meant to be regenerated.

**The rotation of each SUMO module type is made orthonormal in C++.** The workbook gives the
frame of each SUMO module type as an origin and three points on its axes, all typed with 3 decimals. The unit vectors
from the origin to those points are therefore not exactly perpendicular (`|MᵀM − I|` up to
1·10⁻³ for SUMO3, ~5·10⁻⁵ for the others). `SumoWorldCorners.cc` makes that matrix a true
rotation with CLHEP's `rectify()` (one step of `M ← (M + M⁻ᵀ)/2`, then an exact rotation
built from that step's axis and angle), which keeps the workbook's local corner shape
exactly.

**One correction was made to the workbook by hand.** In Rev 16Sep2026, cell `Main!G121`
(SUMO5, corner `VIR`, value `Yv`) reads +61.661. This is a sign typo: it bends two faces of
SUMO5 by 11 and 34 mm. The copy in `data/` has it corrected to −61.661.

The Mantid file `POWTEXsumo.xml` and every script and note that compared against it were
removed on 2026-10-19 (issue #4); they are in git up to commit `f325bbd`.

### Two errors in the workbook, avoided by reading a different sheet

Each SUMO module has its own sheet, `Sumo1` … `Sumo5`, with a hand-typed table of corners
("Eckpunkte", rows 24–31). Two of these tables are wrong:

- **SUMO5:** the values of corners `VIR` and `VAL` are swapped (~158 mm if left alone).
- **SUMO4:** all corners are shifted by the same ~0.44 mm.

The `Main` sheet holds the same corners as a local block plus its own live rotation and
translation formulas, and has neither error. So `ods_to_workbook_header.py` reads the `Main`
sheet, and nothing needs patching. Checked against the 2018 revision, the `Main` sheet's
values with the raw SUMO module matrix reproduced the old Mantid file to within 0.0083 mm (voxel
centres) and 0.0155 mm (voxel shapes) for all five types. The C++ build does not: with the
orthonormal rotation (see above), its voxels differ from that file by about the rotation
shift, up to ~0.18 mm for SUMO3 and ~11–21 µm for the others.

## The trilinear recipe

Given a SUMO module's 8 corners (keyed `VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR` — see the
corner-index convention below), build the **node lattice**:

```
N(S, W, P) = r(S/n_strips, W/n_wires, P/n_planes)     S, W = 0..16,  P = 0..n_planes
```

where `n_strips = n_wires = 16`, `n_planes` is the number of anode planes (2 per physical
cassette) and `r(s, w, p)` is the standard 3-linear interpolation of the 8 corner vectors at
parameters `(s, w, p) ∈ [0,1]³` (strip, wire, plane).

- **Voxel shape**: voxel `(strip S, wire W, plane P)`'s 8 corners are the 8 adjacent nodes
  `(S..S+1, W..W+1, P..P+1)`. This is the `G4GenericTrap` input — 8 corner points, no
  fitting.
- **Voxel center**: the cell center, i.e. `r((S+½)/n_strips, (W+½)/n_wires, (P+½)/n_planes)`
  — equivalently the mean of the 8 shape corners above.
- **Cassette** `K` occupies planes `P ∈ {2K, 2K+1}` (two anode planes per physical
  cassette).
  The voxel ID's `plane` field (0/1, [voxel_numbering.md](voxel_numbering.md)) is the anode plane
  within the cassette, the cathode side `_P` of the volume name: `P = 2K + plane`.

The recipe needs **no per-SUMO-module-type fit parameters** and **no per-cassette placement
transform**: all 23 cassettes' voxels follow from one set of 8 corners per SUMO module type, already in
world coordinates (see placement below).

The C++ trilinear sum is `LocalCorner` in `src/endcap/SumoVoxelGrid.cc`; independent Python
copies are in `python_helper_scripts/check_wall_closure.py`,
`python_helper_scripts/verify_constant_thickness.py` and `python_helper_scripts/sumo_voxel_map.py`.

## Corner-index convention

The 8 corners are named by octant (German, from the workbook):

| token | meaning | grid axis | index 0 | index 1 |
|---|---|---|---|---|
| V / H | Vorne / Hinten (front/back) | strip `S`, parameter `s` | V → s=0 | H → s=1 |
| I / A | Innen / Außen (inner/outer) | wire `W`, parameter `w` | I → w=0 | A → w=1 |
| L / R | Links / Rechts (left/right) | plane `P`, parameter `p` | L → p=0 | R → p=1 |

So `VIL` is the corner of voxel (S=0, W=0, P=0) and `HAR` the corner of voxel
(S=15, W=15, P=n_planes−1). Header order is `is*4 + iw*2 + ip` for (is, iw, ip) = (strip, wire, plane)
in {0, 1}: `VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR`.

## Frame and world placement

`SumoWorldCorners` returns the corners in the **world (Geant4) frame — beam=z, up=y** —
for the **phi=0, forward-endcap reference sector**: it applies the single rotation
`Ry(+90°)·Rx(-90°)` once to the workbook's beam=x corners. The Python checks compute
corners in the same frame (with the raw SUMO module matrix, see above).

To build a full endcap from the reference sector, which holds one SUMO module of each type:

- **24 azimuthal copies**: `phi_i = -60° + i·12°`, `i = 0..23`. World rotation for copy
  `i` is `Rz(-phi_i)` about the beam axis (the workbook's x-axis maps to world −z under
  `Ry(+90°)·Rx(-90°)`, so the phi sweep is a pure world-z rotation of the whole reference-sector
  geometry — apply it to every corner/node, not per cassette).
- **Frontal endcap** (`_EF_`): no extra rotation.
- **Rear endcap** (`_ER_`): additional `Ry(180°)` about the world y-axis, applied after
  the phi rotation, on top of the same reference-sector geometry.

These shared `(phi tiling) × (forward/backward)` transforms are the only placement, set by
`phi_start` / `phi_step` / `n_sectors` in `SumoConfig` (`include/DetectorConfig.hh`).
`n_sectors` is the full ring of 24 sectors.

Each endcap can build a part of the ring: `sector_first_frontal` / `sector_count_frontal`
and `sector_first_rear` / `sector_count_rear` select the slots
`[first, first + count)`, with `count = 0` meaning all. A macro sets them before
`/run/initialize` with `/powtex/detector/endcapSectors frontal|rear|both <first> <count>`
(`macros/debug_window.mac` builds sectors 0–1 for quick runs). Every built sector sits where it would
in the full ring and keeps its absolute sector number in the lookup table, so leaving
sectors out needs no new overlap or wall checks.

## Checks

None of the checks runs a simulation; how to run them is in
[`../python_helper_scripts/README.md`](../python_helper_scripts/README.md).

- `check_wall_closure.py` — the main check of the current construction: rebuilds the intended
  solids from the corners and compares them with the solids the C++ built (it reads
  `SumoSolidDump.txt`, written when `POWTEX_DUMP_SOLIDS` is set), then, on the built solids,
  measures the seams between walls and caps and checks that each side wall ends on the
  front or back wall.
- `verify_constant_thickness.py` — walls and gaps have the intended thickness everywhere
  (the numbers behind `thickness_proof.md`).
- `sumo_voxel_map.py` — recomputes every voxel centre from the workbook and compares it with
  `SumoLookupTablePowtex.txt`, so it covers workbook → `SumoWorkbookData.hh` →
  `SumoWorldCorners` → C++. Without the workbook it falls back to the corners computed from `SumoWorkbookData.hh`. The
  other two checks do not compare the headers with the workbook.

All three rebuild from the corners `read_headers.read_envelope` computes from
`SumoWorkbookData.hh` with the raw SUMO module matrix. `check_wall_closure.py` and
`sumo_voxel_map.py` therefore allow each SUMO module type its own rotation shift on top of their
usual tolerance, computed from `SumoWorkbookData.hh` by `read_headers.read_workbook_corners`
(up to ~0.19 mm for SUMO3, ~11–21 µm for the others). An error in the C++ smaller than that
shift goes unnoticed. `verify_constant_thickness.py` checks the raw shape, not the built one.

The five 1 µm clearances in `SumoConfig` (`gas_side_margin_inner`, `gas_conv_gap`,
`gas_wire_margin`, `gas_strip_margin`, `wall_seam`) are verified by
`verify_constant_thickness.py` (gas clearances), `check_wall_closure.py` (`wall_seam`) and
`macros/check_endcap_overlaps_census.mac`.

**Overlap check in Geant4.** `macros/check_endcap_overlaps_census.mac` runs Geant4's own
overlap check on the endcap. Some of the overlaps it reports are not real: Geant4 11.4.2
misjudges whether a point lies inside some slightly twisted `G4GenericTrap` solids. Before
treating a reported overlap as a geometry error, test the reported point against the exact
solid.
