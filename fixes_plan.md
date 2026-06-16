# Fixes Plan — Rewrite SUMO endcap voxels as tapered `G4Trap`, mirroring the Mantel

This document records the planned post-implementation fixes to the SUMO endcap
detector (Step 4 of `PLAN.md`). It is the detailed companion to PLAN.md §4.5.

---

## Context

A code review of the `implement-endcap` branch found that the SUMO gas voxels
are axis-aligned `G4Box` whose wire-direction half-extent is `gas_height(S)/2`,
while the voxel **centres** are placed at a constant `wire_step` pitch. Because
`gas_height(S)` grows with strip index and **exceeds** `wire_step` at high `S`
(e.g. SUMO1: 8.0 mm vs 6.04 mm), neighbouring voxels **overlap by ~2 mm**:

- Geant4 navigation inside the overlap region is undefined / order-dependent.
- Voxel boundaries and hit-position → (strip, wire) assignment are silently wrong.
- `MakeImprint` is called with `surfCheck=false`, so the overlap is never reported.

The Mantel avoids this entirely. `JalousieVoxelGrid` builds true tapered
`G4Trap` voxels whose near/far faces meet their neighbours, and
`MantelDetectorBuilder` wraps them in a nested-`G4Trd` carve-out
(gas → B converter → Al haube + central cathode). The SUMO is physically the
same kind of jalousie cassette, so the code should mirror that logic rather than
patch the box sizes.

### Decisions (confirmed with the project owner)

- **Full mirror** — rewrite the voxels *and* restructure the cassette shell to
  the Mantel-style nested carve-out (not a voxels-only patch).
- **Analytic models** — drive the geometry from the validated Step-1 fits in
  `geometry/sumo/extract/sumo_cassette.py` (`gas_height(S)` linear, `strip_arc(S,a)`
  bilinear), with **strip = long axis**, *not* from raw XML hexahedron corners
  (which would force `G4GenericTrap`).

`geometry/sumo/extract/sumo_cassette.py` is the authoritative forward model: it already
mirrors `MantelDetectorBuilder.cc:40-179` (the same `izz`/`Gz`/`Bx`/`Alx`
carve-out chain) and is the Python twin of the C++ being written. The C++
rewrite ports it.

### Additional correctness fix folded in (from the same review)

The endcap cathode-converter logical volume is currently named
`"Cathode Converter E"` and the haube converter `"Haube Converter E"`. Neither
contains the substring `"Converter Cathode"` that `SteppingAction.cc:87` matches
to set `dd = 10` (cathode origin). Result: **every endcap hit is tagged
`dd = 20`** (housing), losing the cathode-vs-housing distinction that the Mantel
gets right via `"Converter Cathode1/2"`. The rewrite renames them to
`"Converter Cathode E"` / `"Converter Haube E"` to restore the tag.

---

## Axis mapping (cassette-local frame)

From `sumo_cassette.py` and `geometry/sumo/extract/endcap_geometry.md §3.1`:

| Index | Direction | Per-voxel extent model | Tiling rule |
|---|---|---|---|
| `S` strip (0..15) | long axis (`pDz`) | `strip_step` (constant "depth") | constant `strip_step` pitch, 0.1 mm gap (= Mantel `izz`) |
| `a` wire (0..15) | wire direction | `gas_height(S) = gh0 + ghs·S` | **pitch = extent = `gas_height(S)`** (fans linearly with `S`) |
| `e` side (0..1) | side direction | `strip_arc(S,a) = b0 + bS·S + ba·a + bSa·S·a` | two cathode banks at `±side_step/2` |

**Root cause and fix of the overlap:** the wire pitch is *not* the constant
`wire_step`; physically it equals `gas_height(S)`, so the 16 wires fan out
linearly along the strip axis and each voxel's wire-face exactly meets its
neighbour (mirrors the Mantel's strip fan). Building `G4Trap` voxels with this
fan removes the overlap by construction.

---

## Design

### A. `SumoVoxelGrid` — mirror `JalousieVoxelGrid` (per-voxel `G4Trap`)

Rewrite `include/endcap/SumoVoxelGrid.hh` + `src/endcap/SumoVoxelGrid.cc` to
follow `JalousieVoxelGrid`'s shape (`src/JalousieVoxelGrid.cc:43-119`):

- `Build(...)` loops over `(S, a)` and creates one `G4Trap` gas voxel **per
  cathode side**, replacing the `G4Box`. Each trap's parameters come from the
  analytic fits evaluated at the voxel's **near/far strip faces** (`S∓0.5`),
  exactly as `JalousieVoxelGrid` uses `GLx1/GLx2` (near/far) and `GLy1/GLy2`:
  - `pDz` (strip half) = `(strip_step − 0.1 mm) / 2`
  - `pDy1 / pDy2` (wire half, near/far) = `gas_height(S−0.5)/2`, `gas_height(S+0.5)/2`
  - `pDx1..4` (side half) = `strip_arc(S∓0.5, a)/2`, capped to the available gas
    gap (`side_step/2 − cathode_half`) so gas never crosses the central cathode
  - `pTheta` = the small wire-fan tilt that keeps voxel centroids on the
    `wire_step` lattice while the faces tile (linear fan; the analogue of the
    Mantel's `−i·dtheta`)
- Expose `Center(S,a,side)`, `Logical(S,a,side)`, and the per-voxel half-dim /
  centre arrays the builder needs for placement and the LUT (analogous to the
  public `GLx*/GLy*/GLz` arrays on `JalousieVoxelGrid`).
- **Logical-volume names unchanged** (`GasLayer_<tag>_M<N>_S<ss>_W<aa>_C<side>`)
  so `SteppingAction.cc:107-128` and `SumoLookupTableWriter` need no change.

### B. `EndcapDetectorBuilder` — mirror `MantelDetectorBuilder` carve-out

Rewrite the cassette assembly in `src/endcap/EndcapDetectorBuilder.cc:46-170`
into the nested-`G4Trd` carve-out, replacing the ad-hoc `G4Box` haube/cathode:

- Port `sumo_cassette.py::_compute_outer_dims` (`sumo_cassette.py:137-208`, the
  chain Gas → B converter → Al haube) to derive the shell half-dimensions,
  identical in form to `MantelDetectorBuilder.cc:53-124`:
  - `G4Trd` "Al Haube E" ⊃ subtraction → Al shell;
    "B Box" subtraction → "Converter Haube E" shell; "Gas Box" envelope.
  - Central cathode: `G4Trd` "Substrate Cathode E" + two converter coats named
    **"Converter Cathode E"** (mirrors the Mantel's "Converter Cathode1/2").
- **dd-tag fix:** the cathode converter name must contain `"Converter Cathode"`
  and the haube converter must not, so `SteppingAction.cc:87` classifies endcap
  cathode-origin products as `dd = 10`. New names: `"Converter Cathode E"` /
  `"Converter Haube E"`.
- **Cassette envelope sizing:** size the gas envelope from the **voxel-grid
  extents** (`16 × gas_height`, `16 × strip_step`, `2 × side_step`), *not* from
  the `§6/§8` `Alx_s/Aly_s` — see Open Item. Feed those grid-derived gas dims
  into the same Gas→B→Al carve-out for the layer offsets.
- Place the `G4Trap` gas voxels in the two cathode-side banks around the central
  cathode (mirrors `MantelDetectorBuilder.cc:270-293`; SUMO has 2 banks/sides
  and no left/right strip mirror, since the strips are asymmetric along the
  cassette).
- **Keep unchanged:** the `R_SUMOROT` / `rotateX(phi_i)` phi tiling + rear
  `Ry(180°)` flip, the per-`(k, sector)` `MakeImprint`, the imprint-counter
  decode, and the LUT accumulation (`EndcapDetectorBuilder.cc:123-191`).

### C. `DetectorConfig.hh`

No new fields. `gas_height_0/slope`, the `arc_*` bilinear coefficients, and the
placement fields already exist in `SumoModuleConfig`. (`wire_step` becomes a
cross-check / fan anchor rather than the literal placement pitch.)

### D. `EndcapDetectorBuilder.hh`

Remove the dead `BuildCassette` declaration (it is never defined or called) and
adjust any signatures affected by the rewrite.

---

## Open item to confirm during verification

The `§6/§8` cassette half-dimensions (`Alx_s ≈ 7-11 mm`, `Aly_s ≈ 6-16 mm`) are
single-voxel-scale and **cannot** bound 16 wires at ~6 mm (which need ~96 mm);
the physical radial extents in `endcap_geometry.md §6` (~60-120 mm per cassette)
confirm the grid-derived envelope (`16 × gas_height`) is the correct one. The
plan therefore sizes the shell from the grid and does **not** use `Alx_s/Aly_s`
directly. Flagging in case those JSON fields were intended for the envelope.

---

## Files

- `include/endcap/SumoVoxelGrid.hh`, `src/endcap/SumoVoxelGrid.cc` — rewrite to
  `G4Trap` (mirror `JalousieVoxelGrid`)
- `src/endcap/EndcapDetectorBuilder.cc` — rewrite cassette assembly to the
  nested-`G4Trd` carve-out; fix converter names
- `include/endcap/EndcapDetectorBuilder.hh` — drop dead `BuildCassette`
  declaration; adjust signatures
- No changes needed to `SteppingAction.cc`, `SumoLookupTableWriter.*`,
  `DetectorConfig.hh`, `PowtexDetectorMessenger.*`, or `Powtex.cc`

---

## Verification

1. **Build:** `mamba activate cxx_geant4 && ./scripts/compile_Powtex_cmake.sh` —
   clean compile.
2. **Overlap check (the core goal):** temporarily set the `MakeImprint`
   `surfCheck` flag to `true` (`EndcapDetectorBuilder.cc:156`) and run
   `./Powtex macros/run_endcap_test.mac` — Geant4 must report **zero overlaps**
   for `GasLayer_*` volumes (previously the boxes overlapped in the wire
   direction). Revert the flag after confirming.
3. **Geometry sanity vs source:** compare `SumoLookupTablePowtex.txt` voxel
   centres against `geometry/sumo/extract/module_placement.ipynb` /
   `endcap_placement.json` (radial/z extents per module within ~mm).
4. **dd-tag fix:** `myfile_info.txt` endcap rows (detType 8/9) now show **both**
   `dd=10` and `dd=20` (previously only `20`).
5. **Counts unchanged:** voxel/strip/wire counts unchanged versus the current
   Step-4 output.

## Completion

Step 4.5 is **DONE**. 
- `SumoVoxelGrid` was refactored to emit tapered `G4Trap` voxels mirroring the implementation of `JalousieVoxelGrid`.
- `EndcapDetectorBuilder` was updated to build the nested `G4Trd` carve-out for the cassette shell instead of relying on `G4Box`.
- The converters were explicitly renamed to `"Converter Cathode E"` and `"Converter Haube E"` to align with the tagging system of `SteppingAction`.
- The dead `BuildCassette` declaration was removed from `EndcapDetectorBuilder.hh`.
- Output was successfully compiled and linked without regressions affecting the Jalousie components.
