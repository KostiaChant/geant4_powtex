# Plan: Add SUMO Endcap Detectors to the Geant4 Simulation

## Background

The POWTEX simulation currently builds only the Mantel (barrel) detector via
`MantelDetectorBuilder`. The `PowtexDetectorConfig` struct already contains
`enable_frontal_endcap` and `enable_rear_endcap` flags (both `false` by
default) but no endcap builder exists yet.

The two SUMO endcap detectors share the same cassette physics as the Mantel
(same Al haube / cathode thicknesses, same B₄C converter, same Ar-CO₂ gas),
but the cassette trapezoid is different, the voxel count is 2 × 16 × 16
(strips × wires per side × sides instead of 192 × 16), and 5 module types
(2, 3, 4, 6, 8 cassettes each) are tiled azimuthally around the beam axis.

The reference geometry is `geometry/sumo/POWTEXsumo.xml` (Mantid IDF, metres).
The procedure for working with the XML follows the lessons documented in
`geometry/surface/comparison_notes.md` and the Python scripts there.

---

## Step 1 — Extract SUMO cassette geometry from the XML ✅ DONE

**Goal:** Derive the physical dimensions of a single SUMO cassette (Al haube,
converter layer, gas volume, voxel grid) from the XML and express them in mm,
ready for use in a `SumoConfig` struct.

**Deliverables produced:**
- `geometry/sumo/sumo_xml.py` — streaming SUMO IDF parser (mirrors `surface_xml.py`)
- `geometry/sumo/sumo_cassette.py` — forward model + dimension extraction
- `geometry/sumo/cassette_analysis.ipynb` — executed analysis notebook (kernel: powtex-venv)
- `geometry/sumo/cassette_geometry.md` — findings & parameter tables
- `geometry/sumo/sumo_cassette_params.json` — **machine-readable parameters, input for Step 2**

**Step 2 inputs:** Load `sumo_cassette_params.json` with `json.load()`.  Contains
all 5 module-type parameter sets (strip_step, wire_step, side_step, bilinear
strip_arc coefficients, derived Al outer half-dimensions) in mm.

### Key findings

#### Corrected name encoding
The PLAN.md name encoding `SUMO{N}C0N{MMM}S{SSS}a{AAA}e{E}` was partly wrong.
Verified:
- **`C0`** is a constant literal in geometry type names; endcap side (forward/backward)
  lives in the idlist (`idSumo{N}C0…` vs `…C1…`), NOT in this field.
- **`N{NNN}`** is a constant literal; the 24 phi copies come from
  `<locations n-elements="24" rot=-60..216 axis-x=1.0>` (same for all 5 types).
- **`e`** runs 0..(2·cassettes−1) — jointly encodes cassette index AND cathode side.
  Cassette k = e-planes {2k, 2k+1}, NOT a simple 2-value flag.
- Correct regex: `SUMO(\d+)C\d+N\d+S(\d+)a(\d+)e(\d+)` → (N, S, a, e).

#### Geometry is LINEAR (no angular fan)
Unlike the Mantel, the SUMO cassette uses a **linear trapezoidal prism**:
- Strip pitch: constant per module type (no tilt correction needed).
- `gas_height(S) = gas_height_0 + slope · S` (rms residual < 0.002 mm).
- `strip_arc(S, a) = b0 + bS·S + ba·a + bSa·S·a` (bilinear, rms < 0.003 mm).

The cassette is **doubly trapezoidal** — it tapers in both transverse dimensions
simultaneously.  Step 4 must decide whether to use `G4GenericTrap` or a `G4Trd`
approximation at the mid-S plane.

#### All 5 module types are geometrically distinct
There is no single shared cassette trapezoid.  See `cassette_geometry.md §5` for
the full per-module-type parameter tables.  Risk-table row 1 from this plan is
**resolved**: `SumoConfig` must be an array or per-module struct.

#### Shape self-consistency
- depth: < 0.02%,  gas_height: < 0.02%  (both excellent)
- strip_arc: 2–12% systematic from the S=0 linear fit; bilinear model < 0.003 mm rms.

---

## Step 2 — Extract module assembly and global placement from the XML ✅ DONE

**Goal:** Determine how cassettes are assembled into the 5 SUMO module types
and how those modules are placed azimuthally to form each endcap.

**Deliverables produced:**
- `geometry/sumo/sumo_placement.py` — world-transform + parametric extraction module
- `geometry/sumo/module_placement.ipynb` — executed analysis notebook (kernel: powtex-venv)
- `geometry/sumo/endcap_geometry.md` — master reference for Steps 3–5
- `geometry/sumo/endcap_placement.json` — **machine-readable placement params, input for Step 4**

**Step 3 inputs:** `endcap_geometry.md` (rotation chain, phi params, z offsets, radial extents)
and `endcap_placement.json` (per-module numeric values).

### Key findings

#### Coordinate system
`POWTEXsumo.xml` uses **beam = z, up = y** (same as Geant4, unlike the surface XML).

#### Rotation chain (RESOLVED)
```
R_SUMOROT = Ry(+90°) @ Rx(−90°)  =  [[0,−1,0],[0,0,1],[−1,0,0]]
```
Maps: local-x → world(−z), local-y → world(−x), local-z → world(+y).
A cassette at local x ≈ −870 mm becomes world z ≈ +870 mm → forward endcap at +z.

Full world transform for phi copy i:
```
Forward:   v_world = R_SUMOROT @ Rx(phi_i) @ v_local
Backward:  v_world = Ry(180°) @ R_SUMOROT @ Rx(phi_i) @ v_local
```
phi_i = −60° + i·12°  for i = 0..23.

#### Phi tiling (RESOLVED)
- 24 phi sectors, **12°/sector** step, about SUMO{N} local x-axis (= world −z)
- Span: −60° to +216° (276°, 84° gap)
- Copies go clockwise when viewed from +z

#### Backward endcap (RESOLVED)
The backward endcap reuses the same `SUMO{N}rot` type with a single extra
`<location rot="180" axis-y="1">` — pure **Ry(180°)** flip, not a z-translation.
Forward/backward are exactly equal-and-opposite: z_forward + z_backward = 0.

#### Endcap z-offsets
| | forward (C0) | backward (C1) |
|---|---|---|
| near face (S=0) | +864 mm | −864 mm |
| centre (mean) | +988 mm | −988 mm |
| far face (S=15) | +1112 mm | −1112 mm |

#### Per-module radial extent
| Module | r_inner [mm] | r_outer [mm] | strip_tilt [°] | cassette_pitch [°] |
|---|---|---|---|---|
| SUMO1 (2 cass.) | 132 | 256 | 3.5 | 4.88 |
| SUMO2 (3 cass.) | 242 | 398 | 10.5 | 3.54 |
| SUMO3 (4 cass.) | 358 | 552 | 17.8 | 2.74 |
| SUMO4 (6 cass.) | 484 | 720 | 25.1 | 1.86 |
| SUMO5 (8 cass.) | 626 | 913 | 32.5 | 1.42 |

---

## Step 3 — Architectural refactor to share Mantel and Endcap infrastructure ✅ DONE

**Deliverables produced (commits `3e1db72`, `b26d09b`):**
- `MantelDetectorBuilder.{hh,cc}` and `MantelLookupTableWriter.{hh,cc}` moved
  into `include/mantel/` and `src/mantel/`; old top-level copies removed.
- All `#include` paths updated to the `mantel/` prefix; no dangling references.
- `CMakeLists.txt` `file(GLOB …)` widened to `file(GLOB_RECURSE …)` for both
  `sources` and `headers`, so `src/mantel/` and future `src/endcap/` are picked
  up automatically.
- `SumoModuleConfig` struct and `SumoConfig sumo` member added to
  `PowtexDetectorConfig` in `include/DetectorConfig.hh`.  All 11 per-module
  primitive values (strip/wire/side pitch, gas-height linear model, bilinear
  strip-arc coefficients) populated from `sumo_cassette_params.json` with
  Geant4 `*mm` units; `b26d09b` added the unit annotations and clarified that
  `N` and `cassettes` fields are human-readable labels only.
- Volume-name tags for SteppingAction (`"_EF_"` / `"_ER_"`) decided and
  documented in the `SumoConfig` comment.
- Clean rebuild + byte-identical Mantel output verified (commit message `3e1db72`).

**Correctly deferred to Step 4:** `EndcapDetectorBuilder` instantiation in
`PowtexConstruction.cc`; optional detector-tag parameter on
`JalousieVoxelGrid::Build()`.

**Goal:** Reorganise the codebase so that shared cassette-construction logic
(voxel grid, converter layer, Al haube) lives in `include/` / `src/`, while
Mantel-only code moves to `include/mantel/` / `src/mantel/`, and new endcap
files go into `include/endcap/` / `src/endcap/`.

### Context

The existing interface is minimal:
- `DetectorComponent` (`include/DetectorComponent.hh`) — pure-virtual
  `Construct(G4LogicalVolume*)`. Already sufficient; no change needed.
- `JalousieVoxelGrid` — builds the 4-quadrant voxel assembly for one cassette.
  Its `Build()` parameters are geometry-independent enough to reuse for SUMO
  if the trapezoid dimensions and angular pitch are swapped in.
- `MantelLookupTableWriter` — Mantel-specific; stays in `src/mantel/`.

### Proposed changes

1. **Assess reusability of `JalousieVoxelGrid`**:
   - The SUMO cassette has the same 4-quadrant gas geometry logic; only the
     trap dimensions, strip count (16 vs 96 per side), and wire count differ.
   - If `JalousieVoxelGrid::Build()` parameters already cover this, no code
     change is needed — the endcap builder will call it with SUMO parameters.
   - If the voxel naming scheme (volume name tags, copyNo logic) needs to
     distinguish Mantel vs SUMO for `SteppingAction`, add an optional
     detector-tag string to `Build()` (default `"M"` for Mantel, `"E"` for
     endcap) rather than duplicating the class.

2. **Move Mantel-only files** to `include/mantel/` and `src/mantel/`:
   - `MantelDetectorBuilder.hh/.cc`
   - `MantelLookupTableWriter.hh/.cc`
   - Update all `#include` paths accordingly.

3. **Keep shared files in `include/` / `src/`** (no move needed):
   - `DetectorComponent.hh`
   - `DetectorConfig.hh` (add `SumoConfig` struct; see Step 4)
   - `JalousieVoxelGrid.hh/.cc`
   - `PowtexMaterialsCatalog.hh/.cc`

4. **Extend `PowtexDetectorConfig`** in `DetectorConfig.hh`:
   - Add a `SumoConfig sumo;` member with SUMO-specific geometry parameters
     (trapezoid dims, strip/wire counts, phi tiling, z offsets — from Step 2).
   - The existing `enable_frontal_endcap` / `enable_rear_endcap` booleans are
     already present; no new flags needed.

5. **Update `CMakeLists.txt`** to include the new `src/mantel/` and
   `src/endcap/` subdirectories (or glob them if the build script already does
   `file(GLOB_RECURSE ...)`).

6. **Update `PowtexConstruction.cc`** to:
   - `#include "mantel/MantelDetectorBuilder.hh"` (updated path)
   - Forward-declare and conditionally instantiate `EndcapDetectorBuilder` when
     `enable_frontal_endcap` or `enable_rear_endcap` is true (Step 4).

### Sanity check

After this step, a clean rebuild (`rm -rf build/* && ./scripts/compile_Powtex_cmake.sh`)
must succeed and reproduce the same Mantel simulation output as before. No
functional change to the Mantel detector.

**Deliverables:** moved files, updated includes, extended `DetectorConfig.hh`,
updated `CMakeLists.txt`, updated `PowtexConstruction.cc`, verified build.

---

## Step 4 — Implement the SUMO endcap detector construction

**Goal:** Build the full endcap geometry in Geant4 using parameters from
`endcap_geometry.md` and the refactored infrastructure from Step 3.

### Files to create

- `include/endcap/EndcapDetectorBuilder.hh`
- `src/endcap/EndcapDetectorBuilder.cc`
- `include/endcap/SumoLookupTableWriter.hh`
- `src/endcap/SumoLookupTableWriter.cc`

### Construction hierarchy

```
EndcapDetectorBuilder::Construct(world)
  for each of 24 phi sectors:
    for each of 5 module types (SUMO1..5):
      for each cassette in the module:
        build Al haube solid (G4Trap)
        place B4C converter layers inside
        call JalousieVoxelGrid::Build(sumo_params) to place gas voxels
        place cassette into the module phi-sector assembly
    place phi-sector block into world with the correct azimuthal rotation
```

Key design points:

- **`EndcapDetectorBuilder`** takes a `SumoConfig`, a `PowtexMaterialsCatalog`,
  and a side flag (`kFrontal` / `kRear`) so one class covers both endcaps.
  The rear endcap is a mirror of the frontal one (opposite z offset + rotation).

- **Volume name tag** for `SteppingAction`: use `"_E_"` (or `"_EF_"` / `"_ER_"`)
  in the gas volume name so the stepping action can record endcap hits.  Update
  `SteppingAction.cc` to parse the endcap name pattern and fill `ss_no`,
  `mod_no`, `seg_no`, `vox_no` analogously to the Mantel parsing.

- **`SumoLookupTableWriter`**: writes a lookup table analogous to
  `LookupTablePowtex.txt` for the SUMO voxel centres, with the same column
  layout (`detID sector module cassette wire strip counter x y z`) for
  downstream analysis compatibility.

- **`PowtexConstruction.cc`**: instantiate `EndcapDetectorBuilder` for frontal
  and/or rear endcap based on `config_.enable_frontal_endcap` /
  `config_.enable_rear_endcap`, and push it into the `components` vector.

### `DetectorConfig.hh` additions

```cpp
struct SumoConfig
{
  // Cassette trapezoid (filled from cassette_geometry.md findings)
  G4double Aly1, Aly2, Alz;    // half-dimensions of Al haube
  G4double Alx1, Alx2;         // strip-direction half-widths (near/far face)

  // Reuse MantelConfig thicknesses (Althick, Bthick) or copy here.
  G4double Bthick  = 1.1 * um;
  G4double Althick = 300. * um;

  // Voxel counts (per cassette side)
  G4int n_strips = 16;
  G4int n_wires  = 16;

  // Angular pitch between strips
  G4double dthetaS;

  // Module cassette counts: modules 1–5 have 2,3,4,6,8 cassettes
  G4int cassettes_per_module[5] = {2, 3, 4, 6, 8};

  // Phi tiling
  G4int n_phi_sectors = 24;
  G4double phi_start;   // degrees

  // Axial position of the frontal endcap face (sample at z=0)
  G4double z_frontal;   // mm, positive (forward)
  G4double z_rear;      // mm, negative (backward)
};
```

(Exact values filled from `endcap_geometry.md` after Step 2.)

**Deliverables:** `EndcapDetectorBuilder.hh/.cc`, `SumoLookupTableWriter.hh/.cc`,
updated `DetectorConfig.hh`, updated `SteppingAction.cc`, verified build and
first visualization pass (`./Powtex --gui` with reduced input).

---

## Step 5 — Verify by reconstructing the XML voxel map from C++

**Goal:** Confirm that the Geant4 endcap geometry matches `POWTEXsumo.xml` to
the same level of agreement achieved for the Mantel (< 2% for strip arc and
radial depth).

### What to do

1. **Write `geometry/sumo/sumo_lookup.py`** — reads the `SumoLookupTablePowtex.txt`
   output from the Geant4 run (voxel centres in world coordinates) into a
   pandas DataFrame (analogous to the LUT comparison in `jalousie_grid.py`).

2. **Write `geometry/sumo/sumo_compare.py`** — implements the same three
   comparison metrics used in `geometry/surface/grid_compare.py`:
   - **Pitch comparison**: consecutive-wire-layer spacing from the C++ LUT vs
     XML `<location>` centres for the same `(S, a)` pair.
   - **Shape comparison**: face-centroid strip arc, radial depth, gas-bank
     height from XML hexahedra vs C++ `GL*` arrays.
   - **Kabsch alignment** (optional, for residual diagnosis): note that frame-
     origin differences will again limit its usefulness (see §6 of
     `comparison_notes.md`).

3. **Document in `geometry/sumo/verify_endcap.ipynb`** — Jupyter notebook with:
   - LUT load and XML parse
   - Per-module-type pitch and shape comparison tables
   - Residual maps coloured by module type and phi sector
   - Pass/fail summary (target: < 2% median error for strip arc and depth)

4. **Write `geometry/sumo/endcap_comparison_notes.md`** summarising:
   - Unit conventions (same ×1000 factor)
   - Any tilt-correction terms needed for SUMO (may differ from Mantel)
   - Index mapping `(S, a, e)` ↔ `(strip i, wire j, side)`
   - Observed dimension ratios per module type
   - Discrepancies and recommended follow-up if any dimension differs > 5%

**Deliverables:** `sumo_lookup.py`, `sumo_compare.py`, `verify_endcap.ipynb`,
`endcap_comparison_notes.md`

---

## File map after all steps

```
include/
  DetectorComponent.hh       (unchanged)
  DetectorConfig.hh          (+ SumoConfig)
  JalousieVoxelGrid.hh       (unchanged or minor tag tweak)
  PowtexMaterialsCatalog.hh  (unchanged)
  mantel/
    MantelDetectorBuilder.hh (moved)
    MantelLookupTableWriter.hh (moved)
  endcap/
    EndcapDetectorBuilder.hh (new)
    SumoLookupTableWriter.hh (new)

src/
  JalousieVoxelGrid.cc       (unchanged or minor tag tweak)
  PowtexMaterialsCatalog.cc  (unchanged)
  PowtexConstruction.cc      (updated includes + endcap instantiation)
  SteppingAction.cc          (updated to handle endcap volume names)
  PrimaryGenerator*.cc       (unchanged)
  mantel/
    MantelDetectorBuilder.cc (moved)
    MantelLookupTableWriter.cc (moved)
  endcap/
    EndcapDetectorBuilder.cc (new)
    SumoLookupTableWriter.cc (new)

geometry/sumo/
  sumo_info.md               (existing reference)
  POWTEXsumo.xml             (reference geometry)
  cassette_geometry.md       (Step 1 output)
  endcap_geometry.md         (Step 2 output, master reference)
  sumo_xml.py                (Step 1 — XML parser)
  sumo_cassette.py           (Step 1 — C++ geometry port)
  cassette_analysis.ipynb    (Step 1 — analysis notebook)
  module_placement.ipynb     (Step 2 — placement notebook, if separate)
  sumo_lookup.py             (Step 5 — LUT reader)
  sumo_compare.py            (Step 5 — comparison metrics)
  verify_endcap.ipynb        (Step 5 — verification notebook)
  endcap_comparison_notes.md (Step 5 — findings)
```

---

## Risks and open questions

| Item | Risk | Status |
|---|---|---|
| ~~SUMO cassette traps differ per module type~~ | ~~May need 5 distinct trapezoid fits~~ | **RESOLVED (Step 1):** All 5 module types are distinct. `SumoConfig` must be a per-module array. |
| Phi-ring rotation axis | Surface XML used x-axis sweep; SUMO may differ | **RESOLVED (Step 2):** SUMO uses `axis-x=1.0` (SUMO{N} local x = world −z), 24 copies, −60° to +216°, step 12°. World rotation = `R_SUMOROT @ Rx(phi_i) @ v_local`. |
| `JalousieVoxelGrid` volume name tag | `SteppingAction` parses `"_M_"` literally | Decide tag convention in Step 3 before writing SteppingAction logic |
| Rear endcap z offset and orientation | May be reflection, not just translation | **RESOLVED (Step 2):** Backward endcap = same `SUMO{N}rot` type + `Ry(180°)` flip at top-level placement. No independent z offset. z_bwd = −z_fwd exactly. |
| LUT column format compatibility | Analysis scripts expect specific column order | Match existing `LookupTablePowtex.txt` format or extend `analysis/` scripts |
| **NEW: Doubly-trapezoidal strip_arc** | SUMO strip_arc is bilinear in (S,a); not a simple G4Trd | **Documented (Step 1, §cassette_geometry.md §8).** Step 4 architect decision: G4GenericTrap or G4Trd mid-plane approximation. |
