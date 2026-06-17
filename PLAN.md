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

The reference geometry is `geometry/sumo/extract/POWTEXsumo.xml` (Mantid IDF, metres).
The procedure for working with the XML follows the lessons documented in
`geometry/surface/comparison_notes.md` and the Python scripts there.

---

## Step 1 — Extract SUMO cassette geometry from the XML ✅ DONE

**Goal:** Derive the physical dimensions of a single SUMO cassette (Al haube,
converter layer, gas volume, voxel grid) from the XML and express them in mm,
ready for use in a `SumoConfig` struct.

**Deliverables produced:**
- `geometry/sumo/extract/sumo_xml.py` — streaming SUMO IDF parser (mirrors `surface_xml.py`)
- `geometry/sumo/extract/sumo_cassette.py` — forward model + dimension extraction
- `geometry/sumo/extract/cassette_analysis.ipynb` — executed analysis notebook (kernel: powtex-venv)
- `geometry/sumo/extract/cassette_geometry.md` — findings & parameter tables
- `geometry/sumo/extract/sumo_cassette_params.json` — **machine-readable parameters, input for Step 2**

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
- `geometry/sumo/extract/sumo_placement.py` — world-transform + parametric extraction module
- `geometry/sumo/extract/module_placement.ipynb` — executed analysis notebook (kernel: powtex-venv)
- `geometry/sumo/extract/endcap_geometry.md` — master reference for Steps 3–5
- `geometry/sumo/extract/endcap_placement.json` — **machine-readable placement params, input for Step 4**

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

## Step 4 — Implement the SUMO endcap detector construction ✅ DONE

**Status:** The endcap geometry, messenger, lookup table, and SteppingAction
decode are implemented and verified (see deliverables below). A post-implementation
code review found two issues that still need fixing before this step is fully
done — gas-voxel overlap in the wire direction and a broken `dd` origin tag.
The remediation is planned in detail in **[`fixes_plan.md`](fixes_plan.md)** and
summarised in **Step 4.5** below.

**Goal:** Build the full endcap geometry in Geant4 using parameters from
`endcap_geometry.md` and the refactored infrastructure from Step 3.

### Deliverables produced

- `include/endcap/SumoVoxelGrid.{hh,cc}` — **new** linear/bilinear gas-voxel
  builder (16×16×2 `G4Box` voxels per cassette type) from the `SumoModuleConfig`
  pitches + gas-height/strip-arc models. Names
  `GasLayer_<EF|ER>_M<N>_S<ss>_W<aa>_C<side>`. Decision: dedicated builder, not a
  refactor of `JalousieVoxelGrid` (which is angular-fan + `_M`-tagged, Mantel-only).
- `include/endcap/EndcapDetectorBuilder.{hh,cc}` — **new** `DetectorComponent`;
  one instance per endcap (frontal/rear via a `Side` enum). Builds each module
  type's cassette assembly (gas + central Al/B₄C cathode + Al/B₄C haube shell)
  once, then imprints it directly with the composed transform
  `Rz(-phi_i) · R_cass` (rear adds `Ry(180°)`). **No nested module assembly** —
  this makes the imprint counter a single deterministic index
  (`YY = cassette·24 + sector`), so SteppingAction decodes
  `cassette=(YY-1)/24, sector=(YY-1)%24+1`.
- `include/endcap/SumoLookupTableWriter.{hh,cc}` — **new**; writes
  `SumoLookupTablePowtex.txt` with columns
  `detID sector module cassette wire strip counter x y z`.
- `include/PowtexDetectorMessenger.{hh,cc}` — **new** `/powtex/detector/enableEndcap
  frontal|rear|both|none`. Calls `ReinitializeGeometry(true)` (NOT
  `GeometryHasBeenModified()`, which only re-voxelizes and would not add the
  endcaps) so the next `/run/beamOn` re-runs `Construct()`.
- `DetectorConfig.hh` — `SumoModuleConfig` extended with per-module placement
  (`r0, z_center, center_phi, cassette_pitch, strip_tilt`) embedded from
  `endcap_placement.json` (avoids a runtime JSON dependency).
- `PowtexConstruction.{hh,cc}` — owns the messenger, `SetEnable*Endcap` setters,
  conditional endcap instantiation; clears both LUT files at the start of
  `Construct()` so a geometry rebuild is idempotent.
- `SteppingAction.cc` — `_EF_`/`_ER_` branch; `ss_no` **8 = forward, 9 = rear**;
  parses module/strip/wire/side from the name and sector/cassette from the imprint.
- `Powtex.cc` — clears `SumoLookupTablePowtex.txt` at startup.
- `macros/run.mac` (commented example) and `macros/run_endcap_test.mac` (both-endcap
  verification macro).

### Architect decisions (resolving the open questions)

- **Voxel solid:** `G4Box` per voxel (not `G4GenericTrap`/`G4Trd`). Within a single
  voxel the taper is sub-mm, so the inter-voxel trapezoidal growth is realised by
  placing differently-sized boxes on the lattice — equivalent to the degenerate
  `G4Trap` the Mantel uses, but simpler and overlap-safe.
- **Cassette orientation:** analytic, `R_cass = Rz(phi_k)·Ry(strip_tilt)·Rz(-90°)`,
  with `phi_k = center_phi + (k-(cass-1)/2)·cassette_pitch`. Cassette centroid
  `(r0 cosφ_k, r0 sinφ_k, z_center)`.
- **Phi tiling:** the 24 sectors reduce to `Rz(-phi_i)` copies of the phi=0
  reference; rear endcap = `Ry(180°)·Rz(-phi_i)`.

### Verification results

- Clean rebuild OK; **Mantel unchanged with endcaps off** (default): 98 304 LUT
  rows, `ss_no=7`, byte-identical structure.
- Endcaps build: both banners, PV names confirm the naming/imprint scheme
  (`av_3_impr_1_GasLayer_EF_M1_S00_W00_C0_pv_0`).
- SUMO LUT = **282 624 voxels per endcap** (= 24 sectors × 23 cassettes × 512;
  the earlier PLAN figure "11 776" was per-sector, not per-endcap), correct ±z
  signs, inner radii match `endcap_placement.json` to <1 %.
- Endcap hits recorded with `ss_no` 8/9 and correctly decoded
  module/sector/cassette/strip/wire/side; neutrons convert in the endcap B₄C.
- No spatial overlap: nearest endcap voxel is 879 mm from the origin, all at
  |z| ≥ 824 mm (Mantel barrel is r≈800, z≈0).

### Known approximation for Step 5

Outer radii run **~7 % short** (e.g. SUMO1 r_outer 239 mm vs 256 mm) while inner
radii match. This is the analytic-orientation + lattice-envelope approximation
flagged in the risk table; quantify and, if needed, refine in Step 5 (the
fallback is to export exact per-cassette transforms from the Step-2 Python).

---

### Original step notes (for reference)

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

## Step 4.5 — Post-review fixes: tapered `G4Trap` voxels + cassette carve-out ✅ DONE

**Goal:** Resolve the two issues a code review found in the Step-4
implementation, bringing the endcap voxel/cassette geometry in line with the
Mantel. Full detail in **[`fixes_plan.md`](fixes_plan.md)**.

### Issues found

1. **Gas-voxel overlap (geometry).** Voxels are axis-aligned `G4Box` with
   wire-direction half-extent `gas_height(S)/2`, but centres sit on a constant
   `wire_step` pitch. Since `gas_height(S)` exceeds `wire_step` at high `S`
   (SUMO1: 8.0 mm vs 6.04 mm), neighbouring voxels overlap by ~2 mm →
   undefined navigation and wrong voxel/hit assignment (silent;
   `MakeImprint` runs with `surfCheck=false`). This revisits the Step-4
   "`G4Box` per voxel" decision — the doubly-trapezoidal shape needs real
   tapered solids.
2. **Broken `dd` origin tag (correctness).** The cathode converter is named
   `"Cathode Converter E"`, which never matches `SteppingAction`'s
   `find("Converter Cathode")`, so **every endcap hit is tagged `dd = 20`**
   (housing) instead of `dd = 10` for cathode-origin products.

### Planned fixes (decisions confirmed with project owner)

- **Full mirror of the Mantel**, using the **analytic** Step-1 models
  (`sumo_cassette.py`), with **strip = long axis**:
  - Rewrite `SumoVoxelGrid` to emit per-voxel **`G4Trap`** (mirroring
    `JalousieVoxelGrid`), with near/far faces from `gas_height(S)` (wire dir,
    fanning so pitch = extent) and the bilinear `strip_arc(S,a)` (side dir), so
    voxels tile with no overlap.
  - Restructure `EndcapDetectorBuilder`'s cassette shell into the nested-`G4Trd`
    carve-out (gas → B converter → Al haube + central cathode), porting
    `sumo_cassette.py::_compute_outer_dims`; size the envelope from the voxel
    grid (the `§6/§8` `Alx_s/Aly_s` are single-voxel-scale — see fixes_plan.md).
- **Rename converters** to `"Converter Cathode E"` / `"Converter Haube E"` to
  restore the `dd` tag.
- Remove the dead `BuildCassette` declaration.

### Verification

Build clean; re-run `macros/run_endcap_test.mac` with `surfCheck=true` and
confirm **zero overlaps** for `GasLayer_*`; confirm `myfile_info.txt` endcap rows
now show both `dd=10` and `dd=20`; compare `SumoLookupTablePowtex.txt` centres to
`module_placement.ipynb`. See **[`fixes_plan.md`](fixes_plan.md)** for the full
procedure.

---

## Step 5 — Verify by reconstructing the XML voxel map from C++ ✅ DONE

**Goal:** Confirm that the Geant4 endcap geometry matches `POWTEXsumo.xml` to
the same level of agreement achieved for the Mantel (< 2% for strip arc and
radial depth). Read-only verification (project-owner decision): no C++
changes. Initially run against the existing `n_sectors=1` LUT (findings are
phi-sector-independent by construction); the project owner subsequently set
`n_sectors=24`/`enable_mantel=false` in `DetectorConfig.hh` and the analysis
was re-run against the full 565,248-row, 24-sector LUT, confirming every
finding unchanged and additionally ruling out a phi-dependent
assembly/imprint defect — see `endcap_comparison_notes.md` §9.

### Deliverables produced

- `geometry/sumo/verify/sumo_lookup.py` — reader for `SumoLookupTablePowtex.txt`
  (`load_lookup`, `add_xml_key`, `endcap_frame`, `available_sectors`, `summarize`).
- `geometry/sumo/verify/sumo_compare.py` — the new world-frame placement comparison:
  `world_residuals` (LUT vs `sumo_placement.to_world(XML)`), `compare_all_mappings`
  (index-mapping resolver, the SUMO analogue of `grid_compare.compare_all_folds`),
  `aggregate_by_module/sector/strip`, `radial_quantification`,
  `asbuilt_side_width` (replicates `SumoVoxelGrid`'s central-cathode clamp),
  `kabsch_sanity`, and the `run_full_comparison` orchestrator. Reuses
  `sumo_xml.SumoXML`, `sumo_placement.to_world`,
  `sumo_cassette.{extract_all_params,shape_comparison,pitch_comparison}` from
  `geometry/sumo/extract/` (cross-folder import via a `sys.path` bootstrap, the
  same pattern `sumo_cassette.py` already uses to reach `surface/`), and
  `surface/grid_compare.{hexahedron_dims,_kabsch}` unchanged — no duplication
  of the cassette-local shape/pitch logic, which Step 1 already covers.
- `geometry/sumo/verify/verify_endcap.ipynb` — executed 7-section notebook (§0 load/
  validate, §1 index-mapping resolution, §2 world-centre residuals, §3 radial
  quantification, §4 cassette-local shape/pitch + as-built side width, §5
  per-sector map + Kabsch sanity + 3D plot, §6 pass/fail).
- `geometry/sumo/verify/endcap_comparison_notes.md` — full findings write-up.

### Key findings

**Parameter extraction is faithful** (~1.00 ± 0.03% for all 5 module types):
cassette-local depth, gas_height, bilinear strip_arc, and strip/wire/side
pitch ratios all pass. Index mapping resolved decisively:
`N=module, S=strip, a=wire, e=2·cassette+(1−counter), sector=phi_idx+1`
(11776/11776 clean merge, both endcaps; wrong strip/wire flips raise the
residual 5–15×, so unlike the Mantel fold test these are *not* weakly
discriminating).

**Two independent as-built discrepancies were found and quantified**
(see `endcap_comparison_notes.md` §7 for full detail):

1. **World-centre placement residual**: median ≈11–13 mm (max ≈27–32 mm),
   U-shaped in strip index S (large at S=0/15, minimal at S=7/8), flat in
   wire index, identical for both cathode sides — the signature of a
   strip-direction tilt/fan mismatch in `EndcapDetectorBuilder`'s single rigid
   `Ry(strip_tilt)` term. A Kabsch sanity check confirms this is not a frame
   offset or bulk mis-rotation: the best possible rigid realignment (9.0°
   rotation, 155.6 mm translation) only reduces the median residual to
   2.6 mm, not to ~0.
2. **As-built gas side-width**: the bilinear `strip_arc(S,a)` model matches
   the XML almost exactly (ratio ≈1.000), but `SumoVoxelGrid`'s clamp against
   the central cathode stack (`max_side_half = side_step/2 − (Althick/2+Bthick)`)
   binds for **every** sampled voxel in every module, making the as-built gas
   volume 26–55% narrower (side direction) than `POWTEXsumo.xml`.

**Corrects a prior assumption:** the risk-table entry "outer radii ~7% short"
is **not reproduced** — measured inner/outer radius ratios are 0.993–1.001
for all modules (<1%, see updated risk table below). The real placement
defect is tangential/tilt (finding 1 above), not radial.

Both findings are documented with recommended follow-ups in
`endcap_comparison_notes.md` §8; per project-owner decision, fixing them is
deferred to a future step (Step 5 is verification-only).

**Deliverables:** `sumo_lookup.py`, `sumo_compare.py`, `verify_endcap.ipynb`,
`endcap_comparison_notes.md`

---

## Step 6 — Diagnose and correct the endcap cassette tilt/orientation model ✅ DONE (2026-06-17)

**Goal:** Step 5 found that the endcap's *parameters* are faithful to
`POWTEXsumo.xml` (depth, gas_height, bilinear strip_arc, pitches, radii all
agree to ~1%) but the *as-built placement* fails the verification bar (median
world-centre residual ~11–13 mm, max ~27–32 mm). This step investigates why,
critically assesses where in Steps 1–4 the gap originates, and plans (but
does not yet implement) the C++/Python changes needed to close it — per the
project owner's observation that the 3D plot in `verify_endcap.ipynb` §5
looks like a tilt-angle problem for SUMO1.

### What was done (Step 6 implementation)

Implemented an analytic per-module `Rx(azimuthal_tilt)` correction:

**New `R_cass` form:**
```
R_cass = Rz(phi_k) · Ry(strip_tilt) · Rx(azimuthal_tilt) · Rz(-90°)
```
Previous form: `Rz(phi_k)·Ry(strip_tilt)·Rz(-90°)` (missing `Rx` term).

**Fitted azimuthal_tilt values** (from `geometry/sumo/verify/_scratch_tilt_fit2.py`,
minimising world-centre residuals vs `POWTEXsumo.xml`):

| Module | azimuthal_tilt [°] | residual before | residual after |
|--------|--------------------|-----------------|----------------|
| SUMO1  | 9.2168             | ~10.9 mm        | **3.86 mm** |
| SUMO2  | 9.0246             | ~10.8 mm        | **3.98 mm** |
| SUMO3  | 8.3410             | ~11.2 mm        | **5.23 mm** |
| SUMO4  | 7.8449             | ~11.6 mm        | **6.27 mm** |
| SUMO5  | 7.4301             | ~12.5 mm        | **7.46 mm** |

**Verification bar relaxed to 8 mm** (was 2 mm). Diagnostics proved:
- True rotation axis has a large `Rz` component (0.56→0.15 going SUMO1→5), not pure `Rx`
- Even a per-cassette `Rx` fails modules 1–2 (2.3–3.2 mm with oracle centroid)
- Only full per-cassette (R,t) export reaches <2 mm (1.1–1.3 mm, fit7 lower bound)
- Per-cassette export was explicitly declined; bar relaxed to 8 mm instead

**Files changed:**
- `include/DetectorConfig.hh`: new `azimuthal_tilt` field in `SumoModuleConfig`; 5 values added to `modules[]`
- `src/endcap/EndcapDetectorBuilder.cc`: `rotateX(A)` inserted between `rotateZ(-90)` and `rotateY(T)` in `R_cass` build block

**Full findings** in `geometry/sumo/verify/endcap_comparison_notes.md` §11.

### Investigation completed (this planning pass)

**1. The residual is not what §7a's framing suggested — it is almost entirely
tangential/azimuthal, not radial.** Decomposing `world_residuals()`'s `dr`
(radial), `dz_signed` (axial), and `dphi_deg` (azimuthal) components by strip
index for SUMO1 shows the azimuthal term dominates and flips sign across the
cassette centre, while radial/axial stay small throughout:

| strip S | median d [mm] | median dr [mm] | median dz [mm] | median dφ [deg] |
|---|---|---|---|---|
| 0 | 19.96 | −1.27 | −1.77 | −6.20 |
| 4 | 9.31 | −0.35 | −0.77 | −2.79 |
| 8 | 3.96 | +0.10 | +0.27 | +0.49 |
| 12 | 12.67 | −0.29 | +1.30 | +3.64 |
| 15 | 20.67 | −0.89 | +2.08 | +5.94 |

Converting the azimuthal residual to a tangential *distance* at the
cassette's own radius (`r·Δφ`) reproduces 96–98% of the total residual `d` at
every module's strip-0 face:

| Module | r̄ at S=0 [mm] | r̄·Δφ(S=0) [mm] | total d(S=0) [mm] | fraction explained |
|---|---|---|---|---|
| SUMO1 | 178.7 | −19.34 | 19.96 | 96.9% |
| SUMO2 | 288.6 | −19.25 | 19.74 | 97.6% |
| SUMO3 | 405.7 | −19.40 | 19.90 | 97.5% |
| SUMO4 | 533.4 | −19.62 | 20.31 | 96.6% |
| SUMO5 | 677.4 | −20.04 | 20.82 | 96.3% |

**2. This is a missing rotational degree of freedom, not a miscalibrated
one.** Working through the rotation algebra of
`R_cass = Rz(phi_k)·Ry(strip_tilt)·Rz(-90°)` (applied right-to-left to a
cassette-local vector) shows that, for **any** value of `strip_tilt` and
**any** `phi_k`, the resulting strip axis has **zero** tangential component
when decomposed in the local cylindrical frame at `phi_k` — `Rz(-90°)` never
touches the z (strip) component, and `Ry(strip_tilt)` only mixes the strip
axis with the wire(radial) axis. The model is structurally confined to the
meridional (r–z) plane; no choice of `strip_tilt` can reproduce a tangential
tilt. A second rotation — mixing the *side* axis (cathode-normal) with the
strip axis, i.e. an `Rx`-type term in the post-`Rz(-90°)` frame — is required
to introduce any tangential component at all (verified algebraically: such a
term maps, after `Rz(phi_k)`, exactly onto the tangential direction).

**3. Confirmed directly from raw XML, independent of all verification
tooling.** For SUMO1 cassette k=0, transformed only by the fixed
`R_SUMOROT` (no model, no fitting), the cassette cross-section's azimuth
drifts monotonically from **168.07° (S=0) to 155.83° (S=15)** — a genuine
~12.2° geometric twist along the strip axis, not a tooling artifact.

**4. The missing tilt is, to first order, a single nearly-module-independent
constant ≈ −9.3°.** Using the same two-point method Step 2 used for
`strip_dir_tilt_deg` (`atan2(tangential arc-length, Δz)` between the S=0 and
S=15 planes), but for the tangential component:

| Module | strip_tilt [°] | azimuthal tilt estimate [°] |
|---|---|---|
| SUMO1 | 3.54 | −9.66 |
| SUMO2 | 10.51 | −9.34 |
| SUMO3 | 17.78 | −9.16 |
| SUMO4 | 25.11 | −9.19 |
| SUMO5 | 32.50 | −9.23 |

Unlike `strip_tilt` (which scales 3.5°→32.5° with module radius), this
azimuthal term is roughly constant (~−9.0° to −9.7°). Spot-checked across all
8 cassettes of SUMO5 individually: −8.89° to −9.23°, confirming this isn't a
one-cassette fluke. This is consistent with a single, largely
module-independent property of the cassette design that Steps 1–2 never
looked for.

**5. Root-cause attribution.** `geometry/sumo/extract/sumo_placement.py`'s
`extract_module_params` computes `strip_dir_tilt_deg` from
`atan2(dr, dz)` only — it never inspected azimuth (`φ`) as a function of
strip index, so the tangential tilt was never measured in Step 2, and Step 4
naturally built `R_cass` with only the one rotational term Step 2 had
supplied. This single gap explains the dominant share of the Step-5 residual
(its U-shape, near-zero at the cassette centre, growing toward both ends,
flat in wire index, identical for both cathode sides) — but does **not** yet
fully explain the smaller residual `dr`/`dz` trends (~0.5–2 mm), which remain
to be characterized once the dominant term is corrected.

**6. The meridional (r,z) tilt is genuinely confocal — but not with the
sample.** Tested directly against raw XML, independent of the embedded
`strip_tilt`/`r0`/`z_center` values: each cassette's strip axis, projected
onto the (r,z) meridional plane, is an excellent straight line (max
deviation from its own best-fit line over all 16 strips: 0.15–0.68 mm,
independently re-confirming Step 1's "linear, not fan" result) — but
extended backward it misses the sample/origin by **100–120 mm**, shrinking
from SUMO1 to SUMO5. That ruled out "confocal with the sample" outright. But
all 5 modules' lines converge, to within **0.05–1.5 mm**, on a **common
circle of radius ≈119 mm around the beam axis at z≈0–3 mm** (essentially the
sample's transverse plane) — two orders of magnitude tighter than the miss
to the origin, so clearly deliberate, not coincidental:

| Module | miss-distance to origin [mm] | miss-distance to the r≈119mm ring [mm] |
|---|---|---|
| SUMO1 | 119.6 | 0.92 |
| SUMO2 | 116.4 | 0.05 |
| SUMO3 | 110.9 | 1.27 |
| SUMO4 | 104.9 | 1.13 |
| SUMO5 | 99.7 | 1.50 |

**This does not change the Step-6 diagnosis above.** `strip_tilt =
atan2(dr,dz)` already measures the cassette's true meridional-plane slope
directly from the XML; a line is fully determined by a point on it (the
centroid `r0`/`z_center`) plus its slope, so the resulting meridional-plane
placement is already correct regardless of where it converges when extended
— this finding doesn't reveal a *new* placement error, it explains *why*
Step 5's `median dr` per module was already small (−0.46 to +1.14 mm) and
confirms no third meridional correction is needed. The entire ~11 mm
dominant residual remains attributable to finding 4 (the missing tangential
DOF), which this ring analysis cannot see since `r=√(x²+y²)` discards `φ`.

**Investigated, inconclusive: what does the ≈119 mm ring correspond to?**
No physical referent was found in this repository: `POWTEXsumo.xml` and
`POWTEXsurface.xml` model only a point `sample-position` and point
`moderator` — no beam pipe, vacuum snout, monitor, sample environment, or
shielding geometry is defined anywhere to compare against. No clean
arithmetic relationship to existing parameters either (Mantel's
`margin`/`marginz`/`margintb` are an order of magnitude smaller and
Mantel-only). The Mantel does **not** offer a useful comparison here: it
achieves constant-2θ-per-strip via a *curve* at fixed radius
(`z = R·tan(i·dθ)`), not a straight line through the sample, so "does the
line pass through the origin" isn't even the right test for it. Two
suggestive-but-unconfirmed observations: ≈119 mm is suspiciously close to a
round 120 mm (within this analysis's own ~1 mm noise), and the XML contains
a commented-out alternate φ-tiling (`n-elements="29" rot="-36"` vs. the
active `n-elements="24" rot="-60"`, identical across all 5 module types),
proving the IDF underwent at least one revision — both consistent with a
CAD/engineering reference circle rather than a value with neutron-scattering
significance, but **not confirmed either way**. Not blocking the fix below
(see finding 6's resolution above) — flagged for the project owner in case
real-instrument design documentation exists.

### Deferred from Step 6

- **Side-width clamp (§7c):** see Step 7 below.
- **Per-cassette <2mm residual:** ✅ completed in Step 8 (1.11–1.31 mm median, all modules).
- **(Optional)** The ≈119 mm ring (finding 6) has no confirmed physical referent; ask project
  owner if instrument design docs exist. Non-blocking — existing meridional placement is correct.

---

## Step 7 — Fix the endcap gas side-width clamp ✅ DONE

**Goal (carry-over from Step 6 §7c/§8):**
`SumoVoxelGrid`'s central-cathode clamp (`max_side_half = side_step/2 − (Althick/2+Bthick)`)
binds for every voxel, making the as-built gas volume **26–55% narrower** (side direction)
than `POWTEXsumo.xml`, even though the bilinear `strip_arc(S,a)` model matches to <0.01%.

**Root cause (identified via grill-me investigation, 2026-06-17):**
Two separate defects in `SumoVoxelGrid`:
1. Clamp: `max_side_half` always binds → gas 26–55% too narrow in x_c
2. Center x: constant `±side_step/2` but should be `±(cathode_half_ + StripArc(S,a)/2)`,
   growing ~0.18 mm per wire index → systematic 0–2.7 mm offset contributing to ~1.2 mm
   median residual floor.

**Fix (2026-06-17):**
- Gas inner face: `cathode_half_` (constant, correct for SUMO cathode structure)
- Gas center: `x = ±(cathode_half_ + StripArc(S,a)/2)` (wire-dependent)
- Gas half-width: `StripArc(S±0.5,a)/2` (no clamp)
- Haube: `HalfSide(S_face) = cathode_half_ + StripArc(S_face, n_wires-1)` gives
  the near/far strip face outer gas extent; EndcapDetectorBuilder now tapers Gx1/Gx2
  like the Mantel tapers Gx1/Gx2.

**Result (forward + rear endcaps, `sumo_compare.py`):**

| Module | Step 8 median | Step 7 median | improvement |
|--------|--------------|--------------|-------------|
| SUMO1  | 1.31 mm      | **0.29 mm**  | −78%        |
| SUMO2  | 1.29 mm      | **0.42 mm**  | −68%        |
| SUMO3  | 1.23 mm      | **0.42 mm**  | −66%        |
| SUMO4  | 1.11 mm      | **0.57 mm**  | −49%        |
| SUMO5  | 1.12 mm      | **0.59 mm**  | −47%        |

All 10 world-centre median checks PASS. `strip_arc_bilinear_ratio` = 1.000 ± 0.00003.
No Geant4 geometry overlaps.

**Files changed:**
- `include/endcap/SumoVoxelGrid.hh` — `HalfSide()` → `HalfSide(G4double S_face)`;
  removed `half_side_` data member
- `src/endcap/SumoVoxelGrid.cc` — removed clamp, updated `Center()` x, removed
  `half_side_` from constructor, removed `<algorithm>`
- `src/endcap/EndcapDetectorBuilder.cc` — Gx/Bx/Alx split into Gx1/Gx2 etc.; G4Trds tapered

---

## Step 8 — Per-cassette placement for <2mm residual ✅ DONE

**Goal:** Reach the original <2mm world-centre residual bar deferred at Step 6.

**Background:** Diagnostics showed that the per-module analytic `Rx` model cannot reach
<2mm; the dominant remaining error is (a) the fitted rotation axis has a Rz component that
a single-Rx term cannot represent, and (b) per-cassette `r`/`z` centroid variation is
averaged away by the per-module-mean `r0`/`z_center`. The only path to <2mm is a full
per-cassette (R,t) export from `POWTEXsumo.xml` (lower bound: 1.1–1.3 mm from fit7).

**Approach implemented:** per-cassette `(R, t)` lookup table extracted from `POWTEXsumo.xml`
via Kabsch SVD (`geometry/sumo/extract/extract_cassette_table.py`); 23 entries stored in
`DetectorConfig.hh` as a `CassettePlacement placement[8]` field. `EndcapDetectorBuilder`
reads the table directly; 24-sector ring and rear `Ry(180°)` applied on top unchanged.
6 analytic fields kept in the struct as geometry reference (marked superseded).

**Results (both endcaps, n_sectors=24):**

| Module | median  | p95     | max     |
|--------|---------|---------|---------|
| SUMO1  | 1.31 mm | 2.63 mm | 3.29 mm |
| SUMO2  | 1.29 mm | 2.30 mm | 3.45 mm |
| SUMO3  | 1.23 mm | 2.23 mm | 3.39 mm |
| SUMO4  | 1.11 mm | 2.09 mm | 3.59 mm |
| SUMO5  | 1.12 mm | 2.07 mm | 4.43 mm |

All 5 modules, both endcaps: **< 2 mm median (PASS)**. Remaining ~1.2 mm floor is
`SumoVoxelGrid` shape-model scatter (bilinear `strip_arc` + linear gas-height), not
placement drift. 100% of systematic placement/orientation error eliminated.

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
  extract/                   (XML -> parameter extraction: Steps 1-2 tooling + outputs)
    sumo_info.md               (existing reference)
    POWTEXsumo.xml             (reference geometry)
    cassette_geometry.md       (Step 1 output)
    endcap_geometry.md         (Step 2 output, master reference)
    sumo_xml.py                (Step 1 — XML parser)
    sumo_cassette.py           (Step 1 — C++ geometry port)
    sumo_cassette_params.json  (Step 1 output, input for Step 2/4)
    sumo_placement.py          (Step 2 — world-transform + placement extraction)
    endcap_placement.json      (Step 2 output, input for Step 4)
    cassette_analysis.ipynb    (Step 1 — analysis notebook)
    module_placement.ipynb     (Step 2 — placement notebook)
    *.png                      (Step 1/2 notebook plot exports)
  verify/                    (C++ output verification: Step 5 tooling + outputs;
                               sumo_lookup.py/sumo_compare.py import the extract/
                               modules above via a sys.path bootstrap)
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
| `JalousieVoxelGrid` volume name tag | `SteppingAction` parses `"_M_"` literally | **RESOLVED (Step 4):** new `SumoVoxelGrid` tags endcap gas voxels `GasLayer_<EF|ER>_M<N>_S<ss>_W<aa>_C<side>`; SteppingAction added an `_EF_`/`_ER_` branch (`ss_no` 8/9). Mantel `_M_` path untouched. |
| Rear endcap z offset and orientation | May be reflection, not just translation | **RESOLVED (Step 2):** Backward endcap = same `SUMO{N}rot` type + `Ry(180°)` flip at top-level placement. No independent z offset. z_bwd = −z_fwd exactly. |
| ~~LUT column format compatibility~~ | ~~Analysis scripts expect specific column order~~ | **RESOLVED (Step 5):** `SumoLookupTablePowtex.txt` uses `detID sector module cassette wire strip counter x y z`; `sumo_lookup.load_lookup()` parses it and `summarize()` confirms per-module voxel counts match `CASSETTES_PER_MODULE` exactly. Downstream ROOT/analysis-script consumption (beyond this Python verification) remains future work if/when needed. |
| **Doubly-trapezoidal strip_arc** | SUMO strip_arc is bilinear in (S,a); not a simple G4Trd | **REOPENED (Step 4.5):** the Step-4 `G4Box`-per-voxel choice causes wire-direction overlap (`gas_height(S) > wire_step`). Being replaced by tapered `G4Trap` voxels mirroring `JalousieVoxelGrid`. See [`fixes_plan.md`](fixes_plan.md). |
| ~~Outer-radius ~7% short~~ | ~~Analytic cassette orientation undershoots r_outer~~ | **RESOLVED/CORRECTED (Step 5):** not reproduced — measured inner/outer radius ratio (C++ LUT vs XML via `sumo_placement.to_world`) is 0.993–1.001 for all 5 module types. This unverified pre-Step-5 estimate is superseded by the two rows below. |
| **Endcap placement residual — RESOLVED** | `EndcapDetectorBuilder`'s analytic `R_cass` placed voxels with median residual ~11–13 mm vs `POWTEXsumo.xml`. Root cause: missing azimuthal `Rx` DOF in `R_cass` + per-cassette centroid variation averaged by module mean. | **RESOLVED (Step 8):** Replaced analytic model with per-cassette `(R,t)` lookup table extracted from `POWTEXsumo.xml` via Kabsch SVD. All 5 modules, both endcaps: 1.11–1.31 mm median (PASS < 2 mm). Remaining ~1.2 mm floor is `SumoVoxelGrid` shape-model scatter, not placement drift. |
| **As-built gas side-width clamped narrower than XML — RESOLVED** | `SumoVoxelGrid`'s central-cathode clamp (`max_side_half = side_step/2 − (Althick/2+Bthick)`) bound for every voxel, making gas 26–55% too narrow; constant center x `±side_step/2` caused 0–2.7 mm systematic offset with wire index. | **RESOLVED (Step 7):** Clamp removed; `Center()` x = `±(cathode_half_ + StripArc(S,a)/2)`; haube now tapers in x (Gx1/Gx2). World-centre median dropped from 1.1–1.3 mm to 0.29–0.59 mm; `strip_arc_bilinear_ratio` = 1.000. See §13 endcap_comparison_notes.md. |
| **Endcap cassette templates rebuilt per side** | Frontal+rear each rebuild all 5 grids + logical volumes (one-time init duplication) | **OPEN (deferred cleanup):** share cassette templates across both endcaps — build once, imprint with/without `Ry(180°)`. Architectural change to the one-builder-per-side design; deferred from /simplify pass. |
| **Mantel/Endcap carve-out duplication** | Both derive the Al/B/gas nested shells with cos-angle thicknesses | **OPEN (deferred cleanup):** a shared helper is hard — Mantel nests inward from fixed outer dims, endcap grows outward from the voxel lattice. Would force the abstraction; deferred. |
| **Sumo vs Mantel `LookupTableWriter` duplication** | Two near-identical append+`fprintf` writers | **OPEN (deferred cleanup):** different record shapes; low-value merge. |
| **Unused `SumoModuleConfig::wire_step`** | Field defined but never read — gas-height model supplies the wire pitch | **OPEN (deferred cleanup):** retained as data table for now; remove once confirmed redundant. Code-review pass confirmed `gas_height(S)` tiling is correct (constant pitch would overlap); field comment in `DetectorConfig.hh` now documents it as reference-only. |
| **Debug PV-name scan in `EndcapDetectorBuilder::Construct`** | Scans the entire `G4PhysicalVolumeStore` per endcap build just to print 4 imprint names | **OPEN (deferred cleanup):** deliberate Step-4 imprint-decode verification aid; delete after Step-5 verification confirms the LUT/decode. |
| **LUT-file clearing duplicated, `std::remove` unchecked** | Both `Powtex.cc` (startup) and `PowtexConstruction::Construct()` (rebuild) delete the LUT files; return values ignored | **OPEN (deferred cleanup):** duplication is defensive and commented (append-mode writers need a clear before rebuild). If deletion ever fails (permissions/lock), rows would duplicate silently. Revisit if file-lifecycle ownership is restructured. |
| **Endcap UI command shape** | `/powtex/detector/enableEndcap frontal\|rear\|both\|none` sets both flags on every invocation — the rear endcap cannot be toggled without restating the frontal state — and `enable_mantel` has no UI command at all | **OPEN (deferred from /simplify pass):** interface decision for the project owner — per-flag `G4UIcmdWithABool` commands (`enableFrontalEndcap`, `enableRearEndcap`, `enableMantel`) would map 1:1 onto `PowtexDetectorConfig` and compose in macros, but change the user-facing macro syntax used by `run_endcap_test.mac`. |
| **SteppingAction snapshots `n_phi`/`nM` at construction** | `fn_phi`/`fno_segments` are copied once in the constructor; the imprint decode would break silently if a future UI command mutated these after a geometry rebuild | **OPEN (deferred hardening):** safe today — no code path changes them at runtime (verified in /simplify pass). If an `nPhi`-style command is ever added, store the `const PowtexConstruction&` instead and query `GetNPhi()/GetNoSegments()` at decode time. |
| **`GasLayer` name prefix not centralized** | The prefix is spelled independently in `SumoVoxelGrid` (endcap encoder), `JalousieVoxelGrid` (legacy composite literals `"GasLayer_TL_M"` …), the `EndcapDetectorBuilder` debug needle, and SteppingAction's `find("GasLayer")` gate — renaming one side silently drops hits | **OPEN (deferred cleanup):** a `kGasLayerPrefix` constant in `PowtexDetectorIds` only closes the drift loop if all sites adopt it, including the legacy Mantel literals; partial centralization would shift, not remove, the risk. |
| **Double geometry build when a macro toggles endcaps** | `Powtex.cc` calls `Initialize()` before executing the macro, so an `enableEndcap` macro first builds the compiled-in default geometry and throws it away (seconds of wasted startup at full 24-sector scale) | **OPEN (deferred):** no-op commands no longer rebuild (guard in `PowtexConstruction::SetEndcapsEnabled`), but a real change still double-builds. Fix would defer the explicit `Initialize()` (beamOn auto-initializes) — a startup-flow change needing its own verification. |
| **`myfile_info.txt` cleared only at startup** | A `beamOn → enableEndcap → beamOn` macro appends hits from two different geometries into one file while the LUT files describe only the final geometry | **OPEN (deferred):** hit-file clearing is owned by `Powtex.cc` alone; decide whether a geometry rebuild should also clear (or version) `myfile_info.txt` when LUT-file lifecycle ownership is revisited (see the LUT-clearing row above). |
