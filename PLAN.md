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

## Step 1 — Extract SUMO cassette geometry from the XML

**Goal:** Derive the physical dimensions of a single SUMO cassette (Al haube,
converter layer, gas volume, voxel grid) from the XML and express them in mm,
ready for use in a `SumoConfig` struct.

### What to do

1. **Read `geometry/sumo/sumo_info.md`** for the cassette description:
   - 2 × 16 strips × 16 wire layers → 512 voxels per cassette
   - Al haube + B₄C converter assumed same thickness as Mantel (`Althick`,
     `Bthick` from `DetectorConfig.hh`)

2. **Write `geometry/sumo/sumo_xml.py`** — a streaming Mantid IDF parser
   mirroring `geometry/surface/surface_xml.py`.  
   Extract for every voxel detector element `SUMO{N}C0N{MMM}S{SSS}a{AAA}e{E}`:
   - Its `<location x= y= z=>` (voxel centre in the cassette local frame)
   - Its `<hexahedron>` eight corners
   Scale all coordinates × 1000 to convert m → mm (same as surface XML).

   Name encoding:
   - `N` (1–5): SUMO module type
   - `C0`: cassette index within the module
   - `N{MMM}`: phi-ring copy index
   - `S{SSS}`: strip index (0–15 per side, two sides → 0–31)
   - `a{AAA}`: wire index (0–15)
   - `e{E}`: wire plane / side index (maps to "left"/"right" of cathode)

3. **Write `geometry/sumo/sumo_cassette.py`** — port of the C++ cassette
   geometry logic (analogous to `geometry/surface/jalousie_grid.py`).  
   Parameterise by the trapezoid outer dimensions extracted from the XML.
   Reproduce the voxel placement arrays (`GLx1`, `GLx2`, `GLy1`, `GLy2`,
   `GLz`) and compare them to the parsed XML hexahedra using the same
   face-centroid dimension method from `geometry/surface/grid_compare.py`.

4. **Document in `geometry/sumo/cassette_analysis.ipynb`** — Jupyter notebook
   walking through:
   - XML streaming and data extraction
   - Cassette outer-trapezoid dimension fit
   - Voxel grid comparison (strip arc, radial depth, gas-bank height)
   - Tilt correction if needed (same `izz / cos(i × dtheta)` caveat as Mantel)
   - Final table of SumoConfig parameters in mm

5. **Summarise findings in `geometry/sumo/cassette_geometry.md`** covering:
   - SUMO cassette trapezoid half-dimensions (Aly1, Aly2, Alz, Alx1, Alx2 analogues)
   - Voxel count (16 strips per side × 16 wires = 256 voxels per side)
   - Derived gas dimensions (Gz, Gx1, Gx2, Gy1, Gy2)
   - Angular pitch between strips (`dthetaS`)
   - Any discrepancies vs XML (analogue of §9 in `comparison_notes.md`)

**Deliverables:** `sumo_xml.py`, `sumo_cassette.py`, `cassette_analysis.ipynb`,
`cassette_geometry.md`

---

## Step 2 — Extract module assembly and global placement from the XML

**Goal:** Determine how cassettes are assembled into the 5 SUMO module types
and how those modules are placed azimuthally to form each endcap.

### What to do

1. **Parse the module hierarchy** in `POWTEXsumo.xml`:
   - `<type name="SUMO{N}">` → `<locations n-elements="24" rot=...>` gives the
     24 phi copies and the azimuthal rotation axis / start / step angle.
   - `<type name="Sumo{N}N{MMM}">` → lists the `e0..eE` cassette wire-plane
     groups, revealing cassette count per module (2 → e0–e3; 3 → e0–e5; etc.)
   - `<component type="SUMO{N}C{C}N{MMM}S{SSS}a{AAA}e{E}">` `<location>` gives
     cassette-local voxel centres.

2. **Determine the module-to-endcap rotation chain** (analogous to §8 of
   `comparison_notes.md` for the surface XML):
   - Identify the `SUMO{N}rot` type and its nested `<rot>` elements.
   - Reconstruct the rotation matrix that maps the cassette local frame to the
     world frame for each of the 24 phi copies.
   - Record the radial distance of each module type from the beam axis and the
     axial (z) offset of the endcap from the sample.

3. **Tabulate all 5 module types** with:
   - Number of cassettes
   - Cassette trapezoid dimensions (may differ per module type — verify in XML)
   - Angular span of one module block in phi
   - Radial inner/outer extent

4. **Extend `geometry/sumo/cassette_analysis.ipynb`** (or create a companion
   notebook `module_placement.ipynb`) to visualise the 24 phi-sector blocks in
   the x-y plane and the axial z offset.

5. **Write `geometry/sumo/endcap_geometry.md`** — the master reference for Step
   3 and beyond. It should contain:
   - All cassette trapezoid parameters (from Step 1)
   - Cassette count per module type
   - Phi tiling parameters (start angle, step, 24 copies)
   - Rotation chain from cassette local → module → endcap world frame
   - Z position of frontal vs rear endcap relative to the sample
   - Any ID-scheme conventions (strip, wire, cassette, module, endcap indices)
   - Open questions or discrepancies to investigate in Step 5

**Deliverables:** `endcap_geometry.md` (complete), `module_placement.ipynb`
(optional, if separate notebook is cleaner)

---

## Step 3 — Architectural refactor to share Mantel and Endcap infrastructure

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

| Item | Risk | Mitigation |
|---|---|---|
| SUMO cassette traps differ per module type | May need 5 distinct trapezoid fits | Parse all 5 types in Step 1; parameterise `SumoConfig` as an array if so |
| Phi-ring rotation axis | Surface XML used x-axis sweep; SUMO may differ | Verify from `<locations axis-x/y/z>` attributes in Step 2 |
| `JalousieVoxelGrid` volume name tag | `SteppingAction` parses `"_M_"` literally | Decide tag convention in Step 3 before writing SteppingAction logic |
| Rear endcap z offset and orientation | May be reflection, not just translation | Confirm from XML `<location>` of the rear SUMO component in Step 2 |
| LUT column format compatibility | Analysis scripts expect specific column order | Match existing `LookupTablePowtex.txt` format or extend `analysis/` scripts |
