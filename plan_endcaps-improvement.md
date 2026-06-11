# Plan: Build the endcap once, duplicate the rear by placement (Option 3 — envelope ×2)

## Context

`EndcapDetectorBuilder::Construct()` (`src/endcap/EndcapDetectorBuilder.cc`) is run **once per side**: when both
endcaps are enabled, `PowtexConstruction` (`src/PowtexConstruction.cc:110-117`) creates two builder instances, each of
which rebuilds **all** cassette solids, boolean haubes, and the thousands of gas-voxel logical volumes from scratch.
The two sides are geometrically identical apart from a rigid `Ry(180°)`: in CLHEP, `Rm.rotateZ(-phi)` then
`Rm.rotateY(180°)` left-multiplies, so the rear sector rotation is exactly `Ry(180°)·(frontal rotation)`. The rear
endcap is the frontal endcap rotated 180° about the world Y axis (confirmed; `z_center=+988 mm` is a single positive
value shared by both sides, so the two endcaps occupy cleanly separated z-hemispheres).

The current implementation expresses this difference with a per-iteration branch
(`EndcapDetectorBuilder.cc:182-184`) and pays for it by constructing the whole geometry twice.

**Goal:** construct the frontal cassette geometry **once**, place it into a single *endcap envelope* logical volume,
and realize each enabled side as a `G4PVPlacement` of that envelope (identity for frontal, `Ry(180°)` for rear). This:
- removes the duplicated logical-volume/solid construction (built once instead of twice),
- creates ~half the physical-volume objects (the inner voxel placements are shared by both envelope placements),
- replaces the inner-loop branch with a single per-side placement transform,
- makes navigation hierarchical (two bounding envelopes instead of one flat world list), which is the only change
  here with a shot at a **tracking-time** (not just startup) speedup — to be benchmarked, not assumed.

The produced physical geometry is identical to today's; only the construction strategy and the runtime
frontal/rear discriminator change.

## Key constraint this design resolves

`SteppingAction.cc:102-105` currently tells frontal from rear by finding `_EF_` / `_ER_` in the **voxel** physical-volume
name, and that tag is baked into the voxel *logical* volume names. Sharing one set of logical volumes between both sides
means the voxel name can no longer encode the side. Under this plan the side is read from the **envelope placement copy
number** in the touchable history (0 = frontal, 1 = rear) — a deterministic discriminator, not a geometric heuristic.

---

## Step 1 — Define the endcap envelope solid (geometry + overlap validation)

Create a single mother solid that tightly bounds the whole endcap cassette cluster, filled with world material.

- Compute the cluster bounding box from `SumoConfig` (`include/DetectorConfig.hh`): radial extent from the per-module
  `r0` (186 → 759 mm) plus the cassette radial half-extent (≈ `n_wires * gas_height / 2` and `strip_tilt` projection);
  axial extent from `z_near`/`z_far` (≈ 864 → 1112 mm) plus haube/half-strip margins. Expected envelope (centered on
  the cluster, local origin at its own centre): annular `G4Tubs`, `rmin ≈ 100 mm`, `rmax ≈ 900 mm`, half-z ≈ 255 mm
  (`z_env_center ≈ 935 mm`). Optionally restrict `phi` to the populated 276° span to leave the 84° housing gap empty
  and reduce overlap surface.
- The envelope **solid** is defined centered at its local origin. Frontal placement = identity rotation + translation
  `(0,0,+z_env_center)`; rear placement = `Ry(180°)` + translation `(0,0,-z_env_center)`. (Verified: a voxel at
  envelope-local `p` lands at `p+(0,0,z_env_center)` frontal and `Ry(180°)·p+(0,0,-z_env_center)` rear, i.e. exactly
  today's frontal/rear world positions.)
- **Feasibility / overlap:** the mantel sits at `z ≈ 0` (`MantelDetectorBuilder.cc`: segments placed radially via
  `segX/segY`, `Ts.setZ(0)`), so an envelope at `z ≥ ~680 mm` clears it. Validate with `G4PVPlacement`'s
  `checkOverlaps=true` (or `/geometry/test/run`) **with the full geometry** (`enable_mantel=true`, `n_sectors=24` —
  see Step 5). Fallback if a single `G4Tubs` clips the mantel or doesn't bound the tilted cassettes: use a `G4Polycone`
  hugging the cluster, or one sub-envelope per SUMO module type.
- Add an envelope name + neutral endcap tag constant to `PowtexDetectorIds` in `DetectorConfig.hh` (e.g.
  `kEndcapEnvelopeName`, `kEndcapTag = "E"`); keep `kEndcapFrontal=8` / `kEndcapRear=9`.

**Independently testable:** build geometry, run overlap check, confirm zero overlaps and that the envelope contains all
cassettes.

## Step 2 — Refactor `EndcapDetectorBuilder` to build once and place per side

Convert the per-side builder into a single side-agnostic builder.

- API (`include/endcap/EndcapDetectorBuilder.hh`): replace the `Side side_` member / constructor arg with
  `bool frontal_enabled_, rear_enabled_`. Drop the per-side `tag_`/`det_id_` members.
- `Construct()` (`src/endcap/EndcapDetectorBuilder.cc`):
  1. Create the envelope logical volume (Step 1 solid, world material, invisible/translucent vis).
  2. Build the cassette grids + assemblies **once** with the **neutral** tag `kEndcapTag` (`SumoVoxelGrid` already takes
     a `tag` arg — pass `"E"`; structural-solid suffixes become `_E_M<N>`).
  3. `MakeImprint` each `(cassette, sector)` copy **once into the envelope LV** using the existing composed transform,
     pre-translated by `(0,0,-z_env_center)` so the cluster is centered in envelope-local coordinates. The imprint
     counter `YY` still encodes `(cassette, sector)` exactly as today — the imprint-name decode in SteppingAction is
     unchanged.
  4. For each enabled side, `G4PVPlacement` the envelope LV into the world with copy number 0 (frontal) / 1 (rear) and
     the side transform from Step 1. If only the rear is enabled, the single placement uses the `Ry(180°)` transform
     ("moving by the rotation").
- `PowtexConstruction.cc:106-118`: create **one** `EndcapDetectorBuilder` whenever either side is enabled, passing the
  two enable flags instead of constructing two builders.

**Independently testable:** with the SteppingAction/lookup changes stubbed, confirm the geometry builds, the envelope
holds one shared cassette set, and frontal-only / rear-only / both each place the expected number of envelopes.

## Step 3 — Update `SteppingAction` decode (envelope copy-number → side)

In `src/SteppingAction.cc`:
- Replace the `_EF_` / `_ER_` needle test (lines 102-105) with: an endcap voxel is one whose name contains the neutral
  endcap tag (`_E_`) and `GasLayer` (mantel still matched first via `_M_`).
- Determine the side from the touchable history: read the endcap-envelope physical volume (the ancestor whose name ==
  `kEndcapEnvelopeName`, or `GetVolume(1)` given the flat imprint puts voxels directly under the envelope) and use its
  copy number → `ss_no = (copyNo == 0) ? kEndcapFrontal : kEndcapRear`.
- Everything downstream (module/strip/wire/side parse from the voxel name at lines 125-139; `imp_no` cassette/sector
  decode) is unchanged.

**Independently testable:** run the reduced input, confirm `myfile_info.txt` shows `ss_no` 8 for forward hits and 9 for
rear hits.

## Step 4 — Update SUMO lookup-table generation per side

The lookup table stamps `det_id` per record (`SumoVoxelRecord`, `include/endcap/SumoLookupTableWriter.hh`).
- Generate voxel world-centre records by computing the frontal-equivalent envelope-local centre once, then for each
  enabled side apply the side global rotation `G` (identity / `Ry(180°)`) and write with `det_id = kEndcapFrontal` or
  `kEndcapRear` accordingly. (`records` accumulation already exists at `EndcapDetectorBuilder.cc:192-201`; loop sides
  around it.)
- Writing stays a single `SumoLookupTableWriter::Write` of all records (file cleared in `PowtexConstruction::Construct`).

**Independently testable:** diff the regenerated `SumoLookupTablePowtex.txt` against a run of the current per-side build
— the set of voxel centres and det_ids must match (order may differ; compare as a sorted set).

## Step 5 — Build, validate, and benchmark

- Restore the production config before validating (per memory `plan-md-deferred-cleanup-table`): in
  `DetectorConfig.hh` set `n_sectors = 24` and `enable_mantel = true` (currently TEMP debug values
  `n_sectors=1`, mantel off).
- `./scripts/compile_Powtex_cmake.sh` (in the `cxx_geant4` env).
- Overlap check with full geometry (Step 1).
- Correctness: run `./Powtex --input-file data/input/VitessDataPOWTEX/noutascii_reduced.dat macros/run.mac` and confirm
  `myfile_info.txt` and `SumoLookupTablePowtex.txt` match the pre-refactor outputs (same hits, det_ids, voxel centres).
- Optionally run the full pipeline `./scripts/run_full_analysis.sh` and confirm the analysis tree is unchanged.
- Benchmark: compare startup time (both endcaps enabled) and tracking time vs the current build to quantify the
  construction and any navigation gains.

## Critical files

- `include/DetectorConfig.hh` — envelope/tag constants (Step 1), config restore (Step 5).
- `include/endcap/EndcapDetectorBuilder.hh` / `src/endcap/EndcapDetectorBuilder.cc` — single-build refactor (Steps 1, 2, 4).
- `src/PowtexConstruction.cc` — instantiate one builder (Step 2).
- `src/SteppingAction.cc` — copy-number side decode (Step 3).
- (reused as-is) `src/endcap/SumoVoxelGrid.cc`, `src/endcap/SumoLookupTableWriter.cc`.

## Risks / open points

- **Envelope vs mantel overlap** is the main feasibility risk; mitigated by the mantel sitting at `z≈0` and by the
  `G4Polycone`/sub-envelope fallback (Step 1).
- The realized speedup is dominated by the (uncertain) navigation benefit; the startup saving is real but small and only
  applies when both endcaps are enabled. Benchmark in Step 5 before claiming a win.
