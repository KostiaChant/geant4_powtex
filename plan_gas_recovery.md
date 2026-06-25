# Plan — Stage 1: recover endcap active gas by removing the cathode-side dead band

Status: **proposed, awaiting implementation go-ahead** (no code changed yet).
Branch: `implement-endcap`. Companion to `fix_overlaps.md` and
`geometry/sumo/verify/endcap_comparison_notes.md`.

## Problem

The SUMO endcap gas voxels are built as `bilinear StripArc(S,a) − 2·gas_side_margin`
with a **symmetric** 0.60 mm side margin. Measured (2026-06-25,
`asbuilt_side_width()` in `geometry/sumo/verify/sumo_compare.py`), this removes
**~11–15 % of active gas** per module vs the nominal/XML gas — far more than the
~2–2.8 % *incremental* (0.50→0.60) cost recorded in `fix_overlaps.md` §13.

Root cause split:
- The **inner (cathode-facing) face** margin is pure dead band: each gas voxel
  sits `cathode_half + 0.60 mm = 0.751 mm` off its own central converter, leaving
  a 0.60 mm **non-gas (world/vacuum) gap between the B4C converter and the gas it
  feeds** — unphysical, and there is no neighbour on the cathode side, so it has
  **zero overlap role**. The Mantel (`JalousieVoxelGrid`) abuts gas to its cathode.
- The **outer (neighbour-facing) face** margin IS overlap-limited, but by the
  **haube poke** (inter gas↔neighbour-haube, `fix_overlaps.md` §13), not gas↔gas.

The XML hexahedra are space-filling Mantid `is="detector"` counting cells (verified:
pitch = size to ±0.003 mm in every direction, adjacent cassettes abut at ≈0 gap),
so the real gas is genuinely smaller than the cell and *some* inward carve is
correct — but only ~cathode_half (inner) + one haube wall (outer) is justified;
the 0.60 mm/face over-trims.

## Decisions (from the grill-me interview)

1. **Reshape in place** — cassette placement `(R,t)` and the XML match stay fixed;
   only voxel/haube *shape* logic changes.
2. **Recover the inner (cathode-side) margin** — gas abuts its own converter
   (inner face at `cathode_half` + small epsilon). Mirrors the Mantel; fixes the
   converter→gas vacuum gap; zero overlap risk.
3. **LUT follows the gas centroid** — reported pixel position = where the gas
   physically is (`Center()` returns the new asymmetric centroid).
4. **Outer (neighbour-facing) face kept at 0.60 mm** — haube-limited; deferred to
   an optional Stage 2.
5. **Walls unchanged** — `Bthick = 1.1 µm`, `Althick = 0.30 mm` preserved exactly.
6. **Acceptance bar unchanged** — zero gas-involved overlaps; inert Al wall↔wall
   ≤ Mantel baseline (~61 µm structural) tolerated.

## Why this is a gas-voxel-only change

The haube cavity outer corners are built from `HalfSideAt − gas_side_margin`
(= the 0.60 mm outer margin). The outer margin is unchanged, so the **haube,
converter shell, central cathode, walls, and placement are all untouched**. Only
`SumoVoxelGrid`'s gas voxels change.

## Code changes

### `include/DetectorConfig.hh` (`SumoConfig`)
- Reinterpret `gas_side_margin = 0.60 * mm` as the **outer** (neighbour-facing)
  margin (comment update).
- Add `gas_side_margin_inner = 0.01 * mm` — cathode-side clearance epsilon
  (10 µm: > 0 to avoid a touching-surface overlap with the converter, ≪ the
  ~61 µm Mantel baseline, comparable to the existing 5 µm `gas_wire_margin`).

### `include/endcap/SumoVoxelGrid.hh` / `src/endcap/SumoVoxelGrid.cc`
- Constructor: accept and store `gas_side_margin_inner_` alongside the existing
  outer `gas_side_margin_`.
- `Center(S,a,side)` x-component → asymmetric centroid:

      x = ±[ cathode_half_ + (StripArc(S,a) + m_inner − m_outer)/2 ]

  (reduces exactly to the current `cathode_half_ + StripArc/2` when
  `m_inner == m_outer`).
- `Build()` gas half-widths:

      dx1 = (StripArc(S−0.5,a) − m_inner − m_outer)/2
      dx2 = (StripArc(S+0.5,a) − m_inner − m_outer)/2

- Per voxel: inner face at `cathode_half + 0.01 mm` (abuts converter), outer face
  unchanged at `cathode_half + StripArc − 0.60 mm`.

### `src/endcap/EndcapDetectorBuilder.cc`
- Pass `config_.gas_side_margin_inner` into the `SumoVoxelGrid` constructor.
- LUT records `grid.Center(...)`, so the centroid-following position propagates
  automatically. **No haube edits.**

## Expected outcome

| Module | gas loss now | gas loss Stage 1 | active-gas gain |
|---|---|---|---|
| SUMO1 | 14.9 % | 7.6 % | **+8.5 %** |
| SUMO2 | 12.4 % | 6.4 % | +6.9 % |
| SUMO3 | 11.2 % | 5.7 % | +6.1 % |
| SUMO4 | 12.4 % | 6.3 % | +6.9 % |
| SUMO5 | 12.7 % | 6.5 % | +7.1 % |

(`m_inner = 0.01`, `m_outer = 0.60`; gas loss vs nominal/XML gas halved.)
Reported pixel positions shift ~0.3 mm inward (toward the gas centroid);
side-direction XML residual stays sub-mm (well under the 2 mm bar).

## Validation

1. Compile (`./scripts/compile_Powtex_cmake.sh`).
2. **Overlap census** — `macros/check_endcap_overlaps.mac` at `n_sectors=1` and `3`,
   `enable_mantel=false`, frontal endcap. Confirm: gas-involved overlaps still **0**
   (outer face unchanged; inner faces the cathode), **no new gas↔converter/substrate
   overlap** (the 0.01 mm epsilon), inert wall↔wall ≤ baseline. Revert `n_sectors`.
3. **Gas recovery** — update `asbuilt_side_width()` to the asymmetric model
   (`bilinear − m_inner − m_outer`) and confirm the +6–8.5 % numbers.
4. **Placement residual** — re-run `geometry/sumo/verify` `world_residuals`;
   confirm both endcaps stay < 2 mm (and whether the centroid shift improves it).
5. **Reduced physics run** — `macros/run_endcap_test.mac` / reduced input; confirm
   endcap hits (detID 8/9) and a count increase roughly tracking the extra gas.
6. **Docs/memory** — update `verify_endcap.ipynb` §4 + verdict,
   `sumo_compare.asbuilt_side_width`, `endcap_comparison_notes.md`,
   `fix_overlaps.md`, and `memory/endcap-overlap-fix-direction.md`.

Config handling: revert any `n_sectors` change after the census (per project
policy); `gas_side_margin_inner` is permanent.

## Out of scope — Stage 2 (optional, future)

Recovering the **outer** face needs a tighter (per-wire-band) haube to drop the
outer margin from 0.60 toward the wall-limited ~0.30 mm — a more invasive haube
rewrite. Not part of this plan.

## Risks

- If Geant4 still flags a gas↔converter touching surface at 10 µm, bump
  `gas_side_margin_inner` slightly (census step 2 will catch it).
- Reported positions move ~0.3 mm; the analysis pipeline reads the LUT so it stays
  self-consistent, but this is a deliberate, documented change to detector
  coordinates.
