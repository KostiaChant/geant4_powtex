# Plan: Give the endcap a real volume hierarchy (per-module envelope, shared across phi sectors)

## Context

The previous version of this file (the "build the endcap once, duplicate the rear by placement" plan) was written
before the trilinear rework (commits `1da041c`..`dd5ce44`). None of it
was implemented, and its stated justification no longer holds: the builder now creates **one assembly per
cassette** and imprints it once per sector, so the "builds the whole geometry twice" waste it was written to
remove is already gone — only a frontal/rear ×2 of *solid construction* remains, and only when both sides are on.

What the old plan noted in passing is the part that survived, and it is much bigger than it estimated:

`EndcapDetectorBuilder.cc:277` calls `cassette->MakeImprint(world, t3, 0, false)`. `G4AssemblyVolume` has no
runtime mother concept — `MakeImprint` fully flattens the assembly into the target logical volume. So every gas
voxel, haube wall and B4C coat becomes a **direct daughter of `logicWorld`**:

```
527 PVs/cassette (512 gas = 16 strips x 16 wires x 2 sides, + 15 structural)
  x 23 cassettes (SumoEnvelopeData::kSumoCassettes = {2,3,4,6,8})
  x 24 sectors
= 290,904 flat world daughters per endcap side   (both sides: ~582k)
```

The Mantel adds ~49,200 the same way. Nothing in the repo ever calls `SetSmartless`, `SetOptimisation` or
`SetWorldMaximumExtent`, so that ~600k-sibling voxel grid is built entirely at Geant4 defaults.

**Goal:** replace the flat list with a two-level hierarchy, and in doing so share the leaf volumes across the 24
phi sectors instead of duplicating them:

```
world
 +- 5 module-envelope LVs x 24 placements = 120 PVs   (copy number = sector)
     +- cassettes x 527 leaves            (SHARED by all 24 sectors)

PVs per side: 23*527 + 120 = 12,241   (was 290,904)  -> 23x fewer
```

This is both a navigation change (siblings per mother drop from ~291k to ~4.2k worst case) and a large memory
reduction. The produced *physical* geometry is unchanged.

### Explicitly out of scope (and why)

- **Frontal/rear dedup, neutral `"E"` tag.** The navigation win comes from hierarchy alone and does not need the
  two sides to share LVs. Keeping two builders and the existing `_EF_`/`_ER_` tags leaves `SumoVoxelGrid.cc`
  untouched and keeps the frontal/rear discriminator at `SteppingAction.cc:102-105` working as-is.
- **A `side` or `module` nesting level** (the old plan's `world -> side -> ...`). Geant4 charges a
  `DistanceToOut` on every enclosing mother at every boundary crossing, so each level is a permanent per-step
  tax. A `side` level has 2 daughters and a `module` level 5 — neither reduces sibling search enough to pay for
  itself, and each adds another hull to validate against the 1 um clearance budget.
- **One envelope per side** (what the old plan proposed). It relocates 290,904 flat siblings from `logicWorld`
  into `envelopeLV` — same single-level voxel grid, same cost. Cosmetic.

---

## Step 0 — Baseline measurement (DECISION GATE)

No timing infrastructure exists anywhere in the repo. Establish the baseline before touching geometry.

- Temporarily set in `include/DetectorConfig.hh`: `n_sectors = 24` (line 190), `enable_mantel = true`,
  `enable_frontal_endcap = true`, `enable_rear_endcap = true` (lines 213-215). **Revert at the end of Step 5.**
- Add `/run/printProgress 100` to a scratch copy of `macros/run.mac`; wrap the run in `/usr/bin/time -v` to get
  wall time and peak RSS.
- Record, with `noutascii_reduced.dat` and again with `isotrop_reduced.dat`:
  - total wall time, **split into initialization vs. tracking** (Geant4 prints geometry-close/voxelization time
    at `/run/initialize`; the delta to first event is the init cost),
  - peak RSS (582k PVs is a memory story as much as a speed one),
  - total PV count as reported by the geometry summary.

**GATE:** if initialization dominates and tracking is already cheap, **stop here** and record that in the plan
file — the 23x PV reduction still helps startup and memory, but it would not justify re-validating the 1 um
clearance budget (see Step 4), which is historically the expensive part of endcap work.

## Step 1 — Build the per-module envelope hull

The hull needs no new geometry code. Module-local axes are `u = strip` (V->H, ~beam z, 860->1113 mm),
`v = wire` (I->A, ~radial), `w = plane` (L->R, the thin phi direction) — per `SumoVoxelGrid.hh:30-33` and the
corner order in `SumoEnvelopeData.hh:11-12`.

- Containment analysis (already verified by reading the builder):
  - **u**: haube walls/coats overshoot `[0,1]` by `pu_wall = grid.DParam(0, Bthick + Althick)`
    (`EndcapDetectorBuilder.cc:97`) ~ 301 um at the strip ends. The hull must extend by `pu_wall`.
  - **v**: `_vlo`/`_vhi` walls are *inward* offsets of the side band face (`vSlab`, lines 251-263) -> inside.
  - **w**: caps are inward offsets starting at `gap2 = cassette_gap/2` (`capSlab`, lines 213-227) -> inside,
    with only **0.5 um** of margin at `w = 0` and `w = 1`.
- Build the hull in `EndcapDetectorBuilder::Construct()` per module, immediately after `R_mod`/`origin`, reusing
  the **existing** `cellOf` lambda (line 104) and `trap` (line 100):
  ```
  cellOf(-pu_wall, 1. + pu_wall, /*v*/{0,0,1,1}, /*w*/{0,1,1,0}, /*no shift*/)
  ```
  giving one `G4GenericTrap` — the same primitive family as every other solid here, so the trilinear hull is
  exact rather than a bounding box. Fill with world material (`materials_`), vis = invisible.
- Add `kEndcapEnvelopeName` to `PowtexDetectorIds` in `DetectorConfig.hh`; name envelopes
  `<kEndcapEnvelopeName>_<tag_>_M<N>` so frontal and rear stay distinguishable in dumps.

**Verify:** `POWTEX_DUMP_SOLIDS=<path>` already dumps every placed solid in the module-local frame
(`EndcapDetectorBuilder.cc:66-72`); extend `python_helper_scripts/check_wall_closure.py` — or a sibling check — to
assert every dumped cassette solid lies strictly inside its module hull, and report the minimum margin.

## Step 2 — Imprint into the envelope, place the envelope per sector

In `src/endcap/EndcapDetectorBuilder.cc`, restructure the loop at lines 265-289:

1. Create the module envelope LV (Step 1) **before** the `k` loop over cassettes.
2. Inside the `k` loop, replace the per-sector imprint with a **single** imprint at identity into the envelope:
   `cassette->MakeImprint(envelopeLV, identityTransform, 0, false)` — cassettes already differ only by their
   `w`-band inside the shared module-local frame, so no per-cassette transform is needed.
3. **After** the `k` loop, place the envelope once per sector, carrying the existing composed transform:
   ```
   for i in 0..n_sectors-1:
       Rsec = rotateZ(-phi_i); if rear: rotateY(180 deg)
       new G4PVPlacement(G4Transform3D(Rsec * R_mod, Rsec * origin),
                         envelopeLV, name, world, false, /*copyNo=*/ i + 1, checkOverlaps)
   ```
   `copyNo = i + 1` so the sector convention matches today's `sec_no` (1-based).
4. The lookup-table `records.push_back(...)` loop (lines 279-286) stays exactly as it is — voxel world centres
   are computed analytically from `Rfull`/`trans` per sector, independent of how many PVs exist.

**Verify:** geometry builds; the Geant4 volume summary reports ~12.2k PVs per side instead of ~291k.

## Step 3 — `sec_no` from the envelope copy number

Sharing leaves across sectors means the leaf name's imprint counter is always 1, so the sector must come from
the parent. `SteppingAction.cc` currently reads **only** the leaf touchable (`GetVolume()`, depth 0).

- Delete the `imp_no` substring parse at `SteppingAction.cc:92-98` and the
  `sec_no = (imp_no - 1) % fn_sectors + 1` line (line 137) **for the endcap branch only** — the Mantel branch
  still needs `imp_no`, since the Mantel is untouched by this plan.
- In the endcap branch (line 120 onward):
  ```
  sec_no = prepoint->GetTouchableHandle()->GetVolume(1)->GetCopyNo();
  ```
  `GetVolume(1)` is the module envelope, because `MakeImprint` places the leaves as its direct daughters.
- Everything else in the branch is unchanged: frontal/rear still from the `_EF_`/`_ER_` needle (lines 102-105),
  and `_M`/`_K`/`_S`/`_W`/`_C` still parsed from the leaf name (lines 124-132).
- Defensive check worth adding: assert the depth-1 volume's name contains `kEndcapEnvelopeName`, so a future
  hierarchy change fails loudly instead of silently mis-labelling sectors.

**Verify:** run the reduced input; confirm `myfile_info.txt` shows `ss_no` 8/9 as before and the `sector` column
spans 1..24 with the same distribution as the Step 0 baseline.

## Step 4 — Clearance and overlap validation (the real risk)

`w` is the phi-tiling direction, and a module hull is close to the full 12 deg tiling cell. The hull sits 0.5 um
outside the outermost cassette wall, so it **eats 0.5 um of the inter-sector gap** — adjacent *sectors'* hulls
are the collision candidate. (Not the mantel, which the old plan named as the main risk and which is ~700 mm
away in z.)

- Run `macros/check_endcap_overlaps_census.mac` at `n_sectors = 3` — the config its own comment identifies as
  the one that exercises sector-to-sector contact — and at `n_sectors = 24`.
- Per memory `census-checker-false-positives`: **classify before trusting a report.** Sub-micron gas<->cathode
  or hull<->wall reports on analytically separated surfaces are checker artifacts. Replicate any finding against
  the `POWTEX_DUMP_SOLIDS` output before treating it as real.
- If adjacent-sector hulls genuinely overlap, the mitigation is a `wall_seam`-style inset: shrink the hull in
  `w` toward the cassettes. There is only 0.5 um of headroom, so the honest fallback is to **raise
  `cassette_gap`** for the affected module (per-module ceilings are documented at `DetectorConfig.hh:104-106`)
  or drop back to a per-(sector, module) envelope, which keeps 290,904 PVs but needs no new inter-sector
  clearance at all.
- Also run `/geometry/test/run` with `enable_mantel = true` to confirm the envelope clears the Mantel.

## Step 5 — Re-measure and restore config

- Re-run Step 0's measurements verbatim on the new build. Report init time, tracking time, and peak RSS as a
  before/after table. State plainly if tracking did not improve — the PV and memory reduction stand on their own,
  but the tracking claim must be earned.
- Confirm `SumoLookupTablePowtex.txt` is identical to the Step 0 baseline (compare as a sorted set; voxel centres
  are computed analytically and must not move at all).
- Optionally `./scripts/run_full_analysis.sh` and confirm the analysis tree is unchanged.
- **Restore** `DetectorConfig.hh` to the pre-Step-0 debug values: `n_sectors = 2`, `enable_mantel = false`,
  `enable_frontal_endcap = true`, `enable_rear_endcap = false`.

## Critical files

- `src/endcap/EndcapDetectorBuilder.cc` — hull construction and the imprint/placement restructure (Steps 1, 2).
  Reuses the existing `cellOf` (line 104), `trap` (line 100), `grid.DParam` (line 97) and `POWTEX_DUMP_SOLIDS`
  dump (lines 66-72).
- `src/SteppingAction.cc` — endcap `sec_no` from the depth-1 copy number (Step 3).
- `include/DetectorConfig.hh` — `kEndcapEnvelopeName`; temporary benchmark config (Steps 0, 5).
- `python_helper_scripts/check_wall_closure.py` — extend for hull containment (Step 1).
- Unchanged: `src/endcap/SumoVoxelGrid.cc`, `src/endcap/SumoLookupTableWriter.cc`,
  `src/PowtexConstruction.cc`, `src/mantel/MantelDetectorBuilder.cc`.

## Verification summary

| Step | Check | Pass condition |
|---|---|---|
| 0 | baseline run, `n_sectors=24`, both sides | init/tracking split + peak RSS recorded; tracking dominates |
| 1 | dump-based containment check | every cassette solid strictly inside its module hull; min margin reported |
| 2 | geometry summary | ~12.2k PVs/side (was ~291k) |
| 3 | `myfile_info.txt` vs baseline | same `ss_no` 8/9; `sector` 1..24 same distribution |
| 4 | census at `n_sectors` = 3 and 24 | zero *real* overlaps after artifact classification |
| 5 | re-measure + lookup diff | `SumoLookupTablePowtex.txt` identical as a sorted set; timing table reported |

## Notes

- Benchmark and census runs are **pre-authorized** for this plan (Steps 0, 4, 5); no further okay needed for
  those specific runs.
- The Mantel has the identical flat-into-world problem (~49,200 daughters, `MantelDetectorBuilder.cc:336`). It is
  deliberately out of scope here, but if Step 5 shows a real tracking win, applying the same pattern there is the
  obvious follow-up.
- `SetSmartless` / `SetOptimisation` on `logicWorld` remain an untried one-line alternative. Worth a single
  measurement during Step 0 as a cheap control, before committing to the refactor.
