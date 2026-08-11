# Finding: the analysis double-count filter is broken, and README's detection-voxel rule was never implemented

**Status:** analysed only, nothing changed. Implementation deferred to a separate session and branch.

## Context

Prompted by the question "does `scripts/run_full_analysis.sh` run correctly with the endcap enabled?"
It does — every stage has an endcap path, and the voxel identifier round-trip
(`SumoVoxelGrid.cc:228` name → `SteppingAction.cc:125-140` decode → `ReadSumoLookupTable.C:69-70`
index → `analysis_powtex.C:336-337` join) is consistent, with no digit-field overflow at 24 sectors.
The defect is elsewhere: in how the pipeline decides which recorded line *is* the detected neutron.

## The finding

One captured neutron yields an alpha **and** a ⁷Li, each of which can cross several gas voxels, and
`SteppingAction.cc:182` writes one line per `fGeomBoundary` entry. Collapsing those lines to one
detection is the job of the loop at `analysis/analysis_powtex.C:199-207`. It has three problems.

**1. The time test is inverted.** Line 203 zeroes the energy when `|Δtof| > 10 ns` — it deletes
independent neutrons and keeps the fragments of one capture, the exact opposite of the documented
intent (`analysis/README.md:327`). Present since the first commit (`6a3d721`); commit `f12bf75` only
added `vsumo` to the key. `venergy[i] != 0` at line 216 is the gate for reaching `powtex_new`, so
zeroed lines are dropped outright.

**2. The key is too coarse for the endcap.** `(module, seg, counter, sumo)` names one physical place
for the Mantel, where `sec_no ≡ 1`. For the endcap, `module` is the SUMO *type* (1–5) and `seg` is
the cassette index — both repeat identically in all 24 phi sectors, so the key names 24 separate
places at once. `vsec` is missing from the comparison.

**3. `README.md:47`'s rule was never implemented, for either detector.**

> The gas voxel that records the largest part of the kinetic energy of the reaction product is
> chosen as the detection voxel.

There is no energy comparison anywhere in the pipeline. `venergy` is used in exactly four places
(`analysis_powtex.C:170` fill, `:203` zero, `:216` gate, `:239-240` smear); no `max`, and no
`GetTotalEnergyDeposit()` in the C++. The dedup loop has no `ss_no` branch, so Mantel and endcap
share it — this is not an endcap-only repair, and **Mantel results will change too.**

### Why the column cannot simply be maximised

`SteppingAction.cc:159` records `Ene = prepoint->GetKineticEnergy()` — the fragment's *remaining
kinetic energy on entering* the voxel. `README.md:398` labels that column `Edep = energy deposited
by the reaction product`, which the code does not do. Entry kinetic energy falls monotonically along
a track, so `max(energy)` always selects the **first** voxel entered — the one with the *smallest*
real deposit. From the sample rows at `README.md:367-368` (one track, two voxels, 1 ns apart):

| line | voxel | recorded E | actual deposit |
|---|---|---|---|
| StepNo 2 | 2381 | 1.20842 MeV | 1.208 − 1.064 = **0.145 MeV** |
| StepNo 3 | 2385 | 1.06368 MeV | **1.064 MeV** (stops here) |

Maximising the column picks 2381; the largest deposit is in 2385.

## Decisions taken

- **Element key:** add `vsec` — `(sumo, sector, module, cassette/segment, side)`. Deliberately does
  *not* include strip/wire: the fragments being merged cross voxel boundaries on purpose.
- **Selection rule:** largest energy **deposit**, per `README.md:47`.
- **Deposit source:** record the true deposit in C++ — accumulate Geant4's own
  `G4Step::GetTotalEnergyDeposit()` per voxel visit and write that instead of entry kinetic energy.
  Chosen over reconstructing deposits in the ROOT script from consecutive kinetic-energy drops.
  Consequences accepted: `myfile_info.txt` changes meaning, the `Edep` column finally matches its
  README description, and existing output must be regenerated.

## Open for the implementation session

- **Where to flush.** Per voxel visit (accumulate per track+volume, write on exit or stop), or per
  *event* — one primary neutron is captured at most once, so end-of-event grouping selects the
  detection voxel exactly, with no ±10 ns heuristic and no reliance on line adjacency or ordering.
  The latter would make `analysis_powtex.C:199-207` dead code and match `README.md:362`'s claim that
  each line already is one detected neutron.
- **Mechanism.** A minimal accumulator inside `SteppingAction`, or Geant4's own
  `G4VSensitiveDetector` + hits collection (idiomatic, and per-event by construction). Note the repo
  has **no** `ActionInitialization`, `EventAction`, `RunAction` or sensitive detector today —
  `Powtex.cc:232-237` registers `SteppingAction` directly on the run manager.
- **Column semantics** once the line moves from voxel entry to voxel exit: which `tof`, `StepNo` and
  position to write. `tof` feeds both the grouping and λ; position feeds the uncalibrated
  `twotheta`/`phi`/`rad` only (calibrated values come from the lookup-table voxel centre).
- Whether both fragments' deposits in the same voxel should be summed before the maximum is taken.

## Two smaller analysis findings, same session

- **`analysis_powtex.C:235`** packs `nindexS = nsumo*100000 + nsec*10000 + …` with Mantel field
  widths for every detector. Endcap sectors reach 24, so `nsec*10000` overflows into the detector-ID
  digit: frontal (8) sector 14 and rear (9) sector 4 both give `940000`. The actual lookup join is
  unaffected — it recomputes the correct packing locally at line 336 — but `nikS`/`nikC` in
  `powtex_new_cal` are ambiguous labels for endcap events. Only bites at production tiling.
- **`Extract_branches.C:14`** friends `powtex_new_cal` onto `powtex_new`, and ROOT aligns friends by
  entry number. `analysis_powtex.C` skips lookup misses with `continue` (lines 325, 340), so whenever
  `nmiss > 0` the cal tree is shorter and the CSV's `voxel_x/y/z` columns silently shift onto the
  wrong rows. Latent: normal runs have `nmiss == 0`.
