# Analysis double counting: the filter is broken, and the "detection voxel" rule was never implemented

**Status:** DONE (implemented 2026-11-04, Steps 0–4). Open decisions settled as proposed:
`StepNo` of the first step in the winning voxel, `tof`/position at the end of that step (first
implemented at the entry point, then changed to the post-step point to match the old values); alpha and ⁷Li deposits summed per
voxel; `/powtex/source/inputFile` rewinds when `--input-file` locks the path; Geant4 does use the
changed `/run/beamOn` default (tested). Measured on `isotrop_reduced.dat` (`no_modulesM = 1`,
`n_sectors = 2`): baseline 432 lines / 426 after the old filter (Mantle 162, frontal 141, rear 123);
now 303 lines = 303 neutrons (110 / 99 / 94); largest winning-voxel deposit 1.62 MeV.
First written 2026-08-11; checked against the code and revised 2026-10-02; reviewed and corrected
2026-11-04 (see [What changed in this revision](#what-changed-in-this-revision)).

## Summary

- One captured neutron can produce **several lines** in `myfile_info.txt`, one per gas voxel a
  reaction product enters. `analysis/analysis_powtex.C` is supposed to merge them into one
  detection. It does not:
  1. its time test is **inverted** — it keeps the duplicates and deletes genuine neutrons;
  2. its key **ignores the sector**, so for the endcap it treats 24 different places as one;
  3. the README's rule "the voxel with the largest energy deposit is the detection voxel" is
     **not implemented anywhere**.
- Problems 1 and 3 affect the **Mantle as well as the endcaps**. Fixing them will change Mantle
  results.
- The energy column cannot be used to implement the README rule as-is: it holds the fragment's
  kinetic energy on *entering* the voxel, not the energy *deposited* in it.
- Decision taken: record the true deposit in C++ with `G4Step::GetTotalEnergyDeposit()`.
- Today the **whole input file is one Geant4 event**, so "group the lines per event" does not work
  as the 2026-08-11 version assumed. Decided: make each event one neutron first
  ([Step 1](#step-1--one-neutron-per-geant4-event)); then per-event grouping is exact.
- Proposed fix ([Implementation plan](#implementation-plan)): make each Geant4 event one neutron,
  sum the energy deposit per voxel in C++, and write one line per detected neutron at the voxel
  with the largest deposit. The analysis merge loop then goes away.

## Background: from one neutron to several output lines

1. A neutron is captured in the ¹⁰B₄C converter. The reaction emits an alpha and a ⁷Li ion in
   opposite directions.
2. A fragment that reaches the Ar-CO₂ gas can cross several gas voxels before it stops.
3. `SteppingAction` writes one line each time an alpha or ⁷Li **enters** a gas voxel (the step's
   pre-step point lies on a geometry boundary), `src/tracking/SteppingAction.cc:82-84` and `:194`.

What one line holds (`src/tracking/SteppingAction.cc:166-175`):

| Column | Source in code | Physical meaning |
|---|---|---|
| `Edep` (energy) | `prepoint->GetKineticEnergy()` | kinetic energy of the fragment as it **enters** the voxel |
| `tof` | `fTrack->GetGlobalTime()` | time at the **end of the first step** inside the voxel |
| `posX/Y/Z` | `fTrack->GetPosition()` | position at the **end of the first step** inside the voxel |

(In a user stepping action the track already sits at the post-step point, so `tof` and position
are end-of-step values while the energy is a start-of-step value.)

The loop that should collapse these lines into one detection is
`analysis/analysis_powtex.C:197-207`:

```cpp
for (Long64_t i=0; i<nevents-1; i++){
  if ((vmodule[i] == vmodule[i+1]) && (vseg[i] == vseg[i+1]) &&
      (vcounter[i] == vcounter[i+1]) && (vsumo[i] == vsumo[i+1])) {
    if (vtof[i] >= vtof[i+1] + 10 || vtof[i] <= vtof[i+1] - 10 ) venergy[i+1] = 0;
  }
}
```

Lines with `venergy == 0` are then skipped when `powtex_new` is filled (`:216`).

The pipeline is otherwise sound with the endcap enabled: every stage has an endcap path, and the
endcap voxel identifier survives the whole chain — volume name built at
`src/endcap/SumoVoxelGrid.cc:228`, decoded at `src/tracking/SteppingAction.cc:133-152`, indexed at
`analysis/ReadSumoLookupTable.C:69-70`, joined at `analysis/analysis_powtex.C:336-337` — with no
digit field overflowing at 24 sectors.

## Problem 1: the time test is inverted

The test sets `venergy[i+1] = 0` when the two lines are **10 ns or more apart**. The documented
intent (`analysis/README.md:327`) is the opposite: remove lines **within** ±10 ns of each other.

Effect, for two consecutive lines with the same key:

| Lines are… | Should happen | Actually happens |
|---|---|---|
| < 10 ns apart (fragments of one capture) | merge into one | **both kept** — the neutron is counted twice |
| ≥ 10 ns apart (two separate neutrons) | keep both | **second one deleted** |

Example from the sample output in `README.md:367-368`: the lines for voxels 2381 and 2385 belong
to one track (same module 25, segment 2, counter, weight; 1 ns apart). Both survive the filter.

The main practical consequence is **over-counting**: fragments of one capture are never merged.
A separate neutron is lost only when the line just before it happens to share its key.

The inverted test has been there since the first code commit `6a3d721` (2022-06-14). Commit
`f12bf75` only added `vsumo` to the key.

## Problem 2: the key is too coarse for the endcap

The key is `(module, segment, counter, detector ID)`. What these fields mean per detector:

| Field | Mantle | Endcap |
|---|---|---|
| `module` | module number (unique around the ring) | SUMO **type** 1–5 |
| `segment` | segment in the module | cassette index |
| `counter` | counter 1/2 | cathode side 0/1 |
| `sector` (not in key) | always 1 | phi sector 1–24 |

For the Mantle the key names one physical counter. For the endcap, SUMO module type and cassette repeat
identically in every phi sector, so the key names up to 24 separate places at once. `vsec` is
missing from the comparison.

## Problem 3: the README's detection-voxel rule was never implemented

`README.md:47`:

> The gas voxel that records the largest part of the kinetic energy of the reaction product is
> chosen as the detection voxel.

Nothing in the pipeline compares energies:

- `venergy` is used only to fill (`analysis_powtex.C:170`), zero (`:203`), gate (`:216`) and smear
  (`:239-240`). There is no maximum taken anywhere.
- `GetTotalEnergyDeposit()` appears nowhere in `src/`, `include/` or `Powtex.cc`.
- The merge loop has no detector-specific branch, so the Mantle and the endcaps share it. This is
  **not** an endcap-only repair.

### Why the energy column cannot simply be maximised

The column holds the kinetic energy on **entering** the voxel, although `README.md:398` describes
it as "energy deposited by the reaction product". Along one track the kinetic energy only
decreases, so taking the maximum always picks the **first** voxel the fragment entered — usually
the one with the *smallest* deposit.

The two sample lines from `README.md:367-368`:

| StepNo | Voxel | Recorded energy | Energy deposited in this voxel |
|---|---|---|---|
| 2 | 2381 | 1.20842 MeV | 1.20842 − 1.06368 = **0.145 MeV** |
| 3 | 2385 | 1.06368 MeV | **up to 1.064 MeV** (all of it if the alpha stops in the gas) |

No later line for this track exists, so it never enters another gas voxel. Taking the maximum of
the column picks voxel 2381; the larger deposit is in 2385.

## Decisions taken

- **Merge key (superseded):** add the sector — `(detector ID, sector, module, segment/cassette,
  counter/side)`. No longer needed: [Step 3](#step-3--analysis-cleanup) deletes the merge loop,
  because the simulation then writes one line per neutron.
- **Selection rule:** the voxel with the largest energy **deposit**, as `README.md:47` states.
- **Source of the deposit:** compute it in C++ by summing Geant4's own
  `G4Step::GetTotalEnergyDeposit()` over each voxel visit, and write that instead of the entry
  kinetic energy. Chosen over reconstructing deposits in the ROOT script from differences of
  consecutive kinetic energies. Accepted consequences: `myfile_info.txt` changes meaning, its
  `Edep` column finally matches the README, and all existing output must be regenerated.
- **Particles counted in the deposit** (decided 2026-10-05): only the alpha and the ⁷Li, the same
  particle filter `SteppingAction` uses today. Deposits from other particles, such as electrons
  from the 478 keV gamma, are not added to a voxel's sum.
- **Event structure** (decided 2026-10-05): one neutron per Geant4 event, as in
  [Step 1](#step-1--one-neutron-per-geant4-event). The fallback, grouping by parent track ID
  inside one event, is dropped. Accepted consequence: `/run/beamOn` changes meaning in every macro.
- **Run control** (decided 2026-10-05, details in
  [Step 1](#step-1--one-neutron-per-geant4-event)): a bare `/run/beamOn` simulates all remaining
  neutrons, `/run/beamOn N` the next N; runs continue through the file; the alias `{nNeutrons}`
  holds the file's neutron count; each output line carries the neutron's number in the input file;
  vis macros pick a number of neutrons from a standard input file.
- **Mechanism:** a per-voxel accumulator filled in `SteppingAction` and evaluated in a new
  `EventAction`; no `G4VSensitiveDetector` (see [Step 2](#step-2--sum-the-deposit-per-voxel-and-write-the-winning-voxel)).

## Open questions for the implementation

These were the open questions of the 2026-10-02 revision; the text below is kept as the reasoning.
Questions 1 and 2 are now decided (see [Decisions taken](#decisions-taken)); for questions 3 and 4
[Step 2](#step-2--sum-the-deposit-per-voxel-and-write-the-winning-voxel) proposes an answer, still to
be confirmed (see [Decisions still needed](#decisions-still-needed)).

### 1. How to group lines into one captured neutron

*Decided: one neutron per event.*

The earlier version proposed grouping per Geant4 **event**, on the grounds that a neutron is
captured at most once. That assumption is wrong for this code: `PrimaryGenerator::GeneratePrimaryVertex`
(`src/primary/PrimaryGenerator.cc:98-225`, loop at `:131`) reads the **entire input file** and adds every neutron as a
separate primary vertex to a single event, and `macros/run.mac` runs `/run/beamOn 1`
(`macros/trajectories_converted.mac:10-15` documents this). A per-event grouping would merge all
neutrons of the run into one.

Two ways to group correctly, both exact and free of the ±10 ns guess:

- **By parent track ID (no change to the event structure).** The alpha and the ⁷Li of one
  capture are both secondaries of the captured neutron, so they share
  `G4Track::GetParentID()`, and no other capture shares it. Group by that ID and pick the voxel
  with the largest deposit.
- **One neutron per event.** Change `PrimaryGenerator` to read one line per call and run
  `/run/beamOn <number of neutrons>`. Then per-event grouping is exact and the standard Geant4
  tools below apply. Larger change; affects every macro that relies on `beamOn 1`.

Either way the merge loop in `analysis_powtex.C:197-207` becomes unnecessary, and the claim in
`README.md:362` ("each line corresponds to a detected neutron") becomes true.

### 2. Mechanism

*Decided: the accumulator in `SteppingAction`, evaluated in a new `EventAction`.*

- A small accumulator inside `SteppingAction`, or
- Geant4's `G4VSensitiveDetector` with a hits collection. This is the idiomatic route, but a hits
  collection lives for one event. With the current one-event-per-run structure it would hold every
  hit of the run (every neutron in the input file) in memory until the end, so
  it fits only together with "one neutron per event".

The repo currently has **no** `ActionInitialization`, `EventAction`, `RunAction` or sensitive
detector: `Powtex.cc:239-244` registers `PrimaryGeneratorAction` and `SteppingAction` directly on
the run manager.

### 3. Meaning of the other columns

Once a line describes a whole voxel visit instead of a voxel entry, decide which `tof`, `StepNo`
and position to write. Today these already mix two points (see the
[Background](#background-from-one-neutron-to-several-output-lines) table). Where they are used:

- `tof` feeds the current ±10 ns test and both wavelengths (`lambda`, `lambda_c`).
- Position feeds the uncalibrated `rad`, `twotheta`, `phi` — and through `rad` also the
  uncalibrated `lambda` and `d_spacing` (`analysis_powtex.C:244-250`). The calibrated `*_c`
  values use the lookup-table voxel centre instead (`:357-363`).

### 4. Both fragments in one voxel

Should the deposits of the alpha and the ⁷Li be summed per voxel before the maximum is taken?

## Two smaller analysis findings

- **Ambiguous `nikS` labels for the endcap.** `analysis_powtex.C:235` builds
  `nindexS = nsumo*100000 + nsec*10000 + nmodule*100 + ncounter`, with field widths sized for the
  Mantle. For sector ≥ 10 the sector digit spills into the detector-ID digit: frontal (8) sector 14
  and rear (9) sector 4 both give `940000 + …`. The lookup join is **not** affected — it rebuilds
  its own correct index at `:336` — but the `nikS`/`nikC` branches written to `powtex_new_cal` are
  ambiguous for endcap events. This happens whenever a sector number ≥ 10 is recorded: in the full
  24-sector ring, but also in a narrow sector window that starts at slot 9 or later, because
  recorded sector numbers are absolute.
- **CSV rows can shift.** `Extract_branches.C:14` attaches `powtex_new_cal` to `powtex_new` as a
  ROOT friend tree, and without an index ROOT pairs friend entries by entry number.
  `analysis_powtex.C` skips events without a lookup-table match via `continue` (lines 325, 340 and
  349) before filling the calibrated tree, so whenever `nmiss > 0` that tree is shorter and the
  CSV's `voxel_x/y/z` columns silently land on the wrong rows. Latent: a normal run has
  `nmiss == 0` (the script prints a warning otherwise).

## Implementation plan

**Approach:** fix the problem where it starts. The simulation writes **exactly one line per
detected neutron**, at the voxel with the largest energy deposit, and that line carries the true
deposit. The analysis then no longer has to guess which lines belong together, so problems 1, 2
and 3 are fixed together, instead of repairing the ±10 ns loop.

Each step is its own commit and is checked before the next one starts.

### Step 0 — Record a baseline

Run `noutascii_reduced.dat` and `isotrop_reduced.dat` on the current code and keep the outputs.
Count lines and detections per detector (Mantle, frontal, rear). This is the reference for every
later comparison.

Lines **per neutron** cannot be counted from today's output: no column links a line to its input
neutron. Counting them needs a temporary scratch build that also prints the neutron each line
belongs to (as was done on 2026-10-05). Alternatively reuse that measurement: on
`isotrop_reduced.dat` (11 352 neutrons, `no_modulesM = 1`, `n_sectors = 2`, ⁷Li recorded), 317
detected neutrons gave 425 lines (+34 %); duplicates were always consecutive, had the same
(module, segment, counter, detector), were at most 6 ns apart, and the alpha and the ⁷Li of one
capture never both reached the gas.

### Step 1 — One neutron per Geant4 event

Today `PrimaryGenerator::GeneratePrimaryVertex` reopens the input file and adds every line as a
vertex of one event. Change it as follows (choices marked *decided* were made on 2026-10-05).

**Reading the file**

- Open the file once, keep it open, and read **one neutron (one data line) per event**.
- A valid line has all 9 values. A shorter line is skipped with a warning. Today's reader does not
  check how many values `sscanf` read, so a short line silently reuses values from the previous
  line — and the committed `noutascii_biosample_r.dat` is cut off partway through its last line
  (8 of 9 columns, no line ending).
- *Decided:* a run **continues where the previous run stopped**. `/run/beamOn 1000` twice
  simulates neutrons 1–1000, then 1001–2000.
- Setting the input file (`/powtex/source/inputFile` or `--input-file`) opens it at the first
  neutron. Proposed: `/powtex/source/inputFile` also rewinds to the first neutron when the path is
  locked by `--input-file` (the lock protects the path, not the reading position), so a macro that
  sets the input file always starts from the first neutron.
- At the end of the file the run stops with a warning. `AbortRun` called from `GeneratePrimaries`
  takes effect only after the event being generated, so calling it when the reader finds the end
  of the file leaves one extra event **without a neutron**. Instead, the generator calls
  `G4RunManager::AbortRun(true)` right after handing out the **last** valid neutron (it knows the
  count, see below), so that neutron's event is completed and no empty event follows. The
  end-of-file branch stays only as a safety net, and `EndOfEventAction` (Step 2) must accept an
  event with no neutron number attached. A later `beamOn` simulates nothing (one empty event and
  a warning) until the file is set again. Starting over from the first line is ruled out: it would
  simulate neutrons twice.
- Add a `RunAction` (`G4UserRunAction`) and register it in `Powtex.cc` next to the existing
  actions: the generator has no end-of-run hook. Its `EndOfRunAction` prints which neutrons were
  simulated ("neutrons 1001–2000 of 11 352"), so an old macro still saying `beamOn 1` cannot
  silently simulate a single neutron, and resets the `/run/beamOn` default (below).
- Move the generator's per-call messages (`PrimaryGenerator.cc:126-128`, `:204-206`: "Using
  primary input file", "Closed the file …", "Total number of primaries …") to where the file is
  set and to the end-of-run report; otherwise they print once per neutron.

**Telling the run how many neutrons there are**

- *Decided:* when the input file is set (`SetInputFilePath` / `SetInputFilePathFromCommandLine`),
  count its valid lines with the same check as the reader and publish the count as a Geant4
  alias, `G4UImanager::GetUIpointer()->SetAlias("nNeutrons <N>")`, which macros can use like any
  alias (e.g. `/control/echo {nNeutrons}`). It is the file's total, not what remains; to simulate
  the rest of the file, use the bare `/run/beamOn` below.
- *Decided:* a bare `/run/beamOn`, with no number, simulates **all remaining neutrons** of the
  input file. Whenever the input file is set and at the end of every run, the generator sets the
  default of Geant4's own `/run/beamOn` parameter to the number of neutrons not yet simulated
  (`G4UImanager::GetUIpointer()->GetTree()->FindPath("/run/beamOn")->GetParameter(0)->SetDefaultValue(n)`).
  Until an input file is set, the default stays Geant4's 1. Not yet tested: that Geant4 uses the
  changed default when the number is omitted — check this first; if it does not, fall back to an
  own command such as `/powtex/run/beamOnAll`. Accepted risk: someone typing a bare
  `/run/beamOn` out of habit to fire one test event now simulates the whole file (114 k neutrons
  with `isotrop.dat`); the guidance of the command and the README should say so.

**Linking each detection to its input neutron**

- *Decided:* the generator attaches the neutron's number in the input file (1-based, counting
  valid data lines) to the event with Geant4's `G4VUserEventInformation`; Step 2 writes it as a
  new column of `myfile_info.txt`. The Geant4 event ID cannot serve: it restarts at 0 in every
  run, while runs now continue through the file.

**Macros**

- Replace `/run/beamOn 1` with a bare `/run/beamOn` (all neutrons) in `run.mac`,
  `run_interactive.mac`, `run_endcap_test.mac`.
- `vis.mac` sets `noutascii_reduced.dat` (100 neutrons) once and runs `/run/beamOn 100` four times,
  once per viewer. After this step the first viewer takes all 100 neutrons and the other three get
  none (and warn). Give each viewer its own neutrons, e.g. `/run/beamOn 25` four times, or set the
  input file again before each `beamOn`.
- *Decided:* the vis macros draw a chosen number of neutrons from a standard file, e.g.
  `isotrop_reduced.dat` with `/run/beamOn 50`, instead of a special small file. Set
  `/vis/scene/endOfEventAction accumulate -1` (keep every event of the run) in
  `trajectories_converted.mac:59` and `vis_qt_single.mac:28`. With their current limits of
  20 / 25, Geant4 keeps only the **first** 20–25 events of the run (`G4Scene.hh`: events are kept
  "up to this maximum number"), so a redraw or export after the run shows only those. Rewrite the comment at
  `trajectories_converted.mac:10-15`. `isotrop_some.dat` is then unused by the vis macros.

**Checks:**

- the number of events equals the number of valid data lines (no extra empty event at the end);
- two consecutive runs cover the file without gaps or repeats, judged from the end-of-run reports
  ("neutrons 1–1000", then "1001–2000"). The neutron-number column cannot serve here: Step 2 adds
  it, and `myfile_info.txt` has lines only for detected neutrons, so its numbers have gaps by
  design;
- `/run/beamOn 100` followed by a bare `/run/beamOn` simulates the first 100 neutrons, then the
  rest of the file, and a further `/run/beamOn` simulates nothing and warns;
- the output matches the Step 0 baseline *statistically*, not line for line, because the tracking
  order changes. The recording code is not touched in this step.

**Why this rather than grouping by parent track ID inside the single event:**

- In one big event, you only know a neutron's fragments are complete by relying on Geant4's
  stacking order, or by holding every group in memory until the run ends.
- Not verified: whether the ⁷Li is a direct child of the neutron under `QGSP_BERT_HP`. If an
  excited ⁷Li decays into a new track, the alpha and the ⁷Li have different parent IDs.
- With one neutron per event the grouping is exact by construction, and it is the standard way to
  use Geant4. It is also what would let a multithreaded run manager share a long run across
  threads later; one huge event cannot be split.

### Step 2 — Sum the deposit per voxel and write the winning voxel

- Add an `EventAction` and register it in `Powtex.cc` next to the existing actions.
- In `SteppingAction`, for every step of an alpha or ⁷Li inside a `GasLayer` voxel, add
  `fStep->GetTotalEnergyDeposit()` to a per-event map **keyed by the voxel's
  `G4VPhysicalVolume*`**. `MakeImprint` creates a separate physical volume for every placed voxel,
  so the pointer is a unique key. Every step counts, not only the boundary-entry step that is
  recorded today.
- At the first step in each voxel, also store what the output line needs: `tof`, `StepNo`,
  position, and the origin tag `dd` (cathode or housing converter).
- In `EndOfEventAction`, take the voxel with the largest summed deposit, decode its name once (the
  existing parsing code in `SteppingAction.cc:94-153` moves there), write one line, and clear the
  map. A neutron whose fragments never reach the gas writes nothing, and neither does an event
  without a neutron number (see Step 1). The line includes the neutron's number in the input file
  (from Step 1) as a new **last** column: `CreatePowtexTree.C` reads the columns by fixed position
  (`row[0..13]`), so it ignores an extra last column and the analysis keeps working on the
  commits between Step 2 and Step 3.
- For the checks below, `EndOfEventAction` also computes the **total** gas deposit of the neutron
  (sum over all its voxels), printed as a summary or written to a temporary column.
- A `G4VSensitiveDetector` is not used: it would have to be attached to ~2 M voxel logical volumes
  and needs its own hits class, and gives nothing extra once events are per neutron.

Proposed answers to the open questions:

- **Both fragments in one voxel (question 4):** sum them. That is what the voxel "records", it is
  the simplest rule, and with this converter geometry it almost never happens.
- **Other columns (question 3):** `tof`, position and `StepNo` are taken where the fragment
  **first enters** the winning voxel (pre-step point). Then correct `README.md:398-400`. The
  README also says `StepNo` counts the *neutron's* interactions, but the code writes the
  fragment's step number; fix that description in the same change.
  Alternative for the position: the entry point lies on the face shared with the neighbouring
  voxel. The deposit-weighted mean position inside the winning voxel (sum of deposit × step
  midpoint, divided by the deposit) is closer to what `README.md:400` describes and to where the
  ionisation happens; it costs one more accumulated vector per voxel.

**Checks:**

- at most one line per neutron;
- no deposit above 1.78 MeV (the largest alpha energy of the ¹⁰B(n,α)⁷Li reaction). This limit
  holds only because the alpha and the ⁷Li of one capture never reach the gas together (measured
  2026-10-05); with both summed in one voxel it would be 2.79 MeV;
- the spectrum of the **total** gas deposit per neutron shows the expected ¹⁰B edges, near
  1.47 MeV (alpha) and 0.84 MeV (⁷Li). The deposit of the winning voxel alone does not: a fragment
  usually spreads its energy over more than one voxel (1.35–1.45 lines per detected neutron
  today), so its spectrum is smeared below the edges;
- on a track like the README example, the voxel with the larger deposit (2385 there, not 2381) is
  the one written.

### Step 3 — Analysis cleanup

- Read the new neutron-number column in `CreatePowtexTree.C` and carry it into `powtex_new`.
- Delete the merge loop `analysis_powtex.C:197-207`. With it go the ±10 ns test (problem 1) and
  the missing-sector key (problem 2); the "merge key" decision above no longer applies.
- For endcap events, build `nindexS`/`nindexC` (`:235-236`) with the same packing as the lookup
  join (`:336-337`), so `nikS`/`nikC` are unambiguous.
- On a lookup miss, fill `powtex_new_cal` with NaN coordinates instead of `continue`
  (`:325`, `:340`, `:349`), still counting `nmiss`. The friend trees in `Extract_branches.C` then
  stay aligned.
- Compare with the Step 0 baseline. Mantle numbers will change, and that is expected.

### Step 4 — Documentation

Update:

- `README.md` (lines 47, 362, 398-400) and `analysis/README.md` (lines 134-135, 327);
- `CLAUDE.md`: the output-file table, and the `SteppingAction` paragraph under "Volume Naming and
  SteppingAction Parsing" ("only records the step when … `fGeomBoundary`");
- `macros/create_images/README.md:25` ("Each macro fires one event");
- the header comments of `isotrop_some.dat` and `isotrop_24.dat` ("PrimaryGenerator reads the
  WHOLE file in ONE event");
- `docs/class_hierarchy_architecture_UML.md` and `docs/simulation_data_flow.md`: the new
  `EventAction` and `RunAction`.

Then delete this document or mark it as done.

### Decisions still needed

Settled: the event structure, limiting deposits to alpha and ⁷Li (see
[Decisions taken](#decisions-taken)) and the run-control details (see
[Step 1](#step-1--one-neutron-per-geant4-event)). Still open:

- whether `/powtex/source/inputFile` rewinds to the first neutron when `--input-file` locks the
  path (proposed in Step 1: yes);
- the answers to questions 3 and 4 proposed in Step 2 (columns at the entry point, or the
  deposit-weighted position; summing alpha and ⁷Li per voxel);
- to be tested first in Step 1: whether Geant4 uses the changed `/run/beamOn` default; if not,
  use an own command.

## What changed in this revision

Every file and line reference in the 2026-08-11 version was re-checked against the working tree on
2026-10-02. No simulation was run; all checks are by reading the code and the git history.

| Statement in the earlier version | Verdict | Change |
|---|---|---|
| Inverted time test, key, `venergy` uses, `:216` gate, README quotes and sample rows | correct | wording only; the test is `≥ 10 ns`, not `> 10 ns` |
| Bug present since "the first commit `6a3d721`" | correct | clarified: first *code* commit; `983b96c` is the empty initial commit |
| `SteppingAction.cc:125-140`, `:159`, `:182` | outdated | commit `8f9fc05` shifted them to `:133-152`, `:171`, `:194` |
| Per-event grouping "selects the detection voxel exactly" because a neutron is captured at most once | **wrong** | the whole input file is one event; replaced by parent-track grouping or one-neutron-per-event |
| `G4VSensitiveDetector` + hits collection is "per-event by construction" | misleading | true, but with one event per run it holds the whole run's hits in memory |
| Position feeds "the uncalibrated `twotheta`/`phi`/`rad` only" | incomplete | through `rad` it also feeds the uncalibrated `lambda` and `d_spacing` |
| "Actual deposit 1.064 MeV (stops here)" for voxel 2385 | overstated | an upper bound: the alpha may end in a wall instead of the gas |
| `nindexS` overlap "only bites at production tiling" | incomplete | any recorded sector ≥ 10 triggers it, including narrow windows |
| Skipped lookup misses at lines 325, 340 | incomplete | line 349 skips too |
| (not in earlier version) | new | recorded `tof`/position are end-of-first-step values, while the energy is the entry value |
| (not in earlier version) | new | [Implementation plan](#implementation-plan) added |

### Review of 2026-11-04

The plan was re-checked against the code, the macros, the input files and the Geant4 11.4.2
headers. No simulation was run. Problems 1–3, the two smaller findings and the event-structure
analysis were confirmed. The Geant4 calls the plan relies on exist (`G4UIparameter::SetDefaultValue(G4int)`,
`G4UImanager::GetTree`, `G4UIcommandTree::FindPath`, `SetAlias`, `AbortRun(softAbort)`), and no
gas voxel is a replica, parameterised or divided volume, so the physical-volume pointer is a unique key.

| Statement in the 2026-10-02 version | Verdict | Change |
|---|---|---|
| `Powtex.cc:232-237` registers the actions; read loop at `PrimaryGenerator.cc:130` | outdated | `:239-244`; `:131` |
| Summary, open questions 1–2 and the merge-key decision | stale | marked decided or superseded |
| "Decisions still needed: none" | wrong | open items listed |
| Step 0 counts lines per neutron | not possible | needs a scratch build; 2026-10-05 numbers added |
| End of file: `AbortRun(true)` "finishes the current event" | incomplete | leaves an empty event; abort after the last neutron instead |
| End-of-run report and `beamOn` default reset | gap | needs a new `RunAction` |
| Macro list | incomplete | `vis.mac` (four `beamOn 100` on a 100-neutron file) added |
| Keep limits 20 / 25 "draw only the last" neutrons | wrong | Geant4 keeps the **first** 20–25 |
| Step 1 checks gaps with the neutron-number column | not possible | column comes in Step 2 and has gaps by design; use the run reports |
| Step 2 checks the ¹⁰B edges on the winning-voxel deposit | wrong quantity | check the total gas deposit per neutron |
| Step 4 document list | incomplete | five more places added |
| (not in earlier version) | new | neutron number as last column; per-event generator messages moved; deposit-weighted position as alternative; risk of a bare `/run/beamOn` |
