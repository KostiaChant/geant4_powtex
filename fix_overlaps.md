# SUMO Endcap Volume Overlap Fix — Working Notes

*Branch: `implement-endcap`*  
*Source of truth for overlap census: `geometry/sumo/verify/endcap_comparison_notes.md` §14*

---

## 1. Initial Problem — Four Overlap Types

After Step 7 removed the `max_side_half` clamp and switched gas voxels to the full
bilinear `StripArc(S,a)` width, `/geometry/test/run` (via `macros/check_endcap_overlaps.mac`)
reported four distinct overlap classes. All measurements were made with `n_sectors=1`,
`enable_mantel=false`, frontal endcap only.

### 1.1 Type 1 — Intra-cassette wire–wire (§14.1), ~0.4 µm

Adjacent wire voxels within the same cassette overlap by 0.40–0.43 µm. Pure numerical
artifact: the `G4Trap` tilt (`pTheta`/`pPhi`) means adjacent tilted faces don't mate
exactly because `GasHeight(S)` varies along z while `dy1`/`dy2` are fixed per-face.

| Module | pairs | depth |
|--------|-------|-------|
| SUMO1  | 745   | 0.40–0.41 µm |
| SUMO2  | 1024  | 0.40–0.40 µm |
| SUMO3  | 1280  | 0.43 µm |
| SUMO4  | 1792  | 0.42–0.43 µm |
| SUMO5  | 2304  | 0.42–0.43 µm |

### 1.2 Type 2 — Inter-cassette gas–gas (§14.2), 0–0.87 mm

Gas voxels on the outer (C1/C0) faces of adjacent cassettes interpenetrate because the
full-width `StripArc(S,a)/2` exceeds the cassette pitch divided by 2.

| Module | pairs | min depth | max depth |
|--------|-------|-----------|-----------|
| SUMO1  | 256   | 498 µm    | 757 µm |
| SUMO2  | 512   | 0 µm      | 695 µm |
| SUMO5  | 1792  | 40 µm     | 857 µm |

### 1.3 Type 3 — Haube/converter vs neighbour gas (§14.3), 0.75–3.1 mm

The Al haube shell of cassette k+1 overlaps with the gas voxels of cassette k. This is
the dominant structural overlap, visible in the GUI. Root cause: before Step 7 `HalfSide()`
returned `cathode_half_ + StripArc(S_face, n_wires-1)` — i.e. always sized to the
**widest wire** at every point. With the G4Trd haube (linear taper), this made the haube
max-wire-wide everywhere, overflowing by up to `(n_wires−1) × arc_ba ≈ 4.7 mm` for SUMO1.

| Module | depth range |
|--------|-------------|
| SUMO1  | 745–747 µm |
| SUMO2  | 2809–3085 µm |
| SUMO3  | 1997–3085 µm |
| SUMO4  | 2304–2453 µm |
| SUMO5  | 1963–2045 µm |

### 1.4 Type §14.6 — Intra-cassette cathode vs gas, 5–30 µm

The `G4Trd` cathode substrate and converter cathode (flat-sided) meet the tilted `G4Trap`
gas voxels at `x = ±cathode_half`. The Trap tilt (`pTheta`) pushes vertices across the
flat Trd boundary by up to ~30 µm.

---

## 2. Root Causes

The cassette has a **doubly-trapezoidal** gas volume:

- `GasHeight(S) = gh0 + slope×S` — wire (y) extent tapers linearly with strip index
- `StripArc(S,a) = b0 + bS×S + ba×a + bSa×S×a` — side (x) extent is **bilinear** in both
  strip *and* wire index (the `arc_bSa` cross-term is key)

Before the fix:
- Gas voxels were clamped to `side_step/2 − cathode_half_`, making them 26–55% too narrow
- The haube used `G4Trd` which can only taper x along z (not along y), so it was always
  sized to the max-wire x width at every y position
- The gas center x was constant (`±side_step/2`) instead of tracking `cathode_half_ + StripArc/2`

These three combined to produce all four overlap types after Step 7 corrected them.

---

## 3. Fixes Applied

### 3.1 Gas voxel margins — `src/endcap/SumoVoxelGrid.cc` (DONE)

Two margin fields added to `SumoConfig` in `include/DetectorConfig.hh`:

```cpp
G4double gas_side_margin = 0.5 * mm;   // symmetric x half-width reduction
G4double gas_wire_margin = 0.005 * mm; // symmetric y half-height reduction
```

In `SumoVoxelGrid::Build()`, applied to every voxel half-extent:

```cpp
const G4double dy1 = GasHeight(S - 0.5) / 2 - gas_wire_margin_;
const G4double dy2 = GasHeight(S + 0.5) / 2 - gas_wire_margin_;
const G4double dx1 = StripArc(S - 0.5, a) / 2.0 - gas_side_margin_;
const G4double dx2 = StripArc(S + 0.5, a) / 2.0 - gas_side_margin_;
```

`Center()` is **unchanged** — the voxel centre is unaffected, so the lookup-table records
remain byte-for-byte identical.

- `gas_wire_margin = 0.005 mm` opens a 5 µm gap between adjacent wire voxels → eliminates
  Type 1 (~0.4 µm artifacts become sub-nm).
- `gas_side_margin = 0.5 mm` retracts each gas outer face by 0.5 mm → opens ~1 mm
  total clearance between adjacent cassettes' gas → eliminates Type 2.
- The same 0.5 mm also retracts the gas from the cathode, pulling `dx` back from
  `cathode_half` → eliminates §14.6 cathode–gas overlaps (0.5 mm >> 30 µm).

### 3.2 Bilinear haube via G4GenericTrap — `src/endcap/EndcapDetectorBuilder.cc` (DONE)

**Replaced three `G4Trd` solids** (haubeOuter, convOuter, cavity) with **`G4GenericTrap`**
solids whose x half-width tapers bilinearly in both z (strip) and y (wire). This is
required because `arc_bSa ≠ 0` — the x-gradient-per-unit-y changes along z, violating
`G4Trap`'s planarity requirement.

The four bilinear corners are computed from `HalfSideAt(S_face, a)`:

```cpp
const G4double G_n_lo = grid.HalfSideAt(-0.5,               0            ) - m;
const G4double G_n_hi = grid.HalfSideAt(-0.5,               grid.NWires()) - m;
const G4double G_f_lo = grid.HalfSideAt(grid.NStrips()-0.5, 0            ) - m;
const G4double G_f_hi = grid.HalfSideAt(grid.NStrips()-0.5, grid.NWires()) - m;
```

Where `HalfSideAt(S_face, a) = cathode_half_ + StripArc(S_face, a)` (added to
`include/endcap/SumoVoxelGrid.hh`).

Using `a=0` and `a=NWires()` (not `a=-0.5` / `a=NWires()-0.5`) as the envelope corners
ensures the cavity x equals the gas outer face at every inter-wire boundary.

The B4C and Al shells are sized by adding `Bthick` then `Althick` to the corner x values,
with `cos_gy` correction for the y taper walls:

```cpp
const G4double theta_y = std::atan((Gy2 - Gy1) / 2.0 / Gz);
const G4double cos_gy  = std::cos(theta_y);

// B4C layer corners:
By1    = Gy1 + Bthick / cos_gy;   Bx_n_lo = Gx_n_lo + Bthick;  ...
// Al layer corners:
Aly1   = By1 + Althick / cos_gy;  Alx_n_lo = Bx_n_lo + Althick; ...
```

The haube is built as three nested `G4GenericTrap` solids:

```
haubeShell   = haubeOuter  − convOuter          (named "Haube E")
convShellRaw = convOuter   − cavity
convShell    = convShellRaw − centralCut         (named "Converter Haube E")
```

The central cathode `G4Trd` solids and the `G4Box` centralCut are unchanged.

**This change eliminates Type 3** (haube vs neighbour gas) by making the haube track
the bilinear gas fan instead of the max-wire width at every y position.

### 3.3 `haube_clr` parameter — motivation and problem

**Critical dimension:** `Bthick = 1.1 µm = 0.0011 mm` (not 0.13 mm as initially assumed).
The B4C converter on the haube is extremely thin.

Without any extra clearance, the cavity inner face is exactly at `G = HalfSideAt - m`.
The actual gas outer face at a given `(S, a)` position (not the corner) is also at
approximately `HalfSideAt(S, a) - m`. At the corners these are identical; at interior
positions the G4GenericTrap bilinearly interpolates between corners, which gives a
slightly different x value than the gas voxel at that (S, a) position.

The gap between gas outer face and cavity inner face is approximately:

```
gap_x ≈ StripArc(S_face, a_corner) − StripArc(S, a)
```

where `(S_face, a_corner)` is the nearest GenericTrap corner. For interior (S, a) this
gap is a few tens of µm — smaller than G4GenericTrap's tessellation boundary error
(~18 µm at corners). As a result, without extra clearance, the gas corner points appear
**inside** the haube shell (inside `haubeShell = haubeOuter − convOuter`), triggering
spurious intra-cassette overlaps.

**The fix:** add `haube_clr` to all four bilinear corners, expanding the cavity (and B/Al
solids uniformly):

```cpp
const G4double haube_clr = 0.020 * mm;  // (currently being tuned)

const G4double Gx_n_lo = G_n_lo + haube_clr;
const G4double Gx_n_hi = G_n_hi + haube_clr;
// ... etc.
```

This keeps the cavity slightly larger than the gas at every interior point, preventing
tessellation artifacts from appearing inside the haube shell.

---

## 4. Current State — Unresolved Overlaps

### 4.1 What `haube_clr` changes and why it's hard to tune

When `haube_clr` increases:
- All four Gx corners grow → cavity grows → convOuter (Bx) grows → haubeOuter (Alx) grows
- The haubeOuter outer face grows by exactly `haube_clr`
- Intra-cassette tessellation artifacts → cleared by pulling gas inside cavity
- **Side effect:** haubeOuter outer face intrudes further into adjacent cassette space

When `haube_clr` decreases:
- Haubeoutr outer face shrinks → less inter-cassette intrusion
- **Side effect:** gas corner positions become too close to cavity face → tessellation
  artifacts at haube–gas boundary reappear (gas appears "inside" haube shell)

The inter-cassette direction for SUMO5 cassettes is the **cassette-local x direction**.
Adjacent SUMO5 cassettes (e.g. k=6 and k=7) are separated by ~18.7 mm in local x, while
the haube extends ~11.5 mm on each side. The clearance from one haube outer face to the
nearest gas of the adjacent cassette is determined by gas_side_margin and the haube_clr.

### 4.2 Result with `haube_clr = 0.030 mm`

- SUMO1–SUMO4: all intra-cassette overlaps at sub-nm (floating-point only). ✓
- SUMO5 impr_1 S00, all wires: sub-nm (floating-point precision). ✓
- SUMO5 impr_8 S15 W06 C1 vs **impr_7 Haube**: **29.9 µm, 196 cases** ✗ (inter-cassette)
- SUMO5 impr_8 S15 W06 C0 vs **own Haube**: 1.49 µm, 2 cases ✗ (intra-cassette)
- SUMO5 impr_8 Haube vs impr_7 Gas S00 W12 C0: small inter-cassette ✗
- Various SUMO5 impr_8 S14–S15, high wires: mix of intra and inter-cassette sub-µm ✗

The 29.9 µm inter-cassette overlap at S15 is the dominant real failure. It occurs because:
- SUMO5 has positive `arc_bS = +0.124 mm/strip` → gas widens significantly from S=0 (narrow)
  to S=15 (wide): ΔStripArc ≈ +1.86 mm over 15 strips.
- The haube corner `G_f_hi = HalfSideAt(15.5, NWires) − m` is sized to S=15.5 (wider than
  S=15), which tracks the gas growth correctly in theory.
- But `haube_clr = 0.030` adds 30 µm outward at every corner, making the haubeOuter 0.030 mm
  larger than G + Bthick + Althick. At S=15 the haube is already close to the adjacent
  cassette, and the extra 30 µm causes it to enter the neighbour's gas.

### 4.3 Result with `haube_clr = 0.020 mm` (current state, as of last run)

**Worse overall** — the SUMO5 intra-cassette overlaps explode to every (S, W) pair:

- SUMO5 impr_8, ALL strips (S00–S15), ALL wires (W00–W15), BOTH sides: overlapping with
  own Haube or with impr_7 Haube.
- SUMO5 impr_7 Haube vs impr_8 Gas (inter-cassette): also present.

This is the opposite of what was expected. Investigation indicates the intra-cassette
overlaps at SUMO5 are NOT pure x-direction tessellation artifacts but likely also involve
a **y-direction gap issue**: the gas voxel top face (a=NWires-1, high wire) at the far strip
(S=15) almost exactly touches the cavity top face (`Gy2 = EnvelopeHalfY(NStrips-0.5)`).
The computed gap is ~3 µm, less than the ~18 µm G4GenericTrap tessellation error in y.
`haube_clr` only expands the x corners; `Gy1` and `Gy2` are unchanged.

---

## 5. Key Numeric Values (SUMO5)

```
arc_bS = +0.123933 mm/strip
arc_ba = +0.088211 mm/wire
arc_bSa = +0.001951 mm/(strip·wire)
strip_step = 20.254 mm
n_strips = 16, n_wires = 16
Bthick = 0.0011 mm (1.1 µm)
Althick = 0.3 mm
gas_side_margin = 0.5 mm

Gz (half-length in z) = 16 × 20.254 / 2 = 162.03 mm
Gy1 (near y half-height) = 16 × GasHeight(-0.5) / 2 = 16 × 7.686 / 2 = 61.49 mm
Gy2 (far  y half-height) = 16 × GasHeight(15.5) / 2 = 16 × 10.452 / 2 = 83.61 mm

Gas S=15 a=15 outer face (x): cathode_half_ + StripArc(15,15) - gas_side_margin
  = 0.1511 + 11.397 - 0.5 = 11.048 mm

Cavity corner G_f_hi (S_face=15.5, a=16):
  = cathode_half_ + StripArc(15.5, 16) - m = 0.1511 + 11.592 - 0.5 = 11.243 mm

Gap at that corner (before haube_clr): 11.243 - 11.048 = 0.195 mm (large, fine)

Gas top at S=15, a=15 far-z face (including G4Trap tilt):
  y_center = 7.5 × GasHeight(15) = 77.74 mm
  y_tilt_shift = pDz × tan(pTheta) = 10.077 × 0.0641 = +0.646 mm
  dy2 = GasHeight(15.5)/2 - gas_wire_margin = 5.221 mm
  y_top = 77.74 + 0.646 + 5.221 = 83.607 mm

Cavity top at same z:
  EnvelopeHalfY(15.5) = 83.61 mm → interpolated at z=161.99 mm → 83.607 mm

y-direction gap: 83.607 - 83.607 = ~0 µm   ← EXACT COINCIDENCE, causes tessellation overlap
```

---

## 6. Open Issue — y-Direction Gap

The fundamental remaining problem is that `EnvelopeHalfY(S_face)` is sized to exactly
enclose all wire voxel centers at `S_face`, and the gas voxel top at `(S=15, a=15)` at the
far-z face of the cassette **exactly equals** the cavity top face at that z position.
`gas_wire_margin = 0.005 mm` creates a 5 µm gap between adjacent wire voxels but only
indirectly creates a ~3 µm gap between the gas top and the cavity top — less than the
G4GenericTrap tessellation error.

`haube_clr` cannot fix this because it only expands the x corners of the GenericTrap
vertices; the y faces (`Gy1`, `Gy2`) are unchanged.

**Possible fix A (haube_clr_y):** Add a small `haube_clr_y` to expand `Gy1`/`Gy2` by
~25 µm. The haube would be slightly taller. Cassettes in the same sector are adjacent in
the **x** direction (not y), so expanding y should not cause inter-cassette overlaps.

**Possible fix B (increase gas_wire_margin):** Increasing `gas_wire_margin` from 0.005 mm
to e.g. 0.015 mm would make the gas voxel top 10 µm shorter and create a larger y gap
(~13 µm with the current EnvelopeHalfY formula). Still marginal vs 18 µm tessellation.

**Possible fix C (expand EnvelopeHalfY):** Add an explicit `haube_clr_y` to
`EnvelopeHalfY()` by modifying `SumoVoxelGrid.hh` to return `n_wires * GasHeight(S_face) / 2
+ haube_clr_y`. This directly controls the y clearance independent of x.

The cleanest path appears to be fix C combined with a properly tuned `haube_clr` for x.

---

## 7. Files Modified

| File | Change |
|------|--------|
| `include/DetectorConfig.hh` | Added `gas_side_margin`, `gas_wire_margin` to `SumoConfig` |
| `include/endcap/SumoVoxelGrid.hh` | `HalfSide()` → `HalfSideAt(S_face, a)`; added `gas_side_margin_`, `gas_wire_margin_` private members |
| `src/endcap/SumoVoxelGrid.cc` | `Build()` applies margins to `dx1`/`dx2`/`dy1`/`dy2`; `Center()` unchanged |
| `src/endcap/EndcapDetectorBuilder.cc` | **Final (2026-06-23, §13):** `G4GenericTrap` shells hugging the bilinear gas fan, **`haube_clr` removed** (corners `HalfSideAt(S_face,{0,NWires})−margin`). Step B's planar `G4Trd` was a dead end (1.4–5 mm overhang); the fan-hug cuts inter gas↔haube 20×. Cathode G4Trds, placement loop, `Center()`, names unchanged. |
| `include/DetectorConfig.hh` | **Final (§13):** `gas_side_margin` 0.5 → **0.60 mm** — minimum that eliminates all gas-involved inter-cassette overlaps with the fan-hug haube (~2–2.8 % active-gas cost) |

---

## 8. Verification Procedure

```bash
mamba activate cxx_geant4
# Set n_sectors=1 in DetectorConfig.hh for speed
./scripts/compile_Powtex_cmake.sh
./Powtex macros/check_endcap_overlaps.mac 2>&1 | grep "Overlap is detected" | wc -l
```

Target: **zero** lines of "Overlap is detected" output.

Progression:
1. n_sectors=1, intra-module clean → zero
2. n_sectors=3, inter-sector check → zero
3. n_sectors=24, enable_mantel=true, both endcaps → zero (production config)
4. Reduced physics run → confirm LUT unchanged and endcap hits recorded

---

## 9. Path to Completion — Mantel-style planar carve-out (2026-06-18 review)

A design review concluded that §3.2–§4's `G4GenericTrap` + `haube_clr` approach is the wrong
battle. The remaining overlaps in §4 are almost entirely `G4GenericTrap` **tessellation** noise
(~18 µm triangulation error ≫ the 1.1 µm `Bthick`), not real geometry — and chasing them with a
`haube_clr` fudge fights a problem the Mantel design simply does not have. This section supersedes
the open issues in §4 and §6.

### 9.0 Reframed objective and acceptance criterion

**Build a physically *real*, buildable endcap, and accept overlaps that are no more numerous and
no deeper than the Mantel's own** under the same `/geometry/test/run`. (This replaces §8's literal
"target: zero", which is unattainable for tilted-`G4Trap` voxels and is not the Mantel's own state
either.) The Mantel uses the same tilted `G4Trap` voxels but a clean nested-`G4Trd` boolean
carve-out (`MantelDetectorBuilder.cc:182–199`, Trd1⊃Trd2⊃Trd3) and designed mm-scale clearances;
it is the reference. **Its overlap census has never been measured — measuring it is the literal
spec for "done" (Step A).**

Two facts that reframe the work:
- **Placement is already good.** §13 cut the world-centre residual to 0.29–0.59 mm median, and a
  0.5 mm `gas_side_margin` already exists. The §14 census *predates* those margins, so it overstates
  the live overlaps.
- **`POWTEXsumo.xml` has gas pixels but no Al/B walls**, so adjacent cassettes' gas abuts with
  ~zero gap. A buildable cassette must seat its gas slightly inside the pitch so the real walls fit;
  the existing 0.5 mm margin **is** that physical wall room, not a fudge.

### 9.1 Decisions (confirmed with the project owner)

1. **Acceptance = ≤ Mantel** (count and depth), not floating-point zero.
2. **Replace** the GenericTrap + `haube_clr` shells with a **mantel-style planar boolean
   carve-out**; abandon `haube_clr` / `haube_clr_y` entirely (this is the "full mirror" originally
   agreed in `fixes_plan.md`, finally realised).
3. **Keep analytic voxel centres** in `SumoVoxelGrid::Center()` (like `JalousieVoxelGrid`) — *no*
   per-voxel XML extraction — and **keep the per-cassette `(R,t)` placement matrices**.
4. **Keep the existing ~0.5 mm `gas_side_margin`** as the physical wall + clearance; **do not
   inflate it**. Preserve active volume; achieve "real" by construction, not by shrinking gas.

### 9.2 Why the planar carve-out resolves it

Mirror `MantelDetectorBuilder.cc:40–199` per SUMO module type — from the analytic gas envelope,
build three **planar** nested solids and subtract:

- Gas-envelope `G4Trd`: half-x at near/far **strip face** = `cathode_half + StripArc(S_face,
  NWires)` (widest-wire bound → linear in `S_face`, hence planar); half-y = `EnvelopeHalfY(S_face)`;
  half-z = `EnvelopeHalfZ()`. (All three accessors already exist in `SumoVoxelGrid.hh`.)
- `convOuter = gasEnv + Bthick` and `haubeOuter = convOuter + Althick`, with the `/cos(theta_x)`,
  `/cos(theta_y)` taper corrections used by the Mantel.
- `Haube = haubeOuter − convOuter`; `Converter = convOuter − gasEnv − centralCut`. The gas region
  is carved out of both shells.

Consequences:
- **Type 3 intra (haube vs own gas) and §14.6 (cathode vs gas) become impossible by construction.**
- **Planar `G4Trd` faces are exact** → the ~18 µm `G4GenericTrap` tessellation error vanishes,
  taking `haube_clr`, the §6 y-gap "exact coincidence", and the 29.9 µm artifacts with it.
- A **straight-walled haube is more physically real** than a bilinearly-twisted one. The only
  trade-off is that the wire-direction wall is widest-wire-wide everywhere (a real flat plate) —
  this can only *worsen inter-cassette* fit, which is measured in Step E with a gated contingency.
- The un-touched analytic voxels sit strictly inside the envelope at every interior `(S,a)`:
  envelope x uses `StripArc(S_face, NWires)`, voxel outer face uses `StripArc(S, NWires−1) − margin`
  — strictly smaller since `ba, bSa, margin > 0`. Same containment in y and z.

### 9.3 Steps to finish

**Step A — Measure the Mantel overlap baseline (the spec). ✓ DONE 2026-06-19.** See §10.

**Step B — Replace the shells with a planar mantel-style carve-out. ✓ DONE 2026-06-23.** See §11.
In `src/endcap/EndcapDetectorBuilder.cc`: deleted the `haubeOuter/convOuter/cavity` `G4GenericTrap`,
all `haube_clr*`, and the bilinear-corner block. Built nested `G4Trd` (gas→B→Al) per module type
with the `/cos(theta)` corrections, mirroring `MantelDetectorBuilder.cc:40–199`; form `Haube =
Al−B`, `Converter = B−gasEnv−centralCut`. Kept the central cathode `G4Trd`s and the placement loop
unchanged. Preserved the `"Converter Cathode"` / `"Converter Haube"` / `GasLayer_<tag>` name
prefixes (parsed by `SteppingAction`).

**Step C — Leave the voxel model and placement alone.** No change to `SumoVoxelGrid::Center()`,
`placement[]`, or the margins. Code-review that the (un-margined, widest-wire) envelope strictly
contains the margin-inset voxels.

**Step D — Verify intra-cassette ≤ Mantel** (`n_sectors=1`, frontal only). Expect only Mantel-level
sub-µm artifacts, zero mm-scale, zero `haube_clr`-class overlaps. Compare to Step A.

**Step E — Verify inter-cassette ≤ Mantel** (`n_sectors=3`, then full `n_sectors=24` +
`enable_mantel=true` + both endcaps). **Gated contingency:** only if an inter-cassette overlap
exceeds the Step A baseline, taper the haube in the wire direction as far as needed and re-measure.
Do not pre-emptively taper.

**Step F — Restore production config; confirm LUT + physics unchanged.** Restore `n_sectors=24`,
`enable_mantel=true`. Confirm `SumoLookupTablePowtex.txt` byte-identical (centres untouched) and a
reduced physics run records endcap hits with correct `ss_no` 8/9. Update §7 and mark resolved.

---

## 10. Step A Result — Mantel overlap baseline

*Measured 2026-06-19. Full census in `geometry/sumo/verify/endcap_comparison_notes.md` §15.*

**Method:** `macros/check_mantel_overlaps.mac` (new, bare `/geometry/test/run`); `enable_mantel=true`,
endcaps off. Census A: `no_modulesM=1` (8 segments, intra-module). Census B: `no_modulesM=2`
(inter-module confirmed), extrapolated to 29. Both runs completed 2026-06-19.

### Census A bar — Step D comparison target (`n_sectors=1` endcap vs 1-module Mantel)

| Metric | Value |
|---|---|
| **Total overlap reports** | **16** |
| **Max depth** | **60.59 µm** (Shielding → adjacent Substrate Haube) |
| Gas-voxel overlap reports | **0** (all GasLayer_* volumes clean) |
| Overlap types | Substrate Haube ↔ Substrate Haube (58.1–60.2 µm); Shielding → Shielding/Haube (39.1–40.6 µm) |
| Affected volumes | Adjacent segment pairs within the single module |

### Census B bar — Step E comparison target (`no_modulesM=2` confirmed, extrapolated to 29)

| Metric | Value |
|---|---|
| **Total overlap reports (2 modules, confirmed)** | **32** (16 per module, inter-module confirmed) |
| **Total overlap reports (29 modules, extrapolated)** | **464** (29 × 16; 16-per-module pattern confirmed) |
| **Max depth** | **60.68 µm** (inter-module: Shielding of last seg → Haube of adjacent first seg) |
| Gas-voxel overlap reports | **0** |
| Inter-module confirmation | impr_18 (module 2 last) → impr_2 (module 1 first): 59.72 µm Haube, 60.68 µm Shield→Haube |

### Acceptance criterion for Steps D–F

A post-Step-B endcap build **passes** if:
- `n_sectors=1`: structural overlap count ≤ 16, max depth ≤ 61 µm, zero gas-voxel overlaps.
- `n_sectors=24` + `enable_mantel=true`: structural count ≤ ~464, max depth ≤ 61 µm, zero gas-voxel overlaps.
- Sub-µm G4Trap wire–wire artefacts (§14.1, ~0.4 µm Type 1) are **not counted** against
  the structural criterion — they are an architectural feature of the SUMO cassette geometry.

### Config end-state (left for Step B)

`DetectorConfig.hh` left with `enable_mantel=true`, `enable_frontal_endcap=false`,
`enable_rear_endcap=false`, `no_modulesM=29`; `n_sectors=1` (endcap-only field, irrelevant here).

---

## 11. Step B Result — planar carve-out implemented

*Done 2026-06-23. Code change + clean compile only; overlap-macro verification (Steps D–F) deferred.*

`src/endcap/EndcapDetectorBuilder.cc`:

- **Removed** the three `G4GenericTrap` solids (`haubeOuter`/`convOuter`/`cavity`), the
  `haube_clr` constant, the four bilinear `G_*`/`Gx_*` corner sets, and the per-corner
  `Bx_*`/`Alx_*` lists. Dropped the now-unused `#include "G4GenericTrap.hh"` and
  `#include "G4TwoVector.hh"`.
- **Added** scalar near/far gas-envelope x half-widths sized to the widest wire and *without*
  `gas_side_margin` (the voxels carry it):
  `Gx1 = HalfSideAt(-0.5, NWires)`, `Gx2 = HalfSideAt(NStrips-0.5, NWires)`.
  Containment is exact: `StripArc` is linear in `S`, so the planar `G4Trd` x-face *is* the
  widest-wire bound; every margin-inset voxel (`a ≤ 15`) lies strictly under it. Same in y/z.
- **Built** nested planar `G4Trd` shells gas→B→Al with both taper corrections
  (`theta_x` from `Gx1/Gx2`, `theta_y` from `Gy1/Gy2`; `Bx = Gx + Bthick/cos_gx`,
  `By = Gy + Bthick/cos_gy`, `Bz = Gz + Bthick`, then the same chain for Al). Topology kept:
  `Haube E = haubeOuter − convOuter`; `Converter Haube E = (convOuter − gasEnv) − centralCut`
  (`cavity` renamed `gasEnv`).
- **Unchanged:** central cathode `G4Trd`s and their placements, `lvHaube`/`lvHaubeConv` creation,
  the cassette/sector placement loop, the lookup-table records (`grid.Center()` untouched), and all
  `SteppingAction`-parsed name prefixes.

**Build:** `./scripts/compile_Powtex_cmake.sh` → clean compile, `Powtex` binary produced; no
unused-variable or missing-symbol errors. `DetectorConfig.hh` unchanged (still §10 end-state).

**Next:** Steps D–F (intra-cassette, inter-cassette, full-config overlap verification against the §10
Mantel baseline) remain pending. §3.2/§3.3/§4/§6 are historical (the `G4GenericTrap` + `haube_clr`
approach, superseded by §9 and now realised in this step).

---

## 12. Step D/E Result — endcap overlap census (measure-first diagnosis)

*Measured 2026-06-23, post-Step-B. `macros/check_endcap_overlaps.mac` (`enable_frontal_endcap=true`,
`enable_mantel=false`). Owner saw overlaps in the GUI and asked to classify haube-vs-gas before any
geometry change. Goal: cassettes **physically separate as in the real detector**, **trapezoid shape**.*

### Geometry framing (SUMO5, worst case)

Cassettes stack along cassette-local *x* (blade normal) at **18.93 mm pitch → 9.47 mm half-pitch**.
The Step-B planar `G4Trd` haube fixes its *x* half-width to the **widest wire** at every wire row
(~12.05 mm incl. walls), but the gas fans from ~7.4 mm (low wire) to ~11.05 mm (far/high wire, after
the 0.5 mm margin). So the haube is a flat slab that overhangs the gas — and the neighbour — by up to
~2.6 mm. The active gas itself only reaches ~11.05 mm; whether that overflowed the half-pitch in 3-D
was the open question.

### Step C — containment (no-op review). ✓

Un-margined widest-wire envelope strictly contains every margin-inset voxel, all 5 module types:
min clearance x ≥ 0.63 mm, y ≥ 0.49 mm, z = 0.05 mm. No intra-cassette structural overlap by
construction.

### Census results

| Config | Total reports | **Gas ↔ Gas** | Dominant category | Max depth |
|---|---|---|---|---|
| Step D `n_sectors=1` | 9 286 | **0** | inter Gas ↔ neighbour Haube (9 257) | 2 917 µm |
| Step E `n_sectors=3` | 27 916 | **0** | inter Gas ↔ neighbour Haube (27 823) | 3 104 µm |

Full Step E breakdown (all inter-cassette): Gas↔Haube 27 823 (≤3 039 µm); ConvHaube↔Gas 65
(≤3 104 µm); Cathode/ConvCathode↔Haube 18 (≤158 µm); Haube↔Haube 6 (≤155 µm, sector-boundary only);
ConvHaube↔Haube 4. Count scales with cassette count (M5 worst).

### Verdict — clean-win path available

- **Zero gas–gas overlaps** at both scales → the gas voxel model and the XML `placement[]` are
  mutually consistent; the **active volume does not self-overlap**. The deeper "shrink the gas" fear
  (§9.2 item 2) is **not realised** — the 1-D projection overstated it (tilted/fanned neighbours).
- **Every overlap is the haube flat-plate punching into a neighbour's gas** (≈ the ~2.6 mm estimate;
  the plate does not taper in the wire direction, so the fan/tilt does not save it). A few ~155 µm
  haube↔haube contacts appear only at sector boundaries.
- ⇒ **Fixable by tapering the haube to hug the gas fan, with full active volume retained** — no
  `gas_side_margin` increase, no placement change. This matches the owner's goal (separate +
  trapezoid).

### Recommended fix (deferred to next session)

Rebuild the haube/converter shells in `EndcapDetectorBuilder.cc` as planar **`G4Trap`** (general
trapezoid, exact faces — *not* `G4GenericTrap`) that **tapers in the wire direction too**, following
`HalfSideAt(S_face, a_row)` at the low/high wire edges, **dropping the negligible `arc_bSa`
cross-term** (≈0.002 mm/strip·wire) so the four side faces stay planar. Keep `gas→B→Al` nesting,
`/cos(theta)` corrections, the `Haube = Al−B` / `Converter = B−gasEnv−centralCut` topology, the
central cathodes, `placement[]`, `Center()`, and all `SteppingAction` name prefixes. Re-run Step D/E;
expect inter-cassette overlaps to collapse toward the §10 Mantel baseline (≤61 µm structural, zero
gas-voxel). Then Step F production verification (`n_sectors=24` + `enable_mantel=true`, LUT
byte-identical, reduced physics run).

### Config end-state

Restored to the pre-session state: `n_sectors=1`, `enable_frontal_endcap=true`, `enable_mantel=false`,
`enable_rear_endcap=false`; recompiled so the binary matches.

---

## 13. Fan-hugging G4GenericTrap prototype — measured (2026-06-23)

The §12 "planar `G4Trap`" recommendation was **disproven analytically**: a solid hugging the bilinear
fan tapers x-with-wire *and* wire-extent-with-strip, so its side faces are non-planar (triple product
`= −64·arc_ba·dz·(dy2−dy1) ≠ 0`); dropping `arc_bSa` alone does not fix it. A planar `G4Trap` (drop
`arc_bSa`, flatten wire-extent) would leave a 125–442 µm residual (the dropped cross-term), failing
≤61 µm for SUMO1–3. Only `G4GenericTrap` captures the full bilinear. Owner chose to prototype it.

**Prototype:** `EndcapDetectorBuilder.cc` shells rebuilt as `G4GenericTrap` hugging the fan
(corners `HalfSideAt(S_face, {0,NWires}) − margin`, placed at the `y=∓Gy` extremes → built-in
~`arc_ba`/2 staircase clearance), **`haube_clr` removed**. Central cathodes, placement, names, voxel
model unchanged.

### Census (per-module max gas-involved depth; gas↔gas = 0 in every case)

| Variant | inter gas↔haube | intra gas↔haube | inter haube↔haube | active-vol cost |
|---|---|---|---|---|
| Step-B `G4Trd` (flat plate) | **2917 µm** | 0 (over-contained) | — | 0 |
| `G4GenericTrap`, margin 0.50 | **≤148 µm** (SUMO5) | ≤38 µm (tessellation) | ≤154 µm (sector bdy) | 0 |
| **`G4GenericTrap`, margin 0.65** | **0 (eliminated)** | ≤38 µm (tessellation) | **6 cases ≤139 µm** | ~3–4 % |

(n_sectors=1 and 3 both measured; pattern scales ~×3 with no new failure modes.)

### Findings

- The fan-hug cuts the inter gas↔haube overhang **20×** (2917 → 148 µm) at zero volume cost.
- The **intra gas↔own-haube ≤38 µm** is a `G4GenericTrap` triangulation artifact — the gas voxel
  sits inside the *smooth* cavity; only the tessellated surface nicks its corner. Under 61 µm.
- A **+0.15 mm `gas_side_margin` (0.50→0.65)** pulls every haube inward and **eliminates all
  gas-involved inter overlaps** — the active gas of each cassette is then physically clear of every
  neighbour wall (the owner's core goal). Cost: ~3–4 % active gas (4.2 % worst, SUMO1).
- Residual at margin 0.65: only **6 inert Al-wall↔Al-wall contacts ≤139 µm** (no gas, no converter).
- Two owner directives are in tension: this reverses §9.1.2 ("go planar, abandon `G4GenericTrap`")
  and the "0.5 mm margin = physical wall, don't inflate" note. Both were set before this measurement.

### Margin sweep — minimum bump for full gas separation (n_sectors=1)

| `gas_side_margin` | inter gas↔haube | wall↔wall (inert) | active-vol cost |
|---|---|---|---|
| 0.50 mm | ≤148 µm (368) | ≤154 µm | 0 |
| 0.55 mm | ≤62 µm (25) | ≤154 µm | ~1.4 % |
| 0.575 mm | ≤13 µm (2) | ≤149 µm | ~1.7 % |
| **0.60 mm** | **0 (eliminated)** | ≤149 µm | **2.0–2.8 %** |
| 0.65 mm | 0 | ≤148 µm | 3.1–4.2 % |

> **Cost-column caveat (verified 2026-06-25).** The "active-vol cost" above is **incremental
> relative to the 0.50 mm baseline** (the sweep starts at `0.50 mm → 0`). The 0.50 mm baseline is
> *not* free: it already removes ~9–12 % of active gas. The **total** active-gas removed by the full
> 0.60 mm side margin (vs the nominal/XML gas) is **~11–15 % per module** (SUMO1 14.9 %, worst), because
> the side gas voxel is `bilinear StripArc(S,a) − 2·gas_side_margin` and `StripArc` is only ~5–11 mm
> wide. Reproduce with `asbuilt_side_width()` in `geometry/sumo/verify/sumo_compare.py`. The 0.60 mm
> value is still the minimum that zeroes gas-involved overlaps; this note only corrects the *magnitude*
> of the gas cost, which the incremental column understates.

### Decision (owner, 2026-06-23) — ADOPTED

`G4GenericTrap` fan-hug + **`gas_side_margin = 0.60 mm`** (the measured minimum that zeroes all
gas-involved inter-cassette overlaps). Confirmed at **n_sectors=1 and 3**: gas↔gas = 0, inter
gas↔neighbour-haube = 0, intra gas↔own-haube ≤38 µm (G4GenericTrap tessellation artifact, gas sits
inside the smooth cavity), inter Al-wall↔Al-wall ≤150 µm (inert, no gas/converter). Active-gas cost
~2.0–2.8 % (worst SUMO1). Lookup-table centres unchanged (margin affects voxel size, not `Center()`).
This **knowingly reverses §9.1.2** ("go planar") and the "0.5 mm margin, don't inflate" note — both
predated the §12–§13 measurements; the fan-hug + 0.60 mm is the only combination that makes the
active gas physically separate from every neighbour, which was the owner's stated goal.

**Remaining (Step F, not yet run):** full `n_sectors=24` + `enable_mantel=true` + both endcaps
overlap check, and a reduced physics run confirming endcap hits + byte-identical `SumoLookupTablePowtex.txt`.

### Config end-state

`gas_side_margin = 0.60 mm` (permanent); `n_sectors = 1`, `enable_frontal_endcap = true`,
`enable_mantel = false`, `enable_rear_endcap = false` (pre-session viz state); recompiled.

---

## 14. Step F — production verification (2026-06-25)

Full-config check at `no_modulesM=29`, `n_sectors=24`, `enable_mantel=true`, both endcaps,
`init_angleM=-36°` (real IDF). Three sub-checks; **all pass**.

### 14.1 Why brute-force `/geometry/test/run` is NOT the tool at full scale

A full-config `/geometry/test/run` ran ~15 h and never finished the **mantel** (still in `av_2` after
170 757 volumes checked, 0 endcap volumes reached). Cause: the mantel `GasLayer` voxels are
`G4SubtractionSolid` (boolean) and the recursive overlap test does surface-point inside/distance
queries on them at **~3 volumes/s**; 29 modules ≈ 170 k boolean voxels ⇒ ~15 h for the mantel alone.
This is exactly why §10 measured the mantel at 1–2 modules and **extrapolated** to 29. Re-running the
already-baselined mantel-internal check at full scale adds nothing. **Aborted.**

### 14.2 Decomposition (each piece already known or cheaply checkable)

- **Mantel-internal:** baselined + extrapolated, §10 (≤16/module, ≤61 µm, zero gas-voxel).
- **Endcap-internal (intra + inter-cassette + sector adjacency):** verified §12–§13 at `n_sectors=1,3`.
  Full ring adds only more copies of the same adjacency; the 84° phi gap means sectors 1↔24 don't wrap.
- **Frontal↔rear endcap:** centres at z ≈ +988 / −988 mm, ~2 m apart ⇒ impossible to overlap.
- **Endcap↔mantel:** the only genuinely new interface — checked analytically below.

### 14.3 Endcap↔mantel analytic clearance scan (the new check)

From the full-ring lookup tables (mantel 1 425 408 centres, endcap 282 624 / side), the mantel and
frontal endcap **share a (z,r) projection band** — mantel z[−1048,1048] r[807,1042]; endcap frontal
z[818,1161] **r up to 910** — so the endcap's outer SUMO5 cassettes reach ~100 mm radially into the
mantel's inner shell in a shared z-band. Whether they actually touch is a **phi** question (pitches
differ: mantel 360/29 ≈ 12.41° vs endcap 12°, so relative alignment drifts around the ring).

Grid-hash nearest-distance scan (`scratchpad/clearance_scan.py`) over the shared band, full ring:

| Side | min endcap↔mantel **centre** distance | centres < 50 mm |
|---|---|---|
| Frontal (detID 8) | **69.98 mm** (at endcap r=748, z=850) | **0** |
| Rear (detID 9) | **69.98 mm** | **0** |

Bounds: mantel gas-voxel pitch ≈ 6.7 mm (small half-extent); endcap worst voxel half-diagonal
≈ 16 mm; both shells ~0.3 mm Al; the mantel's 25 mm B-shield sits on the **outer/back (high-r)** side,
away from the endcap. ⇒ **solid-to-solid clearance ≈ 40 mm** at the closest point. **No overlap** —
the endcap nests into the mantel forward opening with comfortable margin. The (z,r) projection overlap
is fully resolved by phi interleaving.

**Re-verified 2026-06-25 at the correct mantel angle + phase-independent.** The original scan ran with
`init_angleM = -36*deg` ≈ −0.63° (a units bug; `init_angleM` is consumed as `*deg` at
`MantelDetectorBuilder.cc:330`, so the real IDF value is the plain `-36.`). Since `init_angleM` is a
rigid z-rotation of the whole mantel ring and the min endcap↔mantel distance is in principle
phase-dependent, the scan was repeated at the corrected `-36.` AND swept over a full module pitch
(0–10°, the mantel module spacing `nM·st_angle ≈ 9.998°`). Result: **min = 69.98 mm at every phase**
(worst-case over the sweep = the as-built value) — the closest approach is an endcap voxel at r≈748,
z≈850 mm near the mantel inner edge, and because both detectors are dense rings the ~70 mm minimum is
phase-independent. Conclusion unchanged: no overlap, ~40 mm solid clearance. The mantel is a ~280°
ring with an ~80° instrument-side gap (matches the endcap's 84° gap). Script: `scratchpad/clearance_scan.py`
(separate mantel/endcap r-bands, 50 mm grid cell, phase sweep).

### 14.4 Reduced physics run — endcap hits record with `ss_no` 8/9. ✓

`isotrop_reduced.dat`, both endcaps + 29-module mantel. `myfile_info.txt` detID (col 4) census:
**detID 8 = 57 082, detID 9 = 54 744, detID 7 = 156 756.** Rear rows correctly at z ≈ −970…−1006 mm.
Confirms both endcaps are wired into `SteppingAction` with the right `ss_no`. (Run was capped at
10 min — 268 k recorded hits is far more than enough for the wiring check; full tracking of 11 k events
through ~2 M volumes is slow but that is physics navigation, not an overlap problem.)

### 14.5 Lookup table

Full-ring `SumoLookupTablePowtex.txt` = **565 248** records, detIDs 8/9, rear z-flipped. `Center()` is
untouched by the haube/margin work (no margin term), so centre-invariance is guaranteed at the code
level; there is no git-tracked pre-change LUT to byte-diff, so the structural check stands in for it.

### 14.6 Verdict & config end-state

**Step F complete — production geometry is overlap-clean to the documented standard, endcaps record
correctly.** Config restored to the pre-scan working state: `no_modulesM=1`, `n_sectors=1`,
`init_angleM=-36°`, `enable_mantel=true`, `enable_frontal_endcap=false`, `enable_rear_endcap=true`,
`gas_side_margin=0.60 mm`; recompiled. On-disk LUTs / `myfile_info.txt` reflect the Step-F full-ring
run and will be overwritten on the next normal run.


## 15. Stage 1 inner-gas recovery (`plan_gas_recovery.md`, 2026-06-26)

Recovers the inner (cathode-facing) gas margin so the gas abuts its own B4C converter. The §13
fan-hug haube, the cassette placement, and the **outer** margin are all unchanged — only the gas
voxels in `SumoVoxelGrid` change.

- **Config:** `gas_side_margin` → `gas_side_margin_outer` (0.60 mm, unchanged role); new
  `gas_side_margin_inner = 0.01 mm`. Side carve is now asymmetric:
  `dx = (StripArc − m_inner − m_outer)/2`.
- **`Center()` now has a margin term** (supersedes the §14.5 "no margin term" note): the centroid
  shifts **0.295 mm inward** (`(m_outer−m_inner)/2`). The LUT follows it. World residual *improved*
  to 0.28–0.57 mm median (was ~1.2 mm), all < 2 mm.
- **Flat-inner-face fix:** a naive small `m_inner` tilts the inner face ~0.25·(arc_bS+arc_bSa·a)
  (≤40 µm) into the central cathode, because `Build()` uses strip-face arcs while `Center()` uses
  the strip-centre arc. Pinned flat via a per-side `G4Trap` x-tilt `Tx=(dx2−dx1)/2` folded into
  `pTheta/pPhi`; outer faces unchanged.
- **Strict census correction:** §13/§14 used the *default* `/geometry/test/run`, which under-reports
  (tolerance 0, 1 report/volume, stochastic). Under `macros/check_endcap_overlaps_census.mac`
  (tol 1 µm, res 5000, cap lifted) the symmetric-0.60 baseline actually showed ~37 µm gas↔haube
  pokes; after the flat-inner fix **gas-involved overlaps = 0 at n_sectors=1 and 3**. The inert
  `Haube↔Haube` ~148 µm remains (generic-trap checker artefact, pre-existing, out of scope).
- **Out of scope (Stage 2):** the outer-face recovery (0.60 → ~0.30 mm) needs a per-wire-band haube.
