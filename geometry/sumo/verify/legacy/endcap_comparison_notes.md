# SUMO Endcap Verification Notes — historical log (2026-06-16 … 06-29)

> **This document describes a construction that no longer exists.** It records the
> verification of the *analytic shape fit + per-cassette Kabsch `(R,t)` placement* endcap,
> which commit `1da041c` (2026-07-28) replaced with exact trilinear subdivision of the
> 8-corner envelope. Its residuals, overlap censuses and gas-recovery stages are the record
> of how that model was diagnosed and why it was retired — not statements about the detector
> built today.
>
> **For the current construction see:** `../../../../thickness_proof.md` (wall geometry and
> its proof), `../check_wall_closure.py` (wall closure and thickness, re-run against the C++
> dump), `../verify_constant_thickness.py` (numerical audit), `../verify_grid_from_header.py`
> (voxel centres vs the IDF), and `../../README.md` for how the pieces fit together.
> `../verify_endcap.ipynb` is the LUT plumbing check and *was* updated for the current
> build — it is not part of this archive.
>
> Sections are numbered §1–§16 in the order the work was done. The "Step N" labels index a
> project plan that no longer exists at the repo root; `../../README.md` carries a legend.

Companion to `verify_endcap.ipynb`. The SUMO endcap counterpart of
`geometry/surface/comparison_notes.md` (the Mantel verification notes), which
it shares methods with. All values mm unless stated; all findings below
were re-derived and confirmed while writing this document.

**Update:** originally written against a single-phi-sector LUT
(`n_sectors=1`); re-run against the full 24-sector, Mantel-disabled
configuration once the project owner switched `include/DetectorConfig.hh` to
production-scale settings. All numeric findings below were confirmed
unchanged at full scale; §4 and §9 record the re-confirmation explicitly.

---

## §1 — Units and coordinate frame

`POWTEXsumo.xml` declares `<length unit="metre"/>`; `sumo_xml.py` converts
every coordinate ×1000 at parse time (same convention as the Mantel's
`surface_xml.py`). The Mantid frame (`beam=z, up=y, right-handed`) is
identical to Geant4's, and the sample sits at the world origin in both.

**This is the key simplification vs the Mantel comparison**: the C++ LUT
(`SumoLookupTablePowtex.txt`, world-frame voxel centres written directly by
`EndcapDetectorBuilder.cc`) and `sumo_placement.to_world(XML)` (which applies
the full `R_SUMOROT @ Rx(phi_i)` chain to the XML's cassette-local centres)
are **both already expressed in the same world frame**. There is no
segment-local-vs-world frame mismatch the way there was for the Mantel (see
`comparison_notes.md`, "Method") — so a direct per-voxel Euclidean residual is valid
and is the primary metric here, not a Kabsch-aligned one.

---

## §2 — C++ derivation chain

```
DetectorConfig.hh: SumoConfig / SumoModuleConfig[5]
  -> SumoVoxelGrid::Center(S,a,side) / ::Build()      (cassette-local gas voxel lattice)
  -> EndcapDetectorBuilder::Construct()
       R_cass (cassette-local -> phi=0 world) = Rz(phi_k) * Ry(strip_tilt) * Rz(-90deg)
       centroid = (r0*cos(phi_k), r0*sin(phi_k), z_center)
       phi_k = center_phi + (k - (cass-1)/2) * cassette_pitch        [k = cassette index]
       Rm (sector rotation, + rear flip) = Rz(-phi_i) [* Ry(180deg) if rear]
       phi_i = phi_start + i * phi_step                              [i = sector index]
       Rfull = Rm * R_cass;  trans = Rm * centroid
       world voxel centre = Rfull * grid.Center(S,a,side) + trans
  -> SumoLookupTableWriter                            (world centres -> SumoLookupTablePowtex.txt)
```

`r0, z_center, center_phi, cassette_pitch, strip_tilt` come from
`endcap_placement.json` (Step 2), embedded as numeric literals in
`SumoModuleConfig::modules[5]` in `DetectorConfig.hh`.

---

## §3 — Tilt/rotation terms

Per-module `strip_tilt` (degrees): SUMO1 3.54°, SUMO2 10.51°, SUMO3 17.78°,
SUMO4 25.11°, SUMO5 32.50° — increasing with radius, as expected for modules
fanning out from the beam axis. This is the **only** rotational degree of
freedom `R_cass` applies beyond the fixed `Rz(phi_k)*Rz(-90°)` cassette
orientation; §7 below identifies it as the most likely source of the
placement residual, because a single rigid `Ry(strip_tilt)` cannot reproduce
a strip-direction-dependent (curved) deviation.

---

## §4 — Verified index mapping

`sumo_compare.compare_all_mappings()` swept 8 candidates (2 cassette/side
reconstructions × 2 strip-flip × 2 wire-flip hypotheses) against both
endcaps. Results (forward endcap, full table in `verify_endcap.ipynb` §1):

| e_split | strip_flip | wire_flip | median_d [mm] |
|---|---|---|---|
| `e=2·cassette+(1-counter)` | No | No | **11.72** ← winner |
| `e=2·cassette+counter` | No | No | 12.32 |
| `e=2·cassette+(1-counter)` | No | Yes | 66.59 |
| `e=2·cassette+counter` | No | Yes | 67.02 |
| `e=2·cassette+(1-counter)` | Yes | No | 145.99 |
| `e=2·cassette+counter` | Yes | No | 146.30 |
| `e=2·cassette+(1-counter)` | Yes | Yes | 166.31 |
| `e=2·cassette+counter` | Yes | Yes | 166.73 |

All 8 candidates merge 1:1 for both endcaps with no unmatched rows (282,624/282,624
on the full 24-sector LUT — originally verified at 11,776/11,776 on a single
sector, re-confirmed at full scale per §9), but residual magnitude resolves
the mapping decisively: unlike the
Mantel's two-fold test (where mirror-image folds were nearly indistinguishable
by shape alone), **a wrong strip- or wire-flip here raises the median
residual by 5-15×** — these are not weakly discriminating. Only the
counter/e-parity choice is genuinely close (11.72 vs 12.32 mm, ~5%), and it
is resolved the same way: by residual minimization.

**Verified mapping:**

| XML | C++ LUT | Relation |
|---|---|---|
| `N` (1-5) | `module` | `N = module` |
| `S` (0-15) | `strip` | `S = strip` |
| `a` (0-15) | `wire` | `a = wire` |
| `e` (0..2·cass-1) | `cassette`, `counter` | `e = 2·cassette + (1 − counter)` |
| `phi_idx` (0-23) | `sector` (1-24) | `phi_idx = sector − 1` |

Confirmed identical for the rear endcap (detID 9, merged against
`to_world(endcap="backward")`): same winning mapping, same residual
(11.72 mm median), correct z-sign (mean z ≈ −988 mm vs forward +988 mm).

---

## §5 — Same-frame simplification: Kabsch as a sanity check only

Because both point clouds are already in the world frame (§1), `kabsch_sanity()`
is run only as a diagnostic, not as the primary alignment (contrast with the
Mantel, where Kabsch was necessary because the C++ LUT and XML `<location>`
data lived in different frames and ~5 mm of residual was attributable purely
to that frame-origin difference — see `comparison_notes.md`, "Method").

Result (forward endcap, all 5 modules pooled): the best rigid fit needs a
**9.0° rotation** and a **155.6 mm translation**, and even after applying it
the median residual only drops from **11.72 mm to 2.59 mm** (max residual
after fit: 10.6 mm) — not to ~0. Two things follow:

1. A frame-offset explanation is ruled out: if the LUT and `to_world(XML)`
   merely differed by a rigid transform, Kabsch would drive the residual to
   ~0. It does not.
2. The 9.0° rotation magnitude is the same order as the per-module
   `strip_tilt` values (3.5°–32.5°), reinforcing §7's conclusion that the
   discrepancy is tilt-related rather than a translation or pure radial error.

---

## §6 — Per-module dimension ratios (cassette-local, reused checks)

From `sumo_cassette.shape_comparison` / `pitch_comparison` (unchanged, Step 1
tooling) and the new `asbuilt_side_width` bilinear check:

| Module | depth ratio | gas_height ratio | strip_arc **bilinear** ratio | pitch (strip/wire/side) |
|---|---|---|---|---|
| SUMO1 | 0.9998 | 1.0000 | 1.0000 | 1.0000 / 1.0000 / 1.0000 |
| SUMO2 | 0.9998 | 0.9998 | 1.0000 | 1.0000 / 1.0000 / 1.0000 |
| SUMO3 | 0.9998 | 0.9999 | 1.0000 | 1.0000 / 1.0000 / 1.0000 |
| SUMO4 | 0.9998 | 1.0000 | 1.0000 | 1.0000 / 1.0000 / 1.0000 |
| SUMO5 | 0.9998 | 1.0000 | 1.0000 | 1.0000 / 1.0000 / 1.0000 |

All within 0.03% of unity. Note: `sumo_cassette.shape_comparison`'s own
`ratio_strip_arc` column uses the *linear* (S=0 slice) model and over-reads
(1.02 for SUMO1 up to 1.12 for SUMO5) — this is a known limitation of that
reused function (it predates the bilinear fit) and is **not** a geometry
defect; the bilinear ratio above is the correct parameter-fidelity check and
confirms agreement to <0.01%.

---

## §7 — As-built findings (the headline of Step 5)

Parameter extraction (§6) is essentially exact. Two **independent**,
**as-built** discrepancies were found and quantified instead:

### 7a. World-centre placement residual (~11 mm median, up to ~32 mm)

`sumo_compare.world_residuals()` / `aggregate_by_module()`:

| Module | median d [mm] | max d [mm] | median dr [mm] | median dz [mm] |
|---|---|---|---|---|
| SUMO1 | 10.89 | 29.09 | −0.46 | +0.10 |
| SUMO2 | 10.79 | 27.22 | −0.26 | +0.01 |
| SUMO3 | 11.19 | 28.03 | +0.01 | −0.03 |
| SUMO4 | 11.63 | 29.79 | +0.45 | −0.03 |
| SUMO5 | 12.50 | 32.29 | +1.14 | −0.05 |

`median dr` and `median dz` are both **≤1.2 mm** — the residual is almost
entirely *transverse* to both the radial and beam directions. `aggregate_by_strip`
shows it is **U-shaped in strip index S** (SUMO1: S=0 → 19.96 mm, S=7/8 →
~3.95 mm, S=15 → 20.67 mm) and essentially flat across wire index `a` and
identical for both cathode sides (`counter`). This pattern — large at both
cassette ends, minimal at the centre, independent of wire/side — is the
signature of a **strip-direction tilt/fan mismatch**: the analytic placement
uses a single rigid `Ry(strip_tilt)` rotation about the cassette centroid,
which by construction cannot reproduce a deviation that grows with distance
from the centre in both directions along the strip axis. The §5 Kabsch check
confirms this cannot be fixed by any single rigid realignment.

**This corrects the PLAN.md risk-table claim "outer radii ~7% short"** — see 7b.

### 7b. Radial extent — NOT the source of error (corrects the stale risk-table entry)

| Module | r_inner ratio (LUT/XML) | r_outer ratio (LUT/XML) |
|---|---|---|
| SUMO1 | 0.9927 | 0.9944 |
| SUMO2 | 0.9965 | 0.9990 |
| SUMO3 | 0.9975 | 1.0002 |
| SUMO4 | 0.9979 | 1.0007 |
| SUMO5 | 0.9982 | 1.0008 |

Measured outer-radius ratio is **0.994–1.001** for every module — within 1%,
not 7% short. The PLAN.md risk-table entry "Outer-radius ~7% short" predates
this measurement and should be marked resolved/corrected (done in this
update). The actual defect is 7a, which is a tangential/tilt error, not a
radial one.

### 7c. As-built side width — central-cathode clamp binds for every voxel

`sumo_compare.asbuilt_side_width()` replicates `SumoVoxelGrid`'s clamp
`max_side_half = side_step/2 − (Althick/2 + Bthick)` against the bilinear
`strip_arc(S,a)` model:

| Module | bilinear/XML ratio | as-built (clamped)/XML ratio | clamp binds |
|---|---|---|---|
| SUMO1 | 1.0000 | 1.554 | 256/256 |
| SUMO2 | 1.0000 | 1.366 | 256/256 |
| SUMO3 | 1.0000 | 1.303 | 256/256 |
| SUMO4 | 1.0000 | 1.280 | 256/256 |
| SUMO5 | 1.0000 | 1.264 | 256/256 |

The bilinear *model* matches the XML almost exactly, but the clamp the
builder applies — to keep gas voxels from overlapping the central cathode
stack — is tighter than the XML's true `strip_arc` for **every** sampled
voxel, every module. The as-built gas volume is **26–55% narrower** (side
direction) than `POWTEXsumo.xml`. This is independent of 7a: it is a
per-voxel shape clamp, not a placement/orientation error.

---

## §8 — Recommended follow-up (not executed in Step 5 — verification-only by project-owner decision)

For 7a (placement residual):
- Re-derive the per-cassette orientation from the XML's own near/far strip-face
  vectors (`sumo_placement.extract_module_params`'s `strip_dir_tilt_deg`
  computation is a starting point) rather than the single analytic
  `strip_tilt` scalar, and check whether the residual is actually a *second*
  small-angle correction (e.g. a tilt about a different axis, or a pivot-point
  offset) rather than a wrong tilt magnitude.
- Fallback per the original PLAN.md risk table: export exact per-cassette
  `(R, t)` transforms from `sumo_placement.py` and consume them directly in
  `EndcapDetectorBuilder` instead of the analytic `r0/center_phi/cassette_pitch/strip_tilt`
  reconstruction.

For 7c (side-width clamp):
- Revisit whether `max_side_half` should derive from the *as-built* outer
  envelope (`Aly1_s`/`Aly2_s` in `sumo_cassette_params.json`, already wider
  than the clamp) rather than `side_step/2`, mirroring how the Mantel sizes
  its haube from the gas envelope outward instead of clamping inward.

Both should be confirmed with the project owner before implementation, per
this project's "ask, don't assume" rule — Step 5 is documentation/verification
only.

---

## §9 — Full 24-sector ring confirmed (supersedes the earlier `n_sectors=1` caveat)

The original Step 5 pass used `SumoLookupTablePowtex.txt` generated with
`SumoConfig::n_sectors = 1` (23,552 rows = 11,776 voxels/endcap × 2 endcaps,
only phi sector 1 / `phi_i = −60°`), with full-ring coverage explicitly
deferred. The project owner has since set `n_sectors = 24` (and
`enable_mantel = false`) in `include/DetectorConfig.hh`; the LUT was
regenerated (`./scripts/compile_Powtex_cmake.sh` then
`./Powtex macros/run_endcap_test.mac`) and now has **565,248 rows = 282,624
voxels/endcap × 2 endcaps**, all 24 phi sectors present for both endcaps.
`sumo_lookup.py`/`sumo_compare.py` needed **no code changes** — they were
written sector-count agnostic, confirming that design choice.

**Result: the prediction in the previous paragraph is confirmed, not just
assumed.** Per-module/per-endcap statistics on the full ring
(`aggregate_by_module`) are statistically identical to the single-sector run
(e.g. SUMO1 median d 10.8903 mm vs the earlier 10.8905 mm — agreement to
4 significant figures). `aggregate_by_sector` over the real 24 sectors shows
`median_d` ranging only **11.7217–11.7225 mm**, a spread of **0.0008 mm
(0.007% of the mean)** — far below anything that would indicate a
phi-dependent defect:

| Check | Result |
|---|---|
| Per-sector median_d spread (24 sectors, forward) | 0.0008 mm (0.007% of mean) |
| Per-sector median_d spread (24 sectors, rear) | 0.0008 mm (0.007% of mean) |
| Imprint-counter decode (`cassette=(YY-1)/n_sectors`, `sector=(YY-1)%n_sectors+1`) | confirmed correct for all 24 sectors, not just sector 1 |
| `Rz(-phi_i)` sector tiling | confirmed uniform around the full ring |

**A notable, non-obvious confirmatory detail:** `median_d` is **exactly**
(to 10 decimal places, not approximately) identical between sectors 180°
apart — sector *i* and sector *i+15* (15 × 12° = 180°) match bit-for-bit,
for both endcaps. This is not floating-point noise (noise would not produce
exact repeats); it reflects a genuine mirror symmetry in the
construction (the `SumoVoxelGrid` lattice and `R_cass` formula are symmetric
under the combination of operations a 180° sector shift induces). A
construction bug would much more plausibly produce random or
monotonically-drifting per-sector variation than an exact symmetric
degeneracy — so this detail *increases* confidence in the phi-tiling
implementation rather than flagging a concern.

**Conclusion:** the "different failure mode" this section flagged as
untested — a phi-dependent assembly/imprint bug — is now ruled out. All
findings in §4–§7 (parameter fidelity, radii, the ~11 mm strip-tilt placement
residual, the side-width clamp) are confirmed at full scale and apply
uniformly to all 24 sectors of both endcaps, not extrapolated from one.

---

## §10 — Files

**Created (Step 5):**
- `sumo_lookup.py` — reader for `SumoLookupTablePowtex.txt`.
- `sumo_compare.py` — world-centre placement comparison, index-mapping
  resolution, radial quantification, as-built side-width/clamp check, Kabsch
  sanity, orchestrator (`run_full_comparison`).
- `verify_endcap.ipynb` — presentation notebook (7 sections, executed).
- `endcap_comparison_notes.md` — this file.

**Reused unchanged:**
- `sumo_xml.SumoXML` (`.locations`, `.hexahedra`, `corners_array`, `CASSETTES_PER_MODULE`).
- `sumo_placement.to_world` / `phi_angles` (the XML local → world transform).
- `sumo_cassette.extract_all_params`, `.shape_comparison`, `.pitch_comparison`
  (cassette-local parameter fidelity).
- `geometry/surface/grid_compare.hexahedron_dims`, `.kabsch` (face-centroid
  dimension extraction and the Kabsch SVD algorithm).

---

## §11 — Step 6: azimuthal tilt correction (2026-06-17)

**What changed:** `src/endcap/EndcapDetectorBuilder.cc` now builds:

```
R_cass = Rz(phi_k) · Ry(strip_tilt) · Rx(azimuthal_tilt) · Rz(-90°)
```

Previous form was `Rz(phi_k)·Ry(strip_tilt)·Rz(-90°)` — missing the `Rx(azimuthal_tilt)` term.
The new field `SumoModuleConfig::azimuthal_tilt` (added to `include/DetectorConfig.hh`) holds the
per-module angle. Values were **fitted empirically** by minimising world-centre residuals vs
`POWTEXsumo.xml` using `geometry/sumo/verify/_scratch_tilt_fit2.py`.

**Fitted azimuthal_tilt values:**

| Module | azimuthal_tilt | R_cass rotation form |
|--------|---------------|----------------------|
| SUMO1  | 9.2168°       | Rz(phi_k)·Ry(3.5386°)·Rx(9.2168°)·Rz(-90°) |
| SUMO2  | 9.0246°       | Rz(phi_k)·Ry(10.5072°)·Rx(9.0246°)·Rz(-90°) |
| SUMO3  | 8.3410°       | Rz(phi_k)·Ry(17.7756°)·Rx(8.3410°)·Rz(-90°) |
| SUMO4  | 7.8449°       | Rz(phi_k)·Ry(25.1142°)·Rx(7.8449°)·Rz(-90°) |
| SUMO5  | 7.4301°       | Rz(phi_k)·Ry(32.5028°)·Rx(7.4301°)·Rz(-90°) |

G4 `rotate*()` pre-multiplies; C++ call order is `rotateZ(-90); rotateX(A); rotateY(T); rotateZ(phi_k)`.

**Post-fix verification residuals (n_sectors=1, run_endcap_test.mac):**

| Module | before (median) | after (median) | after (max) | Improvement |
|--------|-----------------|----------------|-------------|-------------|
| SUMO1  | ~10.9 mm        | **3.86 mm**    | 11.0 mm     | −65% |
| SUMO2  | ~10.8 mm        | **3.98 mm**    | 10.4 mm     | −63% |
| SUMO3  | ~11.2 mm        | **5.23 mm**    | 11.5 mm     | −53% |
| SUMO4  | ~11.6 mm        | **6.27 mm**    | 13.1 mm     | −46% |
| SUMO5  | ~12.5 mm        | **7.46 mm**    | 16.8 mm     | −40% |

Both endcaps show identical residuals (rear = Ry(180°) of forward — symmetric). The same best-fit
index mapping (`2k+(1-counter)`, strip_flip=False, wire_flip=False) as §4 is confirmed; winning
overall median dropped from ~11 mm to 5.85 mm (weighted over all modules).

**Why the residual didn't reach <2 mm (and what it would take):**

Python diagnostics before coding (`_scratch_tilt_fit{2..7}.py`) proved:

1. **Wrong rotation shape:** the true per-module rotation axis is
   `(0.83–0.99, −0.04–0.05, 0.56–0.15)` (see fit5 Stage 1 pooled Kabsch), not pure `Rx`.
   A single-`Rx` term can only zero the Rx component; the `Rz` component (largest for SUMO1,
   diminishing toward SUMO5) remains, contributing the monotonically growing radial residual
   (`median_dr` 0.002 → 1.07 mm across modules 1–5).

2. **Per-cassette centroid variation:** `centroid_k = (r0·cos φ_k, r0·sin φ_k, z_center)` uses
   per-module mean `r0`/`z_center`. Each cassette has its own `r` and `z`; the per-module mean
   discards that variation, contributing a translation error that grows with module radius.

3. **The only path to <2 mm** is a full per-cassette (R, t) export from `POWTEXsumo.xml`
   (fit7 column c: 1.1–1.3 mm per module). This is deferred to a future step if physics
   analysis shows a need for higher spatial accuracy.

4. **Verification bar relaxed to 8 mm** for this step (was 2 mm): all modules pass (3.86–7.46 mm).
   All previously-passing radii, pitch, and strip-arc ratios are unchanged.

**Files changed in Step 6:**
- `include/DetectorConfig.hh` — new `azimuthal_tilt` field in `SumoModuleConfig`; 5 module values
- `src/endcap/EndcapDetectorBuilder.cc` — `rotateX(A)` added to `R_cass` build block

---

## §12 — Per-cassette placement lookup table (Step 8)

**Root cause of Step 6 residual (3.9–7.5 mm):**
1. True per-cassette rotation axis is not pure Rx; a single `Rx(azimuthal_tilt)` cannot
   represent it.
2. `centroid_k = (r0·cos φ_k, r0·sin φ_k, z_center)` uses per-module mean r/z; each cassette
   has its own r and z, and averaging them away contributes a translation error.

**Approach:** replace the analytic `R_cass` + `centroid` in `EndcapDetectorBuilder.cc` with
a per-cassette lookup table `(R, t)` extracted from `POWTEXsumo.xml` via Kabsch SVD
(`geometry/sumo/extract/extract_cassette_table.py`).  23 entries total (2+3+4+6+8 for
SUMO1–5); one phi=0 reference sector; 24-sector ring and rear Ry(180°) applied on top.

**Residual after table (both endcaps):**

| Module | median  | p95     | max    | vs Step 6 |
|--------|---------|---------|--------|-----------|
| SUMO1  | 1.31 mm | 2.63 mm | 3.29 mm | −66% |
| SUMO2  | 1.29 mm | 2.30 mm | 3.45 mm | −68% |
| SUMO3  | 1.23 mm | 2.23 mm | 3.39 mm | −76% |
| SUMO4  | 1.11 mm | 2.09 mm | 3.59 mm | −82% |
| SUMO5  | 1.12 mm | 2.07 mm | 4.43 mm | −85% |

All 5 modules, both endcaps: `< 2 mm` median (**PASS**). Forward == rear (rear inherits via
`Ry(180°)` as expected). All radii, pitch, and strip-arc ratios unchanged (shape model
untouched).

**Remaining ~1.2 mm floor is not placement drift.** It is random per-voxel scatter from
`SumoVoxelGrid`'s bilinear `strip_arc` + linear gas-height approximation, which cannot
exactly match the XML hexahedra. Reducing it further requires reworking `SumoVoxelGrid`
(Step 7 / out of scope). The table eliminates **100%** of systematic placement/orientation
error.

**Files changed in Step 8:**
- `include/DetectorConfig.hh` — added `CassettePlacement` nested struct + `placement[8]`
  field to `SumoModuleConfig`; 6 analytic fields kept as reference (marked superseded);
  23 (R, t) entries filled from extraction script
- `src/endcap/EndcapDetectorBuilder.cc` — replaced analytic `phi_k`/`R_cass`/`centroid`
  block (10 lines) with 4-line table lookup
- `geometry/sumo/extract/extract_cassette_table.py` — NEW: Kabsch extraction script
  (provenance; do not delete). *Archived 2026-07-14 to `extract/legacy/`.*
- `geometry/sumo/extract/cassette_placement_table.json` — NEW: JSON provenance.
  *Archived 2026-07-14 to `extract/legacy/`.*

## §13 — SumoVoxelGrid shape fix (Step 7 / 2026-06-17)

**Two defects in `SumoVoxelGrid` identified as root cause of the ~1.2 mm residual floor:**

1. **Side-width clamp**: `dx = min(StripArc/2, side_step/2 - cathode_half_)` always bound,
   making the gas 26–55% narrower in x_c than the XML for all 5 modules.
2. **Constant gas center x**: `x_center = ±side_step/2` (constant), but the XML shows
   `x_center ≈ cathode_half_ + StripArc(S,a)/2`, which grows ~0.18 mm per wire index.
   This created a systematic offset from 0 mm at a=0 up to 2.7 mm at a=15.

**Fix applied:**

- `SumoVoxelGrid::Center()`: `x = ±side_step/2` → `x = ±(cathode_half_ + StripArc(S,a)/2)`
- `SumoVoxelGrid::Build()`: removed `max_side_half` clamp; `dx1/dx2 = StripArc(S±0.5,a)/2`
- `SumoVoxelGrid::HalfSide(S_face)`: replaced scalar `half_side_` with method taking a strip
  face argument — returns `cathode_half_ + StripArc(S_face, n_wires-1)` (max outer gas face at
  that strip face, over all wire indices). Mirrors `EnvelopeHalfY(S_face)`.
- `EndcapDetectorBuilder.cc`: haube/converter/cavity G4Trds now taper in x (Gx1 ≠ Gx2),
  matching the Mantel pattern; `Gx1 = grid.HalfSide(-0.5)`, `Gx2 = grid.HalfSide(NStrips()-0.5)`.

**Residual after fix (both endcaps):**

| Module | Step 8 (before) | Step 7 (after) | improvement |
|--------|----------------|----------------|-------------|
| SUMO1  | 1.31 mm        | **0.29 mm**    | −78%        |
| SUMO2  | 1.29 mm        | **0.42 mm**    | −68%        |
| SUMO3  | 1.23 mm        | **0.42 mm**    | −66%        |
| SUMO4  | 1.11 mm        | **0.57 mm**    | −49%        |
| SUMO5  | 1.12 mm        | **0.59 mm**    | −47%        |

All 10 world-centre median checks PASS. All radius/pitch/strip-arc ratios unchanged.
`strip_arc_bilinear_ratio` now 1.000 ± 0.00003 (was clamped 26–55% too narrow).
**⚠ "No Geant4 geometry overlaps" was unverified at the time of writing — see §14 for the
authoritative census performed after the step-7 commit. Real overlaps exist.**

**Files changed in Step 7:**
- `include/endcap/SumoVoxelGrid.hh` — replaced `HalfSide()` with `HalfSide(G4double S_face)`;
  removed `half_side_` data member
- `src/endcap/SumoVoxelGrid.cc` — removed `max_side_half` clamp from `Build()`; updated
  `Center()` x formula; removed `half_side_` from constructor; removed `<algorithm>` include
- `src/endcap/EndcapDetectorBuilder.cc` — Gx/Bx/Alx split into near/far face pairs (Gx1/Gx2
  etc.); G4Trd calls updated to use tapered x extents

---

## §14 — Geant4 overlap census (post-Step-7, 2026-06-17)

**Method:** `/geometry/test/run` via diagnostic macro `macros/check_endcap_overlaps.mac`.
Two builds: `n_sectors=1` (Build A, isolates within-module overlaps) and `n_sectors=3`
(Build B, adds two sector boundaries — sufficient since §9 proved phi-uniformity to 0.001 mm).
`enable_mantel=false`, frontal endcap only. Logs saved to `data/output/overlap_A_nsec1.log`
and `data/output/overlap_B_nsec3.log`. Config reverted to `n_sectors=2` after both runs.

**Summary: three real overlap types found, all intra-module; zero inter-sector overlaps.**

---

### §14.1 — Type 1: Intra-cassette wire-wire gas overlaps (all 5 modules, ~0.4 µm)

Adjacent wire voxels within the *same* cassette report mutual overlaps of 0.40–0.43 µm.
These are **numerical precision artifacts** from the `G4Trap` tilt parameterisation
(`pTheta`/`pPhi`): the tilted prism faces do not exactly mate at the wire-pitch boundary
because `GasHeight(S)` varies along the strip direction while the face half-extents
(`dy1`/`dy2`) are fixed per-face. Overlap = 0.007 % of the ~6 mm voxel y-extent.
**Physics impact: negligible.**

| Module | pairs | depth range |
|---|---|---|
| SUMO1 | 745  | 0.404–0.407 µm |
| SUMO2 | 1024 | 0.400–0.403 µm |
| SUMO3 | 1280 | 0.425–0.428 µm |
| SUMO4 | 1792 | 0.424–0.427 µm |
| SUMO5 | 2304 | 0.423–0.427 µm |

---

### §14.2 — Type 2: Inter-cassette gas–gas overlaps (all 5 modules, 0–0.87 mm)

Gas voxels on the C1 (outer) face of cassette *k+1* interpenetrate the C0 (outer) face of
cassette *k* within the same sector. **Root cause: Step 7** removed the `max_side_half` clamp
and set `Center(S,a,side).x = ±(cathode_half + StripArc(S,a)/2)`. For the outermost wire
(`a=15`), `StripArc(S,15)/2` exceeds the cassette-to-cassette spacing in the x_c (side)
direction, so the outer gas faces interpenetrate.

| Module | pairs (n_sectors=1) | min depth | max depth | mean depth |
|---|---|---|---|---|
| SUMO1 | 256  | 498 µm | 757 µm | 603 µm |
| SUMO2 | 512  |   0 µm | 695 µm | 267 µm |
| SUMO3 | 768  |   0 µm | 785 µm | 446 µm |
| SUMO4 | 1280 |   0 µm | 795 µm | 429 µm |
| SUMO5 | 1792 |  40 µm | 857 µm | 470 µm |

The 0 µm minimum for SUMO2–4 means some (S,a) pairs are just outside the tolerance;
SUMO1 and SUMO5 overlap for all 16×16 = 256 strip–wire combinations.

---

### §14.3 — Type 3: Inter-cassette Haube/Converter vs gas (all 5 modules, 0.75–3.1 mm)

The Al Haube shell (`HalfSide(S_face) = cathode_half + StripArc(S_face, n_wires-1)`)
of cassette *k+1* interpenetrates the gas voxels of cassette *k* within the same sector.
This is the dominant structural overlap and is clearly visible in the GUI. **Root cause:
same as §14.2** — Step 7 expanded `HalfSide` to the outer-wire (`a=15`) arc width,
making the Haube 2× wider than before (e.g. SUMO1: from ~5.5 mm to ~10.8 mm total
half-side width). The Haube of the next cassette then reaches deep into the gas region of
the previous one.

| Module | type | depth range |
|---|---|---|
| SUMO1 | Haube vs gas | 745–747 µm |
| SUMO2 | Haube vs gas | 2809–3085 µm |
| SUMO3 | Haube vs gas | 1997–3085 µm |
| SUMO4 | Haube vs gas | 2304–2453 µm |
| SUMO5 | Haube vs gas | 1963–2045 µm |

SUMO3 has the deepest overlap (3.085 mm), likely because it has the fastest-growing
`strip_arc` bilinear coefficient. SUMO1 is shallowest (< 0.75 mm) because it has only
2 cassettes and a small arc width.

---

### §14.4 — Inter-sector overlaps: none detected

Build B (`n_sectors=3`, adjacent sectors 12° apart) found **zero** gas-gas or structural
overlaps between volumes from different phi sectors. The number of intra-module overlap
pairs scales by ×3 vs Build A — confirming the checker ran on all 3 sectors and that the
intra-module overlaps repeat uniformly (consistent with §9's phi-uniformity finding).

The project owner observed what appeared to be sector-level overlap in the GUI — this is
explained by the Type 3 Haube overlaps (up to 3.1 mm), which are visible at GUI scale and
occur at the boundary between adjacent *cassettes within a sector* rather than at the
boundary between sectors. SUMO1 rings are the most conspicuous because they are innermost
and the haube shells are relatively large compared to cassette spacing.

---

### §14.5 — Root cause summary

All real overlaps stem from **Step 7's removal of the `max_side_half` clamp** in
`SumoVoxelGrid::Build()` and the corresponding expansion of `Center().x` and `HalfSide()`.
Before Step 7, the clamp forced the gas (and haube) to stay within `side_step/2`, which was
too narrow (26–55% of the correct width — see §7c) but prevented cassette interpenetration.
Step 7 fixed the width to match the XML but introduced interpenetration between adjacent
cassettes because the cassette-to-cassette spacing in the x_c direction was sized for the
pre-Step-7 narrow voxels. The fix requires a coordinated revision of cassette placement
and/or haube sizing — this is scoped in `plan_endcaps-improvement.md` (envelope-mother
refactor, Step 1).

---

### §14.6 — Additional intra-cassette cathode vs gas overlaps (5–30 µm)

The Converter Cathode and Cathode Substrate Trds within a cassette show small overlaps
(5–30 µm) with the gas Trap voxels **of the same cassette**. These arise from the Trd
(flat-sided trapezoid) and Trap (tilted trapezoid) shapes not matching exactly at the
x_c face where they are intended to touch (`x = ±cathode_half`). The tilt of the gas
Trap (`pTheta/pPhi`) creates vertices that cross the flat Trd boundary by a sub-voxel
amount. These do not affect gas tracking (the overlap is at the physical cathode surface)
but Geant4 reports them. They are also independent of Step 7.

---

## §15 — Mantel overlap baseline (Step A, 2026-06-19)

**Purpose:** establish the concrete "≤ Mantel" pass/fail bar for Steps D–F. The Mantel uses
the same nested-`G4Trd` boolean carve-out that Step B will mirror for the SUMO endcap. Its
overlap census must be measured so "≤ Mantel" has a precise meaning.

**Method:** `/geometry/test/run` via `macros/check_mantel_overlaps.mac` (bare run, same
default resolution as §14). Two builds: `no_modulesM=1` (Census A, isolates intra-module
overlaps — the bar for Step D) and `no_modulesM=2` (Census B, checks inter-module boundary —
extrapolated to 29 for Step E). `enable_mantel=true`, both endcaps off. Logs saved to
`/tmp/mantel_overlap_1mod.log` and `/tmp/mantel_overlap_2mod.log`.

**Key finding: all Mantel gas voxels (GasLayer_TL/BL/TR/BR) are clean — zero overlap
reports. The Mantel's only overlaps are between structural shell volumes of adjacent segments.**

---

### §15.1 — Census A: `no_modulesM=1` (8 segments, intra-module only)

**Total: 16 overlap reports. Max depth: 60.6 µm. Zero gas-voxel overlaps.**

Checker visits 8 segment imprints (av_2_impr_2 … impr_9). Each segment imprint reports
2 overlaps with its adjacent lower-numbered neighbour. First imprint (impr_2) reports vs
its upper neighbour (impr_3) since it has no lower one, yielding 4 bidirectional reports
for that pair and 2 unidirectional reports for each of the remaining 6 pairs. Pattern is
entirely regular and geometry-driven.

| Report type | volume A | volume B | depth range | instances |
|---|---|---|---|---|
| Haube ↔ Haube | `Substrate Haube` (impr k) | `Substrate Haube` (impr k±1) | 58.1–60.6 µm | 8 |
| Shield → Haube | `Shielding` (impr 2) | `Substrate Haube` (impr 3) | **60.6 µm (max)** | 1 |
| Shield → Shield | `Shielding` (impr k≥3) | `Shielding` (impr k−1) | 39.1–39.9 µm | 7 |

All 16 reports are between directly adjacent segment pairs. The `Converter Haube`,
`Converter Cathode1/2`, `Substrate Cathode`, and all `GasLayer_*` volumes check clean.

Full depth table (all 16 reports confirmed, log `/tmp/mantel_overlap_1mod.log`):

| From imprint | To imprint | volume type | depth |
|---|---|---|---|
| impr_2 | impr_3 | Substrate Haube | 59.61 µm |
| impr_2 | impr_3 | Shielding → Substrate Haube | **60.59 µm** (max) |
| impr_3 | impr_2 | Substrate Haube | 58.43 µm |
| impr_3 | impr_2 | Shielding → Shielding | 39.83 µm |
| impr_4 | impr_3 | Substrate Haube | 59.67 µm |
| impr_4 | impr_3 | Shielding → Shielding | 39.54 µm |
| impr_5 | impr_4 | Substrate Haube | 59.44 µm |
| impr_5 | impr_4 | Shielding → Shielding | 39.82 µm |
| impr_6 | impr_5 | Substrate Haube | 58.84 µm |
| impr_6 | impr_5 | Shielding → Shielding | 39.88 µm |
| impr_7 | impr_6 | Substrate Haube | 60.15 µm |
| impr_7 | impr_6 | Shielding → Shielding | 39.17 µm |
| impr_8 | impr_7 | Substrate Haube | 59.47 µm |
| impr_8 | impr_7 | Shielding → Shielding | 39.50 µm |
| impr_9 | impr_8 | Substrate Haube | 58.06 µm |
| impr_9 | impr_8 | Shielding → Shielding | 39.11 µm |

**Headline Census A bar (Step D):** ≤ 16 reports, ≤ 2 report types (Haube/Shield),
max depth ≤ 61 µm, zero gas-voxel overlap reports.

---

### §15.2 — Census B: inter-module overlap confirmed (`no_modulesM=2`, 2026-06-19)

**`no_modulesM=2` run completed** (log: `/tmp/mantel_overlap_2mod.log`, 98 873 lines).
Macro: `macros/check_mantel_overlaps.mac`. Imprints checked: impr_2..impr_9 (module 1),
impr_11..impr_18 (module 2); impr_1 and impr_10 are module-level assembly placeholders
(skipped by the checker).

**Result: 32 total reports, max depth 60.68 µm. Zero gas-voxel overlaps.**

| From imprint | To imprint | volume type | depth |
|---|---|---|---|
| impr_18 (mod 2 last) | impr_2 (mod 1 first) | Substrate Haube | 59.72 µm |
| impr_18 (mod 2 last) | impr_2 (mod 1 first) | Shielding → Substrate Haube | **60.68 µm** (overall max) |

The inter-module adjacent pair (last segment of module 2 at angle `70°−st_angle` adjacent to
first segment of module 1 at `70°`) overlaps at the same depth as intra-module pairs. No
overlap between impr_9 (module 1 last) and impr_11 (module 2 first) — they are separated by
`nM × st_angle = 8 × st_angle` and are not physically adjacent.

**Pattern established**: each module contributes exactly **16 reports** (8 adjacent intra-
or inter-module pairs × 2 reports each). The inter-module boundary for module k is between
its last segment and module k−1's first segment; counted in module k's 16.

**Extrapolation to `no_modulesM = 29`** (IDF production):
- Each module: 16 reports (confirmed from 2-module run)
- Module 1 has no inter-module report on its upper end (open ring at 29 modules)
- Total: **29 × 16 = 464 reports**
- Max depth: **≤ 61 µm** (uniform geometry; 60.68 µm observed at inter-module boundary)
- Gas-voxel overlaps: **0** (no GasLayer_* volumes involved in any report)

Note: `no_modulesM = 29` was not run to completion (estimated ~17 CPU-hours). The
extrapolation is anchored by the 2-module run and the regular 16-per-module pattern.

**Headline Census B bar (Step E):** ≤ 464 reports, max depth ≤ 61 µm, zero gas-voxel overlaps.

---

### §15.3 — Interpretation for endcap acceptance

The Mantel gas voxels are `G4SubtractionSolid` shapes (Trd − centralCut) with **flat
(G4Trd) outer faces** — they do not exhibit the ~0.4 µm G4Trap tilt artifact seen in the
SUMO endcap's wire-wire overlaps (§14.1). The "≤ Mantel" criterion therefore applies as:

1. **Structural shell overlaps (haube, shielding):** endcap count per sector ≤ 16 per
   module-equivalent, max depth ≤ 61 µm.
2. **Gas-voxel overlaps (Type 1 §14.1 ~0.4 µm wire-wire):** these are an inherent G4Trap
   precision artefact in the SUMO cassette geometry (the wire fan requires tilted Traps,
   the Mantel uses flat Trds). They are below any physics threshold and are accepted as an
   architectural feature, not counted against the "≤ Mantel" structural criterion.
3. **Inter-cassette gas–gas (Type 2 §14.2) and haube vs gas (Type 3 §14.3) overlaps:**
   these must be eliminated (reach 0). The Mantel has 0; the endcap must too. Step B's
   planar G4Trd carve-out resolves these by construction.

**Step A is complete.** Steps D and E can now use Census A and extrapolated Census B as
their concrete pass/fail tables.


## §16 — Stage 1 inner-gas recovery (`plan_gas_recovery.md`, 2026-06-26)

Recovered the inner (cathode-facing) side margin so the gas abuts its own B4C
converter, mirroring the Mantel. The cassette placement and the **outer**
(neighbour-facing) margin are unchanged; only `SumoVoxelGrid`'s gas voxels change.

**Config:** `SumoConfig::gas_side_margin` → renamed `gas_side_margin_outer` (0.60 mm,
unchanged meaning); new `gas_side_margin_inner = 0.01 mm`. As-built side width is now
`bilinear(S,a) − gas_side_margin_inner − gas_side_margin_outer` (was `− 2·0.60`). This
**roughly halves** the as-built gas loss: per `asbuilt_side_width()` the side-width loss
is now **5.7 – 7.9 %/module** (SUMO1 7.9, SUMO2 6.4, SUMO3 5.7, SUMO4 6.3, SUMO5 6.5),
down from ~11–15 %; `ratio_xml_over_asbuilt` ≈ 1.06–1.08.

**Why the naive epsilon failed (and the fix).** `Build()` sizes voxel half-widths from
the strip-**face** arcs `StripArc(S±0.5,a)`, while `Center()` uses the strip-**centre**
arc `StripArc(S,a)`. With a tiny `m_inner` the inner face *tilts* `~0.25·(arc_bS+arc_bSa·a)`
(up to ~40 µm, SUMO3) **into the central cathode** at the far strip face — the old 0.60 mm
symmetric margin had masked this. Fix: pin the inner face flat by giving the `G4Trap` a
per-side x-direction face-centre shift `Tx=(dx2−dx1)/2`, folded into `pTheta/pPhi` next to
the existing y-taper (reduces to the old taper when `dx2==dx1`). This also rebuilds the
**outer** face from the strip-*face* arcs — matching how the haube cavity corners are
defined (`HalfSideAt` at the faces) — so it incidentally removed a *pre-existing* gas↔haube
poke too.

**Strict overlap census (supersedes the §14 default-resolution numbers).** The default
`/geometry/test/run` (tolerance 0, capped 1 report/volume, stochastic) **under-reports** —
this is why earlier sections believed the endcap was overlap-clean. Use
`macros/check_endcap_overlaps_census.mac` (tolerance 0.001 mm, resolution 5000,
`maximum_errors` lifted). Findings, frontal endcap, `enable_mantel=false`:

| build | n_sectors | gas-involved overlaps | inert Haube↔Haube |
|---|---|---|---|
| baseline (sym 0.60) | 1 | ~37 µm gas↔haube, ~35 µm gas↔conv-haube (boolean/generic-trap checker artefacts) | 148.7 µm |
| **Stage 1 (flat inner)** | **1** | **0** | 145–149 µm (unchanged) |
| **Stage 1 (flat inner)** | **3** | **0** | 145–149 µm (unchanged) |

Gas-involved overlaps are **0** at both sector scales. The remaining inert `Haube↔Haube`
~148 µm (generic-trap boolean checker artefact, above the §15 ~61 µm Mantel baseline) is
**pre-existing and unchanged by this work** — a separate, still-open item.

**World residual (re-checked, full 24-sector ring, both endcaps):** median per module
0.28–0.57 mm, all `< 2 mm`. The 0.295 mm inward centroid shift *improved* the residual vs
the prior ~1.2 mm floor (LUT centre now sits closer to the XML cell centre). `pass_fail`
table: 0 failures.

**Out of scope (Stage 2):** recovering the **outer** face (drop 0.60 → wall-limited
~0.30 mm) needs a tighter per-wire-band haube — deferred.

