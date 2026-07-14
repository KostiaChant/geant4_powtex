# Endcap Geometry from the SUMO xlsx — Provenance and Shape-Fidelity Notes

## Purpose

Extracted from `geometry/sumo/SUMO_files_review.md` (2026-07-13 CDT-files
review) — geometry-only content, kept for a future session reworking the
endcap voxel-geometry extraction. Resolution, material/gas, and
`analysis/`-side findings from that review are intentionally omitted here;
see the source document if that context is needed.

Interactive verification of every claim below lives in
[`verify/sumo_provenance_and_shape.ipynb`](verify/sumo_provenance_and_shape.ipynb)
and
[`verify/reconstruct_voxelmap_from_xlsx.ipynb`](verify/reconstruct_voxelmap_from_xlsx.ipynb)
(kernel `powtex-venv`), with reusable functions in
[`verify/reconstruct_from_xlsx.py`](verify/reconstruct_from_xlsx.py).

## 1. The xlsx is the source of `POWTEXsumo.xml`

`POWTEX SUMOx - Voxelpositionen Rev 04.12.2018.xlsx` (C. J. Schmidt / "Martin2",
2017–2018) tabulates, per SUMO module, the local voxel coordinates, a per-module
rotation matrix, and an origin translation, and computes the resulting voxel
positions in the CDT **global frame (beam = +x)**. Those global voxel positions
are *identical* to the `<location>` values in `POWTEXsumo.xml`.

`POWTEXsumo.xml` stores those same beam=x coordinates and wraps them with the
`SUMO{N}rot` rotation `R_SUMOROT = Ry(+90°)·Rx(-90°)` to convert CDT's beam=x
convention into Mantid's beam=z convention. The existing pipeline
(`sumo_xml.py → sumo_placement.py → endcap_placement.json → DetectorConfig.hh`)
is therefore already grounded in this exact CDT data.

### Verification (all 5 modules)

For each module, the xlsx "Hexahedron Schwerpunkt (global)" of voxel
(plane 0, wire 0, MKS 0) vs the corresponding `POWTEXsumo.xml` voxel
`SUMO{N}C0N###S000a000e0` `<location>`:

| SUMO | xlsx global centroid (mm) | XML `<location>` (mm) | Δ |
|------|---------------------------|-----------------------|-----|
| 1 | (-868.7292, 131.3764, 30.8839) | (-868.73, 131.38, 30.88) | < 0.01 |
| 2 | (-874.6140, 236.3266, 59.0666) | (-874.61, 236.33, 59.07) | < 0.01 |
| 3 | (-879.9273, 346.9929, 89.2240) | (-879.93, 346.99, 89.22) | < 0.01 |
| 4 | (-881.6706, 468.4127, 122.1690) | (-881.67, 468.41, 122.17) | < 0.01 |
| 5 | (-880.4194, 605.6591, 158.7104) | (-880.42, 605.66, 158.71) | < 0.01 |

(The residual is pure XML rounding: the IDF stores metres to 5 decimals.)

### Corollaries

- The xlsx is **not more accurate** than the XML — same numbers (in its
  reference-voxel tables; its Table-3 envelope additionally carries two
  transcription defects, §3 below). It is slightly
  *less* resolved: its azimuthal origin is explicitly open
  (`"Phi-Winkel = 0 muss noch festgelegt werden"`), whereas the XML fixed it to
  φᵢ = −60° + i·12°, i = 0…23. The XML supersedes the xlsx.
- The ~0.3–0.6 mm placement residual documented in
  [`verify/endcap_comparison_notes.md`](verify/endcap_comparison_notes.md) comes
  from the C++ `SumoVoxelGrid` **shape approximation**, not from the placement
  *source*. The xlsx's per-module rotation matrices cannot reduce it (see below).
  What that shape approximation actually misses is the per-cassette **wire-pitch
  fan** — see §2.
- The xlsx confirms the C++ forward/backward-endcap convention: its
  `Backward [0] / Forward [1]` flag with "Drehung um 180° um Y" matches
  `EndcapDetectorBuilder`'s `Ry(180°)` rear-endcap flip.

### The per-module rotation matrices are redundant (verified)

Each `Sumo{N}` sheet carries a 3×3 rotation matrix (rows Xg/Yg/Zg) and a
translation (`Verschiebungsvektor`) mapping module-local voxel coordinates into
the CDT global frame. Applying them to the tabulated local voxel reproduces the
xlsx **global** voxel position — which equals the `POWTEXsumo.xml` `<location>` —
to **0.0000 mm** for all five modules:

| SUMO | `R·local + t` (mm) | xlsx global = XML (mm) | max\|Δ\| |
|------|--------------------|------------------------|---------|
| 1 | (-868.729, 131.376, 30.884) | (-868.729, 131.376, 30.884) | 0.0000 |
| 2 | (-874.614, 236.327, 59.067) | (-874.614, 236.327, 59.067) | 0.0000 |
| 3 | (-879.927, 346.993, 89.224) | (-879.927, 346.993, 89.224) | 0.0000 |
| 4 | (-881.671, 468.413, 122.169) | (-881.671, 468.413, 122.169) | 0.0000 |
| 5 | (-880.419, 605.659, 158.710) | (-880.419, 605.659, 158.710) | 0.0000 |

So each matrix is, by construction, only the transform that regenerates voxel
positions already present in the XML. Three reasons they cannot help the C++:

1. **Redundant data** — they reproduce the exact coordinates the pipeline already
   ingests (0.0000 mm above).
2. **Wrong granularity** — there are 5 matrices, one per *module*; the C++ places
   23 *cassettes*, each with its own `(R, t)` in `cassette_placement_table.json`
   (cassettes fan out *within* a module). The xlsx puts that fanning in the
   module-local voxel coords, not the rotation, so these matrices cannot replace
   the per-cassette table.
3. **Cannot reduce the residual** — placement/orientation is already essentially
   exact; the residual is the `SumoVoxelGrid` shape approximation, which a
   different orientation source cannot affect.

Marginal upside: the xlsx rotation is derived from CAD axis-reference points
(`Main` sheet `Xs/Ys/Zs`), so it is an *independent* sanity anchor for
`R_SUMOROT` + module orientation — but since the voxel cloud is the same CAD
data, it confirms self-consistency rather than adding a new constraint.

## 2. Cassette shape fan — cassettes are **not** identical (input for the geometry-refit session)

> **Parsing caveat (important).** In the Mantid IDF each voxel has a **~0-centred
> `<hexahedron>`** (its *shape*, mm) **and** a separate **`<location>`** (its
> *position* in the module frame). The real voxel = `location + hexahedron`. Any
> analysis that reads the hexahedron alone silently discards all positional
> information and gives wrong conclusions — parse both.

### Finding

- **Cassettes within a SUMO module are not rigid copies of one another.** A
  best-fit rigid transform (Kabsch) from cassette 0 onto cassette *k* leaves a
  residual that grows **linearly** with cassette index — i.e. each cassette is a
  progressively different shape, tiling the module space (an even division,
  exactly the CDT inner-voxel derivation principle):

  | Module | rigid residual at outer cassette (rms / max, mm) |
  |---|---|
  | SUMO1 | 0.55 / 1.97 |
  | SUMO2 | 1.04 / 3.08 |
  | SUMO3 | 1.15 / 3.48 |
  | SUMO4 | 1.36 / 4.21 |
  | SUMO5 | 1.64 / 5.19 |

- **The fanned dimension is the wire pitch** (the anode-wire, `a`-index /
  gas-height direction). Voxel-centre spacing along the wire direction grows
  monotonically with cassette index; strip pitch and the inter-plane cathode gap
  are constant to <0.1 %:

  | Module | wire pitch c0 → cN (mm) | across module | slope d(pitch)/dk (mm/cassette) |
  |---|---|---|---|
  | SUMO1 | 7.020 → 7.065 | +0.6 % | +0.045 |
  | SUMO2 | 7.231 → 7.387 | +2.2 % | +0.078 |
  | SUMO3 | 7.814 → 7.951 | +1.8 % | +0.046 |
  | SUMO4 | 8.392 → 8.616 | +2.7 % | +0.045 |
  | SUMO5 | 9.068 → 9.377 | +3.4 % | +0.044 |

  (These are 3-D centre-to-centre spacings, a proxy for `SumoModuleConfig::wire_step`;
  the % *trend*, not the absolute value, is the result. The pitch growth
  accumulates over 16 wires to a ~4.6 mm displacement at wire 15 of the outer
  cassette (SUMO5, notebook §3) — consistent in magnitude with the ~5 mm max
  rigid residual above.)

- **This is the documented shape-model residual.** The current C++ builds **one**
  `SumoVoxelGrid` per module (shared shape) placed at per-cassette `(R,t)`. Sharing
  one shape forces one wire pitch on all cassettes, so the fan cannot be
  represented and shows up as the documented ~0.3–0.6 mm module-average residual
  (roughly half the outer-cassette rms above: ~0.3 mm for SUMO1 up to ~0.8 mm
  for SUMO5, the latter slightly above the documented band). **No amount of
  `(R,t)` / placement tuning can
  remove it** — placement is already handled; the fixed *shape* is the wrong knob.

### For the analytic-style refit (next session — do **not** change geometry now)

- **Where:** `include/DetectorConfig.hh` (`SumoModuleConfig`) and
  `src/endcap/SumoVoxelGrid.cc` / `include/endcap/SumoVoxelGrid.hh`.
- **Change:** make the **wire-direction scale cassette-index-dependent** —
  `wire_step(k) = wire_step_0 + k·wire_step_slope` (and the `gas_height` model,
  which is the same wire direction). Keep `strip_step`, `side_step`, and the
  cathode/side geometry per-module (they don't fan). Because the fan is ~linear
  in *k*, two endpoints (or base + slope) per module reproduce it; the slopes
  above are the starting values.
- **Placement co-derivation:** the per-cassette `(R,t)` in
  `geometry/sumo/extract/cassette_placement_table.json` was Kabsch-fit against the
  *shared* shape. Once the shape becomes per-cassette, re-run
  `extract_cassette_table.py` so `(R,t)` and the new per-cassette shape are fit
  together — otherwise the placement will partly compensate for the (now removed)
  shape error.
- **Exact alternative:** if sub-0.1 mm fidelity is wanted, skip the analytic fan
  and build each cassette's voxels from the exact `location + hexahedron` corners
  via `G4GenericTrap` (faces are planar to ~0.01 mm — see notebook §4). This is
  the 11,776-solid exact route; the linear-`wire_step(k)` route above is the
  cheap ~95 % option that keeps the shared-solid economy.
- **Scope check:** the fan is sub-mm per cassette on a detector at ~1 m and the
  analysis re-bins into discrete wire/strip cells — treat this as a fidelity
  refinement, not a correctness fix, and decide against that cost/benefit.

## 3. Reconstructing the XML voxel map from the xlsx — and three workbook defects it exposes

§1 verified that *one* reference voxel per module matches the XML. This section
extends that to **all 11,776 voxels — centers *and* shapes** — by reconstructing the
XML voxel map from the xlsx alone, and uses the reconstruction as a cross-check. Full derivation
(kernel `powtex-venv`) in
[`verify/reconstruct_voxelmap_from_xlsx.ipynb`](verify/reconstruct_voxelmap_from_xlsx.ipynb);
reusable functions in
[`verify/reconstruct_from_xlsx.py`](verify/reconstruct_from_xlsx.py)
(run it to print the residual tables below).

### The model — trilinear subdivision of the 8 envelope corners

Each `Sumo{N}` sheet tabulates only the **8 outer corners** of the module's
sensitive volume (`VIL…HAR`, rows 24–31) plus the `Nc × 16 × 16` voxel count — it
does **not** list the interior voxels. The only tiling rule expressible from xlsx
data alone is **trilinear interpolation** of those 8 corners: voxel
`(strip s, wire a, plane e)` center = `trilinear(u,v,w)` with
`u=(s+½)/16, v=(a+½)/16, w=(e+½)/Nc`. The corner octant names map onto the index
cube as **V/H (front/back) → strip**, **I/A (inner/outer) → wire**,
**L/R (left/right) → plane**. No external fit, no `sumo_cassette_params.json`.
The xlsx global frame coincides with the XML reference-sector frame (§1), so no
alignment is needed.

> **Terminology.** The third axis `e` here (and in `reconstruct_from_xlsx.py`,
> `Nc = 4/6/8/12/16`) counts **wire planes** — two per physical cassette
> (`e = 2k, 2k+1`). §2's cassette index `k` counts *physical* cassettes
> (2/3/4/6/8), so §2's per-cassette `wire_step` slope is **2×** the per-plane
> slope of this lattice.

### Key result — the XML voxel *centers* are an exact trilinear lattice

A best-fit trilinear fitted directly to the XML `<location>` values has residual
**0.005 mm mean / ≤ 0.009 mm max for all five types**. So the voxel centers lie
exactly on the ruled (trilinear) lattice — **the §2 wire-pitch fan is not a
deviation from that lattice but part of it**: the growing wire-direction center
spacing is the lattice's bilinear cross-term, and §2 measured the fan from
precisely these center spacings. Consequently the "approximate" xlsx-only
reconstruction is in fact **exact to storage rounding**, and the voxel-center
map is fully recoverable from the workbook.

### The voxel *shapes* are trilinear cells too — the xlsx suffices for the full XML

The XML stores each voxel's shape as a `~0`-centred `<hexahedron>` (8 corner points,
metres) inside `<type is="detector" name="SUMO{N}C0N###S###a###e#">`, plus a
`<location>` (center) in the sibling `<component>`; the true global corner =
`location + hexahedron point`. Those shapes are **not independent data** — each voxel
is the trilinear **cell** of the same 8-corner envelope. Construction (the recipe the
CDT pipeline used; Table 3 is annotated *"vgl. Python-Skript"*):

1. Take the 8 envelope corners `VIL…HAR` (**Table 3**, `Sumo{N}` sheet rows 24–31,
   cols G/H/I).
2. Build the trilinear node lattice `N(i,j,k) = trilinear(env, i/16, j/16, k/Nc)`,
   `i,j = 0…16`, `k = 0…Nc` (uniform "even division" in index space — the CDT
   inner-voxel principle, §2).
3. Voxel `(s,a,e)` is the hexahedron between adjacent nodes `(s…s+1, a…a+1, e…e+1)`;
   its center is the cell center (the trilinear map at `((s+½)/16,(a+½)/16,(e+½)/Nc)`).
4. Convert CDT beam=x → Mantid beam=z with `R_SUMOROT = Ry(90°)·Rx(-90°)`, tile 24
   φ-segments (12° step), flip 180° about Y for forward/backward (§1).

Matching every XML voxel corner (`location + hexahedron`) to the nearest node
(`reconstruct_from_xlsx.shape_residuals`, swap-fixed) reproduces the shapes with **zero
free parameters** — a reproduction, not a fit:

| SUMO | shape residual (mean / max, mm) | # corners |
|---|---|---|
| 1 | 0.007 / 0.015 | 8 192 |
| 2 | 0.007 / 0.015 | 12 288 |
| 3 | 0.007 / 0.015 | 16 384 |
| 4 | 0.435 / 0.463 | 24 576 | (same uniform Table-3 offset as its centers) |
| 5 | 0.007 / 0.015 | 32 768 | (swap-fixed) |

So the entire XML voxel map — **94,208 corner coordinates** — is a trilinear "inflation"
of just **5 × 8 = 40 envelope corner points** (+ the grid counts + the placement
rotations). The non-congruent, wire-pitch-fanning cassettes of §2 are an **emergent**
consequence of the envelope being a general hexahedron rather than a box — not stored
information. *(Corrects an earlier over-conservative reading that the shapes were
"XML-only": that looked at Tables 1/2/4, which carry only the single reference voxel;
the shape data lives in Table 3's envelope. Tables 1/2/4 are redundant for geometry
generation — they document the module-local frame and the rotation matrix.)*

### Three defects in the workbook

Reconstructing from the *as-delivered* envelope corners (before any fit) and
comparing to the XML centers:

| SUMO | envelope-based residual (mean / max, mm) | verdict |
|---|---|---|
| 1 | 0.005 / 0.008 | exact (rounding floor) |
| 2 | 0.005 / 0.008 | exact |
| 3 | 0.005 / 0.008 | exact |
| **4** | 0.435 / 0.459 | **uniform ~0.44 mm origin offset** (all 8 corners shifted by the same vector `(-0.08, -0.32, +0.28)` mm, std 0.01) — benign bookkeeping blemish |
| **5** | 28.9 / **158.2** | **`VIR` and `VAL` cells transposed** — xlsx-`VIR` equals true-`VAL` to 0.00 mm and vice-versa; swapping them makes the module exact (0.005 / 0.008 mm) |

The SUMO5 swap is unambiguous (each cell holds the other's value to sub-0.01 mm — a
copy-paste transposition, not physics) and is the one defect worth flagging upstream;
`reconstruct_from_xlsx.correct_envelope` applies it. The SUMO4 offset is sub-half-mm
on a ~1 m detector re-binned into discrete cells — noted, not corrected.

A third, purely *textual* defect: the Main-sheet construction recipe (rows
68–70) calls its 8 anchor points voxel **"midpoints"** to be divided into **15
equal parts** — but the tabulated anchors are the corner voxels' outer
**corners** (identical to the Table-3 envelope vertices), and a center lattice
divides by 16 with half-cell offsets, including a half-**plane** offset along
the cassette axis that the recipe's two-extreme-planes form ignores (~5 mm for
SUMO1). Followed literally, the recipe lands ~half a cell off everywhere; the
trilinear-cell construction above is the correct reading. (A literal
implementation, `reconstruct_grid_from_xlsx.py`, existed during this review and
was removed as superseded — see the provenance notebook §1d.)

### Bearing on the endcap geometry extraction

This **strengthens §1**: the xlsx is not merely the *source* of five reference
voxels but an independently verifiable source of the entire voxel lattice — centers
*and* shapes. The XML remains authoritative (it fixes φ, §1, and stores everything
at final precision). But it sharpens the §2 refit options: the exact per-cassette
voxel **shapes** are the trilinear cells of the 8-corner envelope, so the "exact
`G4GenericTrap`" route of §2 need not read 11,776 XML hexahedra — it can generate
them analytically from 40 corner points via the construction above. Equivalently,
the linear-`wire_step(k)` fan of §2 is the first-order approximation of that
trilinear cell geometry.
