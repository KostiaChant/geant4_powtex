# Mantel Jalousie Grid vs POWTEXsurface.xml — Implementation Notes

This document records the key logical steps, design decisions, and non-obvious pitfalls that were
needed to build the comparison tooling in `jalousie_grid.py`, `surface_xml.py`, `grid_compare.py`,
and `compare_grids.ipynb`.

---

## 1. Coordinate units

`POWTEXsurface.xml` contains the declaration `<length unit="metre"/>`.  All `x=`, `y=`, `z=`
attributes in `<location>` and `<hexahedron>` are therefore in **metres**.  The C++ code works in
**mm** (Geant4 internal units).  Multiplying every XML coordinate by **×1000** is sufficient — no
additional scaling factor is needed.  The initial suspicion of an extra ×1.42 factor on the radial
depth was a red herring caused by comparing incompatible quantities (see §4 below).

---

## 2. C++ geometry derivation chain

The Python port had to follow the exact derivation order across three source files:

```
include/DetectorConfig.hh   → MantelConfig parameters
src/MantelDetectorBuilder.cc:40–265  → outer haube → converter → gas dimensions
                                      → voxel placement arrays
src/JalousieVoxelGrid.cc:64–68       → per-voxel GLx1/GLx2/GLy1/GLy2/GLz arrays
src/MantelLookupTableWriter.cc:36–152→ world-centre two-rotation formula
```

### Tricky unit caveats in `DetectorConfig.hh`

Several parameters are stored differently from what their names imply:

| Parameter | Stored as | Actual value |
|---|---|---|
| `tilt_theta` | bare degrees (−10.0) | NOT already in radians |
| `init_angleM` | bare degrees (70.0) | NOT already in radians |
| `dthetaM` | `0.469 * deg` → already in radians | 0.008186 rad |

Confusing these causes silent errors because `sin(10)` ≈ −0.54 vs `sin(10°)` ≈ 0.17.

### The `Alz` parameter and LUT version discrepancy

The committed `LookupTablePowtex.txt` was generated with `Alz = 254/2 = 127.0 mm`.
The current `MantelDetectorBuilder.cc` uses `Alz = 255/2 = 127.5 mm`.

This 0.5 mm difference in the half-length propagates into `izz`:
```
izz = 2 * Gz / n_wiresM - 0.1
    = 2 * (Alz - Althick - Bthick) / 16 - 0.1
```
causing a **0.063 mm/step** accumulation in `voxelXXM` and `voxelZZM`, reaching ~1 mm error
at the outermost wire layer.  The Python port faithfully reproduces the *current* code; the LUT
was from an older build.  Diagnosis: back-infer `izz_lut` from the LUT's `vz` column at `(i=1,
j=1)`, then recover `Alz_lut = (izz_lut + 0.1) * n_wiresM / 2 + Althick + Bthick`.

---

## 3. Index mapping `(S, a, e)` ↔ `(strip i, wire j, counter)`

The XML encodes 192 strips as `S = 0..191`.  The C++ models one physical side at a time using
`i = 1..96`.  The mapping hypothesis:

```
S >= 96  →  left side,  i = S − 95   (S=96 → i=1 center, S=191 → i=96 edge)
S <  96  →  right side, i = 96 − S   (S=95 → i=1 center, S=0   → i=96 edge)
wire:  j = a + 1
bank:  e=0 → top bank (counter 1 or 2),  e=1 → bottom bank (counter 3 or 4)
```

The two strip-fan halves are mirror images so they share the same `GLx1/GLx2` magnitudes —
**shape comparison alone cannot distinguish between the two fold candidates**.  The Kabsch
alignment residuals are needed to discriminate, though the large frame-origin mismatch (see §6)
limits their usefulness.

---

## 4. The wire-pitch tilt correction — the most non-obvious finding

**The problem:** XML consecutive-`a` centre spacing at S=0 was ~22.5 mm.  The C++ parameter
`izz` (voxel full radial depth) is 15.8 mm.  Naïve ratio: 1.42 — apparently a genuine geometry
difference.

**The resolution:** the G4Trap representing each voxel has its polar tilt angle set to
`pTheta = i × dtheta`.  For the outermost strip `i = 96`, `dtheta = 0.469°`, so
`pTheta ≈ 45°`.  G4Trap's `pTheta` is the tilt of the **z-axis of the face** relative to the
global z-axis.  This means the **face-centre-to-face-centre vector** is not parallel to z — it
is rotated by `pTheta`.  Therefore the 3D Euclidean distance between consecutive wire-layer
centres is:

```
wire_pitch_3D = izz / cos(i × dtheta)
```

At i=96:  `15.8 / cos(45°) ≈ 22.35 mm`  ↔  XML 22.5 mm  → **ratio ≈ 1.004** (< 0.5%).

This correction applies to both:
- `pitch_comparison()`: uses `izz / cos(i*dtheta)` as the C++ reference for consecutive-`a` spacing.
- `shape_comparison()`: the `depth` dimension of the hexahedron is a face-centre distance, which
  equals `izz / cos(i*dtheta)`, not `izz`.  The comparison code uses `cpp_depth = grid.izz /
  math.cos(i * grid.cfg.dthetaM)`.

---

## 5. Correct dimension extraction from hexahedra

### Wrong approach (first attempt)

Using raw edge vectors between named corners:

```python
strip_arc  = ||rfb - lfb||      # single bottom-front edge
depth      = ||lfb - lbb||      # single left-bottom edge
gas_height = ||lbt - lbb||      # single left edge
```

This gave **inconsistent ratios** across voxels because the hexahedra are **not axis-aligned**
— the faces are tilted by `pTheta`.  A single edge vector mixes two directions.

### Correct approach: face-centre distances

Average the 4 corners of each face to get a face centroid, then take the distance between
opposite face centroids:

```python
left_c   = (lbb + lfb + lft + lbt) / 4
right_c  = (rbb + rfb + rft + rbt) / 4
strip_arc = ||right_c - left_c||          # orientation-independent

front_c = (lfb + rfb + rft + lft) / 4
back_c  = (lbb + rbb + rbt + lbt) / 4
depth   = ||front_c - back_c||

bot_c = (lbb + lfb + rfb + rbb) / 4
top_c = (lbt + lft + rft + rbt) / 4
gas_h = ||top_c - bot_c||
```

This is **invariant to any rotation of the hexahedron** and gives ratios that are stable across
all 6144 voxels.

### C++ reference values for the three dimensions

| XML dimension | C++ reference | Why |
|---|---|---|
| `strip_arc` | `(GLx1[i,j] + GLx2[i,j]) / 2` | average of near and far face strip spans |
| `depth` | `izz / cos(i × dtheta)` | tilt-corrected face-centre distance (§4) |
| `gas_height` | `(GLy1[i,j] + GLy2[i,j]) / 2` | average half-widths (one gas bank) |

Initial mistake: used `cpp_gas_h = 2 × GLy1` (full bank width, ~13.7 mm) while the XML
`gas_height` measured only one bank face-centre span (~7.3 mm ≈ GLy1_mean).  Fixing to the
average of both faces gave ratio ≈ 1.07.

---

## 6. Kabsch alignment limitation

The segment-local frames of C++ and XML have **incompatible origins**:

- C++ `voxelXXM[j]` is measured from the cassette **inner face** (Al haube inner wall), so
  radial coordinates run 8–245 mm.
- XML `<location>` positions in `N040e*` have their origin at the **segment reference point**,
  which is at the sample-to-detector distance (~800 mm from sample).

A Kabsch alignment over all 6144 points converges to a translation that approximately places the
C++ cloud on top of the XML cloud, but the mean residual is ~5 mm because the C++ frame has the
segment-face as origin while the XML frame has the sample-to-segment distance absorbed into its
reference point.  This is **not a geometric discrepancy** — it is a frame-origin difference.

**Consequence:** the Kabsch alignment result is not useful for quantitative comparison.
The shape and pitch comparisons (§4, §5) are the reliable metrics.

---

## 7. XML parsing strategy

`POWTEXsurface.xml` is ~193k lines.  Loading it fully into memory with `ET.parse()` works but
is slow.  `ET.iterparse()` with `elem.clear()` on each `"end"` event keeps memory usage low.

Two types of data are extracted in a **single pass**:

1. **Segment-local centres** from `<type name="N040e*"> → <component type="S###a###e#"> →
   <location x= y= z=>`.  The `current_sae` context variable is set when a `<component>` tag
   whose `type` attribute matches the `S###a###e#` pattern is opened, and consumed when the
   subsequent `<location>` is seen.

2. **Hexahedron shapes** from `<type is="detector" name="S###a###e#"> → <hexahedron> →
   eight corner tags`.  The `in_hexahedron` flag activates on the `<hexahedron>` start event and
   is cleared on the matching `</hexahedron>` end event.

**Pitfall:** the `<location>` tag also appears inside `<hexahedron>` elements (as a child of
`<component>` tags at other hierarchy levels).  Guard with `and not in_hexahedron` when matching
`<location>` for segment-local centres.

---

## 8. Mantid IDF world-coordinate chain

The XML defines a hierarchy of rotations to place the 232 azimuthal segment copies:

```
MErot (nested rotation):
  rot(-90°, x-axis) then rot(-90°, z-axis)
  → R_me = Rz(-90°) @ Rx(-90°)

N040 (azimuthal sweep):
  232 copies, angles from −41.625° to 218.25° about the x-axis
  step = (218.25 − (−41.625)) / 231 = 1.125° per copy
```

To reconstruct world centres: apply `R_me` to all 6144 segment-local positions, then for each
of the 232 copies apply `Rx(angle_i)`.

**Pitfall:** the Mantid axis convention uses the **x-axis** for the azimuthal sweep (beam = z,
up = y), which differs from the Geant4 convention where the module sweep uses **z-rotations**.
Applying the wrong rotation axis gives a completely wrong barrel shape.

---

## 9. Final comparison results

| Dimension | Median ratio (XML / C++) | Interpretation |
|---|---|---|
| Strip arc | ~0.998 ± 0.005 | < 1% agreement |
| Radial depth | ~0.988 ± 0.014 | < 1.2% agreement (after tilt correction) |
| Gas bank height | ~1.071 ± 0.016 | 7% larger in XML — genuine design difference |

The 7% gas-bank height discrepancy is real: the 2017 Mantid IDF (A. Houben) specifies a taller
gas bank than the current Geant4 C++ geometry.  All other dimensions agree at the < 2% level,
confirming the unit conversion (×1000) is the only scaling factor needed.

---

## 10. Files created

| File | Purpose |
|---|---|
| `geometry/jalousie_grid.py` | Pure-Python port of C++ geometry (mm); validates against LUT |
| `geometry/surface_xml.py` | Streaming parser for POWTEXsurface.xml; outputs mm DataFrames |
| `geometry/grid_compare.py` | Dimension extraction, pitch analysis, Kabsch alignment |
| `geometry/compare_grids.ipynb` | Presentation notebook (kernel `powtex-venv`) |
