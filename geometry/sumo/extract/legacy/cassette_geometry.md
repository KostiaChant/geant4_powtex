# SUMO Cassette Geometry — analytic shape fit (superseded)

> **Historical.** The analytic shape model documented here was retired in commit `1da041c`
> (2026-07-28), when the C++ moved to exact trilinear subdivision of the 8-corner envelope.
> None of the fields below (`strip_step`, `wire_step`, `gas_height_*`, `strip_arc_*`) exist
> in `include/DetectorConfig.hh` any more. Kept as the record of how the cassette shapes
> were first characterised. See [`../endcap_geometry.md`](../endcap_geometry.md) for the
> current recipe and [`../../README.md`](../../README.md) for the folder map.

## Overview

Physical dimensions of the 5 SUMO cassette types derived from
`POWTEXsumo.xml` (Mantid IDF, A. Houben 2019) via streaming parse and linear
fits on hexahedron face-centroid measurements.  All values in **mm** (×1000
from metres).  Material thicknesses (same as Mantel): `Althick = 0.300 mm`,
`Bthick = 0.0011 mm`.

Machine-readable parameters are in [`sumo_cassette_params.json`](sumo_cassette_params.json).
The notebook [`cassette_analysis.ipynb`](cassette_analysis.ipynb) contains the
full analysis with embedded plots — and is what actually **produced** that JSON.
`sumo_cassette.py` implements only the single-variable linear `strip_arc` fit, not the
bilinear `strip_arc_bilinear` or the `shape_ratio_*` fields tabulated in §5, so re-running
the script would not reproduce the committed JSON.

### `sumo_cassette_params.json` schema

```json
{
  "_provenance": { "source_xml": "...", "units": "mm", "Althick_mm": ..., "Bthick_mm": ... },
  "SUMO1": {
    "N": 1,
    "cassettes_per_module": 2,
    "n_strips": 16,
    "n_wires": 16,
    "strip_step_mm":        <centre-to-centre pitch in strip (S) direction>,
    "wire_step_mm":         <centre-to-centre pitch in wire (a) direction>,
    "side_step_mm":         <centre-to-centre pitch in e (side) direction>,
    "gas_height_0_mm":      <hexahedron gas_height at S=0 [mm]>,
    "gas_height_slope_mm":  <d(gas_height)/dS [mm/strip]>,
    "strip_arc_0_mm":       <hexahedron strip_arc at a=0, S=0 [mm]>,
    "strip_arc_slope_mm":   <d(strip_arc)/da at S=0 [mm/wire]>,
    "strip_arc_bilinear":   {"b0":..,"bS":..,"ba":..,"bSa":..},
    "depth_mean_mm":        <mean hexahedron depth [mm]>,
    "depth_std_mm":         <std of depth across all voxels>,
    "Alz_s_mm":             <Al haube strip half-depth>,
    "Alx1_s_mm":            <Al haube gas_height half-width at near strip face>,
    "Alx2_s_mm":            <Al haube gas_height half-width at far strip face>,
    "Aly1_s_mm":            <Al haube strip_arc half-width at near wire face>,
    "Aly2_s_mm":            <Al haube strip_arc half-width at far wire face>,
    "shape_ratio_depth":    <median xml/model for depth>,
    "shape_ratio_gas_height": <median xml/model for gas_height>,
    "shape_ratio_strip_arc":  <median xml/model for strip_arc>
  }
}
```

---

## §1 — Corrected XML name encoding

The PLAN.md name encoding `SUMO{N}C0N{MMM}S{SSS}a{AAA}e{E}` was partly wrong.
Verified in the XML:

| Field | Value | Meaning |
|---|---|---|
| `N` (1–5) | varies | SUMO module type (1=innermost, 5=outermost) |
| `C0` | **constant literal** | Endcap side (C0/C1) is in the idlist, not the geometry type name |
| `N{NNN}` | **constant literal** (N000 or N005) | Phi copies come from `<locations n-elements="24">`, not this field |
| `S` (0–15) | varies | Strip index within one cassette side |
| `a` (0–15) | varies | Wire (depth) index |
| `e` (0..2·cass−1) | varies | **Combined** cassette-and-side index: cassette k = e-planes {2k, 2k+1} |

The `e` field is **not** a simple 2-value cathode-side flag; it runs from 0 to
2·cassettes−1 per module type (4/6/8/12/16 for SUMO1–5), jointly encoding
cassette index and cathode side.

**Phi copies:** 24 copies about the x-axis, sweeping from −60° to +216° in
steps of 12° per copy:
```xml
<locations n-elements="24" rot="-60.000000" rot-end="216.000000"
           axis-x="1.0" axis-y="0.0" axis-z="0.0"
           name="N0" name-count-start="0"/>
```
This is identical for all five SUMO module types.

---

## §2 — Voxel-grid topology (linear, not angular fan)

Unlike the Mantel (which uses an angular fan — `GLx[i] = dist_det·tan(i·dθ)`),
the SUMO cassette is a **linear trapezoidal prism**.  All three dimension fits
have residuals ≤ 0.002 mm.

**Axes in cassette-local Mantid frame:**
- **Strip direction (S index):** mostly along world x (beam axis), pitch
  constant per module type.
- **Wire direction (a index):** mostly along world y (radial from beam axis),
  pitch constant per module type.
- **Side direction (e index):** mostly along world z, pitch ≈ side_step.

**No tilt correction** (`izz/cos(i·dθ)`) is needed — the depth is constant
(unlike the Mantel where depth face-centroid increases with strip index due to
pTheta tilt).

---

## §3 — Voxel count and cassette structure

512 voxels per cassette = 16 strips × 16 wires × 2 sides.

| SUMO type | Cassettes per module | Total voxels per module |
|---|---|---|
| SUMO1 | 2 | 1 024 |
| SUMO2 | 3 | 1 536 |
| SUMO3 | 4 | 2 048 |
| SUMO4 | 6 | 3 072 |
| SUMO5 | 8 | 4 096 |

**Total across all 5 types:** 11 776 voxels per endcap.

---

## §4 — Gas voxel dimensions (hexahedron face-centroid method)

Notation matches `geometry/surface/comparison_notes.md` ("Method", *Shapes*):

| Dimension | What it measures | Varies with |
|---|---|---|
| `depth` | Front/back face centroid distance (strip pitch direction) | Constant ✓ |
| `gas_height` | Bottom/top face centroid distance (wire direction half-widths) | S (strip) ✓ |
| `strip_arc` | Left/right face centroid distance (side separation) | a (wire) and S (bilinear) |

`depth` ≈ `strip_step` (constant per module type).

**Linear fits (single-direction):**
- `gas_height(S) = gas_height_0 + gas_height_slope · S` (rms residual < 0.002 mm)
- `strip_arc(a) = strip_arc_0 + strip_arc_slope · a` at S=0 (rms < 0.002 mm)

**Bilinear fit for `strip_arc(S, a)`:**
`strip_arc = b0 + bS · S + ba · a + bSa · S · a` (rms < 0.003 mm for all types)

The bilinear `bSa` interaction term reveals that the cassette is
**doubly trapezoidal**: it tapers in both transverse directions simultaneously,
with the taper rate in the strip_arc direction itself varying along the strip
axis.  This is a difference from the Mantel where only one transverse
dimension tapers.

---

## §5 — Per-module-type parameters

All 5 SUMO module types have **distinct** cassette geometries (resolves the
first risk-table row from PLAN.md).

### Pitch measurements (from `<location>` centres)

| Module | Cassettes | strip_step (mm) | wire_step (mm) | side_step (mm) |
|---|---|---|---|---|
| SUMO1 | 2 | 16.031 | 6.042 | 5.504 |
| SUMO2 | 3 | 16.604 | 6.227 | 7.399 |
| SUMO3 | 4 | 17.485 | 6.693 | 8.539 |
| SUMO4 | 6 | 18.564 | 7.204 | 7.882 |
| SUMO5 | 8 | 20.254 | 7.772 | 7.777 |

### Linear gas_height model (gas_height direction, varies with S)

| Module | gas_height_0 (mm) | gas_height_slope (mm/strip) | Range S=0..15 |
|---|---|---|---|
| SUMO1 | 6.041 | 0.130585 | 6.041 → 7.999 |
| SUMO2 | 6.229 | 0.133804 | 6.229 → 8.236 |
| SUMO3 | 6.693 | 0.149546 | 6.693 → 8.936 |
| SUMO4 | 7.203 | 0.158596 | 7.203 → 9.582 |
| SUMO5 | 7.772 | 0.172857 | 7.772 → 10.365 |

### Bilinear strip_arc model `strip_arc(S, a) = b0 + bS·S + ba·a + bSa·S·a`

| Module | b0 (mm) | bS (mm/strip) | ba (mm/wire) | bSa (mm/strip·wire) | rms (mm) |
|---|---|---|---|---|---|
| SUMO1 | 5.5060 | −0.018562 | 0.312821 | 0.0069035 | <0.003 |
| SUMO2 | 7.3961 | +0.061786 | 0.215749 | 0.0045658 | <0.003 |
| SUMO3 | 8.5390 | +0.104455 | 0.167504 | 0.0037418 | <0.003 |
| SUMO4 | 7.8808 | +0.113577 | 0.115324 | 0.0025262 | <0.003 |
| SUMO5 | 7.7766 | +0.123933 | 0.088211 | 0.0019512 | <0.003 |

### Depth

| Module | depth_mean (mm) | depth_std (mm) |
|---|---|---|
| SUMO1 | 16.012 | 0.010 |
| SUMO2 | 16.588 | 0.011 |
| SUMO3 | 17.459 | 0.012 |
| SUMO4 | 18.533 | 0.014 |
| SUMO5 | 20.227 | 0.014 |

---

## §6 — Derived outer Al trapezoid half-dimensions

Derived via the same carve-out chain as `MantelDetectorBuilder.cc:40–179`:
- `izz = strip_step − 0.1 mm` (voxel depth, −0.1 mm gap)
- `Gz = strip_step × n_strips / 2` (gas half-depth in strip direction)
- `Bz = Gz + Bthick`,  `Alz = Bz + Althick`
- `Gx1 = xx1 + Bthick + 1.5·Althick` (gas half-width at near strip face)
- `Alx1 = Gx1 + (Bthick + Althick)/cos(θ_x)` where `θ_x = atan((Gx2−Gx1)/(2·Gz))`
- Same chain for Aly (strip_arc direction, using wire-direction active-gas widths)

**Coordinate convention** (cassette-local frame, to be confirmed in Step 4):
- `Alz_s` = half-depth along strip axis (= x in world for backward endcap)
- `Alx1_s, Alx2_s` = gas_height direction half-widths (near/far strip face)
- `Aly1_s, Aly2_s` = strip_arc direction half-widths (near/far wire face)

| Module | Alz_s (mm) | Alx1_s (mm) | Alx2_s (mm) | Aly1_s (mm) | Aly2_s (mm) |
|---|---|---|---|---|---|
| SUMO1 | 128.547 | 6.728 | 10.906 | 6.103 | 16.110 |
| SUMO2 | 133.132 | 6.914 | 11.196 | 8.040 | 14.950 |
| SUMO3 | 140.181 | 7.370 | 12.156 | 9.207 | 14.570 |
| SUMO4 | 148.814 | 7.876 | 12.951 | 8.576 | 12.264 |
| SUMO5 | 162.329 | 8.438 | 13.969 | 8.485 | 11.306 |

---

## §7 — Shape comparison (self-consistency)

| Module | ratio_depth | ratio_gas_height | ratio_strip_arc |
|---|---|---|---|
| SUMO1 | 0.99982 | 0.99996 | 1.01880 |
| SUMO2 | 0.99982 | 0.99984 | 1.07797 |
| SUMO3 | 0.99978 | 0.99993 | 1.10031 |
| SUMO4 | 0.99983 | 1.00002 | 1.11317 |
| SUMO5 | 0.99979 | 1.00000 | 1.12281 |

- **depth, gas_height**: < 0.02% (excellent, within measurement noise).
- **strip_arc**: 2–12% systematic over-estimate.  Cause: the S=0 linear fit
  gives the *minimum* strip_arc at each a value; averaging over all S in the
  shape comparison finds higher mean values (especially at high a where the
  bilinear bSa term is large).  The bilinear model (§5) captures the 2D
  dependence with rms < 0.003 mm.

---

## §8 — Open questions for Step 2 and beyond

1. **Orientation of `Alz_s`, `Alx_s`, `Aly_s` in the cassette-local G4 frame.**
   The Mantid IDF places each cassette via a rotation chain
   (`SUMO{N}rot` = `Ry(90°) @ Rx(−90°)` + azimuthal sweep).  The exact mapping
   of (strip, wire, side) axes onto Geant4 (x, y, z) must be confirmed in Step 2
   from the `<rot>` element chain.

2. **Doubly-trapezoidal geometry in Geant4.**  The bilinear `strip_arc(S, a)`
   means the cassette is not a simple `G4Trd`.  Step 4 must decide whether to
   use `G4GenericTrap` (8 arbitrary vertices) or a `G4Trd` approximation at the
   mid-S plane.

3. **Forward vs backward endcap.**  Both share the same geometry types in the
   XML (`type="SUMO{N}rot"`); the distinction is in the idlist
   (`idSumo{N}C0N018` vs `idSumo{N}C1N018`).  Confirm in Step 2 whether they
   are related by a simple z-flip or require an independent placement.

4. **e-side ordering.**  `e=0` is the first cathode side (e even) and `e=1` the
   second (e odd) within cassette k.  The physical left/right interpretation
   (positive vs negative z in the side direction) must be confirmed in Step 2
   from the rotation chain.

---

*Analysis performed in `cassette_analysis.ipynb` (kernel: `powtex-venv`).*  
*Machine-readable output: `sumo_cassette_params.json` — input for Step 2.*
