# SUMO Endcap Geometry — Step 2 Master Reference

This document describes how the 5 SUMO cassette types are assembled into modules
and placed in the two endcap detectors.  It is the master reference for Steps 3
(refactor) and 4 (C++ implementation) of `PLAN.md`.

All numbers are derived from `POWTEXsumo.xml` (Mantid IDF, A. Houben 2019) by
the analysis in `module_placement.ipynb` and `sumo_placement.py`.  The Step 1
cassette trapezoid parameters are in `sumo_cassette_params.json` and documented
in `cassette_geometry.md`.

---

## §1 — Coordinate system

```
POWTEXsumo.xml <defaults>:
  <length unit="metre"/>
  <angle unit="degree"/>
  <along-beam axis="z"/>
  <pointing-up axis="y"/>
  handedness: right
```

This is **the same frame as Geant4** (beam = z, up = y, right-handed).
All XML lengths are in metres; multiply by 1000 for mm (Geant4 internal units).

The sample sits at the world origin (0, 0, 0).

---

## §2 — Top-level instrument components

```xml
<!-- Forward endcap (C0): 5 components, one per SUMO type -->
<component name="forwardSumo1" type="SUMO1rot" idlist="idSumo1C0N018"> <location /> </component>
...
<component name="forwardSumo5" type="SUMO5rot" idlist="idSumo5C0N018"> <location /> </component>

<!-- Backward endcap (C1): same 5 types, with Ry(180°) flip -->
<component name="backwardSumo1" type="SUMO1rot" idlist="idSumo1C1N018">
  <location rot="180" axis-x="0" axis-y="1" axis-z="0" />
</component>
...
```

Key points:
- Both endcaps reuse the same `SUMO{N}rot` type definitions.
- Forward endcap (`C0`) is placed at the world origin with no rotation.
- Backward endcap (`C1`) applies an additional **Ry(180°)** — 180° rotation about
  the world y-axis — which reflects the module across the y-axis and flips z.
- There is **no explicit z-translation**: the z-offset of the endcap (≈ ±864 mm
  to the near face) comes entirely from the cassette positions themselves.

---

## §3 — Rotation chain: cassette-local → world

### 3.1 `SUMO{N}rot` type (identical for all five module types)

```xml
<type name="SUMO1rot">
  <component type="SUMO1">
    <location>
      <rot val="90" axis-x="0" axis-y="1" axis-z="0">   <!-- outer Ry(+90°) -->
        <rot val="-90" axis-x="1" axis-y="0" axis-z="0"/> <!-- inner Rx(-90°) -->
      </rot>
      <facing x="0.0" y="0.0" z="0.0"/>
    </location>
  </component>
</type>
```

In Mantid IDF the inner `<rot>` is applied first, giving:

```
R_SUMOROT = Ry(+90°) @ Rx(-90°)
          = ⎡ 0  -1   0 ⎤
            ⎢ 0   0   1 ⎥
            ⎣-1   0   0 ⎦
```

Axis mappings (verified numerically in `sumo_placement.py`):

| Local axis | World axis |
|---|---|
| local **+x** (cassette strip depth, dominant coordinate ≈ −870 mm from origin) | world **−z** |
| local **+y** (wire direction) | world **−x** |
| local **+z** (side direction) | world **+y** |

Because local-x → world(−z), a cassette at local x = −870 mm maps to world
z = +870 mm after `R_SUMOROT`.  This places the **forward endcap at positive z**.

### 3.2 Phi sweep

```xml
<type name="SUMO1">
  <component type="Sumo1N018">
    <locations n-elements="24" rot="-60.000000" rot-end="216.000000"
               axis-x="1.0" axis-y="0.0" axis-z="0.0"
               name="N0" name-count-start="0"/>
  </component>
</type>
```

`axis-x="1.0"` refers to the x-axis of the **SUMO{N}** component frame.  After
`R_SUMOROT`, SUMO{N}'s local x-axis maps to world **−z** (beam-backward).
Rotating by phi_i about this axis sweeps modules azimuthally around the beam.

The 24 phi copies are at:
```
phi_i = −60° + i × 12°    for i = 0, 1, …, 23
```
spanning from −60° to +216° (arc = 276°, gap = 84°).  Step = exactly **12°/copy**.

### 3.3 Full world transform

For a voxel at cassette-local position **v** (in mm):

```
Forward endcap (C0):
  v_world = R_SUMOROT @ Rx(phi_i) @ v

Backward endcap (C1):
  v_world = Ry(180°) @ R_SUMOROT @ Rx(phi_i) @ v
```

`Rx(phi_i)` is rotation by phi_i about the cassette-local x-axis (in the SUMO{N}
frame, before R_SUMOROT), and `Ry(180°)` is the additional flip for C1.

### 3.4 Geant4 analog (MantelDetectorBuilder.cc)

The Mantel analogs are:
- `rotateZ(st_angle * seg)` for segment placement → **`rotateX(phi_i)`** for SUMO phi sector
- `rotateZ(init_angleM + mod * nM * st_angle)` for module copies → **phi_i already covers all 24 sectors** (no second loop)
- Fixed orientation of segments → **R_SUMOROT applied once** as a G4RotationMatrix

---

## §4 — Phi tiling parameters

| Parameter | Value |
|---|---|
| `n_phi_sectors` | 24 |
| `phi_step_deg` | 12.0° |
| `phi_start_deg` | −60.0° |
| `phi_end_deg` | +216.0° |
| Phi axis | SUMO{N} local x (= world −z after R_SUMOROT) |
| Total arc | 276° (84° gap) |
| World phi of sector-0 centroid (SUMO1) | ≈ −135.9° |

World azimuthal angle **decreases** by 12° per phi step (copies go clockwise
when viewed from +z, because the rotation axis is −z).

---

## §5 — Endcap axial positions (sample at z = 0)

| Quantity | Forward (C0) | Backward (C1) |
|---|---|---|
| z near face (S = 0 mean) | **+864 mm** | **−864 mm** |
| z centre (all-voxel mean) | **+988 mm** | **−988 mm** |
| z far face (S = 15 mean) | **+1112 mm** | **−1112 mm** |

- Strip depth spans ≈ 248 mm along the beam axis.
- Forward and backward are exactly equal-and-opposite: `Ry(180°)` is the only difference.
- There is **no independent z-offset parameter** in the XML — the endcap position
  is fully determined by the cassette dimensions and `R_SUMOROT`.

---

## §6 — Per-module type: radial and axial extent

Values for the **forward endcap, phi=0 reference sector**.

| Module | Cassettes | z_near [mm] | z_far [mm] | r_inner [mm] | r_outer [mm] | strip_tilt [°] |
|---|---|---|---|---|---|---|
| SUMO1 | 2 | 868 | 1105 | 132 | 256 | 3.5 |
| SUMO2 | 3 | 870 | 1111 | 242 | 398 | 10.5 |
| SUMO3 | 4 | 870 | 1116 | 358 | 552 | 17.8 |
| SUMO4 | 6 | 865 | 1114 | 484 | 720 | 25.1 |
| SUMO5 | 8 | 857 | 1111 | 626 | 913 | 32.5 |

SUMO1 is innermost (closest to beam), SUMO5 is outermost.

**Strip-depth tilt**: the angle between the strip-pitch direction and the beam
z-axis increases with module type (3.5° → 32.5°).  Inner cassettes point nearly
along the beam; outer cassettes tilt strongly toward the radial direction.
This tilt emerges from the trapezoid geometry — no separate tilt parameter
needs to be stored in `SumoConfig`.

---

## §7 — Cassette arrangement within each module

Cassette k (0-based) occupies e-planes {2k, 2k+1} in the XML.
Cassettes are stacked along the SUMO{N} local y-axis (= world −x in phi=0 sector).

| Module | Cassettes | cassette_pitch [°] | side_step [mm] |
|---|---|---|---|
| SUMO1 | 2 | 4.88 | 5.50 |
| SUMO2 | 3 | 3.54 | 7.40 |
| SUMO3 | 4 | 2.74 | 8.54 |
| SUMO4 | 6 | 1.86 | 7.88 |
| SUMO5 | 8 | 1.42 | 7.78 |

`cassette_pitch` is the mean azimuthal angle between adjacent cassette
centroids (world x-y plane).  `side_step` is from `sumo_cassette_params.json`.

### Cassette centroid positions (phi=0 sector, world frame)

**SUMO1**: k=0 at (r=187 mm, z=985 mm), k=1 at (r=185 mm, z=988 mm)  
**SUMO2**: k=0..2 at r≈311 mm, z = 987, 990, 993 mm  
**SUMO3**: k=0..3 at r≈446 mm, z = 988, 991, 995, 998 mm  
**SUMO4**: k=0..5 at r≈592 mm, z = 983, 986, 988, 991, 994, 996 mm  
**SUMO5**: k=0..7 at r≈758 mm, z = 976, 978, 980, 983, 985, 988, 990, 992 mm  

Full per-cassette tables in `endcap_placement.json`.

---

## §8 — Cassette trapezoid dimensions (from Step 1)

| Module | Alz_s [mm] | Alx1_s [mm] | Alx2_s [mm] | Aly1_s [mm] | Aly2_s [mm] |
|---|---|---|---|---|---|
| SUMO1 | 128.5 | 6.73 | 10.91 | 6.10 | 16.11 |
| SUMO2 | 133.1 | 6.91 | 11.20 | 8.04 | 14.95 |
| SUMO3 | 140.2 | 7.37 | 12.16 | 9.21 | 14.57 |
| SUMO4 | 148.8 | 7.88 | 12.95 | 8.58 | 12.26 |
| SUMO5 | 162.3 | 8.44 | 13.97 | 8.48 | 11.31 |

- `Alz_s` = half-depth along strip axis
- `Alx1_s / Alx2_s` = gas_height half-widths at near/far strip face
- `Aly1_s / Aly2_s` = strip_arc half-widths at near/far wire face
- `Althick` = 0.300 mm, `Bthick` = 0.0011 mm (same as Mantel)

Bilinear strip_arc dependence: `strip_arc(S,a) = b0 + bS·S + ba·a + bSa·S·a`.
See `cassette_geometry.md §5` for full coefficients.  Step 4 must decide
whether to use `G4GenericTrap` (8 vertices, exact) or `G4Trd` with mid-plane
dimensions (approximation).

---

## §9 — Detector ID scheme

Forward endcap IDs (`idSumo{N}C0N018`): range starting at 100 000 000.  
Backward endcap IDs (`idSumo{N}C1N018`): range starting at 200 000 000.

Within each group, IDs increment by wire (step 1, 16 per strip), strip
(step 100, 16 per cassette), and cassette/phi block (step 10 000).
Exact decode to be confirmed against the full idlist in Step 5.

---

## §10 — Implications for Step 4 (EndcapDetectorBuilder.cc)

1. **5 distinct module types** → `SumoConfig` must be an array or per-type
   struct; a single shared cassette trapezoid is not possible.

2. **`R_SUMOROT` orientation** must be applied to the module assembly.  Use
   `G4RotationMatrix` initialized from the 3×3 matrix
   `[[0,-1,0],[0,0,1],[-1,0,0]]`.

3. **Phi sector loop**: 24 iterations, `G4RotationMatrix.rotateX(phi_i)` where
   `phi_i = -60 + i*12` degrees.

4. **Backward endcap**: add `G4RotationMatrix.rotateY(180°)` after all other
   rotations.  One `EndcapDetectorBuilder` class covers both endcaps via a
   `side` flag.

5. **No explicit z-translation**: place the module assembly at the world origin;
   the cassette positions encoded in the geometry automatically place it at the
   correct z.

6. **Volume name tag**: use `"_E_"` (or `"_EF_"` / `"_ER_"`) so `SteppingAction`
   can distinguish endcap hits from Mantel (`"_M_"`). Decision deferred to Step 3.

---

## §11 — Open questions for Steps 3–5

| Question | Status |
|---|---|
| `G4GenericTrap` vs `G4Trd` mid-plane for gas voxel | Open — Step 4 decision |
| Volume name tag `_E_` vs `_EF_`/`_ER_` | Open — Step 3 decision |
| ID-scheme exact column layout for `SumoLookupTableWriter` | Open — confirm against idlist in Step 5 |
| How to absorb `R_SUMOROT` into Geant4 placement | Open — Step 4 (G4Transform3D vs explicit matrix) |
| Cassette-to-module assembly via `G4AssemblyVolume` | Same pattern as Mantel; verify name auto-generation |

---

## §12 — Files produced by Steps 1–2

| File | Content |
|---|---|
| `sumo_cassette_params.json` | Per-module trapezoid dimensions (Step 1) |
| `cassette_geometry.md` | Step 1 analysis notes |
| `sumo_xml.py` | XML streaming parser (`SumoXML`) |
| `sumo_cassette.py` | Forward model + dimension extraction |
| `cassette_analysis.ipynb` | Step 1 analysis notebook |
| `sumo_placement.py` | World-frame transform + parametric extraction (Step 2) |
| `module_placement.ipynb` | Step 2 analysis notebook |
| `endcap_placement.json` | Per-module placement params + rotation chain (Step 2) |
| `endcap_geometry.md` | **This file** — master reference for Steps 3–5 |

---

*Analysis performed in `module_placement.ipynb` (kernel: `powtex-venv`).*  
*Machine-readable output: `endcap_placement.json` — input for Step 4.*
