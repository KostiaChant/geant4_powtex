# Mantel geometry vs the Betriebshandbuch

The POWTEX Jalousie operating manual
(`geometry/sumo/SUMO files/Betriebshandbuch POWTEX Jalousie_20160816.pdf`, §3.1–§3.2) specifies
the detector. Two descriptions of it exist, and this checks both against that specification: the
Geant4 C++ voxel grid (via `jalousie_grid.py`, validated against `LookupTablePowtex.txt`) and the
Mantid IDF `POWTEXsurface.xml`.

> **The comparison code is gone.** `POWTEXsurface.xml`, `surface_xml.py`, `grid_compare.py`
> (`shape_comparison()`, `compare_all_folds()`) and `compare_grids.ipynb` were removed on
> 2026-10-19 (issue #4); recover them with `git show f325bbd:geometry/surface/<file>`.
> `jalousie_grid.py` is kept, in `python_helper_scripts/`. These notes moved here from
> `geometry/surface/comparison_notes.md`.

| manual quantity | manual | C++ | XML | closer to the manual |
|---|---|---|---|---|
| strip 2θ, fixed with depth | 0.469° | ≤ 0.019° spread | up to 0.509° spread | **C++** |
| tilt η | 10° | 10° | 9.13° | **C++** |
| gas depth / wire-row pitch | 250.4 / 15.650 mm | 254.398 / 15.800 mm | 249.67 / 15.604 mm | **XML** |
| active height per bank | 7.050 mm | 6.998 mm | 7.100 mm | **neither, both within 0.05 mm** |

**What is in scope.** The IDF and the C++ grid both describe *gas voxels*. Manual quantities with
no voxel of their own — the 300 µm hood and mid-cathode, the 1.1 µm ¹⁰B₄C coating, k = 4, the
segment outer envelope 2316 × 455.5 mm — are not compared directly, though §4 uses the hood and
cathode thicknesses to derive the gas from the outer envelope.

---

## 1. Strip layout — the C++ is correct

Manual §3.2: „Die Mittelkathode ist in 192 Streifen segmentiert, deren Form zunächst **konfokal
auf die Streuprobe ausgerichtet** ist, so dass **jeder Kathodenstreifen unabhängig vom Ort des
Voxels in der Tiefe einen festen Winkelbereich 2θ = 0,469°** abdeckt."

`dthetaM = 0.469*deg` is that number exactly, and 192 × 0.469° = 90.048°, i.e. 2θ ∈ [45°, 135°].
The requirement is testable: a strip's 2θ must not change with depth.

| strip | C++ 2θ spread over the 16 depth voxels | XML |
|---|---|---|
| i=1 | 0.0002° | 0.480° |
| i=48 | 0.013° | 0.509° |
| i=96 | 0.019° | 0.288° |

The worst C++ spread, 0.019°, is 4 % of one strip width; the XML varies by a **full strip width**.

The C++ satisfies the requirement by construction. Combining
`GLx2[i][j] = (dist_det + j·izz)·(tan(i·dθ) − tan((i−1)·dθ))` with the `voxelZZM` recurrence
collapses to

```
voxelZZM[i][j] = (dist_det + j*izz) * [tan(i*dtheta) - 0.5*tan(dtheta)]
```

which is strictly proportional to the radius, so every strip boundary is a straight line through
the sample. That is what a confocal cathode means. (It also explains the apparent "gap" at the
segment mid-plane, where strip 1 sits at 2θ = 89.7634° rather than 90° — that offset is required
by 192 confocal strips arranged symmetrically about 90°, and is not a placement error.)

The same disagreement appears as a difference in position: a **−20.21 … +18.63 mm strip-axis
residual** between the two grids after rigid alignment (radial ±2.3 mm, transverse ±0.9 mm, median
`d` = 4.41 mm), and, without any alignment, a strip-step length ratio of 0.9906 ± 0.0034. No
rotation or translation removes it. It is the Mantid IDF departing from the design, not a defect
in `MantelDetectorBuilder.cc`.

---

## 2. Tilt — the C++ is correct

The manual states η = 10° throughout („Anstellwinkel von η = 10°"). `tilt_theta = -10.` matches.

The measurement must not compare a direction in one grid against a direction in the other: rotating
either cloud changes such an angle, and `local_residuals()` does rotate the C++ side to fit it. Each
grid's wire direction is therefore taken **against its own radial axis**, before any fit. Both
segment-local frames keep the tilt, so both angles read directly as η.

| wire direction from the radial axis | |
|---|---|
| C++ | 9.7846° ± 0.0019° |
| XML | 9.1322° ± 0.0175° — its `atan(2.475/15.404)` |
| difference | **0.6524°** |

The C++ figure is 10° less `atan(0.5*ixx/izz)` = 0.2153°, and those two agree to 0.0001°. The drift
is real geometry, not noise: the gas trapezoid widens with depth, so `voxelYYM[j]` grows and the
wire-row centres walk 0.0594 mm transversely per row. The XML builds nothing of the kind — its 9.13°
is simply a different tilt.

**The 1.73° angle between the two wire-step directions is a different quantity and does not measure
the tilt.** Decomposed, 1.7231° of it lies along the strip axis and only 0.0901° in the (radial,
transverse) plane: the wire step carries a large strip component because
`voxelZZM[k,j] ∝ (dist_det + j*izz)`, so what it mostly re-measures is the strip-layout deviation of
§1. It is not alignment-free either — it compares a C++ vector with an XML vector, and comes to 1.86°
on unaligned input against 1.73° after the Kabsch fit.

---

## 3. Wire pitch and gas depth — the XML is correct

Manual §3.1/§3.2: the trapezoidal gas volume is 250.4 mm deep, and each wire plane carries 32
anode wires forming 16 voxel rows in depth — 15.650 mm per row.

| | manual | C++ | XML |
|---|---|---|---|
| gas volume depth | 250.4 mm | 254.398 mm (+1.6 %) | 249.67 mm (−0.3 %) |
| wire-row pitch | 15.650 mm | `izz` = 15.800 mm (+1.0 %) | 15.604 mm (−0.3 %) |

`izz = 2*Gz/16 - 0.1*mm` serves as **both** the voxel depth and the spacing between voxels, and
`Gz` derives from `Alz = 255./2` rather than from the manual's 250.4 mm. Because the stack starts
flush against the inner wall (`voxelXXM[1] = Althick + Bthick + izz/2`), the resulting
16 × 15.7999 = 252.80 mm sits inside a 254.40 mm gas volume and all **1.60 mm** of the leftover
space ends up at the outer end: the wire grid is not centred in the gas.

---

## 4. Active height per bank — both descriptions agree, and the C++ voxel is 150 µm short of its own gas

The manual gives two incompatible figures for the same face: 15.1 mm for the segment outer
envelope and 15.2 mm for the **Zählgasvolumen** (both 22.8 mm on the far side). **The drawings in
Anhang A settle it — that face is the hood, not the gas** — so the gas follows by subtracting the
two 300 µm hood walls and the 300 µm central cathode. Both descriptions do exactly that, and
differ only in which of the two figures they start from.

| bank height at the entrance face (sample-facing) | value |
|---|---|
| manual, quoted directly | 7.050 mm |
| computed from 15.1 mm: `(15.1 − 2×0.300 − 0.300) / 2` | 7.100 mm |
| computed from 15.2 mm: `(15.2 − 2×0.300 − 0.300) / 2` | 7.150 mm |
| **XML** | 7.100 mm — reproduces the 15.1 mm figure to four decimals |
| **C++, the gas bank the code carves out** | 7.148 mm — its 15.2 mm figure |
| **C++, the gas voxel actually placed** | **6.998 mm** |

Against the manual's 7.050 mm the XML is 0.050 mm high and the placed C++ voxel 0.052 mm low, so
neither description is closer to the manual than the other. The real problem is internal to the
C++: the voxel it places is 0.150 mm thinner than the gas bank it builds.

`xx1 = Gx1 - 2*CathConvX1 - 3*CathSubstrX1` (`MantelDetectorBuilder.cc:153`) is passed to the
G4Trap as the half-length `pDy1`, so the trapezoid spans −`xx1` … +`xx1` and covers both banks.
`JalousieVoxelGrid.cc` then cuts one side away at the cathode face, and the remainder is placed at
`voxelYu = 2*CathConvX1 + 2*CathSubstrX1`. Following those three steps through, the voxel occupies
0.1511 … 7.1489 mm while the gas bank is 0.1511 … 7.2988 mm. The inner edge is exact — the voxel
starts on the ¹⁰B₄C surface — and 0.150 mm of gas at the hood end is left outside any sensitive
volume. A coefficient of 2 in place of the 3 makes the two coincide exactly. The lower bank uses
`voxelYd = 4*CathConvX1 + 2*CathSubstrX1`, one `Bthick` more than `voxelYu`, so it is modelled
1.1 µm thicker than the upper one.

The XML carries no materials at all — the file holds only `type`, `component`, `location`,
`hexahedron` and `id`, with no `<material>` anywhere — yet its geometry was computed from the wall
and cathode thicknesses. Its cell height grows 0.1529 mm per wire row, and extrapolated back half
a row from the first row centre it is 7.1000 mm. It also does not simply fill the whole
instrument: it leaves 0.273 mm between the two banks (the mid-cathode) and 1.265 mm of the
15.891 mm of arc per segment uncovered (the gap between segments), while meeting to within
0.005 mm between wire rows and 0.11 mm between strips.

Every value above is taken at the entrance face. `GLy1` is a G4Trap half-length and not the voxel
thickness, so `jalousie_grid.py` exposes `gas_thick1 = GLy1 + CathSubstrX1` for the upper bank and
`gas_thick1_bottom = gas_thick1 + Bthick` for the lower one, and `shape_comparison()` picks by bank:
the median XML/C++ height ratio is then 1.0504, against 1.071 if the uncut half-length is used. An XML hexahedron dimension is measured at the cell centre, which
is why comparing at the entrance face needs the XML extrapolated back half a wire row.

---

## 5. What the manual cannot settle

**`b = 12.7 mm`.** Manual §3.2 gives an anode-wire cell depth of b = 12.7 mm, which contradicts
its own 16 rows in a 250.4 mm gas (16 × 12.7 = 203.2 mm). The same b = 12.7 mm vs 7.8 mm
contradiction exists between the manual and `POWTEX_Jalousie_Borflächen_R-PHI.pptx`. Neither
description can be judged against it.

**Segment placement.** The C++ `st_angle` is 1.2492° while the XML `N040` sweep gives 1.125°
(232 copies over −41.625°…218.25°) — an ~11 % difference in how the segments are spaced around the
beam axis, which the manual does not pin down. It is also why every comparison of positions above
works inside a single segment.

**Module-ring start angle.** `init_angleM` was `-36.` until 2026-08-13, described as "the IDF's
own module-ring start angle". That reading does not hold: the only live sweep in
`POWTEXsurface.xml` is `<locations n-elements="232" rot="-41.625" rot-end="218.250" axis-x="1.0">`,
i.e. 232 copies about the **x** axis, and `rot="-36" rot-end="216"` appears only inside an XML
comment. Probing the file through `surface_xml.py` showed a segment spanning x −1034…+1034 (long
axis), y 809…1041 (radial), z −37…+10 (thickness) — so the file is built with the beam along
**x**, matching the `<!--along-beam axis="x"-->` alternative that its own header leaves commented
out while `along-beam z` is active. The IDF start angle therefore cannot be carried into the
Geant4 frame without first establishing how the two relate, which no comparison here has done.
The pitch it pins down, 1.125° exactly, *is* frame-independent.

---

## Method

Lengths are **mm**. `POWTEXsurface.xml` declares `<length unit="metre"/>`, so `surface_xml.py`
converts every coordinate ×1000 at parse time; that is the only scale factor between the two.

**Strip index mapping** (the `fold` argument). The XML numbers 192 strips as `S = 0..191`; the C++
models one physical side at a time with `i = 1..96`. `S ≥ 96` → left, `i = S − 95`; `S < 96` →
right, `i = 96 − S`; wire `j = a + 1`; `e = 0/1` selects the top or bottom bank. The two halves are
mirror images, so their shapes cannot distinguish the two candidates — `compare_all_folds()`
decides between them on residuals.

**Shapes.** Each voxel's G4Trap is tilted by `pTheta = i × dtheta`, reaching ≈ 45° at `i = 96`, so
the hexahedra are not aligned with the coordinate axes. Dimensions are therefore taken as
distances between the centres of opposite faces, which do not change when the shape is rotated,
and the C++ depth reference is `izz / cos(i × dtheta)` rather than `izz`. Without that correction
the wire-pitch ratio comes out as 1.42 instead of 1.004. The gas-height reference is `gas_thick1`
and `gas_thick2` (or their `_bottom` counterparts), not `GLy1`/`GLy2` — see §4.

**Pairing.** Voxels are paired inside one segment (`modseg = 101`), because the ~11 % difference in
segment spacing from §5 would otherwise dominate any residual computed in world coordinates.

**Alignment.** The C++ grid is brought onto the XML grid by a single Kabsch fit over the whole
segment — a rotation of 0.5638° and a translation of 8.993 mm, and nothing else. A rotation plus a
translation preserves every distance inside either grid, so the differences in size found in §3
and §4 remain in the residual instead of being removed by the fit. Fitting each patch of strips
separately does lower the residual, but only because a short arc of a curved grid can be rotated
and shifted a long way and still overlap; the fitted motions then reach tens of degrees and
several hundred mm, which is not the same as the two grids agreeing better. `lattice_steps()`
compares each voxel with its neighbour and gives the same result — but only for the step *lengths*.
A step length is a distance inside a single grid and survives any rigid motion; the angle between a
C++ step and an XML step does not, and reads 1.86° before the fit against 1.73° after it. The
direction test that genuinely needs no alignment is the one in §2, where each grid is measured
against its own radial axis.

The segment tilt is deliberately kept on both sides (`remove_tilt=False`). Removing it on the C++
side alone hides every other effect behind a 10° mismatch between the frames, and raises the
transverse residual std from 0.38 mm to 25.7 mm. `center_alignment()` is the exception: it builds
its C++ grid with the tilt removed and against a different frame origin, so its ~5 mm residual
comes from that mismatch rather than from the geometry, and it is used only to choose the strip
index mapping.
