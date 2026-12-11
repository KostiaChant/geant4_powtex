# Proof: the endcap Al cathodes and B₄C converters have constant thickness

## Summary

Each cassette of the endcap (SUMO) detector has a central cathode: an aluminium plate,
`Althick` = 300 µm thick, coated on both sides with a boron-carbide converter layer,
`Bthick` = 1.1 µm thick. The surfaces these plates sit on fan out and are slightly
curved, and Geant4 builds every plate from only 8 corner points (`G4GenericTrap`).
This document proves that the plates built by `EndcapDetectorBuilder::Construct()`
nevertheless have the intended thickness everywhere, and extends the argument to the
aluminium shell around each cassette (the *haube*).

All figures refer to the corner table generated from the revised CDT workbook
`POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods` (see `docs/endcap_geometry.md`).
The faces of each SUMO module have to be flat. That revision made them actually flat, to the rounding of the workbook's values (1 µm).

| Part | Proven limit on the deviation | Measured worst deviation |
|---|---|---|
| Al cathode substrate (300 µm) | 0.00085 % (2.5 nm) | 0.00041 % |
| B₄C cathode coats (1.1 µm) | 0.00085 % (0.009 nm) | 0.00041 % |
| Haube caps, Al and B₄C | 0.00085 % | 0.00041 % |
| Haube side walls, Al and B₄C | 0.00032 % | 0.00024 % |
| Haube front and back walls, Al and B₄C | exact (§7) | 0.0000 % |

The measured numbers come from `python_helper_scripts/verify_constant_thickness.py`
(§6). It was run on 2026-09-29 against the revised corner table, reproduced every figure
in this document, and passed. With the previous corner table (Rev 04.12.2018), the worst
side wall deviated by 0.3988 %; the revised table brings that down about 1 700-fold (§7).

The proof has two steps:

1. **Theorem 1 (exact).** Take any point on one face of the plate and the matching
   point on the other face. Their height difference along n̂, the normal of the cathode
   surface, is exactly the intended value Δt. This is pure algebra and needs no
   assumption about the shape of the SUMO module.
2. **Theorem 2 (estimate).** The thickness at a point of a face is the distance from that
   point to the other face, measured along the plate's local normal at that point. The
   cathode surface is not exactly flat, so this local normal tilts slightly away from n̂.
   Theorem 2 limits the difference between the thickness and Δt at every point, using
   three small measured angles and lengths.

It relies on two assumptions, both checked (§2):
**(A)** the front and back faces of every SUMO module are parallel, and
**(B)** Geant4's `G4GenericTrap` (11.3 and later, installed: 11.4.2) builds its side
faces in a known way.

---

## 1. Geometry and terms

A SUMO module is a six-sided solid with 8 corners C(i_s, i_w, i_p), computed by
`SumoWorldCorners` from `SumoWorkbookData.hh`. Its faces are flat, but in general not
parallel to each other. Every point inside is labelled by three numbers (s, w, p), each
from 0 to 1, and computed by trilinear interpolation between the corners
(`SumoVoxelGrid::LocalCorner`):

    r(s,w,p) = Σ_{i_s,i_w,i_p ∈ {0,1}} λ_{i_s}(s) λ_{i_w}(w) λ_{i_p}(p) · C(i_s,i_w,i_p) ,
    λ₀(x) = 1 − x,  λ₁(x) = x

- **s** runs along the strips, from the front face V (s = 0) to the back face H (s = 1).
  Strip S spans s from S/n_strips to (S+1)/n_strips.
- **w** runs along the wires, from side I (w = 0) to side A (w = 1).
  Wire W spans w from W/n_wires to (W+1)/n_wires.
- **p** runs across the anode planes. The SUMO module has n_planes planes and cassette K
  occupies p from 2K/n_planes to (2K+2)/n_planes. The surfaces p = P/n_planes are numbered
  by P.

All coordinates are in the SUMO module's local frame, whose z axis ẑ is perpendicular to the
front face.

Terms used below:

- **Cathode surface** of cassette K: the surface p = p_c = (2K+1)/n_planes. Its four corners
  r(s, w, p_c) with s, w ∈ {0, 1} form a quadrilateral that is almost, but not exactly,
  flat. The SUMO module's two outer p faces (p = 0 and p = 1) are flat, but they are not
  parallel and not the same shape, so the surfaces in between, which blend the two, curve
  slightly (§5).
- **n̂**: the unit normal of that quadrilateral, computed once from the cross product of
  its two diagonals and stored per surface (`FaceNormal`, cached in `plane_node_normal_[P]`).
- **p-line** through (s, w): all points r(s, w, p) with s, w fixed and p varying. Because
  r is linear in p when s and w are fixed, this is a straight line, with direction

      D(s,w) = r(s,w,1) − r(s,w,0).

  Neighbouring p-lines are not parallel: they fan out. Each crosses the cathode surface
  at an angle θ from n̂, and θ differs from corner to corner (0.25°–11.32°).
  **w-lines** (s, p fixed, w varying) are defined the same way.
- **Height** of a point x: n̂·x, i.e. its position measured along n̂.
- **Haube**: the aluminium shell, with an inner B₄C lining, around each cassette. It
  consists of two *caps* (at the cassette's p boundaries), two *side walls* (at w = 0 and
  w = 1) and a *front* and a *back wall* (at the strip ends s = 0 and s = 1).

---

## 2. The two assumptions

### Assumption A: local z depends only on s

`G4GenericTrap` requires its 8 corners to lie on two planes perpendicular to local z:
four corners at −halfz and four at +halfz. Our slabs have four corners at one strip end
and four at the other. So all points with the same s must have the same z.

This holds because each SUMO module's front face (the four corners with i_s = 0) is flat and
parallel to its back face (i_s = 1). In the workbook's SUMO module frame all four front corners
have the same z coordinate, and so do all four back corners (`kSumoLocalCorners` in
`SumoWorkbookData.hh`). A rotation and a shift keep this exactly, so in the world frame
both faces are flat and parallel to double-precision rounding (measured ≤ 2·10⁻¹³ mm).
Group the interpolation by s:

    r(s,w,p) = (1 − s) · A(w,p) + s · B(w,p)

A is a weighted average of the four front corners, with weights that add up to 1. All
front corners have the same z, so every such average has that z too; call it c_V.
Likewise B has z = c_H. Therefore

    z(r(s,w,p)) = (1 − s) · c_V + s · c_H        — independent of w and p.

Two consequences are used below:

- p-lines and w-lines have no z component, so moving a corner along them leaves its z
  unchanged.
- All four corners at the same strip end share one z value, so the two end faces are
  valid `G4GenericTrap` input.

**What happens to the rounding residual.** `CellAbout` takes `halfz` from corner 0
alone and keeps only the (x, y) of the other three corners, which moves them onto
corner 0's z plane. The largest z spread within any end face, over all cassettes of all
5 SUMO modules, is 4·10⁻¹³ mm (audit row `Fact A z-slip`): double-precision rounding on
coordinates of about 1000 mm. A corner therefore moves by less than 10⁻⁶ nm, far below
Geant4's surface tolerance (`kCarTolerance` = 10⁻⁹ mm = 1 pm). The slab's placement
point, the centroid of its corners, agrees with the middle of its two end planes to the
same accuracy.

### Assumption B: the shape of `G4GenericTrap`'s side faces

`G4GenericTrap(halfz, xy)` takes corners 0–3 on the bottom plane (−halfz) and corners 4–7
on the top plane (+halfz), and joins corner i to corner i+4. The solid has two flat end
faces and four side faces. The side face between corners i and i+1 is swept by a
straight segment: at every height it is the straight line joining the two points where
the edges i→i+4 and (i+1)→(i+5) reach that height. With bottom corners pnᵢ, top corners
pfᵢ, σ the position along the edge and τ the fraction of the height:

    x(σ,τ) = (1−τ) · [ (1−σ)·pnᵢ + σ·pnᵢ₊₁ ]  +  τ · [ (1−σ)·pfᵢ + σ·pfᵢ₊₁ ]

This is the standard *bilinear patch* through four corners: a weighted average of them
with weights (1−σ)(1−τ), σ(1−τ), (1−σ)τ and στ. These weights are never negative and
**always add up to 1**. That is the only property of the side faces the proof uses.

Checked in the source of the installed Geant4 11.4.2 (`G4GenericTrap.hh`, revised
2024-05-27 by E. Tcherniaev, first shipped in 11.3). Each side face is stored as the
surface `Axz + Byz + Czz + Dx + Ey + Fz + G = 0`. At fixed z this is a straight line, so
it is exactly the swept surface above. No triangulated approximation is involved. Older
versions have not been checked: if one of them approximates twisted side faces with
triangles, this assumption fails there. Re-check the header before relying on this proof
with another Geant4 version.

This assumption is about the *shape* Geant4 defines. How accurately Geant4 then decides
whether a point lies inside that shape is a separate question, and for some of these
solids the answer is measurably wrong (§9). That does not affect the thickness of the
solids, which is what this document proves.

`CellAbout` may reverse the corner order to make it clockwise. It reverses both end faces
the same way, so neighbouring corners stay neighbours and the solid has the same four
side faces.

---

## 3. How the cathode plate is built

A slab is the region between two surfaces at heights t_near and t_far above the cathode
surface. `nodeSlab(t_near, t_far)` builds it from 8 corners: four at each strip end
s = 0 and s = 1.

| corner | w | height offset |
|---|---|---|
| 0 | 0 | t_near |
| 1 | 1 | t_near |
| 2 | 1 | t_far |
| 3 | 0 | t_far |

Each corner is a point of the cathode surface, moved along its own p-line (`PlaneNodeShift`):

    Q = r(s, w, p_c)  +  t · D(s,w) / (n̂ · D(s,w))

The three cathode parts use these offsets:

| Volume | t_near | t_far | intended thickness Δt = t_far − t_near |
|---|---|---|---|
| `Cathode Substrate_…` | −Althick/2 | +Althick/2 | **Althick** |
| `Converter Cathode_…_P1` | +Althick/2 | +Althick/2 + Bthick | **Bthick** |
| `Converter Cathode_…_P0` | −Althick/2 − Bthick | −Althick/2 | **Bthick** |

In the resulting `G4GenericTrap`:

- side face (0,1) contains the four t_near corners: it is the plate's **near face**;
- side face (2,3) contains the four t_far corners: it is the plate's **far face**;
- side faces (1,2) and (3,0) are the plate's thin edges at w = 1 and w = 0;
- the two end faces are the cuts at the strip ends.

Only the near and far faces determine the thickness.

### Why each corner is moved by t / (n̂·D)

This is the key step. The height change of a moved corner is

    n̂ · [ t · D / (n̂·D) ]  =  t        for every corner.        (★)

In words: the p-line is tilted by θ from n̂, so moving a distance t / cos θ along it
raises the corner by exactly t. This is the same `Althick / cos θ` correction the Mantle
builder uses, applied separately at each corner.

The length of D, which is the local spacing of the planes, drops out. That matters,
because on SUMO1 this spacing varies by −38 % / +45 % across the cathode surface. An
earlier construction moved every corner by the same step in p. The height change was
then proportional to the local plane spacing, which produced thickness errors of ±40 %.
(★) removes that defect.

---

## 4. Theorem 1: exact height difference along n̂

**Theorem 1.** Take any point on the near face and the matching point on the far face.
The far point is higher by exactly Δt = t_far − t_near.

"Matching" means built with the same weights from matching corners. Corner 0 matches
corner 3 (both at w = 0), and corner 1 matches corner 2 (both at w = 1), at each strip
end. The far face lists its corners in the opposite w order, so position σ along the
near face matches position 1 − σ along the far face.

*Proof.* By Assumption B, each face point is a weighted average of its four corners, so
the difference of two matching points is the weighted average of the corner
differences:

    x_far − x_near = Σᵢ weightᵢ · (Q_far,i − Q_near,i)
                   = Σᵢ weightᵢ · (t_far − t_near) · Dᵢ / (n̂·Dᵢ)

The cathode-surface point r(s, w, p_c) cancels, because matching corners start from the
same one. By (★) each term raises the height by Δt, and the weights add up to 1:

    n̂ · (x_far − x_near) = Δt · Σᵢ weightᵢ = Δt.        ∎

The proof uses only two things: the weights add up to 1, and (★). It holds whatever the
SUMO module's shape, fan or twist. The only requirement is that the p-lines are not parallel
to the cathode surface (n̂·D ≠ 0). In practice they cross it at 78.7°–89.7°.

**Corollary 1a: the coats sit flush on the substrate.** The substrate's far face and the
+ coat's near face are computed from the same formula (offset +Althick/2 from the same
cathode surface), so they are the same surface: there is no gap and no overlap. Their
corners agree to double-precision rounding, including the z extents, which each slab
takes from its own corner 0 (Assumption A). The same holds for the − coat.

---

## 5. Theorem 2: thickness at each point

Theorem 1 gives the height difference along n̂, one fixed direction for the whole plate.
The thickness T at a point of the near face is the distance from that point to the far
face, measured along the plate's local normal at that point. That direction changes from
point to point, so T can differ slightly from Δt.

**Flat case.** If the cathode quadrilateral were exactly flat, all four near-face corners
would be at the same height. A weighted average of points in a plane stays in that
plane, so the whole near face would be a plane perpendicular to n̂, and likewise the far
face. Two parallel planes Δt apart: the thickness would be exactly Δt everywhere.

**General case.** The cathode surface is slightly curved. Three measured quantities
describe this:

- **δ, non-flatness**: the distance of the fourth corner of a surface quadrilateral from
  the plane through the other three.
- **α, tilt**: the largest angle between the local normal of the curved surface and n̂.
  This is the deviation from n̂ itself, not the full spread of the normal across the
  surface (about twice as large), because n̂ is the direction the offsets were built with.
- **θ, obliquity**: the angle between a p-line and n̂, taken at the corners.

The thickness T at a point differs from Δt through two small effects:

1. A corner does not move straight along n̂. Its movement has a component Δt along n̂ and
   a sideways component of length Δt · tan θ. The difference between matching points is
   a weighted average of such movements, so its sideways part is at most Δt · tan θ_max.
2. The plate's local normal is tilted by up to α from n̂.

Measuring the difference between matching points along the tilted normal, the part
along n̂ contributes at least Δt · cos α ≥ Δt · (1 − α²/2), and the sideways part adds at
most Δt · tan θ_max · sin α. Therefore

    |T − Δt|  ≤  Δt · ( tan θ_max · tan α  +  ½ α² )

The main term is a *product* of two small quantities: the sideways movement matters only
as far as the surface is tilted, and the tilt only as far as there is sideways movement.

(Strictly, this is the distance to the plane touching the far face at the matching
point, not to the curved face itself. The difference is second order in the curvature
and negligible at α ≈ 6·10⁻⁵ rad over faces about 100 mm wide.)

**Measured values**, maximum over all cathode and cap surfaces of each SUMO module type (audit
rows `node …`):

| | SUMO1 | SUMO2 | SUMO3 | SUMO4 | SUMO5 |
|---|---|---|---|---|---|
| δ [mm] | 0.0123 | 0.0115 | 0.0104 | 0.0109 | 0.0102 |
| α [°] | 0.0035 | 0.0031 | 0.0026 | 0.0026 | 0.0022 |
| θ [°] | 0.25–7.17 | 1.67–8.13 | 1.07–9.42 | 1.80–10.62 | 2.34–11.32 |
| **limit [%]** | 0.00076 | 0.00078 | 0.00076 | **0.00085** | 0.00077 |

For scale: the edges of these surfaces are 94–326 mm long, so δ = 0.012 mm is a slope of
about 10⁻⁴, and the tilt α is about half of that, at most 6.0·10⁻⁵ rad.

The five SUMO module types now have nearly the same δ, about 0.01 mm. This is not rounding: the
SUMO module's outer p faces are flat, but the surfaces between them blend two flat faces that
are neither parallel nor the same shape, and such a blend is slightly curved. Under the
previous corner table δ ranged from 0.0010 mm (SUMO3) to 0.099 mm (SUMO1); the revision
lowered it about eightfold on SUMO1 and raised it about tenfold on SUMO3, with limits well below
0.001 % either way.

**Why SUMO3 used to be so flat.** The curvature of an in-between surface has two sources:

1. **Built in.** The outer p faces are about 12° apart, and because the SUMO module fans out,
   one face's quadrilateral is about 7 mm more distorted than the other's (the difference
   of their twist vectors C₀₀ − C₁₀ − C₀₁ + C₁₁). Blending them curves the middle surface
   by about −10 to −12 µm in every SUMO module type. The revised table shows this directly, since its
   I and A faces are flat; so did the previous table's SUMO4, whose I/A faces were already
   flat to about 2 µm.
2. **Inherited from bent I/A faces.** The in-between surfaces span from the I face to the
   A face, so a bend in those faces carries over into them.

Signed δ of the middle surface (p = 0.5), with the bend of the I and A faces (the same
fourth-corner distance, measured on those faces):

| | SUMO1 | SUMO2 | SUMO3 | SUMO4 | SUMO5 |
|---|---|---|---|---|---|
| previous table: middle surface [µm] | +99.1 | −47.4 | **−0.6** | −11.2 | −10.6 |
| previous table: I / A face [µm] | −1077 / +1070 | +135 / −213 | −107 / +105 | −2 / −1 | −12 / +10 |
| revised table: middle surface [µm] | −12.3 | −11.6 | −10.4 | −10.9 | −10.2 |
| revised table: I / A face [µm] | −0.9 / +0.9 | −0.4 / −0.7 | −0.4 / −0.5 | +1.1 / −0.5 | −0.1 / +0.1 |

SUMO1 and SUMO3 had the same pattern of I/A bending, SUMO1's about ten times larger. On
SUMO1 it added about +111 µm to the built-in −12 µm. On SUMO3 it added about +10 µm, which
almost exactly cancelled the built-in −10.5 µm and left −0.6 µm. So SUMO3's flatness was a
coincidence caused by the bent faces the revision corrected; its present δ is the normal
value for a SUMO module of this design, not a defect.

The worst SUMO module is SUMO4:

    |T − Δt| / Δt  ≤  tan(10.62°) · tan(0.0026°) + ½ (4.5·10⁻⁵)²  ≈  8.5·10⁻⁶  =  0.00085 %

That is **at most 2.5 nm on the 300 µm substrate and 0.009 nm on the 1.1 µm coat**. The
limit is evaluated per SUMO module type. Combining the worst θ (SUMO5) with the worst α (SUMO1)
would give 0.0012 %, which is still valid but looser than necessary.

---

## 6. Numerical check

`python_helper_scripts/verify_constant_thickness.py` rebuilds the thickness faces in
Python from the corners computed from `SumoWorkbookData.hh`, as bilinear patches. Those
corners use the workbook's SUMO module matrix as is, while the build makes it orthonormal, so the check measures the
construction on a shape that differs from the built one by up to 0.19 mm (SUMO3; see
[`endcap_geometry.md`](endcap_geometry.md)). For **every cassette of all 5
SUMO modules** it samples each pair of faces on a 7 × 7 grid and measures the distance between
matching points along the local normal. It reads all thicknesses and clearances from
`DetectorConfig.hh`, so it always checks the configuration that is actually built. It
fails if any wall deviates by more than 1 %, or by more than 5 % above its own limit
from §5 or §7.

| Part | Worst deviation (all SUMO modules, all cassettes) | Limit |
|---|---|---|
| Al cathode substrate | 0.00041 % (SUMO4) | 0.00085 % |
| B₄C cathode coat | 0.00041 % (SUMO4) | 0.00085 % |
| Haube Al caps | 0.00041 % (SUMO4) | 0.00085 % |
| Haube B₄C lining caps | 0.00041 % (SUMO4) | 0.00085 % |
| Air gap between neighbouring cassettes | 0.00041 % (SUMO4) | 0.00085 % |
| Front and back walls, Al and B₄C | 0.0000 % | exact (§7) |
| Side walls, Al and B₄C | 0.00024 % (SUMO1) | 0.00032 % (§7) |

The script prints percentages to four decimals, so most of these rows show as 0.0003 %–
0.0004 % in its own output; the figures above carry one more digit.

How closely the script copies the C++ builder differs by part:

- **Cathode substrate and + coat**: exactly the recipe of §3. The − coat is its mirror
  image and is not measured separately; Theorem 1 covers it.
- **Caps, side walls, front and back walls**: a simplified version. For the caps, the
  script uses a rectangular (s, w) range instead of the builder's per-corner edge push
  (§7). For side walls and front/back walls, it trims the p range with a fixed step
  instead of the builder's per-corner offset. By Theorem 1 the height difference along
  n̂ does not depend on either choice, but these rows measure a slightly different solid
  from the one Geant4 builds.

The script does **not** create `G4GenericTrap` objects: Assumption B rests on reading the
Geant4 source, not on a measurement. The numbers above were produced on 2026-09-29 from
the header generated from Rev 16Sep2026, at the 1 µm clearances of commit dd5ce44. Run on
the previous header, the same script reproduces the previous edition of this document
exactly (e.g. 0.3988 % on SUMO1's side walls, limit 0.4586 %), so the changes above come
from the corner table alone.

---

## 7. The other haube parts

### Caps

A cap is built like the cathode plate (`capSlab`): offsets from the cassette's boundary
surface (p = 2K/n_planes or (2K+2)/n_planes) instead of the cathode surface, with the same corner
table. The Al cap spans heights gap/2 to gap/2 + Althick, and its B₄C lining
gap/2 + Althick to gap/2 + Althick + Bthick, both measured inward.

There is one addition. The cap's edges at w = 0 and w = 1 are pushed outward so that they
reach the outer surface of the side walls (`WireSideShift`). The push is along the w-line
through the corner. r is linear in w, so pushing along the w-line is the same as
extending w slightly beyond [0, 1]. The cap's s range is similarly extended slightly
beyond [0, 1].

- **Theorem 1 still holds exactly.** The push depends only on the corner's w side, its s
  and the wall thickness. So matching corners of the near and far faces get the same
  push, and it cancels in x_far − x_near.
- **Theorem 2 is unaffected** in practice. The extension is about 10⁻³ in s and w, far too
  small to change α at the quoted precision.

### Side walls

A side wall is built with the same method, applied to the side face w = 0 or w = 1
instead of a p surface (`sideSlab`). Corners move outward along w-lines, and n̂ is replaced
by the normal of the side face between the cassette's two boundary surfaces, recomputed
for each cassette. Theorem 1 holds exactly, with the same proof. By Assumption A,
w-lines have no z component either, so the end faces stay valid.

Two details differ from the cathode:

- The corner table is rotated by one position: offsets `{t0, t1, t1, t0}` against
  p = `{p_lo, p_lo, p_hi, p_hi}`. The thickness faces are therefore side faces (1,2) and
  (3,0), with corner 0 matching 1 and 3 matching 2. Side faces (0,1) and (2,3) are the
  wall's narrow ends. Keep this in mind when inspecting the code.
- The wall's ends stop just short of the caps (per-corner offset `PlaneNodeShift(cP, ±tp)`).
  This offset is the same for matching corners and cancels.

Theorem 2 is **tighter** here than for the cathode. The side faces w = 0 and w = 1 are
among the faces the revised workbook made flat, and each wall covers only one cassette's
strip of such a face. So δ is at most 0.45 µm, which is the 1 µm rounding of the
workbook's corner values, against about 10 µm for the cathode surfaces. The measured values
stay inside their own SUMO module's limit (audit rows `band …`):

| | SUMO1 | SUMO2 | SUMO3 | SUMO4 | SUMO5 |
|---|---|---|---|---|---|
| δ [µm] | 0.445 | 0.241 | 0.123 | 0.180 | 0.012 |
| α [°] | 0.00131 | 0.00030 | 0.00017 | 0.00030 | 0.00002 |
| θ_max [°] | 8.05 | 9.00 | 9.89 | 10.92 | 11.45 |
| limit [%] | 0.00032 | 0.000083 | 0.000051 | 0.00010 | 0.0000073 |
| **measured [%]** | 0.00024 | 0.000071 | 0.000042 | 0.000086 | 0.0000063 |

The margin below the limit is 14–26 %. With the previous corner table these faces were
the most twisted surfaces in the SUMO module: δ was 0.54 mm on SUMO1, the limit 0.4586 % and
the measured deviation 0.3988 %. The revised table lowers that deviation about 1 700-fold,
to 0.7 nm on the 300 µm wall.

### Front and back walls

The thickness of a front or back wall runs along z, not along an offset direction
(`zSlab`). Neither theorem is needed. By Assumption A, z is linear in s, so a front wall from s = −ds_wall to
s = −ds_conv has z extent (ds_wall − ds_conv) · d_strip = Althick exactly, where d_strip is
the z distance between front and back faces. The only residual is that `CellAbout` reads
the z extent at corner 0 while d_strip is computed from face centroids. These agree to
the Assumption A residual, so the audit measures the actual z extent: 0.0000 %
(below 10⁻⁶ relative) on all 5 SUMO modules.

---

## 8. Gas clearances

The gas volumes are kept a small distance (1 µm) away from the walls they face, so that
no two surfaces coincide. Both sides of each clearance are built with the method of §3,
as offsets from the same surface:

- gas ↔ cathode coat: the gas face is at height Althick/2 + Bthick +
  `gas_side_margin_inner` from the cathode surface, and the coat's outer face at
  Althick/2 + Bthick;
- gas ↔ haube lining: the gas face is at gap/2 + Althick + Bthick + `gas_conv_gap` from
  the boundary surface, and the lining's inner face at gap/2 + Althick + Bthick.

The two faces cover different (s, w) ranges: the gas face spans one voxel, the coat
spans the whole SUMO module. So Theorem 1, which compares faces over the same range, does not
apply directly. A second fact does:

**Height is exact over any rectangular (s, w) range.** At fixed p, the height of
r(s, w, p) is a bilinear function of (s, w), and a weighted average of four corners
reproduces a bilinear function exactly. Each corner then adds exactly t, by (★). So a
face built as an offset t from a surface, over any rectangle [s₀, s₁] × [w₀, w₁], has

    n̂ · x  =  n̂ · r(s, w, p)  +  t        at every (s, w) of the face.

Two faces offset from the same surface are therefore separated in height by exactly
the difference of their offsets at every (s, w), even when one spans one voxel and the
other the whole SUMO module. So the gas ↔ coat clearance is exactly `gas_side_margin_inner`
along n̂, uniformly across the SUMO module.

For the gas ↔ lining clearance this holds only approximately. The cap's edge push (§7)
makes its (s, w) range not quite a rectangle, which leaves a residual equal to the
product of two tiny quantities (the non-flatness of the surface times how much the push
changes between the two strip ends).

**Why the measured clearances still deviate slightly.** The offset distance along a
p-line, t / cos θ, changes across the surface (on SUMO1 from t · 1.00001 to t · 1.0079),
and not linearly in (s, w). The built face passes through the correct corners and, at
every (s, w), sits at the correct height. But it is shifted sideways relative to the
ideal surface at constant distance t. Within one plate this does not matter, because both
faces are built over the same range and shift together. Between faces built over
different ranges, the sideways shifts differ. Measured along the local normal instead of
n̂, that difference times the tilt gives:

| Clearance | Nominal | Worst deviation |
|---|---|---|
| gas ↔ cathode B₄C coat (`gas_side_margin_inner`) | 1 µm | **0.010 nm** (0.0010 %, SUMO1) |
| gas ↔ haube B₄C lining (`gas_conv_gap`) | 1 µm | **0.023 nm** (0.0023 %, SUMO1) |

These deviations come from the surface shape, not from the clearance. When the
clearances were reduced from 10 µm to 1 µm (under the previous corner table), the
deviation in nm barely changed while the percentage grew about 7.6-fold. The audit
therefore checks these two rows against a fixed 10 nm budget rather than a percentage
(`row_tolerance` in the script). With the previous corner table the two deviations were
0.27 nm and 0.70 nm; they shrank about 26- and 31-fold because the tilt α on SUMO1 fell
about eightfold (§5).

---

## 9. Why the Geant4 overlap check cannot confirm this

The Geant4 overlap check (`/geometry/test`, run by
`macros/check_endcap_overlaps_census.mac`) reports overlaps on these solids that do not
exist. The cause is not the geometry but `G4GenericTrap::Inside()`, which for some
nearly-flat twisted solids classifies points up to about 50 µm *outside* the solid as
inside.

Measured on 2026-09-29 with Geant4 11.4.2 (frontal endcap, 2 sectors):

- **Overlap census.** With the revised corner table it reports 89 endcap overlaps, all
  between SUMO5's outermost gas voxels (wire 15) and the adjacent haube side wall or its
  lining, up to 36 µm deep. One report has a gas voxel "fully encapsulating" a 1.1 µm
  lining slab. With the previous corner table it reported 103, all between SUMO3 gas
  voxels and the cathode plate or its coats. The ~50 µm Mantle haube/shielding overlaps
  (42 reports) are the same in both runs and unrelated.
- **The exact geometry has none of them.** Sampling every SUMO5 wire-15 gas voxel's
  surface against its side wall gives 0.00 µm penetration. The point Geant4 reported for
  the 30.4 µm case lies on the wall's inner surface and 2.08 µm *outside* the gas voxel,
  computed from the solid's exact cross-section at that height.
- **`G4GenericTrap` misjudges it.** Built as a standalone `G4GenericTrap` from the same
  8 vertices, that gas voxel answers `Inside() = kInside`, `DistanceToOut() = 30.4 µm`
  for the reported point. Moving one of its vertices by 10⁻⁷ mm changes the answer to
  `kOutside`, `DistanceToIn() = 2.08 µm`, which is correct.
- **Scope.** 19.3 million test points placed 5 µm outside the side faces of every endcap
  solid (one copy per cassette): Geant4 calls 5 624 of them inside with the revised table
  (SUMO5 wire-15 gas voxels up to 36 µm, Al haube slabs of SUMO2–5 up to 8 µm) and 5 733
  with the previous table (SUMO3 gas voxels up to 52 µm, SUMO4 Al haube slabs up to 8 µm). The defect is as
  common with either table; the revision only moves where it occurs.

The gas voxel examined in detail is flagged as twisted by Geant4 and has one side face
whose reported twist angle is exactly 0. That pattern alone does not predict the failure:
134 endcap solids share it with the revised table, and the 48 SUMO5 cathode-coat and
lining slabs among them have no misjudged points. The census logs are not in the
repository; re-run the macro and the probe before quoting these figures again.

For comparison: the gas ↔ lining clearance is 1 µm and uniform to within 0.023 nm (§8).
A 36 µm report on that pair exceeds the entire clearance 36-fold.

This does not make the overlap check useless. It is the right tool for large errors, and
it would have caught the ±40 % defect of the earlier construction. Use this section to
answer overlap reports of up to ~50 µm on the solids proven here, not to dismiss the
check in general. Because tracking uses the same `Inside()` method, the defect can also
misplace particles by similar distances near the affected faces; that is a Geant4 matter
outside the scope of this proof.

---

## 10. What to check in the code

The proof depends on five things in the code:

1. **(★)**: `PlaneNodeShift` returns `(t / plane_node_normal_[P].dot(D)) * D`, with
   `D = LocalCorner(s,w,1) − LocalCorner(s,w,0)`. Its component along `plane_node_normal_[P]` is t.
2. **Corner tables**: `nodeSlab` gives t_near to corners 0, 1 and t_far to corners 2, 3,
   all at p = p_c, and `cellOf` evaluates them at both strip ends. So side faces (0,1) and
   (2,3) are the near and far faces. `capSlab` uses the same pattern. `sideSlab` is rotated
   by one position (§7): its thickness faces are (1,2) and (3,0).
3. **Offsets**: the three `nodeSlab` calls give thicknesses Althick, Bthick, Bthick (§3).
4. **Face assignment**: `CellAbout` puts `pn` at −halfz and `pf` at +halfz and reorders
   both end faces the same way. `G4GenericTrap` side faces are the bilinear patches
   between consecutive corners (Assumption B).
5. **Parallel front and back faces**: Assumption A makes the offsets free of z and the
   end faces valid. Its residual is absorbed silently when `CellAbout` keeps only corner
   0's z. Watch the audit row `Fact A z-slip` (currently ≤ 4·10⁻¹³ mm, i.e. rounding).

Everything else is the arithmetic of §4 and §5.

---

## Appendix: where each piece is in the code

| Item | Code |
|---|---|
| SUMO module corners C(i_s,i_w,i_p) | `SumoWorldCorners` (from `SumoWorkbookData.hh`), index i_s·4 + i_w·2 + i_p |
| r(s,w,p) | `SumoVoxelGrid::LocalCorner`, `SumoVoxelGrid.cc:89-105` |
| local frame, ẑ | `SumoVoxelGrid.cc:55-64` |
| n̂ | `FaceNormal` (`SumoVoxelGrid.cc:114-120`), cached in `plane_node_normal_` (`:70-80`) |
| p-line direction D and offset t·D/(n̂·D) | `PlaneNodeShift`, `SumoVoxelGrid.cc:122-132` |
| w-line offset for side walls and cap edges | `WireSideShift`, `SumoVoxelGrid.cc:134-148` |
| corners → `G4GenericTrap` input | `CellAbout` / `MakeCell`, `SumoVoxelGrid.cc:150-181`; `halfz` at `:165`; clockwise reordering at `:154-161` |
| 8 corners of a slab | `cellOf`, `EndcapDetectorBuilder.cc:126-134` |
| cathode surface p_c | `pc`, `EndcapDetectorBuilder.cc:169` |
| cathode plate | `nodeSlab` and its three calls, `EndcapDetectorBuilder.cc:171-181` |
| haube caps | `capSlab`, `EndcapDetectorBuilder.cc:233-250` |
| haube front and back walls | `zSlab`, `EndcapDetectorBuilder.cc:261-271` |
| haube side walls | `sideSlab`, `EndcapDetectorBuilder.cc:274-286` |
| gas-face offsets | `SumoVoxelGrid.cc:39-40` (distances), `:208-224` (corners) |
| clearance values | `DetectorConfig.hh:86-111`, `cassette_gap` at `:149` |
