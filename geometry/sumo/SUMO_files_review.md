# CDT "SUMO files" — New-Information Review

## Purpose

The CDT team delivered a set of engineering documents in
[`geometry/sumo/SUMO files/`](SUMO%20files/). This note records whether any of
them contain endcap geometry (or other information) **not already present** in
`geometry/sumo/extract/POWTEXsumo.xml` (Mantid IDF, A. Houben 2019) and the C++
simulation derived from it. No C++ was changed.

**Bottom line:** No new *endcap geometry*. The one file that carries endcap
voxel coordinates (`POWTEX SUMOx - Voxelpositionen`) is the **upstream original**
of the exact numbers already in `POWTEXsumo.xml` — same values, same frame, and
in one respect *less* resolved. Everything else is Mantel-focused, rougher,
outdated, or confirmatory. The single genuinely-new, potentially-useful item is
the **measured 2θ-resolution excess** in the Betriebshandbuch (0.29° geometric →
0.38° measured) — an *analysis*-side input, not geometry (§4); the manual's other
resolution figures are purely geometric cell-size terms the simulation's voxel
binning already imposes. Cross-checking also surfaced two upstream
**discrepancies** the earlier draft mistook for confirmations: the gas-mixture
units and the anode-wire pitch (§3).

Re-reading `POWTEXsumo.xml` in the light of the CDT voxel-derivation prescription
surfaced one **geometry-fidelity finding**: within a SUMO module the cassettes are
**not identical** — their wire pitch fans linearly with cassette index (up to
+3.4 %), which the single-shape-per-module C++ of the time could not represent
(§6). §7 then showed the fan is not extra data but a consequence of trilinear
subdivision, and the construction was reworked accordingly in commit `1da041c`
(2026-07-28) — so this finding is closed. Interactive verification of every claim
in this note lived in `verify/sumo_provenance_and_shape.ipynb`.

> **Removed 2026-10-19 (issue #4):** that notebook and `POWTEXsumo.xml`; both are in git up
> to commit `f325bbd`. The CDT workbook is now the only geometry source.

*(Written 2026-07-13, before that rework. Geometry sections §1/§6/§7 are summaries
pointing at [`geometry_from_xlsx.md`](geometry_from_xlsx.md), which carries the full
treatment; the material, resolution and file-by-file findings below are unique to this
document.)*

## 1. Key finding — the xlsx is the source of `POWTEXsumo.xml`

`POWTEX SUMOx - Voxelpositionen Rev 04.12.2018.xlsx` (C. J. Schmidt / "Martin2",
2017–2018) tabulates the endcap voxel geometry, and its global voxel positions are
*identical* to the `<location>` values in `POWTEXsumo.xml` — verified for all five
modules to < 0.01 mm (pure XML storage rounding). The XML supersedes the xlsx: it fixes
the azimuthal origin the workbook leaves open (`"Phi-Winkel = 0 muss noch festgelegt
werden"`) to φᵢ = −60° + i·12°, i = 0…23.

Each sheet's per-module 3×3 rotation matrix and translation are **redundant** — they
reproduce, to 0.0000 mm, coordinates the pipeline already ingests from the XML.

→ **Full derivation, tables and corollaries:
[`geometry_from_xlsx.md`](geometry_from_xlsx.md) §1.**

## 2. File-by-file verdict

| File (date) | Subject | New vs XML / C++? | Useful? |
|---|---|---|---|
| **POWTEX SUMOx - Voxelpositionen.xlsx** (2018) | Endcap voxel positions, per-SUMO rotation matrices + origins | **No** — *source* of the XML coords; less resolved (φ open) | Provenance / confirmatory |
| **grobes Design.pptx** (2016) | Rough mantel segment: l1 = 1596.3, l2 = 2089.6, depth = 250.7 mm, 32 wires @ 7.8 mm, 192 strips, Δ2θ = 0.469° | No — nominal versions of exact XML values | Sanity check |
| **KoordinatensystemeRev4.pptx** (2015) | Global frame: beam = +x, φ = 0 on +y, 2θ from beam | No — *explains* the CDT beam=x frame the XML voxels live in | Documentation aid |
| **Betriebshandbuch POWTEX Jalousie.pdf** (2016) | Operating manual; **measured resolutions** (2θ, φ, z, t FWHM); gas Ar/CO₂ 80/20 **vol%**; B₄C 1.1 µm | **2θ excess: yes** (nowhere in geometry/analysis). 1.1 µm: confirms C++. Gas & wire pitch: **discrepancies** — see §3 | **Only genuinely-new useful item** — see §4 |
| **PowtexBorflächen.docx** + **Borflächen.xls** + **Borflächen_R-PHI.pptx** (2015) | Analytic B₄C converter-surface corner-point formulas — for the **cylinder (Mantel)** | New *formulas*, but Mantel; C++ computes no boron area | Not useful for endcap |
| **POWTEX end cap - outdated.stp** (CATIA, re-exported 2026-05-22, **"outdated"**) | As-designed endcap CAD solids (12° segment × 23 on a circular pattern) | Different representation, but self-labelled outdated & older design intent than the 2019 XML | Not worth the effort |

*(The xlsx, grobes Design, and Betriebshandbuch rows are verified against the
extracted file contents; the Koordinatensysteme, Borflächen, and STP rows are
content summaries, not numerically re-verified.)*

## 3. Cross-checks that passed (confirmatory, not new)

- Voxel totals per module: 1024 / 1536 / 2048 / 3072 / 4096 (xlsx "4/6/8/12/16
  wire planes" = 2× the C++ cassette counts 2/3/4/6/8) — identical to XML.
- B₄C converter thickness 1.1 µm — matches `DetectorConfig.hh`
  (`Bthick = 1.1 µm`).
- 192 cathode strips at Δ2θ = 0.469°, η = 10° tilt, R = 800 mm sample-to-axis —
  consistent across Betriebshandbuch, grobes Design, and the Borflächen docs.

### Cross-checks that surfaced discrepancies

- **Gas mixture — units mismatch.** The Betriebshandbuch (§4.2.1) specifies
  Ar/CO₂ = 80/20 *"in Volumenprozent"* (by volume); `PowtexMaterialsCatalog`
  builds the gas with **mass** fractions 0.8/0.2. 80/20 by volume ≈ 78.4/21.6 by
  mass (Ar 39.95 vs CO₂ 44.01 g/mol) — a ~2 % composition difference. Small, but
  the C++ does not implement what the manual specifies.
- **Anode-wire pitch — the two CDT documents disagree.** grobes Design (2016):
  32 anode wires in the depth, first at 3.9 mm, then every **7.8 mm**.
  Betriebshandbuch (also 2016): two anode wires + two potential wires form one
  **b = 12.7 mm** deep cell — but 2 × 7.8 = 15.6 mm ≠ 12.7 mm. The C++
  (`n_wiresM = 16` voxel layers over ~250 mm depth ⇒ ~15.7 mm cells) matches the
  pptx pairing, not the manual. Unresolved upstream inconsistency; it propagates
  into the manual's z/ToF resolution figures (§4).

## 4. Follow-up scope — measured resolution → analysis smearing

This is the **only** item that adds information the simulation does not already
have. It is an *analysis*-side change (`analysis/analysis_powtex.C`); it does
**not** touch geometry or C++.

### What the manual gives (Betriebshandbuch §3.2)

| Quantity | Value (FWHM) | Approx. spatial |
|---|---|---|
| 2θ (strip direction) | 0.29° geometric → **0.38° measured** | ≈ 6.0 mm net in-plane |
| φ (wire / azimuthal) | **0.66°** | ≈ 9.3 mm at entrance window |
| depth / z | — | **8.6 mm** |
| time (ToF) | **2.5–5.5 µs** (1–2.5 Å) | — |
| measured strip width | 7.85 ± 0.09 mm Gaussian → 6.0 mm net | — |

How the manual derives them (§3.2): 0.29° and 0.66° are *computed* from the cell
geometry; 0.38° and the 7.85 → 6.0 mm strip figure are *measured* (Abb. 3.5,
Gauss fit minus beam width); 8.6 mm is exactly the Gaussian-equivalent FWHM of
uniform binning in the b = 12.7 mm cell (12.7 × 2.355/√12 = 8.6); the ToF band
is that depth term "scaled with the wavelength" (manual's own words). For φ the
manual states explicitly that no broadening beyond the cell size occurs.

### Current state of the analysis

`analysis/analysis_powtex.C` bins hits into discrete wire/strip voxels, removes
±10 ns double counts, applies a **10 % FWHM Gaussian energy smear**, and computes
λ, 2θ, φ, d-spacing from the (exact) voxel centres. It has **no explicit spatial
or timing detector-response smearing** — resolution is currently only the
implicit geometric voxel binning.

### Concrete proposal

Only the **2θ excess** is a genuine detector-response term missing from the
simulation. The manual derives the other three figures purely from cell
geometry, which the discrete voxel binning already imposes — smearing with them
on top would double-count:

- **2θ:** the only genuine addition. 0.29° is the geometric (binning) part,
  already present via the strip binning; the measured 0.38° adds electronics +
  charge diffusion. Smear with the **quadrature excess**
  √(0.38² − 0.29²) ≈ **0.25° FWHM** — not the full 0.38°, and not a linear
  difference.
- **φ:** nothing to add. FWHM_φ = 0.66° *is* the wire-cell size (the manual:
  no broadening beyond the cell occurs) — fully realized by the wire binning;
  the measured excess is zero.
- **depth/z:** nothing to add. FWHM_z = 8.6 mm is pure cell-depth binning
  (12.7 × 2.355/√12) — already realized by the voxel binning. (And b = 12.7 mm
  itself is contradicted by grobes Design's 7.8 mm wire spacing, §3.)
- **ToF (→ λ):** nothing to add. FWHM_t = 2.5–5.5 µs is the depth term scaled
  by wavelength — the same geometric term again. The manual quotes no separate
  electronics timing jitter; if one is obtained later, *that* would be the
  term to add.

### Caveats before adopting

1. These figures are quoted for the **Jalousie mantle** segments. The endcap
   reuses the same segment technology, so they transfer *approximately*, not
   exactly — flag them as "mantle-derived" if applied to the endcap.
2. The absolute cell depth behind the z/ToF figures is uncertain upstream
   (12.7 mm manual vs 15.6 mm implied by grobes Design's 7.8 mm wire spacing,
   §3) — a further reason not to apply them as smears.
3. This changes the instrument resolution function of the *reconstruction*, not
   the Monte-Carlo transport — it belongs in `analysis_powtex.C`, alongside the
   existing energy smear, not in the geometry.

## 5. Recommendation

For the **endcap geometry**, the CDT *files* add nothing new — they confirm the
pipeline is grounded in CDT's own coordinate work, and `POWTEXsumo.xml` is the
most complete/current version. But the CDT voxel-derivation prescription (even
angular division of the module) prompted a re-analysis of the XML that revealed a
real geometry-fidelity gap in the C++: the **cassette wire-pitch fan** (§6). That
is the actionable geometry item. The Betriebshandbuch 2θ-resolution excess (§4)
remains the only *analysis*-side item; the gas-mixture units and wire-pitch
discrepancies (§3) are worth clarifying with CDT / fixing in
`PowtexMaterialsCatalog` when convenient.

## 6. Cassette shape fan — cassettes are **not** identical

Within a SUMO module the cassettes are **not** rigid copies of one another: a best-fit
rigid (Kabsch) transform from cassette 0 onto cassette *k* leaves a residual growing
linearly with *k*, up to 5.19 mm on SUMO5. The fanned dimension is the **wire pitch**,
which grows monotonically with cassette index (+0.6 % on SUMO1 to +3.4 % on SUMO5) while
strip pitch and the inter-plane cathode gap stay constant to < 0.1 %.

This was the source of the shape-model residual in the single-shape-per-module C++ of the
time. It is no longer a gap: §7 showed the fan is not extra information at all but an
emergent property of trilinear-subdividing a non-box envelope, and the construction was
reworked accordingly in commit `1da041c` (2026-07-28).

→ **Full measurements, per-module tables and the resolution:
[`geometry_from_xlsx.md`](geometry_from_xlsx.md) §2.**

## 7. Reconstructing the XML voxel map from the xlsx — and three workbook defects it exposes

The whole XML voxel map — **94,208 corner coordinates, centers *and* shapes** — is an exact
trilinear "inflation" of just **5 × 8 = 40 envelope corner points**, reproduced with zero
free parameters to 0.008 mm (centers) and 0.015 mm (shapes). The cassette fan of §6 is an
emergent consequence of the envelope being a general hexahedron rather than a box, not
stored information.

The reconstruction doubles as a cross-check and exposes three workbook defects: a
transposed `VIR`/`VAL` pair on SUMO5, a uniform ~0.44 mm offset on SUMO4 (both in the
`Sumo{t}` sheets' hand-typed Eckpunkte tables), and a mislabelled "midpoints ÷ 15" recipe
on the Main sheet. The first two are avoided by sourcing the Main sheet's live formulas
instead, which `extract/ods_to_envelope_header.py` does.

→ **Full derivation, residual tables and defect analysis:
[`geometry_from_xlsx.md`](geometry_from_xlsx.md) §3.**

### Bearing on the review

This **strengthens §1**: the xlsx is not merely the *source* of five reference voxels but
an independently verifiable source of the entire voxel lattice. It does **not** change the
§5 recommendation — the XML remains authoritative (it fixes φ, and stores everything at
final precision).
