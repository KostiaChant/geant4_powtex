# Endcap (SUMO) geometry — where it comes from and how it is checked

The POWTEX endcaps are two rings of tilted cassettes at each end of the Mantel cylinder,
24 azimuthal copies of a block of 5 module types (SUMO1…5, with 2/3/4/6/8 cassettes each).
This folder answers two questions: **where does that geometry come from**, and **does the
Geant4 construction actually reproduce it**.

## What the C++ builds today

Every gas voxel is an exact **trilinear cell of 8 corner points** — the corners of the
module type's sensitive volume, in world coordinates. There is no analytic shape fit and no
per-cassette placement transform: the cassette-to-cassette fan falls out of subdividing a
general (non-box) hexahedron, so 40 numbers regenerate all 11,776 voxels of a reference
sector, centres and shapes, to the IDF's own storage rounding.

| | |
|---|---|
| recipe | [`extract/endcap_geometry.md`](extract/endcap_geometry.md) |
| why 40 corners suffice | [`geometry_from_xlsx.md`](geometry_from_xlsx.md) |
| wall construction + its proof | [`../../thickness_proof.md`](../../thickness_proof.md) |
| C++ | `src/endcap/SumoVoxelGrid.cc`, `src/endcap/EndcapDetectorBuilder.cc`, `include/DetectorConfig.hh` |

## The data chain

```
SUMO files/POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods   (CDT, NOT tracked)
      │   extract/extract_envelope.py   ← reads the Main sheet's live formulas
      ▼
extract/sumo_envelope.json          40 corners + phi tiling      (NOT tracked, .gitignore:58)
      │   extract/gen_envelope_header.py
      ▼
include/endcap/SumoEnvelopeData.hh  constexpr corner arrays      (tracked)
```

`extract/POWTEXsumo.xml` (the Mantid IDF, A. Houben 2019) is tracked. It was built from the
previous workbook revision (Rev 04.12.2018), whose corners left some cassette faces
non-planar. Since Rev 16Sep2026 (revised Main-sheet corner block; SUMO5 VIR Yv sign typo in
`Main!G121` corrected to −61.661 before use) the C++ follows the workbook, and corners
differ from the XML by up to ~2.3 mm. The XML-based checks below describe the old revision.

> **Two links in this chain are not in git.** The CDT workbook is excluded as supplied
> material (`.gitignore:49`) and the envelope JSON with it (`.gitignore:58`). So a fresh
> clone cannot run `extract_envelope.py`, cannot regenerate the header, and cannot re-derive
> it from the workbook. `SumoEnvelopeData.hh:5` names the JSON as "source of truth", which
> holds only on a machine that has the workbook — for everyone else the tracked header *is*
> the source, and `verify/verify_grid_from_header.py` (header vs the tracked XML) is the
> check that still works without it.

### Two workbook defects, avoided rather than patched

The `Sumo{t}` sheets' hand-typed corner tables carry a transposed `VIR`/`VAL` pair on SUMO5
and a uniform ~0.44 mm offset on SUMO4. The `Main` sheet holds the same corners behind its
own live rotation/translation formulas and has neither, so `extract_envelope.py` reads that
instead. All five types now reconstruct the XML to ≤0.0083 mm (centres) and ≤0.0155 mm
(shapes). Derivation in [`geometry_from_xlsx.md`](geometry_from_xlsx.md) §3.

## Three generations of work live here

Only the third describes the detector that is built. The other two are kept because they
record *why* the current model was chosen.

| when | model | files | status |
|---|---|---|---|
| 2026-06-11 … 06-29 | analytic shape fit per module + per-cassette Kabsch `(R,t)` | `extract/legacy/`, `verify/legacy/` | **retired** by `1da041c` |
| 2026-07-14 … 07-27 | xlsx provenance → 8-corner envelope | `geometry_from_xlsx.md`, `SUMO_files_review.md`, `extract/endcap_geometry.md`, `extract/extract_envelope.py`, `verify/reconstruct_from_xlsx.py` | **current** |
| 2026-07-28/29 | C++ cutover + its audits | `verify/check_wall_closure.py`, `verify/verify_constant_thickness.py`, `verify/verify_grid_from_header.py` | **current** |

### "Step N" and "Stage N"

Several documents index into a project plan that no longer exists at the repo root. The
numbers mean:

| label | what it was |
|---|---|
| Step 1 | per-module analytic cassette shape fit (`extract/legacy/cassette_geometry.md`) |
| Step 2 | world-frame rotation chain and phi tiling (`extract/legacy/sumo_placement.py`) |
| Step 5 | first LUT-vs-IDF verification of the built endcap (`verify/legacy/endcap_comparison_notes.md` §1–§10) |
| Step 6 | azimuthal tilt correction (§11) |
| Step 7 | `SumoVoxelGrid` shape fix (§13) |
| Step 8 | per-cassette `(R,t)` placement table replacing the analytic placement (§12) |
| Stages 1–2 | inner/outer gas recovery (§16) |

All of the above belong to the retired construction.

## What's here

### `extract/` — getting the geometry out of the CDT files

- `extract_envelope.py` → `sumo_envelope.json` — the 40 corners in the world frame, plus
  the phi/forward-backward metadata. Asserts the trilinear reconstruction against the XML.
- `gen_envelope_header.py` → `include/endcap/SumoEnvelopeData.hh` — stdlib only.
- `sumo_xml.py` — streaming `iterparse` reader for `POWTEXsumo.xml`; `<location>` and
  `<hexahedron>` as DataFrames, metres → mm.
- `endcap_geometry.md` — the trilinear recipe, corner-index convention, placement.
- `sumo_info.md` — plain-language primer on what a SUMO detector is.
- `legacy/` — the retired first pipeline, provenance only. One piece is still imported
  (`sumo_placement.to_world` / `phi_angles`); see `legacy/README.md`.

### `verify/` — checking the construction

- `check_wall_closure.py` — **the main current-construction check.** Reconstructs the
  intended walls from the envelope, then compares vertex-for-vertex against the solids the
  builder actually created (`SumoSolidDump.txt`). Cited from `DetectorConfig.hh:106,147`.
- `verify_constant_thickness.py` — numerical audit backing `thickness_proof.md`.
- `verify_grid_from_header.py` — replicates `SumoVoxelGrid::Center` in Python from the
  generated header, compares to the XML.
- `read_headers.py` — shared parsers for `SumoEnvelopeData.hh` and `DetectorConfig.hh`.
- `reconstruct_from_xlsx.py` — the xlsx ↔ XML reconstruction; also imported by
  `extract/extract_envelope.py`.
- `sumo_lookup.py` — reader for `SumoLookupTablePowtex.txt`.
- `sumo_compare.py` — LUT vs XML placement comparison. Post-rework this is a plumbing
  check (near-zero residual is expected by construction); its `asbuilt_side_width()` and the
  re-exported `sumo_cassette` helpers describe the retired model and are not called.
- `legacy/` — the verification record of the retired construction
  (`endcap_comparison_notes.md`, §1–§16). See `verify/legacy/README.md`.
- Notebooks: `verify_endcap.ipynb`, `sumo_provenance_and_shape.ipynb`,
  `reconstruct_voxelmap_from_xlsx.ipynb` (kernel `powtex-venv`).

### Why some code is deliberately repeated

`check_wall_closure.py`, `verify_constant_thickness.py` and `verify_grid_from_header.py`
each write their own trilinear interpolation and module-local frame. That is intentional:
those are the recipe under test, so importing one shared copy would make the three agree by
construction instead of by agreement. Only the *header parsing* is shared
(`read_headers.py`) — it carries no physics, and hardcoding it is what let
`verify_constant_thickness.py` audit a 0.3 mm cassette gap for nine days after the build cut
it to 1 µm.

## Running the checks

None of these start a simulation.

```bash
cd <repo root>
P=/home/kostiantyn/miniforge3/envs/powtex-venv/bin/python3

$P geometry/sumo/verify/check_wall_closure.py
$P geometry/sumo/verify/verify_constant_thickness.py
$P geometry/sumo/verify/verify_grid_from_header.py
```

`check_wall_closure.py`'s agreement layer needs `SumoSolidDump.txt`; without it the
assertions still run and that layer reports SKIPPED. Regenerate it in about a second
(geometry only, no `beamOn`):

```bash
POWTEX_DUMP_SOLIDS=SumoSolidDump.txt ./Powtex macros/dump_endcap_solids.mac
```

Regenerating the envelope and the header needs the CDT workbook:

```bash
$P geometry/sumo/extract/extract_envelope.py       # rewrites sumo_envelope.json
$P geometry/sumo/extract/gen_envelope_header.py    # rewrites SumoEnvelopeData.hh
```

The Geant4-side overlap census is `macros/check_endcap_overlaps_census.mac`.
