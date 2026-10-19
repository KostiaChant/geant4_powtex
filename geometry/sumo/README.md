# Endcap (SUMO) geometry

The POWTEX endcaps are two rings of detectors, one at each end of the Mantel cylinder. Each
ring has 24 identical sectors around the beam axis. One sector holds five module types,
SUMO1 to SUMO5, with 2, 3, 4, 6 and 8 cassettes. A plain-language description of a SUMO
module is in [`extract/sumo_info.md`](extract/sumo_info.md).

This folder answers two questions:

1. **Where do the endcap's geometry numbers come from?**
2. **Does the Geant4 construction reproduce them?**

Contents: [What the C++ builds](#what-the-c-builds) ·
[Where the numbers come from](#where-the-numbers-come-from) ·
[Files](#files) · [Running the checks](#running-the-checks) ·
[History](#history-of-this-folder)

## What the C++ builds

Each module type is described by **8 corner points**: the corners of its gas volume, in
world coordinates. The shape they span is a box with uneven, non-parallel sides. The
builder splits it into a 16 × 16 grid of strips × wires per cathode side, and two sides per
cassette, by linear interpolation along all three edge directions (*trilinear*
interpolation). Every gas voxel is one cell of that split.

Nothing is fitted, and no cassette needs its own rotation: the slight fan-out from one
cassette to the next follows from the uneven shape by itself. Five module types × 8 corners
= **40 points** produce all 11,776 voxels of one sector, both their centres and their
shapes.

| To read about | Go to |
|---|---|
| how a voxel is computed from the corners, and the corner numbering | [`extract/endcap_geometry.md`](extract/endcap_geometry.md) |
| why 40 corners are enough | [`geometry_from_xlsx.md`](geometry_from_xlsx.md) |
| how the walls are built, and the proof that they have constant thickness | [`../../thickness_proof.md`](../../thickness_proof.md) |
| the C++ code | `src/endcap/SumoVoxelGrid.cc`, `src/endcap/EndcapDetectorBuilder.cc`, `include/DetectorConfig.hh` |

## Where the numbers come from

```
SUMO files/POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods     CDT workbook   (not in git)
      │   extract/extract_envelope.py   — reads the corner formulas on the "Main" sheet
      ▼
extract/sumo_envelope.json            40 corners + sector angles     (not in git)
      │   extract/gen_envelope_header.py
      ▼
include/endcap/SumoEnvelopeData.hh    the corners as C++ constants   (in git)
```

> **The first two files are not in git.** The CDT workbook is supplied material, and the
> JSON made from it is excluded with it (both listed in `.gitignore`). On a fresh clone you
> therefore cannot regenerate the header. The comment in `SumoEnvelopeData.hh` calls the
> JSON the "source of truth", but on any machine without the workbook the **header itself
> is the source**. Do not edit it by hand anyway: it is meant to be regenerated.

**One correction was made to the workbook by hand.** In Rev 16Sep2026, cell `Main!G121`
(SUMO5, corner `VIR`, value `Yv`) reads +61.661. This is a sign typo: it bends two faces of
SUMO5 by 11 and 34 mm. The copy in `SUMO files/` has it corrected to −61.661.

### The old reference file, `POWTEXsumo.xml`

`extract/POWTEXsumo.xml` is the Mantid instrument definition (IDF) of the endcap,
A. Houben 2019, and it is in git. It was built from the **previous** workbook revision
(Rev 04.12.2018), whose corners left some cassette faces slightly bent. The C++ now follows
Rev 16Sep2026 instead, so:

- corners differ from the XML by up to ~2.3 mm, and voxel centres by up to ~2.5 mm;
- every check that compares against the XML (`verify_grid_from_header.py`, the notebooks)
  now **measures that difference**. A large number there is expected, not a failure.

### Two errors in the workbook, avoided by reading a different sheet

Each module type has its own sheet, `Sumo1` … `Sumo5`, with a hand-typed table of corners.
Two of these tables are wrong:

- **SUMO5:** the values of corners `VIR` and `VAL` are swapped.
- **SUMO4:** all corners are shifted by the same ~0.44 mm.

The `Main` sheet holds the same corners, computed by formulas, and has neither error. So
`extract_envelope.py` reads the `Main` sheet. Checked against the 2018 revision, this
reproduced the XML to within 0.0083 mm (voxel centres) and 0.0155 mm (voxel shapes) for all
five types. Details in [`geometry_from_xlsx.md`](geometry_from_xlsx.md) §3.

## Files

### `extract/` — getting the geometry out of the CDT files

| File | What it does |
|---|---|
| `extract_envelope.py` | Workbook → `sumo_envelope.json`: the 40 corners in world coordinates, plus the sector angles and the frontal/rear layout. |
| `gen_envelope_header.py` | `sumo_envelope.json` → `include/endcap/SumoEnvelopeData.hh`. Needs only the Python standard library. |
| `sumo_xml.py` | Reads `POWTEXsumo.xml` into pandas tables (voxel positions and shapes), converted from metres to mm. |
| `endcap_geometry.md` | How a voxel is computed from the 8 corners; corner numbering; placement in the world. |
| `sumo_info.md` | What a SUMO detector is, in plain language. |
| `POWTEXsumo.xml` | The old reference voxel map (see above). |
| `legacy/` | The first, retired extraction method. Kept as a record only, but `sumo_placement.py` is still imported by `verify/sumo_compare.py`. See `legacy/README.md`. |

### `verify/` — checking the construction

| File | What it checks |
|---|---|
| `check_wall_closure.py` | **The main check of the current construction.** Rebuilds the intended solids from the corners and compares them, corner point by corner point, with the solids the C++ actually built (read from `SumoSolidDump.txt`). Then measures, on the built solids, the seam between every wall and the cap it meets (must be `wall_seam`), checks that every side wall meets the front and back walls without a gap, and checks that no gas plane vanishes. |
| `verify_constant_thickness.py` | Numerical check behind `thickness_proof.md`: walls and gaps have the intended thickness everywhere. |
| `verify_grid_from_header.py` | Recomputes the C++ voxel centres (`SumoVoxelGrid::Center`) in Python from the header and compares them with the XML (see above: now measures the revision difference). |
| `read_headers.py` | Reads `SumoEnvelopeData.hh` and `DetectorConfig.hh` for the three checks above. |
| `reconstruct_from_xlsx.py` | Rebuilds the XML voxel map from the workbook. Also imported by `extract/extract_envelope.py`. |
| `sumo_lookup.py` | Reads `SumoLookupTablePowtex.txt`, the lookup table the simulation writes. |
| `sumo_compare.py` | Compares that lookup table with the XML. Since the switch to trilinear cells this only tests the data path, so near-zero differences are expected. `asbuilt_side_width()` and the helpers it re-exports from `sumo_cassette` belong to the retired model and are not called. |
| `verify_endcap.ipynb`, `sumo_provenance_and_shape.ipynb`, `reconstruct_voxelmap_from_xlsx.ipynb` | Notebooks; kernel `powtex-venv`. |
| `legacy/` | Checks of the retired construction (`endcap_comparison_notes.md`, §1–§16). See `legacy/README.md`. |

### Why the three checks each have their own copy of the interpolation

`check_wall_closure.py`, `verify_constant_thickness.py` and `verify_grid_from_header.py`
each implement the trilinear interpolation and the module coordinate frame themselves, on
purpose. That code is what is being tested. If all three imported one shared copy, they
would agree with each other automatically, and an error in it would go unnoticed.

Only reading the C++ headers is shared (`read_headers.py`): it involves no geometry, and
copying values by hand is what went wrong before. `verify_constant_thickness.py` once had
the cassette gap typed in as 0.3 mm and kept checking against it for nine days after the
C++ had changed it to 1 µm.

## Running the checks

None of these run a simulation. Run them from the repository root. Each needs only numpy,
so the `cxx_geant4` environment works:

```bash
PY="mamba run -n cxx_geant4 python"

$PY geometry/sumo/verify/check_wall_closure.py         # prints PASS or FAIL
$PY geometry/sumo/verify/verify_constant_thickness.py  # prints AUDIT PASSED or FAILED
$PY geometry/sumo/verify/verify_grid_from_header.py    # prints the difference to the XML, ~2.5 mm today
```

### The solid dump for `check_wall_closure.py`

The check needs `SumoSolidDump.txt` in the repository root. If the file is missing or
holds no solids, the check stops with an error.

To create it (about a second; it builds the geometry and simulates no neutrons):

```bash
POWTEX_DUMP_SOLIDS=SumoSolidDump.txt ./Powtex macros/dump_endcap_solids.mac
```

The dump holds the endcap sides enabled in `DetectorConfig.hh`: frontal (`_EF_`), rear
(`_ER_`), or both. The check compares every side it finds. The file is overwritten on each
geometry build, so it always matches the last build.

### Regenerating the header

Only possible on a machine with the CDT workbook in `SUMO files/`:

```bash
$PY geometry/sumo/extract/extract_envelope.py      # rewrites sumo_envelope.json
$PY geometry/sumo/extract/gen_envelope_header.py   # rewrites include/endcap/SumoEnvelopeData.hh
```

Rebuild `Powtex` afterwards.

### Overlap check in Geant4

`macros/check_endcap_overlaps_census.mac` runs Geant4's own overlap check on the endcap.
Some of the overlaps it reports are not real. Geant4 11.4.2 misjudges whether a point lies
inside some slightly twisted `G4GenericTrap` solids. Before treating a reported overlap as a
geometry error, test the reported point against the exact solid.

## History of this folder

Three rounds of work live here. Only the last two describe the detector that is built
today. The first is kept because it records why the current method was chosen.

| When | Method | Files | Status |
|---|---|---|---|
| 2026-06-11 … 06-29 | a fitted shape per module type, plus a separate rotation and shift per cassette | `extract/legacy/`, `verify/legacy/` | **retired** in commit `1da041c` |
| 2026-07-14 … 07-27 | read the workbook, describe each module by its 8 corners | `geometry_from_xlsx.md`, `SUMO_files_review.md`, `extract/endcap_geometry.md`, `extract/extract_envelope.py`, `verify/reconstruct_from_xlsx.py` | **current** |
| 2026-07-28/29 | switch the C++ to 8 corners, and check the result | `verify/check_wall_closure.py`, `verify/verify_constant_thickness.py`, `verify/verify_grid_from_header.py` | **current** |
| 2026-09-28/29 | switch to workbook Rev 16Sep2026 | `include/endcap/SumoEnvelopeData.hh` regenerated | **current** |

### "Step N" and "Stage N" in older documents

Several documents refer to steps of a project plan that has since been deleted. All of
these steps belong to the retired method:

| Label | What it was |
|---|---|
| Step 1 | fitting the cassette shape per module type (`extract/legacy/cassette_geometry.md`) |
| Step 2 | rotating into the world frame and placing the 24 sectors (`extract/legacy/sumo_placement.py`) |
| Step 5 | first comparison of the built endcap with the XML (`verify/legacy/endcap_comparison_notes.md` §1–§10) |
| Step 6 | correcting the azimuthal tilt (§11) |
| Step 7 | fixing the voxel shape in `SumoVoxelGrid` (§13) |
| Step 8 | replacing the fitted placement with a table of per-cassette rotations and shifts (§12) |
| Stages 1–2 | recovering gas volume at the inner and outer edges (§16) |
