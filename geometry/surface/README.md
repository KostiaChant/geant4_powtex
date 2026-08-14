# Mantel geometry vs the Betriebshandbuch

The POWTEX Jalousie operating manual specifies the detector. This folder checks two descriptions
of it against that specification: the Geant4 C++ voxel grid and the Mantid Instrument Definition
File `POWTEXsurface.xml`.

The verdicts are in `comparison_notes.md`:

| manual quantity | verdict |
|---|---|
| strip layout, 2θ = 0.469° fixed with depth | C++ correct, the IDF deviates by a full strip width |
| tilt η = 10° | C++ correct, the IDF implies 9.13° |
| wire-row pitch 15.650 mm | IDF correct to 0.3 %, the C++ is 1.0 % high |
| active height per bank 7.050 mm | neither is closer — both within 0.05 mm; but the C++ places a voxel 150 µm thinner than the gas bank it builds |

Comparing the Python port against a real Geant4 lookup table is also what exposed the integer
division `G4double Alz = 255 / 2 * mm;` in `MantelDetectorBuilder.cc`.

## What's here

- `jalousie_grid.py` — pure-Python port of the Mantel Jalousie voxel grid, in mm. Mirrors
  `include/DetectorConfig.hh`, `src/mantel/MantelDetectorBuilder.cc`, `src/JalousieVoxelGrid.cc`
  and `src/mantel/MantelLookupTableWriter.cc`.
- `surface_xml.py` — streaming (`ET.iterparse`) parser for `POWTEXsurface.xml`; extracts
  segment-local voxel centres and hexahedron shapes and implements the IDF rotation chain that
  places the 232 azimuthal segment copies.
- `grid_compare.py` — the comparison engine: `(S,a,e)` ↔ `(strip i, wire j, counter)` index
  mapping, hexahedron dimension extraction, pitch analysis, Kabsch alignment. Its `kabsch` and
  `hexahedron_dims` are imported by scripts under `../sumo/` as well.
- `compare_grids.ipynb` — presentation notebook tying the three together.
- `POWTEXsurface.xml` — the IDF input (tracked).
- `LookupTablePowtex.txt` — generated Geant4 reference, not tracked.

## Regenerating `LookupTablePowtex.txt`

The notebook validates the Python port against a real Geant4 lookup table. That table is written
from `MantelDetectorBuilder::Construct`, i.e. at detector construction time, so a 1-event run is
enough. It has to be produced with the geometry the port assumes, which means setting in
`include/DetectorConfig.hh`:

- `PowtexDetectorConfig::enable_mantel` → `true`
- `MantelConfig::no_modulesM` → `2` (matches `jalousie_grid.py`'s default; gives 98304 rows =
  2 modules × 8 segments × 16 wires × 96 half-strips × 4 counters)
- `MantelConfig::init_angleM` → leave at its default `-39.9375`, which `jalousie_grid.py`
  also defaults to

`init_angleM` was `-36.` until 2026-08-13, described here as "the IDF's own module-ring start
angle". That reading does not hold: the only live sweep in `POWTEXsurface.xml` is
`<locations n-elements="232" rot="-41.625" rot-end="218.250" axis-x="1.0">`, i.e. 232 copies about
the **x** axis, and `rot="-36" rot-end="216"` appears only inside an XML comment. Probing the file
through `surface_xml.py` shows a segment spanning x −1034…+1034 (long axis), y 809…1041 (radial),
z −37…+10 (thickness) — so the file is built with the beam along **x**, matching the
`<!--along-beam axis="x"-->` alternative that its own header leaves commented out while
`along-beam z` is active. The IDF start angle therefore cannot be carried into this frame without
first establishing how the two relate, which no comparison in this folder has done — every
position check here works inside a single segment. The pitch it pins down, 1.125° exactly, *is*
frame-independent and is used.

Then rebuild and run from the project root:

```bash
./scripts/compile_Powtex_cmake.sh
./Powtex --input-file data/input/VitessDataPOWTEX/noutascii_reduced.dat macros/run.mac
cp LookupTablePowtex.txt geometry/surface/LookupTablePowtex.txt
```
