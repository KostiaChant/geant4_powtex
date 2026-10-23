# Python helper scripts

Reference implementations and checks of the detector geometry. None of them is needed to
build or run the simulation, except `ods_to_envelope_header.py`, which generates
`include/endcap/SumoWorkbookData.hh` (read by the C++) and `include/endcap/SumoEnvelopeData.hh`
(read by the checks). All need only numpy. Run them from the repository
root:

```bash
PY="mamba run -n cxx_geant4 python"
```

## Scripts

| Script | What it does | Prints |
|---|---|---|
| `jalousie_grid.py` | Python port of the Mantel voxel grid; mirrors `MantelDetectorBuilder.cc` variable for variable. Imported by `check_mantel_lookup.py` | — |
| `check_mantel_lookup.py` | Recomputes every Mantel voxel centre and compares it with `LookupTablePowtex.txt` | PASS / FAIL |
| `ods_to_envelope_header.py` | CDT workbook → `include/endcap/SumoWorkbookData.hh` (workbook values the C++ builds from) and `include/endcap/SumoEnvelopeData.hh` (the 40 world corners, raw module matrix). Self-contained on purpose | — |
| `read_headers.py` | Reads `SumoEnvelopeData.hh`, `SumoWorkbookData.hh` and `DetectorConfig.hh` for the endcap checks | — |
| `check_wall_closure.py` | Compares the endcap solids the C++ built (`SumoSolidDump.txt`) with solids rebuilt from the corners, then measures wall-to-cap seams and wall corners on the built solids | PASS / FAIL |
| `verify_constant_thickness.py` | Endcap walls and gaps have the intended thickness everywhere (the numbers behind `plans/thickness_proof.md`) | AUDIT PASSED / FAILED |
| `sumo_voxel_map.py` | Recomputes every endcap voxel centre from the workbook (or the header, without it) and compares it with `SumoLookupTablePowtex.txt` | PASS / FAIL |

The endcap geometry itself is described in [`../docs/endcap_geometry.md`](../docs/endcap_geometry.md).

## Running the checks

The checks read files that `Powtex` writes. Write them first (about a second; it builds the
geometry and simulates no neutrons):

```bash
POWTEX_DUMP_SOLIDS=data/intermediate_files/SumoSolidDump.txt ./Powtex macros/dump_endcap_solids.mac
```

This writes `LookupTablePowtex.txt` (if the Mantel is enabled in `DetectorConfig.hh`),
`SumoLookupTablePowtex.txt` and `SumoSolidDump.txt` (if an endcap is enabled) into
`data/intermediate_files/`. Both endcap files hold the sides that are enabled: frontal (`_EF_`), rear
(`_ER_`), or both; `check_wall_closure.py` compares every side it finds. All three files
are overwritten on each geometry build.

```bash
$PY python_helper_scripts/check_mantel_lookup.py
$PY python_helper_scripts/check_wall_closure.py
$PY python_helper_scripts/verify_constant_thickness.py
$PY python_helper_scripts/sumo_voxel_map.py
```

`check_wall_closure.py` warns when `./Powtex` is older than `DetectorConfig.hh`,
`SumoEnvelopeData.hh` or `SumoWorkbookData.hh`, or the dump is older than `./Powtex`. It does not look at
`src/endcap/*`: after editing those, rebuild and write the dump again even if no warning
appears.

## Regenerating the endcap headers

Only possible with the CDT workbook in `data/` (not in git):

```bash
$PY python_helper_scripts/ods_to_envelope_header.py   # rewrites SumoWorkbookData.hh and SumoEnvelopeData.hh
```

Rebuild `Powtex` afterwards.

## Why each check has its own copy of the geometry arithmetic

`check_wall_closure.py`, `verify_constant_thickness.py` and `sumo_voxel_map.py` each implement
the trilinear interpolation and the module coordinate frame themselves, on purpose. That code
is what is being tested. If they imported one shared copy, they would agree with each other
automatically, and an error in it would go unnoticed.

Only reading the C++ headers is shared (`read_headers.py`): it involves no geometry, and
copying values by hand is what went wrong before. One exception: `read_workbook_corners`
computes the world corners both with the raw module matrix and with the nearest rotation
the C++ uses. `check_wall_closure.py` and `sumo_voxel_map.py` use the difference only to
size each SUMO type's tolerance, never as the reference they compare with. `verify_constant_thickness.py` once had the
cassette gap typed in as 0.3 mm and kept checking against it for nine days after the C++ had
changed it to 1 µm. `sumo_voxel_map.py` imports only the workbook's cell layout from
`ods_to_envelope_header.py`, not its rotations.
