# Python helper scripts

Reference implementations and checks of the detector geometry. None of them is needed to
build or run the simulation, except `ods_to_workbook_header.py`, which generates
`include/endcap/SumoWorkbookData.hh` (read by the C++ and the checks). All need only numpy. Run them from the repository
root:

```bash
PY="mamba run -n cxx_geant4 python"
```

## Scripts

| Script | What it does | Prints |
|---|---|---|
| `ods_to_workbook_header.py` | CDT workbook → `include/endcap/SumoWorkbookData.hh` (workbook values the C++ builds from). Self-contained on purpose | — |
| `read_headers.py` | Reads `SumoWorkbookData.hh` (and computes its 40 world corners), `DetectorConfig.hh` and the detector IDs in `PowtexShared.hh` for the endcap checks | — |
| `check_wall_closure.py` | Compares the endcap solids the C++ built (`SumoSolidDump.txt`) with solids rebuilt from the corners, then measures wall-to-cap seams and wall corners on the built solids | PASS / FAIL |
| `verify_constant_thickness.py` | Endcap walls and gaps have the intended thickness everywhere (the numbers behind `docs/thickness_proof.md`) | AUDIT PASSED / FAILED |
| `sumo_voxel_map.py` | Recomputes every endcap voxel centre from the workbook (or the header, without it) and compares it with `SumoLookupTablePowtex.txt` | PASS / FAIL |

The endcap geometry itself is described in [`../docs/endcap_geometry.md`](../docs/endcap_geometry.md).

## Running the checks

The checks read files that `Powtex` writes. Write them first (about a second; it builds the
geometry and simulates no neutrons):

```bash
POWTEX_DUMP_SOLIDS=data/intermediate_files/SumoSolidDump.txt ./Powtex macros/dump_endcap_solids.mac
```

This writes `MantleLookupTablePowtex.txt`, `SumoLookupTablePowtex.txt` and `SumoSolidDump.txt`
into `data/intermediate_files/`, for the parts that `dump_endcap_solids.mac` builds (Mantle modules 0–1
and sectors 0–1 of both endcaps, set in `macros/debug_window.mac`, which it executes). Both endcap files hold
the sides that are built: frontal (`_EF_`), rear (`_ER_`), or both; `check_wall_closure.py` compares
every side it finds. All three files
are overwritten on each geometry build.

```bash
$PY python_helper_scripts/check_wall_closure.py
$PY python_helper_scripts/verify_constant_thickness.py
$PY python_helper_scripts/sumo_voxel_map.py
```

`check_wall_closure.py` warns when `./Powtex` is older than `DetectorConfig.hh`
or `SumoWorkbookData.hh`, or the dump is older than `./Powtex`. It does not look at
`src/endcap/*`: after editing those, rebuild and write the dump again even if no warning
appears.

## Regenerating the endcap header

Only possible with the CDT workbook in `data/` (not in git):

```bash
$PY python_helper_scripts/ods_to_workbook_header.py   # rewrites SumoWorkbookData.hh
```

Rebuild `Powtex` afterwards.

## Why each check has its own copy of the geometry arithmetic

`check_wall_closure.py`, `verify_constant_thickness.py` and `sumo_voxel_map.py` each implement
the trilinear interpolation and the SUMO module coordinate frame themselves, on purpose. That code
is what is being tested. If they imported one shared copy, they would agree with each other
automatically, and an error in it would go unnoticed.

`read_headers.py` is shared: it reads the C++ headers, because values copied by hand go stale
silently, and `read_workbook_corners` computes the endcap world corners in two ways. `raw` uses
the workbook's SUMO module matrix as is; `check_wall_closure.py` and `verify_constant_thickness.py`
use it as their reference corners, and so does `sumo_voxel_map.py` when the workbook is
missing. `rotated` uses the nearest rotation, as the C++ does; its difference from `raw` only
sets each SUMO module type's tolerance. `sumo_voxel_map.py` imports only the workbook's cell layout
from `ods_to_workbook_header.py`.
