"""
check_mantel_lookup.py
----------------------
Checks jalousie_grid.py, the Python reference of the Mantel voxel grid, against
LookupTablePowtex.txt, the table the simulation writes from the same G4Transform3D objects
it places (MantelDetectorBuilder.cc). Every field of jalousie_grid.MantelConfig is read from
include/DetectorConfig.hh, so the reference describes the configuration that was compiled.

Write the lookup table first (geometry only, ~1 s), then run, both from the repository root:
  ./Powtex macros/dump_endcap_solids.mac
  mamba run -n cxx_geant4 python python_helper_scripts/check_mantel_lookup.py
"""

from __future__ import annotations

import dataclasses
import math
import re
import sys
from pathlib import Path

import numpy as np

from jalousie_grid import JalousieGrid, MantelConfig

ROOT = Path(__file__).resolve().parents[1]
CONFIG_HH = ROOT / "include" / "DetectorConfig.hh"
LOOKUP_TABLE = ROOT / "data/intermediate_files/LookupTablePowtex.txt"
TOLERANCE_MM = 1e-3  # the table prints 3 decimals, so rounding alone reaches 0.87 um

GEANT4_UNITS = {"mm": 1.0, "cm": 10.0, "um": 1e-3, "deg": math.pi / 180}
KEY_COLUMNS = ("det_id", "sector", "modseg", "wire", "strip", "counter")


def read_mantel_config() -> MantelConfig:
    """MantelConfig as compiled: each field jalousie_grid mirrors, read from DetectorConfig.hh."""
    txt = CONFIG_HH.read_text()
    block = txt[txt.index("struct MantelConfig"):]
    block = re.sub(r"//.*", "", block[:block.index("\n};")])
    initialisers = dict(re.findall(r"G4(?:double|int)\s+(\w+)\s*=\s*([^;]+);", block))
    values = {}
    for field in dataclasses.fields(MantelConfig):
        expression = initialisers.get(field.name)
        if expression is None or not re.fullmatch(r"[\d.\s*/+\-a-z]+", expression):
            sys.exit(f"{CONFIG_HH}: cannot read MantelConfig::{field.name}")
        values[field.name] = eval(expression, {"__builtins__": {}}, GEANT4_UNITS)
    return MantelConfig(**values)


def main() -> int:
    if not LOOKUP_TABLE.exists() or LOOKUP_TABLE.stat().st_size == 0:
        sys.exit(f"{LOOKUP_TABLE.name} is missing or empty: enable the Mantel and run "
                 "./Powtex macros/dump_endcap_solids.mac from the repository root first")
    if CONFIG_HH.stat().st_mtime > LOOKUP_TABLE.stat().st_mtime:
        print(f"WARNING: {CONFIG_HH.name} is newer than {LOOKUP_TABLE.name}. If that edit "
              "changed the geometry, rebuild Powtex and rewrite the table first.")

    config = read_mantel_config()
    reference = JalousieGrid(config).world_centers()
    reference_keys = np.column_stack([reference[name] for name in KEY_COLUMNS])
    reference_xyz = np.column_stack([reference[name] for name in ("vx", "vy", "vz")])

    table = np.loadtxt(LOOKUP_TABLE, ndmin=2)
    # Columns: detID sector module*100+segment wire strip counter x y z
    table_keys, table_xyz = table[:, :6].astype(int), table[:, 6:9]

    print(f"MantelConfig from {CONFIG_HH.name}: no_modulesM {config.no_modulesM}, "
          f"module_first {config.module_first}, module_count {config.module_count}")
    if len(table_keys) != len(reference_keys):
        print(f"\nFAIL: {LOOKUP_TABLE.name} has {len(table_keys)} rows, "
              f"jalousie_grid.py gives {len(reference_keys)}")
        return 1
    reference_order = np.lexsort(reference_keys.T[::-1])
    table_order = np.lexsort(table_keys.T[::-1])
    if not np.array_equal(reference_keys[reference_order], table_keys[table_order]):
        print(f"\nFAIL: the voxel numbering in {LOOKUP_TABLE.name} differs from jalousie_grid.py")
        return 1
    residual = np.linalg.norm(reference_xyz[reference_order] - table_xyz[table_order], axis=1)

    worst = residual.argmax()
    print(f"{len(table)} voxels, max |d| = {residual[worst]:.5f} mm, "
          f"at {' '.join(str(k) for k in table_keys[table_order][worst])}")
    if residual[worst] > TOLERANCE_MM:
        print(f"\nFAIL: the lookup table does not match jalousie_grid.py "
              f"(tolerance {TOLERANCE_MM} mm)")
        return 1
    print(f"\nPASS: all {len(table)} voxel centres match within {TOLERANCE_MM} mm")
    return 0


if __name__ == "__main__":
    sys.exit(main())
