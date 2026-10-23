"""
sumo_voxel_map.py
-----------------
Python reference for the endcap voxel map: computes the world-frame centre of every SUMO gas
voxel from the CDT workbook and checks it against SumoLookupTablePowtex.txt, the table the
simulation writes from its own placement transforms (EndcapDetectorBuilder.cc).

Chain under test:
  workbook -> ods_to_envelope_header.py -> SumoWorkbookData.hh -> SumoWorldCorners /
  SumoVoxelGrid / EndcapDetectorBuilder -> lookup table (including its strip/wire/cassette
  numbering).

The reference uses the workbook's module matrix as is, like SumoEnvelopeData.hh. The build
replaces it by the nearest true rotation, which moves the voxels on purpose (by up to
0.19 mm, SUMO3). So each SUMO type is allowed that type's largest corner shift between the
two (computed by read_headers.read_workbook_corners) on top of the table's rounding.

Only the workbook's cell layout (where the cells are, how to read them) is imported from
ods_to_envelope_header.py. The module -> CDT transform, the CDT -> world rotation, the
trilinear voxel centre and the sector / rear-endcap rotation are written out again here on
purpose: a reference that imports the arithmetic it checks proves nothing about it.

The workbook is not in git. Without it the corners come from SumoEnvelopeData.hh, and only
header -> lookup table is checked.

Write the lookup table first (geometry only, ~1 s), then run, both from the repository root:
  ./Powtex macros/dump_endcap_solids.mac
  mamba run -n cxx_geant4 python python_helper_scripts/sumo_voxel_map.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
from ods_to_envelope_header import (  # noqa: E402  (workbook layout only, see above)
    MAIN_BLOCK_START,
    MAIN_CORNER_ROW_ORDER,
    MAIN_ORIGIN_ROW,
    WORKBOOK,
    _cell,
    _parse_point,
    load_main_sheet,
)
from read_headers import (  # noqa: E402
    CONFIG_HH, ENVELOPE_HH, WORKBOOK_HH, read_envelope, read_layout, read_workbook_corners,
)

LOOKUP_TABLE = ROOT / "data/intermediate_files/SumoLookupTablePowtex.txt"
TOLERANCE_MM = 1e-3  # the table prints %9.3f, so rounding alone reaches 0.87 um
# Each type's limit adds its rotation shift to this (see the docstring).

# CDT frame (beam = x) -> Geant4 world frame (beam = z), written as where each CDT axis
# lands: x -> -z, y -> -x, z -> +y. ods_to_envelope_header.py builds it as Ry(+90) Rx(-90).
CDT_TO_WORLD = np.column_stack([[0., 0., -1.], [-1., 0., 0.], [0., 1., 0.]])

# Corner order of SumoEnvelopeData.hh (see the comment at its top).
HEADER_CORNER_ORDER = ["VIL", "VIR", "VAL", "VAR", "HIL", "HIR", "HAL", "HAR"]


def corners_from_workbook(sumo_type: int, main_sheet) -> dict[str, np.ndarray]:
    """World-frame corners {name: xyz (mm)} of one SUMO type, from the Main sheet."""
    first_row = MAIN_BLOCK_START[sumo_type]
    origin = _parse_point(_cell(main_sheet, MAIN_ORIGIN_ROW[sumo_type], 15))
    axis_points = {_cell(main_sheet, r, 10): _parse_point(_cell(main_sheet, r, 15))
                   for r in range(first_row, first_row + 3)}
    # Module axes in the CDT frame: unit vectors from the module origin to Xs, Ys, Zs.
    axes = [axis_points[name] - origin for name in ("Xs", "Ys", "Zs")]
    module_to_cdt = np.column_stack([a / np.linalg.norm(a) for a in axes])
    corners = {}
    for row, name in enumerate(MAIN_CORNER_ROW_ORDER):
        local = np.array([_cell(main_sheet, first_row + row, col) for col in (6, 7, 8)], float)
        corners[name] = CDT_TO_WORLD @ (module_to_cdt @ local + origin)
    return corners


def reference_centres(corners: dict[str, np.ndarray], n_planes: int, layout) -> np.ndarray:
    """Voxel centres [strip, wire, plane, xyz] of one module type in the phi = 0 frontal sector.

    Each centre is the trilinear point at the middle of its cell; u runs V -> H (strip),
    v runs I -> A (wire), w runs L -> R (plane).
    """
    u, v, w = np.meshgrid((np.arange(layout.n_strips) + 0.5) / layout.n_strips,
                          (np.arange(layout.n_wires) + 0.5) / layout.n_wires,
                          (np.arange(n_planes) + 0.5) / n_planes, indexing="ij")
    centres = np.zeros(u.shape + (3,))
    for name, xyz in corners.items():
        weight = ((u if name[0] == "H" else 1 - u)
                  * (v if name[1] == "A" else 1 - v)
                  * (w if name[2] == "R" else 1 - w))
        centres += weight[..., None] * xyz
    return centres


def sector_rotation(det_id: int, sector: int, layout) -> np.ndarray:
    """EndcapDetectorBuilder's Rsec for a recorded sector number (= ring slot + 1)."""
    phi = np.radians(layout.phi_start + (sector - 1) * layout.phi_step)
    c, s = np.cos(phi), np.sin(phi)
    rotation = np.array([[c, s, 0.], [-s, c, 0.], [0., 0., 1.]])  # Rz(-phi)
    if det_id == layout.rear_det_id:
        rotation = np.diag([-1., 1., -1.]) @ rotation  # then Ry(180 deg)
    return rotation


def main() -> int:
    if not LOOKUP_TABLE.exists() or LOOKUP_TABLE.stat().st_size == 0:
        sys.exit(f"{LOOKUP_TABLE.name} is missing or empty: enable an endcap and run "
                 "./Powtex macros/dump_endcap_solids.mac from the repository root first")
    for source in (CONFIG_HH, ENVELOPE_HH, WORKBOOK_HH):
        if source.stat().st_mtime > LOOKUP_TABLE.stat().st_mtime:
            print(f"WARNING: {source.name} is newer than {LOOKUP_TABLE.name}. If that edit "
                  "changed the geometry, rebuild Powtex and rewrite the table first.")

    layout = read_layout()
    header_corners, n_planes = read_envelope()
    if WORKBOOK.exists():
        main_sheet = load_main_sheet()
        corners = [corners_from_workbook(t, main_sheet) for t in range(1, 6)]
        print(f"Corners from the workbook ({WORKBOOK.name}): "
              "checks workbook -> header -> lookup table")
    else:
        corners = [dict(zip(HEADER_CORNER_ORDER, c)) for c in header_corners]
        print(f"Workbook not found, corners from {ENVELOPE_HH.name}: "
              "checks header -> lookup table only")
    centres = [reference_centres(c, n, layout) for c, n in zip(corners, n_planes)]
    # A voxel centre is a weighted mean of the 8 corners and the sector rotation keeps
    # lengths, so a centre moves by at most the largest corner shift.
    raw, rotated = read_workbook_corners()
    tolerance = np.linalg.norm(raw - rotated, axis=2).max(1) + TOLERANCE_MM
    voxels_per_sector = sum(c[..., 0].size for c in centres)

    table = np.loadtxt(LOOKUP_TABLE, ndmin=2)
    # Columns: detID sector module cassette wire strip counter x y z
    det_id, sector, module, cassette, wire, strip, counter = table[:, :7].astype(int).T
    plane = 2 * cassette + counter
    predicted = np.full((len(table), 3), np.nan)
    failed = False
    for d, s in sorted(set(zip(det_id, sector))):
        rows = (det_id == d) & (sector == s)
        if d not in (layout.frontal_det_id, layout.rear_det_id):
            print(f"FAIL: unknown detID {d} in {LOOKUP_TABLE.name}")
            failed = True
            continue
        if rows.sum() != voxels_per_sector:
            print(f"FAIL: detID {d} sector {s} has {rows.sum()} rows, "
                  f"expected {voxels_per_sector}")
            failed = True
        rotation = sector_rotation(d, s, layout)
        for m in range(1, 6):
            sel = rows & (module == m)
            predicted[sel] = centres[m - 1][strip[sel], wire[sel], plane[sel]] @ rotation.T
    residual = np.linalg.norm(predicted - table[:, 7:10], axis=1)

    print(f"\n{'endcap':<8} {'sectors':<10} {'SUMO':>4} {'voxels':>7} {'max |d| [mm]':>13} "
          f"{'limit [mm]':>11}")
    for d, side in ((layout.frontal_det_id, "frontal"), (layout.rear_det_id, "rear")):
        sectors = sorted(set(sector[det_id == d]))
        for m in range(1, 6):
            sel = (det_id == d) & (module == m)
            if sel.any():
                print(f"{side:<8} {f'{sectors[0]}-{sectors[-1]}':<10} {m:>4} "
                      f"{sel.sum():>7} {np.nanmax(residual[sel]):>13.5f} "
                      f"{tolerance[m - 1]:>11.5f}")

    excess = residual - tolerance[module - 1]
    worst = np.nanargmax(excess)
    if not excess[worst] <= 0:
        print(f"\nlargest excess {excess[worst]:.4f} mm over the limit, at table row "
              f"{worst + 1}: {' '.join(str(int(x)) for x in table[worst, :7])}")
        failed = True
    if failed:
        print("\nFAIL: the lookup table does not match the voxel map computed here "
              "(limit per SUMO type above)")
    else:
        print(f"\nPASS: all {len(table)} voxel centres match within their SUMO type's limit")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
