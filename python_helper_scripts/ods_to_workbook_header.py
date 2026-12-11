"""Generate ``include/endcap/SumoWorkbookData.hh`` directly from the CDT workbook
``POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods``: per SUMO module type the 8 local corners,
the SUMO module origin and the Xs/Ys/Zs axis points, copied unchanged (only the corner order is
canonical, see below). ``SumoWorldCorners.cc`` turns them into world corners, with the SUMO module
rotation made orthonormal by CLHEP's rectify().

Self-contained: needs only numpy and the standard library (e.g. the ``cxx_geant4`` env).

Every voxel of the endcap is an exact trilinear cell of 8 envelope corners per SUMO module type (the
sensitive volume's outer corners, "Eckpunkte" VIL..HAR). The values come from the ``Main``
sheet only: its local corner block (orange cells) and the SUMO module frame that Main's own live
axis-reference formulas give -- not the per-type ``Sumo{t}`` sheets, whose hand-typed corner
tables contain errors. The workbook in ``data/`` has SUMO5 VIR Yv (Main!G121) corrected from
the delivered +61.661 to -61.661.

Corner names (German, by octant) map onto the (strip, wire, plane) index cube:
  V/H  Vorne/Hinten  (front/back)  -> strip axis   V = strip 0,  H = strip 15
  I/A  Innen/Aussen  (inner/outer) -> wire axis    I = wire 0,   A = wire 15
  L/R  Links/Rechts  (left/right)  -> plane axis   L = plane 0,  R = plane n_planes-1
Canonical header order (index 0..7): VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR,
i.e. ``is*4 + iw*2 + ip`` for (is, iw, ip) = (strip, wire, plane) in {0, 1} -- the ordering
``SumoVoxelGrid::LocalCorner`` relies on.

Run ``python python_helper_scripts/ods_to_workbook_header.py`` from the repository root.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
WORKBOOK = ROOT / "data" / "POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods"
WORKBOOK_OUT = ROOT / "include" / "endcap" / "SumoWorkbookData.hh"

# Canonical corner order: index = is*4 + iw*2 + ip, (is,iw,ip)=(strip,wire,plane) in {0,1}.
CORNER_ORDER = ["VIL", "VIR", "VAL", "VAR", "HIL", "HIR", "HAL", "HAR"]

# Physical cassettes per SUMO module type 1..5 (2 anode planes per cassette).
CASSETTES = [2, 3, 4, 6, 8]

# Main sheet, per SUMO module type: the Ortsvektor row (SUMO module origin,
# col O = "Punkt: (x;y;z)") and the first row of the 8-row local-corner block (col A == sumo_type).
MAIN_ORIGIN_ROW = {1: 74, 2: 75, 3: 76, 4: 77, 5: 78}
MAIN_BLOCK_START = {1: 81, 2: 90, 3: 99, 4: 108, 5: 117}

# Corner each row of a Main-sheet 8-row block holds.
MAIN_CORNER_ROW_ORDER = ["VIL", "HIL", "VAL", "HAL", "VIR", "HIR", "VAR", "HAR"]

_ODS = {
    "table": "urn:oasis:names:tc:opendocument:xmlns:table:1.0",
    "office": "urn:oasis:names:tc:opendocument:xmlns:office:1.0",
}


def load_main_sheet(path=WORKBOOK) -> list[list]:
    """Return the cached cell values of the .ods ``Main`` sheet as rows of floats/strings/None.

    Repeated empty rows/cells (ODS run-length encoding) are capped at 1024, far beyond
    the Main sheet's used range.
    """
    tag = lambda ns, name: f"{{{_ODS[ns]}}}{name}"  # noqa: E731
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read("content.xml"))
    table = next(t for t in root.iter(tag("table", "table")) if t.get(tag("table", "name")) == "Main")
    rows = []
    for row in table.iter(tag("table", "table-row")):
        cells = []
        for cell in row:
            if cell.tag not in (tag("table", "table-cell"), tag("table", "covered-table-cell")):
                continue
            kind = cell.get(tag("office", "value-type"))
            if kind in ("float", "percentage", "currency"):
                value = float(cell.get(tag("office", "value")))
            elif kind == "string":
                value = "".join(cell.itertext())
            else:
                value = None
            cells += [value] * min(int(cell.get(tag("table", "number-columns-repeated"), 1)), 1024)
        rows += [cells] * min(int(row.get(tag("table", "number-rows-repeated"), 1)), 1024)
    return rows


def _cell(rows, r, c):
    """Value of the 1-based cell (r, c), or None if outside the stored range."""
    row = rows[r - 1] if r <= len(rows) else []
    return row[c - 1] if c <= len(row) else None


def _parse_point(label) -> np.ndarray:
    """Parse a 'Punkt: (x;y;z)' label (German-locale decimal commas) into an xyz array."""
    inside = str(label).split("(")[1].split(")")[0]
    return np.array([float(v.replace(",", ".")) for v in inside.split(";")])


def read_sumo_type_frame(sumo_type: int, main_sheet):
    """The workbook values of one SUMO module, all in mm.

    Returns (origin, axis_points, local_corners): the SUMO module origin in the CDT (beam=x)
    frame, {"Xs"|"Ys"|"Zs": point on that SUMO module axis in the CDT frame}, and
    {corner_name: (xyz in the SUMO module frame, Main row)} from columns F..H of its corner block.
    """
    origin = _parse_point(_cell(main_sheet, MAIN_ORIGIN_ROW[sumo_type], 15))

    block_start = MAIN_BLOCK_START[sumo_type]
    axis_pts = {}
    for r in range(block_start, block_start + 3):
        label = _cell(main_sheet, r, 10)
        if label in ("Xs", "Ys", "Zs"):
            axis_pts[label] = _parse_point(_cell(main_sheet, r, 15))

    local = {
        name: (np.array([_cell(main_sheet, block_start + i, col) for col in (6, 7, 8)], float),
               block_start + i)
        for i, name in enumerate(MAIN_CORNER_ROW_ORDER)
    }
    return origin, axis_pts, local


def _row(xyz) -> str:
    """One {x, y, z} initialiser; repr keeps every digit the workbook gives."""
    return "{" + ", ".join(f"{float(v)!r:>11}" for v in xyz) + "}"


def write_workbook_header(main_sheet) -> None:
    lines = []
    emit = lines.append
    emit("//******************************************************************************")
    emit("// SumoWorkbookData.hh  --  GENERATED FILE, DO NOT EDIT BY HAND.")
    emit("//")
    emit(f"// Regenerate with:  python python_helper_scripts/{Path(__file__).name}")
    emit(f"// Source of truth:  data/{WORKBOOK.name}")
    emit("//")
    emit("// Workbook values from which each SUMO module type (SUMO1..5) is built, copied")
    emit("// unchanged from the Main sheet (in mm). SumoWorldCorners.cc turns them into")
    emit("// the 8 world-frame sensitive-volume corners:")
    emit("//   world = Ry(+90 deg) * Rx(-90 deg) * (origin + R * local),")
    emit("// with R the matrix whose columns are the unit vectors from the origin to Xs, Ys,")
    emit("// Zs, made orthonormal by CLHEP's rectify() (the axis points carry only 3 decimals,")
    emit("// so that matrix is not exactly orthonormal).")
    emit("// Ry(+90 deg) * Rx(-90 deg) only changes the coordinate frame: the workbook (CDT)")
    emit("// frame has the beam along x and z up, the Geant4 world has the beam along z and")
    emit("// y up. It maps CDT as x -> -z, y -> -x, z -> +y (Rx is applied first).")
    emit("//")
    emit("// Origin and axis points are in the CDT frame (beam=x); local corners in the")
    emit("// SUMO module frame. Corner index 0..7 = [VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR]; with")
    emit("// (is,iw,ip) = (strip V/H, wire I/A, plane L/R) in {0,1}, index = is*4 + iw*2 + ip.")
    emit("// The Main sheet lists them in another order; each row names its Main row.")
    emit("//******************************************************************************")
    emit("#ifndef SumoWorkbookData_h")
    emit("#define SumoWorkbookData_h 1")
    emit("")
    emit("namespace SumoWorkbookData")
    emit("{")
    emit("  /// Cassettes per SUMO module type (SUMO1..5).")
    emit(f"  constexpr int kSumoCassettes[5] = {{{', '.join(str(n) for n in CASSETTES)}}};")
    emit("")
    emit("  /// Anode planes per SUMO module type (= 2 * cassettes).")
    emit(f"  constexpr int kSumoNPlanes[5] = {{{', '.join(str(2 * n) for n in CASSETTES)}}};")
    emit("")
    frames = [read_sumo_type_frame(t, main_sheet) for t in range(1, 6)]
    emit("  /// [type][x,y,z]: SUMO module origin (Ortsvektor), CDT frame.")
    emit("  constexpr double kSumoOrigin[5][3] = {")
    for sumo_type, (origin, _, _) in enumerate(frames, start=1):
        emit(f"    {_row(origin)},  // SUMO{sumo_type}, Main row {MAIN_ORIGIN_ROW[sumo_type]}")
    emit("  };")
    emit("")
    emit("  /// [type][Xs,Ys,Zs][x,y,z]: a point on each SUMO module axis, CDT frame.")
    emit("  constexpr double kSumoAxisPoints[5][3][3] = {")
    for sumo_type, (_, axis_pts, _) in enumerate(frames, start=1):
        emit(f"    {{  // SUMO{sumo_type}")
        for r, name in enumerate(("Xs", "Ys", "Zs")):
            emit(f"      {_row(axis_pts[name])},  // {name}, Main row "
                 f"{MAIN_BLOCK_START[sumo_type] + r}")
        emit("    },")
    emit("  };")
    emit("")
    emit("  /// [type][corner 0..7][x,y,z]: sensitive-volume corners, SUMO module frame.")
    emit("  constexpr double kSumoLocalCorners[5][8][3] = {")
    for sumo_type, (_, _, local) in enumerate(frames, start=1):
        emit(f"    {{  // SUMO{sumo_type}")
        for name in CORNER_ORDER:
            xyz, row = local[name]
            emit(f"      {_row(xyz)},  // {name}, Main row {row}")
        emit("    },")
    emit("  };")
    emit("}  // namespace SumoWorkbookData")
    emit("")
    emit("#endif")

    WORKBOOK_OUT.write_text("\n".join(lines) + "\n")


def main() -> None:
    main_sheet = load_main_sheet()
    write_workbook_header(main_sheet)
    print(f"Wrote {WORKBOOK_OUT}")


if __name__ == "__main__":
    main()
