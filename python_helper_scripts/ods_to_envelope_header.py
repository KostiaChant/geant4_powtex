"""
ods_to_envelope_header.py
-------------------------
Generate two C++ headers directly from the CDT workbook
``POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods``:

- ``include/endcap/SumoWorkbookData.hh`` -- the workbook values the simulation builds from: per
  SUMO type the 8 local corners, the module origin and the Xs/Ys/Zs axis points, copied
  unchanged (only the corner order is canonical, see below). ``SumoWorldCorners.cc`` turns
  them into world corners, with the module rotation made orthonormal by CLHEP's rectify().
- ``include/endcap/SumoEnvelopeData.hh`` -- the world-frame corners computed here, with the
  workbook's module matrix used as is (not orthonormal: its axis points carry only 3
  decimals). Only the Python checks read it; the built geometry differs from it by up to
  0.19 mm (SUMO3).

Self-contained: needs only numpy and the standard library (e.g. the ``cxx_geant4`` env).

Every voxel of the endcap is an exact trilinear cell of 8 envelope corners per module type (the
sensitive volume's outer corners, "Eckpunkte" VIL..HAR). The corners come from the ``Main``
sheet only: its local corner block (orange cells), rotated and translated by the module frame
that Main's own live axis-reference formulas give -- not the per-type ``Sumo{t}`` sheets'
hand-typed Eckpunkte tables, which carry two transcription defects (SUMO4 uniform offset,
SUMO5 VIR/VAL swap). Rev 16Sep2026 revises the Main sheet's corner block; its SUMO5 VIR Yv
(Main!G121) was delivered as +61.661 and corrected to -61.661 before being placed in
``data/``.

For SumoEnvelopeData.hh the corners are then rotated once into the Geant4/Mantid world
frame (beam=z, up=y).

Corner names (German, by octant) map onto the (strip, wire, plane) index cube:
  V/H  Vorne/Hinten  (front/back)  -> strip axis   V = strip 0,  H = strip 15
  I/A  Innen/Aussen  (inner/outer) -> wire axis    I = wire 0,   A = wire 15
  L/R  Links/Rechts  (left/right)  -> plane axis   L = plane 0,  R = plane Nc-1
Canonical header order (index 0..7), in both headers: VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR,
i.e. ``i*4 + j*2 + k`` for (i, j, k) = (strip, wire, plane) in {0, 1} -- the ordering
``SumoVoxelGrid::LocalCorner`` relies on.

Run ``python python_helper_scripts/ods_to_envelope_header.py`` from the repository root.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
WORKBOOK = ROOT / "data" / "POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods"
OUT = ROOT / "include" / "endcap" / "SumoEnvelopeData.hh"
WORKBOOK_OUT = ROOT / "include" / "endcap" / "SumoWorkbookData.hh"

# Canonical corner order: index = i*4 + j*2 + k, (i,j,k)=(strip,wire,plane) in {0,1}.
CORNER_ORDER = ["VIL", "VIR", "VAL", "VAR", "HIL", "HIR", "HAL", "HAR"]

# Physical cassettes per SUMO type 1..5 (2 anode planes per cassette).
CASSETTES = [2, 3, 4, 6, 8]

# Main sheet, per SUMO type: the Ortsvektor row (module origin, col O = "Punkt: (x;y;z)")
# and the first row of the 8-row local-corner block (col A == sumo_type).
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


def read_module_frame(sumo_type: int, main_sheet):
    """The workbook values of one SUMO type, all in mm.

    Returns (origin, axis_points, local_corners): the module origin in the CDT (beam=x)
    frame, {"Xs"|"Ys"|"Zs": point on that module axis in the CDT frame}, and
    {corner_name: (xyz in the module frame, Main row)} from columns F..H of its corner block.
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


def read_cdt_corners(sumo_type: int, main_sheet) -> dict[str, np.ndarray]:
    """Return {corner_name: xyz(mm)} of one SUMO type in the CDT (beam=x) frame, from Main.

    The module's rotation matrix comes from the Xs/Ys/Zs axis-reference points relative to
    its origin, used as is (its columns are normalised, not made orthogonal).
    """
    origin, axis_pts, local = read_module_frame(sumo_type, main_sheet)
    axes = [axis_pts[a] - origin for a in ("Xs", "Ys", "Zs")]
    module_rotation = np.column_stack([a / np.linalg.norm(a) for a in axes])
    return {name: module_rotation @ xyz + origin for name, (xyz, _) in local.items()}


# World-frame rotation: the Mantid 'SUMO{N}rot' type is Ry(+90°) then Rx(-90°); it maps
# local-x -> world(-z), local-y -> world(-x), local-z -> world(+y). The workbook corners are
# in the CDT beam=x local frame, so this single rotation lands them in the world frame.
def _R_x(deg: float) -> np.ndarray:
    r = np.radians(deg)
    c, s = np.cos(r), np.sin(r)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def _R_y(deg: float) -> np.ndarray:
    r = np.radians(deg)
    c, s = np.cos(r), np.sin(r)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


LOCAL_TO_WORLD = _R_y(90.0) @ _R_x(-90.0)


def read_world_corners(main_sheet) -> list[dict[str, list[float]]]:
    """World-frame corners (mm, rounded to 6 decimals) of SUMO1..5, keyed by corner name."""
    return [
        {name: [round(float(x), 6) for x in LOCAL_TO_WORLD @ xyz]
         for name, xyz in read_cdt_corners(sumo_type, main_sheet).items()}
        for sumo_type in range(1, 6)
    ]


def write_header(corners: list[dict[str, list[float]]]) -> None:
    lines = []
    emit = lines.append
    emit("//******************************************************************************")
    emit("// SumoEnvelopeData.hh  --  GENERATED FILE, DO NOT EDIT BY HAND.")
    emit("//")
    emit(f"// Regenerate with:  python python_helper_scripts/{Path(__file__).name}")
    emit(f"// Source of truth:  data/{WORKBOOK.name}")
    emit("//")
    emit("// The 8 sensitive-volume corners of each SUMO module type (SUMO1..5), in the")
    emit("// Geant4/Mantid world frame (beam=z, up=y) for the phi=0 forward-endcap reference")
    emit("// sector, units mm. Every voxel is an exact trilinear cell of these 8 corners.")
    emit("//")
    emit("// Read only by the Python checks (python_helper_scripts/read_headers.py); the")
    emit(f"// simulation builds from {WORKBOOK_OUT.name}. These corners use the workbook's")
    emit("// module matrix as is (not orthonormal), so they differ from the built geometry by")
    emit("// up to 0.19 mm (SUMO3).")
    emit("//")
    emit("// Corner index 0..7 = [VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR]; with")
    emit("// (i,j,k) = (strip V/H, wire I/A, plane L/R) in {0,1}, index = i*4 + j*2 + k.")
    emit("//******************************************************************************")
    emit("#ifndef SumoEnvelopeData_h")
    emit("#define SumoEnvelopeData_h 1")
    emit("")
    emit("namespace SumoEnvelopeData")
    emit("{")
    emit("  /// Cassettes per module type (SUMO1..5).")
    emit(f"  constexpr int kSumoCassettes[5] = {{{', '.join(str(n) for n in CASSETTES)}}};")
    emit("")
    emit("  /// Anode planes per module type (= 2 * cassettes).")
    emit(f"  constexpr int kSumoNPlanes[5] = {{{', '.join(str(2 * n) for n in CASSETTES)}}};")
    emit("")
    emit("  /// [module][corner 0..7][x,y,z] in mm; corner order VIL,VIR,VAL,VAR,HIL,HIR,HAL,HAR.")
    emit("  constexpr double kSumoCorners[5][8][3] = {")
    for sumo_type, module_corners in enumerate(corners, start=1):
        emit(f"    {{  // SUMO{sumo_type}")
        for name in CORNER_ORDER:
            x, y, z = module_corners[name]
            emit(f"      {{{x:>15.6f}, {y:>15.6f}, {z:>15.6f}}},  // {name}")
        emit("    },")
    emit("  };")
    emit("}  // namespace SumoEnvelopeData")
    emit("")
    emit("#endif")

    OUT.write_text("\n".join(lines) + "\n")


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
    emit("// The workbook values each SUMO module type (SUMO1..5) is built from, copied from the")
    emit("// Main sheet without any calculation, units mm. SumoWorldCorners.cc turns them into")
    emit("// the 8 world-frame sensitive-volume corners:")
    emit("//   world = Ry(+90 deg) * Rx(-90 deg) * (origin + R * local),")
    emit("// with R the matrix whose columns are the unit vectors from the origin to Xs, Ys,")
    emit("// Zs, made orthonormal by CLHEP's rectify() (the axis points carry only 3 decimals,")
    emit("// so that matrix is not exactly orthonormal).")
    emit("//")
    emit("// Origin and axis points are in the CDT frame (beam=x); local corners in the module")
    emit("// frame. Corner index 0..7 = [VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR]; with")
    emit("// (i,j,k) = (strip V/H, wire I/A, plane L/R) in {0,1}, index = i*4 + j*2 + k.")
    emit("// The Main sheet lists them in another order; each row names its Main row.")
    emit("//******************************************************************************")
    emit("#ifndef SumoWorkbookData_h")
    emit("#define SumoWorkbookData_h 1")
    emit("")
    emit("namespace SumoWorkbookData")
    emit("{")
    emit("  /// Cassettes per module type (SUMO1..5).")
    emit(f"  constexpr int kSumoCassettes[5] = {{{', '.join(str(n) for n in CASSETTES)}}};")
    emit("")
    emit("  /// Anode planes per module type (= 2 * cassettes).")
    emit(f"  constexpr int kSumoNPlanes[5] = {{{', '.join(str(2 * n) for n in CASSETTES)}}};")
    emit("")
    frames = [read_module_frame(t, main_sheet) for t in range(1, 6)]
    emit("  /// [module][x,y,z]: module origin (Ortsvektor), CDT frame.")
    emit("  constexpr double kSumoOrigin[5][3] = {")
    for sumo_type, (origin, _, _) in enumerate(frames, start=1):
        emit(f"    {_row(origin)},  // SUMO{sumo_type}, Main row {MAIN_ORIGIN_ROW[sumo_type]}")
    emit("  };")
    emit("")
    emit("  /// [module][Xs,Ys,Zs][x,y,z]: a point on each module axis, CDT frame.")
    emit("  constexpr double kSumoAxisPoints[5][3][3] = {")
    for sumo_type, (_, axis_pts, _) in enumerate(frames, start=1):
        emit(f"    {{  // SUMO{sumo_type}")
        for r, name in enumerate(("Xs", "Ys", "Zs")):
            emit(f"      {_row(axis_pts[name])},  // {name}, Main row "
                 f"{MAIN_BLOCK_START[sumo_type] + r}")
        emit("    },")
    emit("  };")
    emit("")
    emit("  /// [module][corner 0..7][x,y,z]: sensitive-volume corners, module frame.")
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
    write_header(read_world_corners(main_sheet))
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
