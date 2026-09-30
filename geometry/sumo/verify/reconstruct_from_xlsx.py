"""Reconstruct the POWTEXsumo.xml voxel-center map from the CDT xlsx alone.

The Excel workbook POWTEX SUMOx - Voxelpositionen stores, per SUMO type, only the
8 outer corners of the module's sensitive volume ("Eckpunkte") plus the
Nc x 16 x 16 voxel count; it does not tabulate the interior voxels. This
module reconstructs every voxel center by trilinear subdivision of those 8
corners (no external fit, no sumo_cassette_params.json), and cross-checks the
result against the explicit <location> values in POWTEXsumo.xml.

Result (see reconstruct_voxelmap_from_xlsx.ipynb for the derivation): the XML
voxel centers, and the voxel shapes (hexahedron corners), are an exact
trilinear lattice of the 8 envelope corners for all five types. There are two
independent sources for those 8 corners in the workbook, and they should not be
mixed within one reconstruction:

- read_envelope() reads each Sumo{t} sheet's own hand-typed Eckpunkte table
  (rows 24-31, global mm). SUMO1-3 match the XML exactly; SUMO4 carries a
  uniform ~0.44 mm transcription offset (no in-place fix available); SUMO5 has
  its VIR/VAL cells transposed, swapped back by default (correct_SUMO5=True).
- read_envelope_main() reads the Main sheet's local corner block, transformed
  by that sheet's own live rotation-matrix formulas. Matches the XML exactly
  for all five types, including SUMO4, the one defect read_envelope() cannot
  fix in place. 

SUMO4 offset when read from Eckpunkte probably stems from some error either
in the Python script used to calculate the global coordinates or in the copy-pasting

residuals() and shape_residuals() take a source_from_main flag to pick one
source or the other, uniformly across all 5 types, never a per-type mix.

Run python reconstruct_from_xlsx.py to print the residual table.
"""

import re
from pathlib import Path

import numpy as np

# Path to where I have the xlsx from CDT and the xml from Andreas Houben
HERE = Path(__file__).resolve().parent
XLSX = HERE.parent / "SUMO files" / "POWTEX SUMOx - Voxelpositionen Rev 04.12.2018.xlsx"
XML = HERE.parent / "extract" / "POWTEXsumo.xml"

# Grid dimensions. 2 anode planes per cassette; strips/wires are 16x16.
N_ANODE_PLANE = {1: 4, 2: 6, 3: 8, 4: 12, 5: 16}
N_STRIP = 16
N_WIRE = 16

# XML sector whose <hexahedron>/<location> blocks carry the un-rotated reference
# geometry for each type (every phi copy and the opposite endcap are rotations of
# these). The xlsx global frame coincides with this sector's frame.
REF_SECTOR = {1: "C0N000", 2: "C0N005", 3: "C0N005", 4: "C0N005", 5: "C0N005"}

# The 8 envelope corners are named in German by octant. They map onto the corners
# of the (strip, wire, plane) index cube as follows:
#   V/H  Vorne/Hinten  (front/back)  -> strip axis   V = strip 0,   H = strip 15
#   I/A  Innen/Aussen  (inner/outer) -> wire axis    I = wire 0,    A = wire 15
#   L/R  Links/Rechts  (left/right)  -> plane axis   L = plane 0,   R = plane Nc-1
# Values are (i_strip, i_wire, i_plane) each in {0, 1}. Nc counts anode planes
# (2 per physical cassette; cassette k = planes {2k, 2k+1} -- see SUMO_files_review.md §7).
CORNER_INDEX = {
    "VIL": (0, 0, 0), "VIR": (0, 0, 1), "VAL": (0, 1, 0), "VAR": (0, 1, 1),
    "HIL": (1, 0, 0), "HIR": (1, 0, 1), "HAL": (1, 1, 0), "HAR": (1, 1, 1),
}


def load_workbook():
    import openpyxl  # only needed here; keeps read_envelope_main() usable without it

    return openpyxl.load_workbook(XLSX, data_only=True)


def load_xml_text():
    return XML.read_text()


def read_envelope(t, wb=None, correct_SUMO5=True):
    """Return the 8 sensitive-volume corners of SUMO t as {corner_name: xyz(mm)}.

    Read from the Sumo{t} sheet, rows 24-31, columns G/H/I (global mm); the
    corner name (VIL..HAR) is the first token of the label in column J.

    This table is hand-populated, not a live formula. SUMO4 carries a ~0.44 mm
    transcription offset not present in the Main sheet's local corner block --
    see read_envelope_main() (no in-place fix for this one). SUMO5 has its VIR
    and VAL cells transposed; if correct_SUMO5 (default True), they are swapped
    back before returning: a within-sheet fix, not a substitution from Main.
    """
    wb = wb or load_workbook()
    ws = wb[f"Sumo{t}"]
    env = {}
    for r in range(24, 32):
        label = ws.cell(r, 10).value
        if not label:
            continue
        name = str(label).split()[0]
        env[name] = np.array(
            [ws.cell(r, 7).value, ws.cell(r, 8).value, ws.cell(r, 9).value], float
        )
    if t == 5 and correct_SUMO5:
        env["VIR"], env["VAL"] = env["VAL"], env["VIR"]
    return env


# Main sheet, per SUMO type: the Ortsvektor row (module origin, col O = "Punkt:
# (x;y;z)") and the first row of the 8-row local-corner block (col A == t).
MAIN_ORIGIN_ROW = {1: 74, 2: 75, 3: 76, 4: 77, 5: 78}
MAIN_BLOCK_START = {1: 81, 2: 90, 3: 99, 4: 108, 5: 117}

# Row order within each Main-sheet 8-row block, i.e. the octant each row is (see
# reconstruct_voxelmap_from_xlsx.ipynb Sec 11.4).
MAIN_CORNER_ROW_ORDER = ["VIL", "HIL", "VAL", "HAL", "VIR", "HIR", "VAR", "HAR"]


def _parse_point(label):
    """Parse a 'Punkt: (x;y;z)' label (German-locale decimal commas) into an xyz array."""
    inside = str(label).split("(")[1].split(")")[0]
    return np.array([float(v.replace(",", ".")) for v in inside.split(";")])


def read_local_frame(t, wb=None):
    """Return (R, origin, corners_loc) for SUMO t, from the Main sheet alone.

    R (3x3) and origin (3,) are the module's rotation matrix and translation, built
    from Main's live MID/FIND axis-reference formulas (Sec 11.2-11.3 of the
    notebook). corners_loc is Main's 8 hardcoded local hexahedron corners
    (keyed like CORNER_INDEX) for the module's two extreme planes.
    """
    wb = wb or load_workbook()
    main_ws = wb["Main"]
    origin = _parse_point(main_ws.cell(MAIN_ORIGIN_ROW[t], 15).value)

    start = MAIN_BLOCK_START[t]
    axis_pts = {}
    for r in range(start, start + 3):
        label = main_ws.cell(r, 10).value
        if label in ("Xs", "Ys", "Zs"):
            axis_pts[label] = _parse_point(main_ws.cell(r, 15).value)
    xhat = axis_pts["Xs"] - origin
    yhat = axis_pts["Ys"] - origin
    zhat = axis_pts["Zs"] - origin
    R = np.column_stack([xhat / np.linalg.norm(xhat), yhat / np.linalg.norm(yhat),
                          zhat / np.linalg.norm(zhat)])

    corners_loc = {
        CORNER_INDEX[name]: np.array([main_ws.cell(start + i, c).value for c in (6, 7, 8)], float)
        for i, name in enumerate(MAIN_CORNER_ROW_ORDER)
    }
    return R, origin, corners_loc


def read_envelope_main(t, wb=None):
    """Return {corner_name: xyz(mm)}, sourced from the Main sheet instead of the
    Sumo{t} sheet's Eckpunkte table.

    Verified (reconstruct_voxelmap_from_xlsx.ipynb Sec 12) to match the XML exactly
    for all 5 types, including SUMO4 and SUMO5, where the Sumo{t} sheets' own
    Eckpunkte tables carry the transcription defects noted in read_envelope().
    """
    R, origin, corners_loc = read_local_frame(t, wb)
    return {name: R @ corners_loc[idx] + origin for name, idx in CORNER_INDEX.items()}


def read_xml_centers(t, xml_text=None):
    """Return an (n, 6) array of [strip, wire, plane, x, y, z(mm)] XML voxel centers.

    Parses the reference-sector components SUMO{t}{sector}S###a###e# and their
    <location>; coordinates are converted from metres to millimetres.
    """
    xml_text = xml_text if xml_text is not None else load_xml_text()
    pat = re.compile(
        r'<component type="SUMO%d%sS(\d{3})a(\d{3})e(\d+)">\s*'
        r'<location x="([-\d.]+)" y="([-\d.]+)" z="([-\d.]+)"'
        % (t, REF_SECTOR[t]),
        re.S,
    )
    rows = [
        (int(m[1]), int(m[2]), int(m[3]),
         float(m[4]) * 1000, float(m[5]) * 1000, float(m[6]) * 1000)
        for m in pat.finditer(xml_text)
    ]
    return np.array(rows)


def trilinear(corners, u, v, w):
    """Trilinear interpolation of an 8-corner dict at (u, v, w) in [0, 1]^3.

    corners is keyed by (i_strip, i_wire, i_plane) in {0,1}^3.
    """
    out = np.zeros(3)
    out += (1 - u) * (1 - v) * (1 - w) * corners[(0, 0, 0)]
    out += (1 - u) * (1 - v) * w * corners[(0, 0, 1)]
    out += (1 - u) * v * (1 - w) * corners[(0, 1, 0)]
    out += (1 - u) * v * w * corners[(0, 1, 1)]
    out += u * (1 - v) * (1 - w) * corners[(1, 0, 0)]
    out += u * (1 - v) * w * corners[(1, 0, 1)]
    out += u * v * (1 - w) * corners[(1, 1, 0)]
    out += u * v * w * corners[(1, 1, 1)]
    # weights = np.array([
    #     (1 - u) * (1 - v) * (1 - w), (1 - u) * (1 - v) * w,
    #     (1 - u) * v * (1 - w),       (1 - u) * v * w,
    #     u * (1 - v) * (1 - w),       u * (1 - v) * w,
    #     u * v * (1 - w),             u * v * w,
    # ])
    # corners = np.array([corners[(iu, iv, iw)] for iu in (0, 1) for iv in (0, 1) for iw in (0, 1)])
    # out = weights @ corners
    return out


def reconstruct_centers(env, t):
    """Generate voxel centers {(s,a,e): xyz(mm)} by trilinear subdivision of env.

    Voxel (strip s, wire a, plane e) sits at the cell center of the subdivision,
    i.e. parameters ((s+.5)/16, (a+.5)/16, (e+.5)/Nc), because the envelope corners
    are the outer corners of the extreme voxels, spanning the full grid.
    """
    corners = {CORNER_INDEX[name]: xyz for name, xyz in env.items()}
    ne = N_ANODE_PLANE[t]
    grid = {}
    for s in range(N_STRIP):
        for a in range(N_WIRE):
            for e in range(ne):
                grid[(s, a, e)] = trilinear(
                    corners, (s + 0.5) / N_STRIP, (a + 0.5) / N_WIRE, (e + 0.5) / ne
                )
    return grid


def best_fit_corners(rows, t):
    """Find the least-squares 8 trilinear corners that best explain the XML centers rows.

    Returns (corners_dict, residual_mm array). This tests whether the XML centers
    are trilinear at all, independent of the (possibly defective) xlsx corners.
    """
    s, a, e = rows[:, 0], rows[:, 1], rows[:, 2]
    ne = N_ANODE_PLANE[t]
    u, v, w = (s + 0.5) / N_STRIP, (a + 0.5) / N_WIRE, (e + 0.5) / ne
    # 8 trilinear basis columns, ordered to match CORNER_INDEX octants.
    basis = np.stack([
        (1 - u) * (1 - v) * (1 - w), (1 - u) * (1 - v) * w,
        (1 - u) * v * (1 - w),       (1 - u) * v * w,
        u * (1 - v) * (1 - w),       u * (1 - v) * w,
        u * v * (1 - w),             u * v * w,
    ], axis=1)
    coef, *_ = np.linalg.lstsq(basis, rows[:, 3:6], rcond=None)
    fit = basis @ coef
    residual = np.linalg.norm(fit - rows[:, 3:6], axis=1)
    order = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1),
             (1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
    corners = {order[i]: coef[i] for i in range(8)}
    return corners, residual


def residuals(t, wb=None, xml_text=None, source_from_main=False, correct_SUMO5=True):
    """Return the per-voxel distance (mm) between xlsx-reconstructed and XML voxel centers.

    source_from_main=False (default) reads the envelope from the Sumo{t}
    sheet's own Eckpunkte table (read_envelope()). source_from_main=True
    reads it from the Main sheet instead (read_envelope_main()). The two
    sources are never mixed within one call.
    correct_SUMO5 is forwarded to read_envelope() when source_from_main
    is False; it has no effect when sourcing from Main (already clean).
    """
    wb = wb or load_workbook()
    if source_from_main:
        env = read_envelope_main(t, wb)
    else:
        env = read_envelope(t, wb, correct_SUMO5=correct_SUMO5)
    grid = reconstruct_centers(env, t)
    rows = read_xml_centers(t, xml_text)
    return np.array([
        np.linalg.norm(grid[(int(s), int(a), int(e))] - np.array([x, y, z]))
        for s, a, e, x, y, z in rows
    ])


# --------------------------------------------------------------------------- #
# Voxel shapes. The XML voxel shapes turn out to be the trilinear cells of
# the same 8-corner envelope: subdividing the envelope into a (16+1)x(16+1)x(Nc+1)
# node lattice, voxel (s,a,e) is the hexahedron between nodes (s..s+1, a..a+1,
# e..e+1). So Table 3 alone regenerates centers and shapes.
# --------------------------------------------------------------------------- #

_POINT = re.compile(r'<(\w[\w-]*)-point\s+x="([-\d.]+)" y="([-\d.]+)" z="([-\d.]+)"')


def read_xml_shapes(t, xml_text=None):
    """Return {(s,a,e): (8,3) array of global corner points (mm)} for SUMO t.

    Each XML voxel stores its shape as a ~0-centred <hexahedron> (8 corner
    points, metres) inside <type is="detector" name="SUMO{t}{sector}S###a###e#">,
    plus a <location> (center) in the sibling <component>. The true global
    corner is location + hexahedron point. Corner order is the XML tag order and
    is irrelevant here (shape_residuals matches by nearest node).
    """
    xml_text = xml_text if xml_text is not None else load_xml_text()
    sec = REF_SECTOR[t]
    hexpat = re.compile(
        r'<type is="detector" name="SUMO%d%sS(\d{3})a(\d{3})e(\d+)">\s*'
        r'<hexahedron[^>]*>(.*?)</hexahedron>' % (t, sec), re.S)
    locpat = re.compile(
        r'<component type="SUMO%d%sS(\d{3})a(\d{3})e(\d+)">\s*'
        r'<location x="([-\d.]+)" y="([-\d.]+)" z="([-\d.]+)"' % (t, sec), re.S)
    locs = {(int(m[1]), int(m[2]), int(m[3])):
            np.array([float(m[4]), float(m[5]), float(m[6])]) * 1000
            for m in locpat.finditer(xml_text)}
    shapes = {}
    for m in hexpat.finditer(xml_text):
        key = (int(m[1]), int(m[2]), int(m[3]))
        pts = np.array([[float(p[2]), float(p[3]), float(p[4])]
                        for p in _POINT.finditer(m[4])]) * 1000
        shapes[key] = locs[key] + pts
    return shapes


def reconstruct_shape_nodes(env, t):
    """Return the trilinear node lattice {(i,j,k): xyz(mm)} spanning the envelope.

    Node (i,j,k) = trilinear(env, i/16, j/16, k/Nc), with i,j in 0..16, k in 0..Nc.
    Voxel (s,a,e)'s 8 shape corners are the nodes (s..s+1, a..a+1, e..e+1).
    """
    corners = {CORNER_INDEX[name]: xyz for name, xyz in env.items()}
    ne = N_ANODE_PLANE[t]
    return {(i, j, k): trilinear(corners, i / N_STRIP, j / N_WIRE, k / ne)
            for i in range(N_STRIP + 1)
            for j in range(N_WIRE + 1)
            for k in range(ne + 1)}


def shape_residuals(t, wb=None, xml_text=None, source_from_main=False, correct_SUMO5=True):
    """Return the per-corner distance (mm) between each XML voxel corner and its
    nearest trilinear-node corner.

    Tests whether the XML voxel shapes are the trilinear cells of the envelope.
    Same source_from_main/correct_SUMO5 convention as residuals().
    """
    wb = wb or load_workbook()
    if source_from_main:
        env = read_envelope_main(t, wb)
    else:
        env = read_envelope(t, wb, correct_SUMO5=correct_SUMO5)
    nodes = reconstruct_shape_nodes(env, t)
    shapes = read_xml_shapes(t, xml_text)
    res = []
    for (s, a, e), corners in shapes.items():
        cand = [nodes[(s + di, a + dj, e + dk)]
                for di in (0, 1) for dj in (0, 1) for dk in (0, 1)]
        for corner in corners:
            res.append(min(np.linalg.norm(corner - c) for c in cand))
    return np.array(res)


def _stats(res):
    return res.mean(), np.median(res), np.percentile(res, 95), res.max()


def main():
    wb = load_workbook()
    xml_text = load_xml_text()

    def table(source_from_main):
        print(f"{'type':>6} {'nvox':>6} {'mean':>8} {'median':>8} {'p95':>8} {'max':>9}  (mm)")
        allres = []
        for t in range(1, 6):
            res = residuals(t, wb, xml_text, source_from_main=source_from_main)
            allres.append(res)
            m, md, p95, mx = _stats(res)
            print(f"SUMO{t:<2} {len(res):>6} {m:>8.3f} {md:>8.3f} {p95:>8.3f} {mx:>9.3f}")
        tot = np.concatenate(allres)
        m, md, p95, mx = _stats(tot)
        print(f"{'ALL':>6} {len(tot):>6} {m:>8.3f} {md:>8.3f} {p95:>8.3f} {mx:>9.3f}")

    print("=== sourced from each Sumo{t} sheet's own Eckpunkte table "
          "(SUMO5 VIR/VAL swap corrected by default) ===")
    table(source_from_main=False)

    print("\n=== best-fit trilinear vs XML centers (are the centers trilinear at all?) ===")
    print(f"{'type':>6} {'mean':>8} {'max':>9}  (mm)")
    for t in range(1, 6):
        _, res = best_fit_corners(read_xml_centers(t, xml_text), t)
        print(f"SUMO{t:<2} {res.mean():>8.3f} {res.max():>9.3f}")

    print("\n=== sourced from the Main sheet's local corner block instead ===")
    table(source_from_main=True)

    print("\n=== voxel shapes: XML corners vs trilinear-node cells of the Main-sourced envelope ===")
    print(f"{'type':>6} {'ncorners':>9} {'mean':>8} {'p95':>8} {'max':>9}  (mm)")
    allres = []
    for t in range(1, 6):
        res = shape_residuals(t, wb, xml_text, source_from_main=True)
        allres.append(res)
        m, _, p95, mx = _stats(res)
        print(f"SUMO{t:<2} {len(res):>9} {m:>8.3f} {p95:>8.3f} {mx:>9.3f}")
    tot = np.concatenate(allres)
    m, _, p95, mx = _stats(tot)
    print(f"{'ALL':>6} {len(tot):>9} {m:>8.3f} {p95:>8.3f} {mx:>9.3f}")


if __name__ == "__main__":
    main()
