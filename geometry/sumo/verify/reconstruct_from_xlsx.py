"""Reconstruct the POWTEXsumo.xml voxel-CENTER map from the CDT xlsx alone.

The workbook ``POWTEX SUMOx - Voxelpositionen`` stores, per SUMO type, only the
8 outer corners of the module's sensitive volume ("Eckpunkte") plus the
``Nc x 16 x 16`` voxel count -- it does NOT tabulate the interior voxels.  This
module reconstructs every voxel *center* by **trilinear subdivision** of those 8
corners (no external fit, no ``sumo_cassette_params.json``), and cross-checks the
result against the explicit ``<location>`` values in ``POWTEXsumo.xml``.

Result (see ``reconstruct_voxelmap_from_xlsx.ipynb`` for the derivation): the XML
voxel centers -- AND the voxel shapes (hexahedron corners) -- are an *exact*
trilinear lattice of the 8 envelope corners for all five types, so the xlsx-only
reconstruction is exact to storage rounding -- once two transcription defects in
the workbook are accounted for (SUMO5 VIR/VAL cells transposed; SUMO4 a uniform
~0.44 mm origin offset).  ``residuals()`` checks centers; ``shape_residuals()``
checks the full per-voxel hexahedron corners.

Run ``python reconstruct_from_xlsx.py`` to print the residual table.
"""

import re
from pathlib import Path

import numpy as np
import openpyxl

HERE = Path(__file__).resolve().parent
XLSX = HERE.parent / "SUMO files" / "POWTEX SUMOx - Voxelpositionen Rev 04.12.2018.xlsx"
XML = HERE.parent / "extract" / "POWTEXsumo.xml"

# Grid dimensions. 2 anode planes per cassette; strips/wires are 16x16.
N_ANODE_PLANE = {1: 4, 2: 6, 3: 8, 4: 12, 5: 16}
N_STRIP = 16
N_WIRE = 16

# XML sector whose <hexahedron>/<location> blocks carry the un-rotated reference
# geometry for each type (every phi copy and the opposite endcap are rotations of
# these).  The xlsx global frame coincides with this sector's frame.
REF_SECTOR = {1: "C0N000", 2: "C0N005", 3: "C0N005", 4: "C0N005", 5: "C0N005"}

# The 8 envelope corners are named in German by octant.  They map onto the corners
# of the (strip, wire, plane) index cube as follows:
#   V/H  Vorne/Hinten  (front/back)  -> strip axis   V = strip 0,   H = strip 15
#   I/A  Innen/Aussen  (inner/outer) -> wire axis    I = wire 0,    A = wire 15
#   L/R  Links/Rechts  (left/right)  -> plane axis   L = plane 0,   R = plane Nc-1
# Values are (i_strip, i_wire, i_plane) each in {0, 1}.  Nc counts anode PLANES
# (2 per physical cassette; cassette k = planes {2k, 2k+1} -- see SUMO_files_review.md §7).
CORNER_INDEX = {
    "VIL": (0, 0, 0), "VIR": (0, 0, 1), "VAL": (0, 1, 0), "VAR": (0, 1, 1),
    "HIL": (1, 0, 0), "HIR": (1, 0, 1), "HAL": (1, 1, 0), "HAR": (1, 1, 1),
}


def load_workbook():
    return openpyxl.load_workbook(XLSX, data_only=True)


def load_xml_text():
    return XML.read_text()


def read_envelope(t, wb=None):
    """Return {corner_name: xyz(mm)} for the 8 sensitive-volume corners of SUMO t.

    Read from the ``Sumo{t}`` sheet, rows 24-31, columns G/H/I (global mm); the
    corner name (VIL..HAR) is the first token of the label in column J.
    """
    wb = wb or load_workbook()
    ws = wb[f"Sumo{t}"]
    env = {}
    for r in range(24, 32):
        label = ws.cell(r, 10).value
        if not label:
            continue
        name = label.split()[0]
        env[name] = np.array(
            [ws.cell(r, 7).value, ws.cell(r, 8).value, ws.cell(r, 9).value], float
        )
    return env


def read_xml_centers(t, xml_text=None):
    """Return (n, 6) array [strip, wire, plane, x, y, z(mm)] of XML voxel centers.

    Parses the reference-sector components ``SUMO{t}{sector}S###a###e#`` and their
    ``<location>``; coordinates are converted from metres to millimetres.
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

    ``corners`` is keyed by (i_strip, i_wire, i_plane) in {0,1}^3.
    """
    out = np.zeros(3)
    for iu in (0, 1):
        wu = u if iu else 1 - u
        for iv in (0, 1):
            wv = v if iv else 1 - v
            for iw in (0, 1):
                ww = w if iw else 1 - w
                out += wu * wv * ww * corners[(iu, iv, iw)]
    return out


def reconstruct_centers(env, t):
    """Generate voxel centers {(s,a,e): xyz(mm)} by trilinear subdivision of ``env``.

    Voxel (strip s, wire a, plane e) sits at the CELL CENTER of the subdivision,
    i.e. parameters ((s+.5)/16, (a+.5)/16, (e+.5)/Nc) -- because the envelope corners
    are the OUTER corners of the extreme voxels, spanning the full grid.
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
    """Least-squares 8 trilinear corners that best explain the XML centers ``rows``.

    Returns (corners_dict, residual_mm array).  This tests whether the XML centers
    are trilinear *at all*, independent of the (possibly defective) xlsx corners.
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


def correct_envelope(t, env):
    """Return ``env`` with documented xlsx transcription defects fixed.

    SUMO5: the VIR and VAL cells are transposed in the workbook -- swap them back.
    (The SUMO4 uniform ~0.44 mm origin offset is left as-is; it is a genuine small
    offset in that sheet, not a recoverable cell swap.)
    """
    env = dict(env)
    if t == 5:
        env["VIR"], env["VAL"] = env["VAL"], env["VIR"]
    return env


def residuals(t, wb=None, xml_text=None, corrected=False):
    """Per-voxel distance (mm) between xlsx-reconstructed and XML voxel centers."""
    env = read_envelope(t, wb)
    if corrected:
        env = correct_envelope(t, env)
    grid = reconstruct_centers(env, t)
    rows = read_xml_centers(t, xml_text)
    return np.array([
        np.linalg.norm(grid[(int(s), int(a), int(e))] - np.array([x, y, z]))
        for s, a, e, x, y, z in rows
    ])


# --------------------------------------------------------------------------- #
# Voxel SHAPES.  The XML voxel shapes turn out to be the trilinear *cells* of
# the same 8-corner envelope: subdividing the envelope into a (16+1)x(16+1)x(Nc+1)
# node lattice, voxel (s,a,e) is the hexahedron between nodes (s..s+1, a..a+1,
# e..e+1).  So Table 3 alone regenerates centers AND shapes.
# --------------------------------------------------------------------------- #

_POINT = re.compile(r'<(\w[\w-]*)-point\s+x="([-\d.]+)" y="([-\d.]+)" z="([-\d.]+)"')


def read_xml_shapes(t, xml_text=None):
    """Return {(s,a,e): (8,3) array of global corner points (mm)} for SUMO t.

    Each XML voxel stores its shape as a ~0-centred ``<hexahedron>`` (8 corner
    points, metres) inside ``<type is="detector" name="SUMO{t}{sector}S###a###e#">``,
    plus a ``<location>`` (center) in the sibling ``<component>``.  The true global
    corner = location + hexahedron point.  Corner order is the XML tag order and is
    irrelevant here (``shape_residuals`` matches by nearest node).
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
    """Return the trilinear NODE lattice {(i,j,k): xyz(mm)} spanning the envelope.

    Node (i,j,k) = trilinear(env, i/16, j/16, k/Nc), with i,j in 0..16, k in 0..Nc.
    Voxel (s,a,e)'s 8 shape corners are the nodes (s..s+1, a..a+1, e..e+1).
    """
    corners = {CORNER_INDEX[name]: xyz for name, xyz in env.items()}
    ne = N_ANODE_PLANE[t]
    return {(i, j, k): trilinear(corners, i / N_STRIP, j / N_WIRE, k / ne)
            for i in range(N_STRIP + 1)
            for j in range(N_WIRE + 1)
            for k in range(ne + 1)}


def shape_residuals(t, wb=None, xml_text=None, corrected=True):
    """Per-corner distance (mm): XML voxel corner vs nearest trilinear-node corner.

    Tests whether the XML voxel *shapes* are the trilinear cells of the Table-3
    envelope.  Defaults to ``corrected=True`` (applies the SUMO5 VIR/VAL swap) so a
    clean sheet is tested; pass ``corrected=False`` to see the raw-sheet damage.
    """
    env = read_envelope(t, wb)
    if corrected:
        env = correct_envelope(t, env)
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

    def table(corrected):
        print(f"{'type':>6} {'nvox':>6} {'mean':>8} {'median':>8} {'p95':>8} {'max':>9}  (mm)")
        allres = []
        for t in range(1, 6):
            res = residuals(t, wb, xml_text, corrected=corrected)
            allres.append(res)
            m, md, p95, mx = _stats(res)
            print(f"SUMO{t:<2} {len(res):>6} {m:>8.3f} {md:>8.3f} {p95:>8.3f} {mx:>9.3f}")
        tot = np.concatenate(allres)
        m, md, p95, mx = _stats(tot)
        print(f"{'ALL':>6} {len(tot):>6} {m:>8.3f} {md:>8.3f} {p95:>8.3f} {mx:>9.3f}")

    print("=== xlsx-only trilinear reconstruction vs XML voxel centers (as delivered) ===")
    table(corrected=False)

    print("\n=== best-fit trilinear vs XML centers (are the centers trilinear at all?) ===")
    print(f"{'type':>6} {'mean':>8} {'max':>9}  (mm)")
    for t in range(1, 6):
        _, res = best_fit_corners(read_xml_centers(t, xml_text), t)
        print(f"SUMO{t:<2} {res.mean():>8.3f} {res.max():>9.3f}")

    print("\n=== reconstruction WITH documented xlsx fixes (SUMO5 VIR/VAL swap) ===")
    table(corrected=True)

    print("\n=== voxel SHAPES: XML corners vs trilinear-node cells of the envelope ===")
    print(f"{'type':>6} {'ncorners':>9} {'mean':>8} {'p95':>8} {'max':>9}  (mm)")
    allres = []
    for t in range(1, 6):
        res = shape_residuals(t, wb, xml_text, corrected=True)
        allres.append(res)
        m, _, p95, mx = _stats(res)
        print(f"SUMO{t:<2} {len(res):>9} {m:>8.3f} {p95:>8.3f} {mx:>9.3f}")
    tot = np.concatenate(allres)
    m, _, p95, mx = _stats(tot)
    print(f"{'ALL':>6} {len(tot):>9} {m:>8.3f} {p95:>8.3f} {mx:>9.3f}")


if __name__ == "__main__":
    main()
