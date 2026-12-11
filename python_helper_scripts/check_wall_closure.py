#!/usr/bin/env python3
"""Check the SUMO cassette housings built by the C++: walls meet caps and each other, no gas
plane vanishes.

Each cassette sits in an aluminium housing ("Haube") lined with B4C: two caps facing the
neighbouring cassettes (_plo, _phi), two side walls at the wire ends (_wlo, _whi), and a
front and back wall at the strip ends (_slo, _shi). The side, front and back walls must
reach the caps up to the clearance `wall_seam`; the side walls must reach the front and
back walls with no clearance.

1. Rebuild ("gas min"). Rebuild the solids from the corners computed from SumoWorkbookData.hh
   with the workbook's SUMO module matrix as is, and the thicknesses in DetectorConfig.hh; the
   thinnest gas plane must be thicker than zero.

2. Compare with the C++ ("vs built"). Compare the rebuilt solids, corner by corner, with
   the solids EndcapDetectorBuilder dumps (paired by index, see in_rebuilt_order). The
   build uses the nearest true rotation instead of the workbook matrix, which moves its
   solids on purpose, so each type's limit ("agree lim") is AGREE_TOL plus that shift.

3. Seams ("seam min", "seam max", "beyond"). On the built solids, sample each wall's end
   face on a 5 x 5 grid and measure its distance to the cap's inner face along the face
   normal; it must equal wall_seam within SEAM_TOL. "beyond" is how far a point lies past
   the cap face's edge; the grid lines tilt against the cap normal, so up to
   wall_seam * tan(largest tilt) + SEAM_TOL ("limit") is expected. Every cap and wall of
   every cassette, on every endcap side in the dump, must be present.

4. Corners ("corner"). Each side wall's end face must lie on, and be covered by, the front
   or back wall of the same material, within CORNER_TOL.

Steps 3 and 4 compare built solids with each other, so they also catch an error made the
same way in the C++ and in step 1. They do not check the B4C lining against the aluminium
behind it, an error that moves a cap and the wall ends by the same amount, or an endcap
side missing from the dump altogether.

Create the dump (about a second, no neutrons simulated; it holds every endcap side enabled
in DetectorConfig.hh), then run the check:

    POWTEX_DUMP_SOLIDS=data/intermediate_files/SumoSolidDump.txt ./Powtex macros/dump_endcap_solids.mac
    mamba run -n cxx_geant4 python python_helper_scripts/check_wall_closure.py [--dump PATH]

A warning is printed if the dump is older than ./Powtex, or ./Powtex is older than
DetectorConfig.hh or SumoWorkbookData.hh. src/endcap/* is not
compared: after editing it, rebuild and create the dump again.

Geant4's overlap check reports only overlaps, never gaps; this check finds the micrometre
gaps it misses, such as a side wall that stops short of its cap.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

from read_headers import (
    CONFIG_HH, ROOT, WORKBOOK_HH, Cfg, read_config, read_envelope,
    read_workbook_corners,
)

DEFAULT_DUMP = ROOT / "data/intermediate_files/SumoSolidDump.txt"
POWTEX = ROOT / "Powtex"  # the binary that writes the dump

# Largest allowed difference between the rebuilt and the built solids (step 2), on top of
# each type's rotation shift (agreement_limit). Built from the same rotation, the two
# agree far below 1 nm (including the C++ moving each z-face's corners to one common z);
# a real difference between the constructions would be micrometres.
AGREE_TOL = 1e-4  # mm
# Largest allowed deviation of a measured seam from wall_seam (step 3). Measured: at most
# 2.2 nm. Do not raise it: shifting by t instead of t / cos(tilt) along the grid line (the
# error SumoVoxelGrid::PlaneNodeShift avoids), made in both the C++ and step 1, moves the
# seams by at least 10.5 nm.
SEAM_TOL = 1e-5  # mm
# Largest allowed gap or overhang where a side wall meets a front or back wall (step 4).
# The measured values are at most 0.0013 nm, so 10 nm is far above them.
CORNER_TOL = 1e-5  # mm
SAMPLES = np.linspace(0., 1., 5)  # grid positions 0, 0.25, ..., 1 where steps 1, 3, 4 measure


# ── SUMO module coordinate frame and grid (same as SumoVoxelGrid) ─────────────────────
# Written out here on purpose: a check that imports the code it checks proves nothing.
class SumoType:
    """One SUMO module: its 8 corners, and points on the grid between them.

    Grid positions run from 0 to 1 in three directions: s steps from strip to strip (front
    face V to back face H), w from wire to wire (inner I to outer A), and p across all gas
    planes of the SUMO module (L to R). Plane boundary P sits at p = P / n_planes. All points are
    returned in the SUMO module's own coordinate frame.
    """

    def __init__(self, corners, n_planes):
        self.C = corners
        self.n_planes = n_planes
        # SUMO module frame: origin at the centre of the 8 corners; z along the common normal of
        # the front and back faces; y along the wire direction, made perpendicular to z.
        self.origin = corners.mean(0)
        V, H = corners[0:4].mean(0), corners[4:8].mean(0)
        I, A = corners[[0, 1, 4, 5]].mean(0), corners[[2, 3, 6, 7]].mean(0)
        z = np.cross(corners[1] - corners[0], corners[2] - corners[0])
        z /= np.linalg.norm(z)
        if z @ (H - V) < 0:
            z = -z
        y = (A - I) - ((A - I) @ z) * z
        y /= np.linalg.norm(y)
        x = np.cross(y, z)
        self.Rinv = np.column_stack([x, y, z]).T
        self.d_strip = (H - V) @ z
        self.d_wire = np.linalg.norm(A - I)
        # Unit normal of every plane boundary P = 0..n_planes, pointing towards increasing p.
        toward_p = self.at(.5, .5, 1.) - self.at(.5, .5, 0.)
        self.plane_node_normal = [self._quad_normal(
            [self.at(0, 0, P / self.n_planes), self.at(1, 0, P / self.n_planes),
             self.at(1, 1, P / self.n_planes), self.at(0, 1, P / self.n_planes)], toward_p)
            for P in range(self.n_planes + 1)]

    def at(self, s, w, p):
        """Point r(s, w, p) at grid position (s, w, p): trilinear interpolation of the 8 corners."""
        world = np.zeros(3)
        for i_s in (0, 1):
            for i_w in (0, 1):
                for i_p in (0, 1):
                    world += ((s if i_s else 1 - s) * (w if i_w else 1 - w) *
                              (p if i_p else 1 - p) * self.C[i_s * 4 + i_w * 2 + i_p])
        return self.Rinv @ (world - self.origin)

    @staticmethod
    def _quad_normal(q, toward):
        """Unit normal of the quadrilateral q, turned to point along `toward`."""
        n = np.cross(q[2] - q[0], q[3] - q[1])
        n /= np.linalg.norm(n)
        return -n if n @ toward < 0 else n

    def plane_node_shift(self, P, t, s, w):
        """Shift that moves point (s, w) of plane boundary P to distance t from it,
        measured along the boundary's normal. The point moves along its own grid line
        in p. Same as SumoVoxelGrid::PlaneNodeShift."""
        D = self.at(s, w, 1.) - self.at(s, w, 0.)
        return (t / (self.plane_node_normal[P] @ D)) * D

    def side_normal(self, side, p0, p1):
        """Outward unit normal of side face w = side (0 or 1), between p0 and p1."""
        q = [self.at(0, side, p0), self.at(1, side, p0),
             self.at(1, side, p1), self.at(0, side, p1)]
        wire_dir = self.at(.5, 1., .5) - self.at(.5, 0., .5)
        return self._quad_normal(q, -wire_dir if side == 0 else wire_dir)

    def wire_side_shift(self, side, p0, p1, t, s, p):
        """Shift that moves point (s, p) of side face w = side outwards, to distance t from
        the face along its normal. The point moves along its own grid line in w.
        Same as SumoVoxelGrid::WireSideShift."""
        D = self.at(s, 1., p) - self.at(s, 0., p)
        return (t / (self.side_normal(side, p0, p1) @ D)) * D


# ── Step 1a: rebuild every solid that EndcapDetectorBuilder creates ───────────────────
def reconstruct(mod: SumoType, cfg: Cfg, gap: float, typeN: int, tag: str):
    """Rebuild the solids of one SUMO module, the same way EndcapDetectorBuilder does.

    Returns {solid name: (8, 3) corners in the SUMO module frame}. `gap` is the type's
    cassette_gap, `typeN` its type 1..5, and `tag` the endcap side ("EF" or "ER").
    """
    Al, B, n_planes = cfg.Althick, cfg.Bthick, mod.n_planes
    gap2 = gap / 2
    # Distances of the gas faces from their plane boundary: t_cath on the side of the
    # central cathode, t_bnd on the side of the cap (cassette boundary).
    t_cath = Al / 2 + B + cfg.gas_side_margin_inner
    t_bnd = gap2 + Al + B + cfg.gas_conv_gap
    # Where the side, front and back walls end, measured from the cassette boundary:
    # wall_seam past the inner surface of the cap's aluminium (tp_wall) or of its B4C
    # lining (tp_coat).
    tp_wall, tp_coat = gap2 + Al + cfg.wall_seam, gap2 + Al + B + cfg.wall_seam
    # The same lengths as fractions of the grid (s or w from 0 to 1).
    ds, dw = cfg.gas_strip_margin / mod.d_strip, cfg.gas_wire_margin / mod.d_wire
    ds_conv, ds_wall = B / mod.d_strip, (B + Al) / mod.d_strip
    out = {}

    def cell(sA, sB, cw, cp, sh):
        """Solid with 4 corners at s = sA and 4 at s = sB; corner i sits at grid position
        (cw[i], cp[i]), moved by sh(s, i)."""
        return np.array([mod.at(sA, cw[i], cp[i]) + sh(sA, i) for i in range(4)] +
                        [mod.at(sB, cw[i], cp[i]) + sh(sB, i) for i in range(4)])

    for K in range(n_planes // 2):  # cassette K holds gas planes 2K and 2K+1
        sfx = f"_{tag}_T{typeN}_C{K:02d}"
        p_lo, p_hi, P_lo, P_hi = 2 * K / n_planes, (2 * K + 2) / n_planes, 2 * K, 2 * K + 2
        cP, sg, cpn = [P_lo, P_lo, P_hi, P_hi], [1., 1., -1., -1.], [p_lo, p_lo, p_hi, p_hi]

        # Gas voxels: 16 strips x 16 wires, on both sides (P0/P1) of the central cathode.
        for S in range(16):
            for W in range(16):
                for side in (0, 1):
                    P = 2 * K + side
                    t_lo, t_hi = (t_bnd, t_cath) if side == 0 else (t_cath, t_bnd)
                    s0, s1 = S / 16 + ds, (S + 1) / 16 - ds
                    w0, w1 = W / 16 + dw, (W + 1) / 16 - dw
                    cw, cp = [w0, w1, w1, w0], [P / n_planes, P / n_planes, (P + 1) / n_planes, (P + 1) / n_planes]
                    out[f"GasLayer_{tag}_T{typeN}_C{K:02d}_S{S:02d}_W{W:02d}_P{side}"] = cell(
                        s0, s1, cw, cp,
                        lambda s, i, cw=cw, P=P, t_lo=t_lo, t_hi=t_hi:
                        mod.plane_node_shift(P if i < 2 else P + 1, t_lo if i < 2 else -t_hi, s, cw[i]))

        # Central cathode (plane boundary 2K+1): aluminium, with B4C on both sides.
        pc, Pc = (2 * K + 1) / n_planes, 2 * K + 1

        def node_slab(tn, tf, pc=pc, Pc=Pc):
            cw, tt = [0., 1., 1., 0.], [tn, tn, tf, tf]
            return cell(0., 1., cw, [pc] * 4,
                        lambda s, i: mod.plane_node_shift(Pc, tt[i], s, cw[i]))
        out[f"Cathode_Substrate{sfx}"] = node_slab(-Al / 2, Al / 2)
        out[f"Converter_Cathode{sfx}_P1"] = node_slab(Al / 2, Al / 2 + B)
        out[f"Converter_Cathode{sfx}_P0"] = node_slab(-Al / 2 - B, -Al / 2)

        # Housing. cap_slab: a cap at cassette boundary P, from t0 to t1 inside it, reaching
        # sideways to the side walls' outer surface. z_slab: the front or back wall.
        # side_slab: a side wall at a wire end. Each wall exists twice: aluminium (Haube)
        # and its B4C lining (Converter_Haube).
        def cap_slab(P, p_node, sgn, t0, t1, ds_out, tw):
            cw, tt = [0., 1., 1., 0.], [sgn * t0, sgn * t0, sgn * t1, sgn * t1]
            return cell(-ds_out, 1. + ds_out, cw, [p_node] * 4,
                        lambda s, i: mod.plane_node_shift(P, tt[i], s, cw[i]) +
                        mod.wire_side_shift(int(cw[i]), p_lo, p_hi, tw, s, p_node))

        def z_slab(sA, sB, tw, tp):
            cw = [0., 1., 1., 0.]
            return cell(sA, sB, cw, cpn,
                        lambda s, i: mod.wire_side_shift(int(cw[i]), p_lo, p_hi, tw, s, cpn[i]) +
                        mod.plane_node_shift(cP[i], sg[i] * tp, s, cw[i]))

        def side_slab(side, t0, t1, sA, sB, tp):
            cw, tt = [float(side)] * 4, [t0, t1, t1, t0]
            return cell(sA, sB, cw, cpn,
                        lambda s, i: mod.wire_side_shift(side, p_lo, p_hi, tt[i], s, cpn[i]) +
                        mod.plane_node_shift(cP[i], sg[i] * tp, s, cw[i]))

        AW = B + Al
        for pre, parts in (("Haube", (
                ("_plo", cap_slab(P_lo, p_lo, +1., gap2, gap2 + Al, ds_wall, AW)),
                ("_phi", cap_slab(P_hi, p_hi, -1., gap2, gap2 + Al, ds_wall, AW)),
                ("_slo", z_slab(-ds_wall, -ds_conv, AW, tp_wall)),
                ("_shi", z_slab(1. + ds_conv, 1. + ds_wall, AW, tp_wall)),
                ("_wlo", side_slab(0, B, AW, -ds_conv, 1. + ds_conv, tp_wall)),
                ("_whi", side_slab(1, B, AW, -ds_conv, 1. + ds_conv, tp_wall)))),
                ("Converter_Haube", (
                ("_plo", cap_slab(P_lo, p_lo, +1., gap2 + Al, gap2 + Al + B, ds_conv, B)),
                ("_phi", cap_slab(P_hi, p_hi, -1., gap2 + Al, gap2 + Al + B, ds_conv, B)),
                ("_slo", z_slab(-ds_conv, 0., B, tp_coat)),
                ("_shi", z_slab(1., 1. + ds_conv, B, tp_coat)),
                ("_wlo", side_slab(0, 0., B, 0., 1., tp_coat)),
                ("_whi", side_slab(1, 0., B, 0., 1., tp_coat))))):
            for part, V in parts:
                out[pre + sfx + part] = V
    return out


# ── Step 1b: thinnest gas plane ───────────────────────────────────────────────────────
def thinnest_gas_plane(mod: SumoType, cfg: Cfg, gap: float):
    """Thickness of the thinnest gas plane of one SUMO module [mm].

    The two faces of gas plane P lie on the same grid line through (s, w), so their
    distance along that line is the plane's thickness there. Zero or less means the walls
    fill the whole plane; this sets the upper limit on cassette_gap.
    """
    Al, B = cfg.Althick, cfg.Bthick
    t_gas = gap / 2 + Al + B + cfg.gas_conv_gap
    t_cat = Al / 2 + B + cfg.gas_side_margin_inner
    gas_min = np.inf
    for P in range(mod.n_planes):
        t_lo = t_gas if P % 2 == 0 else t_cat
        t_hi = t_cat if P % 2 == 0 else t_gas
        for s in SAMPLES:
            for w in SAMPLES:
                D = mod.at(s, w, 1.) - mod.at(s, w, 0.)
                low_face = mod.at(s, w, P / mod.n_planes) + mod.plane_node_shift(P, t_lo, s, w)
                high_face = mod.at(s, w, (P + 1) / mod.n_planes) + mod.plane_node_shift(P + 1, -t_hi, s, w)
                gas_min = min(gas_min, (high_face - low_face) @ (D / np.linalg.norm(D)))
    return gas_min


# ── Step 2: compare with the solids the C++ actually built ────────────────────────────
def load_dump(path: Path):
    """Read the solid dump: {solid name: (8, 3) corners in the SUMO module frame}.

    Each line holds the SUMO module, cassette, name, centre (x y z), half-length in z, and
    the x, y offsets of the 8 corners from the centre. If a name appears twice, the last
    line wins.
    """
    out = {}
    for line in path.read_text().splitlines():
        f = line.split()
        if len(f) != 23:
            continue
        c = np.array(f[3:6], dtype=float)
        hz = float(f[6])
        V = np.empty((8, 3))
        V[:, :2] = c[:2] + np.array(f[7:23], dtype=float).reshape(8, 2)
        V[:4, 2] = c[2] - hz
        V[4:, 2] = c[2] + hz
        out[f[2]] = V
    return out


def stale_inputs(dump: Path):
    """Reasons why the dump may describe an older geometry than the current headers."""
    reasons = []
    if POWTEX.exists() and POWTEX.stat().st_mtime > dump.stat().st_mtime:
        reasons.append(f"{POWTEX.name} is newer than the dump")
    for header in (CONFIG_HH, WORKBOOK_HH):
        if POWTEX.exists() and header.stat().st_mtime > POWTEX.stat().st_mtime:
            reasons.append(f"{header.name} is newer than {POWTEX.name}")
    return reasons


def in_rebuilt_order(built, rebuilt):
    """The corners of a built solid, reordered to match the rebuilt solid. G4GenericTrap
    wants each z-face clockwise, so SumoVoxelGrid::CellAbout swaps corners 1 and 3 of both
    faces when the near face comes out counter-clockwise. The same rule applied to the
    rebuilt solid pairs the corners by index, however far apart they lie."""
    x, y = rebuilt[:4, 0], rebuilt[:4, 1]
    area = np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
    return built[[0, 3, 2, 1, 4, 7, 6, 5]] if area > 0 else built


def agreement(built: dict, recon: dict):
    """Compare built and rebuilt solids that have the same name.

    Returns the largest corner distance [mm], the number of solids compared, and the names
    found in only one of the two.
    """
    worst, n = 0., 0
    for name, R in recon.items():
        B = built.get(name)
        if B is None:
            continue
        worst = max(worst, np.linalg.norm(in_rebuilt_order(B, R) - R, axis=1).max())
        n += 1
    return worst, n, sorted(set(recon) ^ set(built))


def agreement_limit(raw_corners, rotated_corners, n_planes, cfg: Cfg, gap: float, typeN: int):
    """Step 2's limit for one SUMO module type [mm]: AGREE_TOL plus the largest corner
    difference between its solids rebuilt from the raw-matrix corners and from the
    nearest-rotation corners. Both rebuilds have the same corner order."""
    raw = reconstruct(SumoType(raw_corners, n_planes), cfg, gap, typeN, "EF")
    rotated = reconstruct(SumoType(rotated_corners, n_planes), cfg, gap, typeN, "EF")
    return AGREE_TOL + max(np.linalg.norm(raw[name] - rotated[name], axis=1).max()
                           for name in raw)


# ── Step 3: measure the seams between walls and caps on the built solids ──────────────
# Corner numbers follow `cell` in reconstruct. A side, front or back wall has corners 0, 1
# (front) and 4, 5 (back) at the low cap, and 2, 3 and 6, 7 at the high cap. A cap has its
# inner face, the one facing into the cassette, at corners 2, 3 and 6, 7.
WALL_END = {"_plo": [0, 1, 4, 5], "_phi": [2, 3, 6, 7]}
CAP_INNER = [2, 3, 6, 7]
# Each cap: its name, its plane boundary counted from the cassette's first one (2K), and
# the sign that turns that boundary's normal into the cassette.
CAPS = (("_plo", 0, 1.), ("_phi", 2, -1.))
WALLS = ("_slo", "_shi", "_wlo", "_whi")
# Step 4. Each front or back wall, its face that the side walls end on, and the side walls'
# end face there: the front wall (_slo) has the side walls behind it, at larger z.
FRONT_BACK = (("_slo", [4, 5, 6, 7], [0, 1, 2, 3]), ("_shi", [0, 1, 2, 3], [4, 5, 6, 7]))
SIDE_WALLS = ("_wlo", "_whi")


def largest_tilt(mod: SumoType):
    """Largest angle between a grid line in p and the normal of a cap's plane boundary
    [rad]. A wall end sits wall_seam from its cap along that line, so it can land up to
    wall_seam * tan(angle) sideways of where the cap face's normal points."""
    tilt = 0.
    for s in SAMPLES:
        for w in SAMPLES:
            D = mod.at(s, w, 1.) - mod.at(s, w, 0.)
            D /= np.linalg.norm(D)
            for P in range(0, mod.n_planes + 1, 2):
                tilt = max(tilt, np.arccos(min(1., abs(mod.plane_node_normal[P] @ D))))
    return tilt


def face_point(F, a, b):
    """Point (a, b) of a G4GenericTrap side face, given as its 2 front corners, then its 2
    back corners. G4GenericTrap joins front and back by straight lines, so the face is this
    bilinear surface."""
    return (1 - b) * ((1 - a) * F[0] + a * F[1]) + b * ((1 - a) * F[2] + a * F[3])


def distance_to_face(pt, F, inward):
    """Distance from point pt to side face F, along the face's normal, positive on the side
    `inward` points to. Also returns how far pt's foot point lies beyond the face's edges
    (0 if it lies on the face)."""
    # The front corners share one z and the back corners another, so cutting the face at
    # pt's z gives a straight segment A-B. Its closest point to pt is the foot point.
    b = (pt[2] - F[0][2]) / (F[2][2] - F[0][2])
    A, B = (1 - b) * F[0] + b * F[2], (1 - b) * F[1] + b * F[3]
    a = (pt - A) @ (B - A) / ((B - A) @ (B - A))
    n = np.cross(B - A, (1 - a) * (F[2] - F[0]) + a * (F[3] - F[1]))
    n /= np.linalg.norm(n)
    if n @ inward < 0:
        n = -n
    # Straight-line distance past the edges, so that it compares with a sideways shift.
    beyond = np.hypot(max(0., -a, a - 1) * np.linalg.norm(B - A),
                      max(0., -b, b - 1) * np.linalg.norm(F[2] - F[0]))
    return n @ (pt - (A + a * (B - A))), beyond


def distance_outside(p, Q):
    """How far the 2D point p lies outside the convex quadrilateral Q (4 corners in order),
    0 if it lies inside."""
    def side(a, b):  # > 0 if p lies to the left of the edge a -> b
        return (b - a)[0] * (p - a)[1] - (b - a)[1] * (p - a)[0]

    def to_edge(a, b):
        f = np.clip((p - a) @ (b - a) / ((b - a) @ (b - a)), 0., 1.)
        return np.linalg.norm(p - a - f * (b - a))

    edges = [(Q[i], Q[(i + 1) % 4]) for i in range(4)]
    sides = [side(a, b) for a, b in edges]
    if all(x >= 0 for x in sides) or all(x <= 0 for x in sides):
        return 0.
    return min(to_edge(a, b) for a, b in edges)


def seams(mod: SumoType, built: dict, rebuilt: dict, typeN: int, tag: str):
    """Seams between the walls and caps (step 3), and corners between the side walls and
    the front and back walls (step 4), of one SUMO module on one endcap side [mm].

    Returns the smallest and the largest seam, the largest distance of a sampled point
    beyond the cap's edges, the largest corner gap or overhang, and the names of the caps
    and walls that could not be measured because they are missing from the dump.
    """
    lo, hi, beyond, corner, not_measured = np.inf, -np.inf, 0., 0., []

    def measurable(name):
        """The built solid's corners in rebuilt order, or None if it cannot be measured."""
        if name in built and name in rebuilt:
            return in_rebuilt_order(built[name], rebuilt[name])
        not_measured.append(name)
        return None

    for K in range(mod.n_planes // 2):
        for pre in ("Haube", "Converter_Haube"):  # aluminium, then B4C lining
            base = f"{pre}_{tag}_T{typeN}_C{K:02d}"
            walls = {wall: measurable(base + wall) for wall in WALLS}
            for cap, dP, sgn in CAPS:
                C = measurable(base + cap)
                for wall, Wc in walls.items():
                    if C is None or Wc is None:
                        continue
                    F, ends = C[CAP_INNER], Wc[WALL_END[cap]]
                    for a in SAMPLES:
                        for b in SAMPLES:
                            gap, out = distance_to_face(face_point(ends, a, b), F,
                                                        sgn * mod.plane_node_normal[2 * K + dP])
                            lo, hi, beyond = min(lo, gap), max(hi, gap), max(beyond, out)
            for front_back, face, end in FRONT_BACK:
                for side_wall in SIDE_WALLS:
                    Fc, Sc = walls[front_back], walls[side_wall]
                    if Fc is None or Sc is None:
                        continue
                    # Both faces are z-faces of a G4GenericTrap, so each lies at one z.
                    F, E = Fc[face], Sc[end]
                    corner = max(corner, abs(E[0, 2] - F[0, 2]))
                    for a in SAMPLES:
                        for b in SAMPLES:
                            # face_point wants two opposite edges: corners 0, 1 and 3, 2.
                            pt = face_point(E[[0, 1, 3, 2]], a, b)
                            corner = max(corner, distance_outside(pt[:2], F[:, :2]))
    return lo, hi, beyond, corner, not_measured


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dump", type=Path, default=DEFAULT_DUMP,
                    help=f"solid dump read by steps 2-4 (default {DEFAULT_DUMP.name})")
    args = ap.parse_args()
    if not args.dump.exists():
        raise FileNotFoundError(
            f"solid dump {args.dump} not found. Create it with\n"
            f"    POWTEX_DUMP_SOLIDS={args.dump} ./Powtex macros/dump_endcap_solids.mac")

    corners, n_planes = read_envelope()
    raw_corners, rotated_corners = read_workbook_corners()
    cfg = read_config()
    built = load_dump(args.dump)
    if not built:
        raise ValueError(
            f"solid dump {args.dump} contains no endcap solids. Create it again with\n"
            f"    POWTEX_DUMP_SOLIDS={args.dump} ./Powtex macros/dump_endcap_solids.mac")
    stale = stale_inputs(args.dump)
    if stale:
        print(f"WARNING: the dump may describe an older geometry ({'; '.join(stale)}).\n"
              f"Rebuild Powtex if a header changed, then create the dump again.\n")

    print(f"envelope : {WORKBOOK_HH.relative_to(ROOT)} (workbook SUMO module matrix as is)")
    print(f"config   : Althick={cfg.Althick:.4f}  Bthick={cfg.Bthick:.5f}  "
          f"wall_seam={cfg.wall_seam:.4f}  gas_conv_gap={cfg.gas_conv_gap:.4f}  "
          f"cassette_gap={cfg.cassette_gap}  (mm)")
    seam = cfg.wall_seam
    print(f"tolerance: agreement < agree lim = {AGREE_TOL * 1e6:.0f} nm + rotation shift, "
          f"seam {seam * 1e6:.0f} +- {SEAM_TOL * 1e6:.0f} nm, "
          f"beyond < limit = wall_seam * tan(largest tilt) + {SEAM_TOL * 1e6:.0f} nm, "
          f"corner {CORNER_TOL * 1e6:.0f} nm\n")
    head = (f"{'type':>7} {'gas min':>10} {'vs built':>10} {'agree lim':>10} "
            f"{'seam min':>10} {'seam max':>10} {'beyond':>10} {'limit':>9} {'corner':>10}")
    print(head)
    print("-" * len(head))

    # Endcap sides found in the dump: frontal "EF" and/or rear "ER". In the SUMO module frame
    # both sides have identical solids; they differ only in the name and the placement.
    tags = sorted({re.search(r"_([A-Z]+)_T\d+_C", name).group(1) for name in built})
    failed, compared, unmatched, not_measured = False, 0, [], []
    for m in range(5):
        mod = SumoType(corners[m], n_planes[m])
        gas_min = thinnest_gas_plane(mod, cfg, cfg.cassette_gap[m])
        limit = seam * np.tan(largest_tilt(mod)) + SEAM_TOL
        agree_limit = agreement_limit(raw_corners[m], rotated_corners[m], n_planes[m], cfg,
                                      cfg.cassette_gap[m], m + 1)
        d, lo, hi, beyond, corner = 0., np.inf, -np.inf, 0., 0.
        for tag in tags:
            rebuilt = reconstruct(mod, cfg, cfg.cassette_gap[m], m + 1, tag)
            d_tag, n, extra = agreement(
                {name: v for name, v in built.items() if f"_{tag}_T" in name}, rebuilt)
            d = max(d, d_tag)
            compared += n
            unmatched += [e for e in extra if f"_T{m + 1}_" in e]
            lo_tag, hi_tag, beyond_tag, corner_tag, missing = seams(
                mod, built, rebuilt, m + 1, tag)
            lo, hi, beyond = min(lo, lo_tag), max(hi, hi_tag), max(beyond, beyond_tag)
            corner = max(corner, corner_tag)
            not_measured += missing
        # If no seam was measured, lo and hi stay at +-inf and fail here.
        bad = {"gas": gas_min <= 0., "built": d > agree_limit,
               "lo": not abs(lo - seam) <= SEAM_TOL, "hi": not abs(hi - seam) <= SEAM_TOL,
               "beyond": beyond > limit, "corner": corner > CORNER_TOL}
        failed |= any(bad.values())
        mark = {key: "*" if b else " " for key, b in bad.items()}
        print(f"{'SUMO' + str(m + 1):>7} {gas_min:9.3f}{mark['gas']} "
              f"{d * 1e6:9.1f}{mark['built']} {agree_limit * 1e6:9.1f}  "
              f"{lo * 1e6:9.1f}{mark['lo']} "
              f"{hi * 1e6:9.1f}{mark['hi']} {beyond * 1e6:9.1f}{mark['beyond']} "
              f"{limit * 1e6:9.1f} {corner * 1e6:9.1f}{mark['corner']}")
    print("-" * len(head))
    print("gas min in mm; vs built, agree lim, seam, beyond, limit and corner in nm; "
          "* out of bounds")
    print(f"agreement: {compared} solids matched against the built geometry "
          f"(sides: {', '.join(tags)})")
    if unmatched:
        failed = True
        print(f"MISMATCH: {len(unmatched)} solids in only one of the two: "
              f"{unmatched[:4]}{' ...' if len(unmatched) > 4 else ''}")
    if not_measured:
        failed = True
        print(f"NOT MEASURED: {len(not_measured)} caps or walls are missing from the dump: "
              f"{not_measured[:4]}{' ...' if len(not_measured) > 4 else ''}")
    if failed:
        print("\nFAIL: a wall does not meet its cap with the intended seam, a side wall does "
              "not meet a front or back wall, the built geometry differs from the intended "
              "construction, or a gas plane vanished")
    else:
        print("\nPASS: every wall meets its cap with the intended seam, every side wall meets "
              "the front and back walls, the built geometry matches the intended "
              "construction, and every gas plane holds gas")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
