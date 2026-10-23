#!/usr/bin/env python3
"""Check the SUMO cassette housings built by the C++: walls meet caps and each other, no gas
plane vanishes.

Each endcap cassette sits in an aluminium housing ("Haube"), lined on the inside with B4C.
The housing has:
  - two caps: the large walls facing the neighbouring cassettes   (solid names _wlo, _whi)
  - two side walls, at the ends of the wire direction              (_vlo, _vhi)
  - a front and a back wall, at the ends of the strip direction     (_ulo, _uhi)
The side, front and back walls must reach the caps, leaving only the 1 um clearance
`wall_seam`. The side walls must also reach the front and back walls, with no clearance.

The check has four steps.

1. Rebuild. Python rebuilds the intended solids from the 8 corner points of each module
   type (include/endcap/SumoEnvelopeData.hh) and the thicknesses in DetectorConfig.hh, and
   measures the thinnest gas plane ("gas min"), which must be thicker than zero.

2. Compare with the C++ (printed as "agreement" / "vs built"). The rebuilt solids are
   compared, corner by corner, with the solids EndcapDetectorBuilder actually created; it
   writes them to a file when POWTEX_DUMP_SOLIDS is set. Corners are paired by index, with
   the clockwise rule of SumoVoxelGrid::CellAbout (in_rebuilt_order).
   SumoEnvelopeData.hh uses the workbook's module matrix as is, while the build uses the
   nearest true rotation (SumoWorldCorners.cc), which moves its solids on purpose by up to
   0.19 mm (SUMO3). So each type's limit ("agree lim") is AGREE_TOL plus the largest
   corner difference between the solids rebuilt both ways (agreement_limit).

3. Measure the seams on the built solids ("seam min", "seam max", "beyond"). For every side,
   front and back wall, aluminium and B4C lining alike, the end face is sampled on a 5 x 5
   grid, and each point's distance to the inner face of the cap solid of the same material
   is measured along that face's normal. Every distance must equal wall_seam within
   SEAM_TOL. "beyond" is how far a sampled point lies past the edge of the cap face. Some
   is expected: the wall end sits wall_seam from the cap along a grid line, and that line
   is tilted against the cap's normal (by up to about 11 degrees today), so the wall end
   lands up to wall_seam * tan(tilt) sideways. The limit ("limit") is therefore computed
   per module from its largest tilt, plus SEAM_TOL.
   This step measures one built solid against another, so it also catches an error in
   where a wall ends relative to its cap that is made the same way in the C++ and in
   step 1, which step 2 cannot. Neither this step nor step 4 checks:
     - the B4C lining against the aluminium behind it,
     - an error that moves a cap and the wall ends by the same amount (for example a
       wrong thickness used for both).
   The caps and walls it expects are named here, not taken from step 1's solids: for every
   cassette of every module (counted from the plane numbers in SumoEnvelopeData.hh, as in
   step 1) and every endcap side found in the dump, both caps and all four walls, in
   aluminium and in B4C, must be in the dump. One that is missing fails the check, even if
   step 1 leaves it out too. An endcap side that is missing from the dump altogether is
   not noticed. Step 1 is still used in two places: its solids tell which built corner is
   which (in_rebuilt_order), and its plane normals give the direction into the cassette.
   An error there made the same way in the C++ would make this step measure the wrong
   faces; it would then most likely fail, not pass. Steps 3 and 4 do not depend on the
   rotation: they compare built solids with each other.

4. Measure the corners where the side walls meet the front and back walls ("corner"). The
   end of a side wall at the strip ends (u = 0 or 1) lies on the inner face of the front or
   back wall of the same material, aluminium or B4C, and that face must cover it; there is
   no seam here. The side wall's end face is sampled on a 5 x 5 grid. "corner" is the
   largest distance between the two faces along z, or of a sampled point beyond the edges
   of the front or back wall's face, and must be at most CORNER_TOL. Like step 3, this
   measures built solids against each other, and the walls it expects are those of step 3.

Create the file (about a second; it builds the geometry and simulates no neutrons). It
holds every endcap side enabled in DetectorConfig.hh, and each side found is checked:

    POWTEX_DUMP_SOLIDS=data/intermediate_files/SumoSolidDump.txt ./Powtex macros/dump_endcap_solids.mac

Then run (also needs numpy):

    mamba run -n cxx_geant4 python python_helper_scripts/check_wall_closure.py [--dump PATH]

If the file is missing or holds no solids, the check stops with an error before running
any step. If the file is older than ./Powtex, or ./Powtex is older than DetectorConfig.hh,
SumoEnvelopeData.hh or SumoWorkbookData.hh, the dump may describe an older geometry, and the
check prints a warning
(only a warning: a header change may be a comment). The C++ sources (src/endcap/*) are not
compared: after editing them, rebuild and create the dump again even if no warning appears.

Why this check exists: the gaps it looks for are a few micrometres wide, and Geant4's
overlap check (macros/check_endcap_overlaps_census.mac) reports only volumes that overlap,
never gaps. A side wall that stops short of its cap leaves the gas uncovered at the side,
and the overlap check says nothing.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

from read_headers import (
    CONFIG_HH, ENVELOPE_HH, ROOT, WORKBOOK_HH, Cfg, read_config, read_envelope,
    read_workbook_corners,
)

DEFAULT_DUMP = ROOT / "data/intermediate_files/SumoSolidDump.txt"
POWTEX = ROOT / "Powtex"  # the binary that writes the dump

# Largest allowed difference between the rebuilt and the built solids (step 2), on top of
# each type's rotation shift (agreement_limit).
# The difference is not zero, and not because of rounding. G4GenericTrap needs its 4 front
# corners at one common z, and its 4 back corners at another. The real front and back
# faces are not perfectly flat (up to 1.9 nm), so the C++ moves the corners onto a common
# z, while this script keeps each corner's own z. The measured difference is about half
# that spread (ratio 0.53, correlation 0.99): unavoidable, and too small to matter.
# 100 nm is 50x above it, so a real difference between the two constructions, which would
# be micrometres or more, is still caught.
AGREE_TOL = 1e-4  # mm
# Largest allowed deviation of a measured seam from wall_seam (step 3). Today's deviations are
# at most 2.2 nm, on the aluminium side walls. 10 nm is about 5x above that and 100x below
# wall_seam, so a wall that ends 1% of a seam width away from its intended place is caught.
# Do not raise it: a shift along the grid line by t instead of t / cos(tilt) (the error
# SumoVoxelGrid::WNodeShift avoids), made in both the C++ and step 1, gives seams down to
# 978 nm on SUMO5 but only down to 989.5 nm on SUMO1, 0.5 nm past this limit (measured
# 2026-10-16).
SEAM_TOL = 1e-5  # mm
# Largest allowed gap or overhang where a side wall meets a front or back wall (step 4).
# Today's values are at most 0.9 nm (the gap along z; the overhang is below 0.01 nm), so
# 10 nm is about 10x above them.
CORNER_TOL = 1e-5  # mm
SAMPLES = np.linspace(0., 1., 5)  # grid positions 0, 0.25, ..., 1 where steps 1, 3, 4 measure


# ── Module coordinate frame and grid (same as SumoVoxelGrid) ──────────────────────────
# This code is deliberately written out here instead of being shared with
# verify_constant_thickness.py: it is what is being tested.
# If both imported one copy, they would agree automatically and an error in it would
# go unnoticed. Only reading the C++ headers is shared (read_headers.py).
class Module:
    """One SUMO module type: its 8 corners, and points on the grid between them.

    Grid positions run from 0 to 1 in three directions: u steps from strip to strip (front
    face V to back face H), v from wire to wire (inner I to outer A), and w across all gas
    planes of the module (L to R). Plane boundary e sits at w = e / Np. All points are
    returned in the module's own coordinate frame.
    """

    def __init__(self, corners, n_planes):
        self.C = corners
        self.Np = n_planes
        # Module frame: origin at the centre of the 8 corners; z along the common normal of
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
        # Unit normal of every plane boundary e = 0..Np, pointing towards increasing w.
        toward_w = self.at(.5, .5, 1.) - self.at(.5, .5, 0.)
        self.wn = [self._quad_normal(
            [self.at(0, 0, e / self.Np), self.at(1, 0, e / self.Np),
             self.at(1, 1, e / self.Np), self.at(0, 1, e / self.Np)], toward_w)
            for e in range(self.Np + 1)]

    def at(self, u, v, w):
        """Point at grid position (u, v, w): trilinear interpolation of the 8 corners."""
        world = np.zeros(3)
        for i in (0, 1):
            for j in (0, 1):
                for k in (0, 1):
                    world += ((u if i else 1 - u) * (v if j else 1 - v) *
                              (w if k else 1 - w) * self.C[i * 4 + j * 2 + k])
        return self.Rinv @ (world - self.origin)

    @staticmethod
    def _quad_normal(q, toward):
        """Unit normal of the quadrilateral q, turned to point along `toward`."""
        n = np.cross(q[2] - q[0], q[3] - q[1])
        n /= np.linalg.norm(n)
        return -n if n @ toward < 0 else n

    def w_shift(self, e, t, u, v):
        """Shift that moves point (u, v) of plane boundary e to distance t from it,
        measured along the boundary's normal. The point moves along its own grid line
        in w. Same as SumoVoxelGrid::WNodeShift."""
        D = self.at(u, v, 1.) - self.at(u, v, 0.)
        return (t / (self.wn[e] @ D)) * D

    def v_normal(self, side, w0, w1):
        """Outward unit normal of side face v = side (0 or 1), between w0 and w1."""
        q = [self.at(0, side, w0), self.at(1, side, w0),
             self.at(1, side, w1), self.at(0, side, w1)]
        a_dir = self.at(.5, 1., .5) - self.at(.5, 0., .5)
        return self._quad_normal(q, -a_dir if side == 0 else a_dir)

    def v_shift(self, side, w0, w1, t, u, w):
        """Shift that moves point (u, w) of side face v = side outwards, to distance t from
        the face along its normal. The point moves along its own grid line in v.
        Same as SumoVoxelGrid::VSideShift."""
        D = self.at(u, 1., w) - self.at(u, 0., w)
        return (t / (self.v_normal(side, w0, w1) @ D)) * D


# ── Step 1a: rebuild every solid that EndcapDetectorBuilder creates ───────────────────
def reconstruct(mod: Module, cfg: Cfg, gap: float, modN: int, tag: str):
    """Rebuild the solids of one module type, the same way EndcapDetectorBuilder does.

    Returns {solid name: (8, 3) corners in the module frame}. `gap` is the module's
    cassette_gap, `modN` its type 1..5, and `tag` the endcap side ("EF" or "ER").
    """
    Al, B, Np = cfg.Althick, cfg.Bthick, mod.Np
    gap2 = gap / 2
    # Distances of the gas faces from their plane boundary: t_cath on the side of the
    # central cathode, t_bnd on the side of the cap (cassette boundary).
    t_cath = Al / 2 + B + cfg.gas_side_margin_inner
    t_bnd = gap2 + Al + B + cfg.gas_conv_gap
    # Where the side, front and back walls end, measured from the cassette boundary:
    # wall_seam past the inner surface of the cap's aluminium (tw_wall) or of its B4C
    # lining (tw_coat).
    tw_wall, tw_coat = gap2 + Al + cfg.wall_seam, gap2 + Al + B + cfg.wall_seam
    # The same lengths as fractions of the grid (u or v from 0 to 1).
    du, dv = cfg.gas_strip_margin / mod.d_strip, cfg.gas_wire_margin / mod.d_wire
    pu_conv, pu_wall = B / mod.d_strip, (B + Al) / mod.d_strip
    out = {}

    def cell(uA, uB, cv, cw, sh):
        """Solid with 4 corners at u = uA and 4 at u = uB; corner i sits at grid position
        (cv[i], cw[i]), moved by sh(u, i)."""
        return np.array([mod.at(uA, cv[i], cw[i]) + sh(uA, i) for i in range(4)] +
                        [mod.at(uB, cv[i], cw[i]) + sh(uB, i) for i in range(4)])

    for k in range(Np // 2):  # cassette k holds gas planes 2k and 2k+1
        sfx = f"_{tag}_M{modN}_K{k}"
        w_lo, w_hi, e_lo, e_hi = 2 * k / Np, (2 * k + 2) / Np, 2 * k, 2 * k + 2
        ce, sg, cwn = [e_lo, e_lo, e_hi, e_hi], [1., 1., -1., -1.], [w_lo, w_lo, w_hi, w_hi]

        # Gas voxels: 16 strips x 16 wires, on both sides (C0/C1) of the central cathode.
        for S in range(16):
            for a in range(16):
                for side in (0, 1):
                    e = 2 * k + side
                    t_lo, t_hi = (t_bnd, t_cath) if side == 0 else (t_cath, t_bnd)
                    u0, u1 = S / 16 + du, (S + 1) / 16 - du
                    v0, v1 = a / 16 + dv, (a + 1) / 16 - dv
                    cv, cw = [v0, v1, v1, v0], [e / Np, e / Np, (e + 1) / Np, (e + 1) / Np]
                    out[f"GasLayer_{tag}_M{modN}_K{k:02d}_S{S:02d}_W{a:02d}_C{side}"] = cell(
                        u0, u1, cv, cw,
                        lambda u, i, cv=cv, e=e, t_lo=t_lo, t_hi=t_hi:
                        mod.w_shift(e if i < 2 else e + 1, t_lo if i < 2 else -t_hi, u, cv[i]))

        # Central cathode (plane boundary 2k+1): aluminium, with B4C on both sides.
        wc, ec = (2 * k + 1) / Np, 2 * k + 1

        def node_slab(tn, tf, wc=wc, ec=ec):
            cv, tt = [0., 1., 1., 0.], [tn, tn, tf, tf]
            return cell(0., 1., cv, [wc] * 4,
                        lambda u, i: mod.w_shift(ec, tt[i], u, cv[i]))
        out[f"Cathode_Substrate_E{sfx}"] = node_slab(-Al / 2, Al / 2)
        out[f"Converter_Cathode_E{sfx}_P"] = node_slab(Al / 2, Al / 2 + B)
        out[f"Converter_Cathode_E{sfx}_M"] = node_slab(-Al / 2 - B, -Al / 2)

        # Housing. cap_slab: a cap at cassette boundary e, from t0 to t1 inside it, reaching
        # sideways to the side walls' outer surface. z_slab: the front or back wall.
        # v_slab: a side wall at a wire end. Each wall exists twice: aluminium (Haube_E)
        # and its B4C lining (Converter_Haube_E).
        def cap_slab(e, wn, sgn, t0, t1, pu, tv):
            cv, tt = [0., 1., 1., 0.], [sgn * t0, sgn * t0, sgn * t1, sgn * t1]
            return cell(-pu, 1. + pu, cv, [wn] * 4,
                        lambda u, i: mod.w_shift(e, tt[i], u, cv[i]) +
                        mod.v_shift(int(cv[i]), w_lo, w_hi, tv, u, wn))

        def z_slab(uA, uB, tv, tw):
            cv = [0., 1., 1., 0.]
            return cell(uA, uB, cv, cwn,
                        lambda u, i: mod.v_shift(int(cv[i]), w_lo, w_hi, tv, u, cwn[i]) +
                        mod.w_shift(ce[i], sg[i] * tw, u, cv[i]))

        def v_slab(side, t0, t1, uA, uB, tw):
            cv, tt = [float(side)] * 4, [t0, t1, t1, t0]
            return cell(uA, uB, cv, cwn,
                        lambda u, i: mod.v_shift(side, w_lo, w_hi, tt[i], u, cwn[i]) +
                        mod.w_shift(ce[i], sg[i] * tw, u, cv[i]))

        AW = B + Al
        for pre, parts in (("Haube_E", (
                ("_wlo", cap_slab(e_lo, w_lo, +1., gap2, gap2 + Al, pu_wall, AW)),
                ("_whi", cap_slab(e_hi, w_hi, -1., gap2, gap2 + Al, pu_wall, AW)),
                ("_ulo", z_slab(-pu_wall, -pu_conv, AW, tw_wall)),
                ("_uhi", z_slab(1. + pu_conv, 1. + pu_wall, AW, tw_wall)),
                ("_vlo", v_slab(0, B, AW, -pu_conv, 1. + pu_conv, tw_wall)),
                ("_vhi", v_slab(1, B, AW, -pu_conv, 1. + pu_conv, tw_wall)))),
                ("Converter_Haube_E", (
                ("_wlo", cap_slab(e_lo, w_lo, +1., gap2 + Al, gap2 + Al + B, pu_conv, B)),
                ("_whi", cap_slab(e_hi, w_hi, -1., gap2 + Al, gap2 + Al + B, pu_conv, B)),
                ("_ulo", z_slab(-pu_conv, 0., B, tw_coat)),
                ("_uhi", z_slab(1., 1. + pu_conv, B, tw_coat)),
                ("_vlo", v_slab(0, 0., B, 0., 1., tw_coat)),
                ("_vhi", v_slab(1, 0., B, 0., 1., tw_coat))))):
            for part, V in parts:
                out[pre + sfx + part] = V
    return out


# ── Step 1b: thinnest gas plane ───────────────────────────────────────────────────────
def thinnest_gas_plane(mod: Module, cfg: Cfg, gap: float):
    """Thickness of the thinnest gas plane of one module type [mm].

    The two faces of gas plane e lie on the same grid line through (u, v), so their
    distance along that line is the plane's thickness there. Zero or less means the walls
    fill the whole plane; this sets the upper limit on cassette_gap.
    """
    Al, B = cfg.Althick, cfg.Bthick
    t_gas = gap / 2 + Al + B + cfg.gas_conv_gap
    t_cat = Al / 2 + B + cfg.gas_side_margin_inner
    gas_min = np.inf
    for e in range(mod.Np):
        t_lo = t_gas if e % 2 == 0 else t_cat
        t_hi = t_cat if e % 2 == 0 else t_gas
        for u in SAMPLES:
            for v in SAMPLES:
                D = mod.at(u, v, 1.) - mod.at(u, v, 0.)
                a = mod.at(u, v, e / mod.Np) + mod.w_shift(e, t_lo, u, v)
                b = mod.at(u, v, (e + 1) / mod.Np) + mod.w_shift(e + 1, -t_hi, u, v)
                gas_min = min(gas_min, (b - a) @ (D / np.linalg.norm(D)))
    return gas_min


# ── Step 2: compare with the solids the C++ actually built ────────────────────────────
def load_dump(path: Path):
    """Read the solid dump: {solid name: (8, 3) corners in the module frame}.

    Each line holds the module type, cassette, name, centre (x y z), half-length in z, and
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
    for header in (CONFIG_HH, ENVELOPE_HH, WORKBOOK_HH):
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


def agreement_limit(raw_corners, rotated_corners, n_planes, cfg: Cfg, gap: float, modN: int):
    """Step 2's limit for one module type [mm]: AGREE_TOL plus the largest corner
    difference between its solids rebuilt from the raw-matrix corners and from the
    nearest-rotation corners. Both rebuilds have the same corner order."""
    raw = reconstruct(Module(raw_corners, n_planes), cfg, gap, modN, "EF")
    rotated = reconstruct(Module(rotated_corners, n_planes), cfg, gap, modN, "EF")
    return AGREE_TOL + max(np.linalg.norm(raw[name] - rotated[name], axis=1).max()
                           for name in raw)


# ── Step 3: measure the seams between walls and caps on the built solids ──────────────
# Corner numbers follow `cell` in reconstruct. A side, front or back wall has corners 0, 1
# (front) and 4, 5 (back) at the low cap, and 2, 3 and 6, 7 at the high cap. A cap has its
# inner face, the one facing into the cassette, at corners 2, 3 and 6, 7.
WALL_END = {"_wlo": [0, 1, 4, 5], "_whi": [2, 3, 6, 7]}
CAP_INNER = [2, 3, 6, 7]
# Each cap: its name, its plane boundary counted from the cassette's first one (2k), and
# the sign that turns that boundary's normal into the cassette.
CAPS = (("_wlo", 0, 1.), ("_whi", 2, -1.))
WALLS = ("_ulo", "_uhi", "_vlo", "_vhi")
# Step 4. Each front or back wall, its face that the side walls end on, and the side walls'
# end face there: the front wall (_ulo) has the side walls behind it, at larger z.
FRONT_BACK = (("_ulo", [4, 5, 6, 7], [0, 1, 2, 3]), ("_uhi", [0, 1, 2, 3], [4, 5, 6, 7]))
SIDE_WALLS = ("_vlo", "_vhi")


def largest_tilt(mod: Module):
    """Largest angle between a grid line in w and the normal of a cap's plane boundary
    [rad]. A wall end sits wall_seam from its cap along that line, so it can land up to
    wall_seam * tan(angle) sideways of where the cap face's normal points."""
    tilt = 0.
    for u in SAMPLES:
        for v in SAMPLES:
            D = mod.at(u, v, 1.) - mod.at(u, v, 0.)
            D /= np.linalg.norm(D)
            for e in range(0, mod.Np + 1, 2):
                tilt = max(tilt, np.arccos(min(1., abs(mod.wn[e] @ D))))
    return tilt


def face_point(F, s, t):
    """Point (s, t) of a G4GenericTrap side face, given as its 2 front corners, then its 2
    back corners. G4GenericTrap joins front and back by straight lines, so the face is this
    bilinear surface."""
    return (1 - t) * ((1 - s) * F[0] + s * F[1]) + t * ((1 - s) * F[2] + s * F[3])


def distance_to_face(P, F, inward):
    """Distance from point P to side face F, along the face's normal, positive on the side
    `inward` points to. Also returns how far P's foot point lies beyond the face's edges
    (0 if it lies on the face)."""
    # The front corners share one z and the back corners another, so cutting the face at
    # P's z gives a straight segment A-B. Its closest point to P is the foot point.
    t = (P[2] - F[0][2]) / (F[2][2] - F[0][2])
    A, B = (1 - t) * F[0] + t * F[2], (1 - t) * F[1] + t * F[3]
    s = (P - A) @ (B - A) / ((B - A) @ (B - A))
    n = np.cross(B - A, (1 - s) * (F[2] - F[0]) + s * (F[3] - F[1]))
    n /= np.linalg.norm(n)
    if n @ inward < 0:
        n = -n
    # Straight-line distance past the edges, so that it compares with a sideways shift.
    beyond = np.hypot(max(0., -s, s - 1) * np.linalg.norm(B - A),
                      max(0., -t, t - 1) * np.linalg.norm(F[2] - F[0]))
    return n @ (P - (A + s * (B - A))), beyond


def distance_outside(p, Q):
    """How far the 2D point p lies outside the convex quadrilateral Q (4 corners in order),
    0 if it lies inside."""
    def side(a, b):  # > 0 if p lies to the left of the edge a -> b
        return (b - a)[0] * (p - a)[1] - (b - a)[1] * (p - a)[0]

    def to_edge(a, b):
        s = np.clip((p - a) @ (b - a) / ((b - a) @ (b - a)), 0., 1.)
        return np.linalg.norm(p - a - s * (b - a))

    edges = [(Q[i], Q[(i + 1) % 4]) for i in range(4)]
    sides = [side(a, b) for a, b in edges]
    if all(x >= 0 for x in sides) or all(x <= 0 for x in sides):
        return 0.
    return min(to_edge(a, b) for a, b in edges)


def seams(mod: Module, built: dict, rebuilt: dict, modN: int, tag: str):
    """Seams between the walls and caps (step 3), and corners between the side walls and
    the front and back walls (step 4), of one module type on one endcap side [mm].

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

    for k in range(mod.Np // 2):
        for pre in ("Haube_E", "Converter_Haube_E"):  # aluminium, then B4C lining
            base = f"{pre}_{tag}_M{modN}_K{k}"
            walls = {wall: measurable(base + wall) for wall in WALLS}
            for cap, de, sgn in CAPS:
                C = measurable(base + cap)
                for wall, W in walls.items():
                    if C is None or W is None:
                        continue
                    F, ends = C[CAP_INNER], W[WALL_END[cap]]
                    for s in SAMPLES:
                        for t in SAMPLES:
                            gap, out = distance_to_face(face_point(ends, s, t), F,
                                                        sgn * mod.wn[2 * k + de])
                            lo, hi, beyond = min(lo, gap), max(hi, gap), max(beyond, out)
            for front_back, face, end in FRONT_BACK:
                for side_wall in SIDE_WALLS:
                    W, S = walls[front_back], walls[side_wall]
                    if W is None or S is None:
                        continue
                    # Both faces are z-faces of a G4GenericTrap, so each lies at one z.
                    F, E = W[face], S[end]
                    corner = max(corner, abs(E[0, 2] - F[0, 2]))
                    for s in SAMPLES:
                        for t in SAMPLES:
                            # face_point wants two opposite edges: corners 0, 1 and 3, 2.
                            P = face_point(E[[0, 1, 3, 2]], s, t)
                            corner = max(corner, distance_outside(P[:2], F[:, :2]))
    return lo, hi, beyond, corner, not_measured


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dump", type=Path, default=DEFAULT_DUMP,
                    help=f"solid dump read by steps 2 and 3 (default {DEFAULT_DUMP.name})")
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

    print(f"envelope : {ENVELOPE_HH.relative_to(ROOT)}")
    print(f"config   : Althick={cfg.Althick:.4f}  Bthick={cfg.Bthick:.5f}  "
          f"wall_seam={cfg.wall_seam:.4f}  gas_conv_gap={cfg.gas_conv_gap:.4f}  "
          f"cassette_gap={cfg.cassette_gap}  (mm)")
    seam = cfg.wall_seam
    print(f"tolerance: agreement < agree lim = {AGREE_TOL * 1e6:.0f} nm + rotation shift, "
          f"seam {seam * 1e6:.0f} +- {SEAM_TOL * 1e6:.0f} nm, "
          f"beyond < limit = wall_seam * tan(largest tilt) + {SEAM_TOL * 1e6:.0f} nm, "
          f"corner {CORNER_TOL * 1e6:.0f} nm\n")
    # (step 2 differences of ~1 nm are expected, see AGREE_TOL)
    head = (f"{'module':>7} {'gas min':>10} {'vs built':>10} {'agree lim':>10} "
            f"{'seam min':>10} {'seam max':>10} {'beyond':>10} {'limit':>9} {'corner':>10}")
    print(head)
    print("-" * len(head))

    # Endcap sides found in the dump: frontal "EF" and/or rear "ER". In the module frame
    # both sides have identical solids; they differ only in the name and the placement.
    tags = sorted({re.search(r"_([A-Z]+)_M\d+_K", name).group(1) for name in built})
    failed, compared, unmatched, not_measured = False, 0, [], []
    for m in range(5):
        mod = Module(corners[m], n_planes[m])
        gas_min = thinnest_gas_plane(mod, cfg, cfg.cassette_gap[m])
        limit = seam * np.tan(largest_tilt(mod)) + SEAM_TOL
        agree_limit = agreement_limit(raw_corners[m], rotated_corners[m], n_planes[m], cfg,
                                      cfg.cassette_gap[m], m + 1)
        d, lo, hi, beyond, corner = 0., np.inf, -np.inf, 0., 0.
        for tag in tags:
            rebuilt = reconstruct(mod, cfg, cfg.cassette_gap[m], m + 1, tag)
            d_tag, n, extra = agreement(
                {name: v for name, v in built.items() if f"_{tag}_M" in name}, rebuilt)
            d = max(d, d_tag)
            compared += n
            unmatched += [e for e in extra if f"_M{m + 1}_" in e]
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
