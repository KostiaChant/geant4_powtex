#!/usr/bin/env python3
"""Check that the walls of every SUMO cassette housing meet without gaps.

Each endcap cassette sits in an aluminium housing ("Haube"), lined on the inside with B4C.
The housing has:
  - two caps: the large walls facing the neighbouring cassettes   (solid names _wlo, _whi)
  - two side walls, at the ends of the wire direction              (_vlo, _vhi)
  - a front and a back wall, at the ends of the strip direction     (_ulo, _uhi)
The side, front and back walls must reach the caps, leaving only the 1 um clearance
`wall_seam`.

The check has two steps.

1. Rebuild and measure. Python rebuilds the intended solids from the 8 corner points of
   each module type (include/endcap/SumoEnvelopeData.hh) and the thicknesses in
   DetectorConfig.hh, then checks (allowed error/tolerance TOL):

     closure    the side, front and back walls end exactly at the cap's inner surface
     thickness  the side wall's aluminium is exactly Althick thick
     footprint  the cap reaches exactly to the side wall's outer surface
     flanking   the B4C lining reaches at least as close to the cap as the gas does
     gas min    the thinnest gas plane is still thicker than zero

   Every distance is measured at each corner separately, along that corner's own grid
   line. The module's faces are slightly twisted, so a wall of constant thickness is a
   curved shell. Measuring it along one common direction overstates its thickness
   (0.57 mm instead of 0.30 mm for SUMO1's _vlo wall) and reports errors that are not there.

2. Compare with the C++ (printed as "agreement" / "vs built"). The rebuilt solids are
   compared, corner by corner, with the solids EndcapDetectorBuilder actually created; it
   writes them to a file when POWTEX_DUMP_SOLIDS is set (allowed difference AGREE_TOL).
   Without this step, a change to the C++ that is not repeated here would go unnoticed,
   because step 1 would still pass.

Create the file (about a second; it builds the geometry and simulates no neutrons). It
holds every endcap side enabled in DetectorConfig.hh, and each side found is checked:

    POWTEX_DUMP_SOLIDS=SumoSolidDump.txt ./Powtex macros/dump_endcap_solids.mac

Then run (also needs numpy):

    mamba run -n cxx_geant4 python geometry/sumo/verify/check_wall_closure.py [--dump PATH]

If the file is missing or holds no solids, the check stops with an error before running
either step.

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

sys.path.insert(0, str(Path(__file__).resolve().parent))
from read_headers import (  # noqa: E402
    ENVELOPE_HH, ROOT, Cfg, read_config, read_envelope,
)

DEFAULT_DUMP = ROOT / "SumoSolidDump.txt"

TOL = 0.010      # mm; largest allowed error in step 1
# Largest allowed difference between the rebuilt and the built solids (step 2).
# The difference is not zero, and not because of rounding. G4GenericTrap needs its 4 front
# corners at one common z, and its 4 back corners at another. The real front and back
# faces are not perfectly flat (up to 1.9 nm), so the C++ moves the corners onto a common
# z, while this script keeps each corner's own z. The measured difference is about half
# that spread (ratio 0.53, correlation 0.99): unavoidable, and too small to matter.
# 100 nm is 50x above it and 100x below TOL, so a real difference between the two
# constructions, which would be micrometres or more, is still caught.
AGREE_TOL = 1e-4  # mm
SAMPLES = np.linspace(0., 1., 5)  # grid positions 0, 0.25, ..., 1 where step 1 measures


# ── Module coordinate frame and grid (same as SumoVoxelGrid) ──────────────────────────
# This code is deliberately written out here instead of being shared with
# verify_constant_thickness.py and verify_grid_from_header.py: it is what is being tested.
# If all three imported one copy, they would agree automatically and an error in it would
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


# ── Step 1b: measure the rebuilt geometry ─────────────────────────────────────────────
def check_module(mod: Module, cfg: Cfg, gap: float):
    """Run the step 1 checks for one module type.

    Returns the largest error of each check [mm], and the thickness of the thinnest gas
    plane [mm].
    """
    Al, B, seam = cfg.Althick, cfg.Bthick, cfg.wall_seam
    gap2 = gap / 2
    t_wall, t_coat = gap2 + Al + seam, gap2 + Al + B + seam
    t_gas = gap2 + Al + B + cfg.gas_conv_gap
    t_cat = Al / 2 + B + cfg.gas_side_margin_inner
    worst = dict(closure=0., thickness=0., footprint=0., flanking=0.)
    gas_min = np.inf

    # Thinnest gas plane: the two faces of gas plane e lie on the same grid line through
    # (u, v), so their distance along that line is the plane's thickness there. Zero or
    # less means the walls fill the whole plane; this sets the upper limit on cassette_gap.
    for e in range(mod.Np):
        t_lo = t_gas if e % 2 == 0 else t_cat
        t_hi = t_cat if e % 2 == 0 else t_gas
        for u in SAMPLES:
            for v in SAMPLES:
                D = mod.at(u, v, 1.) - mod.at(u, v, 0.)
                a = mod.at(u, v, e / mod.Np) + mod.w_shift(e, t_lo, u, v)
                b = mod.at(u, v, (e + 1) / mod.Np) + mod.w_shift(e + 1, -t_hi, u, v)
                gas_min = min(gas_min, (b - a) @ (D / np.linalg.norm(D)))

    for k in range(mod.Np // 2):
        w_lo, w_hi = 2 * k / mod.Np, (2 * k + 2) / mod.Np
        # The cassette's two caps: at boundary 2k (w_lo) and 2k+2 (w_hi). sgn points inwards.
        for e, w_node, sgn in ((2 * k, w_lo, +1.), (2 * k + 2, w_hi, -1.)):
            # closure: shift the end of each side wall by its intended distance from the
            # cap, then measure the distance actually reached, along the cap's normal.
            # flanking: the same for the end of the B4C lining.
            for target, key in ((t_wall, "closure"), (t_coat, "flanking")):
                for v in (0., 1.):
                    for u in SAMPLES:
                        p = mod.at(u, v, w_node) + mod.w_shift(e, sgn * target, u, v)
                        inset = sgn * (mod.wn[e] @ (p - mod.at(u, v, w_node)))
                        if key == "closure":
                            worst["closure"] = max(worst["closure"], abs(inset - target))
                        else:
                            # The lining must end no farther from the cap than the gas
                            # does; otherwise a strip of gas (inset - t_gas) wide has no
                            # lining beside it.
                            worst["flanking"] = max(worst["flanking"], inset - t_gas)

            # thickness: the side wall's aluminium, measured along the side face's normal
            n = mod.v_normal(0, w_lo, w_hi)
            for u in SAMPLES:
                w = 0.5 * (w_lo + w_hi)
                inner = mod.v_shift(0, w_lo, w_hi, B, u, w)
                outer = mod.v_shift(0, w_lo, w_hi, B + Al, u, w)
                worst["thickness"] = max(worst["thickness"], abs(n @ (outer - inner) - Al))

            # footprint: the cap's edge must reach the side wall's outer surface
            for side in (0., 1.):
                n = mod.v_normal(int(side), w_lo, w_hi)
                for u in SAMPLES:
                    edge = (mod.at(u, side, w_node) +
                            mod.v_shift(int(side), w_lo, w_hi, B + Al, u, w_node))
                    reach = n @ (edge - mod.at(u, side, w_node))
                    worst["footprint"] = max(worst["footprint"], abs(reach - (B + Al)))
    return worst, gas_min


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


def agreement(built: dict, recon: dict):
    """Compare built and rebuilt solids that have the same name.

    Returns the largest corner distance [mm], the number of solids compared, and the
    names found in only one of the two.
    """
    worst, n = 0., 0
    for name, R in recon.items():
        B = built.get(name)
        if B is None:
            continue
        # G4GenericTrap may reorder the corners so that they run clockwise, so match each
        # built corner to its nearest rebuilt corner instead of comparing in list order.
        worst = max(worst, np.linalg.norm(B[:, None, :] - R[None, :, :], axis=2).min(1).max())
        n += 1
    return worst, n, sorted(set(recon) ^ set(built))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dump", type=Path, default=DEFAULT_DUMP,
                    help=f"solid dump for the agreement layer (default {DEFAULT_DUMP.name})")
    args = ap.parse_args()
    if not args.dump.exists():
        raise FileNotFoundError(
            f"solid dump {args.dump} not found. Create it with\n"
            f"    POWTEX_DUMP_SOLIDS={args.dump} ./Powtex macros/dump_endcap_solids.mac")

    corners, n_planes = read_envelope()
    cfg = read_config()
    built = load_dump(args.dump)
    if not built:
        raise ValueError(
            f"solid dump {args.dump} contains no endcap solids. Create it again with\n"
            f"    POWTEX_DUMP_SOLIDS={args.dump} ./Powtex macros/dump_endcap_solids.mac")

    print(f"envelope : {ENVELOPE_HH.relative_to(ROOT)}")
    print(f"config   : Althick={cfg.Althick:.4f}  Bthick={cfg.Bthick:.5f}  "
          f"wall_seam={cfg.wall_seam:.4f}  gas_conv_gap={cfg.gas_conv_gap:.4f}  "
          f"cassette_gap={cfg.cassette_gap}  (mm)")
    print(f"tolerance: assertions {TOL * 1000:.0f} um, "
          f"agreement {AGREE_TOL * 1e6:.0f} nm\n")
    # (step 2 differences of ~1 nm are expected, see AGREE_TOL)
    keys = ("closure", "thickness", "footprint", "flanking")
    head = (f"{'module':>7} " + " ".join(f"{k:>10}" for k in keys) +
            f" {'gas min':>10} {'vs built':>10}")
    print(head)
    print("-" * len(head))

    # Endcap sides found in the dump: frontal "EF" and/or rear "ER". In the module frame
    # both sides have identical solids; they differ only in the name and the placement.
    tags = sorted({re.search(r"_([A-Z]+)_M\d+_K", name).group(1) for name in built})
    failed, compared, unmatched = False, 0, []
    for m in range(5):
        mod = Module(corners[m], n_planes[m])
        w, gas_min = check_module(mod, cfg, cfg.cassette_gap[m])
        d = 0.
        for tag in tags:
            d_tag, n, extra = agreement(
                {name: v for name, v in built.items() if f"_{tag}_M" in name},
                reconstruct(mod, cfg, cfg.cassette_gap[m], m + 1, tag))
            d = max(d, d_tag)
            compared += n
            unmatched += [e for e in extra if f"_M{m + 1}_" in e]
        dev = f"{d * 1e6:9.1f}" + ("*" if d > AGREE_TOL else " ")
        failed |= d > AGREE_TOL
        failed |= any(v > TOL for v in w.values()) or gas_min <= 0.
        print(f"{'SUMO' + str(m + 1):>7} " +
              " ".join(f"{w[k] * 1000:9.1f}{'*' if w[k] > TOL else ' '}" for k in keys) +
              f" {gas_min:9.3f}{'*' if gas_min <= 0. else ' '} {dev}")
    print("-" * len(head))
    print("assertion residuals in um, gas min in mm, 'vs built' in nm; * out of bounds")
    print(f"agreement: {compared} solids matched against the built geometry "
          f"(sides: {', '.join(tags)})")
    if unmatched:
        failed = True
        print(f"MISMATCH: {len(unmatched)} solids in only one of the two: "
              f"{unmatched[:4]}{' ...' if len(unmatched) > 4 else ''}")
    if failed:
        print("\nFAIL: wall geometry does not close, or drifted from the builder")
    else:
        print("\nPASS: every wall closes onto its cap, and matches the built geometry")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
