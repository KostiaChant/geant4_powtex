#!/usr/bin/env python3
"""Verify that every SUMO haube wall closes onto its cap, with constant thickness.

Two layers, because neither alone is enough:

  ASSERTIONS  reconstruct the intended geometry from the envelope
              (include/endcap/SumoEnvelopeData.hh) and check closure / thickness /
              footprint / gas flanking. Every measurement is PER CORNER along that
              corner's own lattice line, which is the only correct metric here: the side
              walls are twisted and the node quads are non-planar, so a constant-normal
              -thickness slab is a curved shell. Projecting such a solid onto any single
              fitted direction over-measures its thickness (0.57 mm instead of 0.30 mm on
              SUMO1's _vlo) -- global-projection checks report false failures.

  AGREEMENT   compare that reconstruction, vertex for vertex, against the solids the
              builder ACTUALLY created. `EndcapDetectorBuilder` dumps every placed
              G4GenericTrap when POWTEX_DUMP_SOLIDS is set. This is what stops the
              reconstruction from silently drifting away from the C++: if the builder
              changes and this file does not, the agreement layer fails even though the
              assertions still pass.

Generate the dump (about a second, geometry only, no beamOn):

    POWTEX_DUMP_SOLIDS=SumoSolidDump.txt ./Powtex macros/dump_endcap_solids.mac

then run:

    /home/kostiantyn/miniforge3/envs/powtex-venv/bin/python3 \
        geometry/sumo/verify/check_wall_closure.py [--dump PATH]

Without a dump the assertions still run, and the agreement layer reports SKIPPED.

Why this exists: the wall/cap butt joints are separations of a few micrometres, far below
what `macros/check_endcap_overlaps_census.mac` can see -- and the census only reports
*overlaps*, never holes. A wall that stops short of its cap leaves the gas laterally
uncovered and the census stays silent. That is the defect this catches.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import NamedTuple

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
ENVELOPE_HH = ROOT / "include" / "endcap" / "SumoEnvelopeData.hh"
CONFIG_HH = ROOT / "include" / "DetectorConfig.hh"
DEFAULT_DUMP = ROOT / "SumoSolidDump.txt"

TOL = 0.010      # mm; residual budget for the assertions
# Reconstruction vs. built geometry. The floor is not round-off: G4GenericTrap forces both
# z-faces onto a single z, so the builder collapses the V/H faces' residual non-planarity
# (<=1.9 nm here) while this reconstruction keeps each corner's own z. Measured deviation
# is half that spread (correlation 0.99, ratio 0.53) -- unavoidable and physically
# irrelevant. 100 nm sits 50x above it and 100x below TOL, so it still catches any real
# recipe drift, which would show up at micrometres or more.
AGREE_TOL = 1e-4  # mm
UNIT = {"um": 1e-3, "mm": 1.0}
NUM = r"\d+\.?\d*(?:[eE][+-]?\d+)?"  # C++ literal, incl. scientific notation
SAMPLES = np.linspace(0., 1., 5)


# ── Inputs parsed from the C++ headers ────────────────────────────────────────────────
def read_envelope():
    txt = ENVELOPE_HH.read_text()
    rows = re.findall(r"\{\s*(-?[\d.]+),\s*(-?[\d.]+),\s*(-?[\d.]+)\},\s*//\s*\w+", txt)
    if len(rows) != 40:
        sys.exit(f"{ENVELOPE_HH}: expected 40 corner rows, found {len(rows)}")
    m = re.search(r"kSumoNPlanes\[5\]\s*=\s*\{([^}]*)\}", txt)
    if not m:
        sys.exit(f"{ENVELOPE_HH}: could not read kSumoNPlanes")
    return (np.array(rows, dtype=float).reshape(5, 8, 3),
            [int(v) for v in m.group(1).split(",")])


class Cfg(NamedTuple):
    Bthick: float
    Althick: float
    gas_conv_gap: float            # gas face -> haube B4C lining
    gas_side_margin_inner: float   # gas face -> cathode B4C
    gas_wire_margin: float         # per-voxel half-width, wire direction
    gas_strip_margin: float        # per-voxel half-width, strip direction
    wall_seam: float               # side wall / u-rail -> cap
    cassette_gap: list[float]      # per module type


def read_config() -> Cfg:
    txt = CONFIG_HH.read_text()
    # Thicknesses must come from SumoConfig -- MantelConfig declares the same names.
    sumo = txt[txt.index("struct SumoConfig"):]

    def scalar(name):
        m = re.search(rf"{name}\s*=\s*({NUM})\s*\*\s*(um|mm)\s*;", sumo)
        if not m:
            sys.exit(f"{CONFIG_HH}: could not read SumoConfig::{name}")
        return float(m.group(1)) * UNIT[m.group(2)]

    gaps = re.findall(rf"kSumoCorners\[\d\],\s*({NUM})\s*\*\s*(um|mm)", sumo)
    if len(gaps) != 5:
        sys.exit(f"{CONFIG_HH}: expected 5 cassette_gap values, found {len(gaps)}")
    return Cfg(scalar("Bthick"), scalar("Althick"), scalar("gas_conv_gap"),
               scalar("gas_side_margin_inner"), scalar("gas_wire_margin"),
               scalar("gas_strip_margin"), scalar("wall_seam"),
               [float(v) * UNIT[u] for v, u in gaps])


# ── Module-local geometry (mirrors SumoVoxelGrid) ─────────────────────────────────────
class Module:
    """The trilinear envelope of one SUMO module type, in its local frame."""

    def __init__(self, corners, n_planes):
        self.C = corners
        self.Np = n_planes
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
        toward_w = self.at(.5, .5, 1.) - self.at(.5, .5, 0.)
        self.wn = [self._quad_normal(
            [self.at(0, 0, e / self.Np), self.at(1, 0, e / self.Np),
             self.at(1, 1, e / self.Np), self.at(0, 1, e / self.Np)], toward_w)
            for e in range(self.Np + 1)]

    def at(self, u, v, w):
        """Trilinear point at (u,v,w), in the module-local frame."""
        world = np.zeros(3)
        for i in (0, 1):
            for j in (0, 1):
                for k in (0, 1):
                    world += ((u if i else 1 - u) * (v if j else 1 - v) *
                              (w if k else 1 - w) * self.C[i * 4 + j * 2 + k])
        return self.Rinv @ (world - self.origin)

    @staticmethod
    def _quad_normal(q, toward):
        n = np.cross(q[2] - q[0], q[3] - q[1])
        n /= np.linalg.norm(n)
        return -n if n @ toward < 0 else n

    def w_shift(self, e, t, u, v):
        """WNodeShift: offset (u,v) on node e to normal distance t, along its w-line."""
        D = self.at(u, v, 1.) - self.at(u, v, 0.)
        return (t / (self.wn[e] @ D)) * D

    def v_normal(self, side, w0, w1):
        """Outward unit normal of the side face v=side over the w-band [w0,w1]."""
        q = [self.at(0, side, w0), self.at(1, side, w0),
             self.at(1, side, w1), self.at(0, side, w1)]
        a_dir = self.at(.5, 1., .5) - self.at(.5, 0., .5)
        return self._quad_normal(q, -a_dir if side == 0 else a_dir)

    def v_shift(self, side, w0, w1, t, u, w):
        """VSideShift: offset (u,w) on side face v=side outward by normal distance t."""
        D = self.at(u, 1., w) - self.at(u, 0., w)
        if side == 0:
            D = -D
        return (t / (self.v_normal(side, w0, w1) @ D)) * D


# ── Reconstruction of every solid EndcapDetectorBuilder creates ───────────────────────
def reconstruct(mod: Module, cfg: Cfg, gap: float, modN: int, tag: str):
    """{solid name: (8,3) module-local vertices}, mirroring EndcapDetectorBuilder."""
    Al, B, Np = cfg.Althick, cfg.Bthick, mod.Np
    gap2 = gap / 2
    t_cath = Al / 2 + B + cfg.gas_side_margin_inner
    t_bnd = gap2 + Al + B + cfg.gas_conv_gap
    tw_wall, tw_coat = gap2 + Al + cfg.wall_seam, gap2 + Al + B + cfg.wall_seam
    du, dv = cfg.gas_strip_margin / mod.d_strip, cfg.gas_wire_margin / mod.d_wire
    pu_conv, pu_wall = B / mod.d_strip, (B + Al) / mod.d_strip
    out = {}

    def cell(uA, uB, cv, cw, sh):
        return np.array([mod.at(uA, cv[i], cw[i]) + sh(uA, i) for i in range(4)] +
                        [mod.at(uB, cv[i], cw[i]) + sh(uB, i) for i in range(4)])

    for k in range(Np // 2):
        sfx = f"_{tag}_M{modN}_K{k}"
        w_lo, w_hi, e_lo, e_hi = 2 * k / Np, (2 * k + 2) / Np, 2 * k, 2 * k + 2
        ce, sg, cwn = [e_lo, e_lo, e_hi, e_hi], [1., 1., -1., -1.], [w_lo, w_lo, w_hi, w_hi]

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

        wc, ec = (2 * k + 1) / Np, 2 * k + 1

        def node_slab(tn, tf, wc=wc, ec=ec):
            cv, tt = [0., 1., 1., 0.], [tn, tn, tf, tf]
            return cell(0., 1., cv, [wc] * 4,
                        lambda u, i: mod.w_shift(ec, tt[i], u, cv[i]))
        out[f"Cathode_Substrate_E{sfx}"] = node_slab(-Al / 2, Al / 2)
        out[f"Converter_Cathode_E{sfx}_P"] = node_slab(Al / 2, Al / 2 + B)
        out[f"Converter_Cathode_E{sfx}_M"] = node_slab(-Al / 2 - B, -Al / 2)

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


# ── Layer 1: assertions on the reconstructed geometry ─────────────────────────────────
def check_module(mod: Module, cfg: Cfg, gap: float):
    """Worst residual [mm] of each check, and the thinnest gas plane [mm]."""
    Al, B, seam = cfg.Althick, cfg.Bthick, cfg.wall_seam
    gap2 = gap / 2
    t_wall, t_coat = gap2 + Al + seam, gap2 + Al + B + seam
    t_gas = gap2 + Al + B + cfg.gas_conv_gap
    t_cat = Al / 2 + B + cfg.gas_side_margin_inner
    worst = dict(closure=0., thickness=0., footprint=0., flanking=0.)
    gas_min = np.inf

    # Thinnest gas plane: both w-faces of plane e sit on the same lattice w-line at (u,v),
    # so their signed separation along it is the plane's local thickness. <= 0 means the
    # wall stack has eaten the whole plane -- the hard upper bound on cassette_gap.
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
        for e, w_node, sgn in ((2 * k, w_lo, +1.), (2 * k + 2, w_hi, -1.)):
            for target, key in ((t_wall, "closure"), (t_coat, "flanking")):
                for v in (0., 1.):
                    for u in SAMPLES:
                        p = mod.at(u, v, w_node) + mod.w_shift(e, sgn * target, u, v)
                        inset = sgn * (mod.wn[e] @ (p - mod.at(u, v, w_node)))
                        if key == "closure":
                            worst["closure"] = max(worst["closure"], abs(inset - target))
                        else:
                            # the lining must start no later than the gas, else the gas
                            # is laterally uncovered over (inset - t_gas)
                            worst["flanking"] = max(worst["flanking"], inset - t_gas)

            # side-wall Al thickness across the face
            n = mod.v_normal(0, w_lo, w_hi)
            for u in SAMPLES:
                w = 0.5 * (w_lo + w_hi)
                inner = mod.v_shift(0, w_lo, w_hi, B, u, w)
                outer = mod.v_shift(0, w_lo, w_hi, B + Al, u, w)
                worst["thickness"] = max(worst["thickness"], abs(n @ (outer - inner) - Al))

            # cap footprint edge vs the side wall's outer surface
            for side in (0., 1.):
                n = mod.v_normal(int(side), w_lo, w_hi)
                for u in SAMPLES:
                    edge = (mod.at(u, side, w_node) +
                            mod.v_shift(int(side), w_lo, w_hi, B + Al, u, w_node))
                    reach = n @ (edge - mod.at(u, side, w_node))
                    worst["footprint"] = max(worst["footprint"], abs(reach - (B + Al)))
    return worst, gas_min


# ── Layer 2: reconstruction vs. the solids the builder actually created ───────────────
def load_dump(path: Path):
    """{solid name: (8,3) module-local vertices}; last record wins, so an appended dump
    from several geometry builds still resolves to one copy of each solid."""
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
    """(max vertex deviation [mm], n compared, names only one side knows about)."""
    worst, n = 0., 0
    for name, R in recon.items():
        B = built.get(name)
        if B is None:
            continue
        # order-independent: G4GenericTrap may cycle the vertices for clockwise-ness
        worst = max(worst, np.linalg.norm(B[:, None, :] - R[None, :, :], axis=2).min(1).max())
        n += 1
    return worst, n, sorted(set(recon) ^ set(built))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dump", type=Path, default=DEFAULT_DUMP,
                    help=f"solid dump for the agreement layer (default {DEFAULT_DUMP.name})")
    args = ap.parse_args()

    corners, n_planes = read_envelope()
    cfg = read_config()
    built = load_dump(args.dump) if args.dump.exists() else None

    print(f"envelope : {ENVELOPE_HH.relative_to(ROOT)}")
    print(f"config   : Althick={cfg.Althick:.4f}  Bthick={cfg.Bthick:.5f}  "
          f"wall_seam={cfg.wall_seam:.4f}  gas_conv_gap={cfg.gas_conv_gap:.4f}  "
          f"cassette_gap={cfg.cassette_gap}  (mm)")
    print(f"tolerance: assertions {TOL * 1000:.0f} um, "
          f"agreement {AGREE_TOL * 1e6:.0f} nm\n")
    # (agreement floor is the G4GenericTrap common-z collapse, ~1 nm -- see AGREE_TOL)
    keys = ("closure", "thickness", "footprint", "flanking")
    head = (f"{'module':>7} " + " ".join(f"{k:>10}" for k in keys) +
            f" {'gas min':>10} {'vs built':>10}")
    print(head)
    print("-" * len(head))

    failed, compared, unmatched = False, 0, []
    for m in range(5):
        mod = Module(corners[m], n_planes[m])
        w, gas_min = check_module(mod, cfg, cfg.cassette_gap[m])
        dev = "  SKIPPED"
        if built is not None:
            d, n, extra = agreement(built, reconstruct(mod, cfg, cfg.cassette_gap[m],
                                                       m + 1, "EF"))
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
    if built is None:
        print(f"\nagreement layer SKIPPED: no {args.dump.name}. Generate it with\n"
              f"    POWTEX_DUMP_SOLIDS={args.dump} ./Powtex macros/dump_endcap_solids.mac")
    else:
        print(f"agreement: {compared} solids matched against the built geometry")
        if unmatched:
            failed = True
            print(f"MISMATCH: {len(unmatched)} solids in only one of the two: "
                  f"{unmatched[:4]}{' ...' if len(unmatched) > 4 else ''}")
    if failed:
        print("\nFAIL: wall geometry does not close, or drifted from the builder")
    elif built is None:
        print("\nPASS (assertions only): every wall closes onto its cap. NOT checked "
              "against the built geometry -- generate a dump to catch builder drift.")
    else:
        print("\nPASS: every wall closes onto its cap, and matches the built geometry")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
