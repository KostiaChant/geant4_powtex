#!/usr/bin/env python3
"""Verify that every SUMO haube wall closes onto its cap, with constant thickness.

Standalone geometric check of the endcap wall construction -- no Geant4 build needed.
It rebuilds the module-local frame and the wall offsets exactly as
`SumoVoxelGrid` / `EndcapDetectorBuilder` do, reading the 8 envelope corners from
`include/endcap/SumoEnvelopeData.hh` and the thicknesses from `include/DetectorConfig.hh`
so it cannot drift from the C++ constants.

Why this exists: the wall/cap butt joints are separations of a few micrometres, far below
what `macros/check_endcap_overlaps_census.mac` can see (its tolerance floor is 1 um and it
only reports *overlaps*, never holes). A wall that stops short of its cap leaves the gas
laterally uncovered and the census stays silent. This script is the gate for that.

Checks, over every module x cassette x w-end x sampled footprint point:
  1. w-end closure   -- the wall's w-end sits at the cap's inner surface
  2. wall thickness  -- Al slab is Althick thick across the whole face
  3. cap footprint   -- the cap edge reaches the side wall's outer surface
  4. gas flanking    -- the B4C side lining starts before the gas does

Run:
    /home/kostiantyn/miniforge3/envs/powtex-venv/bin/python3 \
        geometry/sumo/verify/check_wall_closure.py [--legacy]

`--legacy` rebuilds the w-ends with the retired `WParamInset` rule (one global
w-parameter inset from the minimum plane-normal chord). It exists so the assertions can be
shown to have teeth: under `--legacy` check 1 fails by up to 0.63 mm on SUMO1.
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
BUILDER_CC = ROOT / "src" / "endcap" / "EndcapDetectorBuilder.cc"

TOL = 0.010  # mm; residual budget for every check
UNIT = {"um": 1e-3, "mm": 1.0}


# ── Inputs parsed from the C++ headers ────────────────────────────────────────────────
def read_envelope():
    txt = ENVELOPE_HH.read_text()
    rows = re.findall(r"\{\s*(-?[\d.]+),\s*(-?[\d.]+),\s*(-?[\d.]+)\},\s*//\s*\w+", txt)
    if len(rows) != 40:
        sys.exit(f"{ENVELOPE_HH}: expected 40 corner rows, found {len(rows)}")
    corners = np.array(rows, dtype=float).reshape(5, 8, 3)
    m = re.search(r"kSumoNPlanes\[5\]\s*=\s*\{([^}]*)\}", txt)
    if not m:
        sys.exit(f"{ENVELOPE_HH}: could not read kSumoNPlanes")
    return corners, [int(v) for v in m.group(1).split(",")]


class Cfg(NamedTuple):
    Bthick: float
    Althick: float
    gas_conv_gap: float           # gas face -> haube B4C lining
    gas_side_margin_inner: float  # gas face -> cathode B4C
    seam: float                   # kWallSeam: side wall / u-rail -> cap
    cassette_gap: list[float]     # per module type


def read_config() -> Cfg:
    txt = CONFIG_HH.read_text()
    # Thicknesses must come from SumoConfig -- MantelConfig declares the same names.
    sumo = txt[txt.index("struct SumoConfig"):]

    def scalar(name):
        m = re.search(rf"{name}\s*=\s*([\d.]+)\s*\*\s*(um|mm)\s*;", sumo)
        if not m:
            sys.exit(f"{CONFIG_HH}: could not read SumoConfig::{name}")
        return float(m.group(1)) * UNIT[m.group(2)]

    gaps = re.findall(r"kSumoCorners\[\d\],\s*([\d.]+)\s*\*\s*(um|mm)", sumo)
    if len(gaps) != 5:
        sys.exit(f"{CONFIG_HH}: expected 5 cassette_gap values, found {len(gaps)}")
    seam = re.search(r"kWallSeam\s*=\s*([\d.]+)\s*\*\s*(um|mm)\s*;", BUILDER_CC.read_text())
    if not seam:
        sys.exit(f"{BUILDER_CC}: could not read kWallSeam")
    return Cfg(scalar("Bthick"), scalar("Althick"), scalar("gas_conv_gap"),
               scalar("gas_side_margin_inner"),
               float(seam.group(1)) * UNIT[seam.group(2)],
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

    def w_param_inset(self, e, t):
        """Retired WParamInset -- one global w-parameter inset from the MINIMUM chord."""
        g_min = min(self.wn[e] @ (self.at(i, j, 1) - self.at(i, j, 0))
                    for i in (0, 1) for j in (0, 1))
        return (t + 0.005) / g_min


# ── The checks ────────────────────────────────────────────────────────────────────────
SAMPLES = np.linspace(0., 1., 5)


def check_module(mod: Module, cfg: Cfg, gap: float, legacy: bool):
    """Worst-case residual [mm] of each check, and the thinnest gas plane [mm]."""
    Al, B = cfg.Althick, cfg.Bthick
    gap2 = gap / 2
    seam = cfg.seam
    t_wall = gap2 + Al + seam            # Al side wall / u-plate w-end target
    t_coat = gap2 + Al + B + seam        # B4C lining w-end target
    t_gas = gap2 + Al + B + cfg.gas_conv_gap      # gas w-face at a boundary node
    t_cat = Al / 2 + B + cfg.gas_side_margin_inner  # gas w-face at the cathode node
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
                        if legacy:
                            dw = mod.w_param_inset(e, target - seam)
                            p = mod.at(u, v, w_node + sgn * dw)
                        else:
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
                    if legacy:
                        pv = (B + Al) / np.linalg.norm(
                            mod.at(.5, 1., .5) - mod.at(.5, 0., .5))
                        edge = mod.at(u, side - pv if side == 0 else side + pv, w_node)
                    else:
                        edge = (mod.at(u, side, w_node) +
                                mod.v_shift(int(side), w_lo, w_hi, B + Al, u, w_node))
                    reach = n @ (edge - mod.at(u, side, w_node))
                    worst["footprint"] = max(worst["footprint"], abs(reach - (B + Al)))
    return worst, gas_min


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--legacy", action="store_true",
                    help="rebuild w-ends and cap footprints with the retired "
                         "parameter-inset rule (expected to fail)")
    args = ap.parse_args()

    corners, n_planes = read_envelope()
    cfg = read_config()

    print(f"envelope : {ENVELOPE_HH.relative_to(ROOT)}")
    print(f"config   : Althick={cfg.Althick:.4f}  Bthick={cfg.Bthick:.5f}  "
          f"seam={cfg.seam:.4f}  gas_conv_gap={cfg.gas_conv_gap:.4f}  "
          f"cassette_gap={cfg.cassette_gap}  (mm)")
    print(f"rule     : {'LEGACY WParamInset' if args.legacy else 'per-corner lattice offset'}"
          f"   tolerance {TOL * 1000:.0f} um\n")
    keys = ("closure", "thickness", "footprint", "flanking")
    head = (f"{'module':>7} " + " ".join(f"{k:>10}" for k in keys) + f" {'gas min':>10}")
    print(head)
    print("-" * len(head))

    failed = False
    for m in range(5):
        mod = Module(corners[m], n_planes[m])
        w, gas_min = check_module(mod, cfg, cfg.cassette_gap[m], args.legacy)
        failed |= any(v > TOL for v in w.values()) or gas_min <= 0.
        print(f"{'SUMO' + str(m + 1):>7} " +
              " ".join(f"{w[k] * 1000:9.1f}{'*' if w[k] > TOL else ' '}" for k in keys) +
              f" {gas_min:9.3f}{'*' if gas_min <= 0. else ' '}")
    print("-" * len(head))
    print("residuals in um, gas min in mm; * out of bounds\n")
    print("FAIL: wall geometry does not close" if failed
          else "PASS: every wall closes onto its cap within tolerance")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
