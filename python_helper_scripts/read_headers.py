"""Read the endcap geometry inputs straight out of the C++ headers.

The parsers here are shared by `check_wall_closure.py`,
`verify_constant_thickness.py` and `sumo_voxel_map.py` so that no audit can
measure a configuration the build no longer uses. That is not hypothetical: commit
`dd5ce44` cut every clearance to 1 um, and `verify_constant_thickness.py` — which
mirrored the same values as literals — went on reporting PASS against a 0.3 mm
cassette gap for nine days, while `check_wall_closure.py`, which parsed them, tracked
the change for free.

Only the *parsing* is shared. The trilinear interpolation and the module-local frame
are deliberately re-implemented in each audit script: a verifier that imports the
arithmetic it is checking proves nothing about that arithmetic.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import NamedTuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ENVELOPE_HH = ROOT / "include" / "endcap" / "SumoEnvelopeData.hh"
WORKBOOK_HH = ROOT / "include" / "endcap" / "SumoWorkbookData.hh"
CONFIG_HH = ROOT / "include" / "DetectorConfig.hh"

UNIT = {"um": 1e-3, "mm": 1.0}
NUM = r"\d+\.?\d*(?:[eE][+-]?\d+)?"  # C++ literal, incl. scientific notation


def read_envelope():
    """The 40 sensitive-volume corners and the plane count of each SUMO type.

    Returns (corners, n_planes): corners is (5, 8, 3) mm in the world frame, in the
    generated header's VIL..HAR order; n_planes is the 5-element kSumoNPlanes list.
    """
    txt = ENVELOPE_HH.read_text()
    rows = re.findall(r"\{\s*(-?[\d.]+),\s*(-?[\d.]+),\s*(-?[\d.]+)\},\s*//\s*\w+", txt)
    if len(rows) != 40:
        sys.exit(f"{ENVELOPE_HH}: expected 40 corner rows, found {len(rows)}")
    m = re.search(r"kSumoNPlanes\[5\]\s*=\s*\{([^}]*)\}", txt)
    if not m:
        sys.exit(f"{ENVELOPE_HH}: could not read kSumoNPlanes")
    return (np.array(rows, dtype=float).reshape(5, 8, 3),
            [int(v) for v in m.group(1).split(",")])


def _array(txt, name, shape):
    """The numbers of the C++ array `name` in `txt`, as a numpy array of `shape`."""
    m = re.search(rf"{name}\[[^=]*=\s*\{{(.*?)\}};", txt, re.S)
    if not m:
        sys.exit(f"{WORKBOOK_HH}: could not read {name}")
    body = re.sub(r"//[^\n]*", "", m.group(1))
    values = np.array(re.findall(r"-?\d+\.?\d*(?:[eE][+-]?\d+)?", body), dtype=float)
    if values.size != np.prod(shape):
        sys.exit(f"{WORKBOOK_HH}: {name} has {values.size} numbers, expected {np.prod(shape)}")
    return values.reshape(shape)


def read_workbook_corners():
    """World corners (5, 8, 3) mm of the SUMO types, computed from SumoWorkbookData.hh in
    two ways: (raw, rotated). `raw` uses the workbook's module matrix as is, like
    SumoEnvelopeData.hh; `rotated` uses the nearest rotation to it (numpy SVD). The built
    geometry (SumoWorldCorners.cc) uses CLHEP's rectify() instead, which agrees with the
    nearest rotation to 28 nm (SUMO3) and <= 0.4 nm (the others) at the corners.

    The checks keep `raw` as their reference and use `rotated` only to size their tolerance:
    the difference between the two is the change the build makes on purpose.
    """
    txt = WORKBOOK_HH.read_text()
    origin = _array(txt, "kSumoOrigin", (5, 3))
    axis_points = _array(txt, "kSumoAxisPoints", (5, 3, 3))
    local = _array(txt, "kSumoLocalCorners", (5, 8, 3))
    # CDT frame (beam = x) -> world (beam = z): x -> -z, y -> -x, z -> +y.
    cdt_to_world = np.column_stack([[0., 0., -1.], [-1., 0., 0.], [0., 1., 0.]])
    raw, rotated = np.empty((5, 8, 3)), np.empty((5, 8, 3))
    for t in range(5):
        axes = axis_points[t] - origin[t]
        M = (axes / np.linalg.norm(axes, axis=1)[:, None]).T  # columns = unit axes
        U, _, Vt = np.linalg.svd(M)
        for out, R in ((raw, M), (rotated, U @ Vt)):
            out[t] = (local[t] @ R.T + origin[t]) @ cdt_to_world.T
    return raw, rotated


class Cfg(NamedTuple):
    Bthick: float
    Althick: float
    gas_conv_gap: float            # gas face -> haube B4C lining
    gas_side_margin_inner: float   # gas face -> cathode B4C
    gas_wire_margin: float         # per-voxel half-width, wire direction
    gas_strip_margin: float        # per-voxel half-width, strip direction
    wall_seam: float               # side / front / back wall -> cap
    cassette_gap: list[float]      # per module type


def read_config() -> Cfg:
    """SumoConfig's material thicknesses, clearances and per-type cassette gaps, in mm."""
    txt = CONFIG_HH.read_text()
    # Thicknesses must come from SumoConfig -- MantelConfig declares the same names.
    sumo = txt[txt.index("struct SumoConfig"):]

    def scalar(name):
        m = re.search(rf"{name}\s*=\s*({NUM})\s*\*\s*(um|mm)\s*;", sumo)
        if not m:
            sys.exit(f"{CONFIG_HH}: could not read SumoConfig::{name}")
        return float(m.group(1)) * UNIT[m.group(2)]

    gaps = re.findall(rf"kSumoNPlanes\[\d\],\s*({NUM})\s*\*\s*(um|mm)", sumo)
    if len(gaps) != 5:
        sys.exit(f"{CONFIG_HH}: expected 5 cassette_gap values, found {len(gaps)}")
    return Cfg(scalar("Bthick"), scalar("Althick"), scalar("gas_conv_gap"),
               scalar("gas_side_margin_inner"), scalar("gas_wire_margin"),
               scalar("gas_strip_margin"), scalar("wall_seam"),
               [float(v) * UNIT[u] for v, u in gaps])


class Layout(NamedTuple):
    n_strips: int
    n_wires: int
    phi_start: float     # degrees; ring slot i sits at phi_start + i * phi_step
    phi_step: float      # degrees
    frontal_det_id: int  # PowtexDetectorIds, as written to the lookup table
    rear_det_id: int


def read_layout() -> Layout:
    """SumoConfig's voxel counts and phi tiling, and the endcap detector IDs."""
    txt = CONFIG_HH.read_text()
    sumo = txt[txt.index("struct SumoConfig"):]

    def number(text, pattern, name):
        m = re.search(pattern, text)
        if not m:
            sys.exit(f"{CONFIG_HH}: could not read {name}")
        return m.group(1)

    def count(name):
        return int(number(sumo, rf"G4int\s+{name}\s*=\s*(\d+)\s*;", f"SumoConfig::{name}"))

    def degrees(name):
        return float(number(sumo, rf"{name}\s*=\s*(-?{NUM})\s*\*\s*deg\s*;", f"SumoConfig::{name}"))

    def det_id(name):
        return int(number(txt, rf"{name}\s*=\s*(\d+)\s*;", f"PowtexDetectorIds::{name}"))

    return Layout(count("n_strips"), count("n_wires"), degrees("phi_start"),
                  degrees("phi_step"), det_id("kEndcapFrontal"), det_id("kEndcapRear"))
