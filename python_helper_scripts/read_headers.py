"""Read the endcap geometry inputs straight out of the C++ headers.

Shared by `check_wall_closure.py`, `verify_constant_thickness.py` and
`sumo_voxel_map.py`, so that no check can measure values the build no longer uses
(copied literals go stale without failing). `read_workbook_corners` also turns the
workbook values into the endcap world corners.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import NamedTuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
WORKBOOK_HH = ROOT / "include" / "endcap" / "SumoWorkbookData.hh"
CONFIG_HH = ROOT / "include" / "DetectorConfig.hh"
SHARED_HH = ROOT / "include" / "PowtexShared.hh"

UNIT = {"um": 1e-3, "mm": 1.0}
NUM = r"\d+\.?\d*(?:[eE][+-]?\d+)?"  # C++ literal, incl. scientific notation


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
    """World corners (5, 8, 3) mm of the SUMO module types from SumoWorkbookData.hh, as
    (raw, rotated), in the header's VIL..HAR order. `raw` uses the workbook's SUMO module
    matrix as is (not orthonormal: its axis points carry only 3 decimals); `rotated`
    uses the nearest rotation to it (numpy SVD), which agrees with the build's CLHEP
    rectify() to 28 nm at the corners.

    The checks use `raw` as reference and `rotated - raw`, the shift the build makes on
    purpose, only to size their tolerance.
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


def read_envelope():
    """The 40 sensitive-volume corners and the plane count of each SUMO module type.

    Returns (corners, n_planes): corners is the (5, 8, 3) `raw` world corners of
    read_workbook_corners(), in mm; n_planes is the 5-element kSumoNPlanes list.
    """
    m = re.search(r"kSumoNPlanes\[5\]\s*=\s*\{([^}]*)\}", WORKBOOK_HH.read_text())
    if not m:
        sys.exit(f"{WORKBOOK_HH}: could not read kSumoNPlanes")
    return read_workbook_corners()[0], [int(v) for v in m.group(1).split(",")]


class Cfg(NamedTuple):
    Bthick: float
    Althick: float
    gas_conv_gap: float            # gas face -> haube B4C lining
    gas_side_margin_inner: float   # gas face -> cathode B4C
    gas_wire_margin: float         # per-voxel half-width, wire direction
    gas_strip_margin: float        # per-voxel half-width, strip direction
    wall_seam: float               # side / front / back wall -> cap
    cassette_gap: list[float]      # per SUMO module type


def read_config() -> Cfg:
    """SumoConfig's material thicknesses, clearances and per-type cassette gaps, in mm."""
    txt = CONFIG_HH.read_text()
    # Thicknesses must come from SumoConfig -- MantleConfig declares the same names.
    sumo = txt[txt.index("struct SumoConfig"):]

    def scalar(name):
        m = re.search(rf"{name}\s*=\s*({NUM})\s*\*\s*(um|mm)\s*;", sumo)
        if not m:
            sys.exit(f"{CONFIG_HH}: could not read SumoConfig::{name}")
        return float(m.group(1)) * UNIT[m.group(2)]

    m = re.search(r"cassette_gap\[5\]\s*=\s*\{([^}]*)\}", sumo)
    gaps = re.findall(rf"({NUM})\s*\*\s*(um|mm)", m.group(1)) if m else []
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
        m = re.search(rf"{name}\s*=\s*(\d+)\s*;", SHARED_HH.read_text())
        if not m:
            sys.exit(f"{SHARED_HH}: could not read PowtexDetectorIds::{name}")
        return int(m.group(1))

    return Layout(count("n_strips"), count("n_wires"), degrees("phi_start"),
                  degrees("phi_step"), det_id("kEndcapFrontal"), det_id("kEndcapRear"))
