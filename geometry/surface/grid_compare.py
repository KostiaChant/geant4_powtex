"""
grid_compare.py
---------------
Comparison engine: maps XML (S,a,e) indices to C++ (strip i, wire j, counter)
indices and computes shape dimensions, pitch, and centre-alignment metrics.

All values in mm.
"""

from __future__ import annotations

import math
from typing import Literal


import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from jalousie_grid import JalousieGrid, MantelConfig
from surface_xml import SurfaceXML


# ---------------------------------------------------------------------------
# Index mapping  (S,a,e)  ↔  (strip i, wire j, counter)
# ---------------------------------------------------------------------------

def map_sae_to_ijc(
    S: int, a: int, e: int,
    fold: Literal["S96_left", "S95_left"] = "S96_left",
) -> tuple[int, int, int]:
    """
    Map XML indices (S=0..191, a=0..15, e=0..1) to C++ indices
    (strip i=1..96, wire j=1..16, counter=1..4).

    fold="S96_left":  S >= 96 → left side  (i = S - 95),  S < 96 → right side (i = 96 - S)
    fold="S95_left":  S >= 96 → right side (i = S - 95),  S < 96 → left side  (i = 96 - S)
      (swap left/right to test the alternative)

    Bank mapping: e=0 → top (T), e=1 → bottom (B).
    Side mapping: driven by the fold choice.
    Counter: TL=1, TR=2, BL=3, BR=4.
    """
    j = a + 1   # wire: 1-indexed

    if fold == "S96_left":
        if S >= 96:
            # left side (positive z in segment frame)
            i      = S - 95
            side_l = True
        else:
            # right side (negative z)
            i      = 96 - S
            side_l = False
    else:  # S95_left — swap
        if S >= 96:
            i      = S - 95
            side_l = False
        else:
            i      = 96 - S
            side_l = True

    # bank: e=0 → top (T), e=1 → bottom (B)
    bank_t = (e == 0)

    if   bank_t and side_l:  counter = 1   # TL
    elif bank_t and not side_l: counter = 2   # TR
    elif not bank_t and side_l: counter = 3   # BL
    else:                    counter = 4   # BR

    return i, j, counter


def build_mapping_df(fold: str = "S96_left") -> pd.DataFrame:
    """Build a DataFrame with one row per unique (S,a,e) and its (i,j,counter)."""
    rows = []
    for S in range(192):
        for a in range(16):
            for e in range(2):
                i, j, c = map_sae_to_ijc(S, a, e, fold=fold)
                rows.append((S, a, e, i, j, c))
    df = pd.DataFrame(rows, columns=["S", "a", "e", "strip_i", "wire_j", "counter"])
    return df


# ---------------------------------------------------------------------------
# Shape extraction from a hexahedron
# ---------------------------------------------------------------------------

def hexahedron_dims(corners: np.ndarray) -> dict[str, float]:
    """
    Compute characteristic dimensions from the 8 hexahedron corner points using
    face-centre-to-face-centre distances (orientation-independent).

    corners: (8,3) array in order [lbb, lfb, rfb, rbb, lbt, lft, rft, rbt]
    where l/r = left/right (strip direction),
          f/b = front/back (front = near sample = inner face, back = outer face),
          b/t = bottom/top (bottom = near cathode, top = near haube wall).

    In the Mantid POWTEX IDF the three face-pair distances correspond to:
      strip_arc : left-face-centre ↔ right-face-centre  → the angular (strip) extent
      depth     : front-face-centre ↔ back-face-centre  → radial extent (= wire pitch)
      gas_height: bottom-face-centre ↔ top-face-centre  → gas-bank height

    Returns a dict with keys:
      strip_arc   : strip arc (face-centre span), mm
      depth       : radial depth (face-centre span), mm — compare to C++ izz
      gas_height  : gas-bank height (face-centre span), mm — compare to C++ GLy
    """
    lbb, lfb, rfb, rbb, lbt, lft, rft, rbt = corners

    # Left face: lbb, lfb, lft, lbt
    # Right face: rbb, rfb, rft, rbt
    left_c  = (lbb + lfb + lft + lbt) / 4
    right_c = (rbb + rfb + rft + rbt) / 4
    strip_arc = float(np.linalg.norm(right_c - left_c))

    # Front face (near sample): lfb, rfb, rft, lft
    # Back face  (far from sample): lbb, rbb, rbt, lbt
    front_c = (lfb + rfb + rft + lft) / 4
    back_c  = (lbb + rbb + rbt + lbt) / 4
    depth   = float(np.linalg.norm(front_c - back_c))

    # Bottom face (near cathode): lbb, lfb, rfb, rbb
    # Top face    (near haube wall): lbt, lft, rft, rbt
    bot_c = (lbb + lfb + rfb + rbb) / 4
    top_c = (lbt + lft + rft + rbt) / 4
    gas_height = float(np.linalg.norm(top_c - bot_c))

    return {
        "strip_arc":  strip_arc,
        "depth":      depth,
        "gas_height": gas_height,
    }


# ---------------------------------------------------------------------------
# Build comparison DataFrames
# ---------------------------------------------------------------------------

def shape_comparison(grid: JalousieGrid, xml: SurfaceXML,
                     fold: str = "S96_left") -> pd.DataFrame:
    """
    For every voxel in the XML (6144 unique S,a,e), compute the hexahedron
    face-centre dimensions and compare to the C++ trapezoid half-dimensions.

    Dimension mapping (XML hexahedron face-centre ↔ C++ G4Trap parameter):
      strip_arc   → (GLx1 + GLx2) / 2  (average near+far strip span)
      depth       → izz                 (radial voxel depth = 2*GLz)
      gas_height  → (GLy1 + GLy2) / 2  (average gas-bank half-width × 2 — one bank)

    Returns a DataFrame with XML values, C++ values, and ratios.
    """
    mapping = build_mapping_df(fold)

    rows = []
    for _, m in mapping.iterrows():
        S, a, e = int(m.S), int(m.a), int(m.e)
        i, j    = int(m.strip_i), int(m.wire_j)

        try:
            corners = xml.corners_array(S, a, e)
        except KeyError:
            continue

        dims = hexahedron_dims(corners)

        # C++ reference values [mm]
        # strip: average of near and far face strip arcs
        cpp_strip = (grid.GLx1[i, j] + grid.GLx2[i, j]) / 2
        # depth: the G4Trap face-centre-to-face-centre distance = izz / cos(i*dtheta),
        #   because pTheta = i*dtheta tilts the face-centre vector away from the z-axis
        cpp_depth = grid.izz / math.cos(i * grid.cfg.dthetaM)
        # gas bank height: average of the two face half-widths (GLy1 near, GLy2 far)
        cpp_gas_h = (grid.GLy1[i, j] + grid.GLy2[i, j]) / 2

        def ratio(xml_val, cpp_val):
            return xml_val / cpp_val if cpp_val != 0 else np.nan

        rows.append({
            "S": S, "a": a, "e": e, "strip_i": i, "wire_j": j,
            # XML values [mm]
            "xml_strip":  dims["strip_arc"],
            "xml_depth":  dims["depth"],
            "xml_gas_h":  dims["gas_height"],
            # C++ values [mm]
            "cpp_strip":  cpp_strip,
            "cpp_depth":  cpp_depth,
            "cpp_gas_h":  cpp_gas_h,
            # ratios
            "ratio_strip": ratio(dims["strip_arc"],  cpp_strip),
            "ratio_depth": ratio(dims["depth"],       cpp_depth),
            "ratio_gas_h": ratio(dims["gas_height"],  cpp_gas_h),
        })

    return pd.DataFrame(rows)


def pitch_comparison(grid: JalousieGrid, xml: SurfaceXML) -> dict:
    """
    Compute wire and strip pitches from the XML <location> spacing and
    compare to C++ equivalents.

    Wire pitch: distance between consecutive-a centres at fixed (S=0, e=0).
    Note: because the outermost strip (S=0 → strip i=96) has a G4Trap tilted
    by i*dtheta ≈ 45°, the 3D centre-to-centre distance between wire layers
    equals izz / cos(i*dtheta), NOT just izz.  Both S=0 (i=96, outer) and
    S=96 (i=1, center) are measured so the tilt effect is visible.

    Strip pitch: distance between consecutive-S centres at fixed (a=0, e=0).

    Returns a dict with arrays and summary stats.
    """
    locs  = xml.locations
    dtheta = grid.cfg.dthetaM   # radians per strip step

    # Wire pitch at outermost strip S=0 (maps to i=96 in S96_left fold)
    wire_rows_s0 = locs[(locs["S"] == 0) & (locs["e"] == 0)].sort_values("a")
    pts_s0       = wire_rows_s0[["x_mm", "y_mm", "z_mm"]].values
    wire_pitches_s0 = np.linalg.norm(np.diff(pts_s0, axis=0), axis=1)

    # Wire pitch at center strip S=96 (maps to i=1)
    wire_rows_s96 = locs[(locs["S"] == 96) & (locs["e"] == 0)].sort_values("a")
    pts_s96       = wire_rows_s96[["x_mm", "y_mm", "z_mm"]].values
    wire_pitches_s96 = np.linalg.norm(np.diff(pts_s96, axis=0), axis=1)

    # Strip pitch: a=0, e=0, S=0..191 (consecutive strips)
    strip_rows = locs[(locs["a"] == 0) & (locs["e"] == 0)].sort_values("S")
    pts_strip  = strip_rows[["x_mm", "y_mm", "z_mm"]].values
    strip_diffs = np.linalg.norm(np.diff(pts_strip, axis=0), axis=1)

    # C++ reference values — tilt-corrected wire pitches
    #   For strip i: wire pitch = izz / cos(i * dtheta)
    cpp_wire_pitch_s0  = grid.izz / math.cos(96 * dtheta)  # S=0 → i=96
    cpp_wire_pitch_s96 = grid.izz / math.cos( 1 * dtheta)  # S=96 → i=1
    # Strip pitches at j=1 (a=0): consecutive strips differ by GLx2[i+1,1]
    # Going from S=0→1→…→95 the strip index goes 96→95→…→1 (right side)
    cpp_strip_right = np.array([grid.GLx2[k, 1] for k in range(96, 0, -1)])   # S=0..95
    cpp_strip_left  = np.array([grid.GLx2[k, 1] for k in range(2, 97)])       # S=96→97..191 (i=1..96)
    cpp_strip_pitches = np.concatenate([cpp_strip_right, cpp_strip_left])      # 191 gaps

    return {
        "xml_wire_pitches_s0":   wire_pitches_s0,     # 15 values (S=0)
        "xml_wire_pitches_s96":  wire_pitches_s96,    # 15 values (S=96)
        "xml_strip_pitches":     strip_diffs,          # 191 values
        "cpp_wire_pitch_s0":     cpp_wire_pitch_s0,
        "cpp_wire_pitch_s96":    cpp_wire_pitch_s96,
        "cpp_strip_pitches":     cpp_strip_pitches,
        "xml_wire_mean_s0":      float(wire_pitches_s0.mean()),
        "xml_wire_mean_s96":     float(wire_pitches_s96.mean()),
        "xml_strip_mean":        float(strip_diffs.mean()),
        "xml_strip_std":         float(strip_diffs.std()),
    }


def center_alignment(grid: JalousieGrid, xml: SurfaceXML,
                     fold: str = "S96_left") -> dict:
    """
    Compare segment-local voxel centres.

    C++ side: the segment-local positions used by the writer are
      (voxelXXM[j], ±voxelYYM[j]*0.25, ±voxelZZM[k,j])
    before the segment+module rotation.  These are the coordinates in the
    SEGMENT frame (after rotGL = rotateY(90°) has been applied).

    XML side: the <location> x,y,z in the N040e* type are the segment-local
    centres (in metres, converted to mm here).

    We align the two clouds via Kabsch (SVD-based rigid-body alignment)
    and report the residual distances.

    Returns a dict with:
      residuals      : per-voxel Euclidean distance after alignment [mm]
      residuals_df   : DataFrame with S,a,e, residual, dx,dy,dz
      R              : (3,3) best-fit rotation
      t              : (3,) best-fit translation [mm]
      mean_residual, median_residual, max_residual  : scalars [mm]
    """
    mapping = build_mapping_df(fold)

    cpp_pts = []
    xml_pts = []

    locs = xml.locations.set_index(["S", "a", "e"])

    for _, m in mapping.iterrows():
        S, a, e = int(m.S), int(m.a), int(m.e)
        i, j, counter = int(m.strip_i), int(m.wire_j), int(m.counter)

        # C++ segment-local centre
        xx = grid.voxelXXM[j]
        zz = grid.voxelZZM[i, j]  # note: strip index = i
        # sign of z and y depend on counter
        if counter == 1:   # TL
            sign_z, sign_y = +1, -1
        elif counter == 2: # TR
            sign_z, sign_y = -1, -1
        elif counter == 3: # BL
            sign_z, sign_y = +1, +1
        else:              # BR
            sign_z, sign_y = -1, +1

        yy = sign_y * grid.voxelYYM[j] * 0.25
        cpp_pts.append([xx, yy, sign_z * zz])

        # XML segment-local centre
        try:
            row = locs.loc[(S, a, e)]
            xml_pts.append([row["x_mm"], row["y_mm"], row["z_mm"]])
        except KeyError:
            xml_pts.append([np.nan, np.nan, np.nan])

    cpp_arr = np.array(cpp_pts)
    xml_arr = np.array(xml_pts)

    # Remove rows with NaN
    valid = ~np.any(np.isnan(xml_arr), axis=1)
    cpp_v = cpp_arr[valid]
    xml_v = xml_arr[valid]

    # Kabsch alignment: find R, t such that ||R @ cpp - xml||² is minimised
    R, t, residuals = _kabsch(cpp_v, xml_v)

    cpp_aligned = (R @ cpp_v.T).T + t
    diff = xml_v - cpp_aligned
    dist = np.linalg.norm(diff, axis=1)

    mapping_valid = mapping[valid].copy()
    res_df = mapping_valid[["S", "a", "e", "strip_i", "wire_j", "counter"]].copy()
    res_df = res_df.reset_index(drop=True)
    res_df["residual_mm"] = dist
    res_df["dx_mm"] = diff[:, 0]
    res_df["dy_mm"] = diff[:, 1]
    res_df["dz_mm"] = diff[:, 2]

    return {
        "residuals":       dist,
        "residuals_df":    res_df,
        "R":               R,
        "t":               t,
        "mean_residual":   float(dist.mean()),
        "median_residual": float(np.median(dist)),
        "max_residual":    float(dist.max()),
    }


# ---------------------------------------------------------------------------
# Kabsch algorithm
# ---------------------------------------------------------------------------

def _kabsch(A: np.ndarray, B: np.ndarray):
    """
    Find the rigid body transformation (R, t) minimising ||R @ A[i] + t - B[i]||².

    Returns (R, t, residuals) where:
      R   : (3,3) rotation matrix
      t   : (3,) translation
      residuals : per-point distances after alignment
    """
    cA = A.mean(axis=0)
    cB = B.mean(axis=0)
    Ac = A - cA
    Bc = B - cB

    H = Ac.T @ Bc
    U, S, Vt = np.linalg.svd(H)

    # Handle reflection
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1, 1, d])

    R = Vt.T @ D @ U.T
    t = cB - R @ cA

    aligned = (R @ A.T).T + t
    residuals = np.linalg.norm(B - aligned, axis=1)
    return R, t, residuals


# ---------------------------------------------------------------------------
# Convenience: test all fold variants
# ---------------------------------------------------------------------------

def compare_all_folds(grid: JalousieGrid, xml: SurfaceXML) -> pd.DataFrame:
    """
    Run center_alignment for each index-mapping hypothesis and report the
    mean/median residual so we can pick the best fold automatically.
    """
    results = []
    for fold in ["S96_left", "S95_left"]:
        r = center_alignment(grid, xml, fold=fold)
        results.append({
            "fold": fold,
            "mean_residual_mm":   r["mean_residual"],
            "median_residual_mm": r["median_residual"],
            "max_residual_mm":    r["max_residual"],
        })
    return pd.DataFrame(results)
