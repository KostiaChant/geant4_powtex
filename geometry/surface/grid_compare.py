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
      gas_height  → (gas_thick1 + gas_thick2) / 2  (one bank, after the cathode cut;
                    the bottom-bank arrays for e=1, see below)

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
        # gas bank height: thickness of the placed voxel, averaged over its two faces.
        #   GLy1/GLy2 are G4Trap half-lengths of a trapezoid that straddles the cathode;
        #   the cut that keeps one bank leaves it CathSubstrX1 thicker than GLy1.
        #   The two banks are cut at different planes (MantelDetectorBuilder.cc:141-142),
        #   so the bottom one keeps Bthick = 1.1 um more gas.  Which of the IDF's two
        #   banks is physically the top one is a fold assumption compare_all_folds()
        #   does not test, but at 1.1 um the choice cannot affect any result here.
        if e == 0:      # top bank
            cpp_gas_h = (grid.gas_thick1[i, j] + grid.gas_thick2[i, j]) / 2
        else:           # bottom bank
            cpp_gas_h = (grid.gas_thick1_bottom[i, j]
                         + grid.gas_thick2_bottom[i, j]) / 2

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
    R, t, residuals = kabsch(cpp_v, xml_v)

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

def kabsch(A: np.ndarray, B: np.ndarray):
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


# ---------------------------------------------------------------------------
# Segment-local LUT ↔ XML residuals
# ---------------------------------------------------------------------------

def _Rz2(deg: float) -> np.ndarray:
    """2x2 rotation by deg about the z axis."""
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return np.array([[c, -s], [s, c]])


def lut_segment_local(lut: pd.DataFrame, grid: JalousieGrid,
                      modseg: int = 101,
                      remove_tilt: bool = False) -> pd.DataFrame:
    """
    Undo the module+segment placement for one segment of the committed LUT,
    returning the voxel centres in the SEGMENT-LOCAL frame.

    This is the exact inverse of the forward placement in
    jalousie_grid.world_centers() / MantelLookupTableWriter.cc:

        angM = -(md-1)*nM*st_angle + init_angleM        (module rotation)
        ang  = (i-1)*st_angle - tilt_theta              (segment rotation)
        (sx, sy) = Rz(angM)^-1 @ (vx, vy);  sx -= segX[i];  sy -= segY[i]
        (rad, trans) = Rz(ang)^-1 @ (sx, sy);  strip_coord = vz

    The strip coordinate passes through unchanged because both placement
    rotations are about the z axis.

    Parameters
    ----------
    lut : DataFrame with columns modseg, wire, strip, counter, vx, vy, vz
    modseg : 100*module + segment, e.g. 101 = module 1, segment 1
    remove_tilt : if True, also undo the tilt_theta part of the segment
        rotation, so `rad` reproduces grid.voxelXXM[wire] exactly and `trans`
        reproduces ±0.25*grid.voxelYYM[wire].  Default False, because the XML
        N040 local frame *keeps* the tilt: its wire direction runs at 9.13°
        out of the radial axis, so leaving the tilt in makes the two frames
        comparable.  In this frame the C++ wire direction sits at 9.785° from
        radial — the 10° tilt less a 0.215° drift, because the gas trapezoid
        widens with depth (voxelYYM grows, so the row centres walk 0.5*ixx
        transversely per wire).  Removing the tilt on the C++ side alone would
        bury that 0.65° difference under a 10° frame mismatch.

    Returns
    -------
    DataFrame with strip, wire, counter, rad, trans, strip_coord  [mm]
    """
    cfg = grid.cfg
    md, i = divmod(modseg, 100)

    angM = -(md - 1) * cfg.nM * grid.st_angle + cfg.init_angleM
    ang  = (i - 1) * grid.st_angle - (cfg.tilt_theta if remove_tilt else 0.0)

    seg = lut[lut["modseg"] == modseg]
    if seg.empty:
        raise ValueError(f"modseg {modseg} not present in the LUT")

    xy = (_Rz2(-angM) @ seg[["vx", "vy"]].to_numpy().T).T
    xy[:, 0] -= grid.segX[i]
    xy[:, 1] -= grid.segY[i]
    local = (_Rz2(-ang) @ xy.T).T

    out = seg[["strip", "wire", "counter"]].copy().reset_index(drop=True)
    out["rad"]         = local[:, 0]
    out["trans"]       = local[:, 1]
    out["strip_coord"] = seg["vz"].to_numpy()
    return out


def local_residuals(lut: pd.DataFrame, grid: JalousieGrid, xml: SurfaceXML,
                    fold: str = "S96_left", modseg: int = 101,
                    verbose: bool = True) -> pd.DataFrame:
    """
    Pair every LUT voxel of one segment with its XML counterpart in the
    segment-local frame and return the per-voxel residual.

    Mirrors sumo_compare.world_residuals() in spirit: one scalar `d` per voxel
    that can drive a summary table, a plot and a colour scale.

    Frames
    ------
    The two segment-local frames are axis-permuted:

        XML y_mm  →  radial      (C++ 800 + voxelXXM)
        XML x_mm  →  strip       (C++ vz; sign resolved empirically)
        XML z_mm  →  transverse  (C++ ±0.25*voxelYYM)

    Alignment
    ---------
    After the axis map, the C++ cloud is brought onto the XML cloud by a single
    Kabsch fit over the whole segment.  A rigid motion (rotation + translation)
    is an isometry: it preserves every internal distance, so NEITHER GRID IS
    MODIFIED — only their relative placement is resolved.  The size differences
    the shape and pitch comparisons measure therefore survive into the residual
    instead of being fitted away.

    One global fit is used deliberately.  Fitting per patch of strips drives the
    residual down but lets the fitted motion run to tens of degrees and hundreds
    of mm, because a short arc of a curved grid can be slid a long way and still
    overlap; that is a looser model, not better local agreement.

    Returns
    -------
    DataFrame with S,a,e, strip, wire, counter, the paired coordinates
    (rad_c/rad_x, trans_c/trans_x, strip_c/strip_x — the C++ side after the
    rigid alignment), the signed component residuals d_rad/d_trans/d_strip and
    the scalar distance d.  The fitted motion is in `.attrs['align']`, and the
    pre-alignment wire directions of both grids in `.attrs['wire_dir']`.
    """
    cpp = lut_segment_local(lut, grid, modseg=modseg)

    mapping = build_mapping_df(fold)
    xml_loc = xml.locations.merge(mapping, on=["S", "a", "e"], how="inner")

    res = cpp.merge(
        xml_loc,
        left_on=["strip", "wire", "counter"],
        right_on=["strip_i", "wire_j", "counter"],
        how="inner",
    )
    if verbose:
        print(f"paired voxels: {len(res)}  (expected {len(cpp)})")

    # C++ side, segment-local
    res["rad_c"]   = res["rad"]
    res["trans_c"] = res["trans"]
    res["strip_c"] = res["strip_coord"]

    # XML side, same axes. Two of the three axes have an orientation that is
    # not fixed by the IDF: the strip axis depends on which way the fold
    # hypothesis orders S, and the transverse axis runs opposite to the C++ one
    # (both encode the same physical tilt, mirrored). Resolve both from the
    # data rather than hard-coding them.
    signs: dict[str, dict[str, float]] = {}

    def signed_axis(xml_col: str, cpp_col: str, name: str) -> pd.Series:
        errs = {}
        for sign in (+1.0, -1.0):
            cand = sign * res[xml_col]
            errs[sign] = float((cand - cand.median() - (res[cpp_col] - res[cpp_col].median()))
                               .abs().median())
        best_sign = min(errs, key=lambda s: errs[s])
        best_err, other_err = errs[best_sign], errs[-best_sign]
        # The decision margin says whether the sign is a clear win or a coin flip.
        # It is recorded so a future run can be checked rather than trusted.
        signs[name] = {"sign": best_sign, "err": best_err,
                       "err_rejected": other_err,
                       "margin_ratio": other_err / best_err if best_err > 0 else np.inf}

        # A margin near 1 means both signs fit about equally well, i.e. the axis
        # was decided on a coin flip.  Stop rather than continue: a mirrored axis
        # would not look obviously wrong in the residuals, in lattice_steps(), in
        # the wire directions or in any figure quoted in comparison_notes.md.
        # This is not tied to `verbose`, which a caller can switch off, and it
        # raises rather than asserts so `python -O` cannot strip it.  The real
        # margins are 29x (transverse) and 179x (strip), so 3 leaves an order of
        # magnitude of headroom before a healthy run would trip it.
        if signs[name]["margin_ratio"] < 3.0:
            raise ValueError(
                f"{name}-axis sign is ambiguous: {best_err:.3f} mm for sign "
                f"{best_sign:+.0f} against {other_err:.3f} mm for the other, a "
                f"margin of only {signs[name]['margin_ratio']:.2f}. Every residual "
                f"and every direction computed below is built on this choice, so it "
                f"cannot be left to chance — the likely cause is a wrong fold "
                f"hypothesis or a wrong axis permutation for this input."
            )

        if verbose:
            print(f"{name}-axis sign chosen: {best_sign:+.0f}  "
                  f"(median |Δ| after centring: {best_err:.3f} mm, "
                  f"rejected sign: {other_err:.3f} mm)")
        return best_sign * res[xml_col]

    # `rad` needs no sign resolution: both sides measure outward from the sample,
    # so the radial direction is fixed by construction, not by a fold hypothesis.
    # 800.0 is cfg.dist_det, the reference radius the C++ voxelXXM is measured from.
    res["rad_x"]   = res["y_mm"] - grid.cfg.dist_det
    res["trans_x"] = signed_axis("z_mm", "trans_c", "transverse")
    res["strip_x"] = signed_axis("x_mm", "strip_c", "strip")

    # The tilt test of section 2, taken here because it must precede the fit
    # below: each grid's wire direction against its OWN radial axis. A rotation
    # applied to one of the two clouds would change any cross-grid angle, so
    # that measurement has to happen before the alignment, not after it.
    wire_dir = {"cpp": _wire_direction_deg(res, ["rad_c", "trans_c"]),
                "xml": _wire_direction_deg(res, ["rad_x", "trans_x"])}
    if verbose:
        print(f"wire direction from the radial axis (before any alignment): "
              f"C++ {wire_dir['cpp'][0]:.4f} deg, XML {wire_dir['xml'][0]:.4f} deg, "
              f"difference {wire_dir['cpp'][0] - wire_dir['xml'][0]:.4f} deg")

    # One rigid Kabsch fit over the whole segment resolves the remaining
    # placement freedom (the XML local origin is displaced, and its wire
    # direction is 9.13 deg against the C++ 9.785 deg). Rotation + translation
    # only: every distance inside either grid is preserved.
    A = res[["rad_c", "trans_c", "strip_c"]].to_numpy()
    B = res[["rad_x", "trans_x", "strip_x"]].to_numpy()
    R, t, _ = kabsch(A, B)
    A_aligned = (R @ A.T).T + t

    rot_deg = float(np.degrees(np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1))))
    if verbose:
        print(f"rigid alignment: rotation {rot_deg:.4f} deg, "
              f"translation {np.linalg.norm(t):.3f} mm")

    res["rad_c"], res["trans_c"], res["strip_c"] = (
        A_aligned[:, 0], A_aligned[:, 1], A_aligned[:, 2])

    res["d_rad"]   = res["rad_x"]   - res["rad_c"]
    res["d_trans"] = res["trans_x"] - res["trans_c"]
    res["d_strip"] = res["strip_x"] - res["strip_c"]
    res["d"] = np.sqrt(res["d_rad"] ** 2 + res["d_trans"] ** 2 + res["d_strip"] ** 2)

    cols = ["S", "a", "e", "strip", "wire", "counter",
            "rad_c", "trans_c", "strip_c", "rad_x", "trans_x", "strip_x",
            "d_rad", "d_trans", "d_strip", "d"]
    out = res[cols].copy()
    out.attrs["align"] = {"R": R, "t": t, "rot_deg": rot_deg,
                          "t_norm": float(np.linalg.norm(t)),
                          "signs": signs}
    out.attrs["wire_dir"] = wire_dir
    return out


def _wire_direction_deg(res: pd.DataFrame, cols: list[str]) -> tuple[float, float]:
    """
    Mean and std of the angle the wire step makes with the radial axis, in the
    (radial, transverse) plane, over all strips of counter 1.

    `cols` selects which grid to measure: ["rad_c", "trans_c"] for the C++ side,
    ["rad_x", "trans_x"] for the XML side.  Each grid is measured against its
    OWN radial axis, so the result says nothing about how the two are placed
    relative to each other and needs no alignment between them.  That is what
    makes it a usable test of the segment tilt, unlike the cross-grid angle in
    lattice_steps().

    Must be called on the coordinates BEFORE local_residuals() overwrites the
    C++ columns with their aligned values.
    """
    sub  = res.loc[res["counter"] == 1].sort_values(["strip", "wire"])
    d    = np.diff(sub[cols].to_numpy(), axis=0)
    # Only a step to the next wire of the SAME strip is a wire step; rows where
    # the strip index changes are differences across a strip boundary.
    keep = ((np.diff(sub["strip"].to_numpy()) == 0)
            & (np.diff(sub["wire"].to_numpy()) == 1))
    ang  = np.degrees(np.arctan2(d[keep, 1], d[keep, 0]))
    return float(ang.mean()), float(ang.std())


def lattice_steps(res: pd.DataFrame) -> pd.DataFrame:
    """
    Compare the two grids step by step instead of as two whole clouds.

    For each voxel of counter 1, the step to the next strip (at fixed wire) and
    to the next wire (at fixed strip) is taken on both sides.

    What survives a rigid motion, and what does not
    -----------------------------------------------
    A step LENGTH is a distance inside one grid, so `len_cpp`, `len_xml` and
    `ratio` are invariant: they are the same whether or not local_residuals()
    aligned the two grids first.  That is what makes the ratios a fit-free
    measure of size.

    `angle_deg` is NOT invariant.  It is the angle between a C++ vector and an
    XML vector, and rotating one of the two clouds changes it — measured on
    this repository's data it is 1.86 deg on unaligned input and 1.73 deg after
    the Kabsch fit.  Since `res` normally comes from local_residuals(), which
    aligns the C++ side, `angle_deg` is an angle in the ALIGNED frame.  For a
    direction comparison that needs no alignment, use `res.attrs['wire_dir']`,
    which measures each grid against its own radial axis.

    Note also that the wire step has a large component along the strip axis
    (voxelZZM grows with the wire index), so `angle_deg` for wire steps is
    dominated by the strip-layout difference, not by the segment tilt.

    Returns a DataFrame with one row per step:
      kind ('strip'|'wire'), strip, wire, len_cpp, len_xml, ratio, angle_deg
    """
    C = ["rad_c", "trans_c", "strip_c"]
    X = ["rad_x", "trans_x", "strip_x"]
    sub = res[res["counter"] == 1]

    rows = []
    for kind, along, fixed in [("strip", "strip", "wire"), ("wire", "wire", "strip")]:
        for fixed_val, blk in sub.groupby(fixed):
            blk = blk.sort_values(along)
            if len(blk) < 2:
                continue
            # Only consecutive indices form a lattice step. A missing strip or
            # wire would otherwise be differenced across the gap and counted as
            # one step of double the true length.
            idx = blk[along].to_numpy()
            adjacent = np.diff(idx) == 1
            if not adjacent.any():
                continue
            dc = np.diff(blk[C].to_numpy(), axis=0)[adjacent]
            dx = np.diff(blk[X].to_numpy(), axis=0)[adjacent]
            lc = np.linalg.norm(dc, axis=1)
            lx = np.linalg.norm(dx, axis=1)
            cos = np.clip((dc * dx).sum(1) / (lc * lx), -1, 1)
            rows.append(pd.DataFrame({
                "kind": kind,
                along: idx[:-1][adjacent],
                fixed: fixed_val,
                "len_cpp": lc, "len_xml": lx,
                "ratio": lx / lc,
                "angle_deg": np.degrees(np.arccos(cos)),
            }))
    return pd.concat(rows, ignore_index=True)
