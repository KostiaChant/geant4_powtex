"""
sumo_placement.py
-----------------
World-frame transform and parametric placement extraction for the SUMO endcap
detectors.

Background
~~~~~~~~~~
``SumoXML.locations`` (from ``sumo_xml.py``) gives voxel centres in the
cassette-local frame of one phi sector (phi copy 0).  This frame is the SUMO{N}
component frame *before* the azimuthal phi rotation and *before* the SUMO{N}rot
rotation chain are applied.

Rotation chain derived from POWTEXsumo.xml (beam = z, up = y):

  SUMO{N}rot type:
      Ry(+90°) then Rx(-90°)   →   R_SUMOROT = Ry(90°) @ Rx(-90°)

  After R_SUMOROT:
      local  x-axis  →  world  -z  (cassette depth ≈ 870–1110 mm from origin)
      local  y-axis  →  world  -x
      local  z-axis  →  world  +y

  Phi sweep (inside SUMO{N}, about its local x-axis = world -z):
      24 copies, phi_i = -60 + i·12  deg  for i = 0..23
      world rotation  =  Rz(-phi_i)

  Forward endcap (C0):  no extra rotation
  Backward endcap (C1): additional Ry(180°)

Full world transform for phi copy i:
    v_world = R_SUMOROT @ Rx(phi_i) @ v_local                     (forward)
    v_world = Ry(180°) @ R_SUMOROT @ Rx(phi_i) @ v_local          (backward)

where Rx(phi_i) is rotation about the cassette-local x-axis (the SUMO{N} frame's
x-axis).  After R_SUMOROT this axis maps to world -z, so the phi copies form a
ring around the beam (z) axis — each step of 12° in phi_i corresponds to a 12°
clockwise step (when viewed from +z) in world azimuth.

Notes on matrix ordering convention:
    v_world = M @ v means M acts on column vectors (right-multiply for "apply first").
    The phi rotation Rz(-phi_i) acts FIRST on the local position (in the
    SUMO1rot = world frame), then R_SUMOROT re-orients the whole assembly.

Public API
~~~~~~~~~~
    R_x, R_y, R_z            – 3×3 rotation matrices [deg]
    R_SUMOROT                 – the SUMO{N}rot orientation matrix (same for all N)
    phi_angles()              – ndarray of 24 phi angles in degrees
    to_world(df, endcap)      – transform local DataFrame to world coords
    extract_module_params(df, N, params_json) – per-module placement dict
    extract_endcap_params(xml_path, params_json) – full endcap parameter set
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Rotation helpers (degrees)
# ---------------------------------------------------------------------------

def R_x(deg: float) -> np.ndarray:
    """3×3 rotation matrix about the world x-axis."""
    r = math.radians(deg)
    c, s = math.cos(r), math.sin(r)
    return np.array([[1, 0, 0],
                     [0, c, -s],
                     [0, s,  c]])


def R_y(deg: float) -> np.ndarray:
    """3×3 rotation matrix about the world y-axis."""
    r = math.radians(deg)
    c, s = math.cos(r), math.sin(r)
    return np.array([[ c, 0, s],
                     [ 0, 1, 0],
                     [-s, 0, c]])


def R_z(deg: float) -> np.ndarray:
    """3×3 rotation matrix about the world z-axis."""
    r = math.radians(deg)
    c, s = math.cos(r), math.sin(r)
    return np.array([[c, -s, 0],
                     [s,  c, 0],
                     [0,  0, 1]])


# R_SUMOROT: Mantid 'SUMO{N}rot' type — inner Rx(-90°) then outer Ry(+90°)
# Resulting matrix maps: local-x → world(-z), local-y → world(-x), local-z → world(+y)
R_SUMOROT: np.ndarray = R_y(90.0) @ R_x(-90.0)

# Rear (backward) endcap flips about world y-axis
R_REAR: np.ndarray = R_y(180.0)


def phi_angles() -> np.ndarray:
    """
    24 azimuthal phi rotation angles (degrees) from the XML:

        <locations n-elements="24" rot="-60" rot-end="216" axis-x="1.0"/>

    Linear spacing: phi_i = -60 + i·12  for i = 0..23.
    The rotation axis (SUMO{N} local x-axis) maps to world (-z), so the
    world rotation for phi copy i is Rz(-phi_i).
    """
    return np.linspace(-60.0, 216.0, 24)


N_PHI: int = 24
PHI_STEP_DEG: float = 12.0   # (216 - (-60)) / 23 = 12.0°
PHI_START_DEG: float = -60.0


# ---------------------------------------------------------------------------
# Coordinate transforms
# ---------------------------------------------------------------------------

def _apply_rotation(R: np.ndarray, df: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of *df* with x_mm/y_mm/z_mm replaced by R @ v."""
    xyz = df[["x_mm", "y_mm", "z_mm"]].to_numpy()  # (N, 3)
    xyz_rot = (R @ xyz.T).T                          # (N, 3)
    out = df.copy()
    out["x_mm"] = xyz_rot[:, 0]
    out["y_mm"] = xyz_rot[:, 1]
    out["z_mm"] = xyz_rot[:, 2]
    return out


def to_phi0_world(df_local: pd.DataFrame) -> pd.DataFrame:
    """
    Apply R_SUMOROT to cassette-local positions.

    Returns a DataFrame with the same index/columns as *df_local* but with
    x_mm, y_mm, z_mm now in the 'phi=0 world frame': the world frame for the
    reference phi sector (before any azimuthal phi rotation).

    Forward endcap result: z_mm > 0  (≈ +870 mm, sample at origin).
    """
    return _apply_rotation(R_SUMOROT, df_local)


def to_world(
    df_local: pd.DataFrame,
    endcap: str = "forward",
    phi_idx: int | None = None,
) -> pd.DataFrame:
    """
    Transform cassette-local voxel positions to world coordinates.

    Parameters
    ----------
    df_local : DataFrame
        Positions in the cassette-local (SUMO{N}) frame, as returned by
        ``SumoXML.locations`` (columns N, S, a, e, x_mm, y_mm, z_mm).
    endcap : {'forward', 'backward'}
        Which endcap.  'backward' applies an additional Ry(180°).
    phi_idx : int or None
        If given (0–23), apply Rz(-phi_angles()[phi_idx]) to generate the
        world positions for that specific phi sector.  If None the phi=0
        reference-sector positions are returned (useful for parametric
        analysis).

    Returns
    -------
    DataFrame with columns [N, S, a, e, phi_idx, x_mm, y_mm, z_mm].
    """
    phis = phi_angles()
    phi_range = range(N_PHI) if phi_idx is None else [phi_idx]

    rows = []
    for i in phi_range:
        # Phi rotation is about the SUMO{N} local x-axis (axis-x=1.0 in XML).
        # In the cassette-local frame this is simply Rx(phi_i), applied BEFORE
        # R_SUMOROT maps the frame to world:
        #   v_world = R_SUMOROT @ Rx(phi_i) @ v_local
        rotated  = _apply_rotation(R_x(phis[i]), df_local)   # phi in local frame
        in_world = _apply_rotation(R_SUMOROT, rotated)       # to world frame
        if endcap == "backward":
            in_world = _apply_rotation(R_REAR, in_world)
        in_world = in_world.copy()
        in_world["phi_idx"] = i
        rows.append(in_world)

    result = pd.concat(rows, ignore_index=True)
    # reorder columns
    cols = ["N", "S", "a", "e", "phi_idx", "x_mm", "y_mm", "z_mm"]
    extra = [c for c in result.columns if c not in cols]
    return result[cols + extra]


# ---------------------------------------------------------------------------
# Parametric extraction
# ---------------------------------------------------------------------------

def _cassette_centroids(
    df_local: pd.DataFrame, N: int, cassettes: int
) -> list[np.ndarray]:
    """
    Return list of cassette centroid positions [mm] in the phi=0 world frame
    for SUMO module type N.

    Cassette k occupies e-planes {2k, 2k+1}.
    """
    df_n = df_local[df_local["N"] == N]
    df_world0 = to_phi0_world(df_n)

    centroids = []
    for k in range(cassettes):
        mask = df_world0["e"].isin([2 * k, 2 * k + 1])
        centroid = df_world0.loc[mask, ["x_mm", "y_mm", "z_mm"]].mean().to_numpy()
        centroids.append(centroid)
    return centroids


def extract_module_params(
    df_local: pd.DataFrame,
    N: int,
    cassettes_per_module: int,
) -> dict:
    """
    Extract placement parameters for SUMO module type N from cassette centroids.

    Returns a dict with:
        cassettes           int    cassettes per module
        z_near_mm           float  z of the near face (closest strip, S=0)
        z_far_mm            float  z of the far face  (S=15)
        z_center_mm         float  mean z of all voxels in the module (phi=0)
        radial_inner_mm     float  min sqrt(x²+y²) in phi=0 world frame
        radial_outer_mm     float  max sqrt(x²+y²) in phi=0 world frame
        cassette_centroids_phi0_mm  list of [x,y,z] per cassette (phi=0 frame)
        cassette_radii_mm   list of float  radial distance per cassette centroid
        cassette_z_mm       list of float  z-position per cassette centroid
        cassette_phis_deg   list of float  azimuthal phi of each centroid (x-y plane)
        cassette_pitch_deg  float  mean angular pitch between adjacent cassettes
        cassette_tilt_deg   float  mean tilt of cassette radial axis w.r.t. phi=0 radial
    """
    df_n = df_local[df_local["N"] == N]
    df_w0 = to_phi0_world(df_n)

    xyz = df_w0[["x_mm", "y_mm", "z_mm"]].to_numpy()
    r   = np.sqrt(xyz[:, 0]**2 + xyz[:, 1]**2)   # radial from beam z-axis

    centroids = _cassette_centroids(df_local, N, cassettes_per_module)
    c_xyz  = np.array(centroids)                          # (K, 3)
    c_r    = np.sqrt(c_xyz[:, 0]**2 + c_xyz[:, 1]**2)
    c_phi  = np.degrees(np.arctan2(c_xyz[:, 1], c_xyz[:, 0]))

    # Inter-cassette angular pitch in the azimuthal (x-y) plane
    if cassettes_per_module > 1:
        # Differences between adjacent cassettes
        dphi = np.diff(c_phi)
        # Wrap to [-180, 180] in case centroids straddle 0° boundary
        dphi = (dphi + 180) % 360 - 180
        cassette_pitch_deg = float(np.mean(np.abs(dphi)))
    else:
        cassette_pitch_deg = 0.0

    # Cassette tilt: angle between cassette-to-centroid radial vector and
    # the pure radial direction (no tilt = 0°).
    # Here we define tilt as the departure of the z-axis of the cassette
    # from the beam z-axis — i.e., how much the strip direction tilts in z vs r.
    # Estimated as atan2(dz, dr) between near (S=0) and far (S=15) strip planes.
    df_s0  = df_w0[df_w0["S"] == 0]
    df_s15 = df_w0[df_w0["S"] == 15]
    z0  = df_s0["z_mm"].mean()
    z15 = df_s15["z_mm"].mean()
    r0  = np.sqrt(df_s0["x_mm"]**2 + df_s0["y_mm"]**2).mean()
    r15 = np.sqrt(df_s15["x_mm"]**2 + df_s15["y_mm"]**2).mean()
    dz  = z15 - z0
    dr  = r15 - r0
    # Tilt = angle between the strip-pitch direction and the beam z-axis
    strip_dir_tilt_deg = float(np.degrees(np.arctan2(dr, dz)))

    return {
        "cassettes":                    cassettes_per_module,
        "z_near_mm":                    float(df_w0[df_w0["S"] == 0]["z_mm"].mean()),
        "z_far_mm":                     float(df_w0[df_w0["S"] == 15]["z_mm"].mean()),
        "z_center_mm":                  float(xyz[:, 2].mean()),
        "radial_inner_mm":              float(r.min()),
        "radial_outer_mm":              float(r.max()),
        "cassette_centroids_phi0_mm":   c_xyz.tolist(),
        "cassette_radii_mm":            c_r.tolist(),
        "cassette_z_mm":                c_xyz[:, 2].tolist(),
        "cassette_phis_deg":            c_phi.tolist(),
        "cassette_pitch_deg":           cassette_pitch_deg,
        "strip_dir_tilt_deg":           strip_dir_tilt_deg,
    }


def extract_endcap_params(
    xml_path: str | Path,
    params_json_path: str | Path,
) -> dict:
    """
    Build the full endcap parameter set from the XML and Step-1 JSON.

    Returns a dict suitable for writing to ``endcap_placement.json``.
    """
    # Lazy import so the module can be imported without triggering the full parse
    from sumo_xml import SumoXML

    with open(params_json_path) as f:
        step1 = json.load(f)

    print(f"Parsing {xml_path} …")
    xml = SumoXML(xml_path)
    print("Validating voxel counts …")
    xml.validate_counts()

    df = xml.locations   # columns: N, S, a, e, x_mm, y_mm, z_mm

    # Resolve rotation chain
    rot_matrix_list = R_SUMOROT.tolist()

    # Forward and backward endcap z-extents
    df_all_w0 = to_phi0_world(df)
    z_all = df_all_w0["z_mm"].to_numpy()
    z_forward_near  = float(z_all[df["S"] == 0].mean())   # S=0 = near face
    z_forward_far   = float(z_all[df["S"] == 15].mean())  # S=15 = far face
    z_forward_center = float(z_all.mean())

    # Phi world start angles: after R_SUMOROT the "phi=0 sector" (phi_i=-60°)
    # sits at a certain world azimuthal angle. We track the centroid of N=1 as reference.
    df_sumo1_w = to_world(df[df["N"] == 1], endcap="forward", phi_idx=0)
    c1_xyz = df_sumo1_w[["x_mm", "y_mm"]].mean().to_numpy()
    phi_world_sector0_deg = float(np.degrees(np.arctan2(c1_xyz[1], c1_xyz[0])))

    # Per-module parameters
    module_params = {}
    for N, cassettes in CASSETTES_PER_MODULE.items():
        key = f"SUMO{N}"
        mp = extract_module_params(df, N, cassettes)
        # Annotate with Step-1 cassette dimensions
        mp["strip_step_mm"]   = step1[key]["strip_step_mm"]
        mp["wire_step_mm"]    = step1[key]["wire_step_mm"]
        mp["side_step_mm"]    = step1[key]["side_step_mm"]
        mp["Alz_s_mm"]        = step1[key]["Alz_s_mm"]
        mp["Alx1_s_mm"]       = step1[key]["Alx1_s_mm"]
        mp["Alx2_s_mm"]       = step1[key]["Alx2_s_mm"]
        mp["Aly1_s_mm"]       = step1[key]["Aly1_s_mm"]
        mp["Aly2_s_mm"]       = step1[key]["Aly2_s_mm"]
        module_params[key] = mp

    return {
        "_provenance": {
            "source_xml":       str(xml_path),
            "source_json":      str(params_json_path),
            "units":            "mm (×1000 from metres in XML)",
            "coordinate_frame": "Mantid IDF: beam=z, up=y, right-handed",
            "R_SUMOROT":        rot_matrix_list,
            "R_SUMOROT_note": (
                "Ry(+90°) @ Rx(-90°) — maps local-x → world(-z), "
                "local-y → world(-x), local-z → world(+y)"
            ),
        },
        "phi": {
            "n":              N_PHI,
            "step_deg":       PHI_STEP_DEG,
            "start_rot_deg":  PHI_START_DEG,
            "end_rot_deg":    216.0,
            "axis_local":     "SUMO{N} x-axis = world -z after R_SUMOROT (beam backward)",
            "world_rotation": "R_SUMOROT @ Rx(phi_i) @ v_local, phi_i = -60 + i*12 deg",
            "phi_world_sector0_deg": phi_world_sector0_deg,
        },
        "endcap": {
            "forward": {
                "name":         "forwardSumo",
                "idlist_tag":   "C0",
                "extra_rotation": "none",
                "z_near_mm":   z_forward_near,
                "z_far_mm":    z_forward_far,
                "z_center_mm": z_forward_center,
            },
            "backward": {
                "name":         "backwardSumo",
                "idlist_tag":   "C1",
                "extra_rotation": "Ry(180°) — 180° rotation about world y-axis",
                "z_near_mm":   -z_forward_near,
                "z_far_mm":    -z_forward_far,
                "z_center_mm": -z_forward_center,
            },
        },
        **module_params,
    }


# ---------------------------------------------------------------------------
# Self-test / __main__
# ---------------------------------------------------------------------------

CASSETTES_PER_MODULE: dict[int, int] = {1: 2, 2: 3, 3: 4, 4: 6, 5: 8}

def _self_test(xml_path: Path, params_json_path: Path) -> None:
    from sumo_xml import SumoXML, EXPECTED_COUNTS

    print("=" * 60)
    print("sumo_placement.py — self test")
    print("=" * 60)

    # ── Rotation matrix sanity ──────────────────────────────────────────
    print("\n[1] Rotation matrix R_SUMOROT:")
    print(f"    Ry(90) @ Rx(-90) =\n{np.round(R_SUMOROT, 6)}")
    # Expected: [[0,-1,0],[0,0,1],[-1,0,0]]
    expected_R = np.array([[0., -1., 0.], [0., 0., 1.], [-1., 0., 0.]])
    assert np.allclose(R_SUMOROT, expected_R, atol=1e-10), "R_SUMOROT mismatch"
    print("    ✓ matches [[0,-1,0],[0,0,1],[-1,0,0]]")

    # local-x → world(-z)
    e_x = np.array([1., 0., 0.])
    assert np.allclose(R_SUMOROT @ e_x, [0., 0., -1.], atol=1e-10), \
        "local-x should map to world(-z)"
    print("    ✓ local-x → world -z  (forward endcap at +z)")

    # ── Phi angles ─────────────────────────────────────────────────────
    phis = phi_angles()
    assert len(phis) == 24, f"Expected 24 phi angles, got {len(phis)}"
    assert abs(phis[0]  - (-60.0)) < 1e-9
    assert abs(phis[-1] - 216.0)   < 1e-9
    assert abs(np.diff(phis).mean() - 12.0) < 1e-6, "Phi step should be 12°"
    print(f"\n[2] Phi angles: 24 copies, step={np.diff(phis).mean():.3f}° ✓")
    print(f"    Range: {phis[0]:.1f}° to {phis[-1]:.1f}°")

    # ── Parse XML ──────────────────────────────────────────────────────
    print(f"\n[3] Parsing {xml_path.name} …")
    xml = SumoXML(xml_path)
    ok = xml.validate_counts()
    assert ok, "Voxel count validation failed"
    df = xml.locations

    # ── Forward endcap: z > 0 ─────────────────────────────────────────
    print("\n[4] Forward endcap: checking z > 0 …")
    df_w0 = to_phi0_world(df)
    z_mean = df_w0["z_mm"].mean()
    assert z_mean > 0, f"Forward endcap z_mean={z_mean:.1f} should be >0"
    print(f"    mean z (all voxels, phi=0 sector) = {z_mean:.1f} mm ✓")

    # ── Backward endcap: z < 0 ────────────────────────────────────────
    print("\n[5] Backward endcap: checking z < 0 …")
    df_bw = to_world(df, endcap="backward", phi_idx=0)
    z_bw = df_bw["z_mm"].mean()
    assert z_bw < 0, f"Backward endcap z={z_bw:.1f} should be <0"
    print(f"    mean z (backward, phi_idx=0) = {z_bw:.1f} mm ✓")

    # ── Forward z = -backward z (same magnitude) ─────────────────────
    df_fw = to_world(df, endcap="forward", phi_idx=0)
    assert abs(df_fw["z_mm"].mean() + z_bw) < 5.0, \
        "Forward and backward z should be equal-and-opposite (within 5 mm)"
    print(f"    ✓ forward z ≈ +{df_fw['z_mm'].mean():.1f} mm, backward z ≈ {z_bw:.1f} mm")

    # ── Radial ordering SUMO1 < SUMO2 < … < SUMO5 ───────────────────
    print("\n[6] Radial ordering (SUMO1 innermost → SUMO5 outermost) …")
    radii = {}
    for N in [1, 2, 3, 4, 5]:
        df_n = df_w0[df["N"] == N]
        r = np.sqrt(df_n["x_mm"]**2 + df_n["y_mm"]**2)
        radii[N] = float(r.mean())
        print(f"    SUMO{N}: mean radial distance = {radii[N]:.1f} mm")
    for N in [1, 2, 3, 4]:
        assert radii[N] < radii[N + 1], \
            f"SUMO{N} ({radii[N]:.1f}) should be < SUMO{N+1} ({radii[N+1]:.1f})"
    print("    ✓ radii in order SUMO1 < … < SUMO5")

    # ── Full ring: 24 copies have correct phi spacing ─────────────────
    print("\n[7] Full ring phi spacing …")
    df_ring = to_world(df[df["N"] == 1], endcap="forward")
    phis_out = sorted(df_ring.groupby("phi_idx")["x_mm"].mean().index)
    assert len(phis_out) == 24, f"Expected 24 phi sectors, got {len(phis_out)}"
    # Check sector centroids are arranged in a ring at consistent radius
    centroids_xy = (
        df_ring.groupby("phi_idx")[["x_mm", "y_mm"]].mean().to_numpy()
    )
    ring_radii = np.sqrt(centroids_xy[:, 0]**2 + centroids_xy[:, 1]**2)
    r_cv = ring_radii.std() / ring_radii.mean()
    assert r_cv < 0.01, f"Ring radii should be nearly constant (cv={r_cv:.4f})"
    print(f"    ✓ 24 sectors, ring radius = {ring_radii.mean():.1f} ± {ring_radii.std():.2f} mm")

    print("\n[8] Per-module z and radial extent (phi=0 sector):")
    print(f"    {'Module':<8} {'cassettes':>10} {'z_near':>8} {'z_far':>8} {'r_inner':>9} {'r_outer':>9}")
    for N, cassettes in CASSETTES_PER_MODULE.items():
        mp = extract_module_params(df, N, cassettes)
        print(f"    SUMO{N}    {cassettes:>10}   "
              f"{mp['z_near_mm']:>7.1f}  {mp['z_far_mm']:>7.1f}  "
              f"{mp['radial_inner_mm']:>8.1f}  {mp['radial_outer_mm']:>8.1f}")

    print("\n✅ All self-tests passed.")


if __name__ == "__main__":
    # This file was archived one level deeper, into extract/legacy/, when extract/
    # was reworked (see ../endcap_geometry.md and legacy/README.md). POWTEXsumo.xml
    # and sumo_xml.py live in extract/; sumo_cassette_params.json moved here with us.
    _dir = Path(__file__).parent
    import sys
    sys.path.insert(0, str(_dir.parent))
    _self_test(
        xml_path       = _dir.parent / "POWTEXsumo.xml",
        params_json_path = _dir / "sumo_cassette_params.json",
    )

    # Generate endcap_placement.json
    params = extract_endcap_params(
        xml_path       = _dir.parent / "POWTEXsumo.xml",
        params_json_path = _dir / "sumo_cassette_params.json",
    )
    out_path = _dir / "endcap_placement.json"
    with open(out_path, "w") as f:
        json.dump(params, f, indent=2)
    print(f"\nWrote {out_path}")
