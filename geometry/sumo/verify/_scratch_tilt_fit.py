"""
_scratch_tilt_fit.py
--------------------
Scratch (throwaway) script for Step 6 Part A: rigorous fit to resolve the
missing azimuthal-tilt rotation's axis, insertion point, sign, and magnitude.
Not part of the permanent tooling -- findings get folded into
sumo_placement.py / DetectorConfig.hh / EndcapDetectorBuilder.cc and written
up in endcap_comparison_notes.md; this file is deleted afterward.

Strategy: per-cassette Kabsch (v1) showed real signal but with several mm of
cassette-to-cassette position noise (the "mean r0/z_center/center_phi per
module" approximation PLAN.md already flags as neglected). This version
POOLS all cassettes of a module into one combined fit by peeling the EXACTLY
KNOWN Rz(phi_k) and Rm_i per voxel first (no fitting involved in the peel --
phi_k and phi_i are deterministic formulas), then mean-centering and fitting
ONCE per module over cass x 512 points. Because every cassette in a module
reuses the IDENTICAL local voxel template (`SumoVoxelGrid` built once per
module type), the peeled+centered LUT cloud is (ideally) the SAME 512 points
repeated `cass` times -- so pooling adds statistical power for the ROTATION
estimate while any per-cassette translation noise only affects each
cassette's own centroid (removed by per-fit mean-centering done inside
_kabsch), not the rotation.

Math
~~~~
Current C++:  R_cass_current_k = Rz(phi_k) * Ry(T) * Rz(-90deg)   (no azim term)
True (XML):   R_true_k         = Rz(phi_k) * R_true_local         (R_true_local unknown,
                                                                     phi_k-independent)

Peel the OUTER Rz(phi_k) and Rm_i (both exactly known) from every voxel of
every cassette of module N, then mean-center per cassette (removes
translation) and pool:

    peeled_LUT(k,voxel)  - mean_k  =  Ry(T) * Rz(-90deg) * (v_local - v_local_mean)
    peeled_XML(k,voxel)  - mean_k  =  R_true_local       * (v_local - v_local_mean)

A SINGLE pooled Kabsch fit (no further translation needed -- already
mean-removed per cassette) recovers:

    R_pool(N) = R_true_local * (Ry(T) * Rz(-90deg))^-1 = R_true_local * Rz(90deg) * Ry(-T)

Two candidate insertion points for a new Rx(azim) term predict different
R_pool behaviour:

  Variant B:  R_true_local = Rx(azim) * Ry(T) * Rz(-90deg)
              => R_pool = Rx(azim)                      (axis (1,0,0), T-independent)

  Variant A:  R_true_local = Ry(T) * Rx(azim) * Rz(-90deg)
              => R_pool = Ry(T) * Rx(azim) * Ry(-T)      (axis = Ry(T)@(1,0,0), T-dependent)

These are empirically distinguishable: whichever leaves a STABLE axis close
to a fixed direction across all 5 modules (very different T: 3.5..32.5deg)
is the right insertion point.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

_VERIFY_DIR = Path(__file__).resolve().parent
_EXTRACT_DIR = _VERIFY_DIR.parent / "extract"
_SURFACE_DIR = _VERIFY_DIR.parent.parent / "surface"
for p in (_VERIFY_DIR, _EXTRACT_DIR, _SURFACE_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from sumo_xml import SumoXML  # noqa: E402
from sumo_placement import phi_angles  # noqa: E402
from sumo_lookup import load_lookup  # noqa: E402
from sumo_compare import world_residuals, DEFAULT_XML_PATH  # noqa: E402
from grid_compare import _kabsch  # noqa: E402

pd.set_option("display.width", 160)
pd.set_option("display.max_columns", 20)

MODULES = {
    # N: (cassettes, center_phi_deg, cassette_pitch_deg, strip_tilt_deg)
    1: (2, 164.129, 4.8846, 3.5386),
    2: (3, 166.787, 3.5430, 10.5072),
    3: (4, 167.999, 2.7397, 17.7756),
    4: (6, 168.829, 1.8637, 25.1142),
    5: (8, 169.396, 1.4162, 32.5028),
}


def Rx(deg):
    r = np.radians(deg)
    c, s = np.cos(r), np.sin(r)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def Ry(deg):
    r = np.radians(deg)
    c, s = np.cos(r), np.sin(r)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def Rz(deg):
    r = np.radians(deg)
    c, s = np.cos(r), np.sin(r)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def phi_k_for(N: int, k: int) -> float:
    cass, center_phi, pitch, _T = MODULES[N]
    return center_phi + (k - (cass - 1) / 2.0) * pitch


def axis_angle(R: np.ndarray) -> tuple[np.ndarray, float]:
    cos_a = np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0)
    angle = np.degrees(np.arccos(cos_a))
    if angle < 1e-9:
        return np.array([np.nan, np.nan, np.nan]), 0.0
    skew = (R - R.T) / 2.0
    axis_un = np.array([skew[2, 1], skew[0, 2], skew[1, 0]])
    norm = np.linalg.norm(axis_un)
    if norm < 1e-9:
        w, v = np.linalg.eig(R)
        idx = np.argmin(np.abs(w - 1.0))
        axis = np.real(v[:, idx])
        axis /= np.linalg.norm(axis)
        return axis, angle
    axis = axis_un / norm
    return axis, angle


def signed_angle_about_x(axis: np.ndarray, angle_deg: float) -> float:
    """Fold an (axis,angle) pair onto a signed rotation about +x: if axis
    points toward -x, flip both axis and angle sign so all results are
    comparable as 'rotation about +x-ish direction'."""
    return angle_deg if axis[0] >= 0 else -angle_deg


def main():
    print("Loading LUT + XML ...")
    lut = load_lookup()
    xml = SumoXML(DEFAULT_XML_PATH)

    per_module_rows = []
    for endcap in ("forward", "rear"):
        res = world_residuals(lut, xml, endcap=endcap)
        print(f"\n[{endcap}] matched rows: {len(res)}; sectors present: {sorted(res['sector'].unique())}")

        for N, g_mod in res.groupby("module"):
            _cass, _center_phi, _pitch, T = MODULES[int(N)]
            peeled_lut_parts = []
            peeled_xml_parts = []

            for k, g in g_mod.groupby("cassette"):
                sector = int(g["sector"].iloc[0])
                phi_i = float(phi_angles()[sector - 1])
                phi_k = phi_k_for(int(N), int(k))

                A = g[["x_lut", "y_lut", "z_lut"]].to_numpy()
                B = g[["x_xml", "y_xml", "z_xml"]].to_numpy()

                # Peel the exactly-known Rm_i then Rz(phi_k): v' = Rz(-phi_k) @ Rm_i^-1 @ v_world
                # Rm_i = Rz(-phi_i)  =>  Rm_i^-1 = Rz(phi_i)
                peel = Rz(-phi_k) @ Rz(phi_i)
                A_peeled = (peel @ A.T).T
                B_peeled = (peel @ B.T).T

                # Mean-center per cassette (removes translation noise per cassette).
                A_peeled = A_peeled - A_peeled.mean(axis=0)
                B_peeled = B_peeled - B_peeled.mean(axis=0)

                peeled_lut_parts.append(A_peeled)
                peeled_xml_parts.append(B_peeled)

            A_pool = np.concatenate(peeled_lut_parts, axis=0)
            B_pool = np.concatenate(peeled_xml_parts, axis=0)

            R_pool, t_pool, resid_after = _kabsch(A_pool, B_pool)
            axis, angle = axis_angle(R_pool)
            signed = signed_angle_about_x(axis, angle)

            # Variant A check: further un-conjugate by Ry(T) (R_A = Ry(-T) @ R_pool @ Ry(T))
            R_A = Ry(-T) @ R_pool @ Ry(T)
            axis_A, angle_A = axis_angle(R_A)
            signed_A = signed_angle_about_x(axis_A, angle_A)

            per_module_rows.append({
                "endcap": endcap, "module": int(N), "T_deg": T, "n_pooled_pts": len(A_pool),
                "pool_angle_deg": angle, "pool_signed_about_x_deg": signed,
                "pool_axis_x": axis[0], "pool_axis_y": axis[1], "pool_axis_z": axis[2],
                "variantA_angle_deg": angle_A, "variantA_signed_about_x_deg": signed_A,
                "variantA_axis_x": axis_A[0], "variantA_axis_y": axis_A[1], "variantA_axis_z": axis_A[2],
                "|t_pool|_mm": float(np.linalg.norm(t_pool)),
                "median_resid_after_mm": float(np.median(resid_after)),
                "p95_resid_after_mm": float(np.quantile(resid_after, 0.95)),
                "max_resid_after_mm": float(np.max(resid_after)),
            })

    df = pd.DataFrame(per_module_rows)
    print("\n" + "=" * 130)
    print("Pooled per-module fit (Variant B = R_pool itself; Variant A = R_pool further un-conjugated by Ry(T))")
    print("=" * 130)
    print(df.to_string(index=False))

    print("\n" + "=" * 130)
    print("Verdict")
    print("=" * 130)
    fwd = df[df["endcap"] == "forward"]
    print("\nVariant B axis (pool_axis_x,y,z) -- should be ~constant across modules if right insertion point:")
    print(fwd[["module", "T_deg", "pool_signed_about_x_deg", "pool_axis_x", "pool_axis_y", "pool_axis_z"]].to_string(index=False))
    print("\nVariant A axis (variantA_axis_x,y,z) -- should be ~constant across modules if right insertion point:")
    print(fwd[["module", "T_deg", "variantA_signed_about_x_deg", "variantA_axis_x", "variantA_axis_y", "variantA_axis_z"]].to_string(index=False))
    print(f"\nPost-fit residual (pooled, per module): median range "
          f"{fwd['median_resid_after_mm'].min():.4f}-{fwd['median_resid_after_mm'].max():.4f} mm, "
          f"max range {fwd['max_resid_after_mm'].min():.4f}-{fwd['max_resid_after_mm'].max():.4f} mm")

    df.to_csv(_VERIFY_DIR / "_scratch_tilt_fit_results.csv", index=False)
    print(f"\nWrote {_VERIFY_DIR / '_scratch_tilt_fit_results.csv'}")


if __name__ == "__main__":
    main()
