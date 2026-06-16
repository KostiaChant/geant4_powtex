"""
_scratch_tilt_fit5.py
----------------------
Clean rewrite with a self-consistency check first (predict_current() must
exactly reproduce the LUT points -- if it doesn't, something about the
phi_k/centroid/Rm formulas is wrong, and nothing downstream can be trusted).

Algebra recap (corrected):
    R_cass_current_k = Rz(phi_k) @ Ry(T) @ Rz(-90deg)
    LUT_point = Rm_i @ (R_cass_current_k @ v_local + centroid_k),  Rm_i = Rz(-phi_i) [@ Ry(180) if rear, OUTERMOST]

Peeling Rm_i^-1 then Rz(-phi_k) from a cassette's points and mean-centering:
    peeled_LUT - mean  =  Ry(T) @ Rz(-90deg) @ (v_local - v_local_mean)
    peeled_XML - mean  =  R_true_local(N)    @ (v_local - v_local_mean)

Kabsch fit peeled_LUT -> peeled_XML gives R_pool with
    R_pool @ Ry(T) @ Rz(-90deg) = R_true_local(N)
    =>  R_true_local(N) = R_pool @ Ry(T) @ Rz(-90deg)
    =>  R_cass_true_k   = Rz(phi_k) @ R_pool @ Ry(T) @ Rz(-90deg)

So the new term R_pool goes OUTSIDE Ry(T) (closer to Rz(phi_k)), not between
Ry(T) and Rz(-90deg) as fit4 mistakenly placed it.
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

MODULES = {
    1: (2, 164.129, 4.8846, 3.5386),
    2: (3, 166.787, 3.5430, 10.5072),
    3: (4, 167.999, 2.7397, 17.7756),
    4: (6, 168.829, 1.8637, 25.1142),
    5: (8, 169.396, 1.4162, 32.5028),
}
R0_Z = {1: (186.149, 986.419), 2: (311.244, 990.207), 3: (445.730, 992.991),
        4: (592.510, 989.649), 5: (758.965, 984.006)}


def Ry(deg):
    r = np.radians(deg); c, s = np.cos(r), np.sin(r)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def Rz(deg):
    r = np.radians(deg); c, s = np.cos(r), np.sin(r)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def axis_angle(R):
    cos_a = np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0)
    angle = np.degrees(np.arccos(cos_a))
    skew = (R - R.T) / 2.0
    axis_un = np.array([skew[2, 1], skew[0, 2], skew[1, 0]])
    norm = np.linalg.norm(axis_un)
    axis = axis_un / norm if norm > 1e-9 else np.array([1., 0., 0.])
    return axis, angle


def rotation_from_axis_angle(axis, angle_deg):
    axis = axis / np.linalg.norm(axis)
    theta = np.radians(angle_deg)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(theta) * K + (1 - np.cos(theta)) * (K @ K)


def phi_k_for(N, k):
    cass, center_phi, pitch, _T = MODULES[N]
    return center_phi + (k - (cass - 1) / 2.0) * pitch


def Rm_for(endcap: str, phi_i: float) -> np.ndarray:
    """Rm_i = Rz(-phi_i), with an OUTER Ry(180) for rear (matches
    EndcapDetectorBuilder.cc: Rm.rotateZ(-phi_i); if(rear) Rm.rotateY(180);
    -- rotateY left-multiplies, so Ry(180) is the OUTERMOST/leftmost factor)."""
    Rm = Rz(-phi_i)
    if endcap == "rear":
        Rm = Ry(180.0) @ Rm
    return Rm


def R_cass_current(N, k):
    _c, _cp, _p, T = MODULES[N]
    return Rz(phi_k_for(N, k)) @ Ry(T) @ Rz(-90.0)


def centroid_current(N, k):
    r0, z_center = R0_Z[N]
    phi_k = phi_k_for(N, k)
    return np.array([r0 * np.cos(np.radians(phi_k)), r0 * np.sin(np.radians(phi_k)), z_center])


def gather_voxel_data(g_mod, endcap):
    """Per matched-voxel arrays: v_local (inverted from LUT via the CURRENT
    model), xml world points, sector, cassette. Also returns the predicted
    LUT points via the *current* model for the self-consistency check."""
    v_locals, xml_pts, lut_pts, sectors, cassettes = [], [], [], [], []
    for (sector, k), g in g_mod.groupby(["sector", "cassette"]):
        phi_i = float(phi_angles()[int(sector) - 1])
        Rm = Rm_for(endcap, phi_i)
        Rm_inv = Rm.T  # orthogonal => inverse = transpose
        Rcc = R_cass_current(int(N := g["module"].iloc[0]), int(k))
        c_cur = centroid_current(int(N), int(k))

        LUT = g[["x_lut", "y_lut", "z_lut"]].to_numpy()
        XML = g[["x_xml", "y_xml", "z_xml"]].to_numpy()

        v_loc = (Rm_inv @ LUT.T).T - c_cur
        v_loc = (np.linalg.inv(Rcc) @ v_loc.T).T

        v_locals.append(v_loc); xml_pts.append(XML); lut_pts.append(LUT)
        sectors.extend([int(sector)] * len(g)); cassettes.extend([int(k)] * len(g))

    return (np.concatenate(v_locals), np.concatenate(xml_pts), np.concatenate(lut_pts),
            np.array(sectors), np.array(cassettes))


def predict(N, v_locals, sectors, cassettes, endcap, R_extra=None):
    """R_cass = Rz(phi_k) @ [R_extra @] Ry(T) @ Rz(-90); R_extra=None reproduces
    the CURRENT (unfixed) model exactly -- used for the self-consistency check."""
    _c, _cp, _p, T = MODULES[N]
    out = np.empty_like(v_locals)
    for k in np.unique(cassettes):
        mask_k = cassettes == k
        base = Rz(phi_k_for(N, int(k))) @ Ry(T) @ Rz(-90.0) if R_extra is None else \
               Rz(phi_k_for(N, int(k))) @ R_extra @ Ry(T) @ Rz(-90.0)
        c_cur = centroid_current(N, int(k))
        for sector in np.unique(sectors[mask_k]):
            mask = mask_k & (sectors == sector)
            phi_i = float(phi_angles()[int(sector) - 1])
            Rm = Rm_for(endcap, phi_i)
            p = (base @ v_locals[mask].T).T + c_cur
            out[mask] = (Rm @ p.T).T
    return out


def main():
    lut = load_lookup()
    xml = SumoXML(DEFAULT_XML_PATH)

    fitted = {}
    print("=" * 110)
    print("Self-consistency check: predict_current() must reproduce LUT points (~0 residual)")
    print("=" * 110)
    for endcap in ("forward", "rear"):
        res = world_residuals(lut, xml, endcap=endcap)
        for N, g_mod in res.groupby("module"):
            v_locals, xml_pts, lut_pts, sectors, cassettes = gather_voxel_data(g_mod, endcap)
            recon_lut = predict(int(N), v_locals, sectors, cassettes, endcap, R_extra=None)
            err = np.max(np.linalg.norm(recon_lut - lut_pts, axis=1))
            print(f"  [{endcap}] module {N}: max |reconstructed_LUT - actual_LUT| = {err:.2e} mm")
            assert err < 1e-6, "self-consistency check FAILED -- formulas are wrong"
    print("Self-consistency check PASSED for all modules/endcaps.\n")

    print("=" * 110)
    print("Stage 1: pooled fit of R_extra(N) [forward endcap only -- physically module-fixed]")
    print("=" * 110)
    res_fwd = world_residuals(lut, xml, endcap="forward")
    rows1 = []
    for N, g_mod in res_fwd.groupby("module"):
        peeled_lut, peeled_xml = [], []
        for k, g in g_mod.groupby("cassette"):
            sector = int(g["sector"].iloc[0])
            phi_i = float(phi_angles()[sector - 1])
            phi_k = phi_k_for(int(N), int(k))
            Rm_inv = Rm_for("forward", phi_i).T
            peel = Rz(-phi_k) @ Rm_inv
            A = (peel @ g[["x_lut", "y_lut", "z_lut"]].to_numpy().T).T
            B = (peel @ g[["x_xml", "y_xml", "z_xml"]].to_numpy().T).T
            A = A - A.mean(axis=0); B = B - B.mean(axis=0)
            peeled_lut.append(A); peeled_xml.append(B)
        A_pool = np.concatenate(peeled_lut, axis=0)
        B_pool = np.concatenate(peeled_xml, axis=0)
        R_pool, _t, resid_after = _kabsch(A_pool, B_pool)
        axis_N, angle_N = axis_angle(R_pool)
        fitted[int(N)] = (axis_N, angle_N, R_pool)
        rows1.append({"module": int(N), "axis_x": axis_N[0], "axis_y": axis_N[1], "axis_z": axis_N[2],
                       "angle_deg": angle_N, "median_resid_after_pool_mm": float(np.median(resid_after)),
                       "max_resid_after_pool_mm": float(np.max(resid_after))})
    print(pd.DataFrame(rows1).to_string(index=False))

    print("\n" + "=" * 110)
    print("Stage 2: end-to-end check, R_extra correctly OUTSIDE Ry(T):  Rz(phi_k) @ R_extra @ Ry(T) @ Rz(-90)")
    print("=" * 110)
    for endcap in ("forward", "rear"):
        res = world_residuals(lut, xml, endcap=endcap)
        rows2 = []
        for N, g_mod in res.groupby("module"):
            axis_N, angle_N, R_pool = fitted[int(N)]
            v_locals, xml_pts, lut_pts, sectors, cassettes = gather_voxel_data(g_mod, endcap)
            pred = predict(int(N), v_locals, sectors, cassettes, endcap, R_extra=R_pool)
            d = np.linalg.norm(pred - xml_pts, axis=1)
            rows2.append({"endcap": endcap, "module": int(N), "angle_deg": angle_N,
                           "median_d": float(np.median(d)), "mean_d": float(np.mean(d)),
                           "p95_d": float(np.quantile(d, 0.95)), "max_d": float(np.max(d))})
        df2 = pd.DataFrame(rows2)
        print(f"\n[{endcap}]")
        print(df2.to_string(index=False))
        print(f"All modules median_d < 2mm: {(df2['median_d'] < 2.0).all()}")


if __name__ == "__main__":
    main()
