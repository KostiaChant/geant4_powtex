"""
_scratch_tilt_fit4.py
----------------------
fit2/fit3 showed: constraining the new term to be a PURE Rx (axis fixed to
(1,0,0) in the post-Rz(-90deg) frame), even letting strip_tilt float, only
reaches ~3.8-7.5mm median residual -- short of the <2mm bar. fit1's pooled
Kabsch (general 3x3 rotation, no axis constraint) reached ~1.2-1.5mm.

This script checks whether embedding that GENERAL rotation directly --
i.e. R_extra(N) = R_pool(N) as a single axis+angle pair (axis itself fitted,
not assumed pure x), inserted at the SAME locked slot
(R_cass = Rz(phi_k) * Ry(T_unchanged) * R_extra(N) * Rz(-90deg)) -- reproduces
the ~1.2-1.5mm median in the full forward-model (not just the peeled/pooled
diagnostic clouds), end to end, exactly as Part C will measure it.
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


def R_cass_current(N, k):
    _c, _cp, _p, T = MODULES[N]
    return Rz(phi_k_for(N, k)) @ Ry(T) @ Rz(-90.0)


def centroid_current(N, k):
    r0, z_center = R0_Z[N]
    phi_k = phi_k_for(N, k)
    return np.array([r0 * np.cos(np.radians(phi_k)), r0 * np.sin(np.radians(phi_k)), z_center])


def main():
    lut = load_lookup()
    xml = SumoXML(DEFAULT_XML_PATH)

    fitted = {}
    for endcap in ("forward", "rear"):
        res = world_residuals(lut, xml, endcap=endcap)
        rows = []
        for N, g_mod in res.groupby("module"):
            _cass, _cp, _pitch, T = MODULES[int(N)]

            # --- Stage 1: pooled fit of R_extra(N), exactly as in fit1 ---
            peeled_lut, peeled_xml = [], []
            for k, g in g_mod.groupby("cassette"):
                sector = int(g["sector"].iloc[0])
                phi_i = float(phi_angles()[sector - 1])
                phi_k = phi_k_for(int(N), int(k))
                peel = Rz(-phi_k) @ Rz(phi_i)
                A = (peel @ g[["x_lut", "y_lut", "z_lut"]].to_numpy().T).T
                B = (peel @ g[["x_xml", "y_xml", "z_xml"]].to_numpy().T).T
                A = A - A.mean(axis=0)
                B = B - B.mean(axis=0)
                peeled_lut.append(A); peeled_xml.append(B)
            A_pool = np.concatenate(peeled_lut, axis=0)
            B_pool = np.concatenate(peeled_xml, axis=0)
            R_pool, _t, _resid = _kabsch(A_pool, B_pool)
            axis_N, angle_N = axis_angle(R_pool)
            if endcap == "forward":
                fitted[int(N)] = (axis_N, angle_N)

            # --- Stage 2: end-to-end forward-model check (same as fit2.py) ---
            axis_use, angle_use = fitted[int(N)]  # always use FORWARD-fitted axis/angle for both endcaps
            R_extra = rotation_from_axis_angle(axis_use, angle_use)

            v_locals, xml_pts, sectors, cassettes = [], [], [], []
            for (sector, k), g in g_mod.groupby(["sector", "cassette"]):
                phi_i = float(phi_angles()[int(sector) - 1])
                Rm_inv = Rz(phi_i)
                Rcc = R_cass_current(int(N), int(k))
                c_cur = centroid_current(int(N), int(k))
                LUT = g[["x_lut", "y_lut", "z_lut"]].to_numpy()
                XML = g[["x_xml", "y_xml", "z_xml"]].to_numpy()
                v_loc = (Rm_inv @ LUT.T).T - c_cur
                v_loc = (np.linalg.inv(Rcc) @ v_loc.T).T
                v_locals.append(v_loc); xml_pts.append(XML)
                sectors.extend([int(sector)] * len(g)); cassettes.extend([int(k)] * len(g))
            v_locals = np.concatenate(v_locals, axis=0)
            xml_pts = np.concatenate(xml_pts, axis=0)
            sectors = np.array(sectors); cassettes = np.array(cassettes)

            pred = np.empty_like(xml_pts)
            for k in np.unique(cassettes):
                mask_k = cassettes == k
                Rcf = Rz(phi_k_for(int(N), int(k))) @ Ry(T) @ R_extra @ Rz(-90.0)
                c_cur = centroid_current(int(N), int(k))
                for sector in np.unique(sectors[mask_k]):
                    mask = mask_k & (sectors == sector)
                    phi_i = float(phi_angles()[int(sector) - 1])
                    Rm = Rz(-phi_i)
                    p = (Rcf @ v_locals[mask].T).T + c_cur
                    pred[mask] = (Rm @ p.T).T
            d = np.linalg.norm(pred - xml_pts, axis=1)

            rows.append({
                "endcap": endcap, "module": int(N), "T_unchanged": T,
                "axis_x": axis_use[0], "axis_y": axis_use[1], "axis_z": axis_use[2],
                "angle_deg": angle_use,
                "median_d": float(np.median(d)), "mean_d": float(np.mean(d)),
                "p95_d": float(np.quantile(d, 0.95)), "max_d": float(np.max(d)),
            })
        df = pd.DataFrame(rows)
        print(f"\n[{endcap}] end-to-end residual with R_extra(N) = fitted axis+angle, T unchanged:")
        print(df.to_string(index=False))
        print(f"All modules median_d < 2mm: {(df['median_d'] < 2.0).all()}")


if __name__ == "__main__":
    main()
