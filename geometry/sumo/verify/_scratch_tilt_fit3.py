"""
_scratch_tilt_fit3.py
----------------------
Diagnostic: the locked 1-parameter fix (add Rx(azim), freeze strip_tilt=T at
its existing Step-2 value) only gets the per-module median residual to
~3.9-7.5mm, not <2mm (see _scratch_tilt_fit2.py output). This script checks
whether a 2-parameter joint fit (T_new, azim) -- i.e. ALSO letting strip_tilt
move from its existing 2-point-estimated value -- closes the gap, to find
out whether the shortfall is "T is slightly wrong" or something structurally
deeper (e.g. centroid/translation, or more than 2 rotational DOF needed).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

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


def Rx(deg):
    r = np.radians(deg); c, s = np.cos(r), np.sin(r)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def Ry(deg):
    r = np.radians(deg); c, s = np.cos(r), np.sin(r)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def Rz(deg):
    r = np.radians(deg); c, s = np.cos(r), np.sin(r)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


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
    res = world_residuals(lut, xml, endcap="forward")

    rows = []
    for N, g_mod in res.groupby("module"):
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
        _cass, _cp, _pitch, T0 = MODULES[int(N)]

        def predict(T_deg, azim_deg):
            out = np.empty_like(xml_pts)
            for k in np.unique(cassettes):
                mask_k = cassettes == k
                Rcf = Rz(phi_k_for(int(N), int(k))) @ Ry(T_deg) @ Rx(azim_deg) @ Rz(-90.0)
                c_cur = centroid_current(int(N), int(k))
                for sector in np.unique(sectors[mask_k]):
                    mask = mask_k & (sectors == sector)
                    phi_i = float(phi_angles()[int(sector) - 1])
                    Rm = Rz(-phi_i)
                    pred = (Rcf @ v_locals[mask].T).T + c_cur
                    out[mask] = (Rm @ pred.T).T
            return out

        def cost(params):
            T_deg, azim_deg = params
            pred = predict(T_deg, azim_deg)
            d = np.linalg.norm(pred - xml_pts, axis=1)
            return float(np.median(d))

        opt = minimize(cost, x0=[T0, 9.0], method="Nelder-Mead",
                        options={"xatol": 1e-4, "fatol": 1e-5, "maxiter": 2000})
        T_best, azim_best = opt.x
        pred = predict(T_best, azim_best)
        d = np.linalg.norm(pred - xml_pts, axis=1)

        rows.append({
            "module": int(N), "T_original": T0, "T_best": T_best, "dT": T_best - T0,
            "azim_best": azim_best,
            "median_d_after": float(np.median(d)), "mean_d_after": float(np.mean(d)),
            "p95_d_after": float(np.quantile(d, 0.95)), "max_d_after": float(np.max(d)),
        })

    summary = pd.DataFrame(rows)
    print("\n" + "=" * 120)
    print("Joint 2-parameter fit (T_new, azim) per module")
    print("=" * 120)
    print(summary.to_string(index=False))
    print(f"\nAll modules median_d_after < 2mm: {(summary['median_d_after'] < 2.0).all()}")


if __name__ == "__main__":
    main()
