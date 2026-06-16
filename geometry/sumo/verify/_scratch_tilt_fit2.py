"""
_scratch_tilt_fit2.py
----------------------
Step 6 Part A, stage 2: with the insertion point LOCKED by the project owner
(R_cass = Rz(phi_k)*Ry(strip_tilt)*Rx(azim)*Rz(-90deg), strip_tilt UNCHANGED),
find the per-module scalar azim_N that minimizes the actual world-centre
residual, by:

  1. inverting the CURRENT (unfixed) model to recover each voxel's
     cassette-local v_local from its LUT point (exact, no fitting -- the
     current model's R_cass_current_k/centroid_current_k/Rm_i are all known
     deterministic formulas already used by EndcapDetectorBuilder.cc),
  2. re-applying the CANDIDATE fixed model (same centroid, only R_cass gets
     the new Rx(azim) factor) to get a predicted world point,
  3. comparing directly to the XML ground truth and minimizing the resulting
     median residual over azim (1-D scalar optimization per module).

This is also a dry-run rehearsal of the eventual C++ behaviour, so the
reported residual here is what Part C's rebuild should reproduce.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

_VERIFY_DIR = Path(__file__).resolve().parent
_EXTRACT_DIR = _VERIFY_DIR.parent / "extract"
_SURFACE_DIR = _VERIFY_DIR.parent.parent / "surface"
for p in (_VERIFY_DIR, _EXTRACT_DIR, _SURFACE_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from sumo_xml import SumoXML  # noqa: E402
from sumo_placement import phi_angles  # noqa: E402
from sumo_lookup import load_lookup  # noqa: E402
from sumo_compare import world_residuals, DEFAULT_XML_PATH, aggregate_by_module, aggregate_by_strip  # noqa: E402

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


def R_cass_current(N: int, k: int) -> np.ndarray:
    _cass, _center_phi, _pitch, T = MODULES[N]
    phi_k = phi_k_for(N, k)
    return Rz(phi_k) @ Ry(T) @ Rz(-90.0)


def R_cass_fixed(N: int, k: int, azim_deg: float) -> np.ndarray:
    _cass, _center_phi, _pitch, T = MODULES[N]
    phi_k = phi_k_for(N, k)
    return Rz(phi_k) @ Ry(T) @ Rx(azim_deg) @ Rz(-90.0)


def centroid_current(N: int, k: int) -> np.ndarray:
    _cass, _center_phi, _pitch, _T = MODULES[N]
    phi_k = phi_k_for(N, k)
    # r0/z_center per DetectorConfig.hh SumoModuleConfig
    R0_Z = {1: (186.149, 986.419), 2: (311.244, 990.207), 3: (445.730, 992.991),
            4: (592.510, 989.649), 5: (758.965, 984.006)}
    r0, z_center = R0_Z[N]
    return np.array([r0 * np.cos(np.radians(phi_k)), r0 * np.sin(np.radians(phi_k)), z_center])


def main():
    print("Loading LUT + XML ...")
    lut = load_lookup()
    xml = SumoXML(DEFAULT_XML_PATH)

    fitted_azim = {}
    rows_summary = []

    for endcap in ("forward",):  # fit on forward; rear is checked afterward (should match by symmetry)
        res = world_residuals(lut, xml, endcap=endcap)

        for N, g_mod in res.groupby("module"):
            # Recover v_local for every matched voxel (exact inversion of the current model).
            v_locals = []
            xml_pts = []
            sectors = []
            cassettes = []
            for (sector, k), g in g_mod.groupby(["sector", "cassette"]):
                phi_i = float(phi_angles()[int(sector) - 1])
                Rm_inv = Rz(phi_i)  # Rm_i^-1, Rm_i = Rz(-phi_i)
                Rcc = R_cass_current(int(N), int(k))
                c_cur = centroid_current(int(N), int(k))

                LUT = g[["x_lut", "y_lut", "z_lut"]].to_numpy()
                XML = g[["x_xml", "y_xml", "z_xml"]].to_numpy()

                v_loc = (Rm_inv @ LUT.T).T - c_cur            # = Rcc @ v_local
                v_loc = (np.linalg.inv(Rcc) @ v_loc.T).T       # = v_local

                v_locals.append(v_loc)
                xml_pts.append(XML)
                sectors.extend([int(sector)] * len(g))
                cassettes.extend([int(k)] * len(g))

            v_locals = np.concatenate(v_locals, axis=0)
            xml_pts = np.concatenate(xml_pts, axis=0)
            sectors = np.array(sectors)
            cassettes = np.array(cassettes)

            def predict(azim_deg):
                out = np.empty_like(xml_pts)
                for k in np.unique(cassettes):
                    mask_k = cassettes == k
                    Rcf = R_cass_fixed(int(N), int(k), azim_deg)
                    c_cur = centroid_current(int(N), int(k))
                    for sector in np.unique(sectors[mask_k]):
                        mask = mask_k & (sectors == sector)
                        phi_i = float(phi_angles()[int(sector) - 1])
                        Rm = Rz(-phi_i)
                        pred = (Rcf @ v_locals[mask].T).T + c_cur
                        out[mask] = (Rm @ pred.T).T
                return out

            def cost(azim_deg):
                pred = predict(azim_deg)
                d = np.linalg.norm(pred - xml_pts, axis=1)
                return float(np.median(d))

            # 1-D scalar minimization, bracket around the earlier estimate (~10-12deg, sign TBD).
            opt = minimize_scalar(cost, bounds=(-30, 30), method="bounded",
                                   options={"xatol": 1e-4})
            azim_best = float(opt.x)
            fitted_azim[int(N)] = azim_best

            pred = predict(azim_best)
            d = np.linalg.norm(pred - xml_pts, axis=1)
            pred0 = predict(0.0)
            d0 = np.linalg.norm(pred0 - xml_pts, axis=1)

            rows_summary.append({
                "module": int(N), "azim_best_deg": azim_best,
                "median_d_before": float(np.median(d0)), "max_d_before": float(np.max(d0)),
                "median_d_after": float(np.median(d)), "mean_d_after": float(np.mean(d)),
                "p95_d_after": float(np.quantile(d, 0.95)), "max_d_after": float(np.max(d)),
            })

    summary = pd.DataFrame(rows_summary)
    print("\n" + "=" * 110)
    print("Best-fit azim per module (forward endcap; T held fixed at current strip_tilt)")
    print("=" * 110)
    print(summary.to_string(index=False))

    print("\nFitted azim values (deg):", {k: round(v, 4) for k, v in fitted_azim.items()})

    pass_bar = (summary["median_d_after"] < 2.0).all()
    print(f"\nAll modules median_d_after < 2mm: {pass_bar}")

    summary.to_csv(_VERIFY_DIR / "_scratch_tilt_fit2_summary.csv", index=False)
    print(f"\nWrote {_VERIFY_DIR / '_scratch_tilt_fit2_summary.csv'}")


if __name__ == "__main__":
    main()
