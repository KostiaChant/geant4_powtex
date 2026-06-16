"""
_scratch_tilt_fit6.py
----------------------
Diagnostic only (not a proposed fix): fit5 found that even the BEST possible
per-module rotation correction (a full 3-DOF R_pool, fit via pooled Kabsch)
leaves median residuals of 2.2-5.4mm end-to-end -- worse than the
"post-pool-fit residual" (1.3-1.5mm) measured on the translation-removed
peeled clouds. The gap must be translation: each cassette's assumed
centroid_current_k = (r0*cos(phi_k), r0*sin(phi_k), z_center), using the
PER-MODULE MEAN r0/z_center/phi_k formula, vs that cassette's OWN true
centroid (PLAN.md already flags per-cassette r/z variation as "neglected").

This script substitutes the ORACLE true per-cassette centroid (extracted
directly from the XML data, not from any model) while keeping the per-module
R_pool rotation, to isolate: if centroid precision were not an issue, would
the rotation-only fix reach <2mm? This tells us whether the shortfall in
fit5 is the rotation model or the translation model, before deciding how to
proceed (this script does NOT decide the fix -- it only measures where the
remaining error lives).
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


def phi_k_for(N, k):
    cass, center_phi, pitch, _T = MODULES[N]
    return center_phi + (k - (cass - 1) / 2.0) * pitch


def Rm_for(endcap, phi_i):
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


def main():
    lut = load_lookup()
    xml = SumoXML(DEFAULT_XML_PATH)
    res = world_residuals(lut, xml, endcap="forward")

    rows = []
    for N, g_mod in res.groupby("module"):
        peeled_lut, peeled_xml = [], []
        true_centroid_peeled = {}  # k -> Rz(-phi_k) @ t_true_k  (= mean of peeled_XML before centering)
        for k, g in g_mod.groupby("cassette"):
            sector = int(g["sector"].iloc[0])
            phi_i = float(phi_angles()[sector - 1])
            phi_k = phi_k_for(int(N), int(k))
            Rm_inv = Rm_for("forward", phi_i).T
            peel = Rz(-phi_k) @ Rm_inv
            A = (peel @ g[["x_lut", "y_lut", "z_lut"]].to_numpy().T).T
            B = (peel @ g[["x_xml", "y_xml", "z_xml"]].to_numpy().T).T
            true_centroid_peeled[int(k)] = B.mean(axis=0)
            A = A - A.mean(axis=0); B = B - B.mean(axis=0)
            peeled_lut.append(A); peeled_xml.append(B)
        A_pool = np.concatenate(peeled_lut, axis=0)
        B_pool = np.concatenate(peeled_xml, axis=0)
        R_pool, _t, _resid = _kabsch(A_pool, B_pool)

        # End-to-end reconstruction using the ORACLE true per-cassette centroid.
        d_oracle, d_current = [], []
        for k, g in g_mod.groupby("cassette"):
            sector = int(g["sector"].iloc[0])
            phi_i = float(phi_angles()[sector - 1])
            phi_k = phi_k_for(int(N), int(k))
            Rm = Rm_for("forward", phi_i)
            Rcc = R_cass_current(int(N), int(k))
            c_cur = centroid_current(int(N), int(k))
            LUT = g[["x_lut", "y_lut", "z_lut"]].to_numpy()
            XML = g[["x_xml", "y_xml", "z_xml"]].to_numpy()

            v_loc = (Rm.T @ LUT.T).T - c_cur
            v_loc = (np.linalg.inv(Rcc) @ v_loc.T).T

            base_fixed = R_pool @ Rcc  # Rz(phi_k) @ R_pool @ Ry(T) @ Rz(-90) == R_pool @ R_cass_current_k
            # oracle centroid: t_true_k = Rz(phi_k) @ true_centroid_peeled[k]
            t_oracle = Rz(phi_k) @ true_centroid_peeled[k]

            pred_oracle = (Rm @ ((base_fixed @ v_loc.T).T + t_oracle).T).T
            pred_current_centroid = (Rm @ ((base_fixed @ v_loc.T).T + c_cur).T).T

            d_oracle.append(np.linalg.norm(pred_oracle - XML, axis=1))
            d_current.append(np.linalg.norm(pred_current_centroid - XML, axis=1))

        d_oracle = np.concatenate(d_oracle)
        d_current = np.concatenate(d_current)
        rows.append({
            "module": int(N),
            "median_d_oracle_centroid": float(np.median(d_oracle)),
            "max_d_oracle_centroid": float(np.max(d_oracle)),
            "median_d_current_centroid": float(np.median(d_current)),
            "max_d_current_centroid": float(np.max(d_current)),
        })

    df = pd.DataFrame(rows)
    print("=" * 110)
    print("Isolating rotation-only error (oracle per-cassette centroid) vs current per-module-mean centroid")
    print("=" * 110)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
