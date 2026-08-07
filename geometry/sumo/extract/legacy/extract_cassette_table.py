"""
extract_cassette_table.py
--------------------------
Extracts the per-cassette rigid-body placement (R, t) from POWTEXsumo.xml for
each of the 23 cassettes (one per sector; 2+3+4+6+8 across SUMO1..5).

**Purpose:**
The analytic `R_cass = Rz(phi_k)·Ry(strip_tilt)·Rx(azim_tilt)·Rz(-90°)` placed
in EndcapDetectorBuilder.cc (Step 6) leaves a 3.9-7.5mm median world-centre
residual because the real rotation axis is not pure Rx and per-cassette centroids
differ from the per-module mean r0/z_center. This script extracts the *exact*
per-cassette (R, t) via a Kabsch SVD fit and emits C++ initializers for
DetectorConfig.hh. The builder then reads the table directly, eliminating ALL
systematic placement error; the remaining ~1.2mm median is the shape-model
floor in SumoVoxelGrid (bilinear strip_arc + linear gas_height approximation),
not placement drift.

**Bootstrap constraint:**
This script must be run BEFORE the builder is changed to use the table,
because it inverts the CURRENT (Step-6) analytic model to recover the
cassette-local voxel lattice from the existing SumoLookupTablePowtex.txt.
After the builder switch, re-extraction would require inverting the table
instead of the analytic formula.

**Algorithm (per module N, per cassette k, forward endcap):**
1. Load LUT (SumoLookupTablePowtex.txt) and XML (POWTEXsumo.xml).
2. Get matched voxel pairs via world_residuals() — applies the verified
   index mapping (2k+(1-counter), no flips).
3. Recover the C++ local lattice by inverting the Step-6 analytic model:
     local = Rcc^{-1} @ (Rz(phi_i) @ LUT_world - centroid_current)
   where Rcc = Rz(phi_k)·Ry(T)·Rx(A)·Rz(-90°) and centroid_current is
   the per-module-mean from DetectorConfig.hh.
4. Transform XML to phi=0 frame: XML_phi0 = Rz(phi_i) @ XML_world
   (Rm = Rz(-phi_i) for forward endcap, Rm^{-1} = Rz(phi_i)).
5. Kabsch fit: (R_table, t_table) = argmin ||R @ local + t - XML_phi0||^2
6. Assert orthonormality and det=+1; print per-cassette residual.
7. Emit C++ initializers and JSON provenance file.

**Usage:**
  cd /path/to/geant4_powtex
  source miniforge3/etc/profile.d/conda.sh && conda activate powtex-venv
  python3 geometry/sumo/extract/extract_cassette_table.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_LEGACY_DIR = Path(__file__).resolve().parent
_EXTRACT_DIR = _LEGACY_DIR.parent
_VERIFY_DIR = _EXTRACT_DIR.parent / "verify"
_SURFACE_DIR = _EXTRACT_DIR.parent.parent / "surface"
for _p in (_LEGACY_DIR, _EXTRACT_DIR, _VERIFY_DIR, _SURFACE_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from sumo_xml import SumoXML  # noqa: E402
from sumo_placement import phi_angles  # noqa: E402
from sumo_lookup import load_lookup  # noqa: E402
from sumo_compare import world_residuals, DEFAULT_XML_PATH  # noqa: E402
from grid_compare import kabsch  # noqa: E402

# ── Step-6 DetectorConfig.hh values (reference, used for inversion) ──────────
# N: (cassettes, center_phi_deg, pitch_deg, strip_tilt_deg, azimuthal_tilt_deg)
MODULES: dict[int, tuple] = {
    1: (2, 164.129, 4.8846, 3.5386, 9.2168),
    2: (3, 166.787, 3.5430, 10.5072, 9.0246),
    3: (4, 167.999, 2.7397, 17.7756, 8.3410),
    4: (6, 168.829, 1.8637, 25.1142, 7.8449),
    5: (8, 169.396, 1.4162, 32.5028, 7.4301),
}
# N: (r0_mm, z_center_mm)
R0_Z: dict[int, tuple[float, float]] = {
    1: (186.149, 986.419),
    2: (311.244, 990.207),
    3: (445.730, 992.991),
    4: (592.510, 989.649),
    5: (758.965, 984.006),
}


def _Rx(deg: float) -> np.ndarray:
    r = np.radians(deg); c, s = np.cos(r), np.sin(r)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def _Ry(deg: float) -> np.ndarray:
    r = np.radians(deg); c, s = np.cos(r), np.sin(r)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def _Rz(deg: float) -> np.ndarray:
    r = np.radians(deg); c, s = np.cos(r), np.sin(r)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def _phi_k(N: int, k: int) -> float:
    _, center_phi, pitch, _, _ = MODULES[N]
    cass = MODULES[N][0]
    return center_phi + (k - (cass - 1) / 2.0) * pitch


def _R_cass_current(N: int, k: int) -> np.ndarray:
    _, _, _, T, A = MODULES[N]
    return _Rz(_phi_k(N, k)) @ _Ry(T) @ _Rx(A) @ _Rz(-90.0)


def _centroid_current(N: int, k: int) -> np.ndarray:
    r0, z_center = R0_Z[N]
    phi_k_rad = np.radians(_phi_k(N, k))
    return np.array([r0 * np.cos(phi_k_rad), r0 * np.sin(phi_k_rad), z_center])


def extract_table() -> dict[int, dict[int, tuple[np.ndarray, np.ndarray]]]:
    """
    Returns table[N][k] = (R_3x3, t_3) for each module N and cassette k,
    where p_phi0 = R @ v_local + t maps cassette-local voxel centres to the
    phi=0 world frame (forward endcap reference).
    """
    lut = load_lookup()
    xml = SumoXML(DEFAULT_XML_PATH)
    res = world_residuals(lut, xml, endcap="forward")

    table: dict[int, dict[int, tuple[np.ndarray, np.ndarray]]] = {}
    rows = []

    for N, g_mod in res.groupby("module"):
        table[int(N)] = {}
        for k, g in g_mod.groupby("cassette"):
            sector = int(g["sector"].iloc[0])
            phi_i = float(phi_angles()[sector - 1])  # deg

            Rcc = _R_cass_current(int(N), int(k))
            c_cur = _centroid_current(int(N), int(k))

            p_lut = g[["x_lut", "y_lut", "z_lut"]].to_numpy()
            p_xml = g[["x_xml", "y_xml", "z_xml"]].to_numpy()

            # Un-rotate sector rotation: Rm = Rz(-phi_i) for forward, inv = Rz(phi_i)
            Rm_inv = _Rz(phi_i)
            p_lut_phi0 = (Rm_inv @ p_lut.T).T
            p_xml_phi0 = (Rm_inv @ p_xml.T).T

            # Recover cassette-local lattice (exact under the current analytic model)
            v_local = (np.linalg.inv(Rcc) @ (p_lut_phi0 - c_cur).T).T

            # Kabsch: find (R_t, t_t) s.t. p_xml_phi0 ≈ R_t @ v_local + t_t
            R_t, t_t, resid = kabsch(v_local, p_xml_phi0)

            # Sanity checks
            orth_err = np.max(np.abs(R_t @ R_t.T - np.eye(3)))
            det_err = abs(np.linalg.det(R_t) - 1.0)
            assert orth_err < 1e-10, f"N={N} k={k}: R not orthonormal (err={orth_err:.2e})"
            assert det_err < 1e-10, f"N={N} k={k}: det(R)!=1 (err={det_err:.2e})"

            table[int(N)][int(k)] = (R_t, t_t)
            rows.append({
                "module": int(N), "cassette": int(k),
                "median_resid_mm": float(np.median(resid)),
                "p95_resid_mm": float(np.quantile(resid, 0.95)),
                "max_resid_mm": float(np.max(resid)),
                "orth_err": float(orth_err), "det_err": float(det_err),
            })

    df = pd.DataFrame(rows)
    print("=" * 90)
    print("Per-cassette Kabsch residual (forward endcap; this is the expected table residual)")
    print("=" * 90)
    print(df.to_string(index=False))
    by_mod = df.groupby("module")["median_resid_mm"].median()
    print("\nMedian-of-medians per module (matches dry-run table in plan):")
    for N, v in by_mod.items():
        print(f"  SUMO{N}: {v:.3f} mm")
    print(f"\nAll modules median < 2mm: {(df['median_resid_mm'] < 2.0).all()}")
    return table


def emit_cpp(table: dict[int, dict[int, tuple[np.ndarray, np.ndarray]]]) -> str:
    """Return a string of C++ initializer lines for DetectorConfig.hh placement[]."""
    lines: list[str] = []
    lines.append("  // Per-cassette placement (R, t) extracted from POWTEXsumo.xml")
    lines.append("  // by geometry/sumo/extract/extract_cassette_table.py (Step 8).")
    lines.append("  // R[row][col]; t in mm; phi=0 world frame (forward endcap reference).")
    for N in sorted(table):
        for k in sorted(table[N]):
            R, t = table[N][k]
            r0 = ", ".join(f"{R[0, j]:.10f}" for j in range(3))
            r1 = ", ".join(f"{R[1, j]:.10f}" for j in range(3))
            r2 = ", ".join(f"{R[2, j]:.10f}" for j in range(3))
            tv = ", ".join(f"{t[j]:.6f}" for j in range(3))
            lines.append(
                f"  // SUMO{N} cassette {k}: "
                + "{{{{"
                + f"{{{r0}}}, {{{r1}}}, {{{r2}}}"
                + "}}"
                + f", {{{tv}}}}}"
            )
    return "\n".join(lines)


def emit_json(table: dict[int, dict[int, tuple[np.ndarray, np.ndarray]]],
              out_path: Path) -> None:
    """Write provenance JSON (human-readable, not loaded at runtime)."""
    data: dict = {"_provenance": {
        "script": "geometry/sumo/extract/extract_cassette_table.py",
        "step": 8,
        "note": "Kabsch-fitted per-cassette (R, t) from POWTEXsumo.xml. "
                "R maps cassette-local -> phi=0 world (forward endcap). "
                "Rear endcap: apply Ry(180) on top (same as analytic builder). "
                "Units: mm for t.",
    }}
    for N in sorted(table):
        key = f"SUMO{N}"
        data[key] = {}
        for k in sorted(table[N]):
            R, t = table[N][k]
            data[key][f"cassette_{k}"] = {
                "R": R.tolist(),
                "t": t.tolist(),
            }
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nJSON provenance written to {out_path}")


def emit_cpp_struct(table: dict[int, dict[int, tuple[np.ndarray, np.ndarray]]]) -> str:
    """
    Return fully-formed C++ initializer rows for the SumoConfig::modules[] array
    (just the placement[]{...} portion appended to each existing row).
    Prints the struct in a format you can paste directly into DetectorConfig.hh.
    """
    out: list[str] = []
    for N in sorted(table):
        cassettes = MODULES[N][0]
        entries: list[str] = []
        for k in range(cassettes):
            R, t = table[N][k]
            r0 = ", ".join(f"{R[0, j]:.10f}" for j in range(3))
            r1 = ", ".join(f"{R[1, j]:.10f}" for j in range(3))
            r2 = ", ".join(f"{R[2, j]:.10f}" for j in range(3))
            tv = ", ".join(f"{t[j]:.6f}*mm" for j in range(3))
            entries.append(
                f"            {{{{{{{r0}}},{{{r1}}},{{{r2}}}}},{{{tv}}}}}"
            )
        block = ",\n".join(entries)
        out.append(f"  // SUMO{N} placement table ({cassettes} cassettes):\n"
                   f"  {{\n{block}\n  }}")
    return "\n".join(out)


def main() -> None:
    table = extract_table()

    # JSON provenance
    json_path = _LEGACY_DIR / "cassette_placement_table.json"
    emit_json(table, json_path)

    # C++ initializer output — paste into DetectorConfig.hh placement[] fields
    print("\n" + "=" * 90)
    print("C++ placement[] initializer blocks (paste into DetectorConfig.hh modules[] rows):")
    print("=" * 90)
    print(emit_cpp_struct(table))


if __name__ == "__main__":
    main()
