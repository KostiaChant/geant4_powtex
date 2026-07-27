"""
extract_envelope.py
--------------------
Extract the SUMO endcap sensitive volume from the CDT workbook
``POWTEX SUMOx - Voxelpositionen Rev 04.12.2018.xlsx`` into ``sumo_envelope.json``.

Every voxel of the endcap is an exact trilinear cell of just 8 envelope corners per module
type (the sensitive volume's outer corners, "Eckpunkte" VIL..HAR in the xlsx), so those
5 x 8 = 40 points -- emitted here in the Geant4/Mantid world frame (beam=z, up=y) together
with the shared phi-tiling / forward-backward metadata -- are the complete geometric seed;
see ``endcap_geometry.md`` for the derivation and the subdivision recipe.

Scope is the SENSITIVE VOLUME only: the abstract 3D region designated as neutron-sensitive.
How that volume is physically realized (gas, B4C converter, Al cathode, margins) is a
detector-construction concern.

Corners come from the ``Main`` sheet's local corner block plus its own live rotation-matrix/
translation formulas, via ``reconstruct_from_xlsx.read_envelope_main()`` -- not the per-type
``Sumo{t}`` sheets' hand-typed Eckpunkte tables, which carry two transcription defects
(SUMO4 uniform offset, SUMO5 VIR/VAL swap).

Run ``python extract_envelope.py`` (env with openpyxl, e.g. ``powtex-venv``) to regenerate
``sumo_envelope.json`` and print the verification residual table.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verify"))
import reconstruct_from_xlsx as rx  # noqa: E402

# ---------------------------------------------------------------------------
# World-frame rotation. Carried over unchanged from the (now-archived)
# legacy/sumo_placement.py, verified in verify/sumo_provenance_and_shape.ipynb §1:
# the Mantid 'SUMO{N}rot' type is Ry(+90°) then Rx(-90°); it maps
# local-x -> world(-z), local-y -> world(-x), local-z -> world(+y).
# reconstruct_from_xlsx.read_envelope() returns corners in the same CDT
# beam=x local frame as SumoXML.locations, so the same single rotation applies.
# ---------------------------------------------------------------------------

def _R_x(deg: float) -> np.ndarray:
    r = np.radians(deg)
    c, s = np.cos(r), np.sin(r)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def _R_y(deg: float) -> np.ndarray:
    r = np.radians(deg)
    c, s = np.cos(r), np.sin(r)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


R_SUMOROT = _R_y(90.0) @ _R_x(-90.0)

N_PHI = 24
PHI_START_DEG = -60.0
PHI_STEP_DEG = 12.0
PHI_END_DEG = 216.0

CASSETTES_PER_MODULE = {t: n // 2 for t, n in rx.N_ANODE_PLANE.items()}

# Residual thresholds (mm) -- comfortable margins over the observed values in
# verify/reconstruct_voxelmap_from_xlsx.ipynb Sec 12 (all 5 types max ~0.015mm centers,
# ~0.02mm shapes, when sourced from the Main sheet).
_CENTER_MAX_OK = 0.02
_SHAPE_MAX_OK = 0.03


def _round(v, nd=6):
    return [round(float(x), nd) for x in v]


def build_envelope() -> dict:
    wb = rx.load_workbook()
    xml_text = rx.load_xml_text()

    modules = {}
    verify_residuals = {}
    for t in range(1, 6):
        env = rx.read_envelope_main(t, wb)
        world_corners = {name: _round(R_SUMOROT @ xyz) for name, xyz in env.items()}

        center_res = rx.residuals(t, wb, xml_text, source_from_main=True)
        shape_res = rx.shape_residuals(t, wb, xml_text, source_from_main=True)
        assert center_res.max() <= _CENTER_MAX_OK, (
            f"SUMO{t}: center residual max {center_res.max():.4f}mm exceeds "
            f"threshold {_CENTER_MAX_OK}mm"
        )
        assert shape_res.max() <= _SHAPE_MAX_OK, (
            f"SUMO{t}: shape residual max {shape_res.max():.4f}mm exceeds "
            f"threshold {_SHAPE_MAX_OK}mm"
        )
        verify_residuals[f"SUMO{t}"] = {
            "center_mean_mm": round(float(center_res.mean()), 4),
            "center_max_mm": round(float(center_res.max()), 4),
            "shape_mean_mm": round(float(shape_res.mean()), 4),
            "shape_max_mm": round(float(shape_res.max()), 4),
        }

        cassettes = CASSETTES_PER_MODULE[t]
        modules[f"SUMO{t}"] = {
            "N": t,
            "cassettes": cassettes,
            "n_planes": 2 * cassettes,
            "n_strips": rx.N_STRIP,
            "n_wires": rx.N_WIRE,
            "corners_mm": world_corners,
        }

    out = {
        "_provenance": {
            "source_xlsx": rx.XLSX.name,
            "source_xml_for_verification": rx.XML.name,
            "units": "mm",
            "coordinate_frame": "Mantid/Geant4 IDF: beam=z, up=y, right-handed; "
                                 "phi=0, forward-endcap reference sector",
            "R_SUMOROT": R_SUMOROT.tolist(),
            "R_SUMOROT_note": (
                "Ry(+90°) @ Rx(-90°) — maps local-x → world(-z), "
                "local-y → world(-x), local-z → world(+y). Applied once to the "
                "xlsx/XML reference-sector corners (CDT beam=x frame) to land in "
                "this world (beam=z) frame."
            ),
            "envelope_source": (
                "Main sheet's local corner block + its own live rotation-matrix/"
                "translation formulas (reconstruct_from_xlsx.read_envelope_main), "
                "not the Sumo{t} sheets' hand-typed Eckpunkte tables. The latter carry "
                "two transcription defects (SUMO4 uniform ~0.44mm offset, SUMO5 VIR/VAL "
                "cell swap) that the Main sheet does not; see "
                "verify/reconstruct_voxelmap_from_xlsx.ipynb Sec 12. Verified against "
                "POWTEXsumo.xml to <=0.02mm centers / <=0.03mm shapes for all 5 types."
            ),
            "corner_index_convention": {
                "V/H": "front/back (Vorne/Hinten) -> strip axis; V=strip 0, H=strip 15",
                "I/A": "inner/outer (Innen/Aussen) -> wire axis; I=wire 0, A=wire 15",
                "L/R": "left/right (Links/Rechts) -> plane axis; L=plane 0, R=plane Nc-1",
                "note": "Nc = n_planes = 2 * cassettes (2 anode planes per physical "
                        "cassette; cassette k occupies planes {2k, 2k+1}).",
            },
            "verify_residuals_mm": verify_residuals,
        },
        "placement": {
            "phi": {
                "n": N_PHI,
                "start_deg": PHI_START_DEG,
                "step_deg": PHI_STEP_DEG,
                "end_deg": PHI_END_DEG,
                "note": "24 copies, phi_i = start_deg + i*step_deg, i=0..23. "
                        "SUMO{N} local x-axis maps to world -z after R_SUMOROT; "
                        "world rotation for copy i = Rz(-phi_i).",
            },
            "forward": {"idlist_tag": "C0", "extra_rotation": "none"},
            "backward": {"idlist_tag": "C1",
                         "extra_rotation": "Ry(180°) about world y-axis"},
        },
        **modules,
    }
    return out


def main() -> None:
    out = build_envelope()
    out_path = HERE / "sumo_envelope.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    print(f"Wrote {out_path}\n")
    print(f"{'type':>6} {'center_mean':>12} {'center_max':>11} "
          f"{'shape_mean':>11} {'shape_max':>10}  (mm)")
    for t in range(1, 6):
        r = out["_provenance"]["verify_residuals_mm"][f"SUMO{t}"]
        print(f"SUMO{t:<2} {r['center_mean_mm']:>12} {r['center_max_mm']:>11} "
              f"{r['shape_mean_mm']:>11} {r['shape_max_mm']:>10}")


if __name__ == "__main__":
    main()
