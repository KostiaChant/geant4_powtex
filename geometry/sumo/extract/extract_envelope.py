"""
extract_envelope.py
--------------------
Extract the SUMO endcap sensitive volume from the CDT workbook
``POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods`` into ``sumo_envelope.json``.

Rev 16Sep2026 revises the Main sheet's local corner block (orange cells) so that corners
which should share a plane do; its SUMO5 VIR Yv (Main!G121) was delivered as +61.661 and
corrected to -61.661 before being placed in ``SUMO files/``. ``POWTEXsumo.xml`` was built
from the previous revision (Rev 04.12.2018) and is no longer a reference for these corners.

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

Run ``python extract_envelope.py`` (numpy + stdlib, e.g. ``cxx_geant4``) to regenerate
``sumo_envelope.json`` and print the world-frame corners.
"""

from __future__ import annotations

import json
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verify"))
import reconstruct_from_xlsx as rx  # noqa: E402

WORKBOOK = HERE.parent / "SUMO files" / "POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods"

_ODS = {
    "table": "urn:oasis:names:tc:opendocument:xmlns:table:1.0",
    "office": "urn:oasis:names:tc:opendocument:xmlns:office:1.0",
}


class _OdsSheet:
    """Minimal stand-in for an openpyxl worksheet: ``cell(row, col).value``, 1-based."""

    def __init__(self, rows):
        self.rows = rows

    def cell(self, r, c):
        row = self.rows[r - 1] if r <= len(self.rows) else []
        return SimpleNamespace(value=row[c - 1] if c <= len(row) else None)


def load_ods(path=WORKBOOK):
    """Read every sheet's cached cell values from an .ods file: floats and strings.

    Repeated empty rows/cells (ODS run-length encoding) are capped at 1024, far beyond
    the Main sheet's used range.
    """
    tag = lambda ns, name: f"{{{_ODS[ns]}}}{name}"  # noqa: E731
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read("content.xml"))
    sheets = {}
    for table in root.iter(tag("table", "table")):
        rows = []
        for row in table.iter(tag("table", "table-row")):
            cells = []
            for cell in row:
                if cell.tag not in (tag("table", "table-cell"), tag("table", "covered-table-cell")):
                    continue
                kind = cell.get(tag("office", "value-type"))
                if kind in ("float", "percentage", "currency"):
                    value = float(cell.get(tag("office", "value")))
                elif kind == "string":
                    value = "".join(cell.itertext())
                else:
                    value = None
                cells += [value] * min(int(cell.get(tag("table", "number-columns-repeated"), 1)), 1024)
            rows += [cells] * min(int(row.get(tag("table", "number-rows-repeated"), 1)), 1024)
        sheets[table.get(tag("table", "name"))] = _OdsSheet(rows)
    return sheets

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


def _round(v, nd=6):
    return [round(float(x), nd) for x in v]


def build_envelope() -> dict:
    wb = load_ods()

    modules = {}
    for t in range(1, 6):
        env = rx.read_envelope_main(t, wb)
        world_corners = {name: _round(R_SUMOROT @ xyz) for name, xyz in env.items()}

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
            "source_workbook": WORKBOOK.name,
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
                "not the Sumo{t} sheets' hand-typed Eckpunkte tables, which were not "
                "revised in Rev 16Sep2026. POWTEXsumo.xml was built from the previous "
                "revision and does not match these corners."
            ),
            "corner_index_convention": {
                "V/H": "front/back (Vorne/Hinten) -> strip axis; V=strip 0, H=strip 15",
                "I/A": "inner/outer (Innen/Aussen) -> wire axis; I=wire 0, A=wire 15",
                "L/R": "left/right (Links/Rechts) -> plane axis; L=plane 0, R=plane Nc-1",
                "note": "Nc = n_planes = 2 * cassettes (2 anode planes per physical "
                        "cassette; cassette k occupies planes {2k, 2k+1}).",
            },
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

    print(f"Wrote {out_path}")
    for t in range(1, 6):
        print(f"SUMO{t}")
        for name, xyz in out[f"SUMO{t}"]["corners_mm"].items():
            print(f"  {name}  {xyz[0]:12.6f} {xyz[1]:12.6f} {xyz[2]:12.6f}")


if __name__ == "__main__":
    main()
