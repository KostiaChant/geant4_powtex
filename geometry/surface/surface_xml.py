"""
surface_xml.py
--------------
Parser for geometry/POWTEXsurface.xml (Mantid IDF format).

Extracts:
  - Segment-local voxel centres from <component type="S###a###e#"><location>
  - Local voxel shapes from <type is="detector" name="S###a###e#"><hexahedron>

All output coordinates are converted from the XML's metres to mm (*1000).

The Mantid IDF transform chain is also implemented so that world-frame centres
for each of the 232 azimuthal segment copies can be reconstructed.
"""

from __future__ import annotations

import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Namespace used in the IDF
# ---------------------------------------------------------------------------
NS = "http://www.mantidproject.org/IDF/1.0"
TAG = lambda tag: f"{{{NS}}}{tag}"  # noqa: E731


# ---------------------------------------------------------------------------
# Index helpers
# ---------------------------------------------------------------------------
_NAME_RE = re.compile(r"S(\d+)a(\d+)e(\d+)")


def parse_sae(name: str) -> tuple[int, int, int] | None:
    """Return (S, a, e) from a voxel type/component name, or None."""
    m = _NAME_RE.search(name)
    if m:
        return int(m.group(1)), int(m.group(2)), int(m.group(3))
    return None


# ---------------------------------------------------------------------------
# Main parser
# ---------------------------------------------------------------------------
class SurfaceXML:
    """
    Load and expose both coordinate frames from POWTEXsurface.xml.

    Attributes
    ----------
    locations : pd.DataFrame
        Segment-local voxel centres, columns [S, a, e, x_mm, y_mm, z_mm].
        Metres converted to mm.
    hexahedra : pd.DataFrame
        Local voxel corner coordinates, columns [S, a, e,
        lbb_x..rbt_z] (24 float columns) in mm.
        Corner name abbreviations: l/r = left/right, f/b = front/back,
        b/t = bottom/top, hence lbb = left-back-bottom etc.
    """

    CORNER_NAMES = [
        "lbb", "lfb", "rfb", "rbb",   # bottom face
        "lbt", "lft", "rft", "rbt",   # top face
    ]
    # Mapping from XML tag suffix to our short name
    _TAG_MAP = {
        "left-back-bottom-point":   "lbb",
        "left-front-bottom-point":  "lfb",
        "right-front-bottom-point": "rfb",
        "right-back-bottom-point":  "rbb",
        "left-back-top-point":      "lbt",
        "left-front-top-point":     "lft",
        "right-front-top-point":    "rft",
        "right-back-top-point":     "rbt",
    }

    def __init__(self, xml_path: str | Path):
        self.xml_path = Path(xml_path)
        self._loc_rows: list = []
        self._hex_rows: list = []
        self._parse()
        self.locations  = self._make_locations_df()
        self.hexahedra  = self._make_hexahedra_df()

    # -----------------------------------------------------------------------
    # Parsing
    # -----------------------------------------------------------------------
    def _parse(self):
        """Stream-parse the XML to avoid loading 193k lines into memory at once."""
        # We need two passes because locations live in <type name="N040e*">
        # and hexahedra live in <type is="detector" name="S*a*e*"> which appear
        # later in the file.  A single iterparse pass handles both.

        context = ET.iterparse(self.xml_path, events=("start", "end"))

        current_type_name: str | None = None
        current_sae: tuple | None = None
        in_hexahedron: bool = False
        hex_row: dict | None = None

        for event, elem in context:
            tag = elem.tag.split("}")[-1] if "}" in elem.tag else elem.tag

            if event == "start":
                if tag == "type":
                    name = elem.get("name", "")
                    current_type_name = name
                    current_sae = parse_sae(name)
                    is_det = elem.get("is", "") == "detector"
                    if current_sae and is_det:
                        hex_row = {"S": current_sae[0],
                                   "a": current_sae[1],
                                   "e": current_sae[2]}
                    else:
                        hex_row = None

                elif tag == "hexahedron" and hex_row is not None:
                    in_hexahedron = True

                elif tag == "component":
                    # <component type="S###a###e#">
                    ctype = elem.get("type", "")
                    if parse_sae(ctype):
                        # remember for the <location> child
                        current_type_name = ctype
                        current_sae = parse_sae(ctype)

                elif tag == "location" and current_sae and not in_hexahedron:
                    # segment-local centre
                    x = float(elem.get("x", 0)) * 1000.0  # m -> mm
                    y = float(elem.get("y", 0)) * 1000.0
                    z = float(elem.get("z", 0)) * 1000.0
                    self._loc_rows.append((*current_sae, x, y, z))
                    current_sae = None

                elif in_hexahedron and hex_row is not None:
                    short = self._TAG_MAP.get(tag)
                    if short:
                        hex_row[f"{short}_x"] = float(elem.get("x", 0)) * 1000.0
                        hex_row[f"{short}_y"] = float(elem.get("y", 0)) * 1000.0
                        hex_row[f"{short}_z"] = float(elem.get("z", 0)) * 1000.0

            elif event == "end":
                if tag == "hexahedron":
                    in_hexahedron = False
                    if hex_row and len(hex_row) == 3 + 24:   # S,a,e + 8*3
                        self._hex_rows.append(hex_row)
                    hex_row = None
                elif tag == "type":
                    current_type_name = None
                    current_sae = None

            # Free memory as we go
            if event == "end":
                elem.clear()

    def _make_locations_df(self) -> pd.DataFrame:
        df = pd.DataFrame(self._loc_rows,
                          columns=["S", "a", "e", "x_mm", "y_mm", "z_mm"])
        df = df.astype({"S": "int16", "a": "int8", "e": "int8"})
        df = df.sort_values(["e", "S", "a"]).reset_index(drop=True)
        return df

    def _make_hexahedra_df(self) -> pd.DataFrame:
        df = pd.DataFrame(self._hex_rows)
        df = df.astype({"S": "int16", "a": "int8", "e": "int8"})
        df = df.sort_values(["S", "a", "e"]).reset_index(drop=True)
        return df

    # -----------------------------------------------------------------------
    # Convenience: corners as (8,3) array for a single voxel
    # -----------------------------------------------------------------------
    def corners_array(self, S: int, a: int, e: int) -> np.ndarray:
        """
        Return the 8 hexahedron corner coordinates as shape (8,3) [mm].
        Order: lbb, lfb, rfb, rbb, lbt, lft, rft, rbt.
        """
        row = self.hexahedra[
            (self.hexahedra["S"] == S) &
            (self.hexahedra["a"] == a) &
            (self.hexahedra["e"] == e)
        ]
        if len(row) != 1:
            raise KeyError(f"Voxel S={S} a={a} e={e} not found")
        r = row.iloc[0]
        pts = []
        for cn in self.CORNER_NAMES:
            pts.append([r[f"{cn}_x"], r[f"{cn}_y"], r[f"{cn}_z"]])
        return np.array(pts)

    # -----------------------------------------------------------------------
    # Mantid transform chain → world centres for all segment copies
    # -----------------------------------------------------------------------
    def world_centers(self) -> pd.DataFrame:
        """
        Apply the Mantid IDF transform chain to compute world-frame voxel
        centres for all 232 azimuthal segment copies.

        The chain (from POWTEXsurface.xml lines 33-46):
          MErot: nested rotation  rot(-90,x) then rot(-90,z)
          ME→N040: locations n-elements=232, rot=-41.625 to 218.25 about x-axis

        The segment-local <location> positions are first transformed by the
        ME nested rotation, then swept over the 232 azimuthal angles.

        Returns a DataFrame with columns:
          seg_idx (0-based copy index, 0..231),
          S, a, e, x_mm, y_mm, z_mm  (world frame)
        """
        # Step 1: ME nested rotation matrix
        #   First rot(-90°, x), then rot(-90°, z)  [applied in that order]
        def Rx(deg):
            c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
            return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
        def Rz(deg):
            c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
            return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        def Rx_axis(deg):
            """Rotation about x by deg degrees."""
            c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
            return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])

        R_me = Rz(-90.0) @ Rx(-90.0)   # ME nested rotation

        # N040 sweep: 232 copies, angles from -41.625 to 218.25 deg about x
        n_seg = 232
        rot_start = -41.625
        rot_end   = 218.25
        angles = np.linspace(rot_start, rot_end, n_seg)

        locs = self.locations.copy()
        pts  = locs[["x_mm", "y_mm", "z_mm"]].values   # (6144, 3)

        # Apply ME rotation to all segment-local centres
        pts_me = (R_me @ pts.T).T   # (6144, 3)

        rows = []
        for idx, ang in enumerate(angles):
            R_seg = Rx_axis(ang)
            pts_world = (R_seg @ pts_me.T).T
            tmp = locs[["S", "a", "e"]].copy()
            tmp["seg_idx"] = idx
            tmp["x_mm"] = pts_world[:, 0]
            tmp["y_mm"] = pts_world[:, 1]
            tmp["z_mm"] = pts_world[:, 2]
            rows.append(tmp)

        return pd.concat(rows, ignore_index=True)
