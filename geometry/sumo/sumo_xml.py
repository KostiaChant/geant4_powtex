"""
sumo_xml.py
-----------
Parser for geometry/sumo/POWTEXsumo.xml (Mantid IDF format).

Mirrors the approach of geometry/surface/surface_xml.py, adapted for the
SUMO endcap geometry.

Extracts for each of the 5 SUMO module types (N=1..5):
  - Cassette-local voxel centres from
      <component type="SUMO{N}C0N{NNN}S{SSS}a{AAA}e{E}"><location x= y= z=>
  - Voxel shapes from
      <type is="detector" name="SUMO{N}C0N{NNN}S{SSS}a{AAA}e{E}"><hexahedron>

All output coordinates are converted from the XML's metres to mm (×1000).

Name encoding (verified against actual XML):
  N (1–5)   : SUMO module type (innermost = 1, outermost = 5)
  C0        : constant literal; endcap side (C0=forward, C1=backward) lives
              in the idlist, NOT in the geometry type names
  N{NNN}    : constant literal per module type; the 24 phi copies come from
              the <locations n-elements="24" rot=-60..216 axis-x=1.0> block
  S (0–15)  : strip index within one cassette side
  a (0–15)  : wire (depth) index
  e (0..2·cassettes−1) : combined cassette-and-side index;
              cassette k = e-planes {2k, 2k+1}; side 0 = e even, side 1 = e odd

Voxel counts per module type: 1024 / 1536 / 2048 / 3072 / 4096
(= 512 × cassettes, with cassettes = 2/3/4/6/8 for SUMO1-5)
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Name regex: matches SUMO voxel type/component names
# ---------------------------------------------------------------------------
_NAME_RE = re.compile(r"SUMO(\d+)C\d+N\d+S(\d+)a(\d+)e(\d+)")


def parse_nsae(name: str) -> tuple[int, int, int, int] | None:
    """
    Return (N, S, a, e) from a SUMO voxel type/component name, or None.

    N = module type 1–5
    S = strip 0–15
    a = wire 0–15
    e = combined cassette-and-side index 0..(2·cassettes−1)
    """
    m = _NAME_RE.search(name)
    if m:
        return int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4))
    return None


# Number of cassettes per SUMO module type
CASSETTES_PER_MODULE: dict[int, int] = {1: 2, 2: 3, 3: 4, 4: 6, 5: 8}

# Expected total voxel counts per module type
EXPECTED_COUNTS: dict[int, int] = {N: 512 * c for N, c in CASSETTES_PER_MODULE.items()}


# ---------------------------------------------------------------------------
# Main parser
# ---------------------------------------------------------------------------
class SumoXML:
    """
    Load and expose both coordinate frames from POWTEXsumo.xml.

    Attributes
    ----------
    locations : pd.DataFrame
        Cassette-local voxel centres, columns [N, S, a, e, x_mm, y_mm, z_mm].
        Metres converted to mm (×1000).
    hexahedra : pd.DataFrame
        Voxel-local corner coordinates, columns [N, S, a, e,
        lbb_x..rbt_z] (24 float columns) in mm.
        Corner abbreviations: l/r = left/right (strip direction),
        f/b = front/back (front = near sample), b/t = bottom/top.

    Notes
    -----
    Hexahedron corners are in the VOXEL-LOCAL frame (centred near origin,
    ±~8–17 mm depending on direction).  The <location> x/y/z places the voxel
    into the cassette frame by pure translation (no per-voxel rotation, verified
    in the XML).

    Dimension analyses (strip arc, depth, gas height) use hexahedron corners
    (translation-invariant face-centroid method).  Pitch and topology analyses
    use the <location> centres.
    """

    CORNER_NAMES = [
        "lbb", "lfb", "rfb", "rbb",   # bottom face
        "lbt", "lft", "rft", "rbt",   # top face
    ]
    _TAG_MAP: dict[str, str] = {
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
        self.locations = self._make_locations_df()
        self.hexahedra = self._make_hexahedra_df()

    # -----------------------------------------------------------------------
    # Parsing
    # -----------------------------------------------------------------------
    def _parse(self) -> None:
        """
        Single-pass iterparse: extract cassette-local centres and voxel hexahedra.

        Two targets, with the 'and not in_hexahedron' guard to avoid capturing
        <location> tags that appear inside <hexahedron> contexts:
          1. Centres: <component type="SUMO{N}..."> → child <location x y z>
          2. Shapes:  <type is="detector" name="SUMO{N}..."> → <hexahedron> → 8 corners
        """
        context = ET.iterparse(self.xml_path, events=("start", "end"))

        current_nsae: tuple | None = None  # set by <component type="SUMO...">
        in_hexahedron: bool = False
        hex_row: dict | None = None       # set by <type is="detector" name="SUMO...">

        for event, elem in context:
            tag = elem.tag.split("}")[-1] if "}" in elem.tag else elem.tag

            if event == "start":
                if tag == "type":
                    name = elem.get("name", "")
                    nsae = parse_nsae(name)
                    if nsae and elem.get("is", "") == "detector":
                        hex_row = {
                            "N": nsae[0], "S": nsae[1],
                            "a": nsae[2], "e": nsae[3],
                        }
                    else:
                        hex_row = None

                elif tag == "hexahedron" and hex_row is not None:
                    in_hexahedron = True

                elif tag == "component":
                    ctype = elem.get("type", "")
                    nsae = parse_nsae(ctype)
                    if nsae:
                        current_nsae = nsae

                elif tag == "location" and current_nsae is not None and not in_hexahedron:
                    x = float(elem.get("x", 0)) * 1000.0  # m → mm
                    y = float(elem.get("y", 0)) * 1000.0
                    z = float(elem.get("z", 0)) * 1000.0
                    self._loc_rows.append((*current_nsae, x, y, z))
                    current_nsae = None

                elif in_hexahedron and hex_row is not None:
                    short = self._TAG_MAP.get(tag)
                    if short:
                        hex_row[f"{short}_x"] = float(elem.get("x", 0)) * 1000.0
                        hex_row[f"{short}_y"] = float(elem.get("y", 0)) * 1000.0
                        hex_row[f"{short}_z"] = float(elem.get("z", 0)) * 1000.0

            elif event == "end":
                if tag == "hexahedron":
                    in_hexahedron = False
                    if hex_row is not None and len(hex_row) == 4 + 24:  # N,S,a,e + 8×3
                        self._hex_rows.append(hex_row)
                    hex_row = None
                elif tag == "type":
                    # belt-and-suspenders: ensure stale context doesn't leak across types
                    current_nsae = None

            # Free memory as we go (same pattern as surface_xml.py)
            if event == "end":
                elem.clear()

    def _make_locations_df(self) -> pd.DataFrame:
        df = pd.DataFrame(
            self._loc_rows,
            columns=["N", "S", "a", "e", "x_mm", "y_mm", "z_mm"],
        )
        df = df.astype({"N": "int8", "S": "int8", "a": "int8", "e": "int8"})
        df = df.sort_values(["N", "e", "S", "a"]).reset_index(drop=True)
        return df

    def _make_hexahedra_df(self) -> pd.DataFrame:
        df = pd.DataFrame(self._hex_rows)
        df = df.astype({"N": "int8", "S": "int8", "a": "int8", "e": "int8"})
        df = df.sort_values(["N", "S", "a", "e"]).reset_index(drop=True)
        return df

    # -----------------------------------------------------------------------
    # Convenience helpers
    # -----------------------------------------------------------------------
    def corners_array(self, N: int, S: int, a: int, e: int) -> np.ndarray:
        """
        Return the 8 hexahedron corner coordinates as shape (8, 3) [mm].
        Order: lbb, lfb, rfb, rbb, lbt, lft, rft, rbt.
        """
        mask = (
            (self.hexahedra["N"] == N) &
            (self.hexahedra["S"] == S) &
            (self.hexahedra["a"] == a) &
            (self.hexahedra["e"] == e)
        )
        row = self.hexahedra[mask]
        if len(row) != 1:
            raise KeyError(
                f"Voxel N={N} S={S} a={a} e={e}: expected 1 row, found {len(row)}"
            )
        r = row.iloc[0]
        return np.array(
            [[r[f"{cn}_x"], r[f"{cn}_y"], r[f"{cn}_z"]] for cn in self.CORNER_NAMES]
        )

    def cassette_voxels(
        self, N: int, k: int
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
        """
        Return (locations, hexahedra) for cassette k (0-based) in SUMO module N.

        Cassette k occupies e-planes {2k, 2k+1} (one plane per cathode side).
        512 voxels = 16 strips × 16 wires × 2 sides.
        """
        e_vals = {2 * k, 2 * k + 1}
        locs = self.locations[
            (self.locations["N"] == N) & self.locations["e"].isin(e_vals)
        ].copy()
        hexs = self.hexahedra[
            (self.hexahedra["N"] == N) & self.hexahedra["e"].isin(e_vals)
        ].copy()
        return locs, hexs

    def module_counts(self) -> dict[int, int]:
        """Return {N: total_voxel_count} for each module type present in the data."""
        return dict(self.locations.groupby("N").size())

    def validate_counts(self) -> bool:
        """Check that voxel counts match the expected 512 × cassettes per module."""
        counts = self.module_counts()
        ok = True
        for N, count in sorted(counts.items()):
            exp = EXPECTED_COUNTS.get(N)
            if count != exp:
                print(f"  SUMO{N}: {count} voxels ✗ (expected {exp})")
                ok = False
            else:
                print(f"  SUMO{N}: {count} voxels ✓")
        total = sum(counts.values())
        exp_total = sum(EXPECTED_COUNTS.values())
        if total != exp_total:
            print(f"  Total: {total} ✗ (expected {exp_total})")
            ok = False
        else:
            print(f"  Total: {total} ✓")
        hex_total = len(self.hexahedra)
        if hex_total != exp_total:
            print(f"  Hexahedra: {hex_total} ✗ (expected {exp_total})")
            ok = False
        else:
            print(f"  Hexahedra: {hex_total} ✓")
        return ok


# ---------------------------------------------------------------------------
# Self-test / usage demo
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    xml_path = Path(__file__).parent / "POWTEXsumo.xml"
    print(f"Parsing {xml_path} …")
    xml = SumoXML(xml_path)

    print("\nVoxel count validation:")
    ok = xml.validate_counts()
    print("\nStatus:", "PASS" if ok else "FAIL")

    print("\nFirst 3 location rows for SUMO1:")
    print(xml.locations[xml.locations["N"] == 1].head(3).to_string())

    print("\nHexahedron corners for SUMO1, S=0, a=0, e=0 [mm]:")
    corners = xml.corners_array(1, 0, 0, 0)
    labels = ["lbb", "lfb", "rfb", "rbb", "lbt", "lft", "rft", "rbt"]
    for lbl, c in zip(labels, corners):
        print(f"  {lbl}: x={c[0]:8.3f}  y={c[1]:8.3f}  z={c[2]:8.3f}")
