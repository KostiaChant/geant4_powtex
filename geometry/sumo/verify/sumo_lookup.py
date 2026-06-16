"""
sumo_lookup.py
--------------
Reader for SumoLookupTablePowtex.txt, the Geant4 C++ output lookup table for
the SUMO endcap detectors.

The file is produced by src/endcap/EndcapDetectorBuilder.cc (records pushed
at line ~197) and written by include/endcap/SumoLookupTableWriter.hh using
the format string

    "%4d  %4d  %4d  %4d  %4d  %4d  %4d   %9.3f  %9.3f  %9.3f\n"

i.e. 10 whitespace-delimited columns, no header:

    detID  sector  module  cassette  wire  strip  counter   x   y   z

  detID    : 8 = frontal endcap, 9 = rear endcap
  sector   : phi sector, 1-based (C++ writes `i + 1`; sumo_placement.to_world
             uses the 0-based phi_idx = i -- see sector_to_phi_idx in
             sumo_compare.py)
  module   : SUMO module type 1-5 (== XML's N)
  cassette : cassette index within the module, 0-based (== XML's e // 2)
  wire     : wire index a, 0-15 (== XML's a)
  strip    : strip index S, 0-15 (== XML's S)
  counter  : cathode side, 0/1 (XML's e parity -- see add_xml_key)
  x, y, z  : world-frame voxel centre, mm

Both endcaps are appended into the same file (detID distinguishes them).
The file may have been generated with SumoConfig::n_sectors = 1 (the current
TEMP debug default in include/DetectorConfig.hh) or with the full 24; the
helpers here are sector-count agnostic.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

# sumo_xml.py lives in geometry/sumo/extract/ (this file is in geometry/sumo/verify/).
_EXTRACT_DIR = Path(__file__).resolve().parent.parent / "extract"
if str(_EXTRACT_DIR) not in sys.path:
    sys.path.insert(0, str(_EXTRACT_DIR))
from sumo_xml import CASSETTES_PER_MODULE  # noqa: E402

# ---------------------------------------------------------------------------
# Column layout
# ---------------------------------------------------------------------------
LUT_COLUMNS: list[str] = [
    "detID", "sector", "module", "cassette", "wire", "strip", "counter",
    "x", "y", "z",
]
_INT_COLUMNS: list[str] = [
    "detID", "sector", "module", "cassette", "wire", "strip", "counter",
]

DETID_FORWARD: int = 8
DETID_REAR: int = 9

# Default location: project root (three levels up from geometry/sumo/verify/).
DEFAULT_LUT_PATH: Path = Path(__file__).resolve().parents[3] / "SumoLookupTablePowtex.txt"


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

def load_lookup(path: str | Path = DEFAULT_LUT_PATH) -> pd.DataFrame:
    """
    Read SumoLookupTablePowtex.txt into a tidy DataFrame with columns
    LUT_COLUMNS. Coordinates (x, y, z) are world-frame mm.

    Raises
    ------
    FileNotFoundError
        If *path* does not exist, with a hint on how to regenerate it.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found. Generate it from the project root with:\n"
            f"  ./Powtex macros/run_endcap_test.mac\n"
            f"(requires enable_frontal_endcap / enable_rear_endcap = true in "
            f"DetectorConfig.hh, which is the default)."
        )
    df = pd.read_csv(path, sep=r"\s+", header=None, names=LUT_COLUMNS)
    df[_INT_COLUMNS] = df[_INT_COLUMNS].astype("int32")
    df[["x", "y", "z"]] = df[["x", "y", "z"]].astype(float)
    return df


def add_xml_key(df: pd.DataFrame, e_split: str = "2k+(1-counter)") -> pd.DataFrame:
    """
    Return a copy of *df* with XML-style alias columns added so it can be
    merged with ``SumoXML.locations`` / ``sumo_placement.to_world`` output on
    ``['N', 'S', 'a', 'e']``.

    The LUT already shares the XML's native module/strip/wire indices 1:1
    (EndcapDetectorBuilder.cc pushes ``module=moduleN``, ``strip=S``,
    ``wire=a`` directly), so N/S/a are plain renames. The only index that
    must be *reconstructed* is the XML's combined cassette-and-side index
    ``e`` (cassette k occupies XML e-planes {2k, 2k+1} -- see the sumo_xml.py
    module docstring), from the LUT's separate ``cassette`` and ``counter``
    columns.

    Parameters
    ----------
    e_split : {"2k+(1-counter)", "2k+counter"}
        Candidate reconstruction of e from (cassette, counter). Both give a
        clean 1:1 merge against the XML; "2k+(1-counter)" is the empirically
        verified winner (lower residual) -- see
        sumo_compare.compare_all_mappings and endcap_comparison_notes.md §4.

    Returns
    -------
    DataFrame with all original columns plus N (=module), S (=strip),
    a (=wire), e (reconstructed).
    """
    out = df.copy()
    out["N"] = out["module"]
    out["S"] = out["strip"]
    out["a"] = out["wire"]
    if e_split == "2k+(1-counter)":
        out["e"] = 2 * out["cassette"] + (1 - out["counter"])
    elif e_split == "2k+counter":
        out["e"] = 2 * out["cassette"] + out["counter"]
    else:
        raise ValueError(f"Unknown e_split: {e_split!r}")
    return out


def endcap_frame(df: pd.DataFrame, endcap: str) -> pd.DataFrame:
    """Filter to one endcap: 'forward' -> detID==8, 'rear' -> detID==9."""
    if endcap == "forward":
        det_id = DETID_FORWARD
    elif endcap == "rear":
        det_id = DETID_REAR
    else:
        raise ValueError(f"endcap must be 'forward' or 'rear', got {endcap!r}")
    return df[df["detID"] == det_id].reset_index(drop=True)


def available_sectors(df: pd.DataFrame) -> list[int]:
    """Sorted unique sector values present (generic over n_sectors=1 or 24)."""
    return sorted(int(s) for s in df["sector"].unique())


def summarize(df: pd.DataFrame) -> dict:
    """
    Summary counts for sanity-checking a loaded LUT (notebook §0).

    Returns a dict with the total row count, per-detID row counts,
    per-(detID, module) voxel counts, the sectors present, and the expected
    voxel count per module (512 * cassettes * n_sectors_present) for
    cross-checking against CASSETTES_PER_MODULE (imported from sumo_xml.py,
    not redefined here).
    """
    sectors = available_sectors(df)
    n_sectors_present = len(sectors)
    return {
        "n_rows": len(df),
        "by_detID": df.groupby("detID").size().to_dict(),
        "by_detID_module": df.groupby(["detID", "module"]).size().to_dict(),
        "sectors": sectors,
        "n_sectors_present": n_sectors_present,
        "expected_per_module": {
            N: 512 * c * n_sectors_present for N, c in CASSETTES_PER_MODULE.items()
        },
    }


# ---------------------------------------------------------------------------
# Self-test / usage demo
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    lut = load_lookup()
    print(f"Loaded {DEFAULT_LUT_PATH}")
    info = summarize(lut)
    print(f"Total rows: {info['n_rows']}")
    print(f"By detID: {info['by_detID']}")
    print(f"Sectors present: {info['sectors']}")
    print(f"By (detID, module): {info['by_detID_module']}")
    print(f"Expected per module (at {info['n_sectors_present']} sector(s)): "
          f"{info['expected_per_module']}")

    keyed = add_xml_key(lut)
    print("\nFirst 3 rows with XML key columns added:")
    print(keyed.head(3).to_string())
