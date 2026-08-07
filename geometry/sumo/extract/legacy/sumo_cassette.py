"""
sumo_cassette.py
----------------
Forward model and parameter extraction for a single SUMO cassette.

Mirrors the approach of geometry/surface/jalousie_grid.py but adapted for the
SUMO endcap geometry, which uses a LINEAR trapezoid (not an angular fan).

Geometry summary (derived empirically from POWTEXsumo.xml):
  - Strip pitch (constant) = 'strip_step' mm, measured face-centroid of
    hexahedra 'depth' dimension ≈ strip spacing in <location> data.
  - Wire pitch (constant) = 'wire_step' mm, measured from consecutive-a
    <location> spacing.
  - Gas-height dimension of a voxel increases LINEARLY with strip index S:
      gas_height(S) = gas_height_0 + gas_height_slope * S
  - Strip-arc dimension of a voxel increases LINEARLY with wire index a:
      strip_arc(a) = strip_arc_0 + strip_arc_slope * a
  - Both linear fits have residuals < 0.002 mm for all 5 module types.

All 5 SUMO module types (N=1..5) have DIFFERENT parameters — there is no
single shared cassette geometry. The parameters differ in strip_step,
wire_step, and the gas-bank trapezoid dimensions.

Coordinate convention (cassette-local frame):
  - Strip direction (S index): mostly along Geant4 x (beam-axis direction
    for the endcap). GLz_s = strip half-depth.
  - Wire direction (a index): mostly along Geant4 y (radial from beam axis).
    Gas half-width (in this direction) = GLx_s.
  - Side direction (e index): mostly along Geant4 z. Gas half-width = GLy_s.

Derived outer Al trapezoid half-dimensions (notation matching DetectorConfig.hh
conventions for Mantel, mapped to SUMO roles):
  Alz_s     : strip half-depth  (= n_strips * strip_step / 2)
  Alx1_s    : gas-height half-width at inner strip face (near face, S=0)
  Alx2_s    : gas-height half-width at outer strip face (far face, S=15)
  Aly1_s    : strip-arc half-width at inner wire face (near face, a=0)
  Aly2_s    : strip-arc half-width at outer wire face (far face, a=15)
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

# ── shared helpers from the surface comparison engine ─────────────────────────
# Import only the geometry-agnostic helpers; surface/ scripts are left untouched.
# (this file lives in geometry/sumo/extract/legacy/, so surface/ is three levels up)
_SURFACE_DIR = Path(__file__).parent.parent.parent.parent / "surface"
if str(_SURFACE_DIR) not in sys.path:
    sys.path.insert(0, str(_SURFACE_DIR))
from grid_compare import hexahedron_dims  # noqa: E402

if TYPE_CHECKING:
    from sumo_xml import SumoXML


# ── unit constants (mm = 1, same as Geant4 internal units) ────────────────────
MM = 1.0
UM = 1e-3   # micrometre in mm


# ── cathode-layer thicknesses (same as Mantel, from sumo_info.md) ─────────────
_ALTHICK: float = 300.0 * UM   # Al cathode layer thickness [mm]
_BTHICK: float  = 1.1  * UM   # B4C converter layer thickness [mm]

# Cathode half-widths (Mantel convention):
#   CathSubstrX1 = Althick/2,  CathConvX1 = Bthick/2
#   Active-gas offset = 2*CathConvX + 3*CathSubstrX = Bthick + 1.5*Althick
_CATH_STACK: float = _BTHICK + 1.5 * _ALTHICK  # ≈ 0.4511 mm

# Voxel depth gap (same -0.1 mm convention as MantelDetectorBuilder.cc:156)
_VOXEL_GAP: float = 0.1 * MM


# ── cassette parameter dataclass ──────────────────────────────────────────────

@dataclass
class SumoCassetteParams:
    """
    Parameters for a single SUMO cassette, extracted from POWTEXsumo.xml.

    All lengths in mm.  Derived from the cassette-local <location> centre
    data and the hexahedron face-centroid dimensions.

    Primary extraction (directly from data)
    ----------------------------------------
    N                  : SUMO module type (1–5)
    n_strips           : number of strip layers per cassette side (16)
    n_wires            : number of wire layers per cassette side (16)
    strip_step         : centre-to-centre pitch in strip (S) direction [mm]
    wire_step          : centre-to-centre pitch in wire (a) direction [mm]
    side_step          : centre-to-centre pitch in side (e) direction [mm]
    gas_height_0       : hex face-centroid gas_height at S=0, a=0, e=0 [mm]
    gas_height_slope   : d(gas_height)/dS [mm per strip]
    strip_arc_0        : hex face-centroid strip_arc at a=0, S=0, e=0 [mm]
    strip_arc_slope    : d(strip_arc)/da [mm per wire]
    depth_mean         : mean hex face-centroid depth across all voxels [mm]
    depth_std          : standard deviation of depth (should be < 0.02 mm) [mm]

    Derived outer Al dimensions (see module-level docstring for convention)
    -----------------------------------------------------------------------
    Alz_s              : strip half-depth [mm]   = n_strips * strip_step / 2
    Alx1_s, Alx2_s     : gas-height half-widths at near/far strip face [mm]
    Aly1_s, Aly2_s     : strip-arc half-widths at near/far wire face [mm]
    """

    # Primary
    N: int
    n_strips: int = 16
    n_wires: int = 16
    strip_step: float = 0.0
    wire_step: float = 0.0
    side_step: float = 0.0
    gas_height_0: float = 0.0
    gas_height_slope: float = 0.0
    strip_arc_0: float = 0.0
    strip_arc_slope: float = 0.0
    depth_mean: float = 0.0
    depth_std: float = 0.0

    # Derived (filled by _compute_outer_dims)
    Alz_s: float = 0.0
    Alx1_s: float = 0.0
    Alx2_s: float = 0.0
    Aly1_s: float = 0.0
    Aly2_s: float = 0.0

    def __post_init__(self):
        if self.strip_step > 0:
            self._compute_outer_dims()

    def _compute_outer_dims(self) -> None:
        """
        Back-calculate outer Al trapezoid half-dimensions from gas voxel measurements.

        Uses the same carve-out chain as MantelDetectorBuilder.cc:40–179:
          Gas → B-converter layer → Al haube
        Thicknesses: Althick = 300 µm, Bthick = 1.1 µm (same as Mantel).

        In SUMO's cassette-local orientation:
          - The strip direction (depth axis, pDz) spans 2 * Alz_s total
          - The gas_height direction (pDy) spans from Alx1_s to Alx2_s across depth
          - The strip_arc direction (pDx) spans from Aly1_s to Aly2_s across depth
        """
        n = self.n_strips

        # 1. Strip half-depth of gas volume
        #    izz_s = strip_step - gap (matches 'izz = 2*Gz/n - 0.1' inverted)
        izz_s = self.strip_step - _VOXEL_GAP
        Gz_s  = (izz_s + _VOXEL_GAP) * n / 2   # = strip_step * n / 2

        # 2. Back-calculate ixx (increment per voxel) and xx1 for each direction
        #    from the face-centroid relationships:
        #      gas_height(S_1) = xx1_s + (S_1 - 0.5) * ixx_s  [S_1 = 1-indexed strip]
        #    At S_1=1 (S=0):  gas_height_0 = xx1_s + 0.5 * ixx_s
        #    slope in S: d/d(S_1) = ixx_s  →  ixx_s = gas_height_slope
        ixx_s = self.gas_height_slope   # increment in gas_height dir per strip
        xx1_s = self.gas_height_0 - 0.5 * ixx_s
        # xx2 from the Jalousie formula:  ixx = (xx2 - xx1) / (2 * n)
        xx2_s = xx1_s + 2 * n * ixx_s

        # Recover gas half-widths (add back cathode stack offset)
        Gx1_s = xx1_s + _CATH_STACK
        Gx2_s = xx2_s + _CATH_STACK

        # Taper angle in gas_height direction
        theta_gx = math.atan((Gx2_s - Gx1_s) / (2.0 * Gz_s)) if Gz_s > 0 else 0.0
        cos_gx   = math.cos(theta_gx) if theta_gx != 0.0 else 1.0

        # Add converter and haube layers
        Bx1_s  = Gx1_s + _BTHICK  / cos_gx
        Bx2_s  = Gx2_s + _BTHICK  / cos_gx
        Alx1_s = Bx1_s + _ALTHICK / cos_gx
        Alx2_s = Bx2_s + _ALTHICK / cos_gx

        # 3. Identical chain for the strip_arc direction
        #    strip_arc(a_1) = xx1_a + (a_1 - 0.5) * ixx_a  [a_1 = 1-indexed wire]
        #    At a_1=1 (a=0):  strip_arc_0 = xx1_a + 0.5 * ixx_a
        ixx_a = self.strip_arc_slope
        xx1_a = self.strip_arc_0 - 0.5 * ixx_a
        xx2_a = xx1_a + 2 * self.n_wires * ixx_a

        Gy1_s = xx1_a + _CATH_STACK
        Gy2_s = xx2_a + _CATH_STACK

        theta_gy = math.atan((Gy2_s - Gy1_s) / (2.0 * Gz_s)) if Gz_s > 0 else 0.0
        cos_gy   = math.cos(theta_gy) if theta_gy != 0.0 else 1.0

        By1_s  = Gy1_s + _BTHICK  / cos_gy
        By2_s  = Gy2_s + _BTHICK  / cos_gy
        Aly1_s = By1_s + _ALTHICK / cos_gy
        Aly2_s = By2_s + _ALTHICK / cos_gy

        # 4. Depth half-length (all three layers add in strip direction)
        Bz_s  = Gz_s  + _BTHICK
        Alz_s = Bz_s  + _ALTHICK

        # Store
        self.Alz_s  = Alz_s
        self.Alx1_s = Alx1_s
        self.Alx2_s = Alx2_s
        self.Aly1_s = Aly1_s
        self.Aly2_s = Aly2_s

    # ── forward model ──────────────────────────────────────────────────────

    def predicted_gas_height(self, S: int | np.ndarray) -> np.ndarray:
        """
        Predicted hexahedron gas_height at strip index S (0-indexed).
        Linear model: gas_height = gas_height_0 + gas_height_slope * S
        """
        return np.asarray(self.gas_height_0 + self.gas_height_slope * S, dtype=float)

    def predicted_strip_arc(self, a: int | np.ndarray) -> np.ndarray:
        """
        Predicted hexahedron strip_arc at wire index a (0-indexed).
        Linear model: strip_arc = strip_arc_0 + strip_arc_slope * a
        """
        return np.asarray(self.strip_arc_0 + self.strip_arc_slope * a, dtype=float)

    def predicted_depth(self) -> float:
        """Predicted voxel depth (constant = strip_step)."""
        return self.depth_mean

    def print_summary(self) -> None:
        """Print a human-readable summary of the cassette parameters."""
        print(f"SUMO{self.N} cassette parameters:")
        print(f"  Pitches:       strip={self.strip_step:.4f} mm, "
              f"wire={self.wire_step:.4f} mm, side={self.side_step:.4f} mm")
        print(f"  gas_height:    {self.gas_height_0:.4f} + {self.gas_height_slope:.5f}·S mm  "
              f"(S=0..15 → {self.gas_height_0:.3f}..{self.predicted_gas_height(15):.3f} mm)")
        print(f"  strip_arc:     {self.strip_arc_0:.4f} + {self.strip_arc_slope:.5f}·a mm  "
              f"(a=0..15 → {self.strip_arc_0:.3f}..{self.predicted_strip_arc(15):.3f} mm)")
        print(f"  depth:         {self.depth_mean:.4f} ± {self.depth_std:.4f} mm")
        print(f"  Derived Al dims:")
        print(f"    Alz_s  = {self.Alz_s:.3f} mm  (strip half-depth)")
        print(f"    Alx1_s = {self.Alx1_s:.3f} mm, Alx2_s = {self.Alx2_s:.3f} mm  (gas_height direction)")
        print(f"    Aly1_s = {self.Aly1_s:.3f} mm, Aly2_s = {self.Aly2_s:.3f} mm  (strip_arc direction)")


# ── extraction from XML data ──────────────────────────────────────────────────

def extract_params(xml: "SumoXML", N: int, n_strips: int = 16, n_wires: int = 16,
                   n_sample_strips: int = 16, n_sample_wires: int = 16,
                   cassette_k: int = 0) -> SumoCassetteParams:
    """
    Extract SumoCassetteParams for SUMO module N from the parsed XML.

    Uses cassette k=0 (the first cassette in the module, e-planes {0,1}).
    The e=0 side is used for pitch measurements; hexahedra from all strips
    and wires are sampled for the linear fits.

    Parameters
    ----------
    xml : SumoXML
        Parsed SUMO IDF data.
    N : int
        Module type (1–5).
    n_strips, n_wires : int
        Nominal strip/wire counts per cassette side (both 16 for all SUMO types).
    n_sample_strips, n_sample_wires : int
        How many strips/wires to sample for the shape linear fits.
    cassette_k : int
        Which cassette to use (0-indexed within the module type).

    Returns
    -------
    SumoCassetteParams with all primary fields set and outer Al dims derived.
    """
    e0 = 2 * cassette_k    # e-plane for the "first" cathode side
    locs = xml.locations
    module_locs_e0 = locs[(locs["N"] == N) & (locs["e"] == e0)]

    # 1. Strip pitch: mean 3-D step between consecutive S values at a=0
    s0_locs = module_locs_e0[module_locs_e0["a"] == 0].sort_values("S").reset_index(drop=True)
    step_vecs = s0_locs[["x_mm", "y_mm", "z_mm"]].diff().dropna().values
    strip_step = float(np.mean(np.linalg.norm(step_vecs, axis=1)))

    # 2. Wire pitch: mean 3-D step between consecutive a values at S=0
    a0_locs = module_locs_e0[module_locs_e0["S"] == 0].sort_values("a").reset_index(drop=True)
    wire_vecs = a0_locs[["x_mm", "y_mm", "z_mm"]].diff().dropna().values
    wire_step = float(np.mean(np.linalg.norm(wire_vecs, axis=1)))

    # 3. Side pitch: mean 3-D step between consecutive e values at S=0, a=0
    side_locs = (locs[(locs["N"] == N) & (locs["S"] == 0) & (locs["a"] == 0)]
                 .sort_values("e").reset_index(drop=True))
    side_vecs = side_locs[["x_mm", "y_mm", "z_mm"]].diff().dropna().values
    side_step = float(np.mean(np.linalg.norm(side_vecs, axis=1))) if len(side_vecs) else 0.0

    # 4. Hexahedron shape fits
    S_vals = np.arange(n_sample_strips)
    a_vals = np.arange(n_sample_wires)

    # gas_height vs S at a=0, e=e0
    gas_heights = np.array([
        hexahedron_dims(xml.corners_array(N, int(S), 0, int(e0)))["gas_height"]
        for S in S_vals
    ])
    gas_slope, gas_intercept = np.polyfit(S_vals, gas_heights, 1)
    # intercept here is at S=0 (gas_height_0)
    gas_height_0     = float(gas_intercept)
    gas_height_slope = float(gas_slope)

    # strip_arc vs a at S=0, e=e0
    strip_arcs = np.array([
        hexahedron_dims(xml.corners_array(N, 0, int(a), int(e0)))["strip_arc"]
        for a in a_vals
    ])
    arc_slope, arc_intercept = np.polyfit(a_vals, strip_arcs, 1)
    strip_arc_0     = float(arc_intercept)
    strip_arc_slope = float(arc_slope)

    # depth: sample all (S, a) combinations and compute mean/std
    depths = np.array([
        hexahedron_dims(xml.corners_array(N, int(S), int(a), int(e0)))["depth"]
        for S in S_vals
        for a in a_vals
    ])
    depth_mean = float(np.mean(depths))
    depth_std  = float(np.std(depths))

    params = SumoCassetteParams(
        N=N,
        n_strips=n_strips,
        n_wires=n_wires,
        strip_step=strip_step,
        wire_step=wire_step,
        side_step=side_step,
        gas_height_0=gas_height_0,
        gas_height_slope=gas_height_slope,
        strip_arc_0=strip_arc_0,
        strip_arc_slope=strip_arc_slope,
        depth_mean=depth_mean,
        depth_std=depth_std,
    )
    return params


# ── comparison helpers ────────────────────────────────────────────────────────

def shape_comparison(params: SumoCassetteParams, xml: "SumoXML",
                     cassette_k: int = 0) -> pd.DataFrame:
    """
    Compare forward-model predictions to XML hexahedron face-centroid dimensions
    for all 16×16 voxels in cassette k of SUMO{N}.

    Dimension mapping:
      depth      → params.depth_mean  (constant)
      gas_height → params.predicted_gas_height(S)
      strip_arc  → params.predicted_strip_arc(a)

    Returns a DataFrame with columns:
      S, a, xml_depth, xml_gas_height, xml_strip_arc,
      cpp_depth, cpp_gas_height, cpp_strip_arc,
      ratio_depth, ratio_gas_height, ratio_strip_arc
    """
    N = params.N
    e0 = 2 * cassette_k
    rows = []
    for S in range(params.n_strips):
        for a in range(params.n_wires):
            try:
                corners = xml.corners_array(N, S, a, e0)
            except KeyError:
                continue
            d = hexahedron_dims(corners)
            cpp_gh  = params.predicted_gas_height(S)
            cpp_sa  = params.predicted_strip_arc(a)
            cpp_dep = params.depth_mean

            def ratio(xml_val, cpp_val):
                return xml_val / cpp_val if abs(cpp_val) > 1e-12 else float("nan")

            rows.append({
                "S": S, "a": a,
                "xml_depth":      d["depth"],
                "xml_gas_height": d["gas_height"],
                "xml_strip_arc":  d["strip_arc"],
                "cpp_depth":      cpp_dep,
                "cpp_gas_height": cpp_gh,
                "cpp_strip_arc":  cpp_sa,
                "ratio_depth":      ratio(d["depth"],      cpp_dep),
                "ratio_gas_height": ratio(d["gas_height"], float(cpp_gh)),
                "ratio_strip_arc":  ratio(d["strip_arc"],  float(cpp_sa)),
            })
    return pd.DataFrame(rows)


def pitch_comparison(params: SumoCassetteParams, xml: "SumoXML",
                     cassette_k: int = 0) -> dict[str, float]:
    """
    Compare cassette-local <location> pitch values to model predictions.

    Returns a dict with:
      xml_strip_step, xml_wire_step, xml_side_step  (from location data)
      cpp_strip_step, cpp_wire_step, cpp_side_step  (from params)
      ratio_strip, ratio_wire, ratio_side
    """
    N = params.N
    e0 = 2 * cassette_k
    locs = xml.locations
    e0_locs = locs[(locs["N"] == N) & (locs["e"] == e0)]

    # Strip pitch at a=0
    s0 = e0_locs[e0_locs["a"] == 0].sort_values("S").reset_index(drop=True)
    xml_strip = float(np.mean(np.linalg.norm(
        s0[["x_mm", "y_mm", "z_mm"]].diff().dropna().values, axis=1)))

    # Wire pitch at S=0
    a0 = e0_locs[e0_locs["S"] == 0].sort_values("a").reset_index(drop=True)
    xml_wire = float(np.mean(np.linalg.norm(
        a0[["x_mm", "y_mm", "z_mm"]].diff().dropna().values, axis=1)))

    # Side pitch at S=0, a=0
    sa0 = (locs[(locs["N"] == N) & (locs["S"] == 0) & (locs["a"] == 0)]
           .sort_values("e").reset_index(drop=True))
    side_vecs = sa0[["x_mm", "y_mm", "z_mm"]].diff().dropna().values
    xml_side = float(np.mean(np.linalg.norm(side_vecs, axis=1))) if len(side_vecs) else 0.0

    def r(a, b): return a / b if abs(b) > 1e-12 else float("nan")
    return {
        "xml_strip_step": xml_strip, "cpp_strip_step": params.strip_step,
        "ratio_strip":    r(xml_strip, params.strip_step),
        "xml_wire_step":  xml_wire,  "cpp_wire_step":  params.wire_step,
        "ratio_wire":     r(xml_wire, params.wire_step),
        "xml_side_step":  xml_side,  "cpp_side_step":  params.side_step,
        "ratio_side":     r(xml_side, params.side_step),
    }


# ── extract all 5 module types ────────────────────────────────────────────────

def extract_all_params(xml: "SumoXML") -> dict[int, SumoCassetteParams]:
    """Extract SumoCassetteParams for all 5 SUMO module types."""
    return {N: extract_params(xml, N) for N in range(1, 6)}


# ── Self-test / usage demo ────────────────────────────────────────────────────
if __name__ == "__main__":
    # POWTEXsumo.xml / sumo_xml.py live in extract/ (this file was archived one
    # level deeper, into extract/legacy/, when extract/ was reworked — see
    # ../endcap_geometry.md and legacy/README.md).
    _xml_path = Path(__file__).parent.parent / "POWTEXsumo.xml"
    print(f"Loading {_xml_path} …")

    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "sumo_xml", Path(__file__).parent.parent / "sumo_xml.py"
    )
    sumo_xml_mod = importlib.util.module_from_spec(spec)  # type: ignore[arg-type]
    spec.loader.exec_module(sumo_xml_mod)  # type: ignore[union-attr]
    SumoXML = sumo_xml_mod.SumoXML

    xml = SumoXML(_xml_path)
    all_params = extract_all_params(xml)

    print("\n" + "=" * 70)
    print("SUMO cassette parameters — all 5 module types")
    print("=" * 70)
    for N, p in all_params.items():
        print()
        p.print_summary()

    print("\n" + "=" * 70)
    print("Self-consistency: shape comparison (median ratios)")
    print("=" * 70)
    print(f"{'Module':<8} {'median_ratio_depth':>20} {'ratio_gas_h':>14} {'ratio_strip_arc':>17}")
    for N, p in all_params.items():
        df = shape_comparison(p, xml)
        rD = df["ratio_depth"].median()
        rG = df["ratio_gas_height"].median()
        rA = df["ratio_strip_arc"].median()
        print(f"SUMO{N}   {rD:>20.5f} {rG:>14.5f} {rA:>17.5f}")
