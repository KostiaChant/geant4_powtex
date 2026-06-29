"""
sumo_compare.py
----------------
World-centre placement comparison, index-mapping resolution, and as-built
shape verification for the SUMO endcap detectors: cross-checks the C++
Geant4 output (SumoLookupTablePowtex.txt) against the reference Mantid IDF
(POWTEXsumo.xml), transformed to world coordinates via sumo_placement.to_world.

This module is the SUMO analogue of geometry/surface/grid_compare.py, but
focuses on what is NOT already covered by the existing Step-1/2 tooling:

  - sumo_cassette.py already compares XML hexahedra to the analytic cassette
    forward model in the CASSETTE-LOCAL frame (shape_comparison,
    pitch_comparison) -- reused here unchanged, not reimplemented.
  - This module adds the WORLD-FRAME placement comparison (LUT vs to_world),
    which is new: it tests the EndcapDetectorBuilder's per-cassette (R, t)
    placement -- read directly from POWTEXsumo.xml via Kabsch SVD into
    SumoModuleConfig::placement[] (Steps 6-8; this replaced the earlier analytic
    R_cass = Rz(phi_k)*Ry(strip_tilt)*Rz(-90deg) reconstruction) -- plus the
    per-sector Rz(-phi_i) (and the rear-endcap Ry(180deg) flip), not just the
    cassette's internal voxel grid.
  - It also adds an AS-BUILT shape check (asbuilt_side_width) that models the
    side-direction gas width SumoVoxelGrid actually builds: the bilinear
    StripArc(S,a) reduced by gas_side_margin. (The Step-7 build removed the old
    central-cathode clamp; sumo_cassette.py's shape_comparison models neither.)

Key simplification vs the Mantel comparison: the C++ LUT and
sumo_placement.to_world(XML) are BOTH already expressed in the same world
frame (beam=z, up=y, sample at origin), so a direct per-voxel Euclidean
residual is the primary, reliable metric here. In the Mantel comparison
(geometry/surface/comparison_notes.md §6), Kabsch alignment was needed only
as a diagnostic because the C++ LUT and XML <location> data were in
different frames (world vs segment-local); that limitation does not apply
here, so kabsch_sanity() is run only as a SANITY check -- a near-identity
fit is expected, and a residual a rigid fit cannot remove confirms a genuine
per-voxel discrepancy rather than a frame offset.

All values in mm unless noted.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# sumo_xml.py / sumo_placement.py / sumo_cassette.py live in geometry/sumo/extract/
# (this file is in geometry/sumo/verify/) -- they are the extraction-side tooling
# that this verification module reuses unchanged.
_EXTRACT_DIR = Path(__file__).resolve().parent.parent / "extract"
if str(_EXTRACT_DIR) not in sys.path:
    sys.path.insert(0, str(_EXTRACT_DIR))
from sumo_xml import SumoXML  # noqa: E402
from sumo_placement import to_world, phi_angles  # noqa: E402
from sumo_cassette import (  # noqa: E402
    extract_all_params,
    pitch_comparison,
    shape_comparison,
)

from sumo_lookup import (
    DEFAULT_LUT_PATH,
    add_xml_key,
    available_sectors,
    endcap_frame,
    load_lookup,
)

# ── shared helpers from the surface comparison engine (same pattern as
#    sumo_cassette.py: import only the geometry-agnostic pieces) ──────────────
# (this file lives in geometry/sumo/verify/, so surface/ is two levels up)
_SURFACE_DIR = Path(__file__).parent.parent.parent / "surface"
if str(_SURFACE_DIR) not in sys.path:
    sys.path.insert(0, str(_SURFACE_DIR))
from grid_compare import _kabsch, hexahedron_dims  # noqa: E402

DEFAULT_XML_PATH = _EXTRACT_DIR / "POWTEXsumo.xml"
DEFAULT_PARAMS_JSON_PATH = _EXTRACT_DIR / "sumo_cassette_params.json"


# ---------------------------------------------------------------------------
# Sector <-> phi index
# ---------------------------------------------------------------------------

def sector_to_phi_idx(sector: int) -> int:
    """
    Map the LUT's 1-based phi sector (EndcapDetectorBuilder.cc: `i + 1`) to
    the 0-based phi_idx used by sumo_placement.to_world() / phi_angles().
    Works for n_sectors=1 (sector 1 -> phi_idx 0, phi=-60 deg) or 24.
    """
    return sector - 1


def phi_deg_for_sector(sector: int) -> float:
    """World phi angle [deg] (phi_start + phi_idx*phi_step) for a LUT sector."""
    return float(phi_angles()[sector_to_phi_idx(sector)])


# ---------------------------------------------------------------------------
# Core world-centre residual
# ---------------------------------------------------------------------------

def world_residuals(
    lut: pd.DataFrame,
    xml: SumoXML,
    *,
    endcap: str = "forward",
    e_split: str = "2k+(1-counter)",
    strip_flip: bool = False,
    wire_flip: bool = False,
    sectors: list[int] | None = None,
    cache: dict[tuple[str, int], pd.DataFrame] | None = None,
) -> pd.DataFrame:
    """
    Merge LUT voxel centres (one endcap) against XML voxel centres
    transformed to world coordinates via sumo_placement.to_world, and compute
    per-voxel residuals.

    Parameters
    ----------
    endcap : {"forward", "rear"}
        Which endcap's LUT rows to use (detID 8 / 9). Internally mapped to
        to_world's {"forward", "backward"} convention.
    e_split, strip_flip, wire_flip
        Index-mapping hypothesis to test (see add_xml_key and
        compare_all_mappings). Defaults are the empirically verified winner
        (no flips needed in either direction).
    sectors
        Restrict to these LUT sector values; None = all sectors present.
    cache
        Optional dict memoizing to_world() calls keyed by (to_world_endcap,
        phi_idx), shared across repeated calls (e.g. from
        compare_all_mappings) so the 24 rotations are computed at most once
        each regardless of how many e_split/flip hypotheses are tested.

    Returns
    -------
    DataFrame, one row per matched voxel, columns:
        detID, sector, phi_idx, module, cassette, strip, wire, counter, e,
        x_lut, y_lut, z_lut, x_xml, y_xml, z_xml,
        dx, dy, dz, d (Euclidean residual),
        r_lut, r_xml, dr (radial residual), dz_signed, dphi_deg (azimuthal).
    """
    if cache is None:
        cache = {}
    to_world_endcap = "backward" if endcap == "rear" else "forward"

    lut_e = endcap_frame(lut, endcap)
    if sectors is None:
        sectors = available_sectors(lut_e)
    lut_e = lut_e[lut_e["sector"].isin(sectors)]

    keyed = add_xml_key(lut_e, e_split=e_split)
    # Overwrite the (otherwise unused beyond this merge) S/a aliases with the
    # flip hypothesis being tested; the original LUT 'strip'/'wire' columns
    # are untouched and used for all later aggregation/plotting.
    keyed["S"] = (15 - keyed["strip"]) if strip_flip else keyed["strip"]
    keyed["a"] = (15 - keyed["wire"]) if wire_flip else keyed["wire"]

    parts = []
    for sector in sectors:
        sub = keyed[keyed["sector"] == sector]
        if sub.empty:
            continue
        phi_idx = sector_to_phi_idx(sector)
        cache_key = (to_world_endcap, phi_idx)
        if cache_key not in cache:
            cache[cache_key] = to_world(xml.locations, endcap=to_world_endcap, phi_idx=phi_idx)
        xml_w = cache[cache_key]
        merged = sub.merge(xml_w, on=["N", "S", "a", "e"], how="inner")
        parts.append(merged)

    if not parts:
        return pd.DataFrame()

    out = pd.concat(parts, ignore_index=True)
    out = out.rename(columns={
        "x": "x_lut", "y": "y_lut", "z": "z_lut",
        "x_mm": "x_xml", "y_mm": "y_xml", "z_mm": "z_xml",
    })

    out["dx"] = out["x_lut"] - out["x_xml"]
    out["dy"] = out["y_lut"] - out["y_xml"]
    out["dz"] = out["z_lut"] - out["z_xml"]
    out["d"] = np.sqrt(out["dx"] ** 2 + out["dy"] ** 2 + out["dz"] ** 2)
    out["r_lut"] = np.hypot(out["x_lut"], out["y_lut"])
    out["r_xml"] = np.hypot(out["x_xml"], out["y_xml"])
    out["dr"] = out["r_lut"] - out["r_xml"]
    out["dz_signed"] = out["dz"]
    phi_lut = np.degrees(np.arctan2(out["y_lut"], out["x_lut"]))
    phi_xml = np.degrees(np.arctan2(out["y_xml"], out["x_xml"]))
    out["dphi_deg"] = phi_lut - phi_xml

    cols = ["detID", "sector", "phi_idx", "module", "cassette", "strip", "wire",
            "counter", "e", "x_lut", "y_lut", "z_lut", "x_xml", "y_xml", "z_xml",
            "dx", "dy", "dz", "d", "r_lut", "r_xml", "dr", "dz_signed", "dphi_deg"]
    return out[cols]


# ---------------------------------------------------------------------------
# Index-mapping resolution (SUMO analogue of grid_compare.compare_all_folds)
# ---------------------------------------------------------------------------

def compare_all_mappings(
    lut: pd.DataFrame,
    xml: SumoXML,
    *,
    endcap: str = "forward",
    sectors: list[int] | None = None,
) -> pd.DataFrame:
    """
    Sweep index-mapping candidates (the cassette/side -> e reconstruction,
    plus strip- and wire-direction flip hypotheses) and report residual
    statistics, so the best mapping can be picked automatically. SUMO
    analogue of grid_compare.compare_all_folds.

    Empirically (see endcap_comparison_notes.md §4): e_split="2k+(1-counter)"
    with no flips wins decisively. Unlike the Mantel fold test, the flip
    hypotheses here are NOT weakly discriminating -- a wrong strip_flip or
    wire_flip raises the median residual from sub-mm to 60-150 mm -- only
    the counter/e-parity choice is genuinely close (~0.5 vs ~9.8 mm).

    Returns a DataFrame sorted by median_d ascending (row 0 = best mapping),
    columns: endcap, e_split, strip_flip, wire_flip, n_matched, n_expected,
    median_d, mean_d, p95_d, max_d.
    """
    base = endcap_frame(lut, endcap)
    if sectors is not None:
        base = base[base["sector"].isin(sectors)]
    n_expected = len(base)

    cache: dict = {}
    rows = []
    for e_split in ("2k+(1-counter)", "2k+counter"):
        for strip_flip in (False, True):
            for wire_flip in (False, True):
                res = world_residuals(
                    lut, xml, endcap=endcap, e_split=e_split,
                    strip_flip=strip_flip, wire_flip=wire_flip,
                    sectors=sectors, cache=cache,
                )
                rows.append({
                    "endcap": endcap,
                    "e_split": e_split,
                    "strip_flip": strip_flip,
                    "wire_flip": wire_flip,
                    "n_matched": len(res),
                    "n_expected": n_expected,
                    "median_d": float(res["d"].median()) if len(res) else float("nan"),
                    "mean_d": float(res["d"].mean()) if len(res) else float("nan"),
                    "p95_d": float(res["d"].quantile(0.95)) if len(res) else float("nan"),
                    "max_d": float(res["d"].max()) if len(res) else float("nan"),
                })
    return pd.DataFrame(rows).sort_values("median_d").reset_index(drop=True)


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------

def aggregate_by_module(res: pd.DataFrame) -> pd.DataFrame:
    """Per-module-type residual summary (median/mean/max d, median dr/dz/dphi)."""
    return res.groupby("module").agg(
        n=("d", "size"),
        median_d=("d", "median"),
        mean_d=("d", "mean"),
        max_d=("d", "max"),
        median_dr=("dr", "median"),
        median_dz=("dz_signed", "median"),
        median_dphi_deg=("dphi_deg", "median"),
    ).reset_index()


def aggregate_by_sector(res: pd.DataFrame) -> pd.DataFrame:
    """Per-phi-sector residual summary (one row if the LUT has a single sector)."""
    return res.groupby("sector").agg(
        n=("d", "size"),
        median_d=("d", "median"),
        mean_d=("d", "mean"),
        max_d=("d", "max"),
    ).reset_index()


def aggregate_by_strip(res: pd.DataFrame) -> pd.DataFrame:
    """
    Median residual grouped by (module, strip index). With the per-cassette
    (R, t) table the former strip-tilt fan signature (large at S=0/15, small at
    the centre) is gone; what remains is the sub-mm per-voxel floor of the
    bilinear StripArc + linear GasHeight voxel model -- see
    endcap_comparison_notes.md §12-§13.
    """
    return res.groupby(["module", "strip"]).agg(
        n=("d", "size"),
        median_d=("d", "median"),
        median_dr=("dr", "median"),
    ).reset_index()


def radial_quantification(res: pd.DataFrame) -> pd.DataFrame:
    """
    Per-module inner (S=0) / outer (S=15) radius from the LUT vs the XML
    (via to_world), with absolute and percent differences.

    This is the metric that replaces PLAN.md's unverified risk-table entry
    "outer radii ~7% short" with measured numbers: the measured ratio is
    0.99-1.00 for all modules (see endcap_comparison_notes.md §7) -- radii
    were never the dominant discrepancy, and the placement residual itself is
    now sub-mm (§12-§13).
    """
    rows = []
    for N, g in res.groupby("module"):
        inner = g[g["strip"] == g["strip"].min()]
        outer = g[g["strip"] == g["strip"].max()]
        r_in_lut, r_in_xml = inner["r_lut"].mean(), inner["r_xml"].mean()
        r_out_lut, r_out_xml = outer["r_lut"].mean(), outer["r_xml"].mean()
        rows.append({
            "module": N,
            "r_inner_lut": r_in_lut, "r_inner_xml": r_in_xml,
            "r_inner_diff_mm": r_in_lut - r_in_xml,
            "r_inner_ratio": r_in_lut / r_in_xml if r_in_xml else float("nan"),
            "r_outer_lut": r_out_lut, "r_outer_xml": r_out_xml,
            "r_outer_diff_mm": r_out_lut - r_out_xml,
            "r_outer_ratio": r_out_lut / r_out_xml if r_out_xml else float("nan"),
        })
    return pd.DataFrame(rows).sort_values("module").reset_index(drop=True)


# ---------------------------------------------------------------------------
# As-built side-width check (current build: bilinear StripArc minus gas_side_margin)
# ---------------------------------------------------------------------------

def _strip_arc_bilinear(S, a, coeffs: dict) -> float:
    """Full-width bilinear strip_arc(S,a) = b0 + bS*S + ba*a + bSa*S*a."""
    return coeffs["b0"] + coeffs["bS"] * S + coeffs["ba"] * a + coeffs["bSa"] * S * a


def _load_default_params_json() -> dict:
    with open(DEFAULT_PARAMS_JSON_PATH) as f:
        return json.load(f)


def asbuilt_side_width(
    xml: SumoXML,
    cassette_params_json: dict | None = None,
    gas_side_margin_outer: float = 0.60,
    gas_side_margin_inner: float = 0.01,
) -> pd.DataFrame:
    """
    Compare the XML hexahedron strip_arc (side-direction extent) to (a) the
    bilinear model fitted in Step 1, and (b) the AS-BUILT value the current
    C++ SumoVoxelGrid constructs.

    Since the Stage-1 gas-recovery change (plan_gas_recovery.md) the side carve
    is ASYMMETRIC: the inner (cathode-facing) face abuts its own B4C converter
    (recovered) and only the outer (neighbour-facing) face keeps the
    overlap-limited wall margin. SumoVoxelGrid::Build constructs (see the
    dx1/dx2 lines, the inner face is held flat by the per-side trap x-tilt):

        as_built_full = bilinear(S, a) - gas_side_margin_inner - gas_side_margin_outer

    with gas_side_margin_outer = SumoConfig::gas_side_margin_outer (0.60 mm,
    neighbour/haube clearance) and gas_side_margin_inner =
    SumoConfig::gas_side_margin_inner (0.01 mm, cathode clearance epsilon). The
    inner recovery roughly halves the as-built gas loss vs the previous
    symmetric 2*0.60 mm carve (see endcap_comparison_notes.md §15).

    This isolates the side-width shape from the placement residual
    (world_residuals): the bilinear PARAMETERS match the XML almost exactly
    (ratio_xml_over_bilinear ~ 1.000 for all modules), and the as-built gas is
    that same width minus the asymmetric margins (ratio_xml_over_asbuilt slightly
    > 1).

    Parameters
    ----------
    gas_side_margin_outer, gas_side_margin_inner : float
        Must match include/DetectorConfig.hh SumoConfig::gas_side_margin_outer /
        gas_side_margin_inner (mm).

    Returns a DataFrame with one row per (module, strip, wire), columns:
        module, strip, wire, xml_strip_arc, bilinear_strip_arc,
        asbuilt_strip_arc, ratio_xml_over_bilinear, ratio_xml_over_asbuilt,
        margin_loss_frac.
    """
    if cassette_params_json is None:
        cassette_params_json = _load_default_params_json()

    margin_total = gas_side_margin_inner + gas_side_margin_outer
    rows = []
    for N in range(1, 6):
        key = f"SUMO{N}"
        coeffs = cassette_params_json[key]["strip_arc_bilinear"]
        for S in range(16):
            for a in range(16):
                xml_arc = hexahedron_dims(xml.corners_array(N, S, a, 0))["strip_arc"]
                bilinear_full = _strip_arc_bilinear(S, a, coeffs)
                asbuilt_full = bilinear_full - margin_total
                rows.append({
                    "module": N, "strip": S, "wire": a,
                    "xml_strip_arc": xml_arc,
                    "bilinear_strip_arc": bilinear_full,
                    "asbuilt_strip_arc": asbuilt_full,
                    "ratio_xml_over_bilinear": xml_arc / bilinear_full if bilinear_full else float("nan"),
                    "ratio_xml_over_asbuilt": xml_arc / asbuilt_full if asbuilt_full else float("nan"),
                    "margin_loss_frac": (margin_total / bilinear_full) if bilinear_full else float("nan"),
                })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Kabsch sanity check
# ---------------------------------------------------------------------------

def kabsch_sanity(res: pd.DataFrame) -> dict:
    """
    Rigid-fit LUT -> XML over the matched world-frame points and report the
    residual rotation/translation.

    Unlike the Mantel (different frames; see
    geometry/surface/comparison_notes.md §6), the LUT and to_world(XML) here
    are BOTH already in the world frame, so R ~ I and |t| ~ 0 are EXPECTED.
    A rigid fit that still leaves a residual confirms the discrepancy is a
    genuine per-voxel shape error (the sub-mm voxel-model floor), not a frame
    offset or a residual bulk rotation -- with the per-cassette (R, t) table
    the fit is now essentially the identity (R ~ I, |t| ~ 0).
    """
    A = res[["x_lut", "y_lut", "z_lut"]].to_numpy()
    B = res[["x_xml", "y_xml", "z_xml"]].to_numpy()
    R, t, residuals = _kabsch(A, B)
    cos_angle = np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0)
    return {
        "R": R,
        "t": t,
        "rot_angle_deg": float(np.degrees(np.arccos(cos_angle))),
        "translation_norm_mm": float(np.linalg.norm(t)),
        "median_residual_before": float(res["d"].median()),
        "median_residual_after": float(np.median(residuals)),
        "max_residual_after": float(np.max(residuals)),
    }


# ---------------------------------------------------------------------------
# Pass/fail summary
# ---------------------------------------------------------------------------

def _summarize_pass_fail(
    by_module: dict[str, pd.DataFrame],
    radial: dict[str, pd.DataFrame],
    cassette_shape: dict[int, pd.DataFrame],
    cassette_pitch: dict[int, dict],
    asbuilt_side: pd.DataFrame,
) -> pd.DataFrame:
    """
    Build the pass/fail table (notebook §6). Thresholds, per
    endcap_comparison_notes.md:
      world-centre median residual         < 2 mm
      inner/outer radius ratio              within 2%
      cassette depth / gas_height ratio     within 2%  (reused, cassette-local)
      strip_arc bilinear-vs-XML ratio       within 2%  (parameter fidelity)
      strip/wire/side pitch ratio           within 1%
    The as-built side-width ratio is reported as an informational finding, not
    gated against a threshold: the gas_side_margin intentionally trims a few
    percent of active gas as a physical wall clearance (see
    endcap_comparison_notes.md §14).
    """
    rows: list[dict] = []

    def add(endcap, module, metric, value, threshold, passed):
        rows.append({"endcap": endcap, "module": module, "metric": metric,
                     "value": value, "threshold": threshold, "pass": passed})

    for endcap, bm in by_module.items():
        for _, r in bm.iterrows():
            add(endcap, int(r["module"]), "world_centre_median_d_mm",
                float(r["median_d"]), 2.0, bool(r["median_d"] < 2.0))

    for endcap, rad in radial.items():
        for _, r in rad.iterrows():
            for face, col in [("inner", "r_inner_ratio"), ("outer", "r_outer_ratio")]:
                v = float(r[col])
                add(endcap, int(r["module"]), f"radius_{face}_ratio", v, 0.02,
                    abs(v - 1.0) < 0.02)

    for N, sc in cassette_shape.items():
        for metric, col in [("depth", "ratio_depth"), ("gas_height", "ratio_gas_height")]:
            v = float(sc[col].median())
            add("n/a", N, f"cassette_{metric}_ratio", v, 0.02, abs(v - 1.0) < 0.02)

    for N, pc in cassette_pitch.items():
        for axis in ("strip", "wire", "side"):
            v = float(pc[f"ratio_{axis}"])
            add("n/a", N, f"pitch_{axis}_ratio", v, 0.01, abs(v - 1.0) < 0.01)

    bilinear_ratio = asbuilt_side.groupby("module")["ratio_xml_over_bilinear"].median()
    for N, v in bilinear_ratio.items():
        add("n/a", int(N), "strip_arc_bilinear_ratio", float(v), 0.02, abs(float(v) - 1.0) < 0.02)

    asbuilt_ratio = asbuilt_side.groupby("module")["ratio_xml_over_asbuilt"].median()
    for N, v in asbuilt_ratio.items():
        add("n/a", int(N), "strip_arc_asbuilt_ratio (informational)",
            float(v), float("nan"), None)

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Orchestrator
# ---------------------------------------------------------------------------

def run_full_comparison(
    lut_path: str | Path | None = None,
    xml_path: str | Path | None = None,
    *,
    endcaps: tuple[str, ...] = ("forward", "rear"),
    sectors: list[int] | None = None,
) -> dict:
    """
    Single entry point: load the LUT + XML once, resolve the index mapping
    per endcap, then compute the full set of comparison tables. See
    endcap_comparison_notes.md for the interpretation of each table.

    Returns a dict with keys: lut, mapping_table, best_mapping, residuals,
    by_module, by_sector, by_strip, radial, kabsch (all per-endcap dicts,
    keyed by the strings in *endcaps*), plus cassette_shape, cassette_pitch,
    asbuilt_side (reused/new cassette-local checks, not per-endcap), and
    pass_fail (the combined verdict table).
    """
    lut = load_lookup(lut_path) if lut_path is not None else load_lookup(DEFAULT_LUT_PATH)
    xml = SumoXML(xml_path) if xml_path is not None else SumoXML(DEFAULT_XML_PATH)

    mapping_table: dict[str, pd.DataFrame] = {}
    best_mapping: dict[str, dict] = {}
    residuals: dict[str, pd.DataFrame] = {}
    by_module: dict[str, pd.DataFrame] = {}
    by_sector: dict[str, pd.DataFrame] = {}
    by_strip: dict[str, pd.DataFrame] = {}
    radial: dict[str, pd.DataFrame] = {}
    kabsch: dict[str, dict] = {}

    for endcap in endcaps:
        mt = compare_all_mappings(lut, xml, endcap=endcap, sectors=sectors)
        mapping_table[endcap] = mt
        best = mt.iloc[0].to_dict()
        best_mapping[endcap] = best

        res = world_residuals(
            lut, xml, endcap=endcap, e_split=best["e_split"],
            strip_flip=bool(best["strip_flip"]), wire_flip=bool(best["wire_flip"]),
            sectors=sectors,
        )
        residuals[endcap] = res
        by_module[endcap] = aggregate_by_module(res)
        by_sector[endcap] = aggregate_by_sector(res)
        by_strip[endcap] = aggregate_by_strip(res)
        radial[endcap] = radial_quantification(res)
        kabsch[endcap] = kabsch_sanity(res)

    cassette_params = extract_all_params(xml)
    cassette_shape = {N: shape_comparison(p, xml) for N, p in cassette_params.items()}
    cassette_pitch = {N: pitch_comparison(p, xml) for N, p in cassette_params.items()}
    asbuilt_side = asbuilt_side_width(xml)

    pass_fail = _summarize_pass_fail(by_module, radial, cassette_shape, cassette_pitch, asbuilt_side)

    return {
        "lut": lut,
        "xml": xml,
        "mapping_table": mapping_table,
        "best_mapping": best_mapping,
        "residuals": residuals,
        "by_module": by_module,
        "by_sector": by_sector,
        "by_strip": by_strip,
        "radial": radial,
        "kabsch": kabsch,
        "cassette_params": cassette_params,
        "cassette_shape": cassette_shape,
        "cassette_pitch": cassette_pitch,
        "asbuilt_side": asbuilt_side,
        "pass_fail": pass_fail,
    }


# ---------------------------------------------------------------------------
# Self-test / usage demo
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    print(f"Loading {DEFAULT_LUT_PATH.name} and {DEFAULT_XML_PATH.name} …")
    result = run_full_comparison()

    print("\n" + "=" * 70)
    print("Index-mapping resolution (forward endcap)")
    print("=" * 70)
    print(result["mapping_table"]["forward"].to_string(index=False))

    print("\n" + "=" * 70)
    print("World-centre residual by module (best mapping)")
    print("=" * 70)
    for endcap in result["by_module"]:
        print(f"\n[{endcap}]")
        print(result["by_module"][endcap].to_string(index=False))

    print("\n" + "=" * 70)
    print("Radial inner/outer quantification (forward)")
    print("=" * 70)
    print(result["radial"]["forward"].to_string(index=False))

    print("\n" + "=" * 70)
    print("Pass/fail summary")
    print("=" * 70)
    print(result["pass_fail"].to_string(index=False))
