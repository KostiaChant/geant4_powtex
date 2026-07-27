"""
sumo_compare.py
----------------
SUMO endcap verification: cross-checks the C++ Geant4 lookup table
(SumoLookupTablePowtex.txt) against the reference Mantid IDF (POWTEXsumo.xml)
brought to world coordinates via sumo_placement.to_world.

Three checks: world-frame placement residual (world_residuals), index-mapping
resolution (compare_all_mappings), and the legacy as-built side-width shape
check (asbuilt_side_width). Cassette-local shape/pitch checks are reused from
sumo_cassette.py unchanged.

All values in mm unless noted. See endcap_comparison_notes.md for the
interpretation of every table produced here.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Legacy analytic cassette/placement model, archived to extract/legacy/
# (see extract/legacy/README.md); still the basis this module verifies.
_EXTRACT_DIR = Path(__file__).resolve().parent.parent / "extract"
_LEGACY_DIR = _EXTRACT_DIR / "legacy"
if str(_EXTRACT_DIR) not in sys.path:
    sys.path.insert(0, str(_EXTRACT_DIR))
if str(_LEGACY_DIR) not in sys.path:
    sys.path.insert(0, str(_LEGACY_DIR))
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
    available_endcaps,
    available_sectors,
    endcap_frame,
    load_lookup,
)

# geometry-agnostic helpers from the surface comparison engine
_SURFACE_DIR = Path(__file__).parent.parent.parent / "surface"
if str(_SURFACE_DIR) not in sys.path:
    sys.path.insert(0, str(_SURFACE_DIR))
from grid_compare import _kabsch, hexahedron_dims  # noqa: E402

DEFAULT_XML_PATH = _EXTRACT_DIR / "POWTEXsumo.xml"
DEFAULT_PARAMS_JSON_PATH = _LEGACY_DIR / "sumo_cassette_params.json"


# ---------------------------------------------------------------------------
# Sector <-> phi index
# ---------------------------------------------------------------------------

def sector_to_phi_idx(sector: int) -> int:
    """LUT 1-based phi sector -> 0-based phi_idx used by to_world()/phi_angles()."""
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
    e_split: str = "2k+counter",
    strip_flip: bool = False,
    wire_flip: bool = False,
    sectors: list[int] | None = None,
    cache: dict[tuple[str, int], pd.DataFrame] | None = None,
) -> pd.DataFrame:
    """
    Merge LUT voxel centres (endcap "forward"/"rear" = detID 8/9) against the
    XML centres from to_world(), returning per-voxel residuals. The e_split /
    flip defaults are the post-rework winning mapping (notes §4).
    """
    if cache is None:
        cache = {}
    to_world_endcap = "backward" if endcap == "rear" else "forward"

    lut_e = endcap_frame(lut, endcap)
    if sectors is None:
        sectors = available_sectors(lut_e)
    lut_e = lut_e[lut_e["sector"].isin(sectors)]

    keyed = add_xml_key(lut_e, e_split=e_split)
    # S/a are merge-only aliases; 'strip'/'wire' stay untouched for aggregation.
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
    Sweep the cassette/side -> e reconstruction and the strip/wire flip
    hypotheses, returning residual stats sorted by median_d (row 0 = best
    mapping). Post-rework winner: e_split="2k+counter", no flips (notes §4).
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
    Median residual by (module, strip). Remaining spread is the sub-mm
    bilinear/linear voxel-model floor (notes §12-13).
    """
    return res.groupby(["module", "strip"]).agg(
        n=("d", "size"),
        median_d=("d", "median"),
        median_dr=("dr", "median"),
    ).reset_index()


def radial_quantification(res: pd.DataFrame) -> pd.DataFrame:
    """
    Per-module inner (S=0) / outer (S=15) radius, LUT vs XML, with absolute
    and ratio differences. Measured ratios are 0.99-1.00 (notes §7).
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


# LEGACY: pre-rework analytic outer margin; no longer in DetectorConfig.hh
# (see extract/endcap_geometry.md). Default for asbuilt_side_width() only.
GAS_SIDE_MARGIN_OUTER = {1: 0.36, 2: 0.43, 3: 0.45, 4: 0.48, 5: 0.53}


def asbuilt_side_width(
    xml: SumoXML,
    cassette_params_json: dict | None = None,
    gas_side_margin_outer: dict | None = None,
    gas_side_margin_inner: float = 0.01,
) -> pd.DataFrame:
    """
    LEGACY (pre-rework). Compares the XML hexahedron strip_arc against (a) the
    Step-1 bilinear model and (b) the OLD analytic SumoVoxelGrid width

        as_built_full(S, a, N) = bilinear(S, a) - margin_inner - margin_outer[N]

    Branch (b) no longer reflects the C++ build; post-rework verify geometry with
    macros/check_endcap_overlaps_census.mac instead. Retained for branch (a).
    """
    if cassette_params_json is None:
        cassette_params_json = _load_default_params_json()
    if gas_side_margin_outer is None:
        gas_side_margin_outer = GAS_SIDE_MARGIN_OUTER

    rows = []
    for N in range(1, 6):
        key = f"SUMO{N}"
        coeffs = cassette_params_json[key]["strip_arc_bilinear"]
        margin_total = gas_side_margin_inner + gas_side_margin_outer[N]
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
    Rigid-fit LUT -> XML over the matched points. Both sides are already in the
    world frame, so R ~ I and |t| ~ 0 are expected; a surviving residual is
    genuine per-voxel shape error, not a frame offset (notes §5, §12).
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
    Build the pass/fail table. Thresholds:
      world-centre median residual      < 2 mm
      inner/outer radius ratio          within 2%
      cassette depth / gas_height ratio within 2%
      strip_arc bilinear-vs-XML ratio   within 2%
      strip/wire/side pitch ratio       within 1%
    The as-built side-width ratio is informational, not gated.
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
    endcaps: tuple[str, ...] | None = None,
    sectors: list[int] | None = None,
) -> dict:
    """
    Single entry point: load the LUT + XML once, resolve the index mapping per
    endcap, then compute every comparison table (see the return dict below).
    endcaps=None means every endcap the LUT actually contains.
    """
    lut = load_lookup(lut_path) if lut_path is not None else load_lookup(DEFAULT_LUT_PATH)
    xml = SumoXML(xml_path) if xml_path is not None else SumoXML(DEFAULT_XML_PATH)

    present = available_endcaps(lut)
    if endcaps is None:
        endcaps = present
    else:
        missing = [e for e in endcaps if e not in present]
        if missing:
            raise ValueError(
                f"endcap(s) {missing} have no rows in the LUT (detIDs present: "
                f"{sorted(int(d) for d in lut['detID'].unique())}) -- check "
                f"enable_frontal_endcap / enable_rear_endcap in DetectorConfig.hh, "
                f"or pass endcaps={present}"
            )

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
    print("Index-mapping resolution")
    print("=" * 70)
    for endcap, mt in result["mapping_table"].items():
        print(f"\n[{endcap}]")
        print(mt.to_string(index=False))

    print("\n" + "=" * 70)
    print("World-centre residual by module (best mapping)")
    print("=" * 70)
    for endcap in result["by_module"]:
        print(f"\n[{endcap}]")
        print(result["by_module"][endcap].to_string(index=False))

    print("\n" + "=" * 70)
    print("Radial inner/outer quantification")
    print("=" * 70)
    for endcap, rad in result["radial"].items():
        print(f"\n[{endcap}]")
        print(rad.to_string(index=False))

    print("\n" + "=" * 70)
    print("Pass/fail summary")
    print("=" * 70)
    print(result["pass_fail"].to_string(index=False))
