"""
gen_envelope_header.py
----------------------
Code-generate the C++ header ``include/endcap/SumoEnvelopeData.hh`` from
``sumo_envelope.json`` (produced by ``extract_envelope.py``).

The endcap detector construction (``SumoVoxelGrid`` / ``EndcapDetectorBuilder``) is
driven by the 8 sensitive-volume corners per SUMO module type; every voxel is an exact
trilinear cell of those corners (see ``endcap_geometry.md``). Rather than hand-transcribe
40 corner points into ``DetectorConfig.hh``, this script emits them as ``constexpr``
literals so the C++ build stays self-contained (no runtime JSON parsing) while the single
source of truth remains ``sumo_envelope.json``.

Canonical corner order (index 0..7): VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR.
With (i, j, k) = (strip V/H, wire I/A, plane L/R) each in {0, 1}, the corner index is
``i*4 + j*2 + k`` -- the ordering the C++ ``Trilinear`` helper relies on. The JSON dict
order is not relied upon; corners are keyed by name into this fixed order.

Run ``python gen_envelope_header.py`` (env with the stdlib only) to regenerate the header.
"""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
JSON = HERE / "sumo_envelope.json"
OUT = HERE.parent.parent.parent / "include" / "endcap" / "SumoEnvelopeData.hh"

# Canonical corner order: index = i*4 + j*2 + k, (i,j,k)=(strip,wire,plane) in {0,1}.
CORNER_ORDER = ["VIL", "VIR", "VAL", "VAR", "HIL", "HIR", "HAL", "HAR"]


def main() -> None:
    env = json.loads(JSON.read_text())
    modules = [env[f"SUMO{t}"] for t in range(1, 6)]

    lines = []
    w = lines.append
    w("//******************************************************************************")
    w("// SumoEnvelopeData.hh  --  GENERATED FILE, DO NOT EDIT BY HAND.")
    w("//")
    w(f"// Regenerate with:  python {Path(__file__).name}")
    w(f"// Source of truth:  geometry/sumo/extract/{JSON.name}")
    w("//")
    w("// The 8 sensitive-volume corners of each SUMO module type (SUMO1..5), in the")
    w("// Geant4/Mantid world frame (beam=z, up=y) for the phi=0 forward-endcap reference")
    w("// sector, units mm. Every voxel is an exact trilinear cell of these 8 corners.")
    w("//")
    w("// Corner index 0..7 = [VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR]; with")
    w("// (i,j,k) = (strip V/H, wire I/A, plane L/R) in {0,1}, index = i*4 + j*2 + k.")
    w("//******************************************************************************")
    w("#ifndef SumoEnvelopeData_h")
    w("#define SumoEnvelopeData_h 1")
    w("")
    w("namespace SumoEnvelopeData")
    w("{")
    w("  /// Cassettes per module type (SUMO1..5).")
    cass = ", ".join(str(m["cassettes"]) for m in modules)
    w(f"  constexpr int kSumoCassettes[5] = {{{cass}}};")
    w("")
    w("  /// Anode planes per module type (= 2 * cassettes).")
    npl = ", ".join(str(m["n_planes"]) for m in modules)
    w(f"  constexpr int kSumoNPlanes[5] = {{{npl}}};")
    w("")
    w("  /// [module][corner 0..7][x,y,z] in mm; corner order VIL,VIR,VAL,VAR,HIL,HIR,HAL,HAR.")
    w("  constexpr double kSumoCorners[5][8][3] = {")
    for t, m in enumerate(modules, start=1):
        c = m["corners_mm"]
        w(f"    {{  // SUMO{t}")
        for name in CORNER_ORDER:
            x, y, z = c[name]
            w(f"      {{{x:>15.6f}, {y:>15.6f}, {z:>15.6f}}},  // {name}")
        w("    },")
    w("  };")
    w("}  // namespace SumoEnvelopeData")
    w("")
    w("#endif")

    OUT.write_text("\n".join(lines) + "\n")
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
