# Legacy extraction pipeline (superseded)

Archived 2026-07-14 when `extract/` was reworked to source the endcap sensitive-volume
geometry from `POWTEX SUMOx - Voxelpositionen Rev 04.12.2018.xlsx` directly, via exact
trilinear subdivision of 8 envelope corners per module type (`../extract_envelope.py` →
`../sumo_envelope.json`, recipe in `../endcap_geometry.md`). See `../../geometry_from_xlsx.md`
for why the analytic model below is unnecessary — every XML voxel corner is an exact
trilinear cell of those 40 envelope corners.

## What's here

- `sumo_cassette.py`, `sumo_cassette_params.json` — Step 1: per-module analytic cassette
  shape fit (linear `gas_height(S)`, bilinear `strip_arc(S,a)`) against `POWTEXsumo.xml`.
- `sumo_placement.py`, `endcap_placement.json` — Step 2: world-frame rotation chain
  (`R_SUMOROT`, phi tiling, forward/backward) plus a parametric per-module placement model
  fit to cassette centroids.
- `extract_cassette_table.py`, `cassette_placement_table.json` — Step 8: exact per-cassette
  rigid `(R, t)` placement via Kabsch SVD, fit against the shared analytic shape above (to
  correct the placement model's residual once the shared-shape limitation was identified).
- `cassette_geometry.md` — Step 1 findings document (shape fit).
- `cassette_analysis.ipynb`, `module_placement.ipynb`, and the accompanying PNGs
  (`cassette_fan.png`, `shape_comparison.png`, `endcap_rz_view.png`, `endcap_xy_view.png`,
  `outer_dims.png`, `topology_SUMO1.png`) — the analysis notebooks that produced the above
  and their plots.

## What is still imported (updated 2026-08-07)

The C++ switched to the envelope-based generation in commit `1da041c` (2026-07-28), so the
model this directory fits — one shared analytic shape per module, placed with a per-cassette
Kabsch `(R, t)` — is no longer built by anything. Exactly one piece is still live:

- **`sumo_placement.to_world` / `phi_angles`** — imported by `../../verify/sumo_compare.py:41`
  and used in its `world_residuals()`. This is the XML-local → world transform (the
  `R_SUMOROT` chain and the 24-copy phi tiling); it describes the *IDF*, not the retired
  shape model, which is why it outlived the rest.

Everything else is provenance only:

- `sumo_cassette.py`'s `extract_all_params` / `pitch_comparison` / `shape_comparison` are
  re-exported by `sumo_compare.py` for ad-hoc use but are **not called** by
  `run_full_comparison`, and they compare against the retired analytic model.
- `sumo_cassette_params.json`, `cassette_placement_table.json`, `endcap_placement.json`,
  `extract_cassette_table.py` have no code dependents at all.

Two earlier claims in this file were wrong and have been removed: these scripts do **not**
validate the current construction, and `include/DetectorConfig.hh` has no
`gas_side_margin_outer` comment referencing them — that field was deleted in the rework. The
current-construction checks are `../../verify/check_wall_closure.py` (cited from
`DetectorConfig.hh:106,147` and `EndcapDetectorBuilder.cc:64`) and
`macros/check_endcap_overlaps_census.mac`.

## Known limits of the archived scripts

- `sumo_cassette.py` implements only a single-variable linear `strip_arc` fit, but the
  committed `sumo_cassette_params.json` also contains the bilinear
  `strip_arc_bilinear {b0,bS,ba,bSa}` and `shape_ratio_*` fields documented in
  `cassette_geometry.md` §5. Those came from `cassette_analysis.ipynb`, so **re-running the
  `.py` would not reproduce the `.json`.**
- `extract_cassette_table.py` needs `SumoLookupTablePowtex.txt`, which is produced by the
  *current* C++ and so no longer describes the shape model this script inverts.
