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

## Still in active use — do not delete

`sumo_cassette.py`, `sumo_placement.py`, and `sumo_cassette_params.json` are **live imports**
of `../../verify/sumo_compare.py`, the overlap-census verification tool for the *current*
(pre-envelope-rework) C++ construction — referenced directly from
`include/DetectorConfig.hh`'s `gas_side_margin_outer` comment and used by
`macros/check_endcap_overlaps_census.mac`. They validate the shared-shape + Kabsch-placement
model that `SumoVoxelGrid`/`EndcapDetectorBuilder` still build today. They stay here (not
deleted) and `sumo_compare.py` was repointed at this directory; once a future session
switches the C++ over to the envelope-based generation, `sumo_compare.py` should be
rewritten against the new model and this whole directory can be deleted.

`extract_cassette_table.py`, `cassette_placement_table.json`, and `endcap_placement.json`
have no remaining code dependents — kept for provenance only.
