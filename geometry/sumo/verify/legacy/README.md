# Superseded endcap verification records

Archived 2026-08-07. The counterpart of [`../../extract/legacy/`](../../extract/legacy/):
that directory holds the retired *extraction* pipeline, this one holds the verification
record that went with it.

The construction being verified — one shared analytic shape per SUMO module type
(linear `gas_height(S)`, bilinear `strip_arc(S,a)`), placed with a per-cassette Kabsch
`(R, t)` transform — was replaced in commit `1da041c` (2026-07-28) by exact trilinear
subdivision of the 8-corner sensitive-volume envelope.

## What's here

- `endcap_comparison_notes.md` — the running verification log, §1–§16, 2026-06-16 … 06-29.
  Placement residuals (~11 mm median before Step 8, ~1.2 mm after), the index-mapping
  resolution, three Geant4 overlap censuses with a Mantel baseline for comparison, the
  azimuthal-tilt and `SumoVoxelGrid` shape fixes, and the two gas-recovery stages.

Its numbers describe a detector that is no longer built. It is kept because it is the
record of *how* the analytic model was diagnosed and why it was retired — the residual
floor traced in §12–§13 is what motivated the envelope rework.

## What deliberately stayed in `../`

Two files look like candidates for this directory and are not:

- **`../verify_endcap.ipynb`** — updated after the rework. Its own verdict reads "This
  notebook reflects the **current** endcap construction", and it passes at ~0.005 mm
  against today's build. It is the LUT plumbing check (index decode, frame round-trip, phi
  tiling, rear-endcap mirror), complementary to the geometry checks in `../`.
- **`../sumo_compare.py`** — the engine that notebook drives. Its gated path
  (`world_residuals`, `compare_all_mappings`, `run_full_comparison`) compares LUT centres
  to XML centres and is model-agnostic. Only its tail is retired, and it says so in its own
  docstring: `asbuilt_side_width()`, `GAS_SIDE_MARGIN_OUTER`, and the three re-exported
  `sumo_cassette` helpers compare against the pre-rework analytic model and are not called
  by `run_full_comparison`.

Also staying: **`../sumo_lookup.py`**, the reader for `SumoLookupTablePowtex.txt`. The
current C++ still writes that file in the same 10 columns
(`src/endcap/SumoLookupTableWriter.cc:24`), so the reader is live infrastructure, not an
artefact of the retired model.

## Current-construction checks

`../check_wall_closure.py`, `../verify_constant_thickness.py`,
`../verify_grid_from_header.py`, and `../../../../thickness_proof.md`. See
[`../../README.md`](../../README.md) for how the whole folder fits together.
