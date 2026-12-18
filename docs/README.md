# docs README

This folder contains architecture diagrams and geometry notes for the POWTEX Geant4 simulation code.

## Included documents

1. simulation_data_flow.md
- Purpose: User-friendly overview of simulation control flow and data flow.
- Focus: How main setup, detector construction (Mantle and both endcaps), primary generation, messenger command routing, and output files connect.
- Primary-generation note: Includes both command-line input-file setup and macro command routing via messenger.
- Detector note: Shows the `/powtex/detector/` macro commands (parts and sector windows to build) and the three output files (hits, Mantle lookup table, endcap lookup table).
- UI note: Shows interactive session selection flags (--gui/--cli/-i) feeding into the Geant4 UI session.

2. class_hierarchy_architecture_UML.md
- Purpose: UML-style class relationship diagram.
- Focus: Inheritance from Geant4 base classes, the two detector builders behind the DetectorComponent interface, the configuration structs in `DetectorConfig.hh`, and key ownership/usage relationships.
- Primary-generation note: Includes PrimaryGeneratorMessenger and input-file lock/preference behavior in class members and relations.

3. output_analysis_pipeline.md
- Purpose: End-to-end output artifact and analysis pipeline map.
- Focus: Generated simulation text files, ROOT macros, intermediate ROOT files, optional CSV export, and interactive visualization.
- Primary-generation note: Shows runtime configuration path from command-line and macro command into the primary generator.
- Visualization note: Includes optional plot_detections.ipynb notebook for 3D event visualization.
- UI note: Shows interactive session selection flags (--gui/--cli/-i) as part of runtime configuration.

4. endcap_geometry.md
- Purpose: Description of the endcap (SUMO) geometry as the C++ builds it (text, no diagram).
- Focus: Where the 40 corner points come from (CDT workbook → SumoWorkbookData.hh → SumoWorldCorners), the trilinear voxel recipe, corner numbering, world placement and the sector window.
- Checks note: Links to python_helper_scripts/README.md for the Python checks and how to run them.

5. thickness_proof.md
- Purpose: Proof that the endcap Al cathodes, B₄C converters and housing walls have constant thickness.
- Focus: The per-corner offset construction used by SumoVoxelGrid and EndcapDetectorBuilder; `python_helper_scripts/verify_constant_thickness.py` checks it numerically.

6. geant4_simulation_walkthrough.pdf
- Purpose: Step-by-step walkthrough of the Geant4 simulation code (detector construction, hit recording, output files), as a LaTeX-generated document with figures.
- Focus: Materials, configuration, Mantle shells, gas voxels, assembly and placement, lookup tables, hit recording, and a short endcap overview that points to endcap_geometry.md.
- Source: `walkthrough/geant4_simulation_walkthrough.tex` and the figures in `walkthrough/figs/*.svg`; rebuild the PDF with `walkthrough/build.sh` (needs `pdflatex` from TeX Live and `rsvg-convert` from the `cxx_geant4` environment which gets installed because `root` depends on `librsvg`).

## Visual conventions

- Orange nodes/classes: Explicitly coded in this repository.
- Blue nodes/classes: Geant4 default framework/package components.
- Gray nodes: Configuration inputs (command line, macro commands, configuration headers).
- Yellow nodes/classes: Data files — input tracks, the CDT workbook and generated outputs (data-flow and output-analysis diagrams).
- Purple nodes/classes: Interactive Jupyter notebooks for data visualization and analysis.

## Notes and scope

- The diagrams are intentionally high-level and show the core architecture.
- They do not enumerate every Geant4 helper type used in implementation.
- simulation_data_flow.md, class_hierarchy_architecture_UML.md and endcap_geometry.md were last checked against the code on 26.10.2026; the walkthrough PDF on 06.11.2026.

## Maintenance guidelines

- Update diagrams when class names, ownership, or major data products change.
- Update diagrams when primary-input command names, command-line flags, or precedence behavior changes.
- Keep color semantics consistent across all diagram files.
- If a new detector subsystem is added, extend both the flow and UML diagrams.
- Automatic creation and adjustment through, e.g., Copilot.

## Rendering

- Open these Markdown files in VS Code Markdown Preview to render Mermaid diagrams.
- Need a dedicated extension to render Mermaid diagrams, e.g., Markdown Preview Mermaid Support.
