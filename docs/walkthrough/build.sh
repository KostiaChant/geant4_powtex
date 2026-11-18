#!/usr/bin/env bash
# Builds detector_construction_walkthrough.pdf from the LaTeX source and figs/*.svg.
# Needs pdflatex (TeX Live) and rsvg-convert (cxx_geant4 environment) on PATH.
# Intermediate files go to build/ (gitignored); the PDF is copied to docs/, one level up.
set -euo pipefail
cd "$(dirname "$0")"

for tool in pdflatex rsvg-convert; do
  command -v "$tool" >/dev/null || { echo "ERROR: $tool not found (mamba activate cxx_geant4?)" >&2; exit 1; }
done

mkdir -p build/figs
for svg in figs/*.svg; do
  rsvg-convert -f pdf -o "build/figs/$(basename "${svg%.svg}").pdf" "$svg"
done

name=detector_construction_walkthrough
for pass in 1 2 3; do   # later passes resolve the table of contents and references
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory build "$name.tex" >/dev/null \
    || { echo "ERROR: pdflatex failed, see build/$name.log" >&2; exit 1; }
done
cp "build/$name.pdf" ..
echo "Wrote $(cd .. && pwd)/$name.pdf"
