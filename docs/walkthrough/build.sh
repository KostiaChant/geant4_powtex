#!/usr/bin/env bash
# Builds geant4_simulation_walkthrough.pdf from the LaTeX source and figs/*.svg.
# Needs pdflatex (TeX Live) and rsvg-convert (pixi environment) on PATH.
# Intermediate files go to build/ (gitignored); the PDF is copied to docs/, one level up.
set -euo pipefail
cd "$(dirname "$0")"

command -v pdflatex >/dev/null || {
  echo "ERROR: pdflatex not found (install TeX Live from your system's package manager)" >&2; exit 1; }
command -v rsvg-convert >/dev/null || {
  echo "ERROR: rsvg-convert not found (run it with: pixi run walkthrough)" >&2; exit 1; }

mkdir -p build/figs
for svg in figs/*.svg; do
  rsvg-convert -f pdf -o "build/figs/$(basename "${svg%.svg}").pdf" "$svg"
done

name=geant4_simulation_walkthrough
for pass in 1 2 3; do   # later passes resolve the table of contents and references
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory build "$name.tex" >/dev/null \
    || { echo "ERROR: pdflatex failed, see build/$name.log" >&2; exit 1; }
done
cp "build/$name.pdf" ..
echo "Wrote $(cd .. && pwd)/$name.pdf"
