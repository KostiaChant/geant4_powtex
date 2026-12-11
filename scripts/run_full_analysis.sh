#!/bin/bash
# Full POWTEX analysis pipeline
# This script automates the complete simulation and analysis workflow

set -e  # Exit on error

# Output files of Powtex; same paths as include/PowtexShared.hh
INTERMEDIATE_DIR="data/intermediate_files"
HITS_FILE="$INTERMEDIATE_DIR/myfile_info.txt"
MANTLE_LOOKUP_FILE="$INTERMEDIATE_DIR/MantleLookupTablePowtex.txt"
SUMO_LOOKUP_FILE="$INTERMEDIATE_DIR/SumoLookupTablePowtex.txt"
# Output files of the ROOT macros in analysis/; same paths as analysis/AnalysisHelpers.h
OUTPUT_DIR="data/output"
EVENTS_ROOT_FILE="$OUTPUT_DIR/powtex.root"
LOOKUP_ROOT_FILE="$OUTPUT_DIR/powtex_lookup.root"
CALIBRATION_ROOT_FILE="$OUTPUT_DIR/powtex_new_cal.root"
DETECTIONS_CSV_FILE="$OUTPUT_DIR/detections.csv"

echo "========================================"
echo "POWTEX Full Analysis Pipeline"
echo "========================================"
echo ""

# Check dependencies
echo "Checking dependencies..."

# Check if ROOT is available
if ! command -v root &> /dev/null; then
    echo "  ✗ ERROR: ROOT is not installed or not in PATH"
    echo ""
    echo "ROOT is required for data analysis. Please install it:"
    echo ""
    echo "Option 1: Install via conda:"
    echo "  conda activate cxx_geant4"
    echo "  conda install -c conda-forge root"
    echo ""
    echo "Option 2: Install from source:"
    echo "  See: https://root.cern/install/"
    echo ""
    echo "Option 3: Source existing ROOT installation:"
    echo "  source /path/to/root/bin/thisroot.sh"
    echo ""
    exit 1
else
    ROOT_VERSION=$(root-config --version 2>/dev/null || echo "unknown")
    echo "  ✓ ROOT found (version $ROOT_VERSION)"
fi

# Check if Geant4 environment variables are set
if [ -z "$G4ENSDFSTATEDATA" ]; then
    echo "  ⚠ WARNING: Geant4 environment not fully configured"
    echo "    Please activate your Geant4 environment:"
    echo "    conda activate cxx_geant4"
    echo ""
fi

echo ""

# Check if executable exists
if [ ! -f "./build/Powtex" ]; then
    echo "Error: Powtex executable not found in ./build/"
    echo "Please compile first using: ./scripts/compile_Powtex_cmake.sh"
    exit 1
fi

# Check if macro file exists
MACRO_FILE="macros/run.mac"
if [ ! -f "$MACRO_FILE" ]; then
    echo "Error: Macro file $MACRO_FILE not found"
    exit 1
fi

# Remove the outputs of an earlier run, so that every check below sees only this run's files
rm -f "$EVENTS_ROOT_FILE" "$LOOKUP_ROOT_FILE" "$CALIBRATION_ROOT_FILE" "$DETECTIONS_CSV_FILE"

# Step 1: Run Geant4 simulation
echo "Step 1/5: Running Geant4 simulation..."
./build/Powtex "$MACRO_FILE"
if [ $? -eq 0 ]; then
    echo "  ✓ Simulation completed successfully"
else
    echo "  ✗ Simulation failed"
    exit 1
fi
echo ""

# Step 2: Convert raw data to ROOT format
echo "Step 2/5: Converting data to ROOT format..."
if [ ! -f "$HITS_FILE" ]; then
    echo "  ✗ Error: $HITS_FILE not found. Simulation may have failed."
    exit 1
fi
root -l -b -q 'analysis/CreatePowtexTree.C()'
if [ $? -eq 0 ] && [ -f "$EVENTS_ROOT_FILE" ]; then
    echo "  ✓ ROOT tree created successfully ($EVENTS_ROOT_FILE)"
else
    echo "  ✗ Failed to create ROOT tree"
    exit 1
fi
echo ""

# Step 3: Build the voxel lookup table (Mantle and endcaps, whichever are enabled)
echo "Step 3/5: Building voxel lookup table..."
if [ -f "$MANTLE_LOOKUP_FILE" ] || [ -f "$SUMO_LOOKUP_FILE" ]; then
    root -l -b -q 'analysis/ReadLookupTables.C()'
    if [ $? -eq 0 ] && [ -f "$LOOKUP_ROOT_FILE" ]; then
        echo "  ✓ Lookup table created successfully ($LOOKUP_ROOT_FILE)"
    else
        echo "  ✗ Failed to create lookup table"
        exit 1
    fi
else
    echo "  ⚠ No lookup table found, skipping (all detectors disabled?)"
fi
echo ""

# Step 4: Run physics analysis
echo "Step 4/5: Running physics analysis..."
root -l -b -q 'analysis/ComputeScattering.C()'
if [ $? -eq 0 ] && [ -f "$CALIBRATION_ROOT_FILE" ]; then
    echo "  ✓ Physics analysis completed successfully"
    echo "  ✓ Output files:"
    echo "     - $EVENTS_ROOT_FILE (updated with powtex_new tree)"
    echo "     - $CALIBRATION_ROOT_FILE (calibration data)"
else
    echo "  ✗ Physics analysis failed"
    exit 1
fi
echo ""

# Step 5: Export detections to CSV
echo "Step 5/5: Exporting detections CSV..."
root -l -b -q 'analysis/ExportDetections.C()'
if [ $? -eq 0 ] && [ -f "$DETECTIONS_CSV_FILE" ]; then
    echo "  ✓ CSV export completed successfully"
    echo "  ✓ CSV file: $DETECTIONS_CSV_FILE"
else
    echo "  ✗ Failed to export CSV detections"
    exit 1
fi
echo ""

echo "========================================"
echo "Analysis pipeline completed successfully!"
echo "========================================"
echo ""
echo "Results are in: $OUTPUT_DIR/"
echo ""
echo "CSV detections file: $DETECTIONS_CSV_FILE"
