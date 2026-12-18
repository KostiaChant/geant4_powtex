# POWTEX Simulation - Usage Guide

## 1. Set Up the pixi Environment

### Initial Setup
Install [pixi](https://pixi.sh) once:

```bash
curl -fsSL https://pixi.sh/install.sh | sh
```

Then create the environment from `pixi.toml` and `pixi.lock` in the project root:

```bash
pixi install
```

This installs the dependencies needed to build and run the Powtex simulation and its analysis on Linux:
- Geant4 v11.4.2
- ROOT framework
- CMake build tools
- Compiler tools for the local platform (e.g. gcc, g++)
- Python packages for the analysis notebook (numpy, pandas, plotly, nbconvert)

### Use the Environment
Run single commands with `pixi run <command>`, or open a shell in the environment before building or running:

```bash
pixi shell
```

## 2. Build the Code

Navigate to the project root and run the build script:

```bash
cd /path/to/geant4_powtex
pixi run build
```

This runs `scripts/compile_Powtex_cmake.sh`, which will:
1. Clean the build directory
2. Run CMake configuration
3. Compile with make -j4
4. Copy the executable `Powtex` to the project root if successful

pixi skips the build while the sources and both executables are unchanged since the last build. To force a rebuild, run `./scripts/compile_Powtex_cmake.sh` inside `pixi shell`.

**Output:** Executable file `./Powtex` (and a copy in `./build/`)
**Note:** The relative path is important when specifying the input file. The instructions below assume execution of the binary from the project root using `./Powtex` or `./build/Powtex`.

## 3. Run the Simulation

### Method 1: Standard Batch Mode
Run with the corresponding macro file:
```bash
./Powtex macros/run.mac
```
The simulation file that the macro file `run.mac` will use as an input is directly specified inside the macro as:
```mac
/powtex/source/inputFile path/to/the/input_file
```

### Method 2: Specify Custom Input File
Override the input file at runtime, e.g.:

```bash
./Powtex --input-file data/input/VitessDataPOWTEX/noutascii_reduced.dat macros/run.mac
```

Available vitess simulation output files in `data/input/VitessDataPOWTEX/` are:
- `noutascii_reduced.dat` - 100 events (quick test, visualization-friendly)
- `noutascii_biosample_r.dat` - 1.1M events (full dataset, ~8 hours on high-end CPU)
- `isotrop.dat` - trajectories of neutron isotropically scattered off a sphere with a diameter of 1 cm
- `isotrop_reduced.dat` - same as `isotrop.dat` but with smaller number of trajectories.

### Method 3: Interactive Mode (UI) and Visualization
For visualization and step-by-step debugging in interactive mode with command line input:

```bash
./Powtex
```

Then execute the visualization macro (which includes a default input file):

```
PreInit> /control/execute macros/vis.mac
```

The `vis.mac` file is pre-configured to use `noutascii_reduced.dat` (100 events), which is ideal for interactive visualization.

To select a specific interactive mode, use one of the following:

```bash
./Powtex --gui # for Qt interface
```
or
```bash
./Powtex --cli # for terminal (command-line input)
```

When no macro file is supplied, the executable will try `macros/vis_qt_single.mac` first for a GUI session and fall back to `macros/vis.mac` if needed.

**Alternative:** For custom input files or different running conditions, you can still set the input file interactively in a session started with `./Powtex --cli`, which waits with the detector not yet built:

```
PreInit> /powtex/source/inputFile data/input/VitessDataPOWTEX/noutascii_reduced.dat
PreInit> /control/execute macros/run_interactive.mac
```

**Important:** Use `run_interactive.mac` instead of `run.mac` when specifying input interactively. The `run.mac` file contains a hardcoded input file path that will override your interactive setting.

The GUI session has already built the detector through `vis_qt_single.mac`, so `run_interactive.mac` and `vis.mac` stop there at their `/powtex/detector/` commands. In the GUI, change the input file with `/powtex/source/inputFile` and start the run with `/run/beamOn`.

### Choosing the parts of the detector to build
The geometry is built by `/run/initialize`, which every top-level macro in `macros/` calls. The `/powtex/detector/` commands before it choose what is built; after it, Geant4 refuses them:

```
/powtex/detector/enableMantle   true          # true | false
/powtex/detector/enableEndcap   both          # frontal | rear | both | none
/powtex/detector/mantleModules  0 1           # <first> <count> Mantle modules
/powtex/detector/endcapSectors  both 0 2      # frontal|rear|both <first> <count> phi sectors
/run/initialize
```

Mantle modules and endcap sectors are counted from 0, and `count` 0 means the whole ring (29 Mantle modules, 24 sectors per endcap), so it needs `first` 0. The sector numbers in the output are the same as in a full build. Without these commands the full detector is built. `run.mac` builds the full detector. `vis.mac`, `vis_qt_single.mac`, `run_interactive.mac`, `run_endcap_test.mac` and `dump_endcap_solids.mac` build Mantle modules 0–1 and sectors 0–1 of both endcaps, set once in `macros/debug_window.mac`. A `/run/beamOn` before `/run/initialize` prints how to build the detector and is refused, and so is a `/run/beamOn` with the Mantle and both endcaps disabled: a batch macro stops there (exit code 1), an interactive session continues.

## 4. Full Analysis Pipeline

Automate the complete simulation and analysis workflow:

```bash
pixi run analysis
```

This builds `Powtex` first if the code changed, then runs `scripts/run_full_analysis.sh`, which executes the following steps in sequence:
1. **Simulation** - Runs Geant4 with the `run.mac`
2. **ROOT tree creation** - Converts raw output to ROOT format
3. **Lookup table generation** - Builds voxel position table for TOF correction
4. **Physics analysis** - Processes detector data and applies calibration
5. **CSV export** - Exports detected events to CSV format

Output files are saved to `data/output/`:
- `powtex.root` - Raw detector tree
- `powtex_lookup.root` - Voxel position lookup table
- `powtex_new_cal.root` - Calibrated analysis results
- `detections.csv` - Event detections in CSV format

## 5. Input Data Configuration

The input file can be specified three ways (in order of priority):

1. **Command-line argument** (highest priority):
   ```bash
   ./Powtex --input-file /path/to/file.dat macros/run.mac
   ```

2. **Macro file command**:
   Edit `macros/run.mac` and change:
   ```
   /powtex/source/inputFile /path/to/file.dat
   ```

3. **Interactive UI command**:
   ```
   PreInit> /powtex/source/inputFile /path/to/file.dat
   PreInit> /control/execute macros/run_interactive.mac
   ```

### 5.1 Input File Format

The input file must be a plain text file with **9 space-separated columns per line**. 
Lines starting with `#` are treated as comments and skipped. Empty lines are also ignored.

| Column | Quantity | Unit | Description |
|--------|----------|------|-------------|
| 1 | Time-of-Flight (ToF) | milliseconds | Travel time of neutron (from its source) as it exits sample volume |
| 2 | Wavelength (λ) | Angstroms (Å) | De Broglie wavelength of neutron |
| 3 | Weight | dimensionless | Statistical weight (count rate) for this event |
| 4 | Position X | cm | VITESS sample coordinate X |
| 5 | Position Y | cm | VITESS sample coordinate Y |
| 6 | Position Z | cm | VITESS sample coordinate Z (beam axis) |
| 7 | Direction X | dimensionless | Unit vector component X |
| 8 | Direction Y | dimensionless | Unit vector component Y |
| 9 | Direction Z | dimensionless | Unit vector component Z |

**Remark**: quantities in the last three columns are called *direction cosines* in Vitess.

**Coordinate System Note:**
VITESS uses X as the beam axis, while Geant4 uses Z as the beam axis. The simulation automatically applies the transformation:
- Geant4 X ← VITESS Z
- Geant4 Y ← VITESS Y
- Geant4 Z ← VITESS X (+ optional sample_shift)

This transformation is applied to both position and direction vectors.

**Example Input File:**
```
# Neutron event data from VITESS
1.234 5.432 1.0 0.1 -0.2 0.05 0.0 0.1 0.995
1.245 5.401 1.2 0.15 -0.25 0.08 0.02 0.15 0.989
1.256 5.378 0.95 0.08 -0.18 0.03 -0.01 0.08 0.997
```

## 6. Quick Troubleshooting

| Issue | Solution |
|-------|----------|
| `Powtex` command not found | Run from project root: `./Powtex` or full path: `./build/Powtex` |
| G4 environment variables missing | Run in the pixi environment: `pixi shell` or `pixi run <command>` |
| ROOT not found | Already included in the environment; run in `pixi shell` |
| Compilation fails | Clean rebuild: `rm -rf build/* && pixi run build` |
| Visualization gets stuck | Use `noutascii_reduced.dat` (100 events) instead of full dataset |

