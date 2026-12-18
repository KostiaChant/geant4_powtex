# geant4_powtex

This repository is intended to store the code for the simulation of the POWTEX detector,
the version of the Jalousie detector technology developed by CDT Heidelberg for
the POWTEX diffractometer at FRM2.

Written by Irina Stefanescu, ESS Detector Group, 2022.

irina.stefanescu@ess.eu

Tested with geant4-11.0.2 in May 2022.

The software environment (Geant4 11.4.2, ROOT, compilers, Python packages) is defined for Linux-64 in `pixi.toml` and managed with [pixi](https://pixi.sh).


The simulation strategy is explained in detail in the following reference:

    I. Stefanescu, M. Christensen, R. Hall-Wilton, S. Holm-Dahlin, K. Iversen,
    M. Klein, D. Mannix, J. Schefer, C.J. Schmidt, W. Schweika and U. Stuhr
    Performance study of the Jalousie detector baseline design for the ESS thermal
    powder diffractometer HEIMDAL through GEANT4 simulations,
    Journal of Instrumentation, 14 P10020, 2019.

https://iopscience.iop.org/article/10.1088/1748-0221/14/10/P10020

The usage of the code is sketched in the figures included below, showing the simulation flow:

<img width="717" alt="Screenshot 2022-06-08 at 13 31 12" src="https://user-images.githubusercontent.com/54177908/172606854-c245faa2-4672-4e82-8b5a-94c916e7cfff.png">


<img width="721" alt="Screenshot 2022-06-08 at 13 31 19" src="https://user-images.githubusercontent.com/54177908/172606379-1570482b-1815-4922-9241-b6d141d4a9ff.png">

See also the presentation uploaded to this Indico page (restricted access):

https://indico.esss.lu.se/event/3049/


Contents
--------

1. [Geometry definition](#1---geometry-definition) – How the detector (segments, modules, cathode strips, wires and gas voxels) is built in Geant4, which classes build it, and the format of the voxel lookup table.
2. [Physics list](#2---physics-list) – The Geant4 physics list used (QGSP_BERT_HP) and why it suits thermal neutrons.
3. [Primary generator](#3---primary-generator) – How neutrons are read from the VITESS input file, how to choose the input file, how events and runs map to neutrons, and the input file format.
4. [Tracking](#4---tracking) – How a neutron is detected: conversion in the Boron layer, energy deposit of the alpha and 7Li in the gas voxels, the choice of the detection voxel, and how the voxel is identified from its volume name.
5. [Usage](#5---usage) – Setting up the environment, building the code, running the simulation and the full analysis pipeline, and quick troubleshooting.
6. [Usage for debugging and learning purposes](#6---usage-for-debugging-and-learning-purposes) – How to switch on the Geant4 verbose output to inspect individual tracks.
7. [Data analysis with ROOT](#7---data-analysis-with-root) – The columns of the simulation output file and the ROOT scripts that turn it into trees with wavelength, 2theta, d-spacing and voxel centers.



1 - GEOMETRY DEFINITION
------------------------

The POWTEX detector is built out of a number of large wire counters with trapezoidal shapes called segments. Each segment consists of two identical Multi Wire Proportional Counters sharing a segmented cathode. The Boron layer (neutron converter made of enriched 10B4C) is applied on the inner sides of the segment walls and on each side of the segmented cathode. The transportation and mounting of the segments in the detector frame is greatly facilitated by assemblying 8 segments in a common structure called module. In order to increase the detection efficiency, the individual modules are mounted in the detector frame such that the angle between the incoming neutron and the Boron layer is 10 deg.

In our GEANT4 model, detector voxels are implemented as small volumes filled with the detector counting gas. These gas voxels are arranged side by side to fill the space between the central cathode and the detector housing, in direct contact with a thin layer of the neutron converter (10B4C). In the real detector the neutron converter is deposited on the Aluminum-alloy of the housing and cathode by a high-temperature evaporation process called PVD. How a neutron is detected in these gas voxels is described in section 4 (Tracking).

The cathode is segmented into 192 strips that have a constant angular resolution of 0.468
deg for a distance sample2detector of 800 cm. Each MWPC is read-out by 16 wires. In the real detector the wires and strips are independently read-out and the position of the detected neutron is determined by taking the coincidence signal between the wires and strips. This leads to a sensitive detector volume consisting of 192 (strips) x 16 (wires) x 2 (counters) = 6144 voxels per counter.

The detector setup is defined/constructed in the refactored class hierarchy by using the technical specifications from CDT. The detector segment is built by using the AssemblyVolume() class comprising the 5 independent daughter volumes: detector housing, the Boron converter on the detector housing, the Boron layer on one side of the cathode, the Boron layer on the other side of the cathode and the cathode substrate. Furthermore, the detector module is an 'assembled volume' made of 8 identical copies of the segment. The module is then copied as many times as wished by the user and positioned at 800 cm around the sample position in cylindrical geometry.

The *PowtexConstruction.cc* file contains the PowtexConstruction() class which is responsible for the construction and placement of the detector in the world volume. The detector construction has been refactored into modular classes for better maintainability:

- **PowtexMaterialsCatalog** (PowtexMaterialsCatalog.hh/cc): Centralized material creation and management
- **MantleDetectorBuilder** (MantleDetectorBuilder.hh/cc): Builds the geometry and lookup table of the Mantle detector (called *Mantel*, German for mantle, in the CDT documents)
- **MantleVoxelGrid** (MantleVoxelGrid.hh/cc): Helper container for building Jalousie-style gas voxels
- **WriteLookupTable** (LookupTableWriter.hh/cc): Writes the Mantle and endcap voxel lookup tables used by analysis scripts
- **DetectorConfig** (DetectorConfig.hh): Configuration structures for detector geometry parameters
- **DetectorComponent** (DetectorComponent.hh): Lightweight interface for detector subcomponents

The old inline implementation files (PowtexMantelConstruct.icc, PowtexMaterials.icc, and associated .ihh files) have been moved to the `archive/` subdirectories for reference.

In the real detector the common cathode separating the two wire counters in the detector  segment is segmented into strips that cover the same solid angle with respect to the sample position. The gas voxels are being built taking into account the geometry of the real detector voxels (determined by the wire pitch and strip size) and the symmetry of the system. The strips have trapezoidal shapes and their size increases from the center of the segment to the edges (as their location from the sample increases). Also, the strips belonging to the same wire counter (same side of the cathode) are  mirrored with respect to the line that defines the cathode center. The voxels in the second counter (the other side of the cathode) are also a mirrored copy with respect to the cathode plane of the voxels in the first counter. Therefore, out of the 6144 voxels of a detector segment one has to create only 192/2 x 16 = 1536 individual voxels volumes. The sensitive area of the segment will be filled with gas voxels belonging to 4 groups. Thus, in the geometry construction class  the naming 'top left' and  'top right' refer to the voxels filling the upper counter, left and right of the cathode center, respectively, (just remember that in the POWTEX Mantle detector the segments are mounted in horizontal position). The naming  'bottom left' and 'bottom right' refers to the bottom counter (located below the cathode), left and right of the cathode center, respectively. Each gas voxel is named `GasLayer_MA_S<sss>_W<ww>_P<p>` (see section 4): the strip number S runs from 0 to 191 across the segment (95 down to 0 from the centre to the edge in the right half, 96 to 191 in the left half), the wire number W from 0 (closest to the sample) to 15, and the plane (counter) P is 1 for the top counter and 0 for the bottom one.

The full Mantle ring has `no_modulesM` = 29 modules (`MantleConfig` in `DetectorConfig.hh`). Which of them are built is chosen in the macro with `/powtex/detector/mantleModules` (see section 5.3).

**Generation of the voxel lookup table**

In order to convert the data from the TOF space to the wavelength space one needs to know the precise location in the coordinate space of the voxel in which the neutron was detected. Each time the code is executed, it writes two lookup tables with the x-, y- and z- coordinates of the centers of the gas voxels with respect to the origin of the reference system (i.e., the sample position) into `data/intermediate_files/`:

- *MantleLookupTablePowtex.txt*: the Mantle voxels;
- *SumoLookupTablePowtex.txt*: the voxels of both endcaps in one file.

Both tables have the same columns. The beginning of the Mantle table:

 |     id      | detector | type | sector | cassette | plane | strip | wire |  x-voxel  |  y-voxel  |  z-voxel  |
 |-------------|----------|------|--------|----------|-------|-------|------|-----------|-----------|-----------|
 | 70000109600 |    7     |  0   |   0    |    0     |   1   |  96   |  0   |  458.652  | -665.240  |   3.339   |
 | 70000009600 |    7     |  0   |   0    |    0     |   0   |  96   |  0   |  458.221  | -665.663  |   3.339   |
 | 70000109500 |    7     |  0   |   0    |    0     |   1   |  95   |  0   |  458.652  | -665.240  |  -3.339   |
 | 70000009500 |    7     |  0   |   0    |    0     |   0   |  95   |  0   |  458.221  | -665.663  |  -3.339   |
 | 70000109601 |    7     |  0   |   0    |    0     |   1   |  96   |  1   |  469.719  | -676.517  |   3.404   |
 | 70000009601 |    7     |  0   |   0    |    0     |   0   |  96   |  1   |  469.288  | -676.939  |   3.404   |

 and so on .......

The beginning of the endcap table:

 |     id      | detector | type | sector | cassette | plane | strip | wire |  x-voxel  |  y-voxel  |  z-voxel  |
 |-------------|----------|------|--------|----------|-------|-------|------|-----------|-----------|-----------|
 | 81000000000 |    8     |  1   |   0    |    0     |   0   |   0   |  0   |  -92.794  |  -98.817  |  868.709  |
 | 81000100000 |    8     |  1   |   0    |    0     |   1   |   0   |  0   |  -88.599  | -102.195  |  869.653  |
 | 81000000001 |    8     |  1   |   0    |    0     |   0   |   0   |  1   |  -96.857  | -103.165  |  868.389  |
 | 81000100001 |    8     |  1   |   0    |    0     |   1   |   0   |  1   |  -92.432  | -106.750  |  869.386  |

 and so on ....... (the rear endcap, detector 9, follows the frontal one in the same file)

where:

	id = voxel ID, 11 digits: D T SE C P STR WI, made of the next seven columns; see ./docs/voxel_numbering.md.

	detector = detector system ID, = 7 for the Mantle, 8 for the frontal endcap and 9 for the rear endcap.

	type = 0 for the Mantle; the type of the SUMO module, 1 to 5, for the endcaps (see ./docs/voxel_numbering.md).

	sector = position around the beam, from 0: on the Mantle the Mantle module, up to no_modulesM - 1 (`MantleConfig`), i.e. 28 for the full Mantle (29 modules); on the endcaps the azimuthal (phi) sector, up to n_sectors - 1 (`SumoConfig`), i.e. 23 for a full endcap (24 sectors).

	cassette = on the Mantle the segment in the Mantle module, from 0 to 7; on the endcaps the cassette in the SUMO module, from 0 to cassettes - 1 (SUMO modules of types 1 to 5 have 2, 3, 4, 6 and 8 cassettes).

	plane = counter (cathode side), 0 or 1. On the Mantle 1 is the top counter and 0 the bottom one; on the endcaps plane 1 is on the side of the next cassette.

	strip = strip number: 0 to 191 on the Mantle (see above), 0 to 15 on the endcaps.

	wire = wire number. It takes values from 0 to 15.

	x-voxel, y-voxel, z-voxel = coordinates of the voxel centers with respect to the sample position, which is located at (0,0,0).


2 - PHYSICS LIST
------------------

 The physics processes are defined in the built-in library **QGSP_BERT_HP**.
 This library contains the standard electromagnetic processes and the high
 precision neutron model valid for neutrons with energies below 20 MeV.
 It is one of the standard libraries recommended for use in thermal neutron scattering
 applications, radiation protection and shielding applications.

3 - PRIMARY GENERATOR
--------------------------

The primary generator is defined in the *src/primary/PrimaryGenerator.cc* file.
The PrimaryGenerator() class reads the primary information from the Vitess ascii file and generates a
primary vertex for each neutron trajectory in the file. The vertex position is at the sample position, which corresponds to the origin of the center of reference in the GEANT4 simulation. The neutron travels in the direction specified by the SetMomentum() method.
The starting time of the neutrons from the sample position corresponds to the
time-of-flight value read from the ascii file, which is the flight-time through the
VITESS instrument. The final time-of-flight equals the VITESS time-of-flight plus the
travel time of the neutron from the sample until it disappears by absorption
(detection) in the detector volume or scatters off some material present in the setup and leaves the World volume (the mother volume).

Four sample files are provided as an example with the code. These files ar located in
the directory called *VitessDataPOWTEX*.

The *noutascii_reduced.dat* file contains the first 100 neutrons events from the large file
*noutascii_biosample_r.dat*, which can be found at the following link:

https://project.esss.dk/owncloud/index.php/s/pRxCSh8aGA2sHEz

The small file should be used whenever visualization is wanted and for
debugging purposes, see point 6 below. The large sample file contains ~1.1*10^7 neutron trajectories generated by Vitess for a biosample. A calculation of the detector response consisting of 30 Mantle modules and a sample file of this size takes around ~8 h on my MacBookPro 8-Core Intel Core i9, 2.4 GHz.

**Configuration of the input file:**

The input file path is configurable at runtime via three methods (in order of priority):

1. **Command-line argument (highest priority):** Pass the input file path directly to the executable. This will override any macro file configuration: a later `/powtex/source/inputFile` keeps the command-line path and only rewinds to its first neutron.

   ```
	% ./build/Powtex --input-file /path/to/data/file.dat macros/run.mac
   ```

2. **Macro command:** Set the input file via the `/powtex/source/inputFile` command in your macro file. The default macro file (`macros/run.mac`) includes this command:

   ```
	/powtex/source/inputFile data/input/VitessDataPOWTEX/isotrop_reduced.dat
   ```

	To use a different file, edit this line in your macro file before running the simulation.

3. **Interactive UI command:** When running in interactive mode, you can set the input file before executing the macro:

   ```
   % ./build/Powtex
   PreInit> /powtex/source/inputFile /your/path/to/file.dat
   PreInit> /control/execute macros/run_interactive.mac
   ```

The input file configuration is handled by the `PrimaryGeneratorMessenger` class, which provides the UI command infrastructure. No code recompilation is needed to change the input file path.

**Events and runs:** one Geant4 event is one neutron (one data line of the input file).

- Setting the input file opens it at its first neutron and counts its neutrons; the count is available in macros as the alias `{nNeutrons}` (e.g. `/control/echo {nNeutrons}`).
- `/run/beamOn N` simulates the next N neutrons. A run continues where the previous run stopped: `/run/beamOn 1000` twice simulates neutrons 1–1000, then 1001–2000.
- A bare `/run/beamOn`, without a number, simulates **all** neutrons not yet simulated. Do not type it to fire a single test event: with a large input file it simulates the whole file.
- The run stops after the last neutron of the file. A further `/run/beamOn` simulates nothing and prints a warning until the input file is set again.
- At the end of every run Powtex prints which neutrons it simulated, e.g. "This run simulated neutrons 1001-2000 of 11352".

Both `macros/run.mac` and the visualization macros include default input file definitions:
- `run.mac`: Uses `isotrop_reduced.dat` for batch mode simulation
- `vis.mac`: Uses `noutascii_reduced.dat` for visualization with the default viewer setup
- `vis_qt_single.mac`: Uses `noutascii_reduced.dat` and is the preferred visualization macro when launching GUI

**Input File Format Specification:**

The input file must be a plain text file with **9 space-separated columns per line**. 
Lines starting with `#` are treated as comments and skipped. Empty lines are also ignored. A line with fewer than 9 values is skipped with a warning when the file is set.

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

**Note:** Quantities in the last three columns are called *direction cosines* in VITESS.

**Coordinate System Transformation:**
VITESS uses X as the beam axis, while Geant4 uses Z as the beam axis. The simulation automatically applies the transformation:
- Geant4 X ← VITESS Z
- Geant4 Y ← VITESS Y
- Geant4 Z ← VITESS X (+ optional sample_shift)

This transformation is applied to both position and direction vectors.

The file *src/primary/PrimaryGeneratorAction.cc.GPS* is also provided for the case the user wishes to
generate monochromatic neutrons from a source located at the sample position in order to test the detector setup. To use it, replace the *src/primary/PrimaryGeneratorAction.cc* file, recompile, and run as usual (see section 5):

% cp src/primary/PrimaryGeneratorAction.cc src/primary/PrimaryGeneratorAction.cc.file

% cp src/primary/PrimaryGeneratorAction.cc.GPS src/primary/PrimaryGeneratorAction.cc

% ./scripts/compile_Powtex_cmake.sh

% ./Powtex --input-file data/input/VitessDataPOWTEX/isotrop_reduced.dat macros/run.mac


4 - TRACKING
------------------

The primary particles (neutrons) hit the neutron converter and are absorbed there with some probability. The absorption produces two reaction products, a 7Li-ion and an alpha-particle, and one of them may escape the Boron converter. It then travels through the gas voxel closest to the escape position, losing its kinetic energy through collisions with the gas (Ar-CO2 mixture) until it comes to rest. The energy deposits of the alpha and the 7Li in one voxel are summed, and the gas voxel with the largest energy deposit is chosen as the detection voxel. Only this voxel is written to the output, as one line per detected neutron.

To compute these energy deposits, Geant4 moves each particle (a *track*) through the geometry in small *steps*. A step ends at the boundary of a volume or at the next physics interaction, so it never crosses a volume boundary: it lies inside the volume of its starting point (*pre-step point*). For charged particles a further limit uses the *range*, the path length a particle with a given kinetic energy travels in a material until it comes to rest. Geant4 computes the range at start-up for every particle type and every material in the geometry from the stopping power dE/dx (energy lost per unit path length), by integrating dx = dE / (dE/dx) from zero up to the kinetic energy. By default, a step of an alpha or 7Li may be at most 20 % of its remaining range, as long as this range is above 0.1 mm. For every step, Geant4 gives the energy the particle deposited along it. An alpha or 7Li crossing a gas voxel therefore makes several steps inside that voxel, and the total energy deposited in the voxel is the sum over these steps. 

This sum includes the steps of both reaction products, so it does not tell the alpha and the 7Li apart. This is not a problem: the momentum of the absorbed thermal neutron is negligible, so by momentum conservation the two products fly apart in opposite directions. One goes into the substrate of the Boron layer (cathode or housing wall) and the other towards the gas, so practically every voxel is entered by only one of them.

The deposited energy is the last quantity the simulation computes for a reaction product. In the real detector the reaction product deposits the energy by ionising the gas: the freed electrons drift in the electric field to the wires, are multiplied in an avalanche near the wires, and induce the signals on the wires and strips that the readout electronics record. None of these steps is simulated. The model contains no electric field, and Geant4 does not transport these low-energy ionisation electrons. The detection voxel is therefore chosen from the deposited energy alone, not from simulated wire and strip signals. Simulating the drift and signal formation would need an interface to a dedicated gas-detector code such as GARFIELD. This approach would need a lot of additional computing time (atleast without additional ideas to save on compute), and remains outside the scope of the current work.

In the code, the steps described above are handled by the SteppingAction() class. The only tracks of interest are those of the charged particles (7Li and alpha) that reach a gas voxel inside the detector. SteppingAction passes every step of these particles in a gas voxel to the EventAction() class, which sums the energy deposited in each gas voxel. At the end of the event (one event = one neutron), EventAction chooses the voxel with the largest deposit and writes one line for it. 

To write out which voxel was hit, the code decodes the name of the voxel's physical volume. This name is generated automatically by the MakeImprint() method of the AssemblyVolume() class, which places the various volumes in the world volume. For the gas voxels, the name looks like this:

		av_XX_impr_YY_GasLayer_MA_S096_W03_P1_pv_ZZ          (Mantle)
		av_XX_impr_YY_GasLayer_EF_T3_C02_S07_W11_P1_pv_ZZ    (endcap)

where:

	XX - assembly volume instance number
	YY - assembly volume imprint number
	ZZ - index of the associated logical volume (not used)

	GasLayer_..._P1   -  name of the placed logical volume in the assembly

			where:
					GasLayer - name of the gas voxel logical volume
					MA, EF, ER - detector: Mantle, frontal endcap, rear endcap
					T - type of the SUMO module, 1 to 5 (endcap only)
					C - cassette, from 0 (endcap only)
					S - strip, from 0
					W - wire, from 0
					P - plane: counter (cathode side), 0 or 1

The other volumes follow the same scheme, `<part>_<MA|EF|ER>[_T<N>_C<cc>][_P<p>]`, with the parts `Haube`, `Converter Haube`, `Cathode Substrate`, `Converter Cathode`, `Shielding` and `Unread Gas`; the endcap housing walls add `_plo/_phi` (caps), `_wlo/_whi` (side walls) or `_slo/_shi` (front and back walls), and the Mantle's unread gas slabs beyond strips 0 and 191 add `_slo` and `_shi`.

On the Mantle, the imprint number gives the sector (module) and cassette (segment) number of the gas voxel that is entered by the charged particle escaping the Boron layer; on the endcaps it gives the sector. The strip, wire and counter (plane) come from the logical volume name. Together they are part of the information on the detected neutron that is saved in the output ascii file *(myfile_info.txt)* and it will be further processed offline with the help of ROOT scripts.

5 - USAGE
--------------

### 5.1 Set up the pixi environment

Install pixi (one time, see https://pixi.sh for other ways):

```bash
curl -fsSL https://pixi.sh/install.sh | sh
```

Create the environment from `pixi.toml` and `pixi.lock` (one time, run in the project root):

```bash
pixi install
```

Run single commands in the environment with `pixi run <command>`, or open a shell in it before building or running:

```bash
pixi shell
```

The `dev` environment adds `clangd` for editor support: `pixi shell -e dev`.

### 5.2 Build the code

Compile from the project root:

```bash
pixi run build
```

This runs `scripts/compile_Powtex_cmake.sh`, which cleans `build/`, configures CMake, builds the project, and copies the `Powtex` executable to the project root on success. pixi skips the build while `Powtex.cc`, `CMakeLists.txt`, `src/`, `include/`, this script and both executables are unchanged since the last build. To force a rebuild, run `./scripts/compile_Powtex_cmake.sh` inside `pixi shell`.

### 5.3 Run the simulation

Method 1: batch mode with macro-defined input file

```bash
./Powtex macros/run.mac
```

Method 2: override input file at runtime

```bash
./Powtex --input-file data/input/VitessDataPOWTEX/noutascii_reduced.dat macros/run.mac
```

Method 3: interactive mode and visualization

```bash
./Powtex
```

will run the simulation in interactive mode with command line input. Then in the Geant4 UI:

```
PreInit> /control/execute macros/vis.mac
```

If you want to force a specific interactive mode, use:

```bash
./Powtex --gui # for Qt interface
```
or
```bash
./Powtex --cli # for terminal (command line input)
```

When interactive mode with GUI starts without a macro file, the executable will try to load `macros/vis_qt_single.mac` for a GUI session and fall back to `macros/vis.mac` if needed.

For custom input in interactive mode, start with `./Powtex --cli`, which waits with the detector not yet built:

```
PreInit> /powtex/source/inputFile data/input/VitessDataPOWTEX/noutascii_reduced.dat
PreInit> /control/execute macros/run_interactive.mac
```

The GUI session has already built the detector through `vis_qt_single.mac`, so `run_interactive.mac` and `vis.mac` stop there at their `/powtex/detector/` commands. In the GUI, change the input file with `/powtex/source/inputFile` and start the run with `/run/beamOn`.

**Choosing the parts of the detector to build:** the geometry is built by `/run/initialize`, which every top-level macro in `macros/` calls. The `/powtex/detector/` commands before it choose what is built; after it, Geant4 refuses them:

```
/powtex/detector/enableMantle   true                # true | false
/powtex/detector/enableEndcap   both                # frontal | rear | both | none
/powtex/detector/mantleModules  0 1                 # <first> <count>: Mantle modules first..first+count-1
/powtex/detector/endcapSectors  both 0 2            # frontal|rear|both <first> <count>: phi sectors
/run/initialize
```

Mantle modules and endcap sectors are counted from 0, and `count` 0 means the whole ring (29 Mantle modules, 24 sectors per endcap), so it needs `first` 0. Built Mantle modules and endcap sectors keep their place in the full ring, and their sector numbers in the output are the same as in a full build. A window that does not fit the ring is refused and the macro stops. Without these commands, the full detector set in `include/DetectorConfig.hh` is built. `macros/run.mac` builds the full detector. `vis.mac`, `vis_qt_single.mac`, `run_interactive.mac`, `run_endcap_test.mac` and `dump_endcap_solids.mac` build Mantle modules 0–1 and sectors 0–1 of both endcaps, for quick runs; they share this window through `macros/debug_window.mac`. Started without a macro, `./Powtex --cli` waits for these commands and `/run/initialize`. A `/run/beamOn` before `/run/initialize` prints how to build the detector and is refused, and so is a `/run/beamOn` with the Mantle and both endcaps disabled: a batch macro stops there (exit code 1), an interactive session continues.

Available sample files in `data/input/VitessDataPOWTEX/`:
- `noutascii_reduced.dat` (100 events; fast test and visualization)
- `noutascii_biosample_r.dat` (large dataset)
- `isotrop.dat`
- `isotrop_reduced.dat`

### 5.4 Full analysis pipeline

To run the full simulation and ROOT analysis chain in one command:

```bash
pixi run analysis
```

This builds `Powtex` first if the code changed, then runs `scripts/run_full_analysis.sh`.

This generates analysis outputs in `data/output/` including:
- `powtex.root`
- `powtex_lookup.root`
- `powtex_new_cal.root`
- `detections.csv`

### 5.5 Quick troubleshooting

| Issue | Solution |
|-------|----------|
| `Powtex` command not found | Run from project root with `./Powtex` or use `./build/Powtex` |
| Geant4 variables missing | Run in the pixi environment: `pixi shell` or `pixi run <command>` |
| ROOT not found | ROOT is part of the pixi environment: run in `pixi shell` |
| Build fails | Clean rebuild: `rm -rf build/* && pixi run build` |
| Visualization is slow/stuck | Use `noutascii_reduced.dat` instead of large input files |


6 - USAGE for debugging and learning purposes
--------------------------------------------

    If you want to get familar with the model and investigate the tracking results you can
    save the standard GEANT4 output information in a file:

	% ./Powtex macros/run.mac | tee test.out

    The standard Geant4 verbosity can be activated via the following UI commands in the
    run.mac macro:

	 /run/verbose 1
	 /event/verbose 1
 	 /tracking/verbose 1

 	 It is recommended to run these 'debugging' runs including the visualisation of the
 	 setup with the 'noutascii_reduced.dat' file included in the VitessDataPOWTEX
 	 directory.
 	 This reduced file contains only the first 100 neutron trajectories from the large
 	 file.

 	 In the case of running with a large VITESS input file it is recommended to set the UI
 	 commands above to 0 in order to avoid a slowing down the calculation.

7 - DATA ANALYSIS WITH ROOT
---------------------------

	https://root.cern/

The results of the tracking performed by the SteppingAction() and EventAction() classes are saved in ascii format in the *data/intermediate_files/myfile_info.txt* output file. 
Each line of the file corresponds to a detected neutron in the detector and consists of the information that allows for the hardware (voxel ID: sector, cassette, plane, strip and wire numbers) and spatial identification of the position of the neutron detected in the detector volume (x, y, z coordinates with respect to the sample position). A neutron whose reaction products deposit no energy in the gas writes no line:
	
 | tof [ns]  | StepNo | dd |     id      | detector | type | sector | cassette | plane | strip | wire |  weight  | Edep[MeV]|  x-pos  |  y-pos   |   z-pos  | neutron# |
 |-----------|--------|----|-------------|----------|------|--------|----------|-------|-------|------|----------|----------|---------|----------|----------|----------|
 | 24195785  |   3    | 10 | 94014100312 |    9     |  4   |   1    |    4     |   1   |   3   |  12  | 7.581e-13| 1.41968  | 443.242 | -389.924 | -902.118 |    12    |
 | 9495032   |   3    | 10 | 81010101512 |    8     |  1   |   1    |    0     |   1   |  15   |  12  | 4.906e-12| 0.199538 | -206.672| -100.861 | 1097.43  |    15    |
 | 24906771  |   3    | 20 | 70004018501 |    7     |  0   |   0    |    4     |   0   |  185  |  1   | 6.38e-13 | 0.830618 | 522.289 | -637.144 | 746.701  |    81    |
 | 10916307  |   4    | 20 | 70000102504 |    7     |  0   |   0    |    0     |   1   |  25   |  4   | 6.788e-12| 0.856197 | 502.97  | -701.276 | -565.751 |    103   |
 | 38982132  |   5    | 10 | 70003108008 |    7     |  0   |   0    |    3     |   1   |  80   |  8   | 1.987e-13| 0.490994 | 598.897 | -718.6   | -123.57  |    140   |
	
 and so on .......	

where:  
	
	tof = total time-of-flight in [ns] from the inception of the neutron in the Vitess moderator until the end of the reaction product's first step in the detection voxel (=t<sub>instr</sub> + t<sub>sample-detector</sub>)
	
	StepNo = step number of the reaction product (alpha or 7Li) at its first step in the detection voxel, i.e. the number of steps it made since it was created in the Boron converter. 
	
	dd = identifier for the Boron layer in which the neutron was absorbed. dd=10 if the absorption took place in the converter applied on the cathode and dd=20 if the conversion took place in the Boron layer applied on the segment housing.  
	
	id = voxel ID of the detection voxel, 11 digits D T SE C P STR WI made of the next seven columns. The ID, its fields and where each numbering starts are described in docs/voxel_numbering.md.

	detector = detector system ID: 7 for the Mantle, 8 for the frontal and 9 for the rear endcap.

	type = 0 on the Mantle; the type of the SUMO module (1 to 5) on the endcaps (see ./docs/voxel_numbering.md).

	sector = position around the beam, from 0: the Mantle module on the Mantle, the phi sector on the endcaps.

	cassette = segment number (Mantle, 0 to 7) or cassette number (endcaps), from 0.

	plane = counter (cathode side), 0 or 1.

	strip, wire = strip and wire number, from 0.
	
	weight = neutron weight. Value inherited from VITESS. 
	
	Edep = energy deposited by the reaction products in the Ar-CO2 material of the detection voxel (Geant4 G4Step::GetTotalEnergyDeposit(), summed over all steps of the alpha and the 7Li in the voxel). In MeV units. 
	
	x-pos, y-pos, z-pos = spatial coordinates (mm) of the end point of the reaction product's first step in the detection voxel (Geant4 post-step point), i.e. just inside the voxel, at most one step length from where it entered. Coordinates measured with respect to the sample position, which is located at (0,0,0).
	
	neutron# = index of the neutron in the input file (1-based, counting the valid data lines). Neutrons that are not detected write no line, so the indices have gaps.
	
The data included in the ascii file is first sorted into the root file *data/output/powtex.root* with the help of the script *CreatePowtexTree.C*. With the help of this script each line in the file (i.e., each neutron event) is converted into an entry of the 'powtex_ev' root tree. 
Each script contains one function named after the file; run it from the project root:

	% root -l -q 'analysis/CreatePowtexTree.C()'



If you want to check the content of the *powtex.root* file:

	% root -l data/output/powtex.root
	root[0] .ls                        (to list the content of the rootfile)
	root[1] powtex_ev->Show(10)        (show content of entry #10 of the root tree powtex_ev)

	       ======> EVENT:10
 		tof             = 22071154
		step_no         = 3
 		coat            = 10
 		id              = 70001009300
 		detector        = 7
 		type            = 0
 		sector          = 0
 		cassette        = 1
 		plane           = 0
 		strip           = 93
 		wire            = 0
 		energy          = 0.866939
 		weight          = 1.786e-12
 		posx            = 476.834
 		posy            = -660.048
 		posz            = -14.4044
 		neutron         = 293


	root[..] .q           (quit ROOT)

The script *ReadLookupTables.C* reads in the voxel lookup tables (Mantle and endcaps) generated during the execution of the code and creates the rootfile powtex_lookup that contains one root tree in which the entries are the individual detector voxels, found by their voxel ID. This script is executed in the same way as the previous one.

The script *ComputeScattering.C* reads in the powtex.root and powtex_lookup.root files. This script does several things:
	- it uses the position and TOF information for each detected neutron to calculate the distance from the sample (variable *rad*), the 2theta and phi angles, the wavelength lambda and the d_spacing.
	- it creates a new root tree *powtex_new* which contains the same branches as the old data tree *powtex_ev* plus a few new branches storing the wavelength, 2theta, phi, d_spacing, etc.
	- it loops over all neutron events stored in the *powtex_new* tree and for each neutron event it finds the center of the voxel by its voxel ID in the powtex_lookup.root file. The voxel centers are saved in the powtex_new_cal.root file as the branches *nvoxel_x, nvoxel_y* and  *nvoxel_z* of the powtex_new_cal *tree friend* (read here the concept of *tree friend*: https://root.cern/root/htmldoc/guides/users-guide/Trees.html#example-3-adding-friends-to-trees). The tree friend *powtex_new_cal* will have the same number of entries as the event data tree *powtex_new*. The branches of the tree friend can be easily accessed like any other branch of the *powtex_new* event tree after being opened with the help of the 'AddFriend' method:

	% root -l data/output/powtex.root
	root[0] powtex_new->AddFriend("powtex_new_cal","data/output/powtex_new_cal.root")
	root[1] powtex_new->Draw("nposx")                  (it draws the histogram containing the x-pos data of all detected neutrons)
	root[2] powtex_new->Draw("n_voxel")                  (it draws the histogram containing the x-coordinates of the voxel centers for all detected neutrons)

ROOT commands that are often used to plot and analyze these files are listed in [analysis/README.md](analysis/README.md#interactive-analysis-with-root).







