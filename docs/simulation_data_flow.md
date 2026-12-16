# POWTEX Simulation Data And Control Flow

```mermaid
flowchart LR
  subgraph USER["Project-specific code in this repository"]
    MAIN["Powtex.cc\\nmain()"]
    RM["PowtexRunManager (Powtex.cc)\\nG4RunManager subclass\\nrefuses beamOn without a detector"]
    CFG["DetectorConfig.hh\\nPowtexDetectorConfig"]
    PC["PowtexConstruction\\nConstruct()"]
    PDM["PowtexDetectorMessenger\\nSetNewValue()"]
    PMC["PowtexMaterialsCatalog\\nBuild()"]
    DUG["DefineUserGas\\ncustom gas properties"]
    MDB["MantleDetectorBuilder\\nConstruct()"]
    JVG["MantleVoxelGrid\\nBuild()"]
    LTW["WriteLookupTable()\\nLookupTableWriter.hh/cc"]
    EDB["EndcapDetectorBuilder\\nConstruct() (frontal, rear)"]
    ODS["CDT workbook (.ods)\\ndata/, not in git"]
    GEN["python_helper_scripts/\\nods_to_workbook_header.py\\n(run by hand)"]
    SWD["SumoWorkbookData.hh\\n(generated from CDT workbook)"]
    SWC["SumoWorldCorners()\\n8 corners per SUMO module type"]
    SVG["SumoVoxelGrid\\nBuild()"]
    PGA["PrimaryGeneratorAction\\nctor + GeneratePrimaries()"]
    PG["PrimaryGenerator\\nGeneratePrimaryVertex()\\none neutron per event"]
    PGM["PrimaryGeneratorMessenger\\nSetNewValue()"]
    CLI["Command line args\\n--input-file/-f PATH\\n--gui | --cli | -i"]
    MAC["Macro commands\\n/powtex/source/inputFile PATH\\n/powtex/detector/... (before /run/initialize)"]
    SA["SteppingAction\\nUserSteppingAction()"]
    EA["EventAction\\nAddGasStep(), EndOfEventAction()"]
    RA["RunAction\\nEndOfRunAction()"]
    IN["Input neutron tracks\\ndata/input/VitessDataPOWTEX/*.dat"]
    OUT1["data/intermediate_files/myfile_info.txt\\n(event-level detector hits)"]
    OUT2["data/intermediate_files/MantleLookupTablePowtex.txt\\n(Mantle voxel centres)"]
    OUT3["data/intermediate_files/SumoLookupTablePowtex.txt\\n(endcap voxel centres)"]
    ANA["analysis/*.C\\nROOT post-processing"]
  end

  subgraph G4["Geant4 default framework/package components"]
    PHYS["QGSP_BERT_HP\\nstandard Geant4 physics list"]
    API_DET["G4VUserDetectorConstruction API"]
    API_GEN["G4VUserPrimaryGeneratorAction API"]
    API_STEP["G4UserSteppingAction API"]
    API_EVT["G4UserEventAction API"]
    API_RUN["G4UserRunAction API"]
    EVT["Event and tracking kernel\\n(G4Event/G4Track/G4Step)"]
    MAT["G4NistManager and G4Material"]
    UI["G4UImanager and G4VisExecutive"]
    UIEXEC["G4UIExecutive\\n(Qt/tcsh interactive session)"]
  end

  CLI --> MAIN
  MAIN --> RM
  MAIN --> UI
  MAIN --> UIEXEC
  MAIN -->|ctor arg inputFileFromCommandLine| PGA
  MAIN -->|ctor arg *theDetector| EA
  MAIN -->|ctor arg *event_action| SA
  MAIN -->|ctor arg generator| RA

  RM --> PHYS
  RM --> PC
  RM --> PGA
  RM --> SA
  RM --> EA
  RM --> RA

  PC -.implements.-> API_DET
  PGA -.implements.-> API_GEN
  SA -.implements.-> API_STEP
  EA -.implements.-> API_EVT
  RA -.implements.-> API_RUN

  CFG --> PC
  PC -.segment count, window starts at ctor.-> EA
  PC --> PMC
  PMC --> DUG
  DUG --> MAT
  PC -->|if enable_mantle| MDB
  MDB --> JVG
  MDB --> LTW
  PC -->|one per enabled side| EDB
  ODS --> GEN
  GEN --> SWD
  SWD --> SWC
  EDB --> SWC
  EDB --> SVG
  EDB --> LTW
  MDB --> PMC
  EDB --> PMC

  PGA -->|GeneratePrimaries| PG
  UIEXEC --> UI
  UI --> MAC
  MAC -->|inputFile command| PGM
  MAC -->|detector commands| PDM
  PGM -->|SetInputFilePath| PG
  PDM -->|parts and windows to build| PC
  PG -.owns.-> PGM
  PC -.owns.-> PDM
  IN --> PG
  PG --> EVT
  PHYS --> EVT
  PC --> EVT

  EVT --> SA
  SA -->|alpha/7Li gas steps| EA
  PG -.neutron index via G4VUserEventInformation.-> EA
  PG -.neutrons read.-> RA
  EA --> OUT1
  LTW --> OUT2
  LTW --> OUT3

  OUT1 --> ANA
  OUT2 --> ANA
  OUT3 --> ANA

  classDef user fill:#ffe9c9,stroke:#cc7a00,color:#2a1a00,stroke-width:1.5px;
  classDef g4 fill:#d9ecff,stroke:#2f6fad,color:#0b2a44,stroke-width:1.5px;
  classDef cfg fill:#ececec,stroke:#5a5a5a,color:#202020,stroke-width:1.5px;
  classDef data fill:#fff7cc,stroke:#b89b00,color:#3a3000,stroke-width:1.5px;

  class MAIN,RM,PC,PDM,PMC,MDB,JVG,LTW,EDB,SWC,SVG,DUG,PGA,PG,PGM,SA,EA,RA,GEN,ANA user;
  class IN,OUT1,OUT2,OUT3,ODS data;
  class PHYS,API_DET,API_GEN,API_STEP,API_EVT,API_RUN,EVT,MAT,UI g4;
  class UIEXEC g4;
  class CLI,MAC,CFG,SWD cfg;
```

Legend:
- Orange nodes: explicitly coded in this repository.
- Blue nodes: components provided by Geant4 by default.
- Yellow nodes: data files (input tracks, the CDT workbook, the files Powtex writes), as in `output_analysis_pipeline.md`.
- Gray nodes: configuration inputs — command-line flags, macro commands, `DetectorConfig.hh`, and the generated `SumoWorkbookData.hh`.
- Primary source precedence: command-line --input-file/-f sets and locks the path; a later `/powtex/source/inputFile` keeps that path but rewinds to its first neutron.
- One event is one neutron. Runs continue through the input file; a bare `/run/beamOn` simulates all neutrons not yet simulated, and the alias `{nNeutrons}` holds the file's neutron count. RunAction reports which neutrons each run simulated.
- SteppingAction passes every step of an alpha or 7Li in a gas voxel to EventAction, which sums the energy deposit per voxel and, at the end of the event, writes one line for the voxel with the largest deposit.
- Interactive session selection: --gui forces Qt UI, --cli forces terminal UI, -i enables interactive mode.
- PowtexConstruction delegates to PowtexMaterialsCatalog for materials, to MantleDetectorBuilder for the Mantle and to one EndcapDetectorBuilder per enabled endcap side (`enable_*` flags of `PowtexDetectorConfig`, set by `/powtex/detector/enableMantle` and `enableEndcap`).
- The macro builds the geometry with `/run/initialize`, so both lookup tables are written even by a macro without `/run/beamOn`. The `/powtex/detector/` commands before it choose the parts and the Mantle module and endcap sector windows; without them the full detector in `DetectorConfig.hh` is built.
- `SumoLookupTablePowtex.txt` is written only when an endcap is enabled; both endcap sides append to it.
- `Powtex.cc` exits with code 1 ("Output directory not found") if `data/intermediate_files/` is missing, before deleting anything; otherwise it deletes the three output files at start-up.
- `SumoWorkbookData.hh` is regenerated only by running `ods_to_workbook_header.py` by hand; the build never reads the workbook.
