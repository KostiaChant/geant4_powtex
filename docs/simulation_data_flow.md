# POWTEX Simulation Data And Control Flow

```mermaid
flowchart LR
  subgraph USER["Project-specific code in this repository"]
    MAIN["Powtex.cc\\nmain()"]
    PC["PowtexConstruction\\nConstruct()"]
    PMC["PowtexMaterialsCatalog\\nBuild()"]
    MDB["MantelDetectorBuilder\\nConstruct()"]
    JVG["JalousieVoxelGrid\\nBuild()"]
    MLTW["MantelLookupTableWriter\\nWrite()"]
    DUG["DefineUserGas\\ncustom gas properties"]
    PGA["PrimaryGeneratorAction\\nctor + GeneratePrimaries()"]
    PG["PrimaryGenerator\\nGeneratePrimaryVertex()"]
    PGM["PrimaryGeneratorMessenger\\nSetNewValue()"]
    CLI["Command line args\\n--input-file/-f PATH\\n--gui | --cli | -i"]
    MAC["Macro command\\n/powtex/source/inputFile PATH"]
    SA["SteppingAction\\nUserSteppingAction()"]
    IN["Input neutron tracks\\ndata/input/VitessDataPOWTEX/*.dat"]
    OUT1["data/intermediate_files/myfile_info.txt\\n(event-level detector hits)"]
    OUT2["data/intermediate_files/LookupTablePowtex.txt\\n(voxel geometry lookup)"]
    ANA["analysis/*.C\\nROOT post-processing"]
  end

  subgraph G4["Geant4 default framework/package components"]
    RM["G4RunManager"]
    PHYS["QGSP_BERT_HP\\nstandard Geant4 physics list"]
    API_DET["G4VUserDetectorConstruction API"]
    API_GEN["G4VUserPrimaryGeneratorAction API"]
    API_STEP["G4UserSteppingAction API"]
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
  MAIN -->|ctor arg *theDetector| SA

  RM --> PHYS
  RM --> PC
  RM --> PGA
  RM --> SA

  PC -.implements.-> API_DET
  PGA -.implements.-> API_GEN
  SA -.implements.-> API_STEP

  PC -.GetNoSegments() at ctor.-> SA
  PC --> PMC
  PMC --> DUG
  DUG --> MAT
  PC --> MDB
  MDB --> JVG
  MDB --> MLTW
  MDB --> PMC

  PGA -->|GeneratePrimaries| PG
  UIEXEC --> UI
  UI --> MAC
  MAC -->|inputFile command| PGM
  PGM -->|SetInputFilePath| PG
  PG -.owns.-> PGM
  IN --> PG
  PG --> EVT
  PHYS --> EVT
  PC --> EVT

  EVT --> SA
  SA --> OUT1
  MDB --> OUT2

  OUT1 --> ANA
  OUT2 --> ANA

  classDef user fill:#ffe9c9,stroke:#cc7a00,color:#2a1a00,stroke-width:1.5px;
  classDef g4 fill:#d9ecff,stroke:#2f6fad,color:#0b2a44,stroke-width:1.5px;
  classDef cfg fill:#ececec,stroke:#5a5a5a,color:#202020,stroke-width:1.5px;

  class MAIN,PC,PMC,MDB,JVG,MLTW,DUG,PGA,PG,PGM,SA,IN,OUT1,OUT2,ANA user;
  class RM,PHYS,API_DET,API_GEN,API_STEP,EVT,MAT,UI g4;
  class UIEXEC g4;
  class CLI,MAC cfg;
```

Legend:
- Orange nodes: explicitly coded in this repository.
- Blue nodes: components provided by Geant4 by default.
- Gray nodes: runtime configuration inputs for the primary source file.
- Primary source precedence: command-line --input-file/-f sets and locks the path; later macro updates are ignored.
- Interactive session selection: --gui forces Qt UI, --cli forces terminal UI, -i enables interactive mode.
- Refactored architecture: PowtexConstruction delegates to modular classes (PowtexMaterialsCatalog, MantelDetectorBuilder) for materials and geometry construction.
