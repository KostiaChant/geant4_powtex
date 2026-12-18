# POWTEX Class UML (Project Classes Vs Geant4 Base Classes)

```mermaid
classDiagram
direction LR

class PowtexConstruction {
  +Construct() G4VPhysicalVolume*
  +GetNoSegments() int
  +GetMantleModuleFirst() int
  +GetEndcapSectorFirst(Side side) int
  +GetMantleModulesCount() int
  +GetEndcapSectorsCount() int
  +BuildsAnyPart() G4bool
  +SetMantleEnabled(G4bool enabled) void
  +SetEndcapsEnabled(G4bool frontal, G4bool rear) void
  +SetMantleModuleWindow(G4int first, G4int count) void
  +SetEndcapSectorWindow(Side side, G4int first, G4int count) void
  -config_ : PowtexDetectorConfig
  -fMaterial : G4Material*
  -messenger_ : unique_ptr~PowtexDetectorMessenger~
}
class PowtexRunManager {
  +ConfirmBeamOnCondition() G4bool
}
class PowtexDetectorMessenger {
  +SetNewValue(G4UIcommand* command, G4String newValue)
  -fConstruction : PowtexConstruction*
  -fDetectorDirectory : G4UIdirectory*
  -fEnableMantleCmd : G4UIcmdWithABool*
  -fEnableEndcapCmd : G4UIcmdWithAString*
  -fMantleModulesCmd : G4UIcommand*
  -fEndcapSectorsCmd : G4UIcommand*
}
class DetectorComponent {
  <<interface>>
  +Construct(G4LogicalVolume* world) void
}
class MantleDetectorBuilder {
  +MantleDetectorBuilder(MantleConfig, PowtexMaterialsCatalog, MantleVisualization)
  +Construct(G4LogicalVolume* world) void
  -config_ : MantleConfig
  -materials_ : PowtexMaterialsCatalog
  -vis_ : MantleVisualization
  -module_first_ : G4int
  -module_count_ : G4int
}
class EndcapDetectorBuilder {
  +EndcapDetectorBuilder(SumoConfig, PowtexMaterialsCatalog, Side, EndcapVisualization)
  +Construct(G4LogicalVolume* world) void
  -config_ : SumoConfig
  -materials_ : PowtexMaterialsCatalog
  -side_ : Side (kFrontal / kRear)
  -vis_ : EndcapVisualization
  -tag_ : G4String (EF / ER)
  -det_id_ : G4int (8 / 9)
  -sector_first_ : G4int
  -sector_count_ : G4int
}
class PowtexMaterialsCatalog {
  +PowtexMaterialsCatalog()
  +Build() void
  +Gas() G4Material*
  +Haube() G4Material*
  +Converter() G4Material*
  +NonConverter() G4Material*
  +World() G4Material*
  -gas_mat_ : G4Material*
  -haube_mat_ : G4Material*
  -conv_mat_ : G4Material*
  -nconv_mat_ : G4Material*
  -world_mat_ : G4Material*
}
class MantleVoxelGrid {
  +MantleVoxelGrid(G4int strip_count_half, G4int wire_count)
  +Build(...) void
  +StripCountHalf() G4int
  +WireCount() G4int
  +LeftStrip(i) G4int
  +RightStrip(i) G4int
  +logicTrdGLtopleft : vector~vector~G4LogicalVolume*~~
  +logicTrdGLbottomleft : vector~vector~G4LogicalVolume*~~
  +logicTrdGLbottomright : vector~vector~G4LogicalVolume*~~
  +logicTrdGLtopright : vector~vector~G4LogicalVolume*~~
  +GLx1, GLx2, GLy1, GLy2, GLz : vector~vector~G4double~~
}
class SumoVoxelGrid {
  +SumoVoxelGrid(SumoTypeConfig, corners[8], sumoT, tag, ...)
  +Build(G4Material* gas, G4Colour side0, G4Colour side1) void
  +NStrips() G4int
  +NWires() G4int
  +Logical(K, S, W, side) G4LogicalVolume*
  +Center(K, S, W, side) G4ThreeVector
  +LocalCorner(s, w, p) G4ThreeVector
  +DParam(axis, dist) G4double
  +PlaneNodeShift(P, t, s, w) G4ThreeVector
  +WireSideShift(side, p0, p1, t, s, p) G4ThreeVector
  +MakeCell(pn[4], pf[4]) Cell
  +SumoTypeRotation() G4RotationMatrix
  +SumoTypeOrigin() G4ThreeVector
  -WorldCorner(c) G4ThreeVector
  -FaceNormal(q[4], toward) G4ThreeVector
  -CellAbout(pn[4], pf[4], center) Cell
}
class Cell {
  <<struct, nested in SumoVoxelGrid>>
  +xy : vector~G4TwoVector~ (8 corners)
  +halfz : G4double
  +center : G4ThreeVector
}
class VoxelRecord {
  <<struct>>
}
class SumoWorldCorners {
  <<function>>
  +SumoWorldCorners(G4int typeIndex) array~G4ThreeVector~ (8 corners)
}
class SumoWorkbookData {
  <<generated header>>
  +kSumoCassettes[5]
  +kSumoNPlanes[5]
  +kSumoLocalCorners, kSumoOrigin, kSumoAxisPoints
}
class WriteLookupTable {
  <<function>>
  +WriteLookupTable(file_path, vector~VoxelRecord~, label) void
}
class PrimaryGeneratorAction {
  +PrimaryGeneratorAction(const G4String& inputFileFromCommandLine = "")
  +GeneratePrimaries(G4Event*)
  -fPrimaryGenerator : PrimaryGenerator*
  -particleGun : G4ParticleGun*
}
class PrimaryGenerator {
  +GeneratePrimaryVertex(G4Event*)
  +SetInputFilePath(const G4String& filePath)
  +SetInputFilePathFromCommandLine(const G4String& filePath)
  +GetInputFilePath() const G4String&
  +GetNeutronsRead() G4long
  +GetNeutronsInFile() G4long
  +UpdateBeamOnDefault() void
  -OpenInputFile() void
  -fInputFilePath : G4String
  -fInputFileLockedByCommandLine : G4bool
  -fInputFile : std::ifstream
  -fNeutronsInFile : G4long
  -fNeutronsRead : G4long
  -fMessenger : PrimaryGeneratorMessenger*
}
class PrimaryGeneratorMessenger {
  +SetNewValue(G4UIcommand* command, G4String newValue)
  -fPrimaryGenerator : PrimaryGenerator*
  -fInputFileCmd : G4UIcmdWithAString*
  -fSourceDirectory : G4UIdirectory*
}
class SteppingAction {
  +SteppingAction(EventAction& eventAction)
  +UserSteppingAction(const G4Step*)
  -fEventAction : EventAction&
}
class EventAction {
  +EventAction(const PowtexConstruction& construction)
  +BeginOfEventAction(const G4Event*)
  +EndOfEventAction(const G4Event*)
  +AddGasStep(const G4Step*)
  +SetDetectedToDraw(G4int n) void
  +GetDetectedToDraw() G4int
  +GetDetectedThisRun() G4int
  +ResetDetectedThisRun() void
  -WriteDetection(...) void
  -fVoxelVisits : map~const G4VPhysicalVolume*, VoxelVisit~
  -fno_segments : int
  -fConstruction : const PowtexConstruction&
  -fMessenger : unique_ptr~EventActionMessenger~
  -fDetectedToDraw : G4int
  -fDetectedThisRun : G4int
}
class EventActionMessenger {
  +SetNewValue(G4UIcommand* command, G4String newValue)
  -fEventAction : EventAction*
  -fVisDirectory : G4UIdirectory*
  -fDetectedToDrawCmd : G4UIcmdWithAnInteger*
}
class RunAction {
  +RunAction(const PrimaryGenerator& generator, EventAction& eventAction)
  +BeginOfRunAction(const G4Run*)
  +EndOfRunAction(const G4Run*)
  -fGenerator : const PrimaryGenerator&
  -fEventAction : EventAction&
  -fNeutronsReadBeforeRun : G4long
}
class NeutronEventInformation {
  +GetNeutronIndex() G4long
  -fNeutronIndex : G4long
}
class DefineUserGas {
  +GetUserGasDensity(...)
  +GetUserAeff(...)
  +GetUserZeff(...)
  +GetUserGasAeff(...)
  +GetUserGasZeff(...)
  +ConstructUserGas(...)
}
class PowtexDetectorConfig {
  +mantle : MantleConfig
  +sumo : SumoConfig
  +enable_mantle : G4bool
  +enable_frontal_endcap : G4bool
  +enable_rear_endcap : G4bool
}
class MantleConfig {
  +Bthick, Althick : G4double
  +shieldz, tilt_theta : G4double
  +nM : G4int
  +no_modulesM : G4int
  +module_first, module_count : G4int
  +n_stripsM, n_wiresM : G4int
  +dist_det, dthetaM : G4double
  +margin, marginz, margintb : G4double
  +seg_dist : G4double
}
class SumoConfig {
  +Bthick, Althick : G4double
  +n_strips, n_wires : G4int
  +gas_side_margin_inner, gas_conv_gap : G4double
  +gas_wire_margin, gas_strip_margin, wall_seam : G4double
  +n_sectors : G4int
  +phi_start, phi_step : G4double
  +sector_first_frontal, sector_count_frontal : G4int
  +sector_first_rear, sector_count_rear : G4int
  +types[5] : SumoTypeConfig
  +cassette_gap[5] : G4double
}
class SumoTypeConfig {
  +N : G4int
  +cassettes : G4int
  +n_planes : G4int
}

class G4VUserDetectorConstruction {
  <<Geant4>>
}
class G4VUserPrimaryGeneratorAction {
  <<Geant4>>
}
class G4VPrimaryGenerator {
  <<Geant4>>
}
class G4UImessenger {
  <<Geant4>>
}
class G4UserSteppingAction {
  <<Geant4>>
}
class G4UserEventAction {
  <<Geant4>>
}
class G4UserRunAction {
  <<Geant4>>
}
class G4VUserEventInformation {
  <<Geant4>>
}
class G4RunManager {
  <<Geant4>>
}
class QGSP_BERT_HP {
  <<Geant4>>
}
class G4Event {
  <<Geant4>>
}
class G4Step {
  <<Geant4>>
}
class G4Material {
  <<Geant4>>
}
class G4LogicalVolume {
  <<Geant4>>
}
class G4AssemblyVolume {
  <<Geant4>>
}
class G4GenericTrap {
  <<Geant4>>
}
class G4UIcommand {
  <<Geant4>>
}
class G4UIcmdWithABool {
  <<Geant4>>
}
class G4UIcmdWithAString {
  <<Geant4>>
}
class G4UIdirectory {
  <<Geant4>>
}
class G4UIcmdWithAnInteger {
  <<Geant4>>
}
class G4EventManager {
  <<Geant4>>
}

PowtexConstruction --|> G4VUserDetectorConstruction
PowtexRunManager --|> G4RunManager
PowtexRunManager ..> PowtexConstruction : BuildsAnyPart() before beamOn
MantleDetectorBuilder ..|> DetectorComponent : implements
EndcapDetectorBuilder ..|> DetectorComponent : implements
PrimaryGeneratorAction --|> G4VUserPrimaryGeneratorAction
PrimaryGenerator --|> G4VPrimaryGenerator
PrimaryGeneratorMessenger --|> G4UImessenger
PowtexDetectorMessenger --|> G4UImessenger
EventActionMessenger --|> G4UImessenger
SteppingAction --|> G4UserSteppingAction
EventAction --|> G4UserEventAction
RunAction --|> G4UserRunAction
NeutronEventInformation --|> G4VUserEventInformation

PowtexConstruction *-- PowtexDetectorConfig : owns
PowtexConstruction *-- PowtexDetectorMessenger : owns
PowtexDetectorConfig *-- MantleConfig
PowtexDetectorConfig *-- SumoConfig
SumoConfig *-- SumoTypeConfig : types[5]
SumoConfig ..> SumoWorkbookData : cassette and plane counts
PowtexDetectorMessenger ..> PowtexConstruction : Get...RingSize(), Set...Enabled(), Set...Window()
PowtexDetectorMessenger ..> G4UIcmdWithABool : defines /powtex/detector/enableMantle
PowtexDetectorMessenger ..> G4UIcmdWithAString : defines /powtex/detector/enableEndcap
PowtexDetectorMessenger ..> G4UIcommand : defines mantleModules, endcapSectors
PowtexDetectorMessenger ..> G4UIdirectory : creates /powtex/detector

PowtexConstruction ..> MantleDetectorBuilder : creates if enable_mantle
PowtexConstruction ..> EndcapDetectorBuilder : creates one per enabled side
PowtexConstruction ..> PowtexMaterialsCatalog : builds materials
PowtexMaterialsCatalog ..> DefineUserGas : uses for gas setup
PowtexMaterialsCatalog ..> G4Material : configures materials

MantleDetectorBuilder ..> MantleConfig : reads
MantleDetectorBuilder ..> PowtexMaterialsCatalog : uses
MantleDetectorBuilder ..> MantleVoxelGrid : builds gas voxels
MantleDetectorBuilder ..> WriteLookupTable : writes MantleLookupTablePowtex.txt
MantleDetectorBuilder ..> G4AssemblyVolume : segment and module assemblies
MantleDetectorBuilder ..> VoxelRecord : fills one per voxel

EndcapDetectorBuilder ..> SumoConfig : reads
EndcapDetectorBuilder ..> PowtexMaterialsCatalog : uses
EndcapDetectorBuilder ..> SumoWorldCorners : 8 corners per SUMO module
EndcapDetectorBuilder ..> SumoVoxelGrid : builds gas voxels, one per SUMO module
EndcapDetectorBuilder ..> WriteLookupTable : writes SumoLookupTablePowtex.txt
EndcapDetectorBuilder ..> G4AssemblyVolume : one assembly per cassette
EndcapDetectorBuilder ..> VoxelRecord : fills one per voxel
SumoWorldCorners ..> SumoWorkbookData : reads workbook values
SumoVoxelGrid ..> G4GenericTrap : gas voxel solids
EndcapDetectorBuilder ..> G4GenericTrap : wall and cathode solids from Cell
SumoVoxelGrid ..> Cell : MakeCell() returns
WriteLookupTable ..> VoxelRecord : one row each

MantleVoxelGrid ..> G4LogicalVolume : creates gas voxels
SumoVoxelGrid ..> G4LogicalVolume : creates gas voxels

PrimaryGeneratorAction *-- PrimaryGenerator : owns
PrimaryGenerator *-- PrimaryGeneratorMessenger : owns
PrimaryGeneratorAction ..> PrimaryGenerator : forwards GeneratePrimaries()
PrimaryGeneratorAction ..> PrimaryGenerator : SetInputFilePathFromCommandLine()
PrimaryGeneratorMessenger ..> PrimaryGenerator : SetInputFilePath()
PrimaryGeneratorMessenger ..> G4UIcmdWithAString : defines /powtex/source/inputFile
PrimaryGeneratorMessenger ..> G4UIdirectory : creates /powtex/source
PrimaryGenerator ..> G4Event : adds one neutron vertex per event
PrimaryGenerator ..> NeutronEventInformation : attaches to the event

SteppingAction ..> G4Step : inspects step state
SteppingAction ..> EventAction : AddGasStep() for alpha/7Li gas steps
EventAction ..> PowtexConstruction : reads segment count at construction, window starts per line
EventAction ..> NeutronEventInformation : reads neutron index
EventAction *-- EventActionMessenger : owns
EventActionMessenger ..> EventAction : SetDetectedToDraw()
EventActionMessenger ..> G4UIcmdWithAnInteger : defines /powtex/vis/detectedToDraw
EventActionMessenger ..> G4UIdirectory : creates /powtex/vis
EventAction ..> G4EventManager : KeepTheCurrentEvent() while a limit is set
RunAction ..> PrimaryGenerator : reads neutrons read, UpdateBeamOnDefault()
RunAction ..> EventAction : resets the detected count, warns if fewer than requested

G4RunManager --> PowtexConstruction : SetUserInitialization()
G4RunManager --> QGSP_BERT_HP : SetUserInitialization()
G4RunManager --> PrimaryGeneratorAction : SetUserAction()
G4RunManager --> SteppingAction : SetUserAction()
G4RunManager --> EventAction : SetUserAction()
G4RunManager --> RunAction : SetUserAction()
```

Legend:
- Project classes: PowtexRunManager (in `Powtex.cc`), PowtexConstruction, PowtexDetectorMessenger, DetectorComponent, MantleDetectorBuilder, EndcapDetectorBuilder, PowtexMaterialsCatalog, MantleVoxelGrid, SumoVoxelGrid, PrimaryGeneratorAction, PrimaryGenerator, PrimaryGeneratorMessenger, SteppingAction, EventAction, EventActionMessenger, RunAction, NeutronEventInformation, DefineUserGas, and the configuration structs PowtexDetectorConfig, MantleConfig, SumoConfig, SumoTypeConfig (all in `DetectorConfig.hh`).
- `Cell` and `VoxelRecord` are plain data structs: `Cell` (nested in `SumoVoxelGrid`) is the `G4GenericTrap` input: `SumoVoxelGrid` uses it for the gas voxels, `EndcapDetectorBuilder` for the walls and cathodes; the builders fill one record per voxel from the same transforms they place, and `WriteLookupTable` (a free function in `LookupTableWriter.hh`, shared by both builders) only formats them.
- `SumoWorldCorners` is a free function, not a class; it turns the workbook's rotation matrix of each SUMO module type into a true rotation (CLHEP `rectify()`) before placing the corners; `SumoWorkbookData` is a namespace of constants in a header generated from the CDT workbook (`python_helper_scripts/ods_to_workbook_header.py`).
- Geant4 classes: G4VUserDetectorConstruction, G4VUserPrimaryGeneratorAction, G4VPrimaryGenerator, G4UImessenger, G4UserSteppingAction, G4UserEventAction, G4UserRunAction, G4VUserEventInformation, G4RunManager, QGSP_BERT_HP, G4Event, G4Step, G4Material, G4LogicalVolume, G4AssemblyVolume, G4GenericTrap, G4UIcommand, G4UIcmdWithABool, G4UIcmdWithAString, G4UIcmdWithAnInteger, G4UIdirectory, G4EventManager.
- `PowtexConstruction::Construct()` creates the builders as local objects: a MantleDetectorBuilder if `enable_mantle`, and one EndcapDetectorBuilder per enabled endcap side (frontal, rear). Both implement DetectorComponent.
- The `/powtex/detector/` commands choose the parts built by `/run/initialize`, so a macro gives them before it: `enableMantle true|false`, `enableEndcap frontal|rear|both|none`, `mantleModules <first> <count>` and `endcapSectors frontal|rear|both <first> <count>`. Without them, the full detector in `DetectorConfig.hh` is built; after `/run/initialize` Geant4 refuses them. PowtexRunManager makes a `/run/beamOn` before `/run/initialize` print how to build the detector and fail, and a `/run/beamOn` with the Mantle and both endcaps disabled fail too, so a batch macro stops there (exit 1); an interactive session continues.
- Primary input file can be set from macro command /powtex/source/inputFile or from command line --input-file/-f. The command-line path has precedence and locks out later macro overrides; the macro command then only rewinds to the first neutron.
- `main()` in `Powtex.cc` creates the `/powtex/` command directory; each messenger creates only its own subdirectory.
- `/powtex/vis/detectedToDraw N` (N > 0) makes EventAction keep each detected event for `/vis/drawOnlyToBeKeptEvents` and end the run after the N-th detected neutron; RunAction warns if a run ended with fewer.
- One event is one neutron; NeutronEventInformation carries the neutron's index in the input file to EventAction.
- EventAction reads the Mantle segment count once, at construction. It asks PowtexConstruction for the first built Mantle module and the first built sector of each endcap when it writes a line (the macro sets them after EventAction exists), to turn imprint numbers into absolute module and sector numbers.
