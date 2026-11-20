# POWTEX Class UML (Project Classes Vs Geant4 Base Classes)

```mermaid
classDiagram
direction LR

class PowtexConstruction {
  +Construct() G4VPhysicalVolume*
  +GetNoSegments() int
  +GetMantelModuleFirst() int
  +GetEndcapSectorFirst(G4bool rear) int
  +SetEndcapsEnabled(G4bool frontal, G4bool rear) void
  -config_ : PowtexDetectorConfig
  -fMaterial : G4Material*
  -messenger_ : unique_ptr~PowtexDetectorMessenger~
}
class PowtexDetectorMessenger {
  +SetNewValue(G4UIcommand* command, G4String newValue)
  -fConstruction : PowtexConstruction*
  -fDetectorDirectory : G4UIdirectory*
  -fEnableEndcapCmd : G4UIcmdWithAString*
}
class DetectorComponent {
  <<interface>>
  +Construct(G4LogicalVolume* world) void
}
class MantelDetectorBuilder {
  +MantelDetectorBuilder(MantelConfig, PowtexMaterialsCatalog, MantelVisualization)
  +Construct(G4LogicalVolume* world) void
  -config_ : MantelConfig
  -materials_ : PowtexMaterialsCatalog
  -vis_ : MantelVisualization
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
class MantelVoxelGrid {
  +MantelVoxelGrid(G4int strip_count_half, G4int wire_count)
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
class MantelVoxelRecord {
  <<struct>>
}
class SumoVoxelRecord {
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
class MantelLookupTableWriter {
  +MantelLookupTableWriter(const char* format)
  +Write(file_path, vector~MantelVoxelRecord~) void
  -format_ : const char*
}
class SumoLookupTableWriter {
  +SumoLookupTableWriter(const char* format)
  +Write(file_path, vector~SumoVoxelRecord~) void
  -format_ : const char*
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
  -fPowtexDirectory : G4UIdirectory*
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
  -WriteDetection(...) void
  -fVoxelVisits : map~const G4VPhysicalVolume*, VoxelVisit~
  -fno_segments : int
  -fmodule_first : int
  -fsector_first_frontal : int
  -fsector_first_rear : int
}
class RunAction {
  +RunAction(const PrimaryGenerator& generator)
  +BeginOfRunAction(const G4Run*)
  +EndOfRunAction(const G4Run*)
  -fGenerator : const PrimaryGenerator&
  -fNeutronsReadBeforeRun : G4long
}
class NeutronEventInformation {
  +GetNeutronNumber() G4long
  -fNeutronNumber : G4long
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
  +mantel : MantelConfig
  +sumo : SumoConfig
  +enable_mantel : G4bool
  +enable_frontal_endcap : G4bool
  +enable_rear_endcap : G4bool
}
class MantelConfig {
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
class G4UIcmdWithAString {
  <<Geant4>>
}
class G4UIdirectory {
  <<Geant4>>
}

PowtexConstruction --|> G4VUserDetectorConstruction
MantelDetectorBuilder ..|> DetectorComponent : implements
EndcapDetectorBuilder ..|> DetectorComponent : implements
PrimaryGeneratorAction --|> G4VUserPrimaryGeneratorAction
PrimaryGenerator --|> G4VPrimaryGenerator
PrimaryGeneratorMessenger --|> G4UImessenger
PowtexDetectorMessenger --|> G4UImessenger
SteppingAction --|> G4UserSteppingAction
EventAction --|> G4UserEventAction
RunAction --|> G4UserRunAction
NeutronEventInformation --|> G4VUserEventInformation

PowtexConstruction *-- PowtexDetectorConfig : owns
PowtexConstruction *-- PowtexDetectorMessenger : owns
PowtexDetectorConfig *-- MantelConfig
PowtexDetectorConfig *-- SumoConfig
SumoConfig *-- SumoTypeConfig : types[5]
SumoConfig ..> SumoWorkbookData : cassette and plane counts
PowtexDetectorMessenger ..> PowtexConstruction : SetEndcapsEnabled()
PowtexDetectorMessenger ..> G4UIcmdWithAString : defines /powtex/detector/enableEndcap
PowtexDetectorMessenger ..> G4UIdirectory : creates /powtex/detector

PowtexConstruction ..> MantelDetectorBuilder : creates if enable_mantel
PowtexConstruction ..> EndcapDetectorBuilder : creates one per enabled side
PowtexConstruction ..> PowtexMaterialsCatalog : builds materials
PowtexMaterialsCatalog ..> DefineUserGas : uses for gas setup
PowtexMaterialsCatalog ..> G4Material : configures materials

MantelDetectorBuilder ..> MantelConfig : reads
MantelDetectorBuilder ..> PowtexMaterialsCatalog : uses
MantelDetectorBuilder ..> MantelVoxelGrid : builds gas voxels
MantelDetectorBuilder ..> MantelLookupTableWriter : writes MantelLookupTablePowtex.txt
MantelDetectorBuilder ..> G4AssemblyVolume : segment and module assemblies
MantelDetectorBuilder ..> MantelVoxelRecord : fills one per voxel

EndcapDetectorBuilder ..> SumoConfig : reads
EndcapDetectorBuilder ..> PowtexMaterialsCatalog : uses
EndcapDetectorBuilder ..> SumoWorldCorners : 8 corners per SUMO type
EndcapDetectorBuilder ..> SumoVoxelGrid : builds gas voxels, one per SUMO type
EndcapDetectorBuilder ..> SumoLookupTableWriter : writes SumoLookupTablePowtex.txt
EndcapDetectorBuilder ..> G4AssemblyVolume : one assembly per cassette
EndcapDetectorBuilder ..> SumoVoxelRecord : fills one per voxel
SumoWorldCorners ..> SumoWorkbookData : reads workbook values
SumoVoxelGrid ..> G4GenericTrap : gas voxel solids
EndcapDetectorBuilder ..> G4GenericTrap : wall and cathode solids from Cell
SumoVoxelGrid ..> Cell : MakeCell() returns
MantelLookupTableWriter ..> MantelVoxelRecord : one row each
SumoLookupTableWriter ..> SumoVoxelRecord : one row each

MantelVoxelGrid ..> G4LogicalVolume : creates gas voxels
SumoVoxelGrid ..> G4LogicalVolume : creates gas voxels

PrimaryGeneratorAction *-- PrimaryGenerator : owns
PrimaryGenerator *-- PrimaryGeneratorMessenger : owns
PrimaryGeneratorAction ..> PrimaryGenerator : forwards GeneratePrimaries()
PrimaryGeneratorAction ..> PrimaryGenerator : SetInputFilePathFromCommandLine()
PrimaryGeneratorMessenger ..> PrimaryGenerator : SetInputFilePath()
PrimaryGeneratorMessenger ..> G4UIcmdWithAString : defines /powtex/source/inputFile
PrimaryGeneratorMessenger ..> G4UIdirectory : creates /powtex and /powtex/source
PrimaryGenerator ..> G4Event : adds one neutron vertex per event
PrimaryGenerator ..> NeutronEventInformation : attaches to the event

SteppingAction ..> G4Step : inspects step state
SteppingAction ..> EventAction : AddGasStep() for alpha/7Li gas steps
EventAction ..> PowtexConstruction : reads segment count and window starts at construction
EventAction ..> NeutronEventInformation : reads neutron number
RunAction ..> PrimaryGenerator : reads neutrons read, UpdateBeamOnDefault()

G4RunManager --> PowtexConstruction : SetUserInitialization()
G4RunManager --> QGSP_BERT_HP : SetUserInitialization()
G4RunManager --> PrimaryGeneratorAction : SetUserAction()
G4RunManager --> SteppingAction : SetUserAction()
G4RunManager --> EventAction : SetUserAction()
G4RunManager --> RunAction : SetUserAction()
```

Legend:
- Project classes: PowtexConstruction, PowtexDetectorMessenger, DetectorComponent, MantelDetectorBuilder, EndcapDetectorBuilder, PowtexMaterialsCatalog, MantelVoxelGrid, SumoVoxelGrid, MantelLookupTableWriter, SumoLookupTableWriter, PrimaryGeneratorAction, PrimaryGenerator, PrimaryGeneratorMessenger, SteppingAction, EventAction, RunAction, NeutronEventInformation, DefineUserGas, and the configuration structs PowtexDetectorConfig, MantelConfig, SumoConfig, SumoTypeConfig (all in `DetectorConfig.hh`).
- `Cell`, `MantelVoxelRecord` and `SumoVoxelRecord` are plain data structs: `Cell` (nested in `SumoVoxelGrid`) is the `G4GenericTrap` input: `SumoVoxelGrid` uses it for the gas voxels, `EndcapDetectorBuilder` for the walls and cathodes; the builders fill one record per voxel from the same transforms they place, and the writers only format them.
- `SumoWorldCorners` is a free function, not a class; it turns the workbook's module matrix into a true rotation (CLHEP `rectify()`) before placing the corners; `SumoWorkbookData` is a namespace of constants in a header generated from the CDT workbook (`python_helper_scripts/ods_to_workbook_header.py`).
- Geant4 classes: G4VUserDetectorConstruction, G4VUserPrimaryGeneratorAction, G4VPrimaryGenerator, G4UImessenger, G4UserSteppingAction, G4UserEventAction, G4UserRunAction, G4VUserEventInformation, G4RunManager, QGSP_BERT_HP, G4Event, G4Step, G4Material, G4LogicalVolume, G4AssemblyVolume, G4GenericTrap, G4UIcmdWithAString, G4UIdirectory.
- `PowtexConstruction::Construct()` creates the builders as local objects: a MantelDetectorBuilder if `enable_mantel`, and one EndcapDetectorBuilder per enabled endcap side (frontal, rear). Both implement DetectorComponent.
- `/powtex/detector/enableEndcap frontal|rear|both|none` switches the endcaps from a macro; PowtexConstruction then rebuilds the geometry at the next `/run/beamOn`.
- Primary input file can be set from macro command /powtex/source/inputFile or from command line --input-file/-f. The command-line path has precedence and locks out later macro overrides; the macro command then only rewinds to the first neutron.
- One event is one neutron; NeutronEventInformation carries the neutron's number in the input file to EventAction.
- EventAction reads the Mantel segment count, the first built Mantel module and the first built sector of each endcap once, at construction, to turn imprint numbers into absolute module and sector numbers.
