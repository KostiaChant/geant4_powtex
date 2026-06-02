# POWTEX Class UML (Project Classes Vs Geant4 Base Classes)

```mermaid
classDiagram
direction LR

class PowtexConstruction {
  +Construct() G4VPhysicalVolume*
  +GetNoSegments() int
  -config_ : PowtexDetectorConfig
  -fMaterial : G4Material*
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
class JalousieVoxelGrid {
  +JalousieVoxelGrid(G4int strip_count_half, G4int wire_count)
  +Build(...) void
  +StripCountHalf() G4int
  +WireCount() G4int
  -logicTrdGLtopleft : vector<vector<G4LogicalVolume*>>
  -logicTrdGLbottomleft : vector<vector<G4LogicalVolume*>>
  -logicTrdGLbottomright : vector<vector<G4LogicalVolume*>>
  -logicTrdGLtopright : vector<vector<G4LogicalVolume*>>
  -GLx1, GLx2, GLy1, GLy2, GLz : vector<vector<G4double>>
}
class MantelLookupTableWriter {
  +MantelLookupTableWriter(const char* format)
  +Write(...) void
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
  +GetInputFilePath() G4String
  +GetNoPrimaries() G4int
  -fprimaries : G4int
  -fInputFilePath : G4String
  -fInputFileLockedByCommandLine : G4bool
  -fMessenger : PrimaryGeneratorMessenger*
}
class PrimaryGeneratorMessenger {
  +SetNewValue(G4UIcommand* command, G4String newValue)
  -fInputFileCmd : G4UIcmdWithAString*
  -fPowtexDirectory : G4UIdirectory*
  -fSourceDirectory : G4UIdirectory*
}
class SteppingAction {
  +SteppingAction(const PowtexConstruction& construction)
  +UserSteppingAction(const G4Step*)
  -fno_segments : int
}
class DefineUserGas {
  +GetUserGasDensity(...)
  +GetUserGasAeff(...)
  +GetUserGasZeff(...)
  +ConstructUserGas(...)
}
class MantelConfig {
  +Bthick : G4double
  +Althick : G4double
  +shieldz : G4double
  +tilt_theta : G4double
  +nM : G4int
  +no_modulesM : G4int
  +n_stripsM : G4int
  +n_wiresM : G4int
  +dist_det : G4double
  +init_angleM : G4double
  +dthetaM : G4double
  +margin : G4double
  +marginz : G4double
  +margintb : G4double
  +seg_dist : G4double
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
class G4UIcmdWithAString {
  <<Geant4>>
}
class G4UIdirectory {
  <<Geant4>>
}

PowtexConstruction --|> G4VUserDetectorConstruction
MantelDetectorBuilder ..|> DetectorComponent : implements
PrimaryGeneratorAction --|> G4VUserPrimaryGeneratorAction
PrimaryGenerator --|> G4VPrimaryGenerator
PrimaryGeneratorMessenger --|> G4UImessenger
SteppingAction --|> G4UserSteppingAction

PowtexConstruction *-- MantelDetectorBuilder : owns
MantelDetectorBuilder *-- JalousieVoxelGrid : owns
MantelDetectorBuilder *-- MantelLookupTableWriter : owns
MantelDetectorBuilder *-- PowtexMaterialsCatalog : uses
MantelDetectorBuilder *-- MantelConfig : uses
PrimaryGeneratorAction *-- PrimaryGenerator : owns
PrimaryGenerator *-- PrimaryGeneratorMessenger : owns
PrimaryGeneratorAction ..> PrimaryGenerator : forwards GeneratePrimaries()
PrimaryGeneratorAction ..> PrimaryGenerator : SetInputFilePathFromCommandLine()
PrimaryGeneratorMessenger ..> PrimaryGenerator : SetInputFilePath()
PrimaryGeneratorMessenger ..> G4UIcmdWithAString : defines /powtex/source/inputFile
PrimaryGeneratorMessenger ..> G4UIdirectory : creates /powtex and /powtex/source
PowtexConstruction ..> PowtexMaterialsCatalog : uses for materials
PowtexMaterialsCatalog ..> DefineUserGas : uses for gas setup
PowtexMaterialsCatalog ..> G4Material : configures materials
MantelDetectorBuilder ..> JalousieVoxelGrid : builds gas voxels
MantelDetectorBuilder ..> MantelLookupTableWriter : writes lookup table
MantelDetectorBuilder ..> G4LogicalVolume : places volumes
PrimaryGenerator ..> G4Event : adds primary vertices
SteppingAction ..> G4Step : inspects step state
SteppingAction ..> PowtexConstruction : reads GetNoSegments() at construction

G4RunManager --> PowtexConstruction : SetUserInitialization()
G4RunManager --> QGSP_BERT_HP : SetUserInitialization()
G4RunManager --> PrimaryGeneratorAction : SetUserAction()
G4RunManager --> SteppingAction : SetUserAction()
```

Legend:
- Project classes: PowtexConstruction, DetectorComponent, MantelDetectorBuilder, PowtexMaterialsCatalog, JalousieVoxelGrid, MantelLookupTableWriter, PrimaryGeneratorAction, PrimaryGenerator, PrimaryGeneratorMessenger, SteppingAction, DefineUserGas, MantelConfig.
- Geant4 classes: G4VUserDetectorConstruction, G4VUserPrimaryGeneratorAction, G4VPrimaryGenerator, G4UImessenger, G4UserSteppingAction, G4RunManager, QGSP_BERT_HP, G4Event, G4Step, G4Material, G4LogicalVolume, G4UIcmdWithAString, G4UIdirectory.
- Primary input file can be set from macro command /powtex/source/inputFile or from command line --input-file/-f.
- Command-line input path has precedence and locks out later macro overrides.
- DetectorComponent is an interface for modular detector subcomponents.
