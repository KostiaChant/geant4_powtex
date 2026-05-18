//******************************************************************************
// PowtexMaterialsCatalog.hh
//
// Centralized material creation for the Powtex detector.
//******************************************************************************
#ifndef PowtexMaterialsCatalog_h
#define PowtexMaterialsCatalog_h 1

class G4Material;

/// Material catalog used by Powtex detector builders.
class PowtexMaterialsCatalog
{
  public:
    PowtexMaterialsCatalog();

    /// Build and cache all materials used by the detector.
    void Build();

    G4Material* Gas() const;
    G4Material* Haube() const;
    G4Material* Converter() const;
    G4Material* NonConverter() const;
    G4Material* World() const;

  private:
    G4Material* gas_mat_ = nullptr;
    G4Material* haube_mat_ = nullptr;
    G4Material* conv_mat_ = nullptr;
    G4Material* nconv_mat_ = nullptr;
    G4Material* world_mat_ = nullptr;

    bool built_ = false;
};

#endif
