//******************************************************************************
// AnalysisHelpers.h
//
// Output paths and helpers shared by the ROOT macros in analysis/. Uses ROOT
// types, so unlike include/PowtexShared.hh it is not included by the Geant4 code.
//******************************************************************************
#ifndef AnalysisHelpers_h
#define AnalysisHelpers_h 1

#include "TFile.h"
#include "TSystem.h"
#include "TTree.h"

#include <iostream>
#include <string>

/// Files written by the ROOT macros, relative to the project root.
inline const std::string kOutputDir = "data/output";
inline const std::string kEventsRootFile = kOutputDir + "/powtex.root";
inline const std::string kLookupRootFile = kOutputDir + "/powtex_lookup.root";
inline const std::string kCalibrationRootFile = kOutputDir + "/powtex_new_cal.root";
inline const std::string kDetectionsCsvFile = kOutputDir + "/detections.csv";

/// Opens the ROOT file at path in the given mode ("READ" or "UPDATE") and returns its tree
/// treeName. If the file or the tree is missing, prints which macro to run first and exits
/// with code 1. The file's existence is checked before opening, because "UPDATE" would
/// create a missing file.
inline TTree* OpenTreeOrExit(const std::string& path, const char* treeName, const char* mode,
                             const char* previousMacro)
{
  TFile* file = gSystem->AccessPathName(path.c_str()) ? nullptr
                                                      : TFile::Open(path.c_str(), mode);
  TTree* tree = (file && !file->IsZombie()) ? file->Get<TTree>(treeName) : nullptr;
  if (!tree) {
    std::cerr << "ERROR: no tree " << treeName << " in " << path << "; run " << previousMacro
              << " first." << std::endl;
    gSystem->Exit(1);
  }
  return tree;
}

#endif
