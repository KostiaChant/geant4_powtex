// Paths of the Geant4 output files read by the ROOT scripts in analysis/.
// Same names and values as PowtexDetectorIds in DetectorConfig.hh, which ROOT cannot include.
#ifndef analysis_paths_h
#define analysis_paths_h

#include <string>

const std::string kIntermediateDir       = "data/intermediate_files";
const std::string kHitsFile              = kIntermediateDir + "/myfile_info.txt";
const std::string kMantelLookupTableFile = kIntermediateDir + "/MantelLookupTablePowtex.txt";
const std::string kSumoLookupTableFile   = kIntermediateDir + "/SumoLookupTablePowtex.txt";

#endif
