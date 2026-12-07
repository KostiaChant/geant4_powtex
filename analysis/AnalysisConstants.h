//******************************************************************************
// AnalysisConstants.h
//
// Constants of the ROOT analysis (analysis/ComputeScattering.C). Planck's constant
// and pi come from TMath.
//******************************************************************************
#ifndef AnalysisConstants_h
#define AnalysisConstants_h 1

constexpr double kNeutronMass = 1.674927471e-27;  // kg
constexpr double kMetreToAngstrom = 1e+10;        // angstroms per metre
// Distance from the VITESS time zero (the source) to the sample, mm
constexpr double kSourceToSampleDistance = 41410.;

#endif
