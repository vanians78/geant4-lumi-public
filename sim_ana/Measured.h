// Measured.h - the commissioning data, in one place.
//
// Rates per proton, POT-weighted, computed from lumi_data/lumi.root grouped by
// Run_Class.  Every macro that draws a measured reference takes its numbers
// from here, so they cannot drift apart between macros.
//
// WHICH CLASS IS WHICH -- stated by the run log, not inferred.
//   1  NH3        polarised ammonia in the cell
//   2  an EMPTY CELL on the beam: the cup is there with its KelF wall, lid
//      and foil, and nothing in it.  No helium in the cup, the spare cups
//      or the bath.
//   3  NO target cell on the beam: the ladder has moved it out, so
//      everything inside the nose is liquid helium.
//   4  ND3        deuterated ammonia
//
// An earlier version of this file had 2 and 3 the other way round and
// described them as "no cell" and "empty cell", inferred from which had the
// higher rate.  That was wrong in both directions: class 2 is an empty cell
// WITHOUT helium, and class 3 is NO cell WITH helium.
//
// SIMULATION COUNTERPARTS
//   1  nh3          (the macro_slim.in default, no config file)
//   2  empty_cell   configs/empty_cell.mac   cup and wall in the beam, no helium
//   3  no_cell      configs/no_cell.mac      cup off the beam, nose all helium
//   4  nd3          configs/nd3.mac
//
// `empty_cell_lhe` -- cup in the beam, filled with helium, bath present --
// matches no measured class.  It was mapped to class 2 until 2026-11-08; the
// run log says class 2 has no helium, so it is a ladder rung only.
//
// NOTE the runs in sim_root/2026-11-06 made before 2026-11-08 used an
// empty_cell that ALSO removed the KelF wall.  Check src_materials: the
// corrected one has TargetCupM = KelF, the old one G4_Galactic.
// sim_ana/CheckConfig.C prints it.

#ifndef MEASURED_H
#define MEASURED_H

#include "TString.h"
#include "TFile.h"
#include "TTree.h"
#include <cstdio>
#include <cmath>

// RF buckets in one 4.4 s spill, 18.8 ns apart.  POT per spill = this times
// the protons per bucket, which is how a simulated intensity is matched to a
// measured one.
static const double kBucketsPerSpill = 4.4/18.8e-9;

struct MeasClass { int cls; const char* what; double r[4]; long spills; };

static const MeasClass kMC[4] = {
  {1, "NH_{3}",            {6.697e-07, 4.229e-06, 1.541e-06, 1.177e-06}, 2894},
  {2, "empty cell, no He", {1.805e-06, 2.207e-06, 4.031e-07, 3.512e-07}, 1685},
  {3, "no cell, all He",   {1.183e-06, 2.676e-06, 6.059e-07, 4.932e-07}, 2791},
  {4, "ND_{3}",            {4.395e-07, 4.493e-06, 1.680e-06, 1.279e-06},  206} };

static double  kMeas[4];              // rates per proton for the chosen class
static double  kD12, kD32, kD42;      // and the ratios to B2
static TString kMeasLabel;            // e.g. "NH_{3} (Run_Class 1)"
static bool    kMeasIsProxy = false;  // true when no real counterpart exists
static int     kMeasCls = 1;          // the Run_Class to select in the data file

// Choose the measured class that matches a simulated run, from its path.
inline void PickMeasured(const char* simFile)
{
  TString p(simFile); p.ToLower();
  int idx; kMeasIsProxy = false;
  // Longest names first: "all_lhe" and "cell_nohe" both contain shorter
  // config names as substrings.
  // Order matters: "empty_cell_lhe" contains "empty_cell", and the older
  // names have to be recognised too for runs made before the 2026-11-05
  // rename (vacuum -> empty_cell, all_lhe -> no_cell, lhe -> empty_cell_lhe).
  // Longest names first: empty_cell_lhe contains empty_cell, and no_cell
  // contains cell.  Getting the order wrong silently swaps two classes.
  if      (p.Contains("nd3"))            idx = 3;   // Run_Class 4
  else if (p.Contains("no_cell") ||
           p.Contains("all_lhe"))        idx = 2;   // Run_Class 3
  else if (p.Contains("empty_cell_lhe")) { idx = 1; kMeasIsProxy = true; }
  else if (p.Contains("cell_lhe") ||
           p.Contains("lhe"))            { idx = 1; kMeasIsProxy = true; }
  else if (p.Contains("empty_cell") ||
           p.Contains("vacuum"))         idx = 1;   // Run_Class 2
  else if (p.Contains("nh3"))            idx = 0;   // Run_Class 1  // empty_cell / vacuum have no measured counterpart; they fall to the proxy.
  else { idx = 0; kMeasIsProxy = true; }      // vacuum and anything else

  for (int i = 0; i < 4; ++i) kMeas[i] = kMC[idx].r[i];
  kMeasCls = kMC[idx].cls;
  kD12 = kMeas[0]/kMeas[1]; kD32 = kMeas[2]/kMeas[1]; kD42 = kMeas[3]/kMeas[1];
  kMeasLabel = kMeasIsProxy
    ? TString::Format("%s (Run_Class %d) -- NO MATCHING CLASS, scale only",
                      kMC[idx].what, kMC[idx].cls)
    : TString::Format("%s (Run_Class %d)", kMC[idx].what, kMC[idx].cls);

  printf("  measured reference: %s, %ld spills%s\n",
         kMeasLabel.Data(), kMC[idx].spills,
         kMeasIsProxy ? "   <-- this run has no measured counterpart" : "");
}


// The measured rate restricted to spills near one intensity.
//
// Pooling every spill of a class answers "counts per proton averaged over all
// the running", which mixes intensities.  That is fine only if the rate per
// proton is flat in intensity -- for B2, B3 and B4 it is, to within a few
// percent, but B1 droops by a factor of 13 from 2000 to 8800 protons per
// bucket, so for B1 the pooled number and the matched number are different
// quantities.  This returns the matched one.
//
// Returns the number of spills found; rates[] is left untouched if none are.
inline long MeasuredAtIntensity(int cls, double protonsPerBucket,
                                double frac, double rates[4])
{
  const double target = protonsPerBucket * kBucketsPerSpill;
  TFile* f = TFile::Open("lumi_data/lumi.root", "READ");
  if (!f || f->IsZombie()) return 0;
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { f->Close(); return 0; }
  Int_t rc, b[4]; Double_t g2;
  t->SetBranchAddress("Run_Class", &rc); t->SetBranchAddress("G2SEM", &g2);
  t->SetBranchAddress("B1",&b[0]); t->SetBranchAddress("B2",&b[1]);
  t->SetBranchAddress("B3",&b[2]); t->SetBranchAddress("B4",&b[3]);
  double sp = 0, sc[4] = {0,0,0,0}; long n = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (rc != cls || g2 < 1e11) continue;
    if (fabs(g2 - target) > frac*target) continue;
    ++n; sp += g2; for (int k = 0; k < 4; ++k) sc[k] += b[k];
  }
  if (n > 0 && sp > 0) for (int k = 0; k < 4; ++k) rates[k] = sc[k]/sp;
  f->Close();
  return n;
}

#endif
