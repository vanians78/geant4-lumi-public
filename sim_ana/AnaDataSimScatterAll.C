// AnaDataSimScatterAll.C - AnaDataSimScatter at every threshold, one folder.
//
//   root -l -b -q 'sim_ana/AnaDataSimScatterAll.C'
//
// Run from the repository root.  Writes sim_plots/<group>/data_vs_sim/, one
// PNG per threshold plus one inputs.txt covering all of them.
//
// FOUR CLASSES, NOT FIVE.  The simulation has five configs; the commissioning
// data has four run classes.  empty_cell_lhe has no measured counterpart, so
// it is absent here by construction -- there is nothing to plot it against.
// It appears in the source-census and ratio plots, where simulation is being
// compared with simulation.

// Included, not forward-declared: cling will not link a declaration to a
// macro it has not seen compiled.
#include "AnaDataSimScatter.C"
#include "TString.h"
#include "TSystem.h"

// cls2: which simulated config the class-2 panel uses -- "empty_cell" (the
// vacuum one) or "empty_cell_lhe" (helium kept in the cup).  Files from the
// second carry a _c2lhe tag so both sets live in one folder.
void AnaDataSimScatterAll(const char* group = "sim_root/2026-11-06",
                          const char* cls2 = "empty_cell")
{
  const double thr[] = { 0.0, 0.30, 0.35, 0.50 };
  const int nt = sizeof(thr)/sizeof(thr[0]);

  TString g(group);
  const Ssiz_t r = g.Index("sim_root/");
  TString rel = (r != kNPOS) ? g(r + 9, g.Length() - r - 9) : g;
  const TString out = TString::Format("sim_plots/%s/data_vs_sim", rel.Data());
  gSystem->mkdir(out.Data(), kTRUE);

  PlotInputsReset(out, "measured spills with simulated points, every threshold");
  PlotInput(out, TString::Format("group      %s", group).Data());
  PlotInput(out, "thresholds 0, 0.30, 0.35, 0.50 MeV, applied to the SIMULATION");
  PlotInput(out, TString::Format("classes    1 nh3, 2 %s, 3 no_cell, 4 nd3",
                                 cls2).Data());
  PlotInput(out, "empty_cell_lhe is not here: no measured class corresponds to it");

  for (int j = 0; j < nt; ++j) {
    printf("\n################ threshold %.2f MeV\n", thr[j]);
    AnaDataSimScatter(group, thr[j], 0, out.Data(), cls2);
  }
  printf("\n  all plots -> %s/\n", out.Data());
  printf("  inputs    -> %s/inputs.txt\n\n", out.Data());
}
