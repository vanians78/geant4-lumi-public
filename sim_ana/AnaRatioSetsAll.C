// AnaRatioSetsAll.C - AnaRatioSets at every threshold, into one folder.
//
//   root -l -b -q 'sim_ana/AnaRatioSetsAll.C'
//   root -l -b -q 'sim_ana/AnaRatioSetsAll.C("sim_root/2026-11-06","no_cell")'
//
// Run from the repository root.  Writes sim_plots/<group>/ratio_sets/, one
// PNG per threshold, and one inputs.txt covering all of them.
//
// Four ratios per plot, 2x2: NH3/ND3, NH3/no cell, NH3/empty cell and
// no cell/empty cell.  The two that divide by the empty cell are drawn
// against whichever simulated config `denom` names, because which one is
// measured class 2 is still open.  Run it twice to get both sets.

// Included, not forward-declared: cling will not link a declaration to a
// macro it has not seen compiled.
#include "AnaRatioSets.C"
#include "TString.h"
#include "TSystem.h"

void AnaRatioSetsAll(const char* group = "sim_root/2026-11-06",
                     const char* denom = "empty_cell",
                     double halfWin = 0.1e12)
{
  const double thr[] = { 0.0, 0.30, 0.35, 0.50 };
  const int nt = sizeof(thr)/sizeof(thr[0]);

  TString g(group);
  const Ssiz_t r = g.Index("sim_root/");
  TString rel = (r != kNPOS) ? g(r + 9, g.Length() - r - 9) : g;
  const TString out = TString::Format("sim_plots/%s/ratio_sets", rel.Data());
  gSystem->mkdir(out.Data(), kTRUE);

  PlotInputsReset(out, "target ratios, measured and simulated, every threshold");
  PlotInput(out, TString::Format("group       %s", group).Data());
  PlotInput(out, TString::Format("denominator %s", denom).Data());
  PlotInput(out, TString::Format("window      measured POT +- %.3g", halfWin).Data());
  PlotInput(out, "thresholds  0, 0.30, 0.35, 0.50 MeV, simulation only");

  for (int j = 0; j < nt; ++j) {
    printf("\n################ threshold %.2f MeV\n", thr[j]);
    AnaRatioSets(group, halfWin, thr[j], 0, denom, out.Data());
  }

  printf("\n  all plots -> %s/\n", out.Data());
  printf("  inputs    -> %s/inputs.txt\n\n", out.Data());
}
