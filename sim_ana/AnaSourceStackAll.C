// AnaSourceStackAll.C - AnaSourceStack over every config and every threshold,
// all into one folder.
//
//   root -l -b -q 'sim_ana/AnaSourceStackAll.C'
//
// Run from the repository root.  Writes to sim_plots/<group>/source_stack/,
// one PNG per config per threshold, plus one inputs.txt recording all of them.
//
// Five configs and four thresholds is twenty plots; they belong together
// because the comparison people actually make is across them, not within one.

#include "PlotDir.h"
#include "TString.h"
#include "TSystem.h"

// Included, not forward-declared: cling will not link a declaration to a
// macro it has not seen compiled.
#include "AnaSourceStack.C"

void AnaSourceStackAll(const char* group = "sim_root/2026-11-06",
                       const char* pick  = "1e12,2e12,3e12")
{
  const char* cfg[] = { "nh3", "nd3", "empty_cell", "empty_cell_lhe", "no_cell" };
  const double thr[] = { 0.0, 0.30, 0.35, 0.50 };
  const int nc = sizeof(cfg)/sizeof(cfg[0]);
  const int nt = sizeof(thr)/sizeof(thr[0]);

  // the group's own plot folder, named plainly, not dated: this directory is
  // rewritten whole every time the scan is run
  TString g(group);
  const Ssiz_t r = g.Index("sim_root/");
  TString rel = (r != kNPOS) ? g(r + 9, g.Length() - r - 9) : g;
  const TString out = TString::Format("sim_plots/%s/source_stack", rel.Data());
  gSystem->mkdir(out.Data(), kTRUE);

  PlotInputsReset(out, "source census per counter, every config, every threshold");
  PlotInput(out, TString::Format("group       %s", group).Data());
  PlotInput(out, TString::Format("intensities %s", pick).Data());
  PlotInput(out, "thresholds  0, 0.30, 0.35, 0.50 MeV");
  PlotInput(out, "quantity    edep_anc, the volume where the chain started");
  PlotInput(out, "a threshold keeps the buckets in which THAT counter cleared it");

  for (int i = 0; i < nc; ++i)
    for (int j = 0; j < nt; ++j) {
      printf("\n################ %s, thr %.2f MeV\n", cfg[i], thr[j]);
      AnaSourceStack(group, cfg[i], pick, thr[j], out.Data());
    }

  printf("\n  all plots -> %s/\n", out.Data());
  printf("  inputs    -> %s/inputs.txt\n\n", out.Data());
}
