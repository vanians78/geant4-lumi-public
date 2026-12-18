// PlotDir.h - where a plot goes, decided in one place.
//
// Two kinds of analysis, two rules:
//
//   reads ONE run   ->  sim_plots/<same name as the sim_root directory>/
//   reads MANY runs ->  sim_plots/<comparison>_<date it was made>/
//
// Mirroring is right for a single run: the run directory's name is already
// unique and already carries its date, so the plots sit under the same name as
// the data they came from.  A comparison reads several runs at once, so there
// is no one name to mirror.  It is named after the comparison and the day it
// was drawn, because comparisons get redone as more data lands -- and the
// figure that went into a talk must not be silently overwritten by a later,
// different one.
//
// Every comparison directory also gets an inputs.txt saying what went into it.
// A comparison plot without that record is not reproducible: months later
// there is no way to tell whether a config was complete when it was drawn.
//
// Macros are run from the REPOSITORY ROOT, which is what makes the relative
// sim_root/ and sim_plots/ paths resolve.

#ifndef PLOTDIR_H
#define PLOTDIR_H

#include "TString.h"
#include "TSystem.h"
#include "TDatime.h"
#include <cstdio>

inline TString PlotToday()
{
  TDatime d;
  return TString::Format("%04d%02d%02d", d.GetYear(), d.GetMonth(), d.GetDay());
}

// "sim_root/divider_20261026/lumi.root" -> "sim_plots/divider_20261026"
// Takes the last directory component of the input path, whatever the depth.
inline TString PlotDirForRun(const char* simPath)
{
  TString p(simPath);
  Ssiz_t slash = p.Last('/');
  if (slash != kNPOS) p.Remove(slash);              // drop the file name

  // Mirror everything below sim_root/, not just the last directory.  Runs get
  // filed under a date, and flattening that would put two runs of the same
  // name from different dates into one plot directory -- so the later one
  // would overwrite the figure the earlier one produced, which is exactly what
  // this convention exists to prevent.
  TString rel;
  const Ssiz_t root = p.Index("sim_root/");
  if (root != kNPOS) {
    rel = p(root + 9, p.Length() - root - 9);
  } else {
    slash = p.Last('/');
    rel = (slash == kNPOS) ? p : TString(p(slash + 1, p.Length() - slash - 1));
  }
  rel = rel.Strip(TString::kTrailing, '/');
  if (rel.IsNull() || rel == "." || rel == "..") rel = "unnamed_run";
  TString dir = "sim_plots/" + rel;
  gSystem->mkdir(dir.Data(), kTRUE);                // kTRUE: make parents too
  return dir;
}

// "ladder" -> "sim_plots/ladder_20261029", or, when a reference input is
// given and it lives in a sub-directory of sim_root, under the same
// sub-directory: sim_root/2026_11_05/lumi_nh3_p4273/lumi.root puts the
// comparison in sim_plots/2026_11_05/ladder_20261105.  Runs filed by date
// keep their plots filed by the same date instead of all landing together.
inline TString PlotDirForCompare(const char* tag, const char* refInput = nullptr)
{
  TString group;
  if (refInput) {
    TString p(refInput);
    const Ssiz_t root = p.Index("sim_root/");
    if (root != kNPOS) {
      TString rel = p(root + 9, p.Length() - root - 9);
      // everything above the run directory is the group; one component means
      // the run sits directly in sim_root and there is no group
      const Ssiz_t lastSlash = rel.Last('/');
      if (lastSlash != kNPOS) {
        TString upto = rel(0, lastSlash);              // drop the file name
        const Ssiz_t s2 = upto.Last('/');
        if (s2 != kNPOS) group = upto(0, s2);          // drop the run directory
      }
    }
  }
  TString dir = group.Length()
    ? TString::Format("sim_plots/%s/%s_%s", group.Data(), tag, PlotToday().Data())
    : TString::Format("sim_plots/%s_%s", tag, PlotToday().Data());
  gSystem->mkdir(dir.Data(), kTRUE);
  return dir;
}

// Start this directory's inputs.txt.  `what` is one line naming the comparison.
inline void PlotInputsReset(const TString& dir, const char* what)
{
  FILE* f = fopen((dir + "/inputs.txt").Data(), "w");
  if (!f) { printf("  (could not write %s/inputs.txt)\n", dir.Data()); return; }
  fprintf(f, "%s\nmade %s\n\n", what, TDatime().AsSQLString());
  fclose(f);
}

// Append one line to it: a run that went in, or a parameter that was used.
inline void PlotInput(const TString& dir, const char* line)
{
  FILE* f = fopen((dir + "/inputs.txt").Data(), "a");
  if (!f) return;
  fprintf(f, "%s\n", line);
  fclose(f);
}

#endif
