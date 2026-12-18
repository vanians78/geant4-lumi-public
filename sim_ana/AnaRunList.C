// AnaRunList.C - what every run in sim_root/ actually delivered.
//
//   root -l -b -q 'sim_ana/AnaRunList.C'
//   root -l -b -q 'sim_ana/AnaRunList.C("sim_root/lumi_*_p*", 40)'
//
// Run it from the repository root.  Prints, per run, the exposure read out of
// the file rather than assumed: POT is the sum of n_proton over every bucket.
//
// JOBS is counted from the restarts of bucket_id, which is per-job, so it is
// the number of jobs present in the merge -- not the number submitted.  Pass
// the number submitted as the second argument and the last column says what
// fraction of the intended exposure actually landed.  A run short of jobs is
// not wrong to analyse: rates per proton stay correct because the POT is read
// from the same file as the counts.  It only has less exposure, and so larger
// errors, than its name suggests.

#include "RunInfo.h"
#include <algorithm>

void AnaRunList(const char* glob = "sim_root/*", int expectJobs = 0)
{
  std::vector<TString> dirs = GlobDirs(glob);
  if (dirs.empty()) { printf("\n  nothing matches %s\n\n", glob); return; }

  std::vector<RunInfo> runs;
  for (size_t i = 0; i < dirs.size(); ++i) {
    RunInfo r = ReadRunInfo((dirs[i] + "/lumi.root").Data());
    if (r.ok) runs.push_back(r);
  }
  if (runs.empty()) {
    printf("\n  %zu directories matched %s but none holds a readable lumi.root\n\n",
           dirs.size(), glob);
    return;
  }
  std::sort(runs.begin(), runs.end(),
            [](const RunInfo& a, const RunInfo& b){ return a.name < b.name; });

  printf("\n  %zu run%s under %s\n", runs.size(), runs.size()==1?"":"s", glob);
  if (expectJobs > 0)
    printf("  'delivered' assumes all %d jobs were submitted for EVERY run listed;\n"
           "  narrow the glob when the runs were submitted with different job counts.\n",
           expectJobs);
  printf("\n");
  printf("  POT (sim) is what was simulated, the sum of n_proton in the file.\n");
  printf("  POT/spill is what one real 4.4 s spill delivers at that intensity:\n");
  printf("  protons per bucket x %.4g RF buckets.  'spill' is their ratio --\n",
         kBucketsPerSpill);
  printf("  the fraction of ONE spill the run covers.\n\n");
  printf("  %-22s %5s %9s %8s %11s %11s %9s %4s %-13s",
         "run", "jobs", "buckets", "p/bkt", "POT (sim)", "POT/spill",
         "spill", "cen", "target mat");
  (void)0;
  if (expectJobs > 0) printf(" %9s", "deliv");
  printf("\n");

  double totPot = 0;
  for (size_t i = 0; i < runs.size(); ++i) {
    const RunInfo& r = runs[i];
    printf("  %-22s %5ld %9ld", r.name.Data(), r.jobs, r.buckets);
    printf(" %8.0f", r.meanPpb);
    printf(" %11.4g %11.4g %9.2e", r.pot, r.beamPot, r.spillFrac);
    printf(" %4s", r.hasCensus ? "yes" : "NO");
    printf(" %-13s", r.targetMat.Length() ? r.targetMat.Data() : "(none)");
    if (r.earlyLate > 1.2)
      printf("  EARLY/LATE %.1f", r.earlyLate);
    if (expectJobs > 0) {
      if (r.jobs > 0) {
        // What the run would have held had every submitted job come back, at
        // this run's own buckets per job and its own measured bucket population.
        const double full = (double)expectJobs * (r.buckets / r.jobs) * r.meanPpb;
        printf(" %8.1f%%", 100.0 * r.pot / full);
      } else printf(" %9s", "-");
    }
    // A mean far from the name's nominal means the run is not what it says.
    if (r.nominalPpb > 0 &&
        std::fabs(r.meanPpb - r.nominalPpb) > 0.02 * r.nominalPpb)
      printf("   <-- mean is %.1f%% off the name",
             100.0*(r.meanPpb/r.nominalPpb - 1.0));
    printf("\n");
    totPot += r.pot;
  }
  printf("\n  total simulated POT over all listed runs: %.4g\n", totPot);
  printf("  for scale, one spill at 9830 protons/bucket is %.4g POT\n",
         9830.0 * kBucketsPerSpill);
  bool anyEL = false;
  for (size_t i = 0; i < runs.size(); ++i) if (runs[i].earlyLate > 1.2) anyEL = true;
  if (anyEL) {
    printf("\n  EARLY/LATE flags a run whose counter rate depends on where in\n");
    printf("  the job the bucket sat.  Every bucket is the same beam on the same\n");
    printf("  target, so that ratio must be 1.  A value near 4 means the primary\n");
    printf("  times were still offset by eventID x 18.8 ns and neutrons were\n");
    printf("  being killed past bucket 532 by the 10 us tracking cut.\n");
  }
  printf("\n");
}
