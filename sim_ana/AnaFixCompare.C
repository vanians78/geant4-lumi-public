// AnaFixCompare.C - the same configuration before and after the neutron-time
// fix, side by side.
//
//   root -l -b -q 'sim_ana/AnaFixCompare.C'
//   root -l -b -q 'sim_ana/AnaFixCompare.C("sim_root/2026_11_05")'
//
// Run from the repository root.  Uses LITERAL directory names, not the alias
// fallback in RunInfo.h, because here the old and new names are exactly what
// distinguishes the two builds:
//
//     vacuum          ->  empty_cell          nothing in the target region
//     lhe             ->  empty_cell_lhe      cup on beam, helium in it
//
// Both pairs are the same geometry and the same beam.  The only difference is
// that the older runs stamped each primary at eventID x 18.8 ns, which put
// every bucket past 532 beyond G4NeutronTrackingCut's 10 us global-time limit
// and killed its neutrons at birth.  So the ratio below is a direct, measured
// statement of what the neutrons were worth.
//
// EARLY/LATE is the rate in buckets < 500 over the rate in buckets > 700.  It
// must be 1 when the fix is in, and was 4-6 before it.

#include "PlotDir.h"
#include "RunInfo.h"
#include "TFile.h"
#include "TTree.h"
#include <vector>
#include <cmath>
#include <algorithm>

namespace {

// counts/POT per counter, no threshold, every bucket.
bool Rate(const char* path, double r[4], double c[4], double& pot)
{
  const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
  TFile* f = TFile::Open(path, "READ"); gErrorIgnoreLevel = ke;
  if (!f || f->IsZombie()) { if (f) delete f; return false; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { f->Close(); return false; }
  Int_t np; Float_t ed[4];
  t->SetBranchAddress("n_proton", &np); t->SetBranchAddress("edep", ed);
  pot = 0; for (int p = 0; p < 4; ++p) c[p] = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i); pot += np;
    for (int p = 0; p < 4; ++p) if (ed[p] > 0.0) c[p] += 1;
  }
  f->Close();
  if (pot <= 0) return false;
  for (int p = 0; p < 4; ++p) r[p] = c[p]/pot;
  return true;
}

void OnePair(const char* group, const char* oldCfg, const char* newCfg)
{
  printf("\n  ================  %s  ->  %s  ================\n", oldCfg, newCfg);
  printf("  %8s  %-28s %-28s %s\n", "", "BEFORE the fix", "AFTER the fix", "ratio after/before");
  printf("  %8s  %10s %7s %8s %10s %7s %8s",
         "p/bkt", "POT", "E/L", "B1", "POT", "E/L", "B1");
  printf("  %7s %7s %7s %7s\n", "B1", "B2", "B3", "B4");

  const int P[7] = {214, 2136, 4273, 6409, 6836, 8973, 13245};
  double accum[4] = {0,0,0,0}; int nrow = 0;
  for (int i = 0; i < 7; ++i) {
    const TString pa = TString::Format("%s/lumi_%s_p%d/lumi.root", group, oldCfg, P[i]);
    const TString pb = TString::Format("%s/lumi_%s_p%d/lumi.root", group, newCfg, P[i]);
    RunInfo ia = ReadRunInfo(pa.Data()), ib = ReadRunInfo(pb.Data());
    if (!ia.ok || !ib.ok) continue;
    double ra[4], rb[4], ca[4], cb[4], qa, qb;
    if (!Rate(pa.Data(), ra, ca, qa)) continue;
    if (!Rate(pb.Data(), rb, cb, qb)) continue;
    printf("  %8.0f  %10.3g %7.2f %8.3e %10.3g %7.2f %8.3e",
           ia.meanPpb, qa, ia.earlyLate, ra[0], qb, ib.earlyLate, rb[0]);
    for (int p = 0; p < 4; ++p) {
      const double x = (ra[p] > 0) ? rb[p]/ra[p] : 0.0;
      printf(" %7.2f", x);
      accum[p] += x;
    }
    printf("\n");
    ++nrow;
  }
  if (!nrow) { printf("  (no intensity has both)\n"); return; }
  printf("  %8s  %10s %7s %8s %10s %7s %8s", "mean", "", "", "", "", "", "");
  for (int p = 0; p < 4; ++p) printf(" %7.2f", accum[p]/nrow);
  printf("\n");
}

} // namespace


void AnaFixCompare(const char* group = "sim_root/2026_11_05")
{
  printf("\n  No threshold, every bucket.  POT is read from each file, so a run\n");
  printf("  short of jobs is handled -- it just carries larger errors.\n");
  OnePair(group, "vacuum", "empty_cell");
  OnePair(group, "lhe",    "empty_cell_lhe");
  printf("\n  E/L is the early/late rate ratio: 1 is healthy, 4-6 is the bug.\n");
  printf("  The after/before ratio is what tracking the neutrons is worth.\n\n");
}
