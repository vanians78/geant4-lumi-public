// AnaTable.C - the numbers behind one run, as plain tables.  No plots.
//
//   root -l -b -q 'sim_ana/AnaTable.C("sim_root/lumi_nh3/lumi.root")'
//
// Run from the repository root.  Prints to the terminal and writes the same
// text to sim_plots/<that run's name>/table.txt.
//
// Everything here comes from the six branches of lumi.root.  bucket_id is not
// used: it is the event number WITHIN a job and repeats once per job in a
// merged file, so it identifies nothing.

#include "PlotDir.h"
#include "Measured.h"

static const char* kNM[4] = {"B1","B2","B3","B4"};

// Energy bands, chosen to straddle the structure: the sub-MIP background
// below ~1.5 MeV, the valley at 1.5-2, the minimum-ionising peak at 2-2.5
// (12.7 mm of EJ-200 gives a 2.5 MeV mean), and the tail above it.
static const int NB = 15;
static const double kEdge[NB+1] = {
  0.0, 0.05, 0.10, 0.25, 0.50, 1.00, 1.50, 2.00,
  2.50, 3.00, 4.00, 5.00, 6.00, 8.00, 12.00, 1e9 };

void AnaTable(const char* simFile = "sim_root/lumi_nh3/lumi.root")
{
  const TString out = PlotDirForRun(simFile);
  PickMeasured(simFile);
  TFile* f = TFile::Open(simFile, "READ");
  if (!f || f->IsZombie()) { printf("cannot open %s\n", simFile); return; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { printf("no lumi tree in %s\n", simFile); return; }

  Int_t   npro, nhit[4];
  Float_t ed[4], edt[4], tgt;
  t->SetBranchAddress("n_proton",    &npro);
  t->SetBranchAddress("edep",         ed);
  t->SetBranchAddress("edep_target",  edt);
  t->SetBranchAddress("nhit",         nhit);
  t->SetBranchAddress("target_edep", &tgt);

  const Long64_t N = t->GetEntries();
  double pot = 0, pot2 = 0, tgtSum = 0;
  long   band[4][NB];          // buckets whose edep falls in each band
  long   zero[4];              // buckets with exactly no deposit
  long   stepTot[4];           // total nhit, i.e. steps
  long   nstep[4][11];         // buckets with 0..9 steps, 10 = "10 or more"
  double eTot[4], eTgtTot[4], eMax[4];
  for (int p = 0; p < 4; ++p) {
    zero[p] = stepTot[p] = 0; eTot[p] = eTgtTot[p] = 0; eMax[p] = 0;
    for (int b = 0; b < NB; ++b) band[p][b] = 0;
    for (int s = 0; s < 11; ++s) nstep[p][s] = 0;
  }

  for (Long64_t i = 0; i < N; ++i) {
    t->GetEntry(i);
    pot += npro; pot2 += (double)npro*npro; tgtSum += tgt;
    for (int p = 0; p < 4; ++p) {
      stepTot[p] += nhit[p];
      nstep[p][nhit[p] < 10 ? nhit[p] : 10] += 1;
      eTot[p] += ed[p]; eTgtTot[p] += edt[p];
      if (ed[p] > eMax[p]) eMax[p] = ed[p];
      if (ed[p] <= 0) { zero[p] += 1; continue; }
      for (int b = 0; b < NB; ++b)
        if (ed[p] > kEdge[b] && ed[p] <= kEdge[b+1]) { band[p][b] += 1; break; }
    }
  }
  const double pMean = pot/N;
  const double pRms  = sqrt(pot2/N - pMean*pMean);

  TString s;   // everything is appended here and also printed
  s += TString::Format("=====================================================================\n");
  s += TString::Format("  %s\n", simFile);
  s += TString::Format("=====================================================================\n\n");

  s += TString::Format("THE RUN\n");
  s += TString::Format("  RF buckets (rows)            %12lld\n", N);
  s += TString::Format("  protons on target, total     %12.6g\n", pot);
  s += TString::Format("  protons per bucket, mean     %12.1f\n", pMean);
  s += TString::Format("  protons per bucket, rms      %12.1f   (%.1f%%, Poisson)\n",
                       pRms, 100.0*pRms/pMean);
  s += TString::Format("  energy into the target       %12.6g MeV   (%.3g MeV per proton)\n\n",
                       tgtSum, tgtSum/pot);

  s += TString::Format("PER COUNTER\n");
  s += TString::Format("  %-4s %12s %10s %12s %10s %12s %10s\n",
                       "", "buckets hit", "occupancy", "steps", "steps/hit", "total MeV", "max MeV");
  for (int p = 0; p < 4; ++p) {
    long hitB = N - zero[p];
    s += TString::Format("  %-4s %12ld %9.3f%% %12ld %10.2f %12.4g %10.2f\n",
                         kNM[p], hitB, 100.0*hitB/N, stepTot[p],
                         hitB > 0 ? (double)stepTot[p]/hitB : 0.0, eTot[p], eMax[p]);
  }
  s += TString::Format("\n  'steps' is the nhit branch: Geant4 steps in the scintillator, not\n");
  s += TString::Format("  particles.  One particle crossing the slab makes several.\n\n");

  s += TString::Format("ENERGY DEPOSIT PER BUCKET -- how many buckets in each band\n");
  s += TString::Format("  %-16s %10s %10s %10s %10s\n", "band (MeV)", kNM[0],kNM[1],kNM[2],kNM[3]);
  s += TString::Format("  %-16s %10ld %10ld %10ld %10ld\n", "exactly 0",
                       zero[0], zero[1], zero[2], zero[3]);
  for (int b = 0; b < NB; ++b) {
    TString lab = (b == NB-1) ? TString::Format("> %.0f", kEdge[b])
                              : TString::Format("%.2f - %.2f", kEdge[b], kEdge[b+1]);
    s += TString::Format("  %-16s %10ld %10ld %10ld %10ld\n", lab.Data(),
                         band[0][b], band[1][b], band[2][b], band[3][b]);
  }
  s += TString::Format("\n  same, as %% of the buckets that counter saw anything in\n");
  s += TString::Format("  %-16s %10s %10s %10s %10s\n", "band (MeV)", kNM[0],kNM[1],kNM[2],kNM[3]);
  for (int b = 0; b < NB; ++b) {
    TString lab = (b == NB-1) ? TString::Format("> %.0f", kEdge[b])
                              : TString::Format("%.2f - %.2f", kEdge[b], kEdge[b+1]);
    s += TString::Format("  %-16s", lab.Data());
    for (int p = 0; p < 4; ++p) {
      long hitB = N - zero[p];
      s += TString::Format(" %9.2f%%", hitB > 0 ? 100.0*band[p][b]/hitB : 0.0);
    }
    s += "\n";
  }

  s += TString::Format("\nSTEPS PER BUCKET -- how many buckets had n steps\n");
  s += TString::Format("  %-16s %10s %10s %10s %10s\n", "steps", kNM[0],kNM[1],kNM[2],kNM[3]);
  for (int k = 0; k <= 10; ++k) {
    TString lab = (k == 10) ? TString("10 or more") : TString::Format("%d", k);
    s += TString::Format("  %-16s %10ld %10ld %10ld %10ld\n", lab.Data(),
                         nstep[0][k], nstep[1][k], nstep[2][k], nstep[3][k]);
  }

  s += TString::Format("\nRATE ABOVE THRESHOLD -- counts per proton, and against the measurement\n");
  s += TString::Format("  %-10s", "threshold");
  for (int p = 0; p < 4; ++p) s += TString::Format(" %12s %8s", kNM[p], "sim/meas");
  s += "\n";
  const double shown[7] = {0.0, 0.5, 1.0, 1.5, 1.85, 2.5, 4.0};
  for (int q = 0; q < 7; ++q) {
    s += TString::Format("  %8.2f  ", shown[q]);
    for (int p = 0; p < 4; ++p) {
      long c = 0;
      for (int b = 0; b < NB; ++b) if (kEdge[b] >= shown[q]) c += band[p][b];
      double r = c/pot;
      s += TString::Format(" %12.4e %8.2f", r, r/kMeas[p]);
    }
    s += "\n";
  }
  s += TString::Format("\n  measured  ");
  for (int p = 0; p < 4; ++p) s += TString::Format(" %12.4e %8s", kMeas[p], "1.00");
  s += TString::Format("\n\n  Thresholds are evaluated on the band edges above, so they are exact\n");
  s += TString::Format("  only for values that ARE edges: 0, 0.5, 1.0, 1.5, 2.5, 4.0.\n");

  s += TString::Format("\nWHERE THE ENERGY CAME FROM\n");
  s += TString::Format("  %-4s %14s %14s %10s\n", "", "total MeV", "from target", "fraction");
  for (int p = 0; p < 4; ++p)
    s += TString::Format("  %-4s %14.5g %14.5g %9.1f%%\n", kNM[p], eTot[p], eTgtTot[p],
                         eTot[p] > 0 ? 100.0*eTgtTot[p]/eTot[p] : 0.0);
  s += TString::Format("\n  'from target' is edep_target: energy whose shower traces back to a\n");
  s += TString::Format("  primary interaction in TargetMidCup.  A primary proton depositing\n");
  s += TString::Format("  directly is tagged 'primary', not target, so this is a lower bound.\n");

  printf("%s", s.Data());
  FILE* fp = fopen((out + "/table.txt").Data(), "w");
  if (fp) { fputs(s.Data(), fp); fclose(fp); printf("\nwrote %s/table.txt\n", out.Data()); }
  f->Close();
}
