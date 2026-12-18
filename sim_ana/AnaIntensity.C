// AnaIntensity.C - the intensity scan: is the counter rate per proton, and are
// the counter ratios, independent of how many protons share an RF bucket?
//
//   root -l -b -q 'sim_ana/AnaIntensity.C("sim_root/lumi_int_%d/lumi.root", 1.5)'
//
// where the pattern has a %d for the mean protons per bucket.  Missing points
// are skipped with a note, so this runs on a partial scan.
//
// Why it matters.  The discriminator cuts on the deposit summed over a whole
// bucket, so in principle two protons that each deposit half the threshold
// would fire the counter together and the rate per proton would climb with
// intensity.  Whether that happens is decided by the occupancy: at the
// measured 0.5-12% per bucket the deposit is effectively a single-particle
// pulse height and a fixed MeV threshold is nearly intensity-independent.
// This scan measures the size of that residual effect instead of asserting it.
//
// Run from the repository root: run output lives under sim_root/, plots are
// written to sim_plots/.

#include "PlotDir.h"
#include "RunInfo.h"
#include <algorithm>
#include <utility>
#include <cmath>

static const char* kPal[4] = {"#2a78d6","#eb6834","#1baf7a","#eda100"};
static int Col(int i){ return TColor::GetColor(kPal[i%4]); }
static const char* kNM[4] = {"B1","B2","B3","B4"};

// The scan points are discovered from whatever runs exist, not declared here:
// a hardcoded list silently skips a run whose intensity is not on it, and says
// nothing when a listed one is missing.  kP is the nominal read off each run
// directory's name; kMeas is what the run actually delivered, the mean of
// n_proton over its buckets, and that is what the plots and tables use.  The
// two differ when jobs were held, and the nominal is the one that lies.
static const int kMaxP = 64;
static int    kP[kMaxP];
static double kMeas[kMaxP];
static const int kNom = 9830;    // the design point, reference for the ratios

// Measured, Run_Class 1 (NH3), POT-weighted, 2894 spills / 2.97e15 protons.
static const double kD32 = 0.365, kD42 = 0.278;

void AnaIntensity(const char* glob = "sim_root/lumi_int_*", double thr = 1.5)
{
  // Where the plot goes, and the record of what went into it.

  // A partial scan is the normal case while the grid finishes, so do not let
  // ROOT shout about every point that is not there yet.
  const Int_t keepErr = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;

  // Discover the runs and order them by the intensity they actually ran at.
  std::vector<TString> dirs = GlobDirs(glob);
  std::vector<std::pair<double, TString> > found;   // measured mean, path
  for (size_t i = 0; i < dirs.size(); ++i) {
    RunInfo ri = ReadRunInfo((dirs[i] + "/lumi.root").Data());
    if (!ri.ok) continue;
    if ((int)found.size() >= kMaxP) {
      printf("  (more than %d runs match; ignoring the rest)\n", kMaxP); break;
    }
    found.push_back(std::make_pair(ri.meanPpb, dirs[i] + "/lumi.root"));
  }
  std::sort(found.begin(), found.end());
  const int NP = (int)found.size();
  if (NP == 0) { printf("\n  nothing matches %s\n\n", glob); return; }

  // Chosen after discovery, so the comparison is filed beside the runs it read.
  TString out = PlotDirForCompare("intensity", found[0].second.Data());
  PlotInputsReset(out, "beam intensity scan");
  PlotInput(out, TString::Format("glob       %s", glob).Data());
  PlotInput(out, TString::Format("threshold  %.2f MeV", thr).Data());
  PlotInput(out, "");

  double rate[kMaxP][4], rate0[kMaxP][4], occ[kMaxP][4], pot[kMaxP];
  double cnts[kMaxP][4];
  Long64_t nbuck[kMaxP];
  bool have[kMaxP];
  int iNom = -1;

  for (int k = 0; k < NP; ++k) {
    have[k] = false; pot[k] = 0; nbuck[k] = 0;
    for (int p = 0; p < 4; ++p) { rate[k][p] = rate0[k][p] = occ[k][p] = cnts[k][p] = 0; }

    TString path = found[k].second;
    {
      RunInfo ri = ReadRunInfo(path.Data());
      kMeas[k] = ri.meanPpb;
      kP[k]    = (ri.nominalPpb > 0) ? (int)ri.nominalPpb : (int)(ri.meanPpb + 0.5);
    }
    TFile* f = TFile::Open(path, "READ");
    if (!f || f->IsZombie()) {
      printf("  (no %s)\n", path.Data());
      PlotInput(out, TString::Format("%6d p/bucket  MISSING  %s", kP[k], path.Data()).Data());
      continue;
    }
    TTree* t = (TTree*)f->Get("lumi");
    if (!t) { printf("  (%s has no lumi tree)\n", path.Data()); f->Close(); continue; }

    Int_t npro; Float_t ed[4];
    t->SetBranchAddress("n_proton", &npro);
    t->SetBranchAddress("edep", ed);
    double cnt[4] = {0,0,0,0}, cnt0[4] = {0,0,0,0};
    for (Long64_t i = 0; i < t->GetEntries(); ++i) {
      t->GetEntry(i); pot[k] += npro;
      for (int p = 0; p < 4; ++p) {
        if (ed[p] > thr) cnt[p] += 1;
        if (ed[p] > 0.0) cnt0[p] += 1;          // any deposit at all
      }
    }
    nbuck[k] = t->GetEntries();
    for (int p = 0; p < 4; ++p) {
      cnts[k][p]  = cnt[p];
      rate[k][p]  = cnt[p]  / pot[k];
      rate0[k][p] = cnt0[p] / pot[k];
      occ[k][p]   = cnt0[p] / (double)nbuck[k];
    }
    have[k] = true;
    // Nearest delivered intensity to the design point, rather than an exact
    // name match: a run named _p9830 that delivered 9120 is still the one to
    // normalise to, and a scan that never reached 9830 should use its closest.
    if (iNom < 0 || std::fabs(kMeas[k] - kNom) < std::fabs(kMeas[iNom] - kNom))
      iNom = k;
    printf("  %8.1f p/bucket delivered (name says %6d)  %10lld buckets  %.4g protons\n",
           kMeas[k], kP[k], nbuck[k], pot[k]);
    PlotInput(out, TString::Format("%6d p/bucket  %10lld buckets  %.4g protons  %s",
                                   kP[k], nbuck[k], pot[k], path.Data()).Data());
    f->Close();
  }

  gErrorIgnoreLevel = keepErr;

  int nhave = 0; for (int k = 0; k < NP; ++k) if (have[k]) ++nhave;
  if (!nhave) { printf("\nno scan points found: nothing to do\n"); return; }

  // ---------------- occupancy: is this the single-particle regime? ----------
  printf("\n=== occupancy: fraction of buckets with any deposit ===\n");
  printf("%10s %9s %9s %9s %9s\n", "p/bucket", kNM[0],kNM[1],kNM[2],kNM[3]);
  for (int k = 0; k < NP; ++k) {
    if (!have[k]) continue;
    printf("%10.0f", kMeas[k]);
    for (int p = 0; p < 4; ++p) printf(" %8.2f%%", 100.0*occ[k][p]);
    printf("\n");
  }
  printf("  Well below 100%% means at most one particle per bucket per counter,\n"
         "  so the threshold acts on a single-particle pulse height.\n");

  // ---------------- counts, which is what limits everything below ----------
  // POT = buckets x protons-per-bucket, so the low-intensity points carry far
  // LESS exposure, not the same.  Read this table before believing any trend:
  // a counter with a handful of counts cannot say anything about intensity.
  printf("\n=== raw counts above %.2f MeV, and the Poisson error on each ===\n", thr);
  printf("%10s %12s %18s %18s %18s %18s\n", "p/bucket", "POT", kNM[0],kNM[1],kNM[2],kNM[3]);
  for (int k = 0; k < NP; ++k) {
    if (!have[k]) continue;
    printf("%10.0f %12.3g", kMeas[k], pot[k]);
    for (int p = 0; p < 4; ++p) {
      double c = cnts[k][p];
      if (c > 0) printf(" %10.0f +-%4.0f%%", c, 100.0/sqrt(c));
      else       printf(" %10.0f %6s", c, "--");
    }
    printf("\n");
  }

  // ---------------- rate per proton ----------------
  printf("\n=== counts per proton, threshold %.2f MeV ===\n", thr);
  printf("%10s %11s %11s %11s %11s\n", "p/bucket", kNM[0],kNM[1],kNM[2],kNM[3]);
  for (int k = 0; k < NP; ++k) {
    if (!have[k]) continue;
    printf("%10.0f", kMeas[k]);
    for (int p = 0; p < 4; ++p) printf(" %11.3e", rate[k][p]);
    printf("\n");
  }

  // Normalised to the nominal point, which is what a slide wants: how much
  // would the rate per proton move if the real bucket population were wrong?
  if (iNom >= 0) {
    printf("\n=== same, as a ratio to the %.0f p/bucket point ===\n", kMeas[iNom]);
    printf("%10s %11s %11s %11s %11s\n", "p/bucket", kNM[0],kNM[1],kNM[2],kNM[3]);
    for (int k = 0; k < NP; ++k) {
      if (!have[k]) continue;
      printf("%10.0f", kMeas[k]);
      for (int p = 0; p < 4; ++p)
        printf(" %11.3f", rate[iNom][p] > 0 ? rate[k][p]/rate[iNom][p] : 0.0);
      printf("\n");
    }
    // The span over the scan is the honest size of the intensity systematic.
    printf("\n=== spread over the scan, i.e. the intensity systematic ===\n");
    for (int p = 0; p < 4; ++p) {
      double lo = 1e30, hi = -1e30;
      for (int k = 0; k < NP; ++k) {
        if (!have[k] || rate[iNom][p] <= 0) continue;
        double v = rate[k][p]/rate[iNom][p];
        if (v < lo) lo = v; if (v > hi) hi = v;
      }
      if (lo > hi) continue;
      // The honest error on the spread is the quadrature of the two worst
      // points in it.  Below ~100 counts the spread is noise, so say so
      // instead of quoting a number somebody will put on a slide.
      double cmin = 1e30;
      for (int k = 0; k < NP; ++k)
        if (have[k] && cnts[k][p] < cmin) cmin = cnts[k][p];
      double err = (cmin > 0) ? 100.0*sqrt(2.0)/sqrt(cmin) : 999.0;
      printf("  %-3s  %.3f .. %.3f   spread %.1f%%, noise alone gives %.0f%%",
             kNM[p], lo, hi, 100.0*(hi-lo), err);
      if (cmin < 100)
        printf("\n       NOT A MEASUREMENT: fewest counts in any point is %.0f.", cmin);
      else if (100.0*(hi-lo) < err)
        printf("\n       flat: consistent with no intensity dependence.");
      printf("\n");
    }
  } else {
    printf("\n  (no %d p/bucket point: skipping the normalised table)\n", kNom);
  }

  // ---------------- ratios ----------------
  printf("\n=== B3/B2 and B4/B2 against intensity ===\n");
  printf("%10s %10s %10s\n", "p/bucket", "B3/B2", "B4/B2");
  for (int k = 0; k < NP; ++k) {
    if (!have[k] || rate[k][1] <= 0) continue;
    printf("%10.0f %10.3f %10.3f\n", kMeas[k], rate[k][2]/rate[k][1], rate[k][3]/rate[k][1]);
  }
  printf("%10s %10.3f %10.3f   <- NH3, Run_Class 1\n", "MEASURED", kD32, kD42);

  // ---------------- plot ----------------
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
  TCanvas* c = new TCanvas("cint","intensity scan",1100,520);
  c->Divide(2,1);

  // left: rate per proton, normalised to nominal
  c->cd(1);
  gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13);
  TH1F* fr1 = gPad->DrawFrame(0.0, 0.80, 13000.0, 1.20);
  fr1->SetTitle(";mean protons per RF bucket;counts per proton / nominal");
  fr1->GetXaxis()->SetTitleSize(0.045); fr1->GetYaxis()->SetTitleSize(0.045);
  TLine* one = new TLine(0.0, 1.0, 13000.0, 1.0);
  one->SetLineStyle(2); one->SetLineWidth(2); one->SetLineColor(kGray+2); one->Draw();
  TLegend* lg1 = new TLegend(0.17,0.70,0.50,0.89);
  lg1->SetBorderSize(0); lg1->SetFillStyle(0); lg1->SetNColumns(2);
  if (iNom >= 0) {
    for (int p = 0; p < 4; ++p) {
      if (rate[iNom][p] <= 0) continue;
      TGraph* g = new TGraph();
      for (int k = 0; k < NP; ++k)
        if (have[k]) g->SetPoint(g->GetN(), kMeas[k], rate[k][p]/rate[iNom][p]);
      g->SetLineColor(Col(p)); g->SetLineWidth(3);
      g->SetMarkerColor(Col(p)); g->SetMarkerStyle(20); g->SetMarkerSize(1.1);
      g->Draw("LP"); lg1->AddEntry(g, kNM[p], "lp");
    }
  }
  lg1->Draw();

  // right: the two geometry ratios, with the measured values
  c->cd(2);
  gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13);
  TH1F* fr2 = gPad->DrawFrame(0.0, 0.0, 13000.0, 0.55);
  fr2->SetTitle(";mean protons per RF bucket;counter ratio");
  fr2->GetXaxis()->SetTitleSize(0.045); fr2->GetYaxis()->SetTitleSize(0.045);
  TLegend* lg2 = new TLegend(0.40,0.70,0.90,0.89);
  lg2->SetBorderSize(0); lg2->SetFillStyle(0);
  for (int which = 0; which < 2; ++which) {
    const double d = which ? kD42 : kD32;
    TBox* band = new TBox(0.0, d*0.97, 13000.0, d*1.03);
    band->SetFillColorAlpha(kGray+1, 0.35); band->Draw();
    TGraph* g = new TGraph();
    for (int k = 0; k < NP; ++k)
      if (have[k] && rate[k][1] > 0)
        g->SetPoint(g->GetN(), kMeas[k], rate[k][which?3:2]/rate[k][1]);
    g->SetLineColor(Col(which?3:2)); g->SetLineWidth(3);
    g->SetMarkerColor(Col(which?3:2)); g->SetMarkerStyle(20); g->SetMarkerSize(1.1);
    g->Draw("LP");
    lg2->AddEntry(g, Form("%s  (measured %.3f, band)", which?"B4 / B2":"B3 / B2", d), "lp");
  }
  lg2->Draw();

  c->SaveAs((out + "/intensity.png").Data());
  printf("\nwrote %s/intensity.png  (%d of %d scan points, and inputs.txt)\n",
         out.Data(), nhave, NP);
}
