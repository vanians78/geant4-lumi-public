// AnaND3vsNH3.C -- the measured ND3/NH3 counter ratio against beam intensity.
//
//   root -l -b -q 'sim_ana/AnaND3vsNH3.C'
//
// Run from the repository root; reads lumi_data/lumi.root.
//
// WHY BIN BY INTENSITY.  Pooling every spill of a class gives sum(counts) over
// sum(POT), which is the right way to average a rate -- but only if the two
// classes being divided were run at the same intensity.  They were not:
// Run_Class 1 (NH3) spans 2.5e11 to 2.15e12 with a mean of 1.165e12, and
// Run_Class 4 (ND3) spans 7.5e11 to 3.2e12 with a mean of 1.290e12, 11% hotter
// and reaching half again as high.  B1 is known to droop by more than a factor
// of ten across that range, so its pooled ratio is comparing two different
// exposures and is not a target measurement at all.  Binning in G2SEM and
// taking the ratio bin by bin removes that, at the cost of statistics: there
// are only 200 usable ND3 spills in total.
//
// The central value in each bin is POT-weighted, sum(counts)/sum(POT), which is
// insensitive to a few spills with mis-recorded POT.  The error is the standard
// error of the per-spill rates, RMS/sqrt(n) -- not Poisson on the counts, which
// is negligible here (a 1e12 POT spill gives millions of counts) and would
// badly understate the real spill-to-spill scatter.

#include "PlotDir.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TH1F.h"
#include "TStyle.h"
#include <vector>
#include <cmath>

namespace {

const double kBucketsPerSpillLocal = 4.4/18.8e-9;   // 2.340e8

struct Acc {
  double pot;                 // total POT in the bin
  double cnt[4];              // total counts
  std::vector<double> r[4];   // per-spill rates, for the scatter
  long n;
  Acc() : pot(0), n(0) { for (int i=0;i<4;++i) cnt[i]=0; }
};

// POT-weighted rate, and the standard error of the per-spill rates.
void RateOf(const Acc& a, int c, double& rate, double& err)
{
  rate = (a.pot > 0) ? a.cnt[c]/a.pot : 0.0;
  err  = 0.0;
  const size_t n = a.r[c].size();
  if (n < 2) return;
  double m = 0; for (size_t i=0;i<n;++i) m += a.r[c][i]; m /= n;
  double v = 0; for (size_t i=0;i<n;++i) v += (a.r[c][i]-m)*(a.r[c][i]-m);
  err = std::sqrt(v/(n-1)) / std::sqrt((double)n);
}

} // namespace


void AnaND3vsNH3(const char* data = "lumi_data/lumi.root")
{
  TFile* f = TFile::Open(data, "READ");
  if (!f || f->IsZombie()) { printf("cannot open %s\n", data); return; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { printf("no lumi tree in %s\n", data); f->Close(); return; }

  // The beam sat at a handful of discrete settings, so uniform bins split
  // clusters and straddle gaps.  These windows are drawn around the settings
  // both classes actually visited, read off a 0.05e12 scan of the two spill
  // distributions.  NH3 never ran above 2.15e12 while ND3 has 29 spills from
  // 2.2 to 3.2e12, so no window reaches past 2.15 -- those ND3 spills have no
  // NH3 counterpart and cannot give a ratio at all.
  struct Win { double lo, hi; };
  const Win win[] = { {0.80e12, 1.00e12},    // the main cluster
                      {1.35e12, 1.50e12},
                      {1.80e12, 2.00e12},
                      {2.00e12, 2.15e12} };
  const int nBin = sizeof(win)/sizeof(win[0]);
  double edge[16];
  for (int j = 0; j < nBin; ++j) edge[j] = win[j].lo;
  edge[nBin] = win[nBin-1].hi;

  std::vector<Acc> nh3(nBin), nd3(nBin);
  Acc nh3All, nd3All;

  Int_t rc, b[4]; Double_t g2;
  t->SetBranchAddress("Run_Class", &rc);
  t->SetBranchAddress("G2SEM", &g2);
  t->SetBranchAddress("B1",&b[0]); t->SetBranchAddress("B2",&b[1]);
  t->SetBranchAddress("B3",&b[2]); t->SetBranchAddress("B4",&b[3]);

  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (g2 < 1e11) continue;                 // mis-recorded POT
    if (rc != 1 && rc != 4) continue;
    Acc* all = (rc == 1) ? &nh3All : &nd3All;
    all->pot += g2; ++all->n;
    for (int c = 0; c < 4; ++c) { all->cnt[c] += b[c]; all->r[c].push_back(b[c]/g2); }

    int k = -1;
    for (int j = 0; j < nBin; ++j) if (g2 >= win[j].lo && g2 < win[j].hi) { k = j; break; }
    if (k < 0) continue;
    Acc* a = (rc == 1) ? &nh3[k] : &nd3[k];
    a->pot += g2; ++a->n;
    for (int c = 0; c < 4; ++c) { a->cnt[c] += b[c]; a->r[c].push_back(b[c]/g2); }
  }

  const TString out = PlotDirForCompare("nd3_vs_nh3");
  PlotInputsReset(out, "measured ND3/NH3 counter ratio against beam intensity");
  PlotInput(out, TString::Format("data        %s", data).Data());
  PlotInput(out, "NH3         Run_Class 1");
  PlotInput(out, "ND3         Run_Class 4");
  PlotInput(out, "POT cut     G2SEM > 1e11");
  PlotInput(out, "central     POT-weighted, sum(counts)/sum(POT)");
  PlotInput(out, "error       standard error of per-spill rates, RMS/sqrt(n)");
  PlotInput(out, "");

  // Mean exposure actually sampled inside each window, per class.  The window
  // is not the answer: if NH3 clusters at its top and ND3 at its bottom there
  // is residual mismatch left, and these two columns show it.
  printf("\n  === matched beam settings ===\n");
  printf("  Only settings BOTH classes visited can give a ratio.\n");
  printf("  %-16s %8s %8s   %11s %11s %8s\n", "window (e12)",
         "NH3 sp", "ND3 sp", "NH3 mean", "ND3 mean", "offset");
  for (int j = 0; j < nBin; ++j) {
    const double m1 = nh3[j].n ? nh3[j].pot/nh3[j].n : 0;
    const double m4 = nd3[j].n ? nd3[j].pot/nd3[j].n : 0;
    printf("  %5.2f - %5.2f   %8ld %8ld   %11.3e %11.3e",
           win[j].lo/1e12, win[j].hi/1e12, nh3[j].n, nd3[j].n, m1, m4);
    if (m1 > 0 && m4 > 0) printf(" %7.1f%%", 100.0*(m4/m1 - 1.0));
    printf("\n");
    PlotInput(out, TString::Format(
      "window %4.2f-%4.2f e12   NH3 %ld spills (mean %.3e), ND3 %ld spills (mean %.3e)",
      win[j].lo/1e12, win[j].hi/1e12, nh3[j].n, m1, nd3[j].n, m4).Data());
  }

  printf("\n  === measured ND3 / NH3 at each matched setting ===\n");
  printf("  %-14s %9s %7s %7s %14s %14s %14s %14s\n", "setting (e12)",
         "p/bucket", "NH3 sp", "ND3 sp", "B1", "B2", "B3", "B4");

  TGraphErrors* g[4];
  for (int c = 0; c < 4; ++c) { g[c] = new TGraphErrors(); g[c]->SetName(Form("gB%d",c+1)); }

  for (int j = 0; j < nBin; ++j) {
    // Protons per bucket for a simulated run at this setting: the measured POT
    // per spill shared over the 2.340e8 RF buckets in a 4.4 s spill.  Taken
    // from the mean of BOTH classes so one simulated intensity serves both.
    const double meanPot = (nh3[j].n + nd3[j].n > 0)
        ? (nh3[j].pot + nd3[j].pot)/(nh3[j].n + nd3[j].n) : 0;
    const double ppb = meanPot/kBucketsPerSpillLocal;

    printf("  %5.2f - %5.2f %9.0f %7ld %7ld", win[j].lo/1e12, win[j].hi/1e12,
           ppb, nh3[j].n, nd3[j].n);
    if (nh3[j].n < 5 || nd3[j].n < 5) {
      printf("   -- too few spills in one class, no ratio\n");
      continue;
    }
    const double xc = meanPot/1e12;
    for (int c = 0; c < 4; ++c) {
      double r1, e1, r4, e4;
      RateOf(nh3[j], c, r1, e1);
      RateOf(nd3[j], c, r4, e4);
      if (r1 <= 0 || r4 <= 0) { printf(" %14s", "-"); continue; }
      const double ratio = r4/r1;
      const double rel = std::sqrt((e1/r1)*(e1/r1) + (e4/r4)*(e4/r4));
      printf("  %7.3f+-%-5.3f", ratio, ratio*rel);
      const int k = g[c]->GetN();
      g[c]->SetPoint(k, xc, ratio);
      g[c]->SetPointError(k, 0.5*(win[j].hi-win[j].lo)/1e12, ratio*rel);
      PlotInput(out, TString::Format("  B%d ratio %.4f +- %.4f  at %.3e",
                c+1, ratio, ratio*rel, meanPot).Data());
    }
    printf("\n");
  }

  printf("\n  %-14s %9s %7ld %7ld", "POOLED", "mixed", nh3All.n, nd3All.n);
  double pooled[4];
  for (int c = 0; c < 4; ++c) {
    double r1,e1,r4,e4;
    RateOf(nh3All, c, r1, e1); RateOf(nd3All, c, r4, e4);
    pooled[c] = (r1 > 0) ? r4/r1 : 0;
    const double rel = (r1>0&&r4>0) ? std::sqrt((e1/r1)*(e1/r1)+(e4/r4)*(e4/r4)) : 0;
    printf("  %7.3f+-%-5.3f", pooled[c], pooled[c]*rel);
    PlotInput(out, TString::Format("pooled B%d  %.4f", c+1, pooled[c]).Data());
  }
  printf("   <- mixes intensities, not a target measurement\n");

  printf("\n  mean intensity: NH3 %.3e, ND3 %.3e protons/spill (%+.1f%%)\n",
         nh3All.pot/nh3All.n, nd3All.pot/nd3All.n,
         100.0*((nd3All.pot/nd3All.n)/(nh3All.pot/nh3All.n) - 1.0));
  printf("\n  NH3 ran 2.50e11 to 2.15e12; ND3 7.50e11 to 3.20e12.\n");
  printf("  The 29 ND3 spills above 2.15e12 have no NH3 counterpart, so the\n");
  printf("  table cannot be extended past that however the windows are drawn.\n");

  printf("\n  === to simulate these settings ===\n");
  for (int j = 0; j < nBin; ++j) {
    if (nh3[j].n < 5 || nd3[j].n < 5) continue;
    const double meanPot = (nh3[j].pot + nd3[j].pot)/(nh3[j].n + nd3[j].n);
    printf("  for c in nh3 nd3; do ./submit_production_v3.sh 40 4000"
           " lumi_${c}_p%.0f 0 no $c %.0f; done\n",
           meanPot/kBucketsPerSpillLocal, meanPot/kBucketsPerSpillLocal);
  }

  // ---------------- the plot ----------------
  gStyle->SetOptStat(0);
  TCanvas* c1 = new TCanvas("c1", "nd3 over nh3", 1000, 700);
  double lo = 1e9, hi = -1e9;
  for (int c = 0; c < 4; ++c)
    for (int k = 0; k < g[c]->GetN(); ++k) {
      const double y = g[c]->GetY()[k], e = g[c]->GetEY()[k];
      if (y - e < lo) lo = y - e;
      if (y + e > hi) hi = y + e;
    }
  if (lo > hi) { lo = 0.5; hi = 1.5; }
  const double pad = 0.12*(hi - lo);
  TH1F* fr = c1->DrawFrame(edge[0]/1e12, lo - pad, edge[nBin]/1e12, hi + pad);
  fr->SetXTitle("beam intensity  (10^{12} protons per spill)");
  fr->SetYTitle("measured ND_{3} / NH_{3}");
  fr->SetTitle("ND_{3} over NH_{3} against intensity, Run_Class 4 / Run_Class 1");

  TLine* one = new TLine(edge[0]/1e12, 1.0, edge[nBin]/1e12, 1.0);
  one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();

  const int col[4] = {kRed+1, kBlue+1, kGreen+2, kMagenta+2};
  const int mk[4]  = {20, 21, 22, 23};
  TLegend* leg = new TLegend(0.62, 0.70, 0.88, 0.88);
  leg->SetBorderSize(0); leg->SetFillStyle(0);
  for (int c = 0; c < 4; ++c) {
    g[c]->SetLineColor(col[c]); g[c]->SetMarkerColor(col[c]);
    g[c]->SetMarkerStyle(mk[c]); g[c]->SetMarkerSize(1.2);
    g[c]->Draw("P same");
    leg->AddEntry(g[c], Form("B%d   pooled %.3f", c+1, pooled[c]), "lp");
  }
  leg->Draw();
  c1->SaveAs(out + "/nd3_over_nh3_vs_intensity.png");
  printf("\n  plot -> %s/nd3_over_nh3_vs_intensity.png\n", out.Data());
  printf("  inputs -> %s/inputs.txt\n", out.Data());
  f->Close();
}
