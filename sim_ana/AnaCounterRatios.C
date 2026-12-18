// AnaCounterRatios.C - B1/B2, B3/B2 and B4/B2, simulated against measured,
// at matched beam intensity, for NH3 and for ND3.
//
//   root -l -b -q 'sim_ana/AnaCounterRatios.C'
//   root -l -b -q 'sim_ana/AnaCounterRatios.C("sim_root/2026_11_05", 0.10, 0.1e12)'
//
// Run from the repository root.
//
// WHY RATIOS BETWEEN COUNTERS.  A ratio of two counters in the same run has no
// POT in it at all: the exposure cancels exactly, so a run short of jobs costs
// only statistics, and a simulated intensity need not match a measured one for
// the comparison to be fair.  What is left is geometry and material in front
// of each counter, which is what we are trying to test.  Absolute rates mix
// that with the discriminator threshold and with B1's saturation.
//
// B2 is the denominator, not B1: B1 saturates in the data, so normalising to
// it would push that saturation into every other number.
//
// MATCHING.  Each simulated run has a beam-equivalent POT -- its mean protons
// per bucket times the 2.340e8 RF buckets in a spill.  Measured spills are
// selected within +-halfWin of that, default 0.1e12, and summed: the ratio is
// sum(counts_Bi) / sum(counts_B2) over the window, which is the POT-weighted
// answer.  The error is the standard error of the per-spill ratios, which
// carries the real spill-to-spill scatter; Poisson on millions of counts
// would be a tenth of a percent and badly optimistic.

#include "PlotDir.h"
#include "RunInfo.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TStyle.h"
#include <vector>
#include <cmath>
#include <algorithm>

namespace {

struct Pt {
  double beamPot;        // POT in one spill at this intensity
  double ppb;            // protons per bucket
  TString path;          // the simulated run
  double simR[3], simE[3];   // B1/B2, B3/B2, B4/B2 and their errors
  double meaR[3], meaE[3];
  long   simBuckets, meaSpills;
  bool   haveMeas;
  Pt() : beamPot(0), ppb(0), simBuckets(0), meaSpills(0), haveMeas(false) {
    for (int i = 0; i < 3; ++i) { simR[i]=simE[i]=meaR[i]=meaE[i]=0; }
  }
};

// Counter ratios from a simulated run: counts above threshold, B2 on the
// bottom.  Poisson errors, since the counts here are hundreds to thousands.
bool SimRatios(const char* path, double thr, double r[3], double e[3], long& nb)
{
  const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
  TFile* f = TFile::Open(path, "READ"); gErrorIgnoreLevel = ke;
  if (!f || f->IsZombie()) { if (f) delete f; return false; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { f->Close(); return false; }
  Float_t ed[4]; t->SetBranchAddress("edep", ed);
  double c[4] = {0,0,0,0};
  nb = (long)t->GetEntries();
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    for (int p = 0; p < 4; ++p) if (ed[p] > thr) c[p] += 1;
  }
  f->Close();
  if (c[1] <= 0) return false;
  const int num[3] = {0, 2, 3};
  for (int i = 0; i < 3; ++i) {
    r[i] = c[num[i]] / c[1];
    e[i] = (c[num[i]] > 0)
         ? r[i] * std::sqrt(1.0/c[num[i]] + 1.0/c[1]) : 0.0;
  }
  return true;
}

// Measured counter ratios from the spills of one class within a window.
bool MeasRatios(TTree* t, int cls, double centre, double half,
                double r[3], double e[3], long& nsp)
{
  Int_t rc, b[4]; Double_t g2;
  t->SetBranchAddress("Run_Class", &rc); t->SetBranchAddress("G2SEM", &g2);
  t->SetBranchAddress("B1",&b[0]); t->SetBranchAddress("B2",&b[1]);
  t->SetBranchAddress("B3",&b[2]); t->SetBranchAddress("B4",&b[3]);

  double sum[4] = {0,0,0,0};
  std::vector<double> per[3];
  nsp = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (rc != cls || g2 < 1e11) continue;
    if (std::fabs(g2 - centre) > half) continue;
    ++nsp;
    for (int p = 0; p < 4; ++p) sum[p] += b[p];
    if (b[1] > 0) {
      per[0].push_back((double)b[0]/b[1]);
      per[1].push_back((double)b[2]/b[1]);
      per[2].push_back((double)b[3]/b[1]);
    }
  }
  if (nsp == 0 || sum[1] <= 0) return false;
  const int num[3] = {0, 2, 3};
  for (int i = 0; i < 3; ++i) {
    r[i] = sum[num[i]] / sum[1];
    const size_t n = per[i].size();
    e[i] = 0;
    if (n >= 2) {
      double m = 0; for (size_t k = 0; k < n; ++k) m += per[i][k]; m /= n;
      double v = 0; for (size_t k = 0; k < n; ++k) v += (per[i][k]-m)*(per[i][k]-m);
      e[i] = std::sqrt(v/(n-1)) / std::sqrt((double)n);
    }
  }
  return true;
}

const char* kRN[3] = {"B1/B2", "B3/B2", "B4/B2"};

} // namespace


void AnaCounterRatios(const char* group = "sim_root/2026_11_05",
                      double thr = 0.10, double halfWin = 0.1e12)
{
  TFile* fm = TFile::Open("lumi_data/lumi.root", "READ");
  TTree* tm = fm && !fm->IsZombie() ? (TTree*)fm->Get("lumi") : nullptr;
  if (!tm) { printf("\n  cannot read lumi_data/lumi.root\n\n"); return; }

  const char* cfg[2]  = {"nh3", "nd3"};
  const int   cls[2]  = {1, 4};
  const char* cname[2] = {"NH_{3}", "ND_{3}"};
  std::vector<Pt> pts[2];
  TString firstPath;

  for (int ic = 0; ic < 2; ++ic) {
    std::vector<TString> dirs =
      GlobDirs(TString::Format("%s/lumi_%s_p*", group, cfg[ic]).Data());
    for (size_t i = 0; i < dirs.size(); ++i) {
      RunInfo ri = ReadRunInfo((dirs[i] + "/lumi.root").Data());
      if (!ri.ok) continue;
      Pt q; q.beamPot = ri.beamPot; q.ppb = ri.meanPpb;
      q.path = dirs[i] + "/lumi.root";
      if (!SimRatios(q.path.Data(), thr, q.simR, q.simE, q.simBuckets)) continue;
      q.haveMeas = MeasRatios(tm, cls[ic], q.beamPot, halfWin,
                              q.meaR, q.meaE, q.meaSpills);
      pts[ic].push_back(q);
      if (firstPath.IsNull()) firstPath = q.path;
    }
    std::sort(pts[ic].begin(), pts[ic].end(),
              [](const Pt& a, const Pt& b){ return a.beamPot < b.beamPot; });
  }

  const TString out = PlotDirForCompare("counter_ratios", firstPath.Data());
  PlotInputsReset(out, "counter ratios, simulated against measured");
  PlotInput(out, TString::Format("group      %s", group).Data());
  PlotInput(out, TString::Format("threshold  %.2f MeV (simulation only)", thr).Data());
  PlotInput(out, TString::Format("window     central POT +- %.3g", halfWin).Data());
  PlotInput(out, "");

  for (int ic = 0; ic < 2; ++ic) {
    printf("\n  ==================== %s (Run_Class %d) ====================\n",
           ic ? "ND3" : "NH3", cls[ic]);
    printf("  measured spills selected within +-%.2fe12 of each simulated"
           " beam-equivalent POT\n\n", halfWin/1e12);
    printf("  %-11s %7s %8s", "POT/spill", "p/bkt", "spills");
    for (int i = 0; i < 3; ++i) printf("  %18s", kRN[i]);
    printf("\n  %-11s %7s %8s", "", "", "");
    for (int i = 0; i < 3; ++i) printf("  %8s %9s", "sim", "measured");
    printf("\n");
    for (size_t k = 0; k < pts[ic].size(); ++k) {
      const Pt& q = pts[ic][k];
      printf("  %-11.3g %7.0f %8ld", q.beamPot, q.ppb,
             q.haveMeas ? q.meaSpills : 0L);
      for (int i = 0; i < 3; ++i) {
        printf("  %8.3f", q.simR[i]);
        if (q.haveMeas) printf(" %9.3f", q.meaR[i]); else printf(" %9s", "-");
      }
      if (!q.haveMeas) printf("   <-- no measured spills in the window");
      else if (q.meaSpills < 10) printf("   <-- only %ld spills", q.meaSpills);
      printf("\n");
      PlotInput(out, TString::Format(
        "%s  POT/spill %.4g  spills %ld  sim %.4f/%.4f/%.4f  meas %.4f/%.4f/%.4f",
        cfg[ic], q.beamPot, q.meaSpills,
        q.simR[0], q.simR[1], q.simR[2],
        q.meaR[0], q.meaR[1], q.meaR[2]).Data());
    }
  }

  // ---------------- plot: one pad per ratio, both targets ----------------
  gStyle->SetOptStat(0);
  TCanvas* c1 = new TCanvas("cr", "counter ratios", 1500, 520);
  c1->Divide(3, 1);
  const int colS[2] = {kAzure+2, kGreen+3};      // simulated
  const int colM[2] = {kRed+1,   kOrange+8};     // measured

  for (int i = 0; i < 3; ++i) {
    c1->cd(i+1);
    gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetLogx();
    double lo = 1e9, hi = -1e9, xlo = 1e30, xhi = -1e30;
    for (int ic = 0; ic < 2; ++ic)
      for (size_t k = 0; k < pts[ic].size(); ++k) {
        const Pt& q = pts[ic][k];
        xlo = std::min(xlo, q.beamPot); xhi = std::max(xhi, q.beamPot);
        lo = std::min(lo, q.simR[i] - q.simE[i]);
        hi = std::max(hi, q.simR[i] + q.simE[i]);
        if (q.haveMeas) {
          lo = std::min(lo, q.meaR[i] - q.meaE[i]);
          hi = std::max(hi, q.meaR[i] + q.meaE[i]);
        }
      }
    if (lo > hi) { lo = 0; hi = 1; }
    // B1/B2 spans two orders of magnitude once the measured points collapse,
    // so a linear axis would hide everything below the top one.
    const bool wide = (lo > 0 && hi/lo > 5.0);
    double ylo, yhi;
    if (wide) { gPad->SetLogy(); ylo = lo/2.0; yhi = hi*2.0; }
    else { const double pad = 0.18*(hi - lo) + 1e-6; ylo = lo - pad; yhi = hi + pad; }
    TH1F* fr = c1->cd(i+1)->DrawFrame(xlo*0.6, ylo, xhi*1.6, yhi);
    if (wide) gPad->SetLogy();
    fr->SetXTitle("beam-equivalent POT per spill");
    fr->SetYTitle(kRN[i]);
    fr->GetYaxis()->SetTitleOffset(1.6);
    fr->SetTitle(kRN[i]);

    TLegend* lg = new TLegend(0.17, 0.72, 0.62, 0.89);
    lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035);
    for (int ic = 0; ic < 2; ++ic) {
      TGraphErrors* gs = new TGraphErrors();
      TGraphErrors* gm = new TGraphErrors();
      for (size_t k = 0; k < pts[ic].size(); ++k) {
        const Pt& q = pts[ic][k];
        int n = gs->GetN();
        gs->SetPoint(n, q.beamPot, q.simR[i]);
        gs->SetPointError(n, 0, q.simE[i]);
        if (q.haveMeas && q.meaSpills >= 3) {
          n = gm->GetN();
          gm->SetPoint(n, q.beamPot, q.meaR[i]);
          gm->SetPointError(n, 0, q.meaE[i]);
        }
      }
      gs->SetMarkerStyle(ic ? 25 : 21); gs->SetMarkerColor(colS[ic]);
      gs->SetLineColor(colS[ic]); gs->SetMarkerSize(1.3);
      gm->SetMarkerStyle(ic ? 24 : 20); gm->SetMarkerColor(colM[ic]);
      gm->SetLineColor(colM[ic]); gm->SetMarkerSize(1.3);
      if (gs->GetN()) { gs->Draw("P same"); lg->AddEntry(gs, Form("%s sim", cname[ic]), "p"); }
      if (gm->GetN()) { gm->Draw("P same"); lg->AddEntry(gm, Form("%s measured", cname[ic]), "p"); }
    }
    lg->Draw();
  }
  c1->SaveAs(out + "/counter_ratios.png");
  printf("\n  plot   -> %s/counter_ratios.png\n", out.Data());
  printf("  inputs -> %s/inputs.txt\n\n", out.Data());
  fm->Close();
}
