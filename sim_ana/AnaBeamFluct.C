// AnaBeamFluct.C -- how much the simulated beam actually fluctuates.
//
// One Geant4 event is one RF bucket holding a Poisson-distributed number of
// protons about a requested mean.  That is the ONLY source of beam
// fluctuation in the model.  This macro shows what it looks like and what it
// implies, and sets it beside the spill-to-spill spread in the real G2SEM --
// which is a different thing entirely, and is not modelled.
//
//   root -l -b -q 'sim_ana/AnaBeamFluct.C'
//   root -l -b -q 'sim_ana/AnaBeamFluct.C("sim_root/2026-11-06/lumi_nh3_p*")'

#include "PlotDir.h"
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TMath.h>
#include <vector>
#include <algorithm>

namespace {

// A spill is 4.4 s of 18.8 ns buckets.  The one place this number enters.
const double kBucketsPerSpill = 4.4 / 18.8e-9;

struct Run {
  TString path, label;
  double  mean = 0, rms = 0;
  long long buckets = 0;
  TH1D*   hRaw = nullptr;   // n_proton
  TH1D*   hStd = nullptr;   // (n_proton - mean)/rms
};

// Expand a glob into run paths, sorted by the intensity in the name.
std::vector<TString> Expand(const char* pattern)
{
  std::vector<TString> out;
  TString cmd = TString::Format("ls -d %s 2>/dev/null", pattern);
  FILE* p = gSystem->OpenPipe(cmd, "r");
  if (!p) return out;
  char buf[2048];
  while (fgets(buf, sizeof buf, p)) {
    TString s(buf); s = s.Strip(TString::kTrailing, '\n');
    if (s.Length()) out.push_back(s);
  }
  gSystem->ClosePipe(p);
  std::sort(out.begin(), out.end(), [](const TString& a, const TString& b) {
    auto inten = [](const TString& s) {
      Ssiz_t i = s.Last('p');
      return (i == kNPOS) ? 0.0 : TString(s(i + 1, s.Length() - i - 1)).Atof();
    };
    return inten(a) < inten(b);
  });
  return out;
}

} // namespace

void AnaBeamFluct(const char* pattern = "sim_root/2026-11-06/lumi_nh3_p*",
                  const char* measured = "lumi_data/lumi.root")
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(1);

  std::vector<TString> dirs = Expand(pattern);
  if (dirs.empty()) { printf("no runs match %s\n", pattern); return; }

  const int kColour[8] = {kBlue+1, kRed+1, kGreen+2, kMagenta+1,
                          kOrange+7, kCyan+2, kGray+2, kBlack};

  std::vector<Run> runs;
  for (size_t i = 0; i < dirs.size(); ++i) {
    TString f = dirs[i] + "/lumi.root";
    if (gSystem->AccessPathName(f)) continue;
    TFile* fh = TFile::Open(f);
    if (!fh || fh->IsZombie()) continue;
    TTree* t = (TTree*)fh->Get("lumi");
    if (!t) { fh->Close(); continue; }

    double np = 0;
    t->SetBranchAddress("n_proton", &np);
    std::vector<double> v;
    v.reserve(t->GetEntries());
    for (Long64_t e = 0; e < t->GetEntries(); ++e) { t->GetEntry(e); v.push_back(np); }
    fh->Close();
    if (v.size() < 50) continue;

    Run r;
    r.path    = dirs[i];
    r.buckets = (long long)v.size();
    r.mean    = TMath::Mean(v.begin(), v.end());
    r.rms     = TMath::RMS(v.begin(), v.end());
    TString base = dirs[i](dirs[i].Last('/') + 1, dirs[i].Length());
    r.label = TString::Format("%.0f p/bucket", r.mean);

    // Raw, framed on the Poisson width so every intensity is drawn the same
    // way: +/-5 sqrt(mu) about the mean.
    const double w = 5.0 * TMath::Sqrt(r.mean);
    r.hRaw = new TH1D(TString::Format("raw%zu", i), "", 60, r.mean - w, r.mean + w);
    r.hStd = new TH1D(TString::Format("std%zu", i), "", 60, -5, 5);
    for (double x : v) {
      r.hRaw->Fill(x);
      if (r.rms > 0) r.hStd->Fill((x - r.mean) / r.rms);
    }
    r.hRaw->Scale(1.0 / r.hRaw->Integral("width"));
    r.hStd->Scale(1.0 / r.hStd->Integral("width"));
    r.hRaw->SetLineColor(kColour[i % 8]);  r.hRaw->SetLineWidth(2);
    r.hStd->SetLineColor(kColour[i % 8]);  r.hStd->SetLineWidth(2);
    runs.push_back(r);
  }
  if (runs.empty()) { printf("no usable runs in %s\n", pattern); return; }

  // ---- the numbers, printed first -------------------------------------
  printf("\n  Simulated beam: one event = one RF bucket, Poisson about the mean\n");
  printf("  %12s %9s %9s %9s %9s %11s %12s\n",
         "mean p/bkt", "buckets", "RMS", "RMS/mean", "1/sqrt(mu)",
         "spill POT", "spill RMS/mean");
  for (const Run& r : runs) {
    const double spillPot = r.mean * kBucketsPerSpill;
    // Buckets are independent draws, so a spill's total is Poisson with
    // mean mu*N: its fractional width is 1/sqrt(mu*N).
    const double spillFrac = 1.0 / TMath::Sqrt(r.mean * kBucketsPerSpill);
    printf("  %12.0f %9lld %9.1f %9.4f %9.4f  %10.3g %12.2e\n",
           r.mean, r.buckets, r.rms, r.rms / r.mean,
           1.0 / TMath::Sqrt(r.mean), spillPot, spillFrac);
  }

  // ---- measured spill-to-spill, for contrast ---------------------------
  double g2mean = 0, g2rms = 0; long long g2n = 0;
  TH1D* hG2 = nullptr;
  if (!gSystem->AccessPathName(measured)) {
    TFile* fm = TFile::Open(measured);
    TTree* tm = fm ? (TTree*)fm->Get("lumi") : nullptr;
    if (tm) {
      tm->Draw("G2SEM", "G2SEM>1e10", "goff");
      Long64_t n = tm->GetSelectedRows();
      double* g = tm->GetVal(0);
      std::vector<double> v(g, g + n);
      g2n = n; g2mean = TMath::Mean(v.begin(), v.end());
      g2rms = TMath::RMS(v.begin(), v.end());
      hG2 = new TH1D("hG2", "", 60, 0, g2mean * 2.5);
      for (double x : v) hG2->Fill(x);
      hG2->SetLineColor(kBlack); hG2->SetLineWidth(2);
      hG2->SetFillColorAlpha(kGray + 1, 0.35);
    }
    if (fm) { hG2 = hG2 ? (TH1D*)hG2->Clone("hG2c") : nullptr; fm->Close(); }
  }
  if (g2n) {
    printf("\n  Measured beam: one entry = one spill (G2SEM > 1e10)\n");
    printf("  %12s %9s %12s %9s\n", "mean POT", "spills", "RMS", "RMS/mean");
    printf("  %12.3g %9lld %12.3g %9.4f\n", g2mean, g2n, g2rms, g2rms / g2mean);
    printf("\n  Ratio of measured spill spread to simulated spill spread: %.3g\n",
           (g2rms / g2mean) / (1.0 / TMath::Sqrt(runs.back().mean * kBucketsPerSpill)));
  }
  printf("\n");

  // ---- the figure -------------------------------------------------------
  TCanvas c("c", "beam fluctuation", 1500, 480);
  c.Divide(3, 1);

  c.cd(1);
  gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
  double ymax = 0;
  for (const Run& r : runs) ymax = std::max(ymax, r.hRaw->GetMaximum());
  bool first = true;
  TLegend lg(0.58, 0.62, 0.93, 0.90);
  lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.035);
  for (Run& r : runs) {
    r.hRaw->SetTitle("Protons per RF bucket, simulated;protons in the bucket;probability density");
    r.hRaw->GetYaxis()->SetRangeUser(0, ymax * 1.35);
    r.hRaw->GetXaxis()->SetTitleSize(0.045);
    r.hRaw->GetYaxis()->SetTitleSize(0.045);
    r.hRaw->GetYaxis()->SetTitleOffset(1.5);
    r.hRaw->Draw(first ? "hist" : "hist same");
    lg.AddEntry(r.hRaw, r.label, "l");
    first = false;
  }
  lg.Draw();

  c.cd(2);
  gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
  ymax = 0;
  for (const Run& r : runs) ymax = std::max(ymax, r.hStd->GetMaximum());
  first = true;
  for (Run& r : runs) {
    r.hStd->SetTitle("Same, standardised;(n - #mu) / #sigma;probability density");
    r.hStd->GetYaxis()->SetRangeUser(0, ymax * 1.45);
    r.hStd->GetXaxis()->SetTitleSize(0.045);
    r.hStd->GetYaxis()->SetTitleSize(0.045);
    r.hStd->GetYaxis()->SetTitleOffset(1.5);
    r.hStd->Draw(first ? "hist" : "hist same");
    first = false;
  }
  TF1 gaus("gaus1", "1.0/TMath::Sqrt(2*TMath::Pi())*TMath::Exp(-0.5*x*x)", -5, 5);
  gaus.SetLineColor(kBlack); gaus.SetLineStyle(2); gaus.SetLineWidth(2);
  gaus.Draw("same");
  TLegend lg2(0.60, 0.76, 0.93, 0.88);
  lg2.SetBorderSize(0); lg2.SetFillStyle(0); lg2.SetTextSize(0.038);
  lg2.AddEntry(&gaus, "unit Gaussian", "l");
  lg2.Draw();

  c.cd(3);
  gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
  TLatex tx; tx.SetNDC(); tx.SetTextSize(0.042);
  if (hG2) {
    hG2->SetTitle("Protons per spill, measured;G2SEM (protons on target);spills");
    hG2->GetXaxis()->SetTitleSize(0.045);
    hG2->GetYaxis()->SetTitleSize(0.045);
    hG2->GetYaxis()->SetTitleOffset(1.5);
    hG2->Draw("hist");
    tx.DrawLatex(0.50, 0.84, TString::Format("RMS/mean = %.2f", g2rms / g2mean));
    tx.SetTextSize(0.034);
    tx.DrawLatex(0.50, 0.78, TString::Format("%lld spills", g2n));
    tx.DrawLatex(0.50, 0.72, "simulated spill:");
    tx.DrawLatex(0.50, 0.66, TString::Format("RMS/mean = %.0e",
                 1.0 / TMath::Sqrt(runs.back().mean * kBucketsPerSpill)));
  } else {
    tx.DrawLatex(0.12, 0.50, "measured G2SEM not found");
  }

  TString dir = PlotDirForCompare("beam_fluctuation", (dirs[0] + "/lumi.root").Data());
  PlotInputsReset(dir, "Simulated bucket population vs measured spill-to-spill spread");
  for (const Run& r : runs)
    PlotInput(dir, TString::Format("%s  buckets=%lld  mean=%.0f  RMS=%.1f",
                                   r.path.Data(), r.buckets, r.mean, r.rms).Data());
  if (g2n) PlotInput(dir, TString::Format("%s  spills=%lld  G2SEM mean=%.3g  RMS=%.3g",
                                          measured, g2n, g2mean, g2rms).Data());
  PlotInput(dir, TString::Format("buckets per 4.4 s spill = %.4e", kBucketsPerSpill).Data());

  c.SaveAs(dir + "/beam_fluctuation.png");
  printf("  wrote %s/beam_fluctuation.png\n\n", dir.Data());
}
