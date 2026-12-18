// AnaEmptySpills.C - counter counts against G2SEM for spills with almost no
// recorded beam, with the normal-beam expectation drawn through them.
//
//   root -l -b -q 'sim_ana/AnaEmptySpills.C'
//   root -l -b -q 'sim_ana/AnaEmptySpills.C(1e10)'
//
// Run from the repository root.
//
// Three populations are distinguishable here, and the expectation line is
// what separates them:
//
//   on the line     the counts are what that G2SEM would give at the normal
//                   rate, so the spill is ordinary beam
//   far above it    many counts with little or no recorded POT.  Either the
//                   counters fired without beam, or the beam was there and
//                   G2SEM did not record it.  The counter RATIOS decide:
//                   real beam keeps B3/B2 and B4/B2 at their usual values,
//                   noise has no reason to
//   at the floor    tens to hundreds of counts regardless of G2SEM -- this
//                   is the electrical noise, and it is small
//
// The reference rate is taken from spills at 4-6e11, where the POT reading is
// reliable and there are thousands of them.
//
// RUN CLASS.  Both the near-empty spills and the reference band are taken
// from the SAME class, because the counting rate per proton is a property of
// what was in the cell: a class-1 rate applied to class-3 spills would move
// every point off the line for a reason that has nothing to do with noise.
// runClass = 0 means every class, as the first version of this macro did.

#include "PlotDir.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TStyle.h"
#include <vector>
#include <cmath>

void AnaEmptySpills(double cut = 1e10, int runClass = 3)
{
  TFile* f = TFile::Open("lumi_data/lumi.root", "READ");
  TTree* t = f && !f->IsZombie() ? (TTree*)f->Get("lumi") : nullptr;
  if (!t) { printf("\n  cannot read lumi_data/lumi.root\n\n"); return; }
  Int_t rc, b[4], sid; Double_t g2;
  t->SetBranchAddress("Run_Class", &rc); t->SetBranchAddress("G2SEM", &g2);
  t->SetBranchAddress("SpillID", &sid);
  t->SetBranchAddress("B1",&b[0]); t->SetBranchAddress("B2",&b[1]);
  t->SetBranchAddress("B3",&b[2]); t->SetBranchAddress("B4",&b[3]);

  // normal-beam rate per proton, from a band where G2SEM is trustworthy
  double sref[4] = {0,0,0,0}, pref = 0; long nref = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (runClass && rc != runClass) continue;
    if (g2 < 4e11 || g2 > 6e11) continue;
    ++nref; pref += g2; for (int p = 0; p < 4; ++p) sref[p] += b[p];
  }
  if (!nref || pref <= 0) {
    printf("\n  no reference spills at 4-6e11 for run class %d\n\n", runClass);
    f->Close(); return;
  }
  double rate[4]; for (int p = 0; p < 4; ++p) rate[p] = sref[p]/pref;
  printf("\n  run class %s\n", runClass ? Form("%d only", runClass) : "ALL");
  printf("  reference rate from %ld spills at 4-6e11 POT:\n", nref);
  for (int p = 0; p < 4; ++p) printf("    B%d  %.4e per proton\n", p+1, rate[p]);

  TGraph* g[4]; for (int p = 0; p < 4; ++p) g[p] = new TGraph();
  long n = 0, onLine = 0, above = 0, floorN = 0; double g2max = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (runClass && rc != runClass) continue;
    if (g2 >= cut) continue;
    ++n; if (g2 > g2max) g2max = g2;
    for (int p = 0; p < 4; ++p)
      if (b[p] > 0) g[p]->SetPoint(g[p]->GetN(), g2, b[p]);
    // classify on B2, the best-behaved counter
    const double exp2 = rate[1]*g2;
    if (b[1] > 5000 && (exp2 <= 0 || b[1] > 5.0*exp2)) ++above;
    else if (b[1] <= 5000) ++floorN;
    else ++onLine;
  }
  printf("\n  %ld spills with G2SEM < %.3g\n", n, cut);
  printf("    %ld consistent with beam, %ld far above the line, %ld at the"
         " noise floor\n", onLine, above, floorN);

  const TString tag = runClass ? Form("empty_spills_class%d", runClass)
                               : "empty_spills_allclass";
  const TString out = PlotDirForCompare(tag);
  PlotInputsReset(out, "counter counts vs G2SEM for near-empty spills");
  PlotInput(out, TString::Format("run class  %s",
            runClass ? Form("%d only", runClass) : "ALL").Data());
  PlotInput(out, TString::Format("cut        G2SEM < %.3g", cut).Data());
  PlotInput(out, TString::Format("reference  %ld spills at 4-6e11", nref).Data());
  for (int p = 0; p < 4; ++p)
    PlotInput(out, TString::Format("rate B%d   %.4e per proton", p+1, rate[p]).Data());

  gStyle->SetOptStat(0);
  TCanvas* c1 = new TCanvas("es", "empty spills", 1050, 760);
  gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13);
  gPad->SetRightMargin(0.07); gPad->SetTopMargin(0.12);
  // The cut is an upper bound, not where the spills are.  Class 3 fills only
  // the first tenth of it, so the frame follows the data instead.
  const double xmax = (g2max > 0 ? g2max*1.20 : cut*1.05);
  TH1F* fr = c1->DrawFrame(0.0, 0.5, xmax, 5e7);
  fr->SetXTitle("G2SEM, protons recorded in this spill");
  fr->SetYTitle("counts in this spill");
  fr->GetXaxis()->SetTitleSize(0.040); fr->GetYaxis()->SetTitleSize(0.040);
  fr->GetYaxis()->SetTitleOffset(1.45);

  const int col[4] = {kAzure+2, kRed+1, kGreen+3, kOrange+8};
  const int mk[4]  = {20, 21, 22, 33};
  TLegend* lg = new TLegend(0.16, 0.66, 0.56, 0.86);
  lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.030);
  for (int p = 0; p < 4; ++p) {
    g[p]->SetMarkerStyle(mk[p]); g[p]->SetMarkerSize(0.85);
    g[p]->SetMarkerColor(col[p]);
    if (g[p]->GetN()) g[p]->Draw("P same");
    // what that G2SEM would give at the normal rate
    TF1* ln = new TF1(Form("ln%d",p), Form("%.6e*x", rate[p]), 0, xmax);
    ln->SetLineColor(col[p]); ln->SetLineStyle(2); ln->SetLineWidth(2);
    ln->Draw("same");
    lg->AddEntry(g[p], Form("B%d", p+1), "p");
  }
  lg->Draw();
  TLatex th; th.SetTextSize(0.040); th.SetTextAlign(11);
  th.DrawLatexNDC(0.13, 0.935,
    Form("Counter counts vs recorded beam, G2SEM < %.0g", cut));
  TLatex ts; ts.SetTextSize(0.028); ts.SetTextAlign(11); ts.SetTextColor(kGray+3);
  ts.SetTextSize(0.025);
  ts.DrawLatexNDC(0.13, 0.902,
    Form("%s, %ld spills.  Dashed: expected at the normal rate (%ld spills,"
         " same class, 4-6#times10^{11})",
         runClass ? Form("Run class %d", runClass) : "All run classes",
         n, nref));
  c1->SaveAs(out + "/" + tag + ".png");
  printf("\n  plot -> %s/%s.png\n\n", out.Data(), tag.Data());
  f->Close();
}
