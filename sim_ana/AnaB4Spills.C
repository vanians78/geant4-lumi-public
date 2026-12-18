// AnaB4Spills.C - B4 counts per spill against SpillID, on a log axis, with the
// near-empty spills separated from ordinary beam.
//
//   root -l -b -q 'sim_ana/AnaB4Spills.C'            // run class 3
//   root -l -b -q 'sim_ana/AnaB4Spills.C(0)'         // every class
//   root -l -b -q 'sim_ana/AnaB4Spills.C(1, 1916000, 1926000)'
//
// Run from the repository root.
//
// The point of the log axis.  On a linear axis only the spills with ~10^5-10^6
// counts are visible, and those look like a counter firing without beam.  They
// are not: they carry a full spill's worth of counts, with normal counter
// ratios, and their G2SEM readings repeat exactly -- a broken POT readout, not
// noise.  The real noise floor sits two decades lower, at tens to hundreds of
// counts, and a linear axis hides it completely.
//
// RUN CLASS.  The default is 3 (no cell, nose all LHe).  Pass 0 for every
// class.  Which class is on the plot matters: the three populations are not
// present in equal measure in all of them.
//
// SPILL WINDOW.  sidLo = sidHi = 0 takes the window from the spills that pass
// the class cut, rather than a hardcoded range that may not cover them.

#include "PlotDir.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TStyle.h"

void AnaB4Spills(int runClass = 3, double sidLo = 0, double sidHi = 0,
                 double potCut = 1e11, double loudCut = 1e5)
{
  TFile* f = TFile::Open("lumi_data/lumi.root", "READ");
  TTree* t = f && !f->IsZombie() ? (TTree*)f->Get("lumi") : nullptr;
  if (!t) { printf("\n  cannot read lumi_data/lumi.root\n\n"); return; }
  Int_t rc, b[4], sid; Double_t g2;
  t->SetBranchAddress("Run_Class", &rc); t->SetBranchAddress("G2SEM", &g2);
  t->SetBranchAddress("SpillID", &sid);
  t->SetBranchAddress("B1",&b[0]); t->SetBranchAddress("B2",&b[1]);
  t->SetBranchAddress("B3",&b[2]); t->SetBranchAddress("B4",&b[3]);

  // window from the data when none was given
  if (sidLo <= 0 && sidHi <= 0) {
    double lo = 1e18, hi = -1e18;
    for (Long64_t i = 0; i < t->GetEntries(); ++i) {
      t->GetEntry(i);
      if (runClass && rc != runClass) continue;
      if (sid < lo) lo = sid;
      if (sid > hi) hi = sid;
    }
    if (hi < lo) { printf("\n  no spills for run class %d\n\n", runClass);
                   f->Close(); return; }
    const double pad = 0.02*(hi - lo) + 1;
    sidLo = lo - pad; sidHi = hi + pad;
  }

  TGraph* gn = new TGraph();   // ordinary beam
  TGraph* gl = new TGraph();   // loud, little recorded POT
  TGraph* gq = new TGraph();   // quiet: the actual noise floor
  long nn = 0, nl = 0, nq = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (runClass && rc != runClass) continue;
    if (sid < sidLo || sid > sidHi) continue;
    if (g2 < potCut) {
      if      (b[3] >  loudCut) gl->SetPoint(nl++, sid, b[3]);
      else if (b[3] >  0)       gq->SetPoint(nq++, sid, b[3]);
    } else if (b[3] > 0)        gn->SetPoint(nn++, sid, b[3]);
  }
  f->Close();

  const char* cls = runClass ? Form("run class %d", runClass) : "all run classes";
  printf("\n  %s, SpillID %.0f-%.0f\n", cls, sidLo, sidHi);
  printf("    %5ld  G2SEM < %.0g, B4 > %.0g   broken POT readout\n",
         nl, potCut, loudCut);
  printf("    %5ld  G2SEM < %.0g, B4 <= %.0g  the actual noise floor\n",
         nq, potCut, loudCut);
  printf("    %5ld  G2SEM >= %.0g              ordinary beam\n", nn, potCut);
  if (!nq) printf("\n    no noise-floor spills at all in this selection.\n");

  const TString tag = runClass ? Form("b4_spills_class%d", runClass)
                               : "b4_spills_allclass";
  const TString out = PlotDirForCompare(tag);
  PlotInputsReset(out, "B4 counts per spill against SpillID, log axis");
  PlotInput(out, Form("run class  %s", cls));
  PlotInput(out, Form("SpillID    %.0f - %.0f", sidLo, sidHi));
  PlotInput(out, Form("POT cut    G2SEM < %.3g is near-empty", potCut));
  PlotInput(out, Form("loud cut   B4 > %.3g", loudCut));
  PlotInput(out, Form("counts     %ld loud, %ld quiet, %ld ordinary beam",
                      nl, nq, nn));

  gStyle->SetOptStat(0);
  TCanvas* c = new TCanvas("b4s", "b4", 1100, 720);
  gPad->SetLogy(); gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.12);
  gPad->SetTopMargin(0.12); gPad->SetRightMargin(0.055);
  TH1F* fr = c->DrawFrame(sidLo, 0.5, sidHi, 5e6);
  fr->SetXTitle("Spill ID"); fr->SetYTitle("B4 counts in this spill");
  fr->GetXaxis()->SetTitleSize(0.040); fr->GetYaxis()->SetTitleSize(0.040);
  fr->GetYaxis()->SetTitleOffset(1.35);
  fr->GetXaxis()->SetNoExponent(); fr->GetXaxis()->SetMaxDigits(9);

  gn->SetMarkerStyle(20); gn->SetMarkerSize(0.35); gn->SetMarkerColor(kGray+1);
  gl->SetMarkerStyle(20); gl->SetMarkerSize(1.3);  gl->SetMarkerColor(kRed+1);
  gq->SetMarkerStyle(20); gq->SetMarkerSize(0.8);  gq->SetMarkerColor(kAzure+2);
  if (nn) gn->Draw("P same");
  if (nq) gq->Draw("P same");
  if (nl) gl->Draw("P same");

  // Below the data, not on top of it: with no noise floor the middle of the
  // frame is empty, and that emptiness is the result.
  TLegend* lg = new TLegend(0.14, 0.30, 0.80, 0.50);
  lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.029);
  lg->AddEntry(gn, Form("ordinary beam, G2SEM #geq 10^{11}   (%ld)", nn), "p");
  lg->AddEntry(gl, Form("G2SEM < 10^{11}, B4 > 10^{5}   (%ld)  -- broken POT"
                        " readout", nl), "p");
  lg->AddEntry(gq, Form("G2SEM < 10^{11}, B4 #leq 10^{5}   (%ld)  -- the actual"
                        " noise floor", nq), "p");
  lg->Draw();

  TLatex th; th.SetTextSize(0.038); th.SetTextAlign(11);
  th.DrawLatexNDC(0.12, 0.935, "B4 counts per spill, on a log axis");
  TLatex ts; ts.SetTextSize(0.027); ts.SetTextAlign(11); ts.SetTextColor(kGray+3);
  ts.DrawLatexNDC(0.12, 0.902, Form("%s", cls));

  c->SaveAs(out + "/" + tag + ".png");
  printf("\n  plot   -> %s/%s.png\n", out.Data(), tag.Data());
  printf("  inputs -> %s/inputs.txt\n\n", out.Data());
}
