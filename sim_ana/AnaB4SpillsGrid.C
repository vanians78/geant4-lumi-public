// AnaB4SpillsGrid.C - the B4-per-spill plot of AnaB4Spills.C, one panel per
// run class, on one common pair of axes.
//
//   root -l -b -q 'sim_ana/AnaB4SpillsGrid.C'
//
// Run from the repository root.
//
// COMMON AXES, DELIBERATELY.  Each class ran over its own stretch of spills,
// so a per-panel x range would hide when each class was taken and make the
// floors look alike when they are not.  Every panel here spans the whole run,
// so a panel that is empty on the left is a class that had not started yet.
//
// Classes -1 and -2 are in the file but are not one of the four target
// configurations; they are kept because most of the noise floor is in them.

#include "PlotDir.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TStyle.h"
#include <vector>

void AnaB4SpillsGrid(double potCut = 1e11, double loudCut = 1e5)
{
  TFile* f = TFile::Open("lumi_data/lumi.root", "READ");
  TTree* t = f && !f->IsZombie() ? (TTree*)f->Get("lumi") : nullptr;
  if (!t) { printf("\n  cannot read lumi_data/lumi.root\n\n"); return; }
  Int_t rc, b[4], sid; Double_t g2;
  t->SetBranchAddress("Run_Class", &rc); t->SetBranchAddress("G2SEM", &g2);
  t->SetBranchAddress("SpillID", &sid);
  t->SetBranchAddress("B1",&b[0]); t->SetBranchAddress("B2",&b[1]);
  t->SetBranchAddress("B3",&b[2]); t->SetBranchAddress("B4",&b[3]);

  const int   cls[6]  = { 1, 2, 3, 4, -1, -2 };
  const char* name[6] = { "class 1  -  NH_{3}",
                          "class 2  -  empty cell, LHe in the cup",
                          "class 3  -  no cell, nose all LHe",
                          "class 4  -  ND_{3}",
                          "class -1  -  not a target configuration",
                          "class -2  -  not a target configuration" };
  TGraph *gn[6], *gl[6], *gq[6];
  long nn[6] = {0}, nl[6] = {0}, nq[6] = {0};
  for (int k = 0; k < 6; ++k)
    { gn[k] = new TGraph(); gl[k] = new TGraph(); gq[k] = new TGraph(); }

  double lo = 1e18, hi = -1e18;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (sid < lo) lo = sid;
    if (sid > hi) hi = sid;
  }
  const double pad = 0.02*(hi - lo) + 1;
  lo -= pad; hi += pad;

  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    int k = -1; for (int j = 0; j < 6; ++j) if (rc == cls[j]) k = j;
    if (k < 0) continue;
    if (g2 < potCut) {
      if      (b[3] > loudCut) gl[k]->SetPoint(nl[k]++, sid, b[3]);
      else if (b[3] > 0)       gq[k]->SetPoint(nq[k]++, sid, b[3]);
    } else if (b[3] > 0)       gn[k]->SetPoint(nn[k]++, sid, b[3]);
  }
  f->Close();

  printf("\n  %-10s %8s %8s %8s\n", "class", "beam", "loud", "floor");
  for (int k = 0; k < 6; ++k)
    printf("  %-10d %8ld %8ld %8ld\n", cls[k], nn[k], nl[k], nq[k]);

  const TString out = PlotDirForCompare("b4_spills_by_class");
  PlotInputsReset(out, "B4 counts per spill, one panel per run class");
  PlotInput(out, Form("POT cut   G2SEM < %.3g is near-empty", potCut));
  PlotInput(out, Form("loud cut  B4 > %.3g", loudCut));
  PlotInput(out, Form("SpillID   %.0f - %.0f, the same on every panel", lo, hi));
  for (int k = 0; k < 6; ++k)
    PlotInput(out, Form("class %-3d  beam %-6ld loud %-4ld floor %ld",
                        cls[k], nn[k], nl[k], nq[k]));

  gStyle->SetOptStat(0);
  TCanvas* c = new TCanvas("b4g", "b4 by class", 1600, 980);
  c->Divide(2, 3, 0.001, 0.001);
  for (int k = 0; k < 6; ++k) {
    TPad* p = (TPad*)c->cd(k+1);
    p->SetLogy(); p->SetLeftMargin(0.105); p->SetRightMargin(0.02);
    p->SetTopMargin(0.115); p->SetBottomMargin(0.135);
    TH1F* fr = p->DrawFrame(lo, 0.5, hi, 5e6);
    fr->SetXTitle("Spill ID"); fr->SetYTitle("B4 counts in this spill");
    fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055);
    fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045);
    fr->GetYaxis()->SetTitleOffset(0.95);
    fr->GetXaxis()->SetTitleOffset(1.05);
    fr->GetXaxis()->SetNoExponent(); fr->GetXaxis()->SetMaxDigits(9);

    gn[k]->SetMarkerStyle(20); gn[k]->SetMarkerSize(0.30);
    gn[k]->SetMarkerColor(kGray+1);
    gq[k]->SetMarkerStyle(20); gq[k]->SetMarkerSize(0.55);
    gq[k]->SetMarkerColor(kAzure+2);
    gl[k]->SetMarkerStyle(20); gl[k]->SetMarkerSize(0.95);
    gl[k]->SetMarkerColor(kRed+1);
    if (nn[k]) gn[k]->Draw("P same");
    if (nq[k]) gq[k]->Draw("P same");
    if (nl[k]) gl[k]->Draw("P same");

    TLatex th; th.SetTextSize(0.058); th.SetTextAlign(11);
    th.DrawLatexNDC(0.105, 0.905, name[k]);
    TLatex ts; ts.SetTextSize(0.044); ts.SetTextAlign(31);
    ts.SetTextColor(kGray+3);
    ts.DrawLatexNDC(0.98, 0.905,
      Form("#color[2]{loud %ld}   #color[860]{floor %ld}", nl[k], nq[k]));
  }

  // One legend for all six.  It goes in the class-4 panel: that class ran for
  // two thousand spills at the very end, so nine tenths of its frame is empty
  // and the legend covers nothing.
  c->cd(4);
  TLegend* lg = new TLegend(0.12, 0.42, 0.88, 0.70);
  lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.043);
  lg->AddEntry(gn[0], "ordinary beam, G2SEM #geq 10^{11}", "p");
  lg->AddEntry(gl[0], "G2SEM < 10^{11}, B4 > 10^{5}  -- broken POT readout", "p");
  lg->AddEntry(gq[0], "G2SEM < 10^{11}, B4 #leq 10^{5}  -- the noise floor", "p");
  lg->Draw();

  c->SaveAs(out + "/b4_spills_by_class.png");
  printf("\n  plot   -> %s/b4_spills_by_class.png\n", out.Data());
  printf("  inputs -> %s/inputs.txt\n\n", out.Data());
}
