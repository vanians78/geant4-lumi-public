// AnaCountsVsPot.C - raw simulated counts against beam intensity, as an xy
// plot: one panel per counter, one line per config.
//
//   root -l -b -q 'sim_ana/AnaCountsVsPot.C'
//   root -l -b -q 'sim_ana/AnaCountsVsPot.C("sim_root/2026-11-06", 0.0)'
//
// Run from the repository root.  Arguments: run group, offline threshold in
// MeV (0 = any deposit counts).
//
// WHY NOT THE BAR GRID.  AnaCountsGrid draws the same numbers, but it puts
// five configs and four counters on one log axis spanning three decades, and
// a 27% change is then about thirty pixels.  Here each counter gets its own
// panel and its own LINEAR y range, so a change of that size is a quarter of
// the panel height.
//
// RAW COUNTS, NOT RATES.  The y axis is counts in the file, with nothing
// divided out.  That is only meaningful because every run in a 2026-11-06
// style production was given the same exposure -- 80 jobs of 1.97e7 protons,
// so 1.57e9 each, varying by under 3%.  The run's actual POT is printed, and
// if those POTs are not all alike then this plot is comparing exposures and
// not rates.  AnaCountsGrid's counts_pot.png is the one to use then.
//
// WHAT TO EXPECT.  Flat.  Counts at fixed exposure should not depend on how
// the protons were packed into buckets.  They do: a count is one bucket over
// threshold, at most one per bucket, so two particles in the same 18.8 ns are
// counted once.  The loss follows (1-exp(-mu))/mu for occupancy 1-exp(-mu),
// which is why it is largest in B1 and absent in B4.

#include "PlotDir.h"
#include "RunInfo.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include <vector>
#include <algorithm>

namespace {
const int kNC = 5;
const char* kCfg[kNC]  = {"nh3","nd3","empty_cell_lhe","no_cell","empty_cell"};
const char* kCfgS[kNC] = {"NH3 (c1)","ND3 (c4)","cell+LHe (-)",
                          "no cell (c3)","empty cell (c2)"};
const int   kCol[kNC]  = {kRed+1, kOrange+7, kGreen+3, kAzure+2, kMagenta+2};
const int   kMk[kNC]   = {20, 21, 22, 23, 33};
}

void AnaCountsVsPot(const char* group = "sim_root/2026-11-06", double thr = 0.0)
{
  const char* ppb[] = {"214","2136","4273","6409","6836","8973","13245"};
  const int np = sizeof(ppb)/sizeof(ppb[0]);

  TGraph* g[kNC][4];
  for (int i = 0; i < kNC; ++i) for (int c = 0; c < 4; ++c) g[i][c] = new TGraph();
  double xlo = 1e30, xhi = -1e30, ylo[4], yhi[4];
  for (int c = 0; c < 4; ++c) { ylo[c] = 1e30; yhi[c] = -1e30; }

  TString firstPath;
  printf("\n  raw counts, threshold %s\n\n",
         thr > 0 ? Form("%.2f MeV", thr) : "NONE");
  printf("  %-16s %10s %12s %10s %10s %10s %10s\n",
         "config","POT/spill","sim POT","B1","B2","B3","B4");
  for (int i = 0; i < kNC; ++i)
    for (int j = 0; j < np; ++j) {
      const TString path = TString::Format("%s/lumi_%s_p%s/lumi.root",
                                           group, kCfg[i], ppb[j]);
      const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
      TFile* f = TFile::Open(path, "READ"); gErrorIgnoreLevel = ke;
      if (!f || f->IsZombie()) { if (f) delete f; continue; }
      TTree* t = (TTree*)f->Get("lumi");
      if (!t) { f->Close(); continue; }
      Int_t npr; Float_t e[4];
      t->SetBranchAddress("n_proton", &npr); t->SetBranchAddress("edep", e);
      double cnt[4] = {0,0,0,0}, pot = 0;
      for (Long64_t k = 0; k < t->GetEntries(); ++k) {
        t->GetEntry(k); pot += npr;
        for (int c = 0; c < 4; ++c) if (e[c] > thr) cnt[c] += 1;
      }
      f->Close();
      RunInfo ri = ReadRunInfo(path.Data());
      const double X = ri.ok ? ri.beamPot : 0;
      if (X <= 0) continue;
      if (firstPath.IsNull()) firstPath = path;
      printf("  %-16s %10.3g %12.4g", kCfg[i], X, pot);
      for (int c = 0; c < 4; ++c) printf(" %10.0f", cnt[c]);
      printf("\n");
      xlo = std::min(xlo, X); xhi = std::max(xhi, X);
      for (int c = 0; c < 4; ++c) {
        g[i][c]->SetPoint(g[i][c]->GetN(), X, cnt[c]);
        ylo[c] = std::min(ylo[c], cnt[c]); yhi[c] = std::max(yhi[c], cnt[c]);
      }
    }
  if (xhi < xlo) { printf("\n  nothing to draw under %s\n\n", group); return; }

  const TString out = PlotDirForCompare("counts_vs_pot", firstPath.Data());
  PlotInputsReset(out, "raw simulated counts against beam intensity");
  PlotInput(out, Form("group      %s", group));
  PlotInput(out, Form("threshold  %s", thr > 0 ? Form("%.2f MeV", thr) : "NONE"));
  PlotInput(out, "y is RAW counts: valid only because every run has the same"
                 " exposure");

  // Relative twin: every config divided by its own lowest-intensity point.
  // Same axes, same lines, but the five configs are stacked on top of each
  // other at 1.0 instead of being spread over a decade, so the SHAPE of each
  // one is compared rather than its size.
  TGraph* gr[kNC][4];
  for (int i = 0; i < kNC; ++i)
    for (int c = 0; c < 4; ++c) {
      gr[i][c] = new TGraph();
      if (!g[i][c]->GetN()) continue;
      double x0, y0; g[i][c]->GetPoint(0, x0, y0);
      if (y0 <= 0) continue;
      for (int k = 0; k < g[i][c]->GetN(); ++k) {
        double x, y; g[i][c]->GetPoint(k, x, y);
        gr[i][c]->SetPoint(k, x, y/y0);
      }
    }

  gStyle->SetOptStat(0);
  for (int pass = 0; pass < 2; ++pass) {
  TCanvas* c1 = new TCanvas(Form("cvp%d",pass), "counts vs pot", 1500, 1000);
  c1->Divide(2, 2, 0.001, 0.001);
  for (int c = 0; c < 4; ++c) {
    TPad* p = (TPad*)c1->cd(c+1);
    p->SetLogx(); p->SetLeftMargin(0.145); p->SetRightMargin(0.03);
    p->SetBottomMargin(0.125); p->SetTopMargin(0.085);
    p->SetGridy();
    // Linear y, from zero: the whole point is that a 27% change should look
    // like 27% of the panel.
    double rlo = 1e30, rhi = -1e30;
    for (int i = 0; i < kNC; ++i)
      for (int k = 0; k < gr[i][c]->GetN(); ++k) {
        double x, y; gr[i][c]->GetPoint(k, x, y);
        rlo = std::min(rlo, y); rhi = std::max(rhi, y);
      }
    if (rhi < rlo) { rlo = 0.9; rhi = 1.1; }
    TH1F* fr = pass
      ? p->DrawFrame(xlo/1.6, rlo - 0.10*(rhi-rlo) - 0.02,
                     xhi*1.6, rhi + 0.30*(rhi-rlo) + 0.02)
      : p->DrawFrame(xlo/1.6, 0.0, xhi*1.6, yhi[c]*1.15);
    fr->SetXTitle("beam-equivalent POT per spill");
    fr->SetYTitle(pass ? "raw counts, relative to lowest intensity"
                       : "raw counts in the file");
    fr->GetXaxis()->SetTitleSize(0.048); fr->GetYaxis()->SetTitleSize(0.048);
    fr->GetXaxis()->SetLabelSize(0.040); fr->GetYaxis()->SetLabelSize(0.040);
    fr->GetYaxis()->SetTitleOffset(1.45);
    for (int i = 0; i < kNC; ++i) {
      TGraph* gg = pass ? gr[i][c] : g[i][c];
      if (!gg->GetN()) continue;
      gg->SetMarkerStyle(kMk[i]); gg->SetMarkerSize(1.3);
      gg->SetMarkerColor(kCol[i]); gg->SetLineColor(kCol[i]);
      gg->SetLineWidth(2);
      gg->Draw("PL same");
    }
    if (pass) {                            // no change is exactly 1.0
      TLine* one = new TLine(xlo/1.6, 1.0, xhi*1.6, 1.0);
      one->SetLineColor(kBlack); one->SetLineStyle(2); one->Draw();
    }
    TLatex th; th.SetTextSize(0.055); th.SetTextAlign(11);
    th.DrawLatexNDC(0.155, 0.93, Form("B%d", c+1));
    if (c == 0) {
      TLegend* lg = new TLegend(0.30, pass ? 0.72 : 0.13,
                                0.96, pass ? 0.92 : 0.40);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.040);
      lg->SetNColumns(2);
      for (int i = 0; i < kNC; ++i)
        if (g[i][c]->GetN()) lg->AddEntry(pass ? gr[i][c] : g[i][c],
                                          kCfgS[i], "pl");
      lg->Draw();
    }
  }
  TString stem = thr > 0 ? Form("counts_vs_pot_thr%03.0f", thr*1000)
                         : "counts_vs_pot";
  if (pass) stem += "_relative";
  c1->SaveAs(out + "/" + stem + ".png");
  printf("\n  plot   -> %s/%s.png\n", out.Data(), stem.Data());
  }
  printf("  inputs -> %s/inputs.txt\n\n", out.Data());
}
