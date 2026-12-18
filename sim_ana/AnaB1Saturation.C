// AnaB1Saturation.C - the B1 saturation, from the measured data alone.
//
//   root -l -b -q 'sim_ana/AnaB1Saturation.C'
//
// Run from the repository root.  This figure needs no simulation and carries
// no caveat: it is the commissioning data saying that one counter does not
// scale with beam while the other three do.  Counts per proton must be flat
// in intensity -- it is a per-proton quantity.  B2, B3 and B4 are flat to
// within 20%.  B1 falls by more than an order of magnitude.

#include "PlotDir.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TStyle.h"
#include <vector>
#include <cmath>
#include <algorithm>

void AnaB1Saturation(int cls = 1)
{
  TFile* f = TFile::Open("lumi_data/lumi.root", "READ");
  TTree* t = f && !f->IsZombie() ? (TTree*)f->Get("lumi") : nullptr;
  if (!t) { printf("\n  cannot read lumi_data/lumi.root\n\n"); return; }
  Int_t rc, b[4]; Double_t g2;
  t->SetBranchAddress("Run_Class", &rc); t->SetBranchAddress("G2SEM", &g2);
  t->SetBranchAddress("B1",&b[0]); t->SetBranchAddress("B2",&b[1]);
  t->SetBranchAddress("B3",&b[2]); t->SetBranchAddress("B4",&b[3]);

  // POT-weighted rate in bins of intensity
  const double W = 0.2e12; const int NB = 12;
  std::vector<double> pot(NB,0), cnt(NB*4,0); std::vector<long> nsp(NB,0);
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    // Below 0.3e12 the POT readout is not trustworthy -- there are spills
    // recording G2SEM = 0 while the scalers count millions -- and including
    // them drags every counter down in the lowest bin.
    if (rc != cls || g2 < 0.3e12) continue;
    const int k = (int)(g2/W); if (k < 0 || k >= NB) continue;
    ++nsp[k]; pot[k] += g2;
    for (int p = 0; p < 4; ++p) cnt[k*4+p] += b[p];
  }
  f->Close();

  const TString out = PlotDirForCompare("b1_saturation");
  PlotInputsReset(out, "measured counts per proton against intensity");
  PlotInput(out, TString::Format("Run_Class %d, lumi_data/lumi.root", cls).Data());
  PlotInput(out, "POT-weighted: sum(counts)/sum(G2SEM) in each bin");
  PlotInput(out, "spills below 0.3e12 excluded: unreliable POT readout");
  PlotInput(out, "");

  printf("\n  Run_Class %d: counts per proton, POT-weighted\n\n", cls);
  printf("  %-14s %7s %11s %11s %11s %11s\n",
         "G2SEM (e12)","spills","B1","B2","B3","B4");
  TGraphErrors* g[4]; for (int p = 0; p < 4; ++p) g[p] = new TGraphErrors();
  double lo = 1e30, hi = -1e30;
  double first[4] = {0,0,0,0};
  for (int k = 0; k < NB; ++k) {
    if (nsp[k] < 20 || pot[k] <= 0) continue;
    printf("  %5.2f - %-6.2f %7ld", k*W/1e12, (k+1)*W/1e12, nsp[k]);
    for (int p = 0; p < 4; ++p) {
      const double r = cnt[k*4+p]/pot[k];
      printf(" %11.4e", r);
      if (r <= 0) continue;
      if (first[p] == 0) first[p] = r;
      const int n = g[p]->GetN();
      g[p]->SetPoint(n, (k+0.5)*W/1e12, r);
      g[p]->SetPointError(n, 0, r/std::sqrt(cnt[k*4+p]));
      lo = std::min(lo, r); hi = std::max(hi, r);
    }
    printf("\n");
    PlotInput(out, TString::Format("%.2f-%.2f e12  %ld spills  %.4e %.4e %.4e %.4e",
      k*W/1e12,(k+1)*W/1e12,nsp[k],cnt[k*4]/pot[k],cnt[k*4+1]/pot[k],
      cnt[k*4+2]/pot[k],cnt[k*4+3]/pot[k]).Data());
  }
  printf("\n  fall from the first bin to the last:\n");
  for (int p = 0; p < 4; ++p) {
    const int n = g[p]->GetN();
    if (n < 2) continue;
    printf("    B%d  %6.2fx\n", p+1, g[p]->GetY()[0]/g[p]->GetY()[n-1]);
  }

  gStyle->SetOptStat(0);
  TCanvas* c1 = new TCanvas("b1", "B1 saturation", 950, 700);
  gPad->SetLogy(); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
  gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.11);
  TH1F* fr = c1->DrawFrame(0.2, lo/2.5, 2.4, hi*4.0);
  fr->SetXTitle("beam intensity   POT per spill  (#times10^{12})");
  fr->SetYTitle("counts per proton on target");
  fr->GetXaxis()->SetTitleSize(0.042);
  fr->GetYaxis()->SetTitleSize(0.042);
  fr->GetYaxis()->SetTitleOffset(1.5);

  const int col[4] = {kRed+1, kBlue+1, kGreen+3, kMagenta+2};
  const int mk[4]  = {20, 21, 22, 33};
  TLegend* lg = new TLegend(0.60, 0.68, 0.94, 0.87);
  lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.034);
  for (int p = 0; p < 4; ++p) {
    g[p]->SetMarkerStyle(mk[p]); g[p]->SetMarkerSize(1.6);
    g[p]->SetMarkerColor(col[p]); g[p]->SetLineColor(col[p]);
    g[p]->SetLineWidth(3);
    if (g[p]->GetN()) g[p]->Draw("PL same");
    const int n = g[p]->GetN();
    lg->AddEntry(g[p], n>1 ? Form("B%d   falls %.1f#times", p+1,
                   g[p]->GetY()[0]/g[p]->GetY()[n-1]) : Form("B%d", p+1), "pl");
  }
  lg->Draw();
  long totsp = 0; for (int k = 0; k < NB; ++k) if (nsp[k] >= 20) totsp += nsp[k];
  TLatex th; th.SetTextSize(0.042); th.SetTextAlign(11);
  th.DrawLatexNDC(0.14, 0.925, "Counting rate per proton vs beam intensity");
  TLatex ts; ts.SetTextSize(0.030); ts.SetTextAlign(11); ts.SetTextColor(kGray+3);
  ts.DrawLatexNDC(0.14, 0.895,
    Form("SpinQuest commissioning data, Run_Class %d, %ld spills", cls, totsp));
  c1->SaveAs(out + "/b1_saturation.png");
  printf("\n  plot -> %s/b1_saturation.png\n\n", out.Data());
}
