// AnaThresholdScan.C - is there one discriminator threshold that brings the
// simulation onto the data for every counter and every target?
//
//   root -l -b -q 'sim_ana/AnaThresholdScan.C'
//   root -l -b -q 'sim_ana/AnaThresholdScan.C("sim_root/2026-11-06", 0.1e12)'
//
// Run from the repository root.
//
// The measured scaler has a fixed hardware threshold and no knob here.  The
// simulation stores the energy summed over each bucket, so its threshold is
// applied offline and can be scanned -- that is the free parameter being
// tested.  For each class the intensity with the most measured spills is
// used, and the measured rate is the mean over spills of counts/G2SEM within
// +-halfWin, as asked for.
//
// A common threshold exists only if every counter crosses sim/measured = 1 at
// about the same place.  The crossings are printed at the end so that is a
// number rather than an impression.

#include "PlotDir.h"
#include "RunInfo.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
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
const int   kCls[4]  = {1, 2, 3, 4};
const char* kCfg[4]  = {"nh3", "empty_cell_lhe", "no_cell", "nd3"};
const char* kName[4] = {"NH_{3}", "empty cell", "no cell", "ND_{3}"};
const int   kCol[4]  = {kRed+1, kBlue+1, kGreen+3, kMagenta+2};
const int   kP[7]    = {214, 2136, 4273, 6409, 6836, 8973, 13245};
}

void AnaThresholdScan(const char* group = "sim_root/2026-11-06",
                      double halfWin = 0.1e12)
{
  TFile* fm = TFile::Open("lumi_data/lumi.root", "READ");
  TTree* tm = fm && !fm->IsZombie() ? (TTree*)fm->Get("lumi") : nullptr;
  if (!tm) { printf("\n  cannot read lumi_data/lumi.root\n\n"); return; }
  Int_t rc, b[4]; Double_t g2;
  tm->SetBranchAddress("Run_Class", &rc); tm->SetBranchAddress("G2SEM", &g2);
  tm->SetBranchAddress("B1",&b[0]); tm->SetBranchAddress("B2",&b[1]);
  tm->SetBranchAddress("B3",&b[2]); tm->SetBranchAddress("B4",&b[3]);

  const double TH[] = {0,0.02,0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.7,1.0,1.5,2.0,3.0};
  const int NT = sizeof(TH)/sizeof(TH[0]);

  const TString out = PlotDirForCompare("threshold_scan",
                        TString::Format("%s/x/x.root", group).Data());
  PlotInputsReset(out, "sim/measured against offline threshold");
  PlotInput(out, TString::Format("group   %s", group).Data());
  PlotInput(out, TString::Format("window  measured POT +- %.3g", halfWin).Data());
  PlotInput(out, "");

  gStyle->SetOptStat(0);
  TCanvas* c1 = new TCanvas("ts", "threshold scan", 1400, 1000);
  c1->Divide(2,2);
  double cross[4][4];                       // [class][counter], -1 if none

  for (int ic = 0; ic < 4; ++ic) {
    // the intensity with the most measured spills for this class
    long best = 0; int bi = -1; double bpot = 0;
    for (int i = 0; i < 7; ++i) {
      RunInfo ri = ReadRunInfo(ResolveRun(
        TString::Format("%s/lumi_%%s_p%d/lumi.root", group, kP[i]).Data(),
        kCfg[ic]).Data());
      if (!ri.ok) continue;
      long n = 0;
      for (Long64_t k = 0; k < tm->GetEntries(); ++k) {
        tm->GetEntry(k);
        if (rc != kCls[ic] || g2 < 1e10) continue;
        if (std::fabs(g2 - ri.beamPot) <= halfWin) ++n;
      }
      if (n > best) { best = n; bi = i; bpot = ri.beamPot; }
    }
    for (int p = 0; p < 4; ++p) cross[ic][p] = -1;
    if (bi < 0 || best < 20) {
      printf("\n  class %d (%s): no intensity with enough measured spills\n",
             kCls[ic], kCfg[ic]);
      continue;
    }

    // measured: mean over spills of counts/G2SEM
    double m[4] = {0,0,0,0}; long nsp = 0;
    for (Long64_t k = 0; k < tm->GetEntries(); ++k) {
      tm->GetEntry(k);
      if (rc != kCls[ic] || g2 < 1e10) continue;
      if (std::fabs(g2 - bpot) > halfWin) continue;
      ++nsp; for (int p = 0; p < 4; ++p) m[p] += b[p]/g2;
    }
    for (int p = 0; p < 4; ++p) m[p] /= nsp;

    // simulated: counts above each threshold
    const TString sp = ResolveRun(
      TString::Format("%s/lumi_%%s_p%d/lumi.root", group, kP[bi]).Data(), kCfg[ic]);
    const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
    TFile* f = TFile::Open(sp, "READ"); gErrorIgnoreLevel = ke;
    TTree* t = (TTree*)f->Get("lumi");
    Int_t np; Float_t ed[4];
    t->SetBranchAddress("n_proton",&np); t->SetBranchAddress("edep",ed);
    std::vector<double> cnt(NT*4, 0); double pot = 0;
    for (Long64_t k = 0; k < t->GetEntries(); ++k) {
      t->GetEntry(k); pot += np;
      for (int p = 0; p < 4; ++p)
        for (int j = 0; j < NT; ++j) if (ed[p] > TH[j]) cnt[j*4+p] += 1;
    }
    f->Close();

    printf("\n  === Run_Class %d  (%s)  at %.3g POT/spill, %ld measured spills ===\n",
           kCls[ic], kCfg[ic], bpot, nsp);
    printf("  sim / measured\n  %8s %8s %8s %8s %8s\n","thr MeV","B1","B2","B3","B4");
    for (int j = 0; j < NT; ++j) {
      printf("  %8.2f", TH[j]);
      for (int p = 0; p < 4; ++p) printf(" %8.2f", (cnt[j*4+p]/pot)/m[p]);
      bool all = true;
      for (int p = 1; p < 4; ++p) {
        const double x = (cnt[j*4+p]/pot)/m[p];
        if (x < 0.8 || x > 1.25) all = false;
      }
      if (all) printf("   <== B2,B3,B4 within 20%%");
      printf("\n");
    }
    // where each counter crosses unity, by interpolation
    for (int p = 0; p < 4; ++p) {
      double prev = (cnt[0*4+p]/pot)/m[p];
      for (int j = 1; j < NT; ++j) {
        const double r = (cnt[j*4+p]/pot)/m[p];
        if (prev >= 1.0 && r < 1.0) {
          cross[ic][p] = TH[j-1] + (TH[j]-TH[j-1])*(prev-1.0)/(prev-r);
          break;
        }
        prev = r;
      }
    }

    // --- plot ---
    c1->cd(ic+1);
    gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13);
    gPad->SetTopMargin(0.11); gPad->SetRightMargin(0.04);
    TH1F* fr = gPad->DrawFrame(0.0, 0.08, 3.1, 60.0);
    fr->SetXTitle("offline threshold applied to the simulation  (MeV)");
    fr->SetYTitle("simulation / measured");
    fr->GetXaxis()->SetTitleSize(0.040); fr->GetYaxis()->SetTitleSize(0.040);
    TLine* one = new TLine(0.0, 1.0, 3.1, 1.0);
    one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();
    TLegend* lg = new TLegend(0.60,0.60,0.94,0.86);
    lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.034);
    for (int p = 0; p < 4; ++p) {
      TGraph* g = new TGraph();
      for (int j = 0; j < NT; ++j) {
        const double y = (cnt[j*4+p]/pot)/m[p];
        if (y > 0) g->SetPoint(g->GetN(), TH[j], y);
      }
      g->SetLineColor(kCol[p]); g->SetLineWidth(3);
      g->SetMarkerColor(kCol[p]); g->SetMarkerStyle(20); g->SetMarkerSize(1.0);
      g->Draw("PL same");
      lg->AddEntry(g, cross[ic][p] > 0 ? Form("B%d  crosses %.2f MeV", p+1, cross[ic][p])
                                       : Form("B%d  never crosses", p+1), "pl");
    }
    lg->Draw();
    TLatex th; th.SetTextSize(0.044); th.SetTextAlign(11);
    th.DrawLatexNDC(0.13, 0.935, Form("Run_Class %d   %s", kCls[ic], kName[ic]));
    TLatex ts; ts.SetTextSize(0.029); ts.SetTextAlign(11); ts.SetTextColor(kGray+3);
    ts.DrawLatexNDC(0.13, 0.900,
      Form("%.3g POT/spill,  %ld spills,  sim %s", bpot, nsp, kCfg[ic]));
  }

  printf("\n  ================ where sim/measured crosses 1 ================\n");
  printf("  %-18s %8s %8s %8s %8s\n", "class", "B1", "B2", "B3", "B4");
  for (int ic = 0; ic < 4; ++ic) {
    printf("  %-18s", Form("%d %s", kCls[ic], kCfg[ic]));
    for (int p = 0; p < 4; ++p) {
      if (cross[ic][p] > 0) printf(" %8.2f", cross[ic][p]);
      else                  printf(" %8s", "-");
    }
    printf("\n");
    PlotInput(out, TString::Format("class %d  crossings %.3f %.3f %.3f %.3f",
      kCls[ic], cross[ic][0], cross[ic][1], cross[ic][2], cross[ic][3]).Data());
  }
  printf("\n  A single discriminator setting exists only if B2, B3 and B4\n");
  printf("  cross at about the same threshold, in every class.\n");
  c1->SaveAs(out + "/threshold_scan.png");
  printf("\n  plot -> %s/threshold_scan.png\n\n", out.Data());
  fm->Close();
}
