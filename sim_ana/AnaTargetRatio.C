// AnaTargetRatio.C - Bi(NH3) / Bi(ND3) for i = 1..4, simulated and measured,
// against beam intensity, all in one plot.  NO THRESHOLD: every bucket with
// any deposit counts, which is what the discriminator at its -30 mV minimum
// is closest to and removes the threshold as a free parameter entirely.
//
//   root -l -b -q 'sim_ana/AnaTargetRatio.C'
//   root -l -b -q 'sim_ana/AnaTargetRatio.C("sim_root/2026_11_05", 0.1e12)'
//
// Simulated: counts per proton in each run, NH3 over ND3 at the same nominal
// protons per bucket.  Both sides divide by the POT read from their own file,
// so runs short of jobs are handled.
//
// Measured: Run_Class 1 over Run_Class 4, each summed over the spills within
// +-halfWin of that point's beam-equivalent POT, as sum(counts)/sum(G2SEM).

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

// Counts per proton with no threshold, and the POT, from one run.
bool SimRate(const char* path, double rate[4], double cnt[4], double& pot)
{
  const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
  TFile* f = TFile::Open(path, "READ"); gErrorIgnoreLevel = ke;
  if (!f || f->IsZombie()) { if (f) delete f; return false; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { f->Close(); return false; }
  Int_t np; Float_t ed[4];
  t->SetBranchAddress("n_proton", &np); t->SetBranchAddress("edep", ed);
  pot = 0; for (int p = 0; p < 4; ++p) cnt[p] = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i); pot += np;
    for (int p = 0; p < 4; ++p) if (ed[p] > 0.0) cnt[p] += 1;
  }
  f->Close();
  if (pot <= 0) return false;
  for (int p = 0; p < 4; ++p) rate[p] = cnt[p]/pot;
  return true;
}

// Measured counts per proton for one class inside a POT window.
bool MeasRate(TTree* t, int cls, double centre, double half,
              double rate[4], double cnt[4], double& pot, long& nsp)
{
  Int_t rc, b[4]; Double_t g2;
  t->SetBranchAddress("Run_Class", &rc); t->SetBranchAddress("G2SEM", &g2);
  t->SetBranchAddress("B1",&b[0]); t->SetBranchAddress("B2",&b[1]);
  t->SetBranchAddress("B3",&b[2]); t->SetBranchAddress("B4",&b[3]);
  pot = 0; nsp = 0; for (int p = 0; p < 4; ++p) cnt[p] = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (rc != cls || g2 < 1e11) continue;
    if (std::fabs(g2 - centre) > half) continue;
    ++nsp; pot += g2;
    for (int p = 0; p < 4; ++p) cnt[p] += b[p];
  }
  if (nsp == 0 || pot <= 0) return false;
  for (int p = 0; p < 4; ++p) rate[p] = cnt[p]/pot;
  return true;
}

struct Pt {
  double beamPot, ppb;
  double simR[4], simE[4], meaR[4], meaE[4];
  long   meaSp1, meaSp4;
  bool   haveSim, haveMea;
  Pt() : beamPot(0), ppb(0), meaSp1(0), meaSp4(0),
         haveSim(false), haveMea(false) {
    for (int i=0;i<4;++i){ simR[i]=simE[i]=meaR[i]=meaE[i]=0; } }
};

} // namespace


void AnaTargetRatio(const char* group = "sim_root/2026_11_05",
                    double halfWin = 0.1e12)
{
  TFile* fm = TFile::Open("lumi_data/lumi.root", "READ");
  TTree* tm = fm && !fm->IsZombie() ? (TTree*)fm->Get("lumi") : nullptr;
  if (!tm) { printf("\n  cannot read lumi_data/lumi.root\n\n"); return; }

  // Every intensity at which BOTH simulated targets exist.
  std::vector<TString> nh3 =
    GlobDirs(TString::Format("%s/lumi_nh3_p*", group).Data());
  std::vector<Pt> pts; TString firstPath;

  for (size_t i = 0; i < nh3.size(); ++i) {
    RunInfo a = ReadRunInfo((nh3[i] + "/lumi.root").Data());
    if (!a.ok || a.nominalPpb <= 0) continue;
    TString bdir = TString::Format("%s/lumi_nd3_p%ld", group, a.nominalPpb);
    RunInfo b = ReadRunInfo((bdir + "/lumi.root").Data());
    if (!b.ok) continue;                       // no ND3 partner at this point

    double ra[4], rb[4], ca[4], cb[4], pa, pb;
    if (!SimRate((nh3[i] + "/lumi.root").Data(), ra, ca, pa)) continue;
    if (!SimRate((bdir + "/lumi.root").Data(),   rb, cb, pb)) continue;

    Pt q; q.beamPot = a.beamPot; q.ppb = a.meanPpb; q.haveSim = true;
    for (int p = 0; p < 4; ++p) {
      q.simR[p] = (rb[p] > 0) ? ra[p]/rb[p] : 0.0;
      q.simE[p] = (ca[p] > 0 && cb[p] > 0)
                ? q.simR[p]*std::sqrt(1.0/ca[p] + 1.0/cb[p]) : 0.0;
    }
    double m1[4], m4[4], k1[4], k4[4], q1, q4;
    const bool g1 = MeasRate(tm, 1, q.beamPot, halfWin, m1, k1, q1, q.meaSp1);
    const bool g4 = MeasRate(tm, 4, q.beamPot, halfWin, m4, k4, q4, q.meaSp4);
    if (g1 && g4) {
      q.haveMea = true;
      for (int p = 0; p < 4; ++p) {
        q.meaR[p] = (m4[p] > 0) ? m1[p]/m4[p] : 0.0;
        q.meaE[p] = (k1[p] > 0 && k4[p] > 0)
                  ? q.meaR[p]*std::sqrt(1.0/k1[p] + 1.0/k4[p]) : 0.0;
      }
    }
    pts.push_back(q);
    if (firstPath.IsNull()) firstPath = nh3[i] + "/lumi.root";
  }
  std::sort(pts.begin(), pts.end(),
            [](const Pt& a, const Pt& b){ return a.beamPot < b.beamPot; });
  if (pts.empty()) { printf("\n  no intensity has both NH3 and ND3\n\n"); return; }

  const TString out = PlotDirForCompare("target_ratio", firstPath.Data());
  PlotInputsReset(out, "Bi(NH3)/Bi(ND3), simulated and measured, no threshold");
  PlotInput(out, TString::Format("group      %s", group).Data());
  PlotInput(out, "threshold  NONE: any deposit counts");
  PlotInput(out, TString::Format("window     central POT +- %.3g", halfWin).Data());
  PlotInput(out, "");

  printf("\n  === B_i(NH3) / B_i(ND3), no threshold ===\n");
  printf("  measured spills within +-%.2fe12 of each point\n\n", halfWin/1e12);
  printf("  %-11s %7s  %-19s %-19s %-19s %-19s  %s\n", "POT/spill", "p/bkt",
         "B1", "B2", "B3", "B4", "spills 1/4");
  printf("  %-11s %7s ", "", "");
  for (int p = 0; p < 4; ++p) printf("  %8s %9s", "sim", "meas");
  printf("\n");
  for (size_t k = 0; k < pts.size(); ++k) {
    const Pt& q = pts[k];
    printf("  %-11.3g %7.0f", q.beamPot, q.ppb);
    for (int p = 0; p < 4; ++p) {
      printf("   %8.3f", q.simR[p]);
      if (q.haveMea) printf(" %8.3f", q.meaR[p]); else printf(" %8s", "-");
    }
    printf("   %ld/%ld", q.meaSp1, q.meaSp4);
    if (q.haveMea && q.meaSp4 < 10) printf("  <-- thin");
    printf("\n");
    PlotInput(out, TString::Format("POT/spill %.4g  sim %.4f %.4f %.4f %.4f"
      "  meas %.4f %.4f %.4f %.4f  spills %ld/%ld", q.beamPot,
      q.simR[0],q.simR[1],q.simR[2],q.simR[3],
      q.meaR[0],q.meaR[1],q.meaR[2],q.meaR[3], q.meaSp1, q.meaSp4).Data());
  }

  // ---------------- one plot, four counters, sim and measured ----------------
  gStyle->SetOptStat(0);
  TCanvas* c1 = new TCanvas("tr", "NH3 over ND3", 1000, 680);
  gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13); gPad->SetLogx();

  double lo = 1e9, hi = -1e9, xlo = 1e30, xhi = -1e30;
  for (size_t k = 0; k < pts.size(); ++k) {
    const Pt& q = pts[k];
    xlo = std::min(xlo, q.beamPot); xhi = std::max(xhi, q.beamPot);
    for (int p = 0; p < 4; ++p) {
      lo = std::min(lo, q.simR[p]-q.simE[p]); hi = std::max(hi, q.simR[p]+q.simE[p]);
      if (q.haveMea && q.meaR[p] > 0) {
        lo = std::min(lo, q.meaR[p]-q.meaE[p]); hi = std::max(hi, q.meaR[p]+q.meaE[p]);
      }
    }
  }
  const double pad = 0.15*(hi-lo) + 1e-6;
  TH1F* fr = c1->DrawFrame(xlo*0.6, lo-pad, xhi*1.7, hi+pad);
  fr->SetXTitle("beam-equivalent POT per spill");
  fr->SetYTitle("B_{i}(NH_{3}) / B_{i}(ND_{3})");
  fr->GetYaxis()->SetTitleOffset(1.4);
  fr->SetTitle("NH_{3} over ND_{3}, per counter, no threshold");

  TLine* one = new TLine(xlo*0.6, 1.0, xhi*1.7, 1.0);
  one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();

  const int col[4] = {kRed+1, kBlue+1, kGreen+3, kMagenta+2};
  TLegend* lg = new TLegend(0.60, 0.13, 0.90, 0.42);
  lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.030);
  lg->SetNColumns(2);
  for (int p = 0; p < 4; ++p) {
    TGraphErrors* gs = new TGraphErrors();
    TGraphErrors* gm = new TGraphErrors();
    for (size_t k = 0; k < pts.size(); ++k) {
      const Pt& q = pts[k];
      int n = gs->GetN();
      gs->SetPoint(n, q.beamPot, q.simR[p]); gs->SetPointError(n, 0, q.simE[p]);
      if (q.haveMea && q.meaR[p] > 0) {
        n = gm->GetN();
        gm->SetPoint(n, q.beamPot, q.meaR[p]); gm->SetPointError(n, 0, q.meaE[p]);
      }
    }
    gs->SetMarkerStyle(20); gs->SetMarkerColor(col[p]); gs->SetLineColor(col[p]);
    gs->SetMarkerSize(1.4); gs->SetLineWidth(2);
    gm->SetMarkerStyle(24); gm->SetMarkerColor(col[p]); gm->SetLineColor(col[p]);
    gm->SetMarkerSize(1.5); gm->SetLineWidth(2); gm->SetLineStyle(2);
    if (gs->GetN()) { gs->Draw("PL same"); lg->AddEntry(gs, Form("B%d sim", p+1), "pl"); }
    if (gm->GetN()) { gm->Draw("PL same"); lg->AddEntry(gm, Form("B%d meas", p+1), "pl"); }
  }
  lg->Draw();
  TLatex tt; tt.SetTextSize(0.027); tt.SetTextColor(kGray+3);
  tt.DrawLatexNDC(0.14, 0.92, "filled = simulation,  open = measured;  no threshold");
  c1->SaveAs(out + "/target_ratio.png");
  printf("\n  plot   -> %s/target_ratio.png\n", out.Data());
  printf("  inputs -> %s/inputs.txt\n\n", out.Data());
  fm->Close();
}
