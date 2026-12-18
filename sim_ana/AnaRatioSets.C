// AnaRatioSets.C - three target ratios, measured and simulated, per counter,
// against beam intensity.
//
//   root -l -b -q 'sim_ana/AnaRatioSets.C'
//   root -l -b -q 'sim_ana/AnaRatioSets.C("sim_root/2026_11_05",0.1e12,0.0,0)'
//
// Run from the repository root.  Arguments: run group, half-window on the
// measured POT, offline threshold on the SIMULATION, bucket_id ceiling.
// Defaults are no threshold and every bucket.
//
// THE RATIOS, with the measured class each side comes from:
//   NH3 / ND3            class 1 / class 4      two polarised targets
//   NH3 / empty cell     class 1 / class 2      what the ammonia adds
//   no cell / empty cell class 3 / class 2      what the KelF cup adds
//
// AVERAGING.  For a simulated point at beam-equivalent POT P, the measured
// side takes every spill with |G2SEM - P| <= halfWin, forms counts/G2SEM for
// each spill, and averages those -- the plain mean over spills, as asked.
// That is not the same as sum(counts)/sum(POT): the plain mean weights a
// low-POT spill as heavily as a high-POT one.  Over a window this narrow the
// two agree closely, and the POT-weighted value is printed beside it so the
// difference is visible rather than assumed.
//
// A ratio needs both sides, so a point is dropped unless both simulated runs
// exist and both measured classes have spills in the window.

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
#include "TSystem.h"
#include <vector>
#include <cmath>
#include <algorithm>

namespace {

struct Pair { const char* label; const char* cfgA; const char* cfgB;
              int clsA; int clsB; };
const int kNPair = 4;

// Four ratios, drawn 2x2.  The first two are fixed; the last two divide by
// the EMPTY CELL, whose simulated config is chosen at call time because which
// one corresponds to measured class 2 is still open -- "empty_cell" puts
// vacuum in the cup and bath, "empty_cell_lhe" keeps the helium and removes
// only the beads.  See SetDenominator.
//
// What each one asks:
//   NH3 / ND3          two polarised targets of the same mass
//   NH3 / no cell      what the whole insert adds over bare helium
//   NH3 / empty cell   what the beads add over an empty cell
//   no cell / empty cell   what the cell itself adds, target aside
Pair kPair[kNPair] = {
  {"NH_{3} / ND_{3}",        "nh3",     "nd3",        1, 4},
  {"NH_{3} / no cell",       "nh3",     "no_cell",    1, 3},
  {"NH_{3} / empty cell",    "nh3",     "empty_cell", 1, 2},
  {"no cell / empty cell",   "no_cell", "empty_cell", 3, 2} };

// label and measured class of each denominator we know about
struct Denom { const char* cfg; const char* label; int cls; };
// Both map onto measured class 2: which of them the data actually was is the
// open question, so both carry class 2 and the plots are drawn twice.
const Denom kDenom[] = {
  { "empty_cell",     "empty cell",      2 },
  { "empty_cell_lhe", "empty cell+LHe",  2 } };

// Point the second and third ratio at `cfg`.  Returns false when the name is
// not one of the three above, so a typo stops the macro instead of silently
// leaving it on no_cell.
bool SetDenominator(const char* cfg, TString& label)
{
  for (unsigned i = 0; i < sizeof(kDenom)/sizeof(kDenom[0]); ++i) {
    if (TString(cfg) != kDenom[i].cfg) continue;
    static TString l2, l3;
    l2 = TString::Format("NH_{3} / %s", kDenom[i].label);
    l3 = TString::Format("no cell / %s", kDenom[i].label);
    kPair[2].label = l2.Data(); kPair[2].cfgB = kDenom[i].cfg;
    kPair[2].clsB  = kDenom[i].cls;
    kPair[3].label = l3.Data(); kPair[3].cfgB = kDenom[i].cfg;
    kPair[3].clsB  = kDenom[i].cls;
    label = kDenom[i].cfg;
    return true;
  }
  return false;
}

// A point needs this many spills on BOTH sides to be drawn, and the axis
// range is built from exactly the points that are drawn -- otherwise a
// two-spill outlier sets the scale for a plot it does not even appear in.
const long kMinSpills = 3;

const int kCol[4] = {kRed+1, kBlue+1, kGreen+3, kMagenta+2};   // B1..B4

// counts/POT per counter from one simulated run, plus the raw counts.
bool SimRate(const char* path, double thr, int maxBucket,
             double r[4], double c[4], double& pot)
{
  const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
  TFile* f = TFile::Open(path, "READ"); gErrorIgnoreLevel = ke;
  if (!f || f->IsZombie()) { if (f) delete f; return false; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { f->Close(); return false; }
  Int_t np, bid = 0; Float_t ed[4];
  t->SetBranchAddress("n_proton", &np); t->SetBranchAddress("edep", ed);
  const bool hasBid = (t->GetBranch("bucket_id") != nullptr);
  if (hasBid) t->SetBranchAddress("bucket_id", &bid);
  pot = 0; for (int p = 0; p < 4; ++p) c[p] = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (maxBucket > 0 && hasBid && bid >= maxBucket) continue;
    pot += np;
    for (int p = 0; p < 4; ++p) if (ed[p] > thr) c[p] += 1;
  }
  f->Close();
  if (pot <= 0) return false;
  for (int p = 0; p < 4; ++p) r[p] = c[p]/pot;
  return true;
}

// Mean over spills of counts/G2SEM, for one class inside a POT window.
// Also returns the POT-weighted value and the standard error of the mean.
bool MeasMean(TTree* t, int cls, double centre, double half,
              double mean[4], double se[4], double wtd[4], long& nsp)
{
  Int_t rc, b[4]; Double_t g2;
  t->SetBranchAddress("Run_Class", &rc); t->SetBranchAddress("G2SEM", &g2);
  t->SetBranchAddress("B1",&b[0]); t->SetBranchAddress("B2",&b[1]);
  t->SetBranchAddress("B3",&b[2]); t->SetBranchAddress("B4",&b[3]);
  std::vector<double> v[4]; double sumC[4] = {0,0,0,0}, sumP = 0;
  nsp = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (rc != cls || g2 < 1e10) continue;
    if (std::fabs(g2 - centre) > half) continue;
    ++nsp; sumP += g2;
    for (int p = 0; p < 4; ++p) { v[p].push_back(b[p]/g2); sumC[p] += b[p]; }
  }
  if (nsp == 0) return false;
  for (int p = 0; p < 4; ++p) {
    const size_t n = v[p].size();
    double m = 0; for (size_t k = 0; k < n; ++k) m += v[p][k];
    mean[p] = n ? m/n : 0.0;
    wtd[p]  = sumP > 0 ? sumC[p]/sumP : 0.0;
    se[p] = 0;
    if (n >= 2) {
      double q = 0;
      for (size_t k = 0; k < n; ++k) q += (v[p][k]-mean[p])*(v[p][k]-mean[p]);
      se[p] = std::sqrt(q/(n-1))/std::sqrt((double)n);
    }
  }
  return true;
}

struct Pt { double beamPot, ppb;
            double simR[4], simE[4], meaR[4], meaE[4], wtdR[4];
            long spA, spB; bool haveMea; };

} // namespace


// denom: what the second and third ratio divide by -- "empty_cell" (measured
//        class 2), "no_cell" (class 3), or "empty_cell_lhe" (no measured
//        class, so those two panels come out simulation-only).
// outDir: empty means the usual dated comparison directory; a path puts every
//        threshold side by side in one folder.
void AnaRatioSets(const char* group = "sim_root/2026-11-06",
                  double halfWin = 0.1e12, double thr = 0.0, int maxBucket = 0,
                  const char* denom = "empty_cell",
                  const char* outDir = "")
{
  TString denomTag;
  if (!SetDenominator(denom, denomTag)) {
    printf("\n  unknown denominator \"%s\"; use empty_cell or"
           " empty_cell_lhe\n\n", denom);
    return;
  }
  TFile* fm = TFile::Open("lumi_data/lumi.root", "READ");
  TTree* tm = fm && !fm->IsZombie() ? (TTree*)fm->Get("lumi") : nullptr;
  if (!tm) { printf("\n  cannot read lumi_data/lumi.root\n\n"); return; }

  TString firstPath;
  std::vector<std::vector<Pt> > all(kNPair);

  for (int ir = 0; ir < kNPair; ++ir) {
    const Pair& P = kPair[ir];
    std::vector<TString> dirsA = GlobCfg(group, P.cfgA);
    for (size_t i = 0; i < dirsA.size(); ++i) {
      RunInfo a = ReadRunInfo((dirsA[i] + "/lumi.root").Data());
      if (!a.ok || a.nominalPpb <= 0) continue;
      const TString pb = ResolveRun(
        TString::Format("%s/lumi_%%s_p%ld/lumi.root", group, a.nominalPpb).Data(),
        P.cfgB);
      RunInfo bI = ReadRunInfo(pb.Data());
      if (!bI.ok) continue;                       // no partner at this point

      double ra[4], rb[4], ca[4], cb[4], pa, pbt;
      if (!SimRate((dirsA[i] + "/lumi.root").Data(), thr, maxBucket, ra, ca, pa)) continue;
      if (!SimRate(pb.Data(), thr, maxBucket, rb, cb, pbt)) continue;

      Pt q; q.beamPot = a.beamPot; q.ppb = a.meanPpb;
      q.spA = q.spB = 0; q.haveMea = false;
      for (int p = 0; p < 4; ++p) {
        q.simR[p] = (rb[p] > 0) ? ra[p]/rb[p] : 0.0;
        q.simE[p] = (ca[p] > 0 && cb[p] > 0)
                  ? q.simR[p]*std::sqrt(1.0/ca[p] + 1.0/cb[p]) : 0.0;
      }
      double mA[4], mB[4], eA[4], eB[4], wA[4], wB[4];
      const bool gA = MeasMean(tm, P.clsA, q.beamPot, halfWin, mA, eA, wA, q.spA);
      const bool gB = MeasMean(tm, P.clsB, q.beamPot, halfWin, mB, eB, wB, q.spB);
      if (gA && gB) {
        q.haveMea = true;
        for (int p = 0; p < 4; ++p) {
          q.meaR[p] = (mB[p] > 0) ? mA[p]/mB[p] : 0.0;
          q.wtdR[p] = (wB[p] > 0) ? wA[p]/wB[p] : 0.0;
          const double rel = (mA[p] > 0 && mB[p] > 0)
            ? std::sqrt((eA[p]/mA[p])*(eA[p]/mA[p]) + (eB[p]/mB[p])*(eB[p]/mB[p])) : 0;
          q.meaE[p] = q.meaR[p]*rel;
        }
      }
      all[ir].push_back(q);
      if (firstPath.IsNull()) firstPath = dirsA[i] + "/lumi.root";
    }
    std::sort(all[ir].begin(), all[ir].end(),
              [](const Pt& x, const Pt& y){ return x.beamPot < y.beamPot; });
  }

  TString out = outDir;
  if (!out.Length()) out = PlotDirForCompare("ratio_sets", firstPath.Data());
  else               gSystem->mkdir(out.Data(), kTRUE);
  PlotInput(out, "");
  PlotInput(out, TString::Format("=== ratios vs %s, threshold %s ===",
            denomTag.Data(),
            thr > 0 ? Form("%.2f MeV", thr) : "NONE").Data());
  PlotInput(out, TString::Format("group      %s", group).Data());
  PlotInput(out, TString::Format("threshold  %s",
            thr > 0 ? Form("%.2f MeV", thr) : "NONE").Data());
  PlotInput(out, TString::Format("buckets    %s",
            maxBucket > 0 ? Form("bucket_id < %d", maxBucket) : "all").Data());
  PlotInput(out, TString::Format("window     measured POT +- %.3g", halfWin).Data());
  PlotInput(out, "measured   mean over spills of counts/G2SEM");
  PlotInput(out, "");

  for (int ir = 0; ir < kNPair; ++ir) {
    printf("\n  ================= %s  (class %d / class %d) =================\n",
           kPair[ir].label, kPair[ir].clsA, kPair[ir].clsB);
    printf("  measured = mean over spills of counts/G2SEM, window +-%.2fe12\n",
           halfWin/1e12);
    printf("  (w) is the POT-weighted value for the same spills\n\n");
    printf("  %-10s %7s %9s", "POT/spill", "p/bkt", "spills");
    for (int p = 0; p < 4; ++p) printf("  %-21s", Form("B%d", p+1));
    printf("\n  %-10s %7s %9s", "", "", "A / B");
    for (int p = 0; p < 4; ++p) printf("  %6s %6s %6s", "sim", "meas", "(w)");
    printf("\n");
    for (size_t k = 0; k < all[ir].size(); ++k) {
      const Pt& q = all[ir][k];
      printf("  %-10.3g %7.0f %4ld/%-4ld", q.beamPot, q.ppb, q.spA, q.spB);
      for (int p = 0; p < 4; ++p) {
        printf("  %6.3f", q.simR[p]);
        if (q.haveMea) printf(" %6.3f %6.3f", q.meaR[p], q.wtdR[p]);
        else           printf(" %6s %6s", "-", "-");
      }
      if (q.haveMea && (q.spA < 10 || q.spB < 10)) printf("   <-- thin");
      printf("\n");
      PlotInput(out, TString::Format("%s  POT/spill %.4g  spills %ld/%ld"
        "  sim %.4f %.4f %.4f %.4f  meas %.4f %.4f %.4f %.4f",
        kPair[ir].label, q.beamPot, q.spA, q.spB,
        q.simR[0],q.simR[1],q.simR[2],q.simR[3],
        q.meaR[0],q.meaR[1],q.meaR[2],q.meaR[3]).Data());
    }
  }

  // ---------------- plot: one pad per ratio ----------------
  gStyle->SetOptStat(0);
  // 2x2, not 4x1: four panels in a row are 400 px wide apiece and the axis
  // labels collide.  Each is given its own name so repeated calls in one
  // session do not reuse a deleted canvas.
  TCanvas* c1 = new TCanvas(Form("rs_%s_%03.0f", denomTag.Data(), thr*1000),
                            "ratio sets", 1500, 1060);
  c1->Divide(2, 2, 0.001, 0.001);
  for (int ir = 0; ir < kNPair; ++ir) {
    c1->cd(ir+1);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.125);
    gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.145);
    // both axes linear, as asked
    double lo = 1e9, hi = -1e9, xlo = 1e30, xhi = -1e30;
    for (size_t k = 0; k < all[ir].size(); ++k) {
      const Pt& q = all[ir][k];
      const bool drawMea = q.haveMea && q.spA >= kMinSpills && q.spB >= kMinSpills;
      const double x = q.beamPot/1e12;
      xlo = std::min(xlo, x); xhi = std::max(xhi, x);
      for (int p = 0; p < 4; ++p) {
        lo = std::min(lo, q.simR[p]-q.simE[p]); hi = std::max(hi, q.simR[p]+q.simE[p]);
        if (drawMea && q.meaR[p] > 0) {
          lo = std::min(lo, q.meaR[p]-q.meaE[p]); hi = std::max(hi, q.meaR[p]+q.meaE[p]);
        }
      }
    }
    if (lo > hi) { lo = 0; hi = 2; }
    const double pd = 0.12*(hi-lo) + 1e-6;
    double ylo = lo - pd, yhi = hi + pd*5.0;      // headroom for the legend
    if (xlo > xhi) { xlo = 0; xhi = 3.5; }
    TH1F* fr = gPad->DrawFrame(0.0, ylo, xhi*1.12, yhi);
    fr->SetXTitle("beam-equivalent POT per spill  (#times10^{12})");
    fr->GetXaxis()->SetTitleSize(0.040);
    fr->GetYaxis()->SetTitleSize(0.040);
    fr->SetYTitle("ratio");
    fr->GetYaxis()->SetTitleOffset(1.6);

    TLine* one = new TLine(0.0, 1.0, xhi*1.12, 1.0);
    one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();

    TLegend* lg = new TLegend(0.145, 0.735, 0.955, 0.855);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->SetNColumns(4); lg->SetTextSize(0.029);
    for (int p = 0; p < 4; ++p) {
      TGraphErrors* gsim = new TGraphErrors();
      TGraphErrors* gmea = new TGraphErrors();
      for (size_t k = 0; k < all[ir].size(); ++k) {
        const Pt& q = all[ir][k];
        int n = gsim->GetN();
        gsim->SetPoint(n, q.beamPot/1e12, q.simR[p]);
        gsim->SetPointError(n, 0, q.simE[p]);
        if (q.haveMea && q.meaR[p] > 0 &&
            q.spA >= kMinSpills && q.spB >= kMinSpills) {
          n = gmea->GetN();
          gmea->SetPoint(n, q.beamPot/1e12, q.meaR[p]);
          gmea->SetPointError(n, 0, q.meaE[p]);
        }
      }
      gsim->SetMarkerStyle(20); gsim->SetMarkerColor(kCol[p]);
      gsim->SetLineColor(kCol[p]); gsim->SetMarkerSize(1.3); gsim->SetLineWidth(2);
      gmea->SetMarkerStyle(24); gmea->SetMarkerColor(kCol[p]);
      gmea->SetLineColor(kCol[p]); gmea->SetMarkerSize(1.5);
      gmea->SetLineWidth(2); gmea->SetLineStyle(2);
      if (gsim->GetN()) { gsim->Draw("PL same"); lg->AddEntry(gsim, Form("B%d sim", p+1), "pl"); }
      if (gmea->GetN()) { gmea->Draw("PL same"); lg->AddEntry(gmea, Form("B%d data", p+1), "pl"); }
    }
    lg->Draw();
    TLatex th; th.SetTextSize(0.046); th.SetTextAlign(11);
    th.DrawLatexNDC(0.14, 0.945, kPair[ir].label);
    TLatex ts; ts.SetTextSize(0.030); ts.SetTextAlign(11);
    ts.SetTextColor(kGray+3);
    // the legend already names every curve data or sim, so spelling the
    // marker convention out again here was redundant
    ts.DrawLatexNDC(0.14, 0.903, Form("class %d / class %d,  %s",
      kPair[ir].clsA, kPair[ir].clsB,
      thr > 0 ? Form("thr %.2f MeV", thr) : "no threshold"));
  }
  const TString tag = (thr > 0) ? Form("thr%03.0fkeV", thr*1000)
                                : TString("thr000_none");
  const TString stem = "ratio_sets_" + denomTag + "_" + tag;
  c1->SaveAs(out + "/" + stem + ".png");
  printf("\n  plot   -> %s/%s.png\n", out.Data(), stem.Data());
  printf("  inputs -> %s/inputs.txt\n\n", out.Data());
  fm->Close();
}
