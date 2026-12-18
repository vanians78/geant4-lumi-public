// AnaCountsGrid.C - B1..B4 for every target at every beam intensity, one plot.
//
//   root -l -b -q 'sim_ana/AnaCountsGrid.C'
//   root -l -b -q 'sim_ana/AnaCountsGrid.C("sim_root/2026_11_05")'
//
// Run from the repository root.  NO THRESHOLD: a bucket counts if the counter
// saw any energy at all.
//
// The x axis nests three things.  The outer group is the beam-equivalent POT
// per spill; inside it the five configs, nh3 / nd3 / empty_cell_lhe /
// no_cell / empty_cell; inside each of those the four counters, by colour.
// A config missing at some intensity leaves its four slots empty and its
// label greyed.
//
// The second axis line is the MEASURED run class each config is compared
// against: c1 NH3, c2 empty cell, c3 no cell, c4 ND3.  empty_cell_lhe shows
// a dash because no measured class corresponds to it -- worth seeing on the
// axis, since a simulated point with no data behind it cannot be validated.
//
// TWO PLOTS, and the difference matters:
//
//   counts.png       raw counts in the simulated file.  This is NOT comparable
//                    between runs: each was generated with its own exposure,
//                    and a run short of grid jobs has fewer counts for that
//                    reason alone.  It says how much statistics each point
//                    carries, which is worth seeing, and nothing else.
//
//   counts_spill.png counts per spill = (counts / simulated POT) x (beam POT
//                    per spill).  Exposure divides out and the beam structure
//                    goes back in, so this is what one real 4.4 s spill would
//                    put in each counter at that intensity.  This is the one
//                    to compare against anything.

#include "PlotDir.h"
#include "RunInfo.h"
#include "TFile.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include <vector>
#include <cmath>
#include <algorithm>

namespace {

const int   kNC      = 5;
const char* kCfg[kNC]  = {"nh3","nd3","empty_cell_lhe","no_cell","empty_cell"};
// Short label and the MEASURED run class each config is compared against.
// empty_cell_lhe has no measured counterpart, so it carries a dash rather
// than a number -- a config with no data behind it should look different on
// the axis from one that has data.
const char* kCfgS[kNC] = {"NH3","ND3","cell+He","no cell","empty"};
const char* kCfgC[kNC] = {"c1","c4","-","c3","c2"};
const int   kCCol[4] = {kRed+1, kBlue+1, kGreen+3, kMagenta+2};   // per counter

struct Cell {
  bool   ok;
  double cnt[4];      // raw counts, no threshold
  double perPot[4];   // counts per proton on target
  double perSpill[4]; // counts in one real spill at this intensity
  double pot, beamPot;
  Cell() : ok(false), pot(0), beamPot(0) {
    for (int i=0;i<4;++i) cnt[i]=perPot[i]=perSpill[i]=0; }
};

bool ReadCell(const char* path, Cell& z)
{
  RunInfo ri = ReadRunInfo(path);
  if (!ri.ok) return false;
  const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
  TFile* f = TFile::Open(path, "READ"); gErrorIgnoreLevel = ke;
  if (!f || f->IsZombie()) { if (f) delete f; return false; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { f->Close(); return false; }
  Float_t ed[4]; t->SetBranchAddress("edep", ed);
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    for (int p = 0; p < 4; ++p) if (ed[p] > 0.0) z.cnt[p] += 1;
  }
  f->Close();
  z.pot = ri.pot; z.beamPot = ri.beamPot;
  if (z.pot <= 0) return false;
  for (int p = 0; p < 4; ++p) {
    z.perPot[p]   = z.cnt[p]/z.pot;
    z.perSpill[p] = z.perPot[p] * z.beamPot;
  }
  z.ok = true;
  return true;
}

} // namespace


void AnaCountsGrid(const char* group = "sim_root/2026-11-06")
{
  // Every intensity any target was run at, ordered.
  std::vector<long> ppb;
  std::vector<double> bpot;
  for (int ic = 0; ic < kNC; ++ic) {
    std::vector<TString> d = GlobCfg(group, kCfg[ic]);
    for (size_t i = 0; i < d.size(); ++i) {
      RunInfo ri = ReadRunInfo((d[i] + "/lumi.root").Data());
      if (!ri.ok || ri.nominalPpb <= 0) continue;
      if (std::find(ppb.begin(), ppb.end(), ri.nominalPpb) == ppb.end()) {
        ppb.push_back(ri.nominalPpb); bpot.push_back(ri.beamPot);
      }
    }
  }
  if (ppb.empty()) { printf("\n  nothing under %s\n\n", group); return; }
  // sort both together
  std::vector<size_t> ord(ppb.size());
  for (size_t i = 0; i < ord.size(); ++i) ord[i] = i;
  std::sort(ord.begin(), ord.end(),
            [&](size_t a, size_t b){ return ppb[a] < ppb[b]; });
  std::vector<long> P; std::vector<double> BP;
  for (size_t i = 0; i < ord.size(); ++i) { P.push_back(ppb[ord[i]]);
                                            BP.push_back(bpot[ord[i]]); }
  const int nP = (int)P.size();

  std::vector<std::vector<Cell> > grid(nP, std::vector<Cell>(kNC));
  TString firstPath;
  for (int ip = 0; ip < nP; ++ip)
    for (int ic = 0; ic < kNC; ++ic) {
      TString path = ResolveRun(
        TString::Format("%s/lumi_%%s_p%ld/lumi.root", group, P[ip]).Data(),
        kCfg[ic]);
      if (ReadCell(path.Data(), grid[ip][ic]) && firstPath.IsNull())
        firstPath = path;
    }

  const TString out = PlotDirForCompare("counts_grid", firstPath.Data());
  PlotInputsReset(out, "counts per counter, target and intensity");
  PlotInput(out, TString::Format("group     %s", group).Data());
  PlotInput(out, "threshold NONE: any deposit counts");
  PlotInput(out, "");

  // ---------------- tables ----------------
  // Each config's per-proton rate at the LOWEST intensity it was run at.
  // A 29% change looks like nothing on an axis spanning three decades, so the
  // fourth view divides it out: 1.0 is "same rate per proton as at the lowest
  // intensity", and the eye reads a 29% drop immediately.
  double base[kNC][4], baseRaw[kNC][4];
  for (int ic = 0; ic < kNC; ++ic) {
    for (int p = 0; p < 4; ++p) base[ic][p] = baseRaw[ic][p] = 0;
    for (int ip = 0; ip < nP; ++ip)
      if (grid[ip][ic].ok) {
        for (int p = 0; p < 4; ++p) {
          base[ic][p]    = grid[ip][ic].perPot[p];
          baseRaw[ic][p] = grid[ip][ic].cnt[p];
        }
        break;
      }
  }
  // Raw and per-proton relative views differ only by how much the simulated
  // POT itself varied between runs -- 1.53e9 to 1.57e9 here, so under 3%.
  // Drawing both says whether a trend survives the normalisation or was put
  // there by it.
  auto value = [&](int which, const Cell& z, int ic, int p) -> double {
    switch (which) {
      case 0:  return z.cnt[p];
      case 1:  return z.perPot[p];
      case 2:  return z.perSpill[p];
      case 3:  return base[ic][p]    > 0 ? z.perPot[p]/base[ic][p]    : 0.0;
      default: return baseRaw[ic][p] > 0 ? z.cnt[p]  /baseRaw[ic][p] : 0.0;
    }
  };

  static const char* kWhatT[5] = {
    "RAW counts in the simulated file  (exposure differs between runs)",
    "counts PER PROTON  (counts / simulated POT)",
    "counts in ONE SPILL  (counts per proton x POT per spill)",
    "counts per proton RELATIVE to the lowest intensity of that config",
    "RAW counts RELATIVE to the lowest intensity of that config" };
  for (int which = 0; which < 5; ++which) {
    printf("\n  === %s ===\n", kWhatT[which]);
    printf("  %-10s %-8s %12s %10s %10s %10s %10s\n",
           "POT/spill", "target", "sim POT", "B1", "B2", "B3", "B4");
    for (int ip = 0; ip < nP; ++ip) {
      for (int ic = 0; ic < kNC; ++ic) {
        const Cell& z = grid[ip][ic];
        if (!z.ok) continue;
        printf("  %-10.3g %-8s %12.4g", BP[ip], kCfgS[ic], z.pot);
        for (int p = 0; p < 4; ++p)
          printf(" %10.4g", value(which, z, ic, p));
        printf("\n");
        if (which == 0)
          PlotInput(out, TString::Format("%-10.3g %-7s POT %.4g  counts"
            " %.0f %.0f %.0f %.0f  perSpill %.4g %.4g %.4g %.4g",
            BP[ip], kCfgS[ic], z.pot, z.cnt[0], z.cnt[1], z.cnt[2], z.cnt[3],
            z.perSpill[0], z.perSpill[1], z.perSpill[2], z.perSpill[3]).Data());
      }
      printf("\n");
    }
  }

  // ---------------- the two plots ----------------
  gStyle->SetOptStat(0);
  const int nbin = nP*4*kNC;                    // POT -> target -> counter
  const double lm = 0.075, rm = 0.010, bm = 0.20, tm = 0.085;

  for (int which = 0; which < 5; ++which) {
    TCanvas* c1 = new TCanvas(Form("cg%d",which), "counts grid", 1800, 760);
    c1->SetLeftMargin(lm); c1->SetRightMargin(rm);
    c1->SetBottomMargin(bm); c1->SetTopMargin(tm);
    // The relative view spans 0.7 to 1.0, which a log axis would flatten
    // into the very thing this plot exists to make visible.
    if (which < 3) c1->SetLogy();   // the two relative views are linear

    // one histogram per counter, filled only in its own slots
    TH1D* h[4];
    double ymin = 1e30, ymax = -1e30;
    for (int p = 0; p < 4; ++p) {
      h[p] = new TH1D(Form("h%d_%d", which, p), "", nbin, 0, nbin);
      for (int ip = 0; ip < nP; ++ip)
        for (int ic = 0; ic < kNC; ++ic) {
          const Cell& z = grid[ip][ic];
          if (!z.ok) continue;
          const double v = value(which, z, ic, p);
          if (v <= 0) continue;
          h[p]->SetBinContent(ip*4*kNC + ic*4 + p + 1, v);
          ymin = std::min(ymin, v); ymax = std::max(ymax, v);
        }
      h[p]->SetFillColor(kCCol[p]); h[p]->SetLineColor(kBlack);
      h[p]->SetLineWidth(1);
    }
    if (ymin > ymax) { ymin = 1; ymax = 10; }
    if (which >= 3) {
      const double pad = 0.12*(ymax - ymin) + 0.02;
      h[0]->SetMinimum(std::max(0.0, ymin - pad));
      h[0]->SetMaximum(ymax + 3.0*pad);
    } else {
      h[0]->SetMinimum(ymin/1.7); h[0]->SetMaximum(ymax*2.6);
    }
    static const char* kYT[5] = {"raw counts in the simulated file",
                                 "counts per proton on target",
                                 "counts in one spill",
                                 "counts/proton, relative to lowest intensity",
                                 "raw counts, relative to lowest intensity"};
    h[0]->GetYaxis()->SetTitle(kYT[which]);
    h[0]->GetYaxis()->SetTitleSize(0.040);
    h[0]->GetYaxis()->SetTitleOffset(0.85);
    h[0]->GetXaxis()->SetLabelSize(0);          // labels drawn by hand below
    h[0]->GetXaxis()->SetTickLength(0);
    h[0]->Draw("hist");
    for (int p = 1; p < 4; ++p) h[p]->Draw("hist same");

    auto ndcX = [&](double ux){ return lm + (ux/nbin)*(1.0 - lm - rm); };

    // target under each block of four, POT under each block of sixteen
    TLatex tt; tt.SetTextAlign(22); tt.SetTextSize(0.019);
    TLatex tp; tp.SetTextAlign(22); tp.SetTextSize(0.028);
    for (int ip = 0; ip < nP; ++ip) {
      for (int ic = 0; ic < kNC; ++ic) {
        // Five labels share the width of one POT block, so neighbours
        // collide at any readable size.  Staggering alternate ones gives
        // each the full width of two slots instead of one.
        const double x = ndcX(ip*4*kNC + ic*4 + 2.0);
        tt.SetTextColor(grid[ip][ic].ok ? kBlack : kGray+1);
        tt.DrawLatexNDC(x, bm - (ic % 2 ? 0.070 : 0.046), kCfgS[ic]);
        tt.SetTextColor(grid[ip][ic].ok ? kGray+2 : kGray+1);
        tt.DrawLatexNDC(x, bm - 0.094, kCfgC[ic]);
      }
      tp.DrawLatexNDC(ndcX(ip*4*kNC + 2.0*kNC), bm - 0.132, Form("%.3g", BP[ip]));
      if (ip) {                                  // rule between POT blocks
        TLine* s = new TLine(ip*4*kNC, ymin/1.7, ip*4*kNC, ymax*2.6);
        s->SetLineColor(kBlack); s->SetLineWidth(2); s->Draw();
      }
      for (int ic = 1; ic < kNC; ++ic) {         // faint rule between targets
        TLine* s = new TLine(ip*4*kNC + ic*4, ymin/1.7, ip*4*kNC + ic*4, ymax*2.6);
        s->SetLineColor(kGray+1); s->SetLineStyle(3); s->Draw();
      }
    }
    tp.SetTextSize(0.027);
    tp.DrawLatexNDC(0.5*(lm + 1.0 - rm), bm - 0.165,
                    "beam-equivalent POT per spill");

    TLegend* lg = new TLegend(0.075, 0.895, 0.40, 0.955);
    lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetNColumns(4);
    lg->SetTextSize(0.030);
    for (int p = 0; p < 4; ++p) lg->AddEntry(h[p], Form("B%d", p+1), "f");
    lg->Draw();
    if (which >= 3) {                      // no change is exactly 1.0
      TLine* one = new TLine(0, 1.0, nbin, 1.0);
      one->SetLineColor(kBlack); one->SetLineStyle(2); one->Draw();
    }

    static const char* kHdr[5] = {
      "raw simulated counts -- exposure differs between runs, not comparable",
      "counts per proton -- exposure divided out, no threshold",
      "counts one real 4.4 s spill would give -- per proton x POT per spill,"
        " no threshold",
      "counts per proton, each config divided by its own lowest-intensity"
        " point -- the drop is per-bucket pile-up, not physics",
      "RAW counts, each config divided by its own lowest-intensity point --"
        " exposure NOT divided out, so run-to-run POT is in here too" };
    static const char* kFile[5] =
      {"/counts.png", "/counts_pot.png", "/counts_spill.png",
       "/counts_relative.png", "/counts_raw_relative.png"};
    TLatex th; th.SetTextSize(0.029); th.SetTextAlign(31);
    th.DrawLatexNDC(1.0 - rm, 0.925, kHdr[which]);
    c1->SaveAs(out + kFile[which]);
  }
  printf("\n  plots  -> %s/counts.png        raw\n", out.Data());
  printf("            %s/counts_pot.png    counts per proton\n", out.Data());
  printf("            %s/counts_spill.png  counts per spill\n", out.Data());
  printf("            %s/counts_relative.png      per proton, vs lowest\n",
         out.Data());
  printf("            %s/counts_raw_relative.png  raw counts, vs lowest\n",
         out.Data());
  printf("  inputs -> %s/inputs.txt\n\n", out.Data());
}
