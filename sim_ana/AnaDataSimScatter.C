// AnaDataSimScatter.C - measured counts per proton against POT per spill, one
// panel per Run_Class, with the simulated points for the matching config laid
// on top at the intensity each was run at.
//
//   root -l -b -q 'sim_ana/AnaDataSimScatter.C'
//   root -l -b -q 'sim_ana/AnaDataSimScatter.C("sim_root/2026_11_05",0.30,300)'
//
// Defaults are thr = 0 and maxBucket = 0: every deposit counts and every
// bucket is used.  Both are arguments rather than choices baked in here.
//
// Run from the repository root.  Arguments: the run group, the offline
// threshold in MeV applied to the SIMULATION, and a bucket_id ceiling.
//
// THRESHOLD.  The measured scaler counts whatever the discriminator passed and
// has no threshold knob here; the simulated one does, and it is the quantity
// being matched.  0.30 MeV is where B2, B3 and B4 all sit near the data once
// neutrons are properly tracked; 0 counts every deposit however small, which
// no real discriminator can do.
//
// MAXBUCKET.  Runs made before the 2026-11-05 neutron-time fix stamped each
// primary at eventID x 18.8 ns, and G4NeutronTrackingCut kills a neutron past
// 10 us of global time -- so a bucket at id b kept only 10 us - b x 18.8 ns of
// neutron tracking, and past b = 532 none at all.  The signal saturates by
// 1-2 us, so b < 300 is within about 2% of the fixed build.  Pass 0 for runs
// from the fixed build.  AnaRunList's EARLY/LATE column says which is which.
//
// CLASS TO CONFIG:
//   1  NH3                                   -> nh3
//   2  empty cell on beam                    -> empty_cell OR empty_cell_lhe
//   3  no cell on beam, whole nose is helium -> no_cell
//   4  ND3                                   -> nd3
//
// CLASS 2 IS AN OPEN QUESTION, which is why it is an argument.  `empty_cell`
// puts vacuum in the cup and in the nose bath; `empty_cell_lhe` keeps the
// helium and removes only the beads.  The run log describes class 2 as the
// empty cell with helium in the cup, which is empty_cell_lhe -- and the rates
// agree with that: against measured class 2, empty_cell gives sim/data of
// 0.34 / 0.44 / 0.22 on B2/B3/B4 while empty_cell_lhe gives 1.16 / 1.51 /
// 0.72.  Until the run log settles it, both are worth drawing, so neither
// reading is baked into this macro.  Everything else in the comparison is
// unaffected: only the class-2 panel changes.

#include "PlotDir.h"
#include "RunInfo.h"
#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TObjString.h"
#include <vector>
#include <cmath>
#include <algorithm>

namespace {

const int   kCls[4]   = {1, 2, 3, 4};
// Not const: index 1 is chosen at call time, see the class-2 note above.
const char* kCfg[4]   = {"nh3", "empty_cell", "no_cell", "nd3"};
const char* kTitle[4] = {
  "Run_Class 1   NH_{3} in the cup",
  "Run_Class 2   empty cell: cup on beam, no LHe",
  "Run_Class 3   no cell: whole nose is LHe",
  "Run_Class 4   ND_{3} in the cup"};
const int kCol[4] = {kAzure+2, kRed+1, kGreen+3, kOrange+8};   // B1..B4

} // namespace


// outDir: empty means the usual dated comparison directory; a path puts every
//         threshold of a scan side by side in one folder, with one shared
//         inputs.txt instead of each run overwriting the last one's record.
void AnaDataSimScatter(const char* group = "sim_root/2026-11-06",
                       double thr = 0.0, int maxBucket = 0,
                       const char* outDir = "",
                       const char* cls2 = "empty_cell")
{
  // Point the class-2 panel at whichever config was asked for, and say so in
  // its title -- a panel that silently changed what it is comparing would be
  // indistinguishable from one that changed its physics.
  TString c2(cls2), c2tag;
  if      (c2 == "empty_cell")     { kCfg[1] = "empty_cell";
    kTitle[1] = "Run_Class 2   empty cell: cup on beam, NO LHe"; }
  else if (c2 == "empty_cell_lhe") { kCfg[1] = "empty_cell_lhe";
    kTitle[1] = "Run_Class 2   empty cell: cup on beam, LHe in the cup";
    c2tag = "_c2lhe"; }
  else { printf("\n  cls2 must be empty_cell or empty_cell_lhe, got \"%s\"\n\n",
                cls2); return; }

  TFile* fm = TFile::Open("lumi_data/lumi.root", "READ");
  TTree* tm = fm && !fm->IsZombie() ? (TTree*)fm->Get("lumi") : nullptr;
  if (!tm) { printf("\n  cannot read lumi_data/lumi.root\n\n"); return; }

  Int_t rc, b[4]; Double_t g2;
  tm->SetBranchAddress("Run_Class", &rc); tm->SetBranchAddress("G2SEM", &g2);
  tm->SetBranchAddress("B1",&b[0]); tm->SetBranchAddress("B2",&b[1]);
  tm->SetBranchAddress("B3",&b[2]); tm->SetBranchAddress("B4",&b[3]);

  TString out = outDir;
  if (!out.Length())
    out = PlotDirForCompare("data_vs_sim_scatter",
            TString::Format("%s/x/x.root", group).Data());
  else
    gSystem->mkdir(out.Data(), kTRUE);
  PlotInput(out, "");
  PlotInput(out, TString::Format("=== threshold %s, class 2 -> %s ===",
            thr > 0 ? Form("%.2f MeV", thr) : "NONE", kCfg[1]).Data());
  PlotInput(out, TString::Format("group      %s", group).Data());
  PlotInput(out, TString::Format("threshold  %.2f MeV, simulation only", thr).Data());
  PlotInput(out, TString::Format("bucket cut %s",
            maxBucket > 0 ? Form("bucket_id < %d", maxBucket) : "none").Data());
  PlotInput(out, "measured  lumi_data/lumi.root, G2SEM > 1e10");
  PlotInput(out, "");

  gStyle->SetOptStat(0);
  TCanvas* c1 = new TCanvas("ds", "data vs sim", 1600, 1080);
  c1->Divide(2, 2);

  for (int ip = 0; ip < 4; ++ip) {
    // ---- measured, one point per spill ----
    TGraph* gd[4]; for (int p = 0; p < 4; ++p) gd[p] = new TGraph();
    long nsp = 0; double mlo = 1e30, mhi = -1e30, mpot = 0;
    double xlo = 1e30, xhi = -1e30, yhi = -1e30;
    // the simulated runs' own POT range.  xlo/xhi below take the measured
    // spills in as well, so they cannot stand in for this.
    double slo = 1e30, shi = -1e30;
    std::vector<double> ys;
    for (Long64_t i = 0; i < tm->GetEntries(); ++i) {
      tm->GetEntry(i);
      if (rc != kCls[ip] || g2 < 1e10) continue;
      ++nsp; mpot += g2;
      mlo = std::min(mlo, g2); mhi = std::max(mhi, g2);
      xlo = std::min(xlo, g2/1e12); xhi = std::max(xhi, g2/1e12);
      for (int p = 0; p < 4; ++p) {
        if (b[p] <= 0) continue;
        const double y = b[p]/g2;
        gd[p]->SetPoint(gd[p]->GetN(), g2/1e12, y);
        ys.push_back(y); yhi = std::max(yhi, y);
      }
    }

    // ---- simulated, one point per run of the matching config ----
    TGraph* gs[4]; for (int p = 0; p < 4; ++p) gs[p] = new TGraph();
    std::vector<TString> dirs = GlobCfg(group, kCfg[ip]);
    long nrun = 0; double spot = 0; TString simName, simMats;
    for (size_t i = 0; i < dirs.size(); ++i) {
      RunInfo ri = ReadRunInfo((dirs[i] + "/lumi.root").Data());
      if (!ri.ok) continue;
      const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
      TFile* f = TFile::Open(dirs[i] + "/lumi.root", "READ");
      gErrorIgnoreLevel = ke;
      if (!f || f->IsZombie()) { if (f) delete f; continue; }
      TTree* t = (TTree*)f->Get("lumi");
      if (!t) { f->Close(); continue; }
      Int_t np, bid = 0; Float_t ed[4];
      t->SetBranchAddress("n_proton", &np); t->SetBranchAddress("edep", ed);
      const bool hasBid = (t->GetBranch("bucket_id") != nullptr);
      if (hasBid) t->SetBranchAddress("bucket_id", &bid);
      double cnt[4] = {0,0,0,0}, pot = 0;
      for (Long64_t k = 0; k < t->GetEntries(); ++k) {
        t->GetEntry(k);
        if (maxBucket > 0 && hasBid && bid >= maxBucket) continue;
        pot += np;
        for (int p = 0; p < 4; ++p) if (ed[p] > thr) cnt[p] += 1;
      }
      f->Close();
      if (pot <= 0) continue;
      ++nrun; spot += pot;
      if (simName.IsNull()) {
        simName = ri.name;
        // read the recorded volume -> material map for the headline volumes
        const Int_t k2 = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
        TFile* fm2 = TFile::Open(dirs[i] + "/lumi.root", "READ");
        gErrorIgnoreLevel = k2;
        if (fm2 && !fm2->IsZombie()) {
          TNamed* nm = (TNamed*)fm2->Get("src_materials");
          if (nm) {
            TString ml(nm->GetTitle()), fill="?", wall="?", bath="?";
            TObjArray* a = ml.Tokenize(";");
            for (int q = 0; q < a->GetEntries(); ++q) {
              TString kv = ((TObjString*)a->At(q))->GetString();
              if (kv.BeginsWith("TargetMidCup=")) fill = kv(13, kv.Length());
              else if (kv.BeginsWith("TargetCupM=")) wall = kv(11, kv.Length());
              else if (kv.BeginsWith("NoseLHe="))    bath = kv(8, kv.Length());
            }
            delete a;
            simMats = Form("cup %s,  wall %s,  bath %s",
                           fill.Data(), wall.Data(), bath.Data());
            PlotInput(out, TString::Format("class %d  config %-16s materials: %s",
                      kCls[ip], kCfg[ip], simMats.Data()).Data());
          }
          fm2->Close();
        }
      }
      const double x = ri.beamPot/1e12;
      xlo = std::min(xlo, x); xhi = std::max(xhi, x);
      slo = std::min(slo, x); shi = std::max(shi, x);
      for (int p = 0; p < 4; ++p) {
        const double y = cnt[p]/pot;
        if (y <= 0) continue;
        gs[p]->SetPoint(gs[p]->GetN(), x, y);
        ys.push_back(y); yhi = std::max(yhi, y);
      }
      PlotInput(out, TString::Format("class %d  %-22s POT/spill %.4g  POT used"
        " %.4g  rates %.4g %.4g %.4g %.4g", kCls[ip], ri.name.Data(),
        ri.beamPot, pot, cnt[0]/pot, cnt[1]/pot, cnt[2]/pot, cnt[3]/pot).Data());
    }

    printf("  class %d  %-16s %5ld spills (%.3g POT), %ld sim runs (%.3g POT)\n",
           kCls[ip], kCfg[ip], nsp, mpot, nrun, spot);
    PlotInput(out, TString::Format("class %d  config %-16s %ld spills, %ld runs",
                                   kCls[ip], kCfg[ip], nsp, nrun).Data());

    // ---- draw ----
    c1->cd(ip+1);
    gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.115);
    gPad->SetRightMargin(0.035); gPad->SetTopMargin(0.155);
    // Percentiles at BOTH ends: a handful of spills sit orders of magnitude
    // off and would otherwise squash everything else into one decade.  The
    // simulated points are always kept in range, since they are the point.
    double ylo = 1e-9;
    if (!ys.empty()) {
      std::sort(ys.begin(), ys.end());
      ylo = ys[(size_t)(0.02*ys.size())];
      yhi = ys[(size_t)(0.995*(ys.size()-1))];
    }
    for (int p = 0; p < 4; ++p)
      for (int k = 0; k < gs[p]->GetN(); ++k) {
        ylo = std::min(ylo, gs[p]->GetY()[k]);
        yhi = std::max(yhi, gs[p]->GetY()[k]);
      }
    if (ylo <= 0 || ylo > yhi) { ylo = 1e-9; yhi = 1e-5; }
    if (xlo > xhi) { xlo = 0; xhi = 3.5; }
    TH1F* fr = gPad->DrawFrame(0.0, ylo/2.5, xhi*1.15, yhi*30.0);
    fr->SetXTitle("POT in this spill,  G2SEM  (#times10^{12})");
    fr->SetYTitle("counts per proton on target");
    fr->GetYaxis()->SetTitleOffset(1.45);
    fr->GetXaxis()->SetTitleSize(0.040);
    fr->GetYaxis()->SetTitleSize(0.040);

    // frame top is at 1 - topMargin = 0.845 in NDC; keep both rows under it
    TLegend* lg = new TLegend(0.145, 0.690, 0.950, 0.830);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->SetNColumns(4); lg->SetTextSize(0.030);
    for (int p = 0; p < 4; ++p) {
      gd[p]->SetMarkerStyle(20); gd[p]->SetMarkerSize(0.30);
      gd[p]->SetMarkerColor(kCol[p]);
      if (gd[p]->GetN()) gd[p]->Draw("P same");
    }
    for (int p = 0; p < 4; ++p) {
      gs[p]->SetMarkerStyle(29); gs[p]->SetMarkerSize(2.5);
      gs[p]->SetMarkerColor(kCol[p]);
      gs[p]->SetLineColor(kCol[p]); gs[p]->SetLineWidth(2);
      if (gs[p]->GetN()) gs[p]->Draw("PL same");
      lg->AddEntry(gd[p], Form("B%d data", p+1), "p");
      lg->AddEntry(gs[p], Form("B%d sim", p+1), "p");
    }
    lg->Draw();

    // ---- title and provenance ----
    TLatex th; th.SetTextSize(0.042); th.SetTextAlign(11);
    th.DrawLatexNDC(0.13, 0.955, kTitle[ip]);

    TLatex td; td.SetTextSize(0.0265); td.SetTextAlign(11);
    td.SetTextColor(kGray+3);
    if (nsp > 0)
      td.DrawLatexNDC(0.13, 0.915, Form(
        "data: %ld spills,  G2SEM %.2f-%.2f,  mean %.2f #times10^{12}",
        nsp, mlo/1e12, mhi/1e12, (mpot/nsp)/1e12));
    else
      td.DrawLatexNDC(0.13, 0.915, "data: no spills in this class");

    if (nrun > 0) {
      td.SetTextColor(kBlue+2);
      // The POT range is the runs' own span, not the total: the total says
      // nothing about where on the x axis the simulated points actually sit.
      // The bucket clause appears only when buckets were really cut away --
      // saying "all buckets" on every figure was noise.
      td.DrawLatexNDC(0.13, 0.887, Form(
        "sim: %ld POT runs: %.2f-%.2f #times10^{12},  %s%s",
        nrun, slo, shi,
        thr > 0 ? Form("thr %.2f MeV", thr) : "NO threshold",
        maxBucket > 0 ? Form(",  bucket_id<%d", maxBucket) : ""));
    } else {
      TLatex tw; tw.SetTextSize(0.034); tw.SetTextColor(kRed+1);
      tw.SetTextAlign(32);
      tw.DrawLatexNDC(0.94, 0.68, "no simulation for this class yet");
      tw.DrawLatexNDC(0.94, 0.635, Form("needs config %s", kCfg[ip]));
    }
  }
  // threshold in the name, so a scan does not overwrite itself
  const TString tag = (thr > 0) ? Form("thr%03.0fkeV", thr*1000) : TString("thr000_none");
  const TString fn = out + "/data_vs_sim_scatter" + c2tag + "_" + tag + ".png";
  c1->SaveAs(fn);
  printf("\n  plot   -> %s\n", fn.Data());
  printf("  inputs -> %s/inputs.txt\n\n", out.Data());
  fm->Close();
}
