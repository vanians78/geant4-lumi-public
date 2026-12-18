// AnaLadder.C - the target subtraction ladder.
//
//   root -l -b -q 'sim_ana/AnaLadder.C("dir_pattern", 1.5)'
//
// where dir_pattern has a %s for the config name, e.g. "sim_root/lumi_%s/lumi.root".
// Run it from the repository root: run output lives under sim_root/, plots are
// written to sim_plots/.  Missing configs are skipped with a note, so this
// runs on a partial set while the rest are still on the grid.
//
// Each config removes one thing, so consecutive differences attribute the
// counter rate to the thing removed:
//
//   nh3 - empty_cell_lhe
//                 THE CUP FILLING, NET OF THE HELIUM THAT REPLACES IT.  Only the
//                 material filling TargetMidCup changes: the 0.483 g/cm3
//                 mixture (14 g NH3 + 2.46 g LHe in 34.08 cm3) becomes pure
//                 LHe at 0.145 g/cm3 (4.94 g).  So the step takes away 14 g of
//                 ammonia and PUTS BACK 2.48 g of helium -- a net 11.5 g.  It
//                 is not the beads on their own.
//
//   empty_cell_lhe - no_cell
//                 THE KELF CUP WALL AND FLANGE.  no_cell turns CupMat into
//                 helium, so the difference is the wall alone.
//
//   no_cell - empty_cell
//                 ALL THE LIQUID HELIUM: what is in the cup, in both spare
//                 cups, and the whole nose bath.
//
//   empty_cell    EVERYTHING NO CONFIG REMOVES.  Not just the magnet and the
//                 hall: the stainless steel Nose tube, the Al cover, the
//                 ALUMINIUM CUP LID AND FOIL (fLidMaterial and fFoilMaterial
//                 have no macro command at all, so they are in every config),
//                 the ladder, screws, NMR coils, StDisc, StCover, horn, iron
//                 shield, rails, concrete, and the counters themselves.
//
// no_cell is Run_Class 3 and is back, so the KelF wall and the helium are
// separate rungs again.  See configs/README.md.
//
// The threshold argument is the discriminator cut in MeV of per-bucket
// deposit.  1.5 is where B3/B2 matched the measured 0.365; pass 0 for no cut.
// Rates are per proton, so configs with different bucket counts compare
// directly.

#include "PlotDir.h"
#include "RunInfo.h"
#include "TLatex.h"

static const int   kNCfg    = 5;
static const char* kCfg[kNCfg]  = {"nh3","nd3","empty_cell_lhe","no_cell",
                                   "empty_cell"};
static const char* kCfgN[kNCfg] = {"NH3","ND3","empty cell + LHe",
                                   "no cell (all LHe)","empty cell (nothing)"};
static const char* kNM[4]   = {"B1","B2","B3","B4"};

// Measured, Run_Class 1 (NH3), POT-weighted, 2894 spills / 2.97e15 protons.
static const double kMeas[4] = {6.697e-07, 4.229e-06, 1.541e-06, 1.177e-06};

// maxBucket salvages runs made before the 2026-11-05 neutron-time fix.  In
// those, a bucket at id b kept 10 us - b x 18.8 ns of neutron tracking, so
// only early buckets saw the full shower.  The signal saturates by 1-2 us, so
// b < 300 (>= 5.4 us left) is within about 2% of what the fixed build gives.
// Pass 300 to analyse an old run correctly, at 300/buckets-per-job of its
// exposure.  Pass 0, the default, to use every bucket -- right for runs from
// the fixed build, wrong for older ones.
void AnaLadder(const char* pattern = "sim_root/lumi_%s/lumi.root",
               double thr = 1.5, int maxBucket = 0)
{
  // Where the plot goes, and the record of what went into it.  Written as the
  // configs are read, so a partial set is recorded as partial.
  TString out = PlotDirForCompare("ladder",
                   ResolveRun(pattern, kCfg[0]).Data());
  PlotInputsReset(out, "target subtraction ladder");
  PlotInput(out, TString::Format("pattern    %s", pattern).Data());
  PlotInput(out, TString::Format("threshold  %.2f MeV", thr).Data());
  if (maxBucket > 0) {
    PlotInput(out, TString::Format("bucket_id  < %d  (pre-fix runs: only early"
      " buckets kept full neutron tracking)", maxBucket).Data());
    printf("\n  USING ONLY bucket_id < %d.  These runs predate the neutron-time\n"
           "  fix, so later buckets lost their neutrons; early ones did not.\n",
           maxBucket);
  }
  PlotInput(out, "");

  // A partial set is the normal case while the grid finishes, so do not let
  // ROOT shout about every config that is not there yet.
  const Int_t keepErr = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;

  double rate[kNCfg][4]; double pot[kNCfg]; bool have[kNCfg];
  for (int c = 0; c < kNCfg; ++c) {
    have[c] = false; pot[c] = 0;
    for (int p = 0; p < 4; ++p) rate[c][p] = 0;

    TString path = ResolveRun(pattern, kCfg[c]);
    TFile* f = TFile::Open(path, "READ");
    if (!f || f->IsZombie()) {
      printf("  (no %s)\n", path.Data());
      PlotInput(out, TString::Format("%-10s MISSING  %s", kCfg[c], path.Data()).Data());
      continue;
    }
    TTree* t = (TTree*)f->Get("lumi");
    if (!t) { printf("  (%s has no lumi tree)\n", path.Data()); f->Close(); continue; }

    Int_t npro, bid = 0; Float_t ed[4];
    t->SetBranchAddress("n_proton", &npro);
    t->SetBranchAddress("edep", ed);
    const bool hasBid = (t->GetBranch("bucket_id") != nullptr);
    if (hasBid) t->SetBranchAddress("bucket_id", &bid);
    double cnt[4] = {0,0,0,0};
    for (Long64_t i = 0; i < t->GetEntries(); ++i) {
      t->GetEntry(i);
      if (maxBucket > 0 && hasBid && bid >= maxBucket) continue;
      pot[c] += npro;
      for (int p = 0; p < 4; ++p) if (ed[p] > thr) cnt[p] += 1;
    }
    if (pot[c] <= 0) { printf("  (%s: no buckets pass the cut)\n", kCfg[c]);
                       f->Close(); continue; }
    for (int p = 0; p < 4; ++p) rate[c][p] = cnt[p] / pot[c];
    have[c] = true;
    printf("  %-14s %10lld buckets  %.4g protons\n", kCfg[c], t->GetEntries(), pot[c]);
    PlotInput(out, TString::Format("%-10s %10lld buckets  %.4g protons  %s",
                                   kCfg[c], t->GetEntries(), pot[c], path.Data()).Data());
    f->Close();
  }

  gErrorIgnoreLevel = keepErr;

  // ---------------- absolute rates ----------------
  printf("\n=== counts per proton, threshold %.2f MeV ===\n", thr);
  printf("%-15s %11s %11s %11s %11s\n", "config", kNM[0],kNM[1],kNM[2],kNM[3]);
  for (int c = 0; c < kNCfg; ++c) {
    if (!have[c]) continue;
    printf("%-15s", kCfgN[c]);
    for (int p = 0; p < 4; ++p) printf(" %11.3e", rate[c][p]);
    printf("\n");
  }
  printf("%-15s", "MEASURED");
  for (int p = 0; p < 4; ++p) printf(" %11.3e", kMeas[p]);
  printf("   <- Run_Class 1, NH3\n");

  // ---------------- the ladder ----------------
  // {label, upper config, lower config}; lower < 0 means "take it as it is".
  struct Step { const char* label; int hi; int lo; };
  const int kNStep = 4;
  Step steps[kNStep] = { {"cup filling, net of He", 0, 2},
                         {"KelF cup wall", 2, 3},
                         {"liquid helium", 3, 4},
                         {"floor (steel/Al/magnet)", 4, -1} };

  printf("\n=== attribution: what each layer contributes ===\n");
  printf("%-22s %11s %11s %11s %11s\n", "", kNM[0],kNM[1],kNM[2],kNM[3]);
  double frac[kNStep][4]; bool okStep[kNStep]; int nbad = 0;
  for (int s = 0; s < kNStep; ++s) {
    okStep[s] = have[steps[s].hi] && (steps[s].lo < 0 || have[steps[s].lo]);
    if (!okStep[s]) { printf("%-22s  (needs %s%s%s)\n", steps[s].label,
        kCfg[steps[s].hi], steps[s].lo<0?"":" and ",
        steps[s].lo<0?"":kCfg[steps[s].lo]); continue; }
    printf("%-22s", steps[s].label);
    int nneg = 0;
    for (int p = 0; p < 4; ++p) {
      double v = rate[steps[s].hi][p] - (steps[s].lo < 0 ? 0.0 : rate[steps[s].lo][p]);
      frac[s][p] = v;
      if (v < 0) ++nneg;
      printf(" %11.3e", v);
    }
    // A layer cannot take counts away, so a negative step is not a result: it
    // is either too little statistics to resolve the difference, or two runs
    // that are not the same geometry apart.  Say so rather than plotting it.
    if (nneg) printf("   <-- NEGATIVE in %d counter%s, see note below",
                     nneg, nneg>1?"s":"");
    printf("\n");
    if (nneg) nbad++;
  }

  if (have[0]) {
    printf("\n%-22s", "as % of NH3 total");
    printf("\n");
    for (int s = 0; s < kNStep; ++s) {
      if (!okStep[s]) continue;
      printf("%-22s", steps[s].label);
      for (int p = 0; p < 4; ++p)
        printf(" %10.1f%%", rate[0][p] > 0 ? 100.0*frac[s][p]/rate[0][p] : 0.0);
      printf("\n");
    }
  }

  if (nbad) {
    printf("\n  NOTE: %d layer(s) came out negative.  Removing material cannot\n"
           "  reduce the rate, so check (a) that the two runs really differ by\n"
           "  one config step and nothing else, and (b) that there are enough\n"
           "  counts to resolve the difference -- B4 at 0.5%% occupancy needs\n"
           "  ~40k buckets for 5%% on the rate, and the DIFFERENCE of two such\n"
           "  numbers is noisier still.\n", nbad);
  }

  // ---------------- ND3 against NH3 ----------------
  if (have[0] && have[1]) {
    printf("\n=== ND3 / NH3 ===\n");
    for (int p = 0; p < 4; ++p)
      printf("  %-3s  %.3f\n", kNM[p], rate[0][p] > 0 ? rate[1][p]/rate[0][p] : 0.0);
    printf("  measured, class 4 / class 1:  B2 1.062  B3 1.090  B4 1.087\n");
  }

  // ---------------- ratios, the geometry test ----------------
  printf("\n=== B3/B2 and B4/B2 (geometry, intensity-independent) ===\n");
  printf("%-15s %8s %8s\n", "config", "B3/B2", "B4/B2");
  for (int c = 0; c < kNCfg; ++c) {
    if (!have[c] || rate[c][1] <= 0) continue;
    printf("%-15s %8.3f %8.3f\n", kCfgN[c], rate[c][2]/rate[c][1], rate[c][3]/rate[c][1]);
  }
  printf("%-15s %8.3f %8.3f   <- NH3\n", "MEASURED", kMeas[2]/kMeas[1], kMeas[3]/kMeas[1]);

  // ---------------- plot ----------------
  // The stack needs at least one layer: an empty THStack has no axis, so
  // asking it for one segfaults.  A partial set is normal, so check first.
  int nok = 0; for (int s = 0; s < kNStep; ++s) if (okStep[s]) ++nok;
  if (!have[0] || !nok) {
    printf("\nnot enough configs for the stacked plot (need nh3 and at least\n"
           "one complete ladder step): skipping it, the tables above stand.\n"
           "%s/inputs.txt records which configs were there.\n", out.Data());
    return;
  }
  // The census fraction, for comparison with the ladder's own beads number.
  // They answer different questions and do not have to agree -- see below.
  double ancFrac[4]; const bool haveAnc =
    TargetAncFraction(ResolveRun(pattern, kCfg[0]).Data(), ancFrac);
  if (haveAnc) {
    printf("\n=== cross-check: energy whose chain started in the cup (census) ===\n");
    printf("%-22s", "chain started in cup");
    for (int p = 0; p < 4; ++p) printf(" %10.1f%%", 100*ancFrac[p]);
    printf("\n%-22s", "ladder: beads only");
    for (int p = 0; p < 4; ++p)
      printf(" %10.1f%%", rate[0][p] > 0 ? 100*frac[0][p]/rate[0][p] : 0.0);
    printf("\n  The census counts everything born in the cup VOLUME, which holds\n");
    printf("  the beads AND the helium between them.  The ladder's beads number\n");
    printf("  is what DISAPPEARS when the beads are replaced by helium, so the\n");
    printf("  helium that stays behind is in the census and not in the ladder.\n");
    PlotInput(out, "");
    for (int p = 0; p < 4; ++p)
      PlotInput(out, TString::Format("census cup fraction B%d  %.4f",
                                     p+1, ancFrac[p]).Data());
  }

  gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
  const char* pal[4] = {"#2a78d6","#eb6834","#1baf7a","#eda100"};
  TCanvas* c1 = new TCanvas("ladder","target subtraction ladder",1400,620);
  c1->Divide(2,1);

  // ---- left: absolute rate, stacked, with the measured point ----
  c1->cd(1);
  gPad->SetLogy(); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.12);
  THStack* hs = new THStack("hs","");
  TLegend* leg = new TLegend(0.50,0.63,0.90,0.88);
  leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.034);
  for (int s = 0; s < kNStep; ++s) {
    if (!okStep[s]) continue;
    TH1F* h = new TH1F(Form("h%d",s),"",4,0,4);
    for (int p = 0; p < 4; ++p) {
      h->SetBinContent(p+1, frac[s][p] > 0 ? frac[s][p] : 0.0);
      h->GetXaxis()->SetBinLabel(p+1, kNM[p]);
    }
    h->SetFillColor(TColor::GetColor(pal[s])); h->SetLineColor(kBlack);
    hs->Add(h); leg->AddEntry(h, steps[s].label, "f");
  }
  hs->Draw("hist");
  hs->GetXaxis()->SetLabelSize(0.06);
  hs->GetYaxis()->SetTitle("counts per proton");
  hs->GetYaxis()->SetTitleSize(0.045);
  hs->GetYaxis()->SetTitleOffset(1.6);

  TGraph* g = new TGraph(4);
  for (int p = 0; p < 4; ++p) g->SetPoint(p, p+0.5, kMeas[p]);
  g->SetMarkerStyle(20); g->SetMarkerSize(1.6); g->SetMarkerColor(kBlack);
  g->Draw("P same");
  leg->AddEntry(g, "measured (NH_{3}, pooled)", "p");
  leg->Draw();

  // the simulated total and the ratio to measured, written above each bar
  TLatex tx; tx.SetTextSize(0.030); tx.SetTextAlign(21);
  for (int p = 0; p < 4; ++p) {
    double tot = 0; for (int s = 0; s < kNStep; ++s) if (okStep[s]) tot += frac[s][p];
    if (tot <= 0) continue;
    tx.SetTextColor(kBlack);
    tx.DrawLatex(p+0.5, tot*1.35, Form("%.2e", tot));
    tx.SetTextColor(kGray+2);
    tx.DrawLatex(p+0.5, tot*2.6, Form("#times%.2f", kMeas[p] > 0 ? tot/kMeas[p] : 0.0));
  }
  tx.SetTextColor(kGray+2); tx.SetTextAlign(11); tx.SetTextSize(0.027);
  tx.DrawLatexNDC(0.16, 0.92, "value = counts/proton,  #timesN = simulated / measured");

  // ---- right: the same, as a percentage, with every segment labelled ----
  c1->cd(2);
  gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12); gPad->SetRightMargin(0.04);
  THStack* hp = new THStack("hp","");
  for (int s = 0; s < kNStep; ++s) {
    if (!okStep[s]) continue;
    TH1F* h = new TH1F(Form("hp%d",s),"",4,0,4);
    for (int p = 0; p < 4; ++p) {
      double tot = 0; for (int q = 0; q < kNStep; ++q) if (okStep[q]) tot += frac[q][p];
      h->SetBinContent(p+1, tot > 0 ? 100.0*frac[s][p]/tot : 0.0);
      h->GetXaxis()->SetBinLabel(p+1, kNM[p]);
    }
    h->SetFillColor(TColor::GetColor(pal[s])); h->SetLineColor(kBlack);
    hp->Add(h);
  }
  hp->SetMaximum(126.0);
  hp->Draw("hist");
  hp->GetXaxis()->SetLabelSize(0.06);
  hp->GetYaxis()->SetTitle("percent of the NH_{3} counting rate");
  hp->GetYaxis()->SetTitleSize(0.045);
  hp->GetYaxis()->SetTitleOffset(1.4);

  // the percentage inside each segment, and the census fraction above the bar
  TLatex tl; tl.SetTextSize(0.031); tl.SetTextAlign(22);
  for (int p = 0; p < 4; ++p) {
    double tot = 0; for (int q = 0; q < kNStep; ++q) if (okStep[q]) tot += frac[q][p];
    if (tot <= 0) continue;
    double base = 0;
    for (int s = 0; s < kNStep; ++s) {
      if (!okStep[s]) continue;
      const double pc = 100.0*frac[s][p]/tot;
      if (pc >= 4.0) {                       // skip slivers the text would spill out of
        tl.SetTextColor(s == 0 ? kWhite : kBlack);
        tl.DrawLatex(p+0.5, base + pc/2.0, Form("%.1f%%", pc));
      }
      base += pc;
    }
    if (haveAnc) {
      tl.SetTextColor(kRed+2); tl.SetTextSize(0.029);
      tl.DrawLatex(p+0.5, 108.0, Form("%.0f%%", 100*ancFrac[p]));
      tl.SetTextSize(0.031);
    }
  }
  if (haveAnc) {
    TLatex th; th.SetTextSize(0.027); th.SetTextColor(kRed+2); th.SetTextAlign(11);
    th.DrawLatexNDC(0.14, 0.935,
      "red: energy whose chain started in the cup (beads + helium together)");
  }

  c1->SaveAs((out + "/ladder.png").Data());
  printf("\nwrote %s/ladder.png  (and inputs.txt)\n", out.Data());
}
