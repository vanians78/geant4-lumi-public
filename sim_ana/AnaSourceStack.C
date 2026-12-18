// AnaSourceStack.C - where the counter energy comes from, broken down by
// component, stacked, one bar per beam intensity, percentages on the plot.
//
//   root -l -b -q 'sim_ana/AnaSourceStack.C'
//   root -l -b -q 'sim_ana/AnaSourceStack.C("sim_root/2026_11_05", "nd3")'
//
// Uses edep_anc, the source census: the volume where the chain that produced
// each deposit STARTED.  No threshold is involved -- this is all the energy in
// the counter, every bucket.
//
// WHAT CANNOT BE SPLIT.  TargetMidCup is one volume holding one material, the
// G4Material "Ammonia" that mixes NH3Solid and LiquidHelium to a single
// density.  Geant4 samples one set of cross-sections from that mixture, so
// nothing downstream can say whether an interaction happened on a bead or on
// the helium standing between beads.  "cup filling" below is therefore the
// mixture as a whole, and it is the finest the geometry allows.  Splitting it
// needs a separate run with TargetMat set to NH3Solid, the dry beads.

#include "PlotDir.h"
#include "RunInfo.h"
#include "TFile.h"
#include "TTree.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TCanvas.h"
#include "THStack.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <cmath>

namespace {

struct Part { const char* label; const char* vols; int col; };

// Finer than the ladder can resolve: the census works per volume, so the cup
// wall, its lid, its foil, the spare cups and the bath outside the cup are all
// separate here even though no subtraction step can separate them.
const Part kP[] = {
  { "cup filling",               "TargetMidCup",                        kRed+1     },
  { "KelF cup wall + flange",    "TargetCupM,CupFlange",                kOrange+7  },
  { "cup lid (Al6061)",          "CupLid",                              kOrange-3  },
  { "cup foil (Al)",             "CupFoil",                             kYellow-7  },
  { "spare cups (LHe)",          "TargetTopCup,TargetBotCup",           kSpring-7  },
  { "LHe bath outside cup",      "NoseLHe",                             kGreen+2   },
  { "screws (SS316)",            "ScrewHead,ScrewShank",                kTeal+3    },
  { "ladder (Al6061)",           "SolidLadderBase,SolidLadderSide",     kTeal-7    },
  { "NMR coils",                 "NMRcoil1,NMRcoil2,NMRcoil3,NMRcoilT1,"
                                 "NMRcoilT2,NMRcoilT3,NMRcoilB1,"
                                 "NMRcoilB2,NMRcoilB3",                 kCyan+2    },
  { "Nose Steel",                "Nose,AlCover",                        kAzure+1   },
  { "magnet (StDisc/StCover)",   "StDisc,StCover",                      kBlue-4    },
  { "iron shield + support",     "IronShield,DiagSupport",              kViolet-4  },
  { "horn / rail / concrete",    "HornLogical,RailBase,RailSide,"
                                 "ConcreteShield",                      kMagenta+2 },
  { "counter assembly",          "Lumi,LumiPad,LumiFoam,LumiShield,"
                                 "LumiDivider,LumiPMT,LumiPMTWindow",   kPink+6    },
  { "beam proton / unresolved",  "primary,World,unknown,other",         kGray+1    },
};
const int kNP = sizeof(kP)/sizeof(kP[0]);

// Census of one run, summed onto the parts above, kept per counter.
//
// THRESHOLD.  thr > 0 keeps only the buckets in which THAT counter's total
// deposit cleared thr, and sums edep_anc over those buckets alone.  So the
// answer is "where the energy in the hits a discriminator would have passed
// came from", not "where all the energy came from".  The cut is per counter:
// a bucket can be above threshold in B2 and below it in B4, and it then
// contributes to B2's column only.  thr = 0 counts every bucket.
bool Census(const char* path, double out[][4], TString& missing, double thr)
{
  for (int p = 0; p < kNP; ++p) for (int c = 0; c < 4; ++c) out[p][c] = 0;
  const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
  TFile* f = TFile::Open(path, "READ"); gErrorIgnoreLevel = ke;
  if (!f || f->IsZombie()) { if (f) delete f; return false; }
  TTree* t = (TTree*)f->Get("lumi");
  TNamed* nm = (TNamed*)f->Get("src_volumes");
  if (!t || !nm || !t->GetBranch("edep_anc")) { f->Close(); return false; }

  TObjArray* names = TString(nm->GetTitle()).Tokenize(";");
  const int nSrc = names->GetEntries();
  std::vector<int> part(nSrc, -1);
  for (int i = 0; i < nSrc; ++i) {
    const TString v = ((TObjString*)names->At(i))->GetString();
    for (int p = 0; p < kNP && part[i] < 0; ++p) {
      TObjArray* tk = TString(kP[p].vols).Tokenize(",");
      for (int k = 0; k < tk->GetEntries(); ++k)
        if (((TObjString*)tk->At(k))->GetString() == v) { part[i] = p; break; }
      delete tk;
    }
    if (part[i] < 0) { missing += " "; missing += v; }
  }
  delete names;

  std::vector<float> anc(nSrc*4);
  Float_t edep[4] = {0,0,0,0};
  t->SetBranchAddress("edep_anc", anc.data());
  if (thr > 0 && t->GetBranch("edep")) t->SetBranchAddress("edep", edep);
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    bool keep[4] = {true,true,true,true};
    if (thr > 0) for (int c = 0; c < 4; ++c) keep[c] = (edep[c] > thr);
    if (!keep[0] && !keep[1] && !keep[2] && !keep[3]) continue;
    for (int k = 0; k < nSrc; ++k) {
      if (part[k] < 0) continue;
      for (int c = 0; c < 4; ++c)
        if (keep[c]) out[part[k]][c] += anc[k*4 + c];
    }
  }
  f->Close();
  return true;
}

// Part 0 is the cup filling, whose material changes with the config.
inline const char* shown0(int p, const TString& fillLabel)
{ return (p == 0) ? fillLabel.Data() : kP[p].label; }

} // namespace


// pick: an optional comma-separated list of beam-equivalent POT values, e.g.
// "1e12,2e12,3e12".  For each one the run whose delivered POT is closest is
// kept, and nothing else is drawn.  The axis still carries the POT the run
// actually delivered, never the value asked for.  Empty means every run.
// thr:    offline threshold in MeV, applied per counter per bucket (see Census).
// outDir: where the plots go.  Empty means the usual dated comparison
//         directory; a path puts every config and threshold side by side in
//         one folder, which is what a scan over both wants.
void AnaSourceStack(const char* group = "sim_root/2026-11-06",
                    const char* cfg = "nh3",
                    const char* pick = "",
                    double thr = 0.0,
                    const char* outDir = "")
{
  std::vector<TString> dirs =
    GlobDirs(TString::Format("%s/lumi_%s_p*", group, cfg).Data());
  struct Row { double beamPot, ppb; TString name; double f[kNP][4]; };
  std::vector<Row> rows; TString missing, firstPath;
  TString fillLabel = "cup filling";

  for (size_t i = 0; i < dirs.size(); ++i) {
    RunInfo ri = ReadRunInfo((dirs[i] + "/lumi.root").Data());
    if (!ri.ok) continue;
    Row r; r.beamPot = ri.beamPot; r.ppb = ri.meanPpb; r.name = ri.name;
    if (!Census((dirs[i] + "/lumi.root").Data(), r.f, missing, thr)) {
      printf("  (%s has no census -- skipped)\n", ri.name.Data()); continue;
    }
    // Normalise each counter to itself, so a column is that counter's own
    // composition and the four are directly comparable.
    for (int c = 0; c < 4; ++c) {
      double tot = 0; for (int p = 0; p < kNP; ++p) tot += r.f[p][c];
      if (tot > 0) for (int p = 0; p < kNP; ++p) r.f[p][c] = 100.0*r.f[p][c]/tot;
    }
    rows.push_back(r);
    if (firstPath.IsNull()) {
      firstPath = dirs[i] + "/lumi.root";
      // TargetMidCup holds a different material in every config, so name it
      // from what the run recorded rather than hardcoding one target's.
      if (ri.targetMat.Length())
        fillLabel = TString::Format("cup filling (%s)", ri.targetMat.Data());
    }
  }
  if (rows.empty()) { printf("\n  nothing with a census under %s for %s\n\n",
                             group, cfg); return; }
  std::sort(rows.begin(), rows.end(),
            [](const Row& a, const Row& b){ return a.beamPot < b.beamPot; });

  // Keep only the requested intensities, one run each, nearest wins.
  TString pickList;
  if (TString(pick).Length()) {
    TObjArray* want = TString(pick).Tokenize(",");
    std::vector<Row> keep;
    for (int i = 0; i < want->GetEntries(); ++i) {
      const double target = ((TObjString*)want->At(i))->GetString().Atof();
      if (target <= 0) continue;
      int best = -1; double bd = 1e99;
      for (size_t r = 0; r < rows.size(); ++r) {
        const double d = fabs(rows[r].beamPot - target);
        if (d < bd) { bd = d; best = (int)r; }
      }
      if (best < 0) continue;
      bool dup = false;
      for (size_t k = 0; k < keep.size(); ++k)
        if (keep[k].name == rows[best].name) dup = true;
      if (dup) continue;
      printf("  asked %.3g -> %s at %.3g POT/spill\n",
             target, rows[best].name.Data(), rows[best].beamPot);
      keep.push_back(rows[best]);
      pickList += TString::Format(" %.3g", target);
    }
    delete want;
    if (keep.empty()) { printf("\n  pick \"%s\" matched nothing\n\n", pick); return; }
    std::sort(keep.begin(), keep.end(),
              [](const Row& a, const Row& b){ return a.beamPot < b.beamPot; });
    rows.swap(keep);
  }

  if (missing.Length())
    printf("\n  WARNING: volumes in no part, left out:%s\n", missing.Data());

  TString out = outDir;
  if (!out.Length())
    out = PlotDirForCompare(Form("source_stack_%s", cfg), firstPath.Data());
  else
    gSystem->mkdir(out.Data(), kTRUE);
  // thr in keV, zero-padded: thr000, thr300, thr350, thr500 sort in order.
  const TString thrTag = TString::Format("thr%03.0f", thr*1000.0);
  const TString stem   = TString::Format("source_stack_%s_%s", cfg, thrTag.Data());

  // One line per plot in a shared folder's inputs.txt, appended, so a scan
  // over configs and thresholds leaves one record instead of overwriting it.
  PlotInput(out, "");
  PlotInput(out, TString::Format("=== %s ===", stem.Data()).Data());
  PlotInput(out, TString::Format("group     %s", group).Data());
  PlotInput(out, TString::Format("config    %s", cfg).Data());
  PlotInput(out, thr > 0
    ? TString::Format("threshold %.3f MeV, per counter per bucket on edep",
                      thr).Data()
    : "threshold NONE: all energy, every bucket");
  PlotInput(out, "quantity  edep_anc, the volume where the chain started");
  PlotInput(out, "each counter normalised to its own total");
  if (pickList.Length())
    PlotInput(out, TString::Format("intensities asked for:%s", pickList.Data()).Data());
  PlotInput(out, "");

  // ---------------- tables, one per counter ----------------
  const int nb = (int)rows.size();
  for (int c = 0; c < 4; ++c) {
    printf("\n  === %s, B%d, %s: percent of that counter's energy, by where"
           " the chain started ===\n", cfg, c+1,
           thr > 0 ? Form("Edep > %.2f MeV", thr) : "no threshold");
    printf("  %-28s", "POT/spill ->");
    for (int r = 0; r < nb; ++r) printf(" %9.3g", rows[r].beamPot);
    printf("\n  %-28s", "p/bucket  ->");
    for (int r = 0; r < nb; ++r) printf(" %9.0f", rows[r].ppb);
    printf("\n");
    for (int p = 0; p < kNP; ++p) {
      double mx = 0; for (int r = 0; r < nb; ++r) mx = std::max(mx, rows[r].f[p][c]);
      if (mx < 0.005) continue;
      printf("  %-28s", p == 0 ? fillLabel.Data() : kP[p].label);
      for (int r = 0; r < nb; ++r) printf(" %8.2f%%", rows[r].f[p][c]);
      printf("\n");
      for (int r = 0; r < nb; ++r)
        PlotInput(out, TString::Format("B%d %-28s %9.3g  %6.2f%%",
                  c+1, shown0(p, fillLabel), rows[r].beamPot, rows[r].f[p][c]).Data());
    }
  }

  // ---------------- stacked plot: four bars per intensity ----------------
  // Drawn twice.  The cup filling is ~86% everywhere, so on a 0-100 axis every
  // other component is a sliver; the second pass floors the axis just under
  // the filling so the rest is readable.  Same numbers, same stack.
  gStyle->SetOptStat(0);
  const int nbin = nb*4;
  const double lm = 0.085, rm = 0.012, bm = 0.175, tm = 0.075;

  // Floor the zoomed axis just under the smallest cup-filling bar, rounded
  // down to 5%, so the span adapts to how many bars are drawn instead of
  // leaving a fixed 72% that is mostly empty for a short selection.
  double minFill = 100.0;
  for (int r = 0; r < nb; ++r) for (int c = 0; c < 4; ++c)
    minFill = std::min(minFill, rows[r].f[0][c]);
  const double yzoom = std::max(0.0, std::floor((minFill - 2.0)/5.0)*5.0);

  for (int pass = 0; pass < 2; ++pass) {
    const double ymin = pass ? yzoom : 0.0;
    TCanvas* c1 = new TCanvas(Form("ss%d", pass), "source stack", 1500, 760);
    TPad* pMain = new TPad(Form("pM%d",pass), "", 0.00, 0.0, 0.73, 1.0);
    TPad* pLeg  = new TPad(Form("pL%d",pass), "", 0.73, 0.0, 1.00, 1.0);
    pMain->SetLeftMargin(lm); pMain->SetRightMargin(rm);
    pMain->SetBottomMargin(bm); pMain->SetTopMargin(tm);
    pMain->Draw(); pLeg->Draw();
    pMain->cd();

    THStack* hs = new THStack(Form("hs%d",pass), "");
    TLegend* leg = new TLegend(0.02, 0.05, 0.98, 0.95);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.038);

    // A part that never reaches kMinor is a sliver no eye can read and a
    // legend row that earns nothing.  Those are summed into one grey band at
    // the top of the stack; the printed tables above keep every part in full.
    const double kMinor = 0.80;
    std::vector<TString> sLab; std::vector<int> sCol;
    std::vector<std::vector<double> > sVal;   // [band][bar]
    std::vector<double> other(nbin, 0.0);
    bool anyOther = false;
    for (int p = 0; p < kNP; ++p) {
      double mx = 0;
      for (int r = 0; r < nb; ++r) for (int c = 0; c < 4; ++c)
        mx = std::max(mx, rows[r].f[p][c]);
      if (mx < 0.005) continue;
      if (mx < kMinor) {
        for (int r = 0; r < nb; ++r) for (int c = 0; c < 4; ++c)
          other[r*4 + c] += rows[r].f[p][c];
        anyOther = true;
        continue;
      }
      std::vector<double> v(nbin, 0.0);
      for (int r = 0; r < nb; ++r) for (int c = 0; c < 4; ++c)
        v[r*4 + c] = rows[r].f[p][c];
      sLab.push_back(shown0(p, fillLabel)); sCol.push_back(kP[p].col);
      sVal.push_back(v);
    }
    if (anyOther) {
      sLab.push_back(TString::Format("everything else (< %.1f%% each)", kMinor));
      sCol.push_back(kGray+1); sVal.push_back(other);
    }
    for (size_t j = 0; j < sVal.size(); ++j) {
      TH1D* h = new TH1D(Form("h%d_%zu", pass, j), "", nbin, 0, nbin);
      for (int b = 0; b < nbin; ++b) {
        h->SetBinContent(b + 1, sVal[j][b]);
        h->GetXaxis()->SetBinLabel(b + 1, Form("B%d", b%4 + 1));
      }
      h->SetFillColor(sCol[j]); h->SetLineColor(kBlack); h->SetLineWidth(1);
      hs->Add(h);
    }
    hs->SetMaximum(100.0);
    hs->Draw("hist");
    hs->SetMinimum(ymin);
    hs->GetXaxis()->SetLabelSize(nb <= 4 ? 0.040 : 0.030);
    hs->GetYaxis()->SetTitle("percent of that counter's energy");
    hs->GetYaxis()->SetTitleSize(0.040);
    hs->GetYaxis()->SetTitleOffset(1.05);
    pMain->Modified(); pMain->Update();
    for (int i = (int)sLab.size()-1; i >= 0; --i)
      leg->AddEntry(((TH1D*)hs->GetHists()->At(i)), sLab[i], "f");

    // percentage inside each segment tall enough to hold it.  A segment whose
    // middle falls below the floor gets its number pinned just above the axis,
    // so the dominant one is still labelled in the zoomed pass.
    const double span = 100.0 - ymin;
    TLatex tl; tl.SetTextAlign(22);
    tl.SetTextSize((pass ? 0.021 : 0.019) * (nb <= 4 ? 1.35 : 1.0));
    for (int b = 0; b < nbin; ++b) {
      double base = 0;
      for (size_t j = 0; j < sVal.size(); ++j) {
        const double v = sVal[j][b];
        const double mid = base + v/2.0;
        const double visible = std::min(base + v, 100.0) - std::max(base, ymin);
        if (visible >= 0.035*span) {
          tl.SetTextColor(j == 0 ? kWhite : kBlack);
          tl.DrawLatex(b + 0.5,
                       (mid < ymin) ? ymin + 0.025*span : mid, Form("%.1f", v));
        }
        base += v;
      }
    }

    // one POT label under each group of four, plus a rule between groups
    TLatex tp; tp.SetTextAlign(22); tp.SetTextSize(nb <= 4 ? 0.038 : 0.030);
    auto ndcX = [&](double ux){ return lm + (ux/nbin)*(1.0 - lm - rm); };
    for (int r = 0; r < nb; ++r) {
      tp.DrawLatexNDC(ndcX(r*4 + 2.0), bm - 0.075,
                      Form("%.2f", rows[r].beamPot/1e12));
      if (r) {
        TLine* sep = new TLine(r*4, ymin, r*4, 100);
        sep->SetLineColor(kBlack); sep->SetLineWidth(2); sep->Draw();
      }
    }
    tp.SetTextSize(0.028);
    tp.DrawLatexNDC(0.5*(lm + 1.0 - rm), bm - 0.135,
                    "beam-equivalent POT per spill  [#times10^{12}]");

    TLatex th; th.SetTextSize(0.030); th.SetTextAlign(11);
    th.DrawLatexNDC(lm, 1.0 - tm + 0.020,
      Form("%s -- where the chain started, per counter (%% of its own energy),"
           " %s%s", cfg,
           thr > 0 ? Form("E_{dep} > %.2f MeV", thr) : "no threshold",
           pass ? Form(", axis from %.0f%%", yzoom) : ""));
    pLeg->cd(); leg->Draw();
    c1->SaveAs(out + "/" + stem + (pass ? "_zoom.png" : ".png"));
  }

  printf("\n  plots  -> %s/%s.png\n", out.Data(), stem.Data());
  printf("            %s/%s_zoom.png\n", out.Data(), stem.Data());
}
