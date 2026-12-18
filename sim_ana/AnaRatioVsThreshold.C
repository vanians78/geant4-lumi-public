// AnaRatioVsThreshold.C - counter ratios against discriminator threshold, for
// several simulated geometries, with the measured value as a band.
//
//   root -l -b -q AnaRatioVsThreshold.C
//
// Why ratios and not rates: B3/B2 and B4/B2 are set by the geometry and are
// independent of beam intensity, of the absolute light yield and of the POT
// normalisation, all of which carry their own uncertainty.  The measured
// ratios are also the same for NH3 (0.365 / 0.278) and ND3 (0.374 / 0.285)
// while the empty-target classes sit near 0.18 / 0.16, so the ratio reflects
// the geometry rather than what is in the cell.
//
// Run from the repository root: run output lives under sim_root/, plots are
// written to sim_plots/.

#include "PlotDir.h"

static const char* kPal[4] = {"#2a78d6","#eb6834","#1baf7a","#eda100"};
static int Col(int i){ return TColor::GetColor(kPal[i%4]); }

struct Run { const char* tag; const char* path; };

// Measured, Run_Class 1 (NH3), POT-weighted over 2894 spills / 2.97e15 protons.
static const double kD32 = 0.365, kD42 = 0.278;

void AnaRatioVsThreshold()
{
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0);

  TString out = PlotDirForCompare("ratio_vs_threshold");
  PlotInputsReset(out, "counter ratios against discriminator threshold");

  std::vector<Run> runs = {
    {"before the hall survey",        "sim_root/local_20261001_153706/lumi.root"},
    {"+ iron, diagonal, rail",        "sim_root/hall_20261026/lumi.root"},
    {"+ divider 30 mm #rightarrow 2 mm", "sim_root/divider_20261026/lumi.root"},
  };

  const int NT = 61; double TH[NT];
  for (int k = 0; k < NT; ++k) TH[k] = 0.05*k;      // 0 .. 3 MeV

  TCanvas* c = new TCanvas("c","ratios vs threshold",1100,520);
  c->Divide(2,1);

  std::vector<TGraph*> keep;
  for (int which = 0; which < 2; ++which) {         // 0 = B3/B2, 1 = B4/B2
    c->cd(which+1);
    gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13);
    TH1F* fr = gPad->DrawFrame(0.0, 0.0, 3.0, 0.55);
    fr->SetTitle(Form("%s;discriminator threshold (MeV per RF bucket);%s",
                      which ? "B4 / B2" : "B3 / B2",
                      which ? "B4 / B2" : "B3 / B2"));
    fr->GetXaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetTitleSize(0.045);

    // measured band, +-3% to stand for the spill-to-spill spread
    const double d = which ? kD42 : kD32;
    TBox* band = new TBox(0.0, d*0.97, 3.0, d*1.03);
    band->SetFillColorAlpha(kGray+1, 0.35); band->Draw();
    TLine* l = new TLine(0.0, d, 3.0, d);
    l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();

    TLegend* leg = new TLegend(0.40,0.17,0.90,0.40);
    leg->SetBorderSize(0); leg->SetFillStyle(0);
    leg->AddEntry(l, Form("measured, NH_{3}  (%.3f)", d), "l");

    for (size_t r = 0; r < runs.size(); ++r) {
      TFile* f = TFile::Open(runs[r].path);
      if (!f || f->IsZombie()) {
        printf("skip %s\n", runs[r].path);
        if (which == 0)
          PlotInput(out, TString::Format("MISSING  %-34s %s",
                                         runs[r].tag, runs[r].path).Data());
        continue;
      }
      if (which == 0)
        PlotInput(out, TString::Format("%-34s %s", runs[r].tag, runs[r].path).Data());
      TTree* t = (TTree*)f->Get("lumi");
      Int_t npro; Float_t ed[4];
      t->SetBranchAddress("n_proton",&npro); t->SetBranchAddress("edep",ed);
      std::vector<double> cnt(NT*4, 0.0);
      for (Long64_t i = 0; i < t->GetEntries(); ++i) {
        t->GetEntry(i);
        for (int p = 0; p < 4; ++p)
          for (int k = 0; k < NT; ++k) if (ed[p] > TH[k]) cnt[k*4+p] += 1;
      }
      TGraph* g = new TGraph();
      for (int k = 0; k < NT; ++k) {
        if (cnt[k*4+1] < 50) continue;              // ratio is noise below this
        g->SetPoint(g->GetN(), TH[k], cnt[k*4+(which?3:2)]/cnt[k*4+1]);
      }
      g->SetLineColor(Col(r)); g->SetLineWidth(3); g->SetMarkerColor(Col(r));
      g->Draw("L"); keep.push_back(g);
      leg->AddEntry(g, runs[r].tag, "l");
      f->Close();
    }
    leg->Draw();
  }
  c->SaveAs((out + "/ratio_vs_threshold.png").Data());
  printf("wrote %s/ratio_vs_threshold.png  (and inputs.txt)\n", out.Data());
}
