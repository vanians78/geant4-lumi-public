// AnaRun.C - everything one simulated run can tell you, from lumi.root alone.
//
//   root -l -b -q 'sim_ana/AnaRun.C("sim_root/lumi_nh3/lumi.root", 1.5)'
//
// Run from the repository root.  Plots go to sim_plots/<that run's name>/,
// per the rule in PlotDir.h.
//
// lumi.root holds six branches and no particle information: one row per RF
// bucket, with the protons in it and what each counter collected.  That is
// less than it sounds like, but it is enough for six questions:
//
//   pulse_height        what does a counter actually see?
//   rate_vs_threshold   how many counts per proton, at any discriminator cut?
//   ratios_vs_threshold does the geometry match the measured ratios?
//   target_fraction     how much of what we count comes from the target?
//   occupancy           one particle per bucket, or pile-up?
//   coincidence         are the counters seeing the SAME particle?
//
// Deliberately NOT here: anything against bucket_id, which is the event number
// WITHIN a job and repeats once per job in a merged file, so it identifies
// nothing; and any intensity dependence, because n_proton is a Poisson draw
// whose spread is 1% of its mean -- far too narrow to measure a trend.  Use
// AnaIntensity.C across the scan for that.

#include "PlotDir.h"
#include "Measured.h"

static const char* kPal[4] = {"#2a78d6","#eb6834","#1baf7a","#eda100"};
static int Col(int i){ return TColor::GetColor(kPal[i%4]); }
static const char* kNM[4] = {"B1","B2","B3","B4"};

static const double kMipMean = 2.52;

void AnaRun(const char* simFile = "sim_root/lumi_nh3/lumi.root", double thr = 1.5)
{
  const TString out = PlotDirForRun(simFile);
  PickMeasured(simFile);
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0);

  TFile* f = TFile::Open(simFile, "READ");
  if (!f || f->IsZombie()) { printf("cannot open %s\n", simFile); return; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { printf("no lumi tree in %s\n", simFile); return; }

  Int_t   npro, nhit[4];
  Float_t ed[4], edt[4], tgt;
  t->SetBranchAddress("n_proton",    &npro);
  t->SetBranchAddress("edep",         ed);
  t->SetBranchAddress("edep_target",  edt);
  t->SetBranchAddress("nhit",         nhit);
  t->SetBranchAddress("target_edep", &tgt);

  const int NTH = 61;  const double THMAX = 6.0;
  double th[NTH]; for (int k = 0; k < NTH; ++k) th[k] = THMAX*k/(NTH-1);

  // Pair order, used by the coincidence plot.
  const int PA[6] = {0,0,0,1,1,2}, PB[6] = {1,2,3,2,3,3};

  TH1D* hEd[4]; TH1D* hNh[4]; TProfile* pSE[4];
  for (int p = 0; p < 4; ++p) {
    hEd[p] = new TH1D(Form("hEd%d",p), "", 240, 0.0, 12.0);
    hNh[p] = new TH1D(Form("hNh%d",p), "",  16, -0.5, 15.5);
    pSE[p] = new TProfile(Form("pSE%d",p), "", 25, 0.0, 5.0);
  }
  std::vector<double> sing(4*NTH, 0.0), pr(6*NTH, 0.0);
  std::vector<double> eAll(4*NTH, 0.0), eTgt(4*NTH, 0.0);
  // Buckets in each of the three regions the two marker lines cut the
  // spectrum into: below the cut, cut to the MIP mean, above it.
  long reg[4][3]; for (int p = 0; p < 4; ++p) reg[p][0]=reg[p][1]=reg[p][2]=0;
  // buckets in which exactly m of the four counters were over threshold
  std::vector<double> mult(5*NTH, 0.0);
  // maskCount[m][k] = buckets in which EXACTLY the counters in bit-mask m were
  // over threshold k.  Any named combination is then a sum over the masks that
  // contain it, so one pass serves every coincidence below.
  std::vector<double> maskCount(16*NTH, 0.0);
  double pot = 0.0, tgtSum = 0.0, pot2 = 0.0;
  const Long64_t N = t->GetEntries();

  for (Long64_t i = 0; i < N; ++i) {
    t->GetEntry(i);
    pot += npro; pot2 += (double)npro*npro; tgtSum += tgt;
    for (int p = 0; p < 4; ++p) {
      if (ed[p] > 0) {
        hEd[p]->Fill(ed[p]);
        pSE[p]->Fill(ed[p], nhit[p]);
        if      (ed[p] <= thr)      reg[p][0]++;
        else if (ed[p] <= kMipMean) reg[p][1]++;
        else                        reg[p][2]++;
      }
      hNh[p]->Fill(nhit[p]);
    }
    for (int k = 0; k < NTH; ++k) {
      bool over[4];
      for (int p = 0; p < 4; ++p) {
        over[p] = (ed[p] > th[k]);
        if (over[p]) {
          sing[p*NTH+k] += 1.0;
          eAll[p*NTH+k] += ed[p];
          eTgt[p*NTH+k] += edt[p];
        }
      }
      for (int q = 0; q < 6; ++q)
        if (over[PA[q]] && over[PB[q]]) pr[q*NTH+k] += 1.0;
      int nOver = 0, m = 0;
      for (int p = 0; p < 4; ++p) if (over[p]) { ++nOver; m |= (1<<p); }
      mult[nOver*NTH+k] += 1.0;
      maskCount[m*NTH+k] += 1.0;
    }
  }
  printf("%s : %lld buckets, %.4g protons\n", simFile, N, pot);

  // The measured rate at THIS run's intensity, alongside the pooled one.
  // Pooling mixes spill intensities; that only matters where the rate per
  // proton is not flat in intensity, which is B1's problem, not B2-B4's.
  double kMeasInt[4]; for (int p = 0; p < 4; ++p) kMeasInt[p] = kMeas[p];
  const double ppb = pot/N;
  const long nInt = MeasuredAtIntensity(kMeasCls, ppb, 0.15, kMeasInt);
  if (nInt > 0)
    printf("  measured at %.0f protons/bucket (%.2fe12 POT/spill, +-15%%): %ld spills\n",
           ppb, ppb*kBucketsPerSpill/1e12, nInt);
  else
    printf("  no measured spills within 15%% of %.0f protons/bucket -- "
           "pooled value used for both\n", ppb);

  // the threshold grid point nearest the requested cut, for the tables
  int kThr = 0; double best = 1e30;
  for (int k = 0; k < NTH; ++k) if (fabs(th[k]-thr) < best) { best = fabs(th[k]-thr); kThr = k; }

  // ------------------------------------------------ 1. pulse height --------
  TCanvas* c1 = new TCanvas("c1","pulse height",900,620);
  c1->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12);
  gPad->SetTopMargin(0.14);          // room for the two header lines
  double ymax = 0; for (int p = 0; p < 4; ++p) ymax = TMath::Max(ymax, hEd[p]->GetMaximum());
  double xhi = 1.0;
  for (int p = 0; p < 4; ++p)
    for (int b = hEd[p]->GetNbinsX(); b >= 1; --b)
      if (hEd[p]->GetBinContent(b) > 0) { if (hEd[p]->GetBinLowEdge(b+1) > xhi) xhi = hEd[p]->GetBinLowEdge(b+1); break; }
  TH1F* fr1 = gPad->DrawFrame(0.0, 0.5, xhi, ymax*3);
  fr1->SetTitle(";energy deposit in one RF bucket (MeV);buckets");
  fr1->GetXaxis()->SetTitleSize(0.045); fr1->GetYaxis()->SetTitleSize(0.045);
  TLegend* l1 = new TLegend(0.40,0.60,0.93,0.87);
  l1->SetBorderSize(0); l1->SetFillStyle(0); l1->SetTextSize(0.030);
  l1->SetHeader(Form("buckets hit:   total  |  < %.2f  |  %.2f-%.2f  |  > %.2f MeV",
                     thr, thr, kMipMean, kMipMean));
  for (int p = 0; p < 4; ++p) {
    hEd[p]->SetLineColor(Col(p)); hEd[p]->SetLineWidth(2);
    hEd[p]->Draw("HIST SAME");
  }
  for (int p = 0; p < 4; ++p)
    l1->AddEntry(hEd[p], Form("%s   %6ld  |  %6ld  |  %5ld  |  %5ld", kNM[p],
                              (long)hEd[p]->GetEntries(),
                              reg[p][0], reg[p][1], reg[p][2]), "l");

  TLine* mip = new TLine(kMipMean, 0.5, kMipMean, ymax*3);
  mip->SetLineStyle(2); mip->SetLineColor(kGray+2); mip->SetLineWidth(2); mip->Draw();
  TLine* cut = new TLine(thr, 0.5, thr, ymax*3);
  cut->SetLineStyle(3); cut->SetLineColor(kRed+1); cut->SetLineWidth(2); cut->Draw();
  l1->Draw();

  // What the run was: without this the vertical scale means nothing, since
  // "buckets" only has meaning next to how many buckets and protons there were.
  const double pMean = pot/N, pRms = sqrt(pot2/N - pMean*pMean);  // also used above
  TLatex hdr; hdr.SetNDC(); hdr.SetTextSize(0.031); hdr.SetTextColor(kBlack);
  hdr.DrawLatex(0.13, 0.935, Form("%lld buckets #times %.0f protons/bucket (rms %.0f) = %.3g protons on target",
                                  N, pMean, pRms, pot));
  hdr.SetTextSize(0.027);
  hdr.SetTextColor(kRed+1);
  hdr.DrawLatex(0.13, 0.885, Form("dotted: cut %.2f MeV", thr));
  hdr.SetTextColor(kGray+3);
  hdr.DrawLatex(0.33, 0.885, Form("dashed: MIP mean %.2f MeV for 12.7 mm EJ-200", kMipMean));

  c1->SaveAs((out + "/pulse_height.png").Data());

  // ------------------------------------------------ 2. rate vs threshold ---
  // The measured rate is a known NUMBER at an UNKNOWN threshold: nobody has
  // yet converted the discriminator's mV setting into MeV.  So it is drawn as
  // a horizontal line, not a point, and the question the plot asks is where
  // the simulated curve meets it.  A counter whose curve starts below its line
  // at zero threshold can never meet it, since cutting only lowers the rate.
  TCanvas* c2 = new TCanvas("c2","rate",950,650);
  c2->SetLogy(); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.12);
  gPad->SetTopMargin(0.15);
  // Frame from the data: a fixed range wastes decades and squashes the curves.
  double lo2 = 1e30, hi2 = 0;
  for (int p = 0; p < 4; ++p) {
    for (int k = 0; k < NTH; ++k) {
      double r = sing[p*NTH+k]/pot;
      if (r > 0) { if (r < lo2) lo2 = r; if (r > hi2) hi2 = r; }
    }
    if (kMeas[p]    < lo2) lo2 = kMeas[p];
    if (kMeas[p]    > hi2) hi2 = kMeas[p];
    if (kMeasInt[p] < lo2) lo2 = kMeasInt[p];
    if (kMeasInt[p] > hi2) hi2 = kMeasInt[p];
  }
  TH1F* fr2 = gPad->DrawFrame(0.0, lo2/3.0, THMAX, hi2*3.0);
  fr2->SetTitle(";discriminator threshold (MeV per RF bucket);counts per proton");
  fr2->GetXaxis()->SetTitleSize(0.045); fr2->GetYaxis()->SetTitleSize(0.045);
  TLegend* l2 = new TLegend(0.17,0.17,0.62,0.42);
  l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.028);
  for (int p = 0; p < 4; ++p) {
    TGraph* g = new TGraph();
    for (int k = 0; k < NTH; ++k) if (sing[p*NTH+k] > 0)
      g->SetPoint(g->GetN(), th[k], sing[p*NTH+k]/pot);
    g->SetLineColor(Col(p)); g->SetLineWidth(3); g->Draw("L");

    // Pooled over every spill of the class: faint, for reference.
    TLine* ml = new TLine(0.0, kMeas[p], THMAX, kMeas[p]);
    ml->SetLineColor(Col(p)); ml->SetLineStyle(3); ml->SetLineWidth(1); ml->Draw();
    // Matched to THIS run's intensity: the comparison that actually applies.
    TLine* mi = new TLine(0.0, kMeasInt[p], THMAX, kMeasInt[p]);
    mi->SetLineColor(Col(p)); mi->SetLineStyle(2); mi->SetLineWidth(3); mi->Draw();

    // where the simulated curve first falls to the intensity-matched rate
    double xcross = -1;
    for (int k = 0; k < NTH; ++k) {
      double r = sing[p*NTH+k]/pot;
      if (r <= kMeasInt[p]) {
        if (k == 0) break;                       // already below at zero: no crossing
        double r0 = sing[p*NTH+k-1]/pot;         // linear in log(rate)
        double f  = (log(r0) - log(kMeasInt[p])) / (log(r0) - log(r));
        xcross = th[k-1] + f*(th[k]-th[k-1]);
        break;
      }
    }
    double r0 = sing[p*NTH+0]/pot;
    if (xcross > 0) {
      TMarker* mk = new TMarker(xcross, kMeas[p], 29);
      mk->SetMarkerColor(Col(p)); mk->SetMarkerSize(2.2); mk->Draw();
      l2->AddEntry(g, Form("%s   meets matched data at %.2f MeV   (%.2f#times at zero cut)",
                           kNM[p], xcross, r0/kMeasInt[p]), "l");
    } else if (r0 < kMeasInt[p]) {
      // Zero threshold is the highest rate attainable, so if the curve starts
      // below the data no cut can ever reach it.  This is a real failure.
      l2->AddEntry(g, Form("%s   CANNOT reach matched data   (only %.2f#times at zero cut)",
                           kNM[p], r0/kMeasInt[p]), "l");
    } else {
      // Still above the data at the right-hand edge: it crosses, off-plot.
      l2->AddEntry(g, Form("%s   still %.1f#times data at %.0f MeV   (%.1f#times at zero cut)",
                           kNM[p], (sing[p*NTH+NTH-1]/pot)/kMeasInt[p], THMAX,
                           r0/kMeasInt[p]), "l");
    }
  }
  l2->Draw();
  TLatex h2; h2.SetNDC();
  h2.SetTextSize(0.030); h2.SetTextColor(kBlack);
  h2.DrawLatex(0.14, 0.935, Form("%lld buckets #times %.0f protons/bucket (rms %.0f) = %.3g protons on target",
                                 N, pot/N, sqrt(pot2/N - (pot/N)*(pot/N)), pot));
  h2.SetTextSize(0.026); h2.SetTextColor(kGray+3);
  h2.DrawLatex(0.14, 0.890, Form("bold dashed: measured at %.0f p/bucket (%ld spills).  Faint dotted: pooled over all intensities.  %s",
                                 ppb, nInt, kMeasLabel.Data()));
  h2.DrawLatex(0.14, 0.855, "star: threshold at which the simulation would reproduce the matched value (the real threshold is not yet known)");
  c2->SaveAs((out + "/rate_vs_threshold.png").Data());

  // ------------------------------------------------ 3. ratios --------------
  // LOG y: B1/B2 is about 2.2 while B4/B2 is about 0.19, so a linear frame
  // tall enough for one hides the others.  A frame that stopped at 0.60 drew
  // the B1/B2 curve off-scale while still advertising it in the legend.
  TCanvas* c3 = new TCanvas("c3","ratios",900,620);
  c3->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12);
  gPad->SetTopMargin(0.10);
  const int RW[3] = {0,2,3}; const double RM[3] = {kD12,kD32,kD42};
  const double RMI[3] = { kMeasInt[1] > 0 ? kMeasInt[0]/kMeasInt[1] : kD12,
                          kMeasInt[1] > 0 ? kMeasInt[2]/kMeasInt[1] : kD32,
                          kMeasInt[1] > 0 ? kMeasInt[3]/kMeasInt[1] : kD42 };
  const char* RN[3] = {"B1 / B2","B3 / B2","B4 / B2"};

  double lo3 = 1e30, hi3 = 0;
  {
    const int RW0[3] = {0,2,3}; const double RM0[3] = {kD12,kD32,kD42};
    for (int r = 0; r < 3; ++r) {
      for (int k = 0; k < NTH; ++k) {
        if (sing[1*NTH+k] < 50) continue;
        double v = sing[RW0[r]*NTH+k]/sing[1*NTH+k];
        if (v > 0) { if (v < lo3) lo3 = v; if (v > hi3) hi3 = v; }
      }
      if (RM0[r] < lo3) lo3 = RM0[r];
      if (RM0[r] > hi3) hi3 = RM0[r];
    }
  }
  for (int r = 0; r < 3; ++r) { if (RMI[r] < lo3) lo3 = RMI[r]; if (RMI[r] > hi3) hi3 = RMI[r]; }
  TH1F* fr3 = gPad->DrawFrame(0.0, lo3/1.8, THMAX, hi3*1.8);
  fr3->SetTitle(";discriminator threshold (MeV per RF bucket);ratio to B2");
  fr3->GetXaxis()->SetTitleSize(0.045); fr3->GetYaxis()->SetTitleSize(0.045);
  TLegend* l3 = new TLegend(0.20,0.40,0.70,0.63);
  l3->SetBorderSize(0); l3->SetFillStyle(0); l3->SetTextSize(0.029);
  for (int r = 0; r < 3; ++r) {
    // The band is the intensity-matched measurement; the thin line is the
    // value pooled over all spill intensities, kept for reference.
    TBox* b = new TBox(0.0, RMI[r]*0.97, THMAX, RMI[r]*1.03);
    b->SetFillColorAlpha(Col(RW[r]), 0.22); b->Draw();
    TLine* lp = new TLine(0.0, RM[r], THMAX, RM[r]);
    lp->SetLineColor(Col(RW[r])); lp->SetLineStyle(3); lp->SetLineWidth(1); lp->Draw();
    TGraph* g = new TGraph();
    for (int k = 0; k < NTH; ++k) {
      if (sing[1*NTH+k] < 50) continue;            // ratio is noise below this
      g->SetPoint(g->GetN(), th[k], sing[RW[r]*NTH+k]/sing[1*NTH+k]);
    }
    g->SetLineColor(Col(RW[r])); g->SetLineWidth(3); g->Draw("L");
    l3->AddEntry(g, Form("%s   (matched %.3f, pooled %.3f)", RN[r], RMI[r], RM[r]), "l");
  }
  l3->Draw();
  TLatex h3; h3.SetNDC(); h3.SetTextSize(0.028); h3.SetTextColor(kGray+3);
  h3.DrawLatex(0.13, 0.93, Form("band: measured #pm3%% at %.0f p/bucket.  Dotted: pooled over all intensities.  %s",
                                ppb, kMeasLabel.Data()));
  c3->SaveAs((out + "/ratios_vs_threshold.png").Data());

  // ------------------------------------------------ 4. target fraction -----
  TCanvas* c4 = new TCanvas("c4","target fraction",900,620);
  gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12);
  TH1F* fr4 = gPad->DrawFrame(0.0, 0.0, THMAX, 1.15);
  fr4->SetTitle(";discriminator threshold (MeV per RF bucket);fraction of collected energy whose ancestor is the target");
  fr4->GetXaxis()->SetTitleSize(0.045); fr4->GetYaxis()->SetTitleSize(0.035);
  TLegend* l4 = new TLegend(0.58,0.18,0.89,0.40);
  l4->SetBorderSize(0); l4->SetFillStyle(0);
  for (int p = 0; p < 4; ++p) {
    TGraph* g = new TGraph();
    for (int k = 0; k < NTH; ++k) {
      if (sing[p*NTH+k] < 50 || eAll[p*NTH+k] <= 0) continue;
      g->SetPoint(g->GetN(), th[k], eTgt[p*NTH+k]/eAll[p*NTH+k]);
    }
    g->SetLineColor(Col(p)); g->SetLineWidth(3); g->Draw("L");
    l4->AddEntry(g, kNM[p], "l");
  }
  TLine* one = new TLine(0.0,1.0,THMAX,1.0);
  one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();
  l4->Draw();
  c4->SaveAs((out + "/target_fraction.png").Data());

  // ------------------------------------------------ 5. occupancy -----------
  TCanvas* c5 = new TCanvas("c5","occupancy",900,620);
  c5->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12);
  TH1F* fr5 = gPad->DrawFrame(-0.5, 0.5, 10.5, N*3);
  fr5->SetTitle(";steps recorded in the counter in one RF bucket;buckets");
  fr5->GetXaxis()->SetTitleSize(0.045); fr5->GetYaxis()->SetTitleSize(0.045);
  TLegend* l5 = new TLegend(0.52,0.62,0.89,0.88);
  l5->SetBorderSize(0); l5->SetFillStyle(0);
  for (int p = 0; p < 4; ++p) {
    hNh[p]->SetLineColor(Col(p)); hNh[p]->SetLineWidth(2); hNh[p]->Draw("HIST SAME");
    double occ = 100.0*(N - hNh[p]->GetBinContent(hNh[p]->FindBin(0)))/N;
    l5->AddEntry(hNh[p], Form("%s   %.2f%% of buckets hit", kNM[p], occ), "l");
  }
  l5->Draw();
  c5->SaveAs((out + "/occupancy.png").Data());

  // ------------------------------------------------ 6. coincidences --------
  // P(both) over P(i)P(j).  1 means the two counters fire independently;
  // much more than 1 means the same particle, or the same shower, crossed
  // both -- which is what makes a telescope a telescope rather than two
  // counters watching unrelated background.
  TCanvas* c6 = new TCanvas("c6","coincidence",900,620);
  c6->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.14);
  TH1F* hEnh = new TH1F("hEnh","",6,0,6);
  double enh[6];
  for (int q = 0; q < 6; ++q) {
    double pi = sing[PA[q]*NTH+kThr]/N, pj = sing[PB[q]*NTH+kThr]/N;
    double pij = pr[q*NTH+kThr]/N;
    enh[q] = (pi*pj > 0) ? pij/(pi*pj) : 0.0;
    hEnh->SetBinContent(q+1, enh[q]);
    hEnh->GetXaxis()->SetBinLabel(q+1, Form("%s#upoint%s", kNM[PA[q]], kNM[PB[q]]));
  }
  hEnh->SetFillColor(TColor::GetColor("#2a78d6")); hEnh->SetLineColor(kBlack);
  hEnh->GetXaxis()->SetLabelSize(0.055);
  hEnh->GetYaxis()->SetTitle("P(both) / P(i)#upointP(j)   -- 1 = independent");
  hEnh->GetYaxis()->SetTitleSize(0.040);
  hEnh->SetMinimum(0.5); hEnh->SetMaximum(enh[0]>0?300:10);
  hEnh->Draw("HIST");
  TLine* indep = new TLine(0,1.0,6,1.0);
  indep->SetLineStyle(2); indep->SetLineColor(kRed+1); indep->SetLineWidth(2); indep->Draw();
  TLatex t6; t6.SetTextSize(0.030);
  for (int q = 0; q < 6; ++q) t6.DrawLatex(q+0.18, enh[q]*1.15, Form("%.0fx", enh[q]));
  c6->SaveAs((out + "/coincidence.png").Data());

  // ------------------------------------------------ 7. steps vs energy -----
  // How many steps the counter recorded, against how much energy the bucket
  // deposited.  A clean minimum-ionising traversal is ONE straight track
  // through the slab: few steps for a lot of energy.  So the dip at the MIP
  // peak is a topology statement, independent of any dE/dx arithmetic -- it
  // says the peak is where the detector sees its simplest events.  Either
  // side of it the step count rises: soft multi-particle buckets below,
  // stopping or heavily-ionising particles above.
  TCanvas* c7 = new TCanvas("c7","steps vs energy",900,620);
  gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12); gPad->SetTopMargin(0.10);
  // Blank any bin without the statistics to mean anything: above ~4 MeV B4
  // has a handful of buckets per bin and the profile swings between 0 and 8,
  // which is noise that reads as structure.
  const double kMinEnt = 15;
  for (int p = 0; p < 4; ++p)
    for (int b = 1; b <= pSE[p]->GetNbinsX(); ++b)
      if (pSE[p]->GetBinEntries(b) < kMinEnt) { pSE[p]->SetBinContent(b, 0); pSE[p]->SetBinEntries(b, 0); }

  TH1F* fr7 = gPad->DrawFrame(0.0, 0.0, 5.0, 8.0);
  fr7->SetTitle(";energy deposit in one RF bucket (MeV);mean steps recorded in that bucket");
  fr7->GetXaxis()->SetTitleSize(0.045); fr7->GetYaxis()->SetTitleSize(0.042);
  TLine* mip7 = new TLine(kMipMean, 0.0, kMipMean, 8.0);
  mip7->SetLineStyle(2); mip7->SetLineColor(kGray+2); mip7->SetLineWidth(2); mip7->Draw();
  TLegend* l7 = new TLegend(0.17,0.66,0.42,0.88);
  l7->SetBorderSize(0); l7->SetFillStyle(0);
  for (int p = 0; p < 4; ++p) {
    pSE[p]->SetLineColor(Col(p)); pSE[p]->SetLineWidth(3);
    pSE[p]->SetMarkerColor(Col(p)); pSE[p]->SetMarkerStyle(20); pSE[p]->SetMarkerSize(0.8);
    pSE[p]->Draw("E1 SAME");
    l7->AddEntry(pSE[p], kNM[p], "l");
  }
  l7->Draw();
  TLatex h7; h7.SetNDC(); h7.SetTextSize(0.028); h7.SetTextColor(kGray+3);
  h7.DrawLatex(0.13, 0.93, Form("dashed: MIP mean %.2f MeV.  Bins with fewer than %.0f buckets are dropped.", kMipMean, kMinEnt));
  c7->SaveAs((out + "/steps_vs_energy.png").Data());

  // ------------------------------------------------ 8. coincidences --------
  // Every named combination: four singles, the six pairs, the two adjacent
  // triples, and the four-fold.  Because edep is already summed over the RF
  // bucket, a coincidence here is simply "both were over threshold in the same
  // 18.8 ns window" -- no timing logic is applied or needed.
  struct Combo { int mask; const char* name; int style; int width; const char* col; };
  const Combo CB[13] = {
    {0x1,"B1",            1,3,"#2a78d6"}, {0x2,"B2",            1,3,"#eb6834"},
    {0x4,"B3",            1,3,"#1baf7a"}, {0x8,"B4",            1,3,"#eda100"},
    {0x3,"B1#upointB2",   2,2,"#2a78d6"}, {0x5,"B1#upointB3",   2,2,"#eb6834"},
    {0x9,"B1#upointB4",   2,2,"#1baf7a"}, {0x6,"B2#upointB3",   2,2,"#eda100"},
    {0xA,"B2#upointB4",   2,2,"#8e44ad"}, {0xC,"B3#upointB4",   2,2,"#16a085"},
    {0x7,"B1#upointB2#upointB3", 4,3,"#c0392b"},
    {0xE,"B2#upointB3#upointB4", 4,3,"#2c3e50"},
    {0xF,"B1#upointB2#upointB3#upointB4", 1,4,"#111111"} };

  TCanvas* c8 = new TCanvas("c8","coincidence rates",1250,700);
  c8->SetLogy();
  gPad->SetLeftMargin(0.11); gPad->SetBottomMargin(0.12);
  gPad->SetRightMargin(0.26); gPad->SetTopMargin(0.12);
  // Rate of every combination at the reference threshold, used both to set
  // the frame and to order the legend so that its top-to-bottom order matches
  // the curves' -- with 13 lines that is what makes it readable.
  double cbRate[13], lo8 = 1e30, hi8 = 0;
  for (int c = 0; c < 13; ++c) {
    double nThr = 0;
    for (int m = 0; m < 16; ++m)
      if ((m & CB[c].mask) == CB[c].mask) nThr += maskCount[m*NTH+kThr];
    cbRate[c] = nThr/pot;
    for (int k = 0; k < NTH; ++k) {
      double n = 0;
      for (int m = 0; m < 16; ++m)
        if ((m & CB[c].mask) == CB[c].mask) n += maskCount[m*NTH+k];
      double r = n/pot;
      if (r > 0) { if (r < lo8) lo8 = r; if (r > hi8) hi8 = r; }
    }
  }
  int ord[13]; for (int i = 0; i < 13; ++i) ord[i] = i;
  for (int i = 0; i < 13; ++i)
    for (int j = i+1; j < 13; ++j)
      if (cbRate[ord[j]] > cbRate[ord[i]]) { int tmp = ord[i]; ord[i] = ord[j]; ord[j] = tmp; }

  TH1F* fr8 = gPad->DrawFrame(0.0, lo8/2.5, THMAX, hi8*2.5);
  fr8->SetTitle(";discriminator threshold (MeV per RF bucket);counts per proton");
  fr8->GetXaxis()->SetTitleSize(0.045); fr8->GetYaxis()->SetTitleSize(0.045);
  TLegend* l8 = new TLegend(0.745,0.13,0.995,0.88);
  l8->SetBorderSize(0); l8->SetFillStyle(0); l8->SetTextSize(0.026);
  for (int i = 0; i < 13; ++i) {
    const int c = ord[i];
    TGraph* g = new TGraph();
    for (int k = 0; k < NTH; ++k) {
      double n = 0;
      for (int m = 0; m < 16; ++m)
        if ((m & CB[c].mask) == CB[c].mask) n += maskCount[m*NTH+k];
      if (n > 0) g->SetPoint(g->GetN(), th[k], n/pot);
    }
    g->SetLineColor(TColor::GetColor(CB[c].col));
    g->SetLineStyle(CB[c].style); g->SetLineWidth(CB[c].width);
    g->Draw("L");
    l8->AddEntry(g, Form("%-10s %.2e", CB[c].name, cbRate[c]), "l");
  }
  l8->Draw();
  TLatex h8; h8.SetNDC(); h8.SetTextSize(0.029); h8.SetTextColor(kBlack);
  h8.DrawLatex(0.11, 0.945, Form("%s   --   %lld buckets #times %.0f protons/bucket = %.3g protons on target",
                                 kMeasLabel.Data(), N, pot/N, pot));
  h8.SetTextSize(0.025); h8.SetTextColor(kGray+3);
  h8.DrawLatex(0.11, 0.905, Form("solid = singles, dashed = pairs, dash-dot = triples, black = 4-fold.  Legend value is the rate at %.2f MeV.", th[kThr]));
  c8->SaveAs((out + "/coincidence_rates.png").Data());

  // ------------------------------------------------ 9. measured spread -----
  // "Buckets against counts per POT" is degenerate within one run: POT is a
  // constant, so the rate IS the bucket count divided by it and the plot is a
  // straight line.  What is NOT degenerate is the spill-to-spill spread of the
  // MEASURED rate, which exists only on the data side: this whole run is about
  // 1/650 of one spill, so the simulation yields a single number, not a
  // distribution.  So: histogram the measured per-spill rate, and mark where
  // the simulation sits.
  TFile* fd = TFile::Open("lumi_data/lumi.root", "READ");
  if (!fd || fd->IsZombie()) {
    printf("  (no lumi_data/lumi.root: skipping the measured-spread plot)\n");
  } else {
    TTree* td = (TTree*)fd->Get("lumi");
    Int_t rc, bc[4]; Double_t g2;
    td->SetBranchAddress("Run_Class", &rc); td->SetBranchAddress("G2SEM", &g2);
    td->SetBranchAddress("B1", &bc[0]); td->SetBranchAddress("B2", &bc[1]);
    td->SetBranchAddress("B3", &bc[2]); td->SetBranchAddress("B4", &bc[3]);

    TH1D* hR[4];
    for (int p = 0; p < 4; ++p)
      hR[p] = new TH1D(Form("hR%d",p), "", 60, 0.0, 3.0*kMeas[p]);
    long nsp = 0;
    for (Long64_t i = 0; i < td->GetEntries(); ++i) {
      td->GetEntry(i);
      // A handful of spills carry an absurd G2SEM -- the smallest is 3.4e8
      // against a median of 9.3e11 -- and dividing by a near-zero POT turns
      // them into rates a thousand times the median.  Three such runs alone
      // put the apparent class-3 run-to-run spread at 635%.  Cut them.
      if (rc != kMeasCls || g2 < 1e11) continue;
      ++nsp;
      for (int p = 0; p < 4; ++p) hR[p]->Fill(bc[p]/g2);
    }

    TCanvas* c9 = new TCanvas("c9","measured spread",1150,800);
    c9->Divide(2,2);
    for (int p = 0; p < 4; ++p) {
      c9->cd(p+1); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
      gPad->SetTopMargin(0.22);        // three lines of annotation above the frame
      hR[p]->SetLineColor(Col(p)); hR[p]->SetLineWidth(2);
      hR[p]->SetFillColorAlpha(Col(p), 0.25);
      hR[p]->GetXaxis()->SetTitle(Form("%s counts per proton, one entry per spill", kNM[p]));
      hR[p]->GetYaxis()->SetTitle("spills");
      hR[p]->GetXaxis()->SetTitleSize(0.048); hR[p]->GetYaxis()->SetTitleSize(0.048);
      hR[p]->Draw("HIST");
      double simR = sing[p*NTH+kThr]/pot;
      // Quote the SAME number the other plots compare against: the POT-weighted
      // mean from Measured.h, not this histogram's unweighted per-spill mean.
      // The two differ by ~5% even after the POT cut, because an unweighted
      // mean gives a low-POT spill the same vote as a full one.  The histogram
      // still supplies the SPREAD, which is what it is here to show.
      TLine* lm = new TLine(kMeas[p], 0, kMeas[p], hR[p]->GetMaximum()*1.05);
      lm->SetLineColor(Col(p)); lm->SetLineWidth(3); lm->SetLineStyle(2); lm->Draw();
      TLine* ls = new TLine(simR, 0, simR, hR[p]->GetMaximum()*1.05);
      ls->SetLineColor(kBlack); ls->SetLineWidth(3); ls->Draw();
      TLine* li = new TLine(kMeasInt[p], 0, kMeasInt[p], hR[p]->GetMaximum()*1.05);
      li->SetLineColor(kGray+2); li->SetLineWidth(3); li->SetLineStyle(7); li->Draw();
      TLatex t9; t9.SetNDC(); t9.SetTextSize(0.037);
      t9.DrawLatex(0.14, 0.955, Form("%s   pooled %.3e (spread #pm%.0f%%)",
                   kNM[p], kMeas[p],
                   hR[p]->GetMean() > 0 ? 100.0*hR[p]->GetRMS()/hR[p]->GetMean() : 0.0));
      t9.DrawLatex(0.14, 0.915, Form("at %.0f p/bucket: %.3e  (%ld spills)",
                   ppb, kMeasInt[p], nInt));
      t9.DrawLatex(0.14, 0.875, Form("simulated %.3e = %.2f#times pooled, %.2f#times matched",
                   simR, kMeas[p] > 0 ? simR/kMeas[p] : 0.0,
                   kMeasInt[p] > 0 ? simR/kMeasInt[p] : 0.0));
    }
    c9->cd(0);
    TLatex h9; h9.SetNDC(); h9.SetTextSize(0.020); h9.SetTextColor(kGray+3);
    h9.DrawLatex(0.02, 0.985, Form("measured: %s, %ld spills with G2SEM > 1e11.  Black line = this simulation"
                                   " at %.2f MeV, dashed = POT-weighted measured mean (one run = 1/%.0f of a spill).",
                                   kMeasLabel.Data(), nsp, th[kThr], 1.026e12/pot));
    c9->SaveAs((out + "/measured_spread.png").Data());
    fd->Close();
  }

  // ------------------------------------------------ tables -----------------
  printf("\n=== at %.2f MeV ===\n", th[kThr]);
  printf("%-4s %10s %14s %12s %10s %10s\n",
         "", "counts", "per proton", "sim/measured", "ratio/B2", "tgt frac");
  for (int p = 0; p < 4; ++p) {
    double r = sing[p*NTH+kThr]/pot;
    printf("%-4s %10.0f %14.3e %12.3f %10.3f %9.1f%%\n", kNM[p],
           sing[p*NTH+kThr], r, r/kMeas[p],
           sing[1*NTH+kThr] > 0 ? sing[p*NTH+kThr]/sing[1*NTH+kThr] : 0.0,
           eAll[p*NTH+kThr] > 0 ? 100.0*eTgt[p*NTH+kThr]/eAll[p*NTH+kThr] : 0.0);
  }
  printf("%-4s %10s %14s %12s %10s\n", "meas", "", "", "", "");
  printf("     B3/B2 %.3f   B4/B2 %.3f   B1/B2 %.3f\n", kD32, kD42, kD12);

  printf("\n=== coincidence enhancement at %.2f MeV ===\n", th[kThr]);
  for (int q = 0; q < 6; ++q)
    printf("  %s.%s  %7.1fx\n", kNM[PA[q]], kNM[PB[q]], enh[q]);

  printf("\nenergy deposited in the target: %.4g MeV total, %.3g MeV per proton\n",
         tgtSum, tgtSum/pot);

  FILE* s = fopen((out + "/summary.txt").Data(), "w");
  if (s) {
    fprintf(s, "%s\n%lld buckets, %.6g protons, threshold %.2f MeV\n\n",
            simFile, N, pot, th[kThr]);
    for (int p = 0; p < 4; ++p)
      fprintf(s, "%-3s counts %9.0f   per proton %.4e   sim/meas %.3f   target %.1f%%\n",
              kNM[p], sing[p*NTH+kThr], sing[p*NTH+kThr]/pot,
              (sing[p*NTH+kThr]/pot)/kMeas[p],
              eAll[p*NTH+kThr] > 0 ? 100.0*eTgt[p*NTH+kThr]/eAll[p*NTH+kThr] : 0.0);
    fprintf(s, "\ncoincidence enhancement over independence:\n");
    for (int q = 0; q < 6; ++q)
      fprintf(s, "  %s.%s %7.1fx\n", kNM[PA[q]], kNM[PB[q]], enh[q]);
    fclose(s);
  }
  printf("\nwrote 9 plots and summary.txt to %s/\n", out.Data());
  f->Close();
}
