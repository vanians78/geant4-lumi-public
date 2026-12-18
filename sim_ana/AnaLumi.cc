/*
 * AnaLumi.cc - luminosity monitor analysis from the slim per-bucket output
 *
 * Reads lumi.root, which holds one row per RF bucket: the proton count and
 * the energy each of B1-B4 collected over that bucket.  The bucket is the
 * window the discriminator and scaler see, so a row is a counting opportunity
 * and a "count" is simply edep above threshold.
 *
 * The threshold is not baked into the simulation, so it is scanned here.
 * Everything downstream -- singles rates, coincidences, the B4/POT number
 * that compares with the measured B4/G2SEM -- is a function of it.
 *
 * Usage: root -l -b -q AnaLumi.cc      (expects lumi.root in the cwd)
 */

#include "PlotDir.h"

#include <iostream>
#include <fstream>
#include <cmath>

const int NPMT = 4;
const int PMT_COLOUR[NPMT] = { kBlue+1, kRed+1, kGreen+3, kMagenta+2 };

// One simulated run in, so the plots mirror its sim_root directory name.
// Run from the repository root:
//   root -l -b -q 'sim_ana/AnaLumi.cc("sim_root/lumi_nh3/lumi.root")'
void AnaLumi(const char* simFile = "sim_root/lumi_nh3/lumi.root")
{
    gStyle->SetOptStat(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);

    TFile* f = TFile::Open(simFile, "READ");
    if (!f || f->IsZombie()) {
        std::cout << "ERROR: cannot open lumi.root\n"
                  << "Run with /testhadr/DetailedOutput false first "
                  << "(Hadr01/macro_slim.in does this).\n";
        return;
    }
    TTree* t = (TTree*)f->Get("lumi");
    if (!t) { std::cout << "ERROR: no 'lumi' tree in lumi.root\n"; return; }

    int   bucket_id, n_proton, nhit[NPMT];
    float edep[NPMT], edep_target[NPMT], target_edep;
    t->SetBranchAddress("bucket_id",   &bucket_id);
    t->SetBranchAddress("n_proton",    &n_proton);
    t->SetBranchAddress("edep",         edep);
    t->SetBranchAddress("edep_target",  edep_target);
    t->SetBranchAddress("nhit",         nhit);
    t->SetBranchAddress("target_edep", &target_edep);

    const Long64_t nb = t->GetEntries();
    if (nb == 0) { std::cout << "ERROR: lumi tree is empty\n"; return; }

    const TString out = PlotDirForRun(simFile);

    // ---- threshold grid, in MeV of deposit per bucket ----------------------
    // 0 is included so the first point is "every bucket with any energy".
    const int NTH = 60;
    const double TH_MAX = 12.0;
    double th[NTH];
    for (int i = 0; i < NTH; ++i) th[i] = TH_MAX * i / (NTH - 1);

    // ---- accumulators ------------------------------------------------------
    double pot = 0.0;                        // protons on target
    long   singles[NPMT][NTH];               // buckets with B_i over threshold
    long   fourfold[NTH];                    // all four over threshold
    long   b1b4[NTH];                        // B1 and B4, the measured pair
    for (int p = 0; p < NPMT; ++p)
        for (int i = 0; i < NTH; ++i) singles[p][i] = 0;
    for (int i = 0; i < NTH; ++i) { fourfold[i] = 0; b1b4[i] = 0; }

    TH1D* hEdep[NPMT];
    TH1D* hNhit[NPMT];
    for (int p = 0; p < NPMT; ++p) {
        hEdep[p] = new TH1D(Form("hEdep%d", p+1),
                            Form("B%d bucket energy;energy in bucket (MeV);buckets", p+1),
                            200, 0.0, 20.0);
        hNhit[p] = new TH1D(Form("hNhit%d", p+1),
                            Form("B%d hits per bucket;hits;buckets", p+1),
                            40, -0.5, 39.5);
        hEdep[p]->SetLineColor(PMT_COLOUR[p]);
        hEdep[p]->SetLineWidth(2);
        hNhit[p]->SetLineColor(PMT_COLOUR[p]);
        hNhit[p]->SetLineWidth(2);
    }

    // For the clustering factor: mean and variance of hits per bucket.
    double sumHit = 0.0, sumHit2 = 0.0;
    double edepSum[NPMT] = {0,0,0,0}, edepTgtSum[NPMT] = {0,0,0,0};

    for (Long64_t i = 0; i < nb; ++i) {
        t->GetEntry(i);
        pot += n_proton;

        int hitsThisBucket = 0;
        for (int p = 0; p < NPMT; ++p) {
            hEdep[p]->Fill(edep[p]);
            hNhit[p]->Fill(nhit[p]);
            hitsThisBucket += nhit[p];
            edepSum[p]    += edep[p];
            edepTgtSum[p] += edep_target[p];
        }
        sumHit  += hitsThisBucket;
        sumHit2 += double(hitsThisBucket) * hitsThisBucket;

        for (int i2 = 0; i2 < NTH; ++i2) {
            bool all = true, has1 = false, has4 = false;
            for (int p = 0; p < NPMT; ++p) {
                const bool over = (edep[p] > th[i2]);
                if (over) singles[p][i2]++; else all = false;
                if (p == 0 && over) has1 = true;
                if (p == 3 && over) has4 = true;
            }
            if (all) fourfold[i2]++;
            if (has1 && has4) b1b4[i2]++;
        }
    }

    const double meanHit = sumHit / nb;
    const double varHit  = (sumHit2 - nb * meanHit * meanHit) / (nb - 1.0);
    const double fano    = (meanHit > 0.0) ? varHit / meanHit : 0.0;

    std::cout << "\n================ lumi.root ================\n"
              << "RF buckets            " << nb << "\n"
              << "protons on target     " << pot << "\n"
              << "protons per bucket    " << pot / nb << "\n";

    // ---- rate per counter, per POT, at a few thresholds --------------------
    // Errors carry the clustering factor: hits arrive in showers, so the
    // number of independent things is smaller than the number of counts and
    // sqrt(N) understates the error by sqrt(fano).
    const double showThr[] = { 0.0, 1.0, 2.0, 4.0, 6.0 };
    const int nShow = sizeof(showThr)/sizeof(showThr[0]);
    std::cout << "\nrate per POT (error includes the clustering factor "
              << Form("%.1f", fano) << ")\n"
              << "threshold  "
              << "         B1              B2              B3              B4"
              << "        4-fold      B1.B4\n";
    for (int s = 0; s < nShow; ++s) {
        int i2 = 0; double best = 1e9;
        for (int k = 0; k < NTH; ++k)
            if (fabs(th[k] - showThr[s]) < best) { best = fabs(th[k] - showThr[s]); i2 = k; }
        std::cout << Form("%6.2f MeV", th[i2]);
        for (int p = 0; p < NPMT; ++p) {
            const double r = singles[p][i2] / pot;
            const double e = (singles[p][i2] > 0)
                           ? r * sqrt(fano / double(singles[p][i2])) : 0.0;
            std::cout << Form("  %8.2e+-%-6.1e", r, e);
        }
        std::cout << Form("   %8.2e   %8.2e", fourfold[i2]/pot, b1b4[i2]/pot);
        std::cout << "\n";
    }

    // ---- what fraction of the deposited energy came from the target --------
    std::cout << "\nfraction of collected energy whose ancestor is the target\n";
    for (int p = 0; p < NPMT; ++p)
        std::cout << Form("  B%d  %5.1f %%\n", p+1,
                          edepSum[p] > 0 ? 100.0*edepTgtSum[p]/edepSum[p] : 0.0);

    // ---- plots -------------------------------------------------------------
    TCanvas* c1 = new TCanvas("c1", "bucket energy", 1200, 900);
    c1->Divide(2,2);
    for (int p = 0; p < NPMT; ++p) {
        c1->cd(p+1); gPad->SetLogy();
        hEdep[p]->Draw("HIST");
    }
    c1->SaveAs((out + "/bucket_energy.png").Data());

    TCanvas* c2 = new TCanvas("c2", "threshold scan", 1000, 750);
    c2->SetLogy();
    TH1F* fr = gPad->DrawFrame(0.0, 1e-8, TH_MAX, 1.0);
    fr->SetTitle("Rate above threshold;threshold (MeV per bucket);rate per POT");
    TGraph* gS[NPMT];
    TLegend* leg = new TLegend(0.62, 0.66, 0.88, 0.88);
    leg->SetBorderSize(0); leg->SetFillStyle(0);
    for (int p = 0; p < NPMT; ++p) {
        gS[p] = new TGraph(NTH);
        for (int i2 = 0; i2 < NTH; ++i2) gS[p]->SetPoint(i2, th[i2], singles[p][i2]/pot);
        gS[p]->SetLineColor(PMT_COLOUR[p]); gS[p]->SetLineWidth(2);
        gS[p]->Draw("L SAME");
        leg->AddEntry(gS[p], Form("B%d", p+1), "l");
    }
    TGraph* g4 = new TGraph(NTH);
    TGraph* g14 = new TGraph(NTH);
    for (int i2 = 0; i2 < NTH; ++i2) {
        g4->SetPoint(i2, th[i2], fourfold[i2]/pot);
        g14->SetPoint(i2, th[i2], b1b4[i2]/pot);
    }
    g4->SetLineColor(kBlack);  g4->SetLineWidth(2); g4->SetLineStyle(2); g4->Draw("L SAME");
    g14->SetLineColor(kOrange+7); g14->SetLineWidth(2); g14->SetLineStyle(3); g14->Draw("L SAME");
    leg->AddEntry(g4,  "4-fold", "l");
    leg->AddEntry(g14, "B1#upoint B4", "l");
    leg->Draw();
    c2->SaveAs((out + "/threshold_scan.png").Data());

    TCanvas* c3 = new TCanvas("c3", "hits per bucket", 1200, 900);
    c3->Divide(2,2);
    for (int p = 0; p < NPMT; ++p) { c3->cd(p+1); gPad->SetLogy(); hNhit[p]->Draw("HIST"); }
    c3->SaveAs((out + "/hits_per_bucket.png").Data());

    // ---- summary -----------------------------------------------------------
    std::ofstream summary((out + "/summary.txt").Data());
    summary << simFile << " summary\n"
            << "RF buckets         " << nb << "\n"
            << "protons on target  " << pot << "\n"
            << "protons per bucket " << pot/nb << "\n"
            << "hits per bucket    mean " << meanHit << "  variance " << varHit << "\n"
            << "clustering factor  " << fano
            << "   (1 = independent; errors scale by sqrt of this)\n\n";
    summary << "threshold(MeV)  B1  B2  B3  B4  4fold  B1.B4   (counts)\n";
    for (int i2 = 0; i2 < NTH; ++i2) {
        summary << Form("%6.2f", th[i2]);
        for (int p = 0; p < NPMT; ++p) summary << Form("  %ld", singles[p][i2]);
        summary << Form("  %ld  %ld\n", fourfold[i2], b1b4[i2]);
    }
    summary.close();

    std::cout << "\nhits per bucket: mean " << meanHit << ", variance " << varHit
              << ", clustering factor " << fano << "\n"
              << "Results in " << out << "/\n";
}
