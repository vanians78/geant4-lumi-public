/*
 * AnaDataVsSim.C - measured B1-B4 rates against the simulated threshold scan.
 *
 * The experiment ran at one fixed discriminator setting and gives one rate per
 * counter.  The simulation gives the whole curve of rate against threshold.
 * The comparison is therefore an inversion: find where each simulated curve
 * meets its measured rate, and that abscissa is the threshold in MeV.
 *
 * Rates are counts per proton on both sides, so the vastly different exposures
 * (1e9 protons simulated, 1e15 measured) cancel and only the errors differ.
 * The measured rate is POT-weighted, sum(B_i)/sum(G2SEM), rather than the mean
 * of per-spill ratios: a ratio-of-means is the rate, a mean-of-ratios gives a
 * low-intensity spill the same weight as a high-intensity one.
 *
 * Only Run_Class 1 is used.  That is the NH3 target, which is the geometry
 * that was simulated; classes 2, 3, -1 and -2 are other target states and
 * class 4 is ND3.
 *
 * Usage: root -l -b -q 'AnaDataVsSim.C("sim/lumi.root","data/lumi.root")'
 */
const int NPMT = 4;
const int COL[NPMT] = { kBlue+1, kRed+1, kGreen+3, kMagenta+2 };
const char* NM[NPMT] = { "B1", "B2", "B3", "B4" };

#include "PlotDir.h"

void AnaDataVsSim(const char* simFile  = "lumi.root",
                  const char* dataFile = "lumi_data.root",
                  int runClass = 1)
{
    gStyle->SetOptStat(0);
    gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);

    // ---------------- measured ----------------
    TFile* fd = TFile::Open(dataFile, "READ");
    if (!fd || fd->IsZombie()) { printf("cannot open %s\n", dataFile); return; }
    TTree* td = (TTree*)fd->Get("lumi");
    int B[NPMT], rc, bcoin; double g2;
    td->SetBranchAddress("B1",&B[0]); td->SetBranchAddress("B2",&B[1]);
    td->SetBranchAddress("B3",&B[2]); td->SetBranchAddress("B4",&B[3]);
    td->SetBranchAddress("B_COIN",&bcoin);
    td->SetBranchAddress("G2SEM",&g2);
    td->SetBranchAddress("Run_Class",&rc);

    // A spill with almost no beam gives a wild B/G2SEM, so the per-spill ratio
    // is only formed for spills above half the median intensity.  The rate
    // itself is POT-weighted and is not sensitive to this; the cut is only so
    // that the quoted spread describes normal running rather than a handful of
    // near-empty spills.  Two passes: median first, then the accumulation.
    std::vector<double> gs;
    for (Long64_t i = 0; i < td->GetEntries(); ++i) {
        td->GetEntry(i);
        if (rc == runClass && g2 > 0) gs.push_back(g2);
    }
    if (gs.empty()) { printf("no spills with Run_Class==%d\n", runClass); return; }
    std::sort(gs.begin(), gs.end());
    const double gMedian = gs[gs.size()/2];
    const double gFloor  = 0.5 * gMedian;

    double sumB[NPMT] = {0,0,0,0}, sumG = 0.0, sumCoin = 0.0;
    long   nsp = 0, nspRatio = 0;
    std::vector<double> rr[NPMT];
    for (Long64_t i = 0; i < td->GetEntries(); ++i) {
        td->GetEntry(i);
        if (rc != runClass || g2 <= 0) continue;
        nsp++; sumG += g2; sumCoin += bcoin;
        for (int p = 0; p < NPMT; ++p) sumB[p] += B[p];
        if (g2 >= gFloor) {
            nspRatio++;
            for (int p = 0; p < NPMT; ++p) rr[p].push_back(B[p]/g2);
        }
    }
    if (nsp == 0) { printf("no spills with Run_Class==%d\n", runClass); return; }
    printf("\nmedian G2SEM %.3g, spread quoted over the %ld spills above %.3g\n",
           gMedian, nspRatio, gFloor);

    double dRate[NPMT], dLo[NPMT], dHi[NPMT];
    printf("\n=== measured, Run_Class %d : %ld spills, %.4g protons ===\n",
           runClass, nsp, sumG);
    for (int p = 0; p < NPMT; ++p) {
        dRate[p] = sumB[p] / sumG;
        // 16th-84th percentile of the per-spill ratio: the band a one-sigma
        // spread would cover, but robust against the tail.  This is a
        // systematic spread over running conditions, not a statistical error
        // on the mean, which is smaller by sqrt(n).
        std::vector<double> v = rr[p];
        std::sort(v.begin(), v.end());
        dLo[p] = v[size_t(0.16*v.size())];
        dHi[p] = v[size_t(0.84*v.size())];
        printf("  %-3s  %.4e /POT   spill 16-84%%: %.3e .. %.3e\n",
               NM[p], dRate[p], dLo[p], dHi[p]);
    }
    printf("  B_COIN %.4e /POT\n", sumCoin/sumG);

    // ---------------- simulated ----------------
    TFile* fs = TFile::Open(simFile, "READ");
    if (!fs || fs->IsZombie()) { printf("cannot open %s\n", simFile); return; }
    TTree* ts = (TTree*)fs->Get("lumi");
    int npro; float ed[NPMT];
    ts->SetBranchAddress("n_proton",&npro);
    ts->SetBranchAddress("edep",ed);

    const int NTH = 120; const double TMAX = 14.0;
    std::vector<double> th(NTH); std::vector<long> cnt(NTH*NPMT, 0);
    for (int i = 0; i < NTH; ++i) th[i] = TMAX * i / (NTH - 1);
    double pot = 0.0;
    for (Long64_t i = 0; i < ts->GetEntries(); ++i) {
        ts->GetEntry(i); pot += npro;
        for (int p = 0; p < NPMT; ++p)
            for (int k = 0; k < NTH; ++k)
                if (ed[p] > th[k]) cnt[k*NPMT+p]++;
    }
    printf("\n=== simulated : %lld buckets, %.4g protons ===\n", ts->GetEntries(), pot);

    // ---------------- invert each curve ----------------
    printf("\n=== threshold that reproduces each measured rate ===\n");
    double cross[NPMT];
    for (int p = 0; p < NPMT; ++p) {
        cross[p] = -1;
        for (int k = 1; k < NTH; ++k) {
            double r0 = cnt[(k-1)*NPMT+p]/pot, r1 = cnt[k*NPMT+p]/pot;
            if (r0 >= dRate[p] && r1 < dRate[p]) {       // linear in log(rate)
                double f = (r0 > r1 && r0 > 0 && r1 > 0)
                         ? (log(r0)-log(dRate[p]))/(log(r0)-log(r1)) : 0.0;
                cross[p] = th[k-1] + f*(th[k]-th[k-1]);
                break;
            }
        }
        if (cross[p] > 0) printf("  %-3s  %.2f MeV\n", NM[p], cross[p]);
        else              printf("  %-3s  no crossing below %.0f MeV "
                                "(simulation stays above the data)\n", NM[p], TMAX);
    }

    // ---------------- plot ----------------
    TCanvas* c = new TCanvas("c","data vs simulation",1000,750);
    c->SetLogy();
    TH1F* fr = gPad->DrawFrame(0.0, 2e-7, TMAX, 3e-4);
    fr->SetTitle(Form("Luminosity monitor: measured rate vs simulated threshold "
                      "(Run_Class %d, NH3);discriminator threshold (MeV per RF bucket);"
                      "counts per proton", runClass));
    TLegend* leg = new TLegend(0.60,0.60,0.88,0.88);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetNColumns(2);
    leg->SetHeader("sim (line)   data (band)");

    for (int p = 0; p < NPMT; ++p) {
        TGraph* g = new TGraph(NTH);
        for (int k = 0; k < NTH; ++k) g->SetPoint(k, th[k], cnt[k*NPMT+p]/pot);
        g->SetLineColor(COL[p]); g->SetLineWidth(3); g->Draw("L SAME");

        // measured band: central value with the spill-to-spill spread
        TBox* b = new TBox(0.0, std::max(2e-7, dLo[p]), TMAX, dHi[p]);
        b->SetFillColorAlpha(COL[p], 0.13); b->SetLineColor(0); b->Draw("SAME");
        TLine* l = new TLine(0.0, dRate[p], TMAX, dRate[p]);
        l->SetLineColor(COL[p]); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw("SAME");

        if (cross[p] > 0) {
            TMarker* mk = new TMarker(cross[p], dRate[p], 29);
            mk->SetMarkerColor(COL[p]); mk->SetMarkerSize(2.4); mk->Draw("SAME");
        }
        leg->AddEntry(g, NM[p], "l");
        leg->AddEntry(l, Form("%s meas.", NM[p]), "l");
    }
    leg->Draw();
    gPad->RedrawAxis();
    gSystem->mkdir("result_datavssim", true);
    // One simulated run in, so the plots mirror its sim_root directory name.
    TString out = PlotDirForRun(simFile);
    c->SaveAs((out + "/data_vs_sim.png").Data());
    printf("wrote %s/data_vs_sim.png\n", out.Data());
    printf("\nplot -> result_datavssim/data_vs_sim.png\n\n");
}
