/*
 * SecondaryAnalysis.cc - Secondary particle composition and flow to the monitor
 *
 * Secondaries are grouped into physics categories rather than raw PDG codes.
 * Geant4 gives every nuclear fragment its own code (1000060120 is C12, and so
 * on), so a hadronic cascade in ammonia produces several hundred distinct
 * codes.  Binning on those directly gives one bin and one axis label per code,
 * which is unreadable -- the previous version produced 462 labelled bins.
 *
 * Usage: root -l SecondaryAnalysis.cc
 */

#include <iostream>
#include <map>
#include <vector>
#include <string>
#include <fstream>
#include <cmath>

// ---------------------------------------------------------------------------
// Particle categories.  Fixed order and fixed colours, so the same species has
// the same colour in every panel.
// ---------------------------------------------------------------------------
const int NCAT = 12;

const char* CAT_NAME[NCAT] = {
    "#gamma", "e^{-}", "e^{+}", "#mu^{#pm}", "#pi^{#pm}", "#pi^{0}",
    "K", "p", "n", "d,t,^{3}He,#alpha", "heavier ions", "other"
};

// plain-text equivalents for the summary file
const char* CAT_PLAIN[NCAT] = {
    "gamma", "e-", "e+", "mu+-", "pi+-", "pi0",
    "K", "proton", "neutron", "d/t/He3/alpha", "heavier ions", "other"
};

const int CAT_COLOR[NCAT] = {
    kOrange - 3,   // gamma
    kAzure + 1,    // e-
    kViolet - 4,   // e+
    kMagenta + 2,  // mu
    kRed + 1,      // pi+-
    kPink - 4,     // pi0
    kSpring - 6,   // K
    kBlue + 2,     // proton
    kGreen + 2,    // neutron
    kCyan + 2,     // light ions
    kGray + 2,     // heavier ions
    kBlack         // other
};

int classify(int pdg) {
    int a = abs(pdg);
    if (a == 22)                       return 0;
    if (pdg == 11)                     return 1;
    if (pdg == -11)                    return 2;
    if (a == 13)                       return 3;
    if (a == 211)                      return 4;
    if (a == 111)                      return 5;
    if (a == 321 || a == 311 || a == 310 || a == 130) return 6;
    if (a == 2212)                     return 7;
    if (a == 2112)                     return 8;
    if (pdg == 1000010020 || pdg == 1000010030 ||
        pdg == 1000020030 || pdg == 1000020040) return 9;
    if (a >= 1000000000)               return 10;  // any other nucleus
    return 11;
}

// 12345678 -> "1.23e+07" for large counts, plain integer for small ones
TString fmtCount(long long n) {
    if (n >= 100000) return TString::Format("%.2e", (double)n);
    return TString::Format("%lld", n);
}

// Draw one coloured bar per category, with a legend carrying the total.
//
// Deliberately not a THStack: THStack::GetXaxis() only exists once the stack
// has been painted, so bin labels and axis settings applied right after Draw()
// were silently dropped, leaving the panels with no labels and no y numbers.
// An explicit frame histogram drawn with "AXIS" owns the axes instead, and the
// coloured bars are overlaid on it.
void drawCatBars(const char* name, const char* title,
                 const double* vals, bool asEnergy) {

    double mx = 0; int nonzero = 0;
    for (int c = 0; c < NCAT; c++) {
        if (vals[c] > mx) mx = vals[c];
        if (vals[c] > 0) nonzero++;
    }
    if (nonzero == 0) return;

    gPad->SetLogy();
    gPad->SetBottomMargin(0.22);
    gPad->SetGridy();

    TH1F* frame = new TH1F(Form("frame_%s", name), title, NCAT, 0, NCAT);
    for (int b = 0; b < NCAT; b++) frame->GetXaxis()->SetBinLabel(b + 1, CAT_NAME[b]);
    frame->GetXaxis()->LabelsOption("v");
    frame->GetXaxis()->SetLabelSize(0.055);
    frame->GetYaxis()->SetLabelSize(0.040);
    frame->GetYaxis()->SetTitleSize(0.045);
    frame->SetMinimum(0.5);
    frame->SetMaximum(mx * 400.0);       // headroom so the legend clears the bars
    // "HIST" rather than "AXIS": AXIS draws the frame but not the pad title.
    // Every bin is empty and the minimum is 0.5, so nothing is actually drawn.
    frame->SetLineColor(kWhite);
    frame->Draw("HIST");

    // Two columns keeps the legend short enough to sit above the tallest bar.
    TLegend* lg = new TLegend(0.34, 0.72, 0.94, 0.90);
    lg->SetNColumns(2);
    lg->SetBorderSize(0);
    lg->SetFillStyle(0);
    lg->SetTextSize(0.033);

    for (int c = 0; c < NCAT; c++) {
        if (vals[c] <= 0) continue;
        TH1F* h = new TH1F(Form("%s_%d", name, c), "", NCAT, 0, NCAT);
        h->SetBinContent(c + 1, vals[c]);
        h->SetFillColor(CAT_COLOR[c]);
        h->SetLineColor(CAT_COLOR[c]);
        h->SetBarWidth(0.70);
        h->SetBarOffset(0.15);
        h->Draw("BAR SAME");
        if (asEnergy)
            lg->AddEntry(h, Form("%s   %.3g MeV", CAT_NAME[c], vals[c]), "f");
        else
            lg->AddEntry(h, Form("%s   %s", CAT_NAME[c],
                                 fmtCount((long long)vals[c]).Data()), "f");
    }
    lg->Draw();
    gPad->RedrawAxis();
}

void SecondaryAnalysis() {

    TFile* file = new TFile("tree.root", "READ");
    if (!file || file->IsZombie()) {
        cout << "ERROR: cannot open tree.root" << endl;
        return;
    }

    TTree* treePrimary = (TTree*)file->Get("treePrimary");
    TTree* tree        = (TTree*)file->Get("tree");    // one row per secondary
    TTree* tree4       = (TTree*)file->Get("tree4");   // one row per scoring step

    if (!tree || !tree4 || !treePrimary) {
        cout << "ERROR: tree, tree4 or treePrimary missing from tree.root" << endl;
        return;
    }

    Long64_t n_primaries      = treePrimary->GetEntries();   // = POT
    Long64_t n_all_secondaries = tree->GetEntries();

    cout << "=== PARTICLE FLOW ===" << endl;
    cout << "Protons on target (POT):     " << n_primaries << endl;
    cout << "Secondaries created:         " << n_all_secondaries << endl;
    if (n_primaries > 0)
        cout << "Secondaries per POT:         "
             << (double)n_all_secondaries / n_primaries << endl;

    gSystem->mkdir("result_secondary_analysis", true);
    gStyle->SetOptStat(0);

    // ---- kinetic energy spectra, one histogram per category ---------------
    // Log-spaced from 10 keV to 200 GeV; secondary energies span many decades.
    const int NEB = 60;
    double eb[NEB + 1];
    double lo = log10(1e-2), hi = log10(2e5);          // MeV
    for (int i = 0; i <= NEB; i++) eb[i] = pow(10, lo + (hi - lo) * i / NEB);

    TH1F* h_ke[NCAT];
    for (int c = 0; c < NCAT; c++) {
        h_ke[c] = new TH1F(Form("h_ke_%d", c), "", NEB, eb);
        h_ke[c]->SetLineColor(CAT_COLOR[c]);
        h_ke[c]->SetLineWidth(2);
    }

    // ---- pass 1: all secondaries ------------------------------------------
    Int_t pID; Double_t ke;
    tree->SetBranchAddress("pID", &pID);
    tree->SetBranchAddress("ke", &ke);

    long long cat_count[NCAT]  = {0};
    double    cat_energy[NCAT] = {0};

    for (Long64_t i = 0; i < n_all_secondaries; i++) {
        tree->GetEntry(i);
        int c = classify(pID);
        cat_count[c]++;
        cat_energy[c] += ke;                 // MeV
        if (ke > 0) h_ke[c]->Fill(ke);
    }

    // ---- pass 2: what actually reaches the luminosity monitor -------------
    Int_t vol_id, vol_pID; Double_t edep;
    tree4->SetBranchAddress("volume_id", &vol_id);
    tree4->SetBranchAddress("particle_id", &vol_pID);
    tree4->SetBranchAddress("edep", &edep);

    long long lumi_count[NCAT]  = {0};
    double    lumi_edep[NCAT]   = {0};
    Long64_t  n_lumi_hits = 0;

    Long64_t n_vol_hits = tree4->GetEntries();
    for (Long64_t i = 0; i < n_vol_hits; i++) {
        tree4->GetEntry(i);
        if (vol_id != 1) continue;           // 1 = luminosity monitor
        int c = classify(vol_pID);
        lumi_count[c]++;
        lumi_edep[c] += edep;                // MeV
        n_lumi_hits++;
    }
    cout << "Luminosity monitor hits:     " << n_lumi_hits << endl;

    // -----------------------------------------------------------------------
    // Plot.  One colour per category throughout, and every legend entry
    // carries the total for that category.
    // -----------------------------------------------------------------------
    TCanvas* c1 = new TCanvas("c1", "Secondary Analysis", 1700, 1300);
    c1->Divide(2, 2);

    // --- 1. composition of all secondaries ---------------------------------
    c1->cd(1);
    double v_all[NCAT];
    for (int c = 0; c < NCAT; c++) v_all[c] = (double)cat_count[c];
    drawCatBars("all", Form("Secondaries created by type (%lld total);;Count",
                            (long long)n_all_secondaries), v_all, false);

    // --- 2. kinetic energy spectra -----------------------------------------
    c1->cd(2); gPad->SetLogx(); gPad->SetLogy();
    TLegend* lg_ke = new TLegend(0.62, 0.55, 0.90, 0.88);
    lg_ke->SetBorderSize(0); lg_ke->SetFillStyle(0);

    double max_ke = 0;
    for (int c = 0; c < NCAT; c++)
        if (h_ke[c]->GetMaximum() > max_ke) max_ke = h_ke[c]->GetMaximum();

    bool first = true;
    for (int c = 0; c < NCAT; c++) {
        if (cat_count[c] == 0) continue;
        if (first) {
            h_ke[c]->SetTitle("Secondary kinetic energy;Kinetic energy (MeV);Count");
            h_ke[c]->SetMinimum(0.5);
            h_ke[c]->SetMaximum(max_ke * 200.0);   // legend sits above the curves
            h_ke[c]->Draw("HIST");
            first = false;
        } else {
            h_ke[c]->Draw("HIST SAME");
        }
        lg_ke->AddEntry(h_ke[c], Form("%s   %s", CAT_NAME[c], fmtCount(cat_count[c]).Data()), "l");
    }
    if (!first) lg_ke->Draw();

    // --- 3. what reaches the monitor ---------------------------------------
    c1->cd(3);
    double v_lumi[NCAT];
    for (int c = 0; c < NCAT; c++) v_lumi[c] = (double)lumi_count[c];
    drawCatBars("lumi", Form("Reaching the luminosity monitor (%lld hits);;Hits",
                             (long long)n_lumi_hits), v_lumi, false);

    // --- 4. energy deposited in the monitor --------------------------------
    c1->cd(4);
    drawCatBars("edep", "Energy deposited in the monitor by type;;E_{dep} (MeV)",
                lumi_edep, true);

    c1->SaveAs("result_secondary_analysis/secondary_flow.png");

    // -----------------------------------------------------------------------
    // Summary
    // -----------------------------------------------------------------------
    ofstream out("result_secondary_analysis/summary.txt");
    out << "=== SECONDARY PARTICLE FLOW ===" << endl << endl;
    out << "Protons on target (POT):  " << n_primaries << endl;
    out << "Secondaries created:      " << n_all_secondaries << endl;
    if (n_primaries > 0)
        out << "Secondaries per POT:      "
            << (double)n_all_secondaries / n_primaries << endl;
    out << "Monitor hits:             " << n_lumi_hits << endl;
    if (n_primaries > 0)
        out << "Monitor hits per POT:     "
            << (double)n_lumi_hits / n_primaries << endl;

    out << endl
        << "NOTE: 'created' counts particles (one row per secondary in tree)," << endl
        << "while 'monitor hits' counts scoring steps (one row per energy-" << endl
        << "depositing step in tree4).  A particle crossing the NaI in several" << endl
        << "steps contributes several hits, so the ratio of the two is not a" << endl
        << "detection efficiency and is deliberately not reported as one." << endl;

    out << endl
        << "NOTE: gamma, e- and e+ are absent from these plots because" << endl
        << "StackingAction::ClassifyNewTrack returns fKill for them, so they are" << endl
        << "discarded at creation and never transported.  They are counted by" << endl
        << "ScoreNewTrack first, which is why the Geant4 run summary still reports" << endl
        << "a non-zero average gamma and e- multiplicity.  No electromagnetic" << endl
        << "component reaches the NaI monitor in this configuration." << endl;

    out << endl << "Breakdown by category:" << endl;
    out << "  category            created        monitor hits   monitor edep (MeV)" << endl;
    for (int c = 0; c < NCAT; c++) {
        if (cat_count[c] == 0 && lumi_count[c] == 0) continue;
        out << "  " << TString::Format("%-18s  %12lld   %12lld   %14.4g",
                                       CAT_PLAIN[c], cat_count[c],
                                       lumi_count[c], lumi_edep[c]) << endl;
    }

    out << endl << "Total kinetic energy carried by secondaries, by category (GeV):" << endl;
    double tot_e = 0;
    for (int c = 0; c < NCAT; c++) tot_e += cat_energy[c];
    for (int c = 0; c < NCAT; c++) {
        if (cat_energy[c] <= 0) continue;
        out << "  " << TString::Format("%-18s  %14.4g", CAT_PLAIN[c], cat_energy[c] / 1000.0) << endl;
    }
    out << "  " << TString::Format("%-18s  %14.4g", "TOTAL", tot_e / 1000.0) << endl;
    out << endl
        << "NOTE: this sum exceeds the beam energy, and is expected to." << endl
        << "In a cascade a parent and its daughters are all recorded, so the" << endl
        << "same energy is counted at each generation.  It is a measure of" << endl
        << "total cascade activity, not an energy balance." << endl;
    out.close();

    cout << "Results in result_secondary_analysis/" << endl;
    file->Close();
}
