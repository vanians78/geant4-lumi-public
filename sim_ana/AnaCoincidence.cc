/*
 * AnaCoincidence.cc
 *
 * Proper event-by-event coincidence analysis for SpinQuest Luminosity Monitor
 * Uses event_id from tree4 for true coincidence analysis
 *
 * Usage: root -l -q AnaCoincidence.cc
 */

#include <TFile.h>
#include <TTree.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <THStack.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TColor.h>
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <string>

using namespace std;

void SetSoftColorPalette() {
    // Define soft, pleasant color palette
    const Int_t NRGBs = 5;
    const Int_t NCont = 255;

    Double_t stops[NRGBs] = { 0.00, 0.34, 0.61, 0.84, 1.00 };
    Double_t red[NRGBs]   = { 0.00, 0.09, 0.18, 0.09, 0.00 };
    Double_t green[NRGBs] = { 0.01, 0.02, 0.39, 0.68, 0.97 };
    Double_t blue[NRGBs]  = { 0.17, 0.39, 0.62, 0.79, 0.97 };
    TColor::CreateGradientColorTable(NRGBs, stops, red, green, blue, NCont);
    gStyle->SetNumberContours(NCont);
}

void AnaCoincidence() {

    gStyle->SetOptStat(1111);
    gStyle->SetOptTitle(1);
    SetSoftColorPalette();

    // Soft color scheme for histograms
    Int_t softBlue = TColor::GetColor("#6C9BD1");
    Int_t softRed = TColor::GetColor("#E07A5F");
    Int_t softGreen = TColor::GetColor("#81B29A");
    Int_t softOrange = TColor::GetColor("#F2CC8F");
    Int_t softPurple = TColor::GetColor("#9D84B7");
    Int_t softTeal = TColor::GetColor("#4ECDC4");

    // Open ROOT file
    TFile *file = TFile::Open("tree.root", "READ");
    if (!file || file->IsZombie()) {
        cout << "Error: Cannot open tree.root" << endl;
        return;
    }

    TTree *tree4 = (TTree*)file->Get("tree4");
    if (!tree4) {
        cout << "Error: tree4 not found in file" << endl;
        return;
    }

    // Declare branch variables
    Int_t event_id, volume_id, particle_id, pmt_id;
    Double_t edep, hit_x, hit_y, hit_z, hit_ke;

    tree4->SetBranchAddress("event_id", &event_id);
    tree4->SetBranchAddress("volume_id", &volume_id);
    tree4->SetBranchAddress("particle_id", &particle_id);
    tree4->SetBranchAddress("pmt_id", &pmt_id);
    tree4->SetBranchAddress("edep", &edep);
    tree4->SetBranchAddress("hit_x", &hit_x);
    tree4->SetBranchAddress("hit_y", &hit_y);
    tree4->SetBranchAddress("hit_z", &hit_z);
    tree4->SetBranchAddress("hit_ke", &hit_ke);

    Long64_t nEntries = tree4->GetEntries();
    cout << "Total hits in tree4: " << nEntries << endl;

    // ============================================================
    // Data structures for event-by-event analysis
    // ============================================================

    struct PMTHit {
        double energy;
        vector<int> particles;
        double x, y, z;
    };

    struct EventData {
        set<int> pmts_hit;
        map<int, PMTHit> pmt_data;
        double total_lumi_energy;
        double total_target_energy;
    };

    map<int, EventData> events;

    // Process all hits
    cout << "Processing hits..." << endl;
    for (Long64_t i = 0; i < nEntries; i++) {
        tree4->GetEntry(i);

        if (volume_id == 1 && pmt_id >= 1 && pmt_id <= 4) {
            // Lumi detector hit
            events[event_id].pmts_hit.insert(pmt_id);
            events[event_id].pmt_data[pmt_id].energy += edep;
            events[event_id].pmt_data[pmt_id].particles.push_back(particle_id);
            events[event_id].pmt_data[pmt_id].x = hit_x;  // Last hit position
            events[event_id].pmt_data[pmt_id].y = hit_y;
            events[event_id].pmt_data[pmt_id].z = hit_z;
            events[event_id].total_lumi_energy += edep;
        } else if (volume_id == 0) {
            // Target hit
            events[event_id].total_target_energy += edep;
        }
    }

    cout << "Total events: " << events.size() << endl;

    // ============================================================
    // HISTOGRAM DEFINITIONS
    // ============================================================

    // 1. PMT Multiplicity
    TH1F *h_multiplicity = new TH1F("h_multiplicity",
        "PMT Multiplicity Distribution;Number of PMTs Hit;Events",
        5, -0.5, 4.5);
    h_multiplicity->SetFillColor(softBlue);
    h_multiplicity->SetLineColor(kBlack);

    // 2. Individual PMT rates with soft colors
    TH1F *h_pmt_singles[4];
    Int_t pmt_colors[4] = {softBlue, softRed, softGreen, softOrange};
    for (int i = 0; i < 4; i++) {
        h_pmt_singles[i] = new TH1F(Form("h_pmt%d_rate", i+1),
                                     Form("PMT %d Energy Deposition;Energy (MeV);Counts", i+1),
                                     100, 0, 50);
        h_pmt_singles[i]->SetFillColor(pmt_colors[i]);
        h_pmt_singles[i]->SetLineColor(kBlack);
        h_pmt_singles[i]->SetLineWidth(1);
    }

    // 3. PMT Coincidence Matrix
    TH2F *h_coincidence_matrix = new TH2F("h_coincidence_matrix",
                                          "PMT Coincidence Matrix;PMT ID;PMT ID;Coincidence Count",
                                          4, 0.5, 4.5, 4, 0.5, 4.5);

    // 4. Energy: singles vs coincidences
    TH1F *h_pmt_energy_singles[4];
    TH1F *h_pmt_energy_coinc[4];
    for (int i = 0; i < 4; i++) {
        h_pmt_energy_singles[i] = new TH1F(Form("h_pmt%d_energy_singles", i+1),
                                            Form("PMT %d Energy: Singles vs Coincidences;Energy (MeV);Counts", i+1),
                                            100, 0, 50);
        h_pmt_energy_singles[i]->SetFillColor(pmt_colors[i]);
        h_pmt_energy_singles[i]->SetFillStyle(1001);
        h_pmt_energy_singles[i]->SetLineColor(kBlack);

        h_pmt_energy_coinc[i] = new TH1F(Form("h_pmt%d_energy_coinc", i+1),
                                          Form("PMT %d Energy (Coincidences);Energy (MeV);Counts", i+1),
                                          100, 0, 50);
        h_pmt_energy_coinc[i]->SetLineColor(softRed);
        h_pmt_energy_coinc[i]->SetLineWidth(2);
        h_pmt_energy_coinc[i]->SetFillStyle(0);
    }

    // 5. Total lumi energy vs multiplicity
    TH2F *h_energy_vs_mult = new TH2F("h_energy_vs_mult",
                                      "Total Lumi Energy vs PMT Multiplicity;PMT Multiplicity;Total Energy (MeV)",
                                      5, -0.5, 4.5, 100, 0, 100);

    // 6. Coincidence pattern histogram
    TH1F *h_coinc_rate = new TH1F("h_coinc_rate",
                                   "Coincidence Rates;Coincidence Type;Rate (%)",
                                   4, 0.5, 4.5);
    h_coinc_rate->SetFillColor(softTeal);
    h_coinc_rate->SetLineColor(kBlack);
    h_coinc_rate->GetXaxis()->SetBinLabel(1, "1-fold");
    h_coinc_rate->GetXaxis()->SetBinLabel(2, "2-fold");
    h_coinc_rate->GetXaxis()->SetBinLabel(3, "3-fold");
    h_coinc_rate->GetXaxis()->SetBinLabel(4, "4-fold");

    // 7. Energy correlation between PMT pairs
    TH2F *h_energy_corr[6];
    int pair_idx = 0;
    for (int i = 1; i <= 4; i++) {
        for (int j = i+1; j <= 4; j++) {
            h_energy_corr[pair_idx] = new TH2F(Form("h_energy_corr_%d_%d", i, j),
                                                Form("Energy Correlation PMT%d vs PMT%d;PMT%d Energy (MeV);PMT%d Energy (MeV)",
                                                     i, j, i, j),
                                                50, 0, 50, 50, 0, 50);
            pair_idx++;
        }
    }

    // 8. Target-Lumi correlation
    TH2F *h_target_lumi_corr = new TH2F("h_target_lumi_corr",
                                        "Target vs Lumi Energy Correlation;Target Energy (MeV);Lumi Total Energy (MeV)",
                                        100, 0, 1000, 100, 0, 100);

    // 9. Multiplicity vs target energy
    TH2F *h_mult_vs_target = new TH2F("h_mult_vs_target",
                                       "PMT Multiplicity vs Target Energy;Target Energy (MeV);PMT Multiplicity",
                                       100, 0, 1000, 5, -0.5, 4.5);

    // 10. Spatial hit distributions per PMT
    TH2F *h_spatial[4];
    for (int i = 0; i < 4; i++) {
        h_spatial[i] = new TH2F(Form("h_spatial_pmt%d", i+1),
                                 Form("Hit Position PMT %d;X (mm);Y (mm)", i+1),
                                 100, -2500, -1500, 100, -200, 200);
    }

    // 11. Specific coincidence combinations
    TH1F *h_pair_coinc = new TH1F("h_pair_coinc",
                                   "2-fold PMT Pair Combinations;PMT Pair;Events",
                                   6, 0.5, 6.5);
    h_pair_coinc->SetFillColor(softPurple);
    h_pair_coinc->SetLineColor(kBlack);
    h_pair_coinc->GetXaxis()->SetBinLabel(1, "1-2");
    h_pair_coinc->GetXaxis()->SetBinLabel(2, "1-3");
    h_pair_coinc->GetXaxis()->SetBinLabel(3, "1-4");
    h_pair_coinc->GetXaxis()->SetBinLabel(4, "2-3");
    h_pair_coinc->GetXaxis()->SetBinLabel(5, "2-4");
    h_pair_coinc->GetXaxis()->SetBinLabel(6, "3-4");

    // ============================================================
    // FILL HISTOGRAMS
    // ============================================================

    cout << "Filling histograms..." << endl;

    // Create output directory
    gSystem->mkdir("result_coincidence", true);

    int mult_counts[5] = {0, 0, 0, 0, 0};

    for (auto &evt_pair : events) {
        int evt_id = evt_pair.first;
        EventData &evt = evt_pair.second;

        int mult = evt.pmts_hit.size();
        mult_counts[mult]++;

        // Fill multiplicity
        h_multiplicity->Fill(mult);

        // Fill coincidence rate histogram
        if (mult >= 1 && mult <= 4) {
            h_coinc_rate->Fill(mult);
        }

        // Fill energy vs multiplicity
        h_energy_vs_mult->Fill(mult, evt.total_lumi_energy);

        // Fill target-lumi correlation
        h_target_lumi_corr->Fill(evt.total_target_energy, evt.total_lumi_energy);
        h_mult_vs_target->Fill(evt.total_target_energy, mult);

        // Fill coincidence matrix
        for (int pmt1 : evt.pmts_hit) {
            for (int pmt2 : evt.pmts_hit) {
                h_coincidence_matrix->Fill(pmt1, pmt2);
            }
        }

        // Fill PMT energies
        for (int pmt : evt.pmts_hit) {
            double energy = evt.pmt_data[pmt].energy;
            h_pmt_singles[pmt-1]->Fill(energy);

            // Spatial distribution
            h_spatial[pmt-1]->Fill(evt.pmt_data[pmt].x, evt.pmt_data[pmt].y);

            if (mult == 1) {
                h_pmt_energy_singles[pmt-1]->Fill(energy);
            } else {
                h_pmt_energy_coinc[pmt-1]->Fill(energy);
            }
        }

        // Fill pair coincidences (2-fold only)
        if (mult == 2) {
            vector<int> pmts(evt.pmts_hit.begin(), evt.pmts_hit.end());
            int p1 = pmts[0];
            int p2 = pmts[1];

            int bin = 0;
            if (p1 == 1 && p2 == 2) bin = 1;
            else if (p1 == 1 && p2 == 3) bin = 2;
            else if (p1 == 1 && p2 == 4) bin = 3;
            else if (p1 == 2 && p2 == 3) bin = 4;
            else if (p1 == 2 && p2 == 4) bin = 5;
            else if (p1 == 3 && p2 == 4) bin = 6;

            if (bin > 0) h_pair_coinc->Fill(bin);
        }

        // Fill energy correlations
        if (mult >= 2) {
            vector<int> pmts(evt.pmts_hit.begin(), evt.pmts_hit.end());

            for (size_t i = 0; i < pmts.size(); i++) {
                for (size_t j = i+1; j < pmts.size(); j++) {
                    int pmt1 = pmts[i];
                    int pmt2 = pmts[j];

                    int hist_idx = -1;
                    if (pmt1 == 1 && pmt2 == 2) hist_idx = 0;
                    else if (pmt1 == 1 && pmt2 == 3) hist_idx = 1;
                    else if (pmt1 == 1 && pmt2 == 4) hist_idx = 2;
                    else if (pmt1 == 2 && pmt2 == 3) hist_idx = 3;
                    else if (pmt1 == 2 && pmt2 == 4) hist_idx = 4;
                    else if (pmt1 == 3 && pmt2 == 4) hist_idx = 5;

                    if (hist_idx >= 0) {
                        h_energy_corr[hist_idx]->Fill(evt.pmt_data[pmt1].energy,
                                                       evt.pmt_data[pmt2].energy);
                    }
                }
            }
        }
    }

    // Convert coincidence rates to percentages
    double total = events.size();
    for (int i = 1; i <= 4; i++) {
        double count = h_coinc_rate->GetBinContent(i);
        h_coinc_rate->SetBinContent(i, 100.0 * count / total);
    }

    // ============================================================
    // PRINT STATISTICS
    // ============================================================

    cout << "\n======== COINCIDENCE STATISTICS ========" << endl;
    cout << "Total events analyzed: " << events.size() << endl;

    cout << "\nMultiplicity distribution:" << endl;
    for (int m = 0; m < 5; m++) {
        double frac = total > 0 ? 100.0 * mult_counts[m] / total : 0;
        cout << "  " << m << "-fold: " << mult_counts[m]
             << " (" << Form("%.2f", frac) << "%)" << endl;
    }

    cout << "\nIndividual PMT rates:" << endl;
    for (int pmt = 1; pmt <= 4; pmt++) {
        int count = 0;
        for (auto &evt : events) {
            if (evt.second.pmts_hit.count(pmt)) count++;
        }
        double rate = total > 0 ? 100.0 * count / total : 0;
        cout << "  PMT" << pmt << ": " << count
             << " (" << Form("%.2f", rate) << "%)" << endl;
    }

    cout << "\n2-fold coincidence pairs:" << endl;
    for (int i = 1; i <= 6; i++) {
        double count = h_pair_coinc->GetBinContent(i);
        double frac = total > 0 ? 100.0 * count / total : 0;
        cout << "  " << h_pair_coinc->GetXaxis()->GetBinLabel(i) << ": "
             << count << " (" << Form("%.2f", frac) << "%)" << endl;
    }

    // ============================================================
    // CREATE OUTPUT PLOTS
    // ============================================================

    TFile *outfile = new TFile("result_coincidence/coincidence_analysis.root", "RECREATE");

    // Canvas 1: Multiplicity + Coincidence Rate
    TCanvas *c1 = new TCanvas("c1", "Multiplicity", 1400, 600);
    c1->Divide(2, 1);

    c1->cd(1);
    gPad->SetBottomMargin(0.12);
    h_multiplicity->Draw();
    h_multiplicity->GetYaxis()->SetTitleOffset(1.3);

    c1->cd(2);
    gPad->SetBottomMargin(0.12);
    h_coinc_rate->Draw();
    h_coinc_rate->SetMaximum(h_coinc_rate->GetMaximum() * 1.1);
    h_coinc_rate->GetYaxis()->SetTitleOffset(1.3);

    c1->Write();
    c1->SaveAs("result_coincidence/plot_multiplicity.png");

    // Canvas 2: Coincidence Matrix + Pair Combinations
    TCanvas *c2 = new TCanvas("c2", "Coincidence Patterns", 1400, 600);
    c2->Divide(2, 1);

    c2->cd(1);
    h_coincidence_matrix->Draw("COLZ TEXT");
    gPad->SetRightMargin(0.15);

    c2->cd(2);
    gPad->SetBottomMargin(0.12);
    h_pair_coinc->Draw();
    h_pair_coinc->GetYaxis()->SetTitleOffset(1.3);

    c2->Write();
    c2->SaveAs("result_coincidence/plot_coincidence_patterns.png");

    // Canvas 3: PMT Singles (4 panels)
    TCanvas *c3 = new TCanvas("c3", "PMT Energy Distributions", 1200, 900);
    c3->Divide(2, 2);
    for (int i = 0; i < 4; i++) {
        c3->cd(i+1);
        gPad->SetLogy();
        gPad->SetBottomMargin(0.12);
        h_pmt_singles[i]->Draw();
        h_pmt_singles[i]->GetYaxis()->SetTitleOffset(1.3);
    }
    c3->Write();
    c3->SaveAs("result_coincidence/plot_pmt_energy.png");

    // Canvas 4: Singles vs Coincidences (4 panels)
    TCanvas *c4 = new TCanvas("c4", "Singles vs Coincidences", 1200, 900);
    c4->Divide(2, 2);
    for (int i = 0; i < 4; i++) {
        c4->cd(i+1);
        gPad->SetLogy();
        gPad->SetBottomMargin(0.12);

        double max1 = h_pmt_energy_singles[i]->GetMaximum();
        double max2 = h_pmt_energy_coinc[i]->GetMaximum();
        double ymax = 1.2 * TMath::Max(max1, max2);

        h_pmt_energy_singles[i]->SetMaximum(ymax);
        h_pmt_energy_singles[i]->Draw();
        h_pmt_singles[i]->GetYaxis()->SetTitleOffset(1.3);
        h_pmt_energy_coinc[i]->Draw("SAME");

        TLegend *leg = new TLegend(0.6, 0.75, 0.88, 0.88);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(h_pmt_energy_singles[i], "Singles", "f");
        leg->AddEntry(h_pmt_energy_coinc[i], "Coincidences", "l");
        leg->Draw();
    }
    c4->Write();
    c4->SaveAs("result_coincidence/plot_singles_vs_coinc.png");

    // Canvas 5: Correlations
    TCanvas *c5 = new TCanvas("c5", "Correlation Plots", 1400, 600);
    c5->Divide(2, 1);

    c5->cd(1);
    h_energy_vs_mult->Draw("COLZ");
    gPad->SetRightMargin(0.15);

    c5->cd(2);
    h_target_lumi_corr->Draw("COLZ");
    gPad->SetRightMargin(0.15);
    gPad->SetLogz();

    c5->Write();
    c5->SaveAs("result_coincidence/plot_correlations.png");

    // Canvas 6: Energy Correlations (6 panels)
    TCanvas *c6 = new TCanvas("c6", "PMT Energy Correlations", 1800, 1200);
    c6->Divide(3, 2);
    for (int i = 0; i < 6; i++) {
        c6->cd(i+1);
        h_energy_corr[i]->Draw("COLZ");
        gPad->SetRightMargin(0.15);
    }
    c6->Write();
    c6->SaveAs("result_coincidence/plot_energy_correlations.png");

    // Canvas 7: Spatial distributions (4 panels)
    TCanvas *c7 = new TCanvas("c7", "Spatial Distributions", 1200, 900);
    c7->Divide(2, 2);
    for (int i = 0; i < 4; i++) {
        c7->cd(i+1);
        h_spatial[i]->Draw("COLZ");
        gPad->SetRightMargin(0.15);
    }
    c7->Write();
    c7->SaveAs("result_coincidence/plot_spatial_distributions.png");

    // Canvas 8: Multiplicity vs Target Energy
    TCanvas *c8 = new TCanvas("c8", "Multiplicity vs Target Energy", 800, 600);
    h_mult_vs_target->Draw("COLZ");
    gPad->SetRightMargin(0.15);
    c8->Write();
    c8->SaveAs("result_coincidence/plot_mult_vs_target.png");

    // Write all histograms
    h_multiplicity->Write();
    h_coinc_rate->Write();
    h_coincidence_matrix->Write();
    h_pair_coinc->Write();
    h_target_lumi_corr->Write();
    h_energy_vs_mult->Write();
    h_mult_vs_target->Write();

    for (int i = 0; i < 4; i++) {
        h_pmt_singles[i]->Write();
        h_pmt_energy_singles[i]->Write();
        h_pmt_energy_coinc[i]->Write();
        h_spatial[i]->Write();
    }

    for (int i = 0; i < 6; i++) {
        h_energy_corr[i]->Write();
    }

    outfile->Close();
    file->Close();

    cout << "\n======== ANALYSIS COMPLETE ========" << endl;
    cout << "Output saved to: result_coincidence/coincidence_analysis.root" << endl;
    cout << "Plots saved in: result_coincidence/" << endl;
}
