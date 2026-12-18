/*
 * AnaHistograms.cc - Comprehensive Analysis of Geant4 Histogram Output
 *
 * Analyzes all 37 histograms from output.root file created by HistoManager
 * Covers energy spectra, spatial distributions, and physics processes
 *
 * Usage: root -l AnaHistograms.cc
 */

#include <iostream>
#include <map>
#include <vector>
#include <string>
#include <iomanip>
#include <fstream>

void AnaHistograms() {

    // ===== NORMALIZATION SETTING =====
    // Set target proton intensity for scaling
    const double TARGET_PROTONS = 1e12;  // 10^12 protons (change this value as needed)
    const double SIMULATED_PROTONS = 1e7; // 10 million simulated
    const double SCALE_FACTOR = TARGET_PROTONS / SIMULATED_PROTONS;
    // =================================

    cout << "============================================================" << endl;
    cout << "          COMPREHENSIVE HISTOGRAM ANALYSIS                 " << endl;
    cout << "          Normalized to " << scientific << TARGET_PROTONS << " protons" << endl;
    cout << "          Scale factor: " << SCALE_FACTOR << endl;
    cout << "============================================================" << endl;

    // Open output.root file containing histograms
    TFile* file = new TFile("output.root", "READ");
    if (!file || !file->IsOpen()) {
        cout << "Error: Cannot open output.root file!" << endl;
        cout << "Make sure the Geant4 simulation has been run and produced output.root" << endl;
        return;
    }

    // Create output directory
    gSystem->mkdir("result_histograms", true);

    // Setup canvas for plotting
    gStyle->SetOptStat(1111);
    gStyle->SetOptFit(1111);
    // Make statistics box smaller to avoid legend overlap
    gStyle->SetStatW(0.15);  // Reduce width
    gStyle->SetStatH(0.12);  // Reduce height
    TCanvas* c1 = new TCanvas("c1", "Histogram Analysis", 1200, 900);

    // Define histogram mapping (based on HistoManager.cc analysis)
    map<string, string> hist_info = {
        // Energy deposition profiles
        {"h1", "Energy deposition (MeV/mm/event) in target vs position"},

        // Particle energy spectra (Log10 Energy in MeV)
        {"h2", "Log10 Energy (MeV) of gammas"},
        {"h3", "Log10 Energy (MeV) of electrons"},
        {"h4", "Log10 Energy (MeV) of positrons"},
        {"h5", "Log10 Energy (MeV) of protons"},
        {"h6", "Log10 Energy (MeV) of neutrons"},
        {"h7", "Log10 Energy (MeV) of charged pions"},
        {"h8", "Log10 Energy (MeV) of pi0"},
        {"h9", "Log10 Energy (MeV) of charged kaons"},
        {"h10", "Log10 Energy (MeV) of neutral kaons"},
        {"h11", "Log10 Energy (MeV) of deuterons and tritons"},
        {"h12", "Log10 Energy (MeV) of He3 and alpha"},
        {"h13", "Log10 Energy (MeV) of Generic Ions (nucleus)"},
        {"h14", "Log10 Energy (MeV) of muons"},

        // Leaking particle spectra
        {"h15", "Log10 Energy (MeV) of side-leaked neutrons"},
        {"h16", "Log10 Energy (MeV) of forward-leaked neutrons"},
        {"h17", "Log10 Energy (MeV) of backward-leaked neutrons"},
        {"h18", "Log10 Energy (MeV) of leaking protons"},
        {"h19", "Log10 Energy (MeV) of leaking charged pions"},

        // Individual pion spectra
        {"h20", "Log10 Energy (MeV) of pi+"},
        {"h21", "Log10 Energy (MeV) of pi-"},

        // Normalized energy deposits
        {"h22", "Energy deposition in target normalized to beam energy"},
        {"h23", "EM energy deposition in target normalized to beam energy"},
        {"h24", "Pion energy deposition in target normalized to beam energy"},
        {"h25", "Proton energy deposition in target normalized to beam energy"},

        // Event statistics
        {"h26", "Number of secondary particles per event"},
        {"h27", "Number of secondaries per event (detailed)"},

        // Volume-specific energy deposits
        {"h28", "Energy deposit (MeV) in Target per secondary"},
        {"h29", "Energy deposit (MeV) in Lumi per secondary"},

        // Spatial distributions - Target
        {"h30", "X position (mm) of hits in Target"},
        {"h31", "Y position (mm) of hits in Target"},
        {"h32", "Z position (mm) of hits in Target"},
        {"h36", "Radial position (mm) of hits in Target"},

        // Spatial distributions - Luminosity Detector
        {"h33", "X position (mm) of hits in Lumi"},
        {"h34", "Y position (mm) of hits in Lumi"},
        {"h35", "Z position (mm) of hits in Lumi"},
        {"h37", "Radial position (mm) of hits in Lumi"}
    };

    // Create analysis summary file
    ofstream summary("result_histograms/histogram_summary.txt");
    summary << "=== GEANT4 HISTOGRAM ANALYSIS SUMMARY ===" << endl;
    summary << "Analysis Date: " << __DATE__ << " " << __TIME__ << endl;
    summary << "NORMALIZATION: Results scaled to " << scientific << TARGET_PROTONS << " protons" << endl;
    summary << "Simulated protons: " << SIMULATED_PROTONS << endl;
    summary << "Scale factor: " << SCALE_FACTOR << endl;
    summary << "Total histograms analyzed: " << hist_info.size() << endl << endl;

    // Statistics containers
    map<string, double> particle_totals;
    double total_target_edep = 0;
    double total_lumi_edep = 0;
    double total_events = 0;

    cout << "\nAnalyzing histograms..." << endl;

    // Process each histogram
    for (auto& info : hist_info) {
        string hist_name = info.first;
        string description = info.second;

        TH1* hist = (TH1*)file->Get(hist_name.c_str());
        if (!hist) {
            cout << "Warning: Histogram " << hist_name << " not found!" << endl;
            continue;
        }

        cout << "Processing " << hist_name << ": " << description << endl;

        // Extract statistics
        double entries = hist->GetEntries();
        double mean = hist->GetMean();
        double rms = hist->GetRMS();
        double integral = hist->Integral();

        summary << "--- " << hist_name << " ---" << endl;
        summary << "Description: " << description << endl;
        summary << "Entries: " << entries << endl;
        summary << "Mean: " << mean << endl;
        summary << "RMS: " << rms << endl;
        summary << "Integral: " << integral << endl;

        // Special analysis for different histogram categories
        if (hist_name == "h1") {
            // Energy deposition profile analysis
            summary << "Peak deposition at: " << hist->GetBinCenter(hist->GetMaximumBin()) << " mm" << endl;
            total_target_edep = integral;
        }
        else if (hist_name == "h22") {
            // Total energy fraction in target
            summary << "Energy fraction deposited: " << mean << " of beam energy" << endl;
        }
        else if (hist_name == "h26" || hist_name == "h27") {
            // Secondary production statistics
            summary << "Average secondaries per event: " << mean << endl;
            if (hist_name == "h26") total_events = entries;
        }
        else if (hist_name == "h28") {
            // Target energy deposits
            total_target_edep += integral;
        }
        else if (hist_name == "h29") {
            // Luminosity detector energy deposits
            total_lumi_edep = integral;
        }

        // Particle energy spectrum analysis (h2-h21)
        if (hist_name.find("h") == 0 && hist_name.length() <= 3) {
            int hist_num = stoi(hist_name.substr(1));
            if (hist_num >= 2 && hist_num <= 21) {
                particle_totals[hist_name] = integral;
                if (entries > 0) {
                    summary << "Peak energy (Log10 MeV): " << hist->GetBinCenter(hist->GetMaximumBin()) << endl;
                    summary << "Energy range: 10^" << hist->GetXaxis()->GetXmin()
                           << " to 10^" << hist->GetXaxis()->GetXmax() << " MeV" << endl;
                }
            }
        }

        summary << endl;

        // Plot and save each histogram
        c1->Clear();
        c1->SetLogy(false);
        c1->SetLogx(false);

        // Special plotting for different types
        if (hist_name.find("h") == 0 && hist_name.length() <= 3) {
            int hist_num = stoi(hist_name.substr(1));
            if (hist_num >= 2 && hist_num <= 21) {
                // Log energy spectra - use log scale
                c1->SetLogy(true);
                hist->SetLineWidth(2);
                hist->SetLineColor(kBlue);
                hist->SetFillColor(kCyan);
                hist->SetFillStyle(3144);
                hist->GetXaxis()->SetTitle("Log_{10}(Energy/MeV)");
                hist->GetYaxis()->SetTitle("Counts");
            }
            else if (hist_num >= 30 && hist_num <= 37) {
                // Spatial distributions
                hist->SetLineWidth(2);
                hist->SetLineColor(kRed);
                hist->SetFillColor(kPink);
                hist->SetFillStyle(3145);
                hist->GetXaxis()->SetTitle("Position (mm)");
                hist->GetYaxis()->SetTitle("Counts");
            }
        }

        // Add axis labels based on histogram type
        if (hist_name == "h1") {
            hist->GetXaxis()->SetTitle("Position (mm)");
            hist->GetYaxis()->SetTitle("Energy Deposition (MeV/mm/event)");
        }
        else if (hist_name == "h22" || hist_name == "h23" || hist_name == "h24" || hist_name == "h25") {
            hist->GetXaxis()->SetTitle("Energy Fraction (E_{dep}/E_{beam})");
            hist->GetYaxis()->SetTitle("Counts");
        }
        else if (hist_name == "h26" || hist_name == "h27") {
            hist->GetXaxis()->SetTitle("Number of Secondaries");
            hist->GetYaxis()->SetTitle("Counts");
        }
        else if (hist_name == "h28" || hist_name == "h29") {
            hist->GetXaxis()->SetTitle("Energy Deposit (MeV)");
            hist->GetYaxis()->SetTitle("Counts per Secondary");
        }

        hist->GetYaxis()->SetTitleOffset(1.3);

        hist->SetTitle((hist_name + ": " + description).c_str());
        hist->Draw();

        // Add statistics box with better positioning
        gPad->Update();
        TPaveStats* stats = (TPaveStats*)hist->FindObject("stats");
        if (stats) {
            stats->SetX1NDC(0.70);  // Move right to avoid overlap
            stats->SetX2NDC(0.88);  // Smaller width
            stats->SetY1NDC(0.75);  // Higher position
            stats->SetY2NDC(0.90);  // Smaller height
        }

        c1->SaveAs(("result_histograms/" + hist_name + ".png").c_str());
        //c1->SaveAs(("result_histograms/" + hist_name + ".pdf").c_str());
    }

    // ================================
    // COMPREHENSIVE SUMMARY ANALYSIS
    // ================================

    cout << "\nCreating summary plots..." << endl;

    // 1. Particle Energy Spectrum Comparison
    c1->Clear();
    c1->SetLogy(true);

    vector<string> main_particles = {"h2", "h3", "h4", "h5", "h6", "h7"};
    vector<string> particle_names = {"γ", "e⁻", "e⁺", "p", "n", "π±"};
    vector<Color_t> colors = {kBlack, kRed, kBlue, kGreen, kMagenta, kOrange};

    TLegend* leg1 = new TLegend(0.7, 0.6, 0.98, 0.98);
    leg1->SetHeader("Particle Types");

    for (int i = 0; i < main_particles.size(); i++) {
        TH1* h = (TH1*)file->Get(main_particles[i].c_str());
        if (h && h->GetEntries() > 0) {
            h->SetLineColor(colors[i]);
            h->SetLineWidth(2);
            h->Scale(1.0/h->Integral()); // Normalize
            h->GetXaxis()->SetTitle("Log_{10}(Energy/MeV)");
            h->GetYaxis()->SetTitle("Normalized Counts");
            h->GetYaxis()->SetTitleOffset(1.3);
            if (i == 0) h->Draw("HIST");
            else h->Draw("HIST SAME");
            leg1->AddEntry(h, particle_names[i].c_str(), "l");
        }
    }
    leg1->Draw();
    c1->SetTitle("Normalized Particle Energy Spectra");
    c1->SaveAs("result_histograms/particle_spectra_comparison.png");

    // 2. Energy Deposition Summary
    c1->Clear();
    c1->SetLogy(false);

    vector<string> edep_hists = {"h22", "h23", "h24", "h25"};
    vector<string> edep_names = {"Total", "EM", "Pion", "Proton"};
    vector<Color_t> edep_colors = {kBlack, kRed, kGreen, kBlue};

    TLegend* leg2 = new TLegend(0.7, 0.7, 0.98, 0.98);
    leg2->SetHeader("Energy Deposition");

    for (int i = 0; i < edep_hists.size(); i++) {
        TH1* h = (TH1*)file->Get(edep_hists[i].c_str());
        if (h && h->GetEntries() > 0) {
            h->SetLineColor(edep_colors[i]);
            h->SetLineWidth(3);
            h->GetXaxis()->SetTitle("Energy Fraction (E_{dep}/E_{beam})");
            h->GetYaxis()->SetTitle("Counts");
            h->GetYaxis()->SetTitleOffset(1.3);
            if (i == 0) h->Draw("HIST");
            else h->Draw("HIST SAME");
            leg2->AddEntry(h, edep_names[i].c_str(), "l");
        }
    }
    leg2->Draw();
    c1->SetTitle("Energy Deposition by Particle Type (Normalized to Beam)");
    c1->SaveAs("result_histograms/energy_deposition_summary.png");

    // 3. Spatial Distribution Summary (Target vs Lumi)
    c1->Divide(2, 2);

    // Target spatial distributions
    c1->cd(1);
    TH1* h_target_x = (TH1*)file->Get("h30");
    if (h_target_x) {
        h_target_x->SetFillColor(kRed);
        h_target_x->SetFillStyle(3144);
        h_target_x->GetXaxis()->SetTitle("X Position (mm)");
        h_target_x->GetYaxis()->SetTitle("Counts");
        h_target_x->Draw();
        gPad->SetTitle("Target X Distribution");
    }

    c1->cd(2);
    TH1* h_target_y = (TH1*)file->Get("h31");
    if (h_target_y) {
        h_target_y->SetFillColor(kRed);
        h_target_y->SetFillStyle(3144);
        h_target_y->GetXaxis()->SetTitle("Y Position (mm)");
        h_target_y->GetYaxis()->SetTitle("Counts");
        h_target_y->Draw();
        gPad->SetTitle("Target Y Distribution");
    }

    // Lumi spatial distributions
    c1->cd(3);
    TH1* h_lumi_x = (TH1*)file->Get("h33");
    if (h_lumi_x) {
        h_lumi_x->SetFillColor(kBlue);
        h_lumi_x->SetFillStyle(3145);
        h_lumi_x->GetXaxis()->SetTitle("X Position (mm)");
        h_lumi_x->GetYaxis()->SetTitle("Counts");
        h_lumi_x->Draw();
        gPad->SetTitle("Lumi X Distribution");
    }

    c1->cd(4);
    TH1* h_lumi_y = (TH1*)file->Get("h34");
    if (h_lumi_y) {
        h_lumi_y->SetFillColor(kBlue);
        h_lumi_y->SetFillStyle(3145);
        h_lumi_y->GetXaxis()->SetTitle("Y Position (mm)");
        h_lumi_y->GetYaxis()->SetTitle("Counts");
        h_lumi_y->Draw();
        gPad->SetTitle("Lumi Y Distribution");
    }

    c1->SaveAs("result_histograms/spatial_distributions.png");

    // ================================
    // FINAL SUMMARY STATISTICS
    // ================================

    summary << "\n=== PHYSICS SUMMARY (scaled to " << scientific << TARGET_PROTONS << " protons) ===" << endl;
    summary << "Total events processed (simulated): " << total_events << endl;
    summary << "Target energy deposit: " << fixed << total_target_edep * SCALE_FACTOR << " MeV" << endl;
    summary << "Luminosity detector energy deposit: " << total_lumi_edep * SCALE_FACTOR << " MeV = "
            << total_lumi_edep * SCALE_FACTOR / 1000.0 << " GeV" << endl;

    if (total_events > 0) {
        summary << "\nPer-event averages (unchanged):" << endl;
        summary << "  Average target energy per event: " << total_target_edep/total_events << " MeV/event" << endl;
        summary << "  Average lumi energy per event: " << total_lumi_edep/total_events << " MeV/event" << endl;
        summary << "  Lumi/Target energy ratio: " << (total_target_edep > 0 ? total_lumi_edep/total_target_edep : 0) << endl;
    }

    summary << "\n=== PARTICLE PRODUCTION SUMMARY ===" << endl;
    map<string, string> particle_map = {
        {"h2", "Gamma"}, {"h3", "Electron"}, {"h4", "Positron"}, {"h5", "Proton"}, {"h6", "Neutron"},
        {"h7", "Charged Pion"}, {"h8", "Pi0"}, {"h9", "Charged Kaon"}, {"h10", "Neutral Kaon"},
        {"h11", "Deuteron/Triton"}, {"h12", "He3/Alpha"}, {"h13", "Heavy Ion"}, {"h14", "Muon"}
    };

    for (auto& p : particle_map) {
        if (particle_totals.find(p.first) != particle_totals.end()) {
            double scaled_production = particle_totals[p.first] * SCALE_FACTOR;
            summary << p.second << " production (scaled): " << fixed << setprecision(0) << scaled_production;
            if (total_events > 0) {
                summary << " (" << scientific << particle_totals[p.first]/total_events << " per event)";
            }
            summary << endl;
        }
    }

    summary.close();

    cout << "\n============================================================" << endl;
    cout << "HISTOGRAM ANALYSIS COMPLETE!" << endl;
    cout << "============================================================" << endl;
    cout << "Results saved in result_histograms/ directory:" << endl;
    cout << "  • Individual histogram plots (.png)" << endl;
    cout << "  • Summary comparison plots" << endl;
    cout << "  • Detailed analysis report (histogram_summary.txt)" << endl;
    cout << "============================================================" << endl;

    file->Close();
    delete c1;
}

// Allow standalone execution
#ifndef __CLING__
int main() {
    AnaHistograms();
    return 0;
}
#endif
