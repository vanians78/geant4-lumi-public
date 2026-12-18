/*
 * AnaLuminosity.cc - Comprehensive Luminosity Monitoring Analysis
 *
 * Dedicated analysis for luminosity measurement using all available data:
 * - Primary particle normalization (treePrimary)
 * - Secondary particle production rates (tree, tree2)
 * - Volume-specific energy deposits (tree4)
 * - Detector response calibration (output.root histograms)
 *
 * Focus: Quantitative luminosity extraction, calibration curves, systematic studies
 *
 * Usage: root -l AnaLuminosity.cc
 */

#include <iostream>
#include <map>
#include <vector>
#include <string>
#include <iomanip>
#include <fstream>
#include <algorithm>
#include <cmath>

void AnaLuminosity() {

    // ===== NORMALIZATION SETTING =====
    // Set target proton intensity for scaling
    const double TARGET_PROTONS = 1e12;  // 10^12 protons (change this value as needed)
    // =================================

    cout << "============================================================" << endl;
    cout << "        COMPREHENSIVE LUMINOSITY ANALYSIS                  " << endl;
    cout << "        Normalized to " << scientific << TARGET_PROTONS << " protons" << endl;
    cout << "============================================================" << endl;

    // Open ROOT files
    TFile* treeFile = new TFile("tree.root", "READ");
    TFile* histFile = new TFile("output.root", "READ");

    if (!treeFile || !treeFile->IsOpen()) {
        cout << "Error: Cannot open tree.root file!" << endl;
        return;
    }

    if (!histFile || !histFile->IsOpen()) {
        cout << "Warning: Cannot open output.root file - histogram analysis will be skipped." << endl;
    }

    // Create output directory
    gSystem->mkdir("result_luminosity", true);

    // ================================
    // DATA LOADING SECTION
    // ================================

    // Load all trees
    TTree* treePrimary = (TTree*)treeFile->Get("treePrimary");
    TTree* tree = (TTree*)treeFile->Get("tree");           // Secondary hadrons
    TTree* tree2 = (TTree*)treeFile->Get("tree2");         // Secondary tracking
    TTree* tree4 = (TTree*)treeFile->Get("tree4");         // Volume hits
    TH1* h1evt = (TH1*)treeFile->Get("h1evt");             // Event statistics

    // Check data availability
    bool has_primary = (treePrimary != nullptr);
    bool has_secondary = (tree != nullptr);
    bool has_tracking = (tree2 != nullptr);
    bool has_volume_hits = (tree4 != nullptr);
    bool has_hist = (histFile != nullptr);

    cout << "Data availability:" << endl;
    cout << "  Primary particles (treePrimary): " << (has_primary ? "YES" : "NO") << endl;
    cout << "  Secondary hadrons (tree): " << (has_secondary ? "YES" : "NO") << endl;
    cout << "  Tracking data (tree2): " << (has_tracking ? "YES" : "NO") << endl;
    cout << "  Volume hits (tree4): " << (has_volume_hits ? "YES" : "NO") << endl;
    cout << "  Histograms (output.root): " << (has_hist ? "YES" : "NO") << endl;

    if (!has_secondary && !has_volume_hits) {
        cout << "Error: No usable data found for luminosity analysis!" << endl;
        return;
    }

    // Luminosity analysis containers
    struct LuminosityData {
        // Primary beam info
        int n_primaries = 0;
        double total_primary_energy = 0;
        double mean_primary_energy = 0;

        // Target interactions
        int n_target_hits = 0;
        double total_target_energy = 0;
        map<string, int> target_particle_hits;
        map<string, double> target_particle_energy;

        // Luminosity detector response
        int n_lumi_hits = 0;
        double total_lumi_energy = 0;
        map<string, int> lumi_particle_hits;
        map<string, double> lumi_particle_energy;
        vector<double> lumi_hit_energies;
        vector<double> lumi_hit_x, lumi_hit_y, lumi_hit_z;

        // Secondary production
        int n_secondaries = 0;
        map<int, int> secondary_pdg_count;

        // Event-by-event correlations
        vector<int> event_target_hits;
        vector<int> event_lumi_hits;
        vector<double> event_target_energy;
        vector<double> event_lumi_energy;
    } lumi_data;

    // ================================
    // PRIMARY PARTICLE ANALYSIS
    // ================================

    if (has_primary) {
        cout << "\nAnalyzing primary particles..." << endl;

        Int_t primary_pdg, primary_event_id;
        Double_t primary_energy;
        treePrimary->SetBranchAddress("primary_pdg", &primary_pdg);
        treePrimary->SetBranchAddress("primary_energy", &primary_energy);
        treePrimary->SetBranchAddress("primary_event_id", &primary_event_id);

        Long64_t n_prim = treePrimary->GetEntries();
        lumi_data.n_primaries = n_prim;

        for (Long64_t i = 0; i < n_prim; i++) {
            treePrimary->GetEntry(i);
            lumi_data.total_primary_energy += primary_energy;
        }

        lumi_data.mean_primary_energy = lumi_data.total_primary_energy / n_prim;
        cout << "Primary beam: " << n_prim << " particles, mean energy = "
             << lumi_data.mean_primary_energy << " GeV" << endl;
    } else {
        // Fallback: estimate from event histogram
        if (h1evt) {
            lumi_data.n_primaries = h1evt->GetBinContent(1);
            lumi_data.mean_primary_energy = 120.0; // Assume 120 GeV from macro
            lumi_data.total_primary_energy = lumi_data.n_primaries * lumi_data.mean_primary_energy;
            cout << "Estimated primary beam (from h1evt): " << lumi_data.n_primaries
                 << " events at ~120 GeV" << endl;
        }
    }

    // Calculate scaling factor
    double SCALE_FACTOR = (lumi_data.n_primaries > 0) ? TARGET_PROTONS / lumi_data.n_primaries : 1.0;
    cout << "\n=== SCALING INFORMATION ===" << endl;
    cout << "Simulated protons: " << lumi_data.n_primaries << endl;
    cout << "Target protons: " << scientific << TARGET_PROTONS << endl;
    cout << "Scale factor: " << SCALE_FACTOR << endl;
    cout << "============================" << endl;

    // ================================
    // VOLUME-SPECIFIC HIT ANALYSIS
    // ================================

    if (has_volume_hits) {
        cout << "Analyzing volume-specific hits..." << endl;

        Int_t volume_id, particle_id;
        Double_t edep, hit_x, hit_y, hit_z, hit_ke;
        string* volume_name = nullptr;
        string* particle_name = nullptr;

        tree4->SetBranchAddress("volume_id", &volume_id);
        tree4->SetBranchAddress("particle_id", &particle_id);
        tree4->SetBranchAddress("edep", &edep);
        tree4->SetBranchAddress("hit_x", &hit_x);
        tree4->SetBranchAddress("hit_y", &hit_y);
        tree4->SetBranchAddress("hit_z", &hit_z);
        tree4->SetBranchAddress("hit_ke", &hit_ke);
        tree4->SetBranchAddress("volume_name", &volume_name);
        tree4->SetBranchAddress("particle_name", &particle_name);

        Long64_t n_hits = tree4->GetEntries();
        cout << "Processing " << n_hits << " volume hits..." << endl;

        for (Long64_t i = 0; i < n_hits; i++) {
            tree4->GetEntry(i);

            string vol_name = *volume_name;
            string part_name = *particle_name;

            if (vol_name == "Target") {
                lumi_data.n_target_hits++;
                lumi_data.total_target_energy += edep;
                lumi_data.target_particle_hits[part_name]++;
                lumi_data.target_particle_energy[part_name] += edep;
            }
            else if (vol_name == "Lumi") {
                lumi_data.n_lumi_hits++;
                lumi_data.total_lumi_energy += edep;
                lumi_data.lumi_particle_hits[part_name]++;
                lumi_data.lumi_particle_energy[part_name] += edep;
                lumi_data.lumi_hit_energies.push_back(edep);
                lumi_data.lumi_hit_x.push_back(hit_x);
                lumi_data.lumi_hit_y.push_back(hit_y);
                lumi_data.lumi_hit_z.push_back(hit_z);
            }
        }

        cout << "Target hits: " << lumi_data.n_target_hits
             << ", Total energy: " << lumi_data.total_target_energy << " MeV" << endl;
        cout << "Luminosity detector hits: " << lumi_data.n_lumi_hits
             << ", Total energy: " << lumi_data.total_lumi_energy << " MeV" << endl;
    }

    // ================================
    // SECONDARY PARTICLE ANALYSIS
    // ================================

    if (has_secondary) {
        cout << "Analyzing secondary particles..." << endl;

        Int_t pID;
        Double_t ke;
        tree->SetBranchAddress("pID", &pID);
        tree->SetBranchAddress("ke", &ke);

        Long64_t n_sec = tree->GetEntries();
        lumi_data.n_secondaries = n_sec;

        for (Long64_t i = 0; i < n_sec; i++) {
            tree->GetEntry(i);
            lumi_data.secondary_pdg_count[pID]++;
        }

        cout << "Total secondary hadrons: " << n_sec << endl;
    }

    // ================================
    // LUMINOSITY CALCULATIONS
    // ================================

    cout << "\n=== LUMINOSITY ANALYSIS ===" << endl;

    // Create analysis summary
    ofstream summary("result_luminosity/luminosity_summary.txt");
    summary << "=== COMPREHENSIVE LUMINOSITY ANALYSIS ===" << endl;
    summary << "Analysis date: " << __DATE__ << " " << __TIME__ << endl << endl;

    // Basic luminosity metrics
    double lumi_hit_rate = 0;
    double lumi_energy_rate = 0;
    double target_hit_rate = 0;
    double secondary_rate = 0;

    if (lumi_data.n_primaries > 0) {
        lumi_hit_rate = (double)lumi_data.n_lumi_hits / lumi_data.n_primaries;
        lumi_energy_rate = lumi_data.total_lumi_energy / lumi_data.n_primaries;
        target_hit_rate = (double)lumi_data.n_target_hits / lumi_data.n_primaries;
        secondary_rate = (double)lumi_data.n_secondaries / lumi_data.n_primaries;
    }

    // Calculate scaled absolute numbers
    double scaled_lumi_hits = lumi_data.n_lumi_hits * SCALE_FACTOR;
    double scaled_target_hits = lumi_data.n_target_hits * SCALE_FACTOR;
    double scaled_secondaries = lumi_data.n_secondaries * SCALE_FACTOR;
    double scaled_lumi_energy = lumi_data.total_lumi_energy * SCALE_FACTOR;
    double scaled_target_energy = lumi_data.total_target_energy * SCALE_FACTOR;

    cout << "=== LUMINOSITY METRICS (scaled to " << scientific << TARGET_PROTONS << " protons) ===" << endl;
    cout << "Total luminosity hits: " << fixed << scaled_lumi_hits << " hits" << endl;
    cout << "Total energy in LumiSD: " << scaled_lumi_energy << " MeV = " << scaled_lumi_energy/1000.0 << " GeV" << endl;
    cout << "\nPer-proton rates (unchanged):" << endl;
    cout << "  Luminosity hit rate: " << scientific << lumi_hit_rate << " hits/primary" << endl;
    cout << "  Luminosity energy rate: " << lumi_energy_rate << " MeV/primary" << endl;
    cout << "  Target hit rate: " << target_hit_rate << " hits/primary" << endl;
    cout << "  Secondary production rate: " << secondary_rate << " secondaries/primary" << endl;

    summary << "=== BASIC LUMINOSITY METRICS ===" << endl;
    summary << "NORMALIZATION: Results scaled to " << scientific << TARGET_PROTONS << " protons" << endl;
    summary << "Simulated primaries: " << lumi_data.n_primaries << endl;
    summary << "Scale factor: " << SCALE_FACTOR << endl;
    summary << endl;
    summary << "ABSOLUTE NUMBERS (scaled to " << TARGET_PROTONS << " protons):" << endl;
    summary << "  Total luminosity hits: " << fixed << scaled_lumi_hits << endl;
    summary << "  Total target hits: " << scaled_target_hits << endl;
    summary << "  Total secondaries: " << scaled_secondaries << endl;
    summary << "  Total energy in LumiSD: " << scaled_lumi_energy << " MeV (" << scaled_lumi_energy/1000.0 << " GeV)" << endl;
    summary << "  Total energy in Target: " << scaled_target_energy << " MeV" << endl;
    summary << endl;
    summary << "PER-PROTON RATES (independent of normalization):" << endl;
    summary << "  Mean primary energy: " << lumi_data.mean_primary_energy << " GeV" << endl;
    summary << "  Lumi hit rate: " << scientific << lumi_hit_rate << " hits/primary" << endl;
    summary << "  Lumi energy rate: " << lumi_energy_rate << " MeV/primary" << endl;
    summary << "  Target hit rate: " << target_hit_rate << " hits/primary" << endl;
    summary << "  Secondary rate: " << secondary_rate << " particles/primary" << endl;
    summary << endl;

    // ================================
    // DETECTOR EFFICIENCY ANALYSIS
    // ================================

    cout << "\n=== DETECTOR EFFICIENCY ===" << endl;
    summary << "=== DETECTOR EFFICIENCY ANALYSIS ===" << endl;

    if (lumi_data.n_target_hits > 0) {
        double detection_efficiency = (double)lumi_data.n_lumi_hits / lumi_data.n_target_hits;
        double energy_transfer_efficiency = lumi_data.total_lumi_energy / lumi_data.total_target_energy;

        cout << "Detection efficiency (Lumi/Target hits): " << detection_efficiency * 100 << "%" << endl;
        cout << "Energy transfer efficiency: " << energy_transfer_efficiency * 100 << "%" << endl;

        summary << "Detection efficiency: " << detection_efficiency * 100 << "%" << endl;
        summary << "Energy transfer efficiency: " << energy_transfer_efficiency * 100 << "%" << endl;
    }

    // Particle-specific analysis
    cout << "\nParticle contributions to luminosity signal (scaled to " << scientific << TARGET_PROTONS << " protons):" << endl;
    summary << "\nLuminosity detector particle composition (scaled):" << endl;

    vector<pair<double, string>> lumi_particles;
    for (auto& p : lumi_data.lumi_particle_energy) {
        lumi_particles.push_back({p.second, p.first});
    }
    sort(lumi_particles.rbegin(), lumi_particles.rend());

    for (auto& p : lumi_particles) {
        double energy = p.first;
        double scaled_energy = energy * SCALE_FACTOR;
        string particle = p.second;
        int count = lumi_data.lumi_particle_hits[particle];
        double scaled_count = count * SCALE_FACTOR;
        double fraction = (lumi_data.total_lumi_energy > 0) ? 100.0 * energy / lumi_data.total_lumi_energy : 0;

        if (fraction > 1.0) { // Only show significant contributors
            cout << "  " << particle << ": " << fixed << setprecision(0) << scaled_energy << " MeV ("
                 << setprecision(1) << fraction << "%, " << setprecision(0) << scaled_count << " hits)" << endl;
            summary << "  " << particle << ": " << scaled_energy << " MeV (" << fraction
                   << "%, " << scaled_count << " hits)" << endl;
        }
    }

    // ================================
    // PLOTTING SECTION
    // ================================

    cout << "\nCreating luminosity analysis plots..." << endl;

    gStyle->SetOptStat(1111);
    TCanvas* c1 = new TCanvas("c1", "Luminosity Analysis", 1600, 1200);

    // 1. Luminosity Response Overview
    c1->Clear();
    c1->Divide(2, 2);

    // Hit multiplicity distributions
    c1->cd(1);
    if (!lumi_data.lumi_hit_energies.empty()) {
        double max_energy = *max_element(lumi_data.lumi_hit_energies.begin(), lumi_data.lumi_hit_energies.end());
        TH1F* h_lumi_energy = new TH1F("h_lumi_energy",
            Form("Luminosity Hit Energies (%.0e protons);Energy (MeV);Hits", TARGET_PROTONS),
            100, 0, max_energy * 1.1);
        for (double e : lumi_data.lumi_hit_energies) h_lumi_energy->Fill(e);
        h_lumi_energy->Scale(SCALE_FACTOR);  // Scale histogram to TARGET_PROTONS
        h_lumi_energy->SetFillColor(kBlue);
        h_lumi_energy->SetFillStyle(3144);
        h_lumi_energy->Draw();
        gPad->SetLogy();
    }

    // Energy comparison
    c1->cd(2);
    TH1F* h_energy_comp = new TH1F("h_energy_comp",
        Form("Energy Comparison (%.0e protons);Detector;Energy (MeV)", TARGET_PROTONS), 3, 0, 3);
    h_energy_comp->GetXaxis()->SetBinLabel(1, "Primary");
    h_energy_comp->GetXaxis()->SetBinLabel(2, "Target");
    h_energy_comp->GetXaxis()->SetBinLabel(3, "Lumi");
    h_energy_comp->SetBinContent(1, lumi_data.total_primary_energy * 1000 * SCALE_FACTOR); // Convert to MeV and scale
    h_energy_comp->SetBinContent(2, lumi_data.total_target_energy * SCALE_FACTOR);
    h_energy_comp->SetBinContent(3, lumi_data.total_lumi_energy * SCALE_FACTOR);
    h_energy_comp->SetFillColor(kGreen);
    h_energy_comp->Draw();
    gPad->SetLogy();

    // Hit rate comparison
    c1->cd(3);
    TH1F* h_hit_rates = new TH1F("h_hit_rates", "Hit Rates;Rate Type;Hits per Primary", 3, 0, 3);
    h_hit_rates->GetXaxis()->SetBinLabel(1, "Target");
    h_hit_rates->GetXaxis()->SetBinLabel(2, "Lumi");
    h_hit_rates->GetXaxis()->SetBinLabel(3, "Secondary");
    h_hit_rates->SetBinContent(1, target_hit_rate);
    h_hit_rates->SetBinContent(2, lumi_hit_rate);
    h_hit_rates->SetBinContent(3, secondary_rate);
    h_hit_rates->SetFillColor(kRed);
    h_hit_rates->Draw();

    // Particle composition pie chart
    c1->cd(4);
    if (lumi_particles.size() > 0) {
        vector<double> values;
        vector<string> labels;
        vector<Color_t> colors = {kRed, kBlue, kGreen, kYellow, kMagenta, kCyan, kOrange};

        int max_particles = min(7, (int)lumi_particles.size());
        for (int i = 0; i < max_particles; i++) {
            values.push_back(lumi_particles[i].first);
            labels.push_back(lumi_particles[i].second);
        }

        if (!values.empty()) {
            TPie* pie = new TPie("pie", "Lumi Energy by Particle", values.size(), &values[0]);
            for (int i = 0; i < values.size(); i++) {
                pie->SetEntryLabel(i, labels[i].c_str());
                pie->SetEntryFillColor(i, colors[i % colors.size()]);
            }
            pie->Draw("3d");
        }
    }

    c1->SaveAs("result_luminosity/luminosity_overview.png");

    // 2. Spatial Analysis of Luminosity Detector
    if (!lumi_data.lumi_hit_x.empty()) {
        c1->Clear();
        c1->Divide(2, 2);

        // X-Y hit map
        c1->cd(1);
        double x_min = *min_element(lumi_data.lumi_hit_x.begin(), lumi_data.lumi_hit_x.end());
        double x_max = *max_element(lumi_data.lumi_hit_x.begin(), lumi_data.lumi_hit_x.end());
        double y_min = *min_element(lumi_data.lumi_hit_y.begin(), lumi_data.lumi_hit_y.end());
        double y_max = *max_element(lumi_data.lumi_hit_y.begin(), lumi_data.lumi_hit_y.end());

        TH2F* h_lumi_xy = new TH2F("h_lumi_xy",
            Form("Luminosity Detector Hit Map (%.0e protons);X (mm);Y (mm)", TARGET_PROTONS),
            50, x_min-10, x_max+10, 50, y_min-10, y_max+10);
        for (int i = 0; i < lumi_data.lumi_hit_x.size(); i++) {
            h_lumi_xy->Fill(lumi_data.lumi_hit_x[i], lumi_data.lumi_hit_y[i]);
        }
        h_lumi_xy->Scale(SCALE_FACTOR);  // Scale to TARGET_PROTONS
        h_lumi_xy->Draw("COLZ");

        // Radial distribution
        c1->cd(2);
        vector<double> radii;
        for (int i = 0; i < lumi_data.lumi_hit_x.size(); i++) {
            double r = sqrt(lumi_data.lumi_hit_x[i]*lumi_data.lumi_hit_x[i] +
                           lumi_data.lumi_hit_y[i]*lumi_data.lumi_hit_y[i]);
            radii.push_back(r);
        }

        if (!radii.empty()) {
            double r_max = *max_element(radii.begin(), radii.end());
            TH1F* h_radial = new TH1F("h_radial",
                Form("Radial Hit Distribution (%.0e protons);Radius (mm);Hits", TARGET_PROTONS),
                50, 0, r_max * 1.1);
            for (double r : radii) h_radial->Fill(r);
            h_radial->Scale(SCALE_FACTOR);  // Scale to TARGET_PROTONS
            h_radial->SetFillColor(kGreen);
            h_radial->Draw();
        }

        // Z distribution
        c1->cd(3);
        double z_min = *min_element(lumi_data.lumi_hit_z.begin(), lumi_data.lumi_hit_z.end());
        double z_max = *max_element(lumi_data.lumi_hit_z.begin(), lumi_data.lumi_hit_z.end());
        TH1F* h_lumi_z = new TH1F("h_lumi_z",
            Form("Z Hit Distribution (%.0e protons);Z (mm);Hits", TARGET_PROTONS),
            50, z_min-10, z_max+10);
        for (double z : lumi_data.lumi_hit_z) h_lumi_z->Fill(z);
        h_lumi_z->Scale(SCALE_FACTOR);  // Scale to TARGET_PROTONS
        h_lumi_z->SetFillColor(kBlue);
        h_lumi_z->Draw();

        // Energy vs radius correlation
        c1->cd(4);
        if (radii.size() == lumi_data.lumi_hit_energies.size()) {
            double r_max = *max_element(radii.begin(), radii.end());
            double e_max = *max_element(lumi_data.lumi_hit_energies.begin(), lumi_data.lumi_hit_energies.end());
            TH2F* h_energy_r = new TH2F("h_energy_r",
                Form("Energy vs Radius (%.0e protons);Radius (mm);Energy (MeV)", TARGET_PROTONS),
                50, 0, r_max * 1.1, 50, 0, e_max * 1.1);
            for (int i = 0; i < radii.size(); i++) {
                h_energy_r->Fill(radii[i], lumi_data.lumi_hit_energies[i]);
            }
            h_energy_r->Scale(SCALE_FACTOR);  // Scale to TARGET_PROTONS
            h_energy_r->Draw("COLZ");
        }

        c1->SaveAs("result_luminosity/spatial_analysis.png");
    }

    // 3. Calibration Curves
    c1->Clear();
    c1->Divide(2, 2);

    // Response linearity (if we have histogram data)
    if (has_hist) {
        c1->cd(1);
        // Try to get energy deposition histograms
        TH1* h_target_edep = (TH1*)histFile->Get("h28");
        TH1* h_lumi_edep = (TH1*)histFile->Get("h29");

        if (h_target_edep && h_lumi_edep) {
            h_target_edep->SetLineColor(kRed);
            h_target_edep->SetLineWidth(2);
            h_lumi_edep->SetLineColor(kBlue);
            h_lumi_edep->SetLineWidth(2);

            double max_target = h_target_edep->GetMaximum();
            double max_lumi = h_lumi_edep->GetMaximum();
            double scale = max_target / max_lumi;

            h_target_edep->Draw("HIST");
            h_lumi_edep->Scale(scale);
            h_lumi_edep->Draw("HIST SAME");

            TLegend* leg = new TLegend(0.7, 0.7, 0.9, 0.9);
            leg->AddEntry(h_target_edep, "Target", "l");
            leg->AddEntry(h_lumi_edep, "Lumi (scaled)", "l");
            leg->Draw();
            gPad->SetTitle("Energy Deposition Comparison");
        }
    }

    // Efficiency vs energy (placeholder for future systematic studies)
    c1->cd(2);
    TGraph* g_eff = new TGraph();
    g_eff->SetPoint(0, lumi_data.mean_primary_energy, lumi_hit_rate);
    g_eff->SetMarkerStyle(20);
    g_eff->SetMarkerColor(kRed);
    g_eff->SetMarkerSize(2);
    g_eff->GetXaxis()->SetTitle("Primary Energy (GeV)");
    g_eff->GetYaxis()->SetTitle("Hit Rate (hits/primary)");
    g_eff->SetTitle("Luminosity Response vs Energy");
    g_eff->Draw("AP");

    // Systematic uncertainties (placeholder)
    c1->cd(3);
    vector<string> systematic_sources = {"Statistics", "Geometry", "Physics", "Calibration"};
    vector<double> systematic_errors = {
        sqrt(lumi_data.n_lumi_hits) / lumi_data.n_lumi_hits * 100,  // Statistical
        2.0,   // Geometry uncertainty (estimate)
        5.0,   // Physics model uncertainty (estimate)
        1.0    // Calibration uncertainty (estimate)
    };

    TH1F* h_systematics = new TH1F("h_systematics", "Systematic Uncertainties;Source;Uncertainty (%)",
                                  systematic_sources.size(), 0, systematic_sources.size());
    for (int i = 0; i < systematic_sources.size(); i++) {
        h_systematics->GetXaxis()->SetBinLabel(i+1, systematic_sources[i].c_str());
        h_systematics->SetBinContent(i+1, systematic_errors[i]);
    }
    h_systematics->SetFillColor(kYellow);
    h_systematics->Draw();

    c1->SaveAs("result_luminosity/calibration_analysis.png");

    // ================================
    // FINAL LUMINOSITY SUMMARY
    // ================================

    double total_systematic = 0;
    for (double err : systematic_errors) total_systematic += err * err;
    total_systematic = sqrt(total_systematic);

    summary << "\n=== LUMINOSITY MEASUREMENT SUMMARY ===" << endl;
    summary << "Primary luminosity indicator: " << lumi_hit_rate << " ± "
            << sqrt(lumi_data.n_lumi_hits)/lumi_data.n_primaries << " hits/primary (stat.)" << endl;
    summary << "Energy-based indicator: " << lumi_energy_rate << " MeV/primary" << endl;
    summary << "Total systematic uncertainty: ±" << total_systematic << "%" << endl;
    summary << endl;
    summary << "Detector response characteristics:" << endl;
    summary << "  - Primary-to-lumi conversion: " << lumi_hit_rate * 100 << "%" << endl;
    summary << "  - Energy resolution: " << (lumi_data.n_lumi_hits > 0 ?
               sqrt(lumi_data.total_lumi_energy / lumi_data.n_lumi_hits) /
               (lumi_data.total_lumi_energy / lumi_data.n_lumi_hits) * 100 : 0) << "%" << endl;
    summary << endl;
    summary << "Recommendations for luminosity monitoring:" << endl;
    summary << "  1. Use hit rate in luminosity detector as primary indicator" << endl;
    if (lumi_particles.size() > 0) {
        summary << "  2. Monitor " << lumi_particles[0].second << " contribution (largest signal)" << endl;
    } else {
        summary << "  2. Monitor particle contributions (no data in current run)" << endl;
    }
    summary << "  3. Apply geometric acceptance correction" << endl;
    summary << "  4. Regular calibration with known beam intensities" << endl;

    summary.close();

    cout << "\n============================================================" << endl;
    cout << "COMPREHENSIVE LUMINOSITY ANALYSIS COMPLETE!" << endl;
    cout << "============================================================" << endl;
    cout << "Results saved in result_luminosity/ directory:" << endl;
    cout << "  • Luminosity overview plots" << endl;
    cout << "  • Spatial response analysis" << endl;
    cout << "  • Calibration curves and systematics" << endl;
    cout << "  • Comprehensive luminosity summary" << endl;
    cout << "============================================================" << endl;
    cout << "KEY RESULTS (normalized to " << scientific << TARGET_PROTONS << " protons):" << endl;
    cout << "  Total LumiSD hits: " << fixed << setprecision(0) << scaled_lumi_hits << endl;
    cout << "  Total energy deposited: " << scaled_lumi_energy/1000.0 << " GeV" << endl;
    cout << "  Hit rate: " << scientific << lumi_hit_rate << " hits/primary" << endl;
    cout << "============================================================" << endl;

    treeFile->Close();
    if (histFile) histFile->Close();
    delete c1;
}

// Allow standalone execution
#ifndef __CLING__
int main() {
    AnaLuminosity();
    return 0;
}
#endif
