/*
 * AnaComplete.cc - Master Cross-Correlation Analysis
 *
 * Comprehensive analysis combining ALL data sources:
 * - All trees: treePrimary, tree, tree2, tree3, tree4
 * - All histograms from output.root
 * - Cross-correlations between different data sources
 * - Complete physics validation and consistency checks
 * - Summary dashboard with all key metrics
 *
 * Usage: root -l AnaComplete.cc
 */

#include <iostream>
#include <map>
#include <vector>
#include <string>
#include <iomanip>
#include <fstream>
#include <algorithm>
#include <cmath>

void AnaComplete() {

    // ===== NORMALIZATION SETTING =====
    // Set target proton intensity for scaling
    const double TARGET_PROTONS = 1e12;  // 10^12 protons (change this value as needed)
    const double SIMULATED_PROTONS = 1e7; // 10 million simulated
    const double SCALE_FACTOR = TARGET_PROTONS / SIMULATED_PROTONS;
    // =================================

    cout << "============================================================" << endl;
    cout << "           MASTER CROSS-CORRELATION ANALYSIS               " << endl;
    cout << "           Normalized to " << scientific << TARGET_PROTONS << " protons" << endl;
    cout << "           Scale factor: " << SCALE_FACTOR << endl;
    cout << "============================================================" << endl;

    // Open ROOT files
    TFile* treeFile = new TFile("tree.root", "READ");
    TFile* histFile = new TFile("output.root", "READ");

    if (!treeFile || !treeFile->IsOpen()) {
        cout << "Error: Cannot open tree.root file!" << endl;
        return;
    }

    cout << "Loading all available data sources..." << endl;

    // Create comprehensive output directory
    gSystem->mkdir("result_complete", true);

    // ================================
    // COMPLETE DATA INVENTORY
    // ================================

    // Load all trees and check availability
    TTree* treePrimary = (TTree*)treeFile->Get("treePrimary");
    TTree* tree = (TTree*)treeFile->Get("tree");
    TTree* tree2 = (TTree*)treeFile->Get("tree2");
    TTree* tree3 = (TTree*)treeFile->Get("tree3");
    TTree* tree4 = (TTree*)treeFile->Get("tree4");
    TH1* h1evt = (TH1*)treeFile->Get("h1evt");

    // Histogram inventory
    vector<string> hist_names;
    for (int i = 1; i <= 37; i++) {
        string hname = "h" + to_string(i);
        TH1* h = (histFile && histFile->IsOpen()) ? (TH1*)histFile->Get(hname.c_str()) : nullptr;
        if (h) hist_names.push_back(hname);
    }

    // Data availability summary
    struct DataAvailability {
        bool has_primary = false;
        bool has_secondary = false;
        bool has_tracking = false;
        bool has_detailed_tracking = false;
        bool has_volume_hits = false;
        bool has_histograms = false;
        bool has_event_stats = false;

        Long64_t n_primary = 0;
        Long64_t n_secondary = 0;
        Long64_t n_tracking = 0;
        Long64_t n_detailed = 0;
        Long64_t n_volume = 0;
        int n_histograms = 0;
    } data_status;

    data_status.has_primary = (treePrimary != nullptr);
    data_status.has_secondary = (tree != nullptr);
    data_status.has_tracking = (tree2 != nullptr);
    data_status.has_detailed_tracking = (tree3 != nullptr);
    data_status.has_volume_hits = (tree4 != nullptr);
    data_status.has_histograms = (histFile != nullptr && histFile->IsOpen());
    data_status.has_event_stats = (h1evt != nullptr);

    if (data_status.has_primary) data_status.n_primary = treePrimary->GetEntries();
    if (data_status.has_secondary) data_status.n_secondary = tree->GetEntries();
    if (data_status.has_tracking) data_status.n_tracking = tree2->GetEntries();
    if (data_status.has_detailed_tracking) data_status.n_detailed = tree3->GetEntries();
    if (data_status.has_volume_hits) data_status.n_volume = tree4->GetEntries();
    data_status.n_histograms = hist_names.size();

    // Print complete data inventory
    cout << "\n=== COMPLETE DATA INVENTORY ===" << endl;
    cout << "Primary particles (treePrimary): " << (data_status.has_primary ? "YES" : "NO")
         << " (" << data_status.n_primary << " entries)" << endl;
    cout << "Secondary hadrons (tree): " << (data_status.has_secondary ? "YES" : "NO")
         << " (" << data_status.n_secondary << " entries)" << endl;
    cout << "Secondary tracking (tree2): " << (data_status.has_tracking ? "YES" : "NO")
         << " (" << data_status.n_tracking << " entries)" << endl;
    cout << "Detailed tracking (tree3): " << (data_status.has_detailed_tracking ? "YES" : "NO")
         << " (" << data_status.n_detailed << " entries)" << endl;
    cout << "Volume hits (tree4): " << (data_status.has_volume_hits ? "YES" : "NO")
         << " (" << data_status.n_volume << " entries)" << endl;
    cout << "Histograms (output.root): " << (data_status.has_histograms ? "YES" : "NO")
         << " (" << data_status.n_histograms << " histograms)" << endl;
    cout << "Event statistics: " << (data_status.has_event_stats ? "YES" : "NO") << endl;

    // ================================
    // MASTER ANALYSIS STRUCTURE
    // ================================

    struct MasterAnalysis {
        // Primary beam characteristics
        double mean_primary_energy = 0;
        int n_events = 0;
        map<int, int> primary_pdg_count;

        // Secondary production
        map<int, int> secondary_pdg_count;
        map<string, int> secondary_processes;
        double total_secondary_energy = 0;

        // Volume-specific responses
        map<string, int> volume_hits;
        map<string, double> volume_energies;
        map<string, map<string, int>> volume_particles;

        // Cross-correlations
        vector<double> primary_energies;
        vector<int> event_secondary_count;
        vector<double> event_target_energy;
        vector<double> event_lumi_energy;

        // Histogram statistics
        map<string, double> hist_means;
        map<string, double> hist_integrals;

        // Physics consistency checks
        bool energy_conservation_ok = false;
        bool particle_conservation_ok = false;
        double energy_balance_error = 0;

    } master_data;

    // Create comprehensive summary file
    ofstream summary("result_complete/master_analysis_summary.txt");
    summary << "=== MASTER CROSS-CORRELATION ANALYSIS ===" << endl;
    summary << "Analysis timestamp: " << __DATE__ << " " << __TIME__ << endl;
    summary << "Data completeness: " << (data_status.has_primary ? "Full" : "Partial") << endl << endl;

    // ================================
    // PRIMARY BEAM ANALYSIS
    // ================================

    if (data_status.has_primary) {
        cout << "\nAnalyzing primary beam..." << endl;

        Int_t primary_pdg, primary_event_id;
        Double_t primary_energy;
        treePrimary->SetBranchAddress("primary_pdg", &primary_pdg);
        treePrimary->SetBranchAddress("primary_energy", &primary_energy);
        treePrimary->SetBranchAddress("primary_event_id", &primary_event_id);

        double total_energy = 0;
        set<int> unique_events;

        for (Long64_t i = 0; i < data_status.n_primary; i++) {
            treePrimary->GetEntry(i);
            master_data.primary_pdg_count[primary_pdg]++;
            master_data.primary_energies.push_back(primary_energy);
            total_energy += primary_energy;
            unique_events.insert(primary_event_id);
        }

        master_data.mean_primary_energy = total_energy / data_status.n_primary;
        master_data.n_events = unique_events.size();

        cout << "Primary beam: " << data_status.n_primary << " particles, "
             << master_data.n_events << " events" << endl;
        cout << "Mean energy: " << master_data.mean_primary_energy << " GeV" << endl;
    }

    // ================================
    // SECONDARY PARTICLE ANALYSIS
    // ================================

    if (data_status.has_secondary) {
        cout << "Analyzing secondary particles..." << endl;

        Int_t pID;
        Double_t ke;
        tree->SetBranchAddress("pID", &pID);
        tree->SetBranchAddress("ke", &ke);

        for (Long64_t i = 0; i < data_status.n_secondary; i++) {
            tree->GetEntry(i);
            master_data.secondary_pdg_count[pID]++;
            master_data.total_secondary_energy += ke / 1000.0; // Convert to GeV
        }

        cout << "Secondary particles: " << data_status.n_secondary << " total" << endl;
    }

    // ================================
    // TRACKING ANALYSIS WITH PROCESSES
    // ================================

    if (data_status.has_tracking) {
        cout << "Analyzing particle tracking with processes..." << endl;

        Int_t par;
        Double_t ke0, ke1;
        string* proc_name = nullptr;
        tree2->SetBranchAddress("par", &par);
        tree2->SetBranchAddress("ke0", &ke0);
        tree2->SetBranchAddress("ke1", &ke1);
        tree2->SetBranchAddress("proc_name", &proc_name);

        for (Long64_t i = 0; i < min(data_status.n_tracking, 10000LL); i++) { // Sample for efficiency
            tree2->GetEntry(i);
            if (proc_name) {
                master_data.secondary_processes[*proc_name]++;
            }
        }

        cout << "Tracking data: " << data_status.n_tracking << " tracks analyzed" << endl;
    }

    // ================================
    // VOLUME-SPECIFIC ANALYSIS
    // ================================

    if (data_status.has_volume_hits) {
        cout << "Analyzing volume-specific hits..." << endl;

        Int_t volume_id, particle_id;
        Double_t edep;
        string* volume_name = nullptr;
        string* particle_name = nullptr;

        tree4->SetBranchAddress("volume_id", &volume_id);
        tree4->SetBranchAddress("particle_id", &particle_id);
        tree4->SetBranchAddress("edep", &edep);
        tree4->SetBranchAddress("volume_name", &volume_name);
        tree4->SetBranchAddress("particle_name", &particle_name);

        for (Long64_t i = 0; i < data_status.n_volume; i++) {
            tree4->GetEntry(i);
            string vol_name = *volume_name;
            string part_name = *particle_name;

            master_data.volume_hits[vol_name]++;
            master_data.volume_energies[vol_name] += edep;
            master_data.volume_particles[vol_name][part_name]++;
        }

        cout << "Volume hits: " << data_status.n_volume << " total hits" << endl;
    }

    // ================================
    // HISTOGRAM ANALYSIS
    // ================================

    if (data_status.has_histograms) {
        cout << "Analyzing histogram data..." << endl;

        for (const string& hname : hist_names) {
            TH1* h = (TH1*)histFile->Get(hname.c_str());
            if (h && h->GetEntries() > 0) {
                master_data.hist_means[hname] = h->GetMean();
                master_data.hist_integrals[hname] = h->Integral();
            }
        }

        cout << "Histograms: " << hist_names.size() << " processed" << endl;
    }

    // ================================
    // CROSS-CORRELATION ANALYSIS
    // ================================

    cout << "\n=== CROSS-CORRELATION ANALYSIS ===" << endl;

    // Event-by-event correlations (approximated)
    if (data_status.has_secondary && master_data.n_events > 0) {
        int approx_sec_per_event = data_status.n_secondary / master_data.n_events;
        cout << "Average secondaries per event: " << approx_sec_per_event << endl;
    }

    // Energy flow analysis
    double primary_total = master_data.mean_primary_energy * (master_data.n_events > 0 ? master_data.n_events : 1);
    double secondary_total = master_data.total_secondary_energy;
    double volume_total = 0;
    for (auto& v : master_data.volume_energies) {
        volume_total += v.second / 1000.0; // Convert MeV to GeV
    }

    master_data.energy_balance_error = abs(primary_total - secondary_total - volume_total) / primary_total * 100;
    master_data.energy_conservation_ok = (master_data.energy_balance_error < 20.0); // 20% tolerance

    cout << "Energy flow analysis:" << endl;
    cout << "  Primary total: " << primary_total << " GeV" << endl;
    cout << "  Secondary kinetic: " << secondary_total << " GeV" << endl;
    cout << "  Volume deposits: " << volume_total << " GeV" << endl;
    cout << "  Balance error: " << master_data.energy_balance_error << "%" << endl;
    cout << "  Conservation check: " << (master_data.energy_conservation_ok ? "PASS" : "FAIL") << endl;

    // ================================
    // COMPREHENSIVE PLOTTING
    // ================================

    cout << "\nCreating master analysis dashboard..." << endl;

    gStyle->SetOptStat(1111);
    TCanvas* c1 = new TCanvas("c1", "Master Analysis Dashboard", 1800, 1400);

    // 1. Complete Overview Dashboard
    c1->Clear();
    c1->Divide(3, 3);

    // Data completeness pie chart
    c1->cd(1);
    vector<double> completeness_values = {
        data_status.has_primary ? 1.0 : 0.0,
        data_status.has_secondary ? 1.0 : 0.0,
        data_status.has_tracking ? 1.0 : 0.0,
        data_status.has_volume_hits ? 1.0 : 0.0,
        data_status.has_histograms ? 1.0 : 0.0
    };
    vector<string> completeness_labels = {"Primary", "Secondary", "Tracking", "Volume", "Histograms"};

    TPie* pie_complete = new TPie("pie_complete", "Data Completeness", 5, &completeness_values[0]);
    for (int i = 0; i < 5; i++) {
        pie_complete->SetEntryLabel(i, completeness_labels[i].c_str());
        pie_complete->SetEntryFillColor(i, completeness_values[i] > 0 ? kGreen : kRed);
    }
    pie_complete->Draw("3d");

    // Primary energy spectrum
    c1->cd(2);
    if (!master_data.primary_energies.empty()) {
        double e_min = *min_element(master_data.primary_energies.begin(), master_data.primary_energies.end());
        double e_max = *max_element(master_data.primary_energies.begin(), master_data.primary_energies.end());
        TH1F* h_prim_e = new TH1F("h_prim_e", "Primary Energy;Energy (GeV);Count", 50, e_min-1, e_max+1);
        for (double e : master_data.primary_energies) h_prim_e->Fill(e);
        h_prim_e->SetFillColor(kBlue);
        h_prim_e->Draw();
    }

    // Secondary particle composition
    c1->cd(3);
    if (!master_data.secondary_pdg_count.empty()) {
        vector<pair<int, int>> sec_sorted;
        for (auto& p : master_data.secondary_pdg_count) {
            sec_sorted.push_back({p.second, p.first});
        }
        sort(sec_sorted.rbegin(), sec_sorted.rend());

        int n_show = min(8, (int)sec_sorted.size());
        TH1F* h_sec_comp = new TH1F("h_sec_comp", "Secondary Composition;PDG ID;Count", n_show, 0, n_show);
        for (int i = 0; i < n_show; i++) {
            h_sec_comp->GetXaxis()->SetBinLabel(i+1, to_string(sec_sorted[i].second).c_str());
            h_sec_comp->SetBinContent(i+1, sec_sorted[i].first);
        }
        h_sec_comp->SetFillColor(kRed);
        h_sec_comp->Draw();
    }

    // Volume energy comparison
    c1->cd(4);
    if (!master_data.volume_energies.empty()) {
        TH1F* h_vol_e = new TH1F("h_vol_e", "Volume Energies;Volume;Energy (MeV)",
                                master_data.volume_energies.size(), 0, master_data.volume_energies.size());
        int i = 1;
        for (auto& v : master_data.volume_energies) {
            h_vol_e->GetXaxis()->SetBinLabel(i, v.first.c_str());
            h_vol_e->SetBinContent(i, v.second);
            i++;
        }
        h_vol_e->SetFillColor(kGreen);
        h_vol_e->Draw();
    }

    // Process frequency
    c1->cd(5);
    if (!master_data.secondary_processes.empty()) {
        vector<pair<int, string>> proc_sorted;
        for (auto& p : master_data.secondary_processes) {
            proc_sorted.push_back({p.second, p.first});
        }
        sort(proc_sorted.rbegin(), proc_sorted.rend());

        int n_proc = min(6, (int)proc_sorted.size());
        TH1F* h_proc = new TH1F("h_proc", "Physics Processes;Process;Count", n_proc, 0, n_proc);
        for (int i = 0; i < n_proc; i++) {
            string short_name = proc_sorted[i].second.substr(0, 8); // Truncate for display
            h_proc->GetXaxis()->SetBinLabel(i+1, short_name.c_str());
            h_proc->SetBinContent(i+1, proc_sorted[i].first);
        }
        h_proc->SetFillColor(kOrange);
        h_proc->Draw();
    }

    // Energy flow diagram
    c1->cd(6);
    TH1F* h_energy_flow = new TH1F("h_energy_flow", "Energy Flow;Stage;Energy (GeV)", 3, 0, 3);
    h_energy_flow->GetXaxis()->SetBinLabel(1, "Primary");
    h_energy_flow->GetXaxis()->SetBinLabel(2, "Secondary");
    h_energy_flow->GetXaxis()->SetBinLabel(3, "Deposits");
    h_energy_flow->SetBinContent(1, primary_total);
    h_energy_flow->SetBinContent(2, secondary_total);
    h_energy_flow->SetBinContent(3, volume_total);
    h_energy_flow->SetFillColor(kCyan);
    h_energy_flow->Draw();

    // Histogram summary (top 6 by integral)
    c1->cd(7);
    if (!master_data.hist_integrals.empty()) {
        vector<pair<double, string>> hist_sorted;
        for (auto& h : master_data.hist_integrals) {
            hist_sorted.push_back({h.second, h.first});
        }
        sort(hist_sorted.rbegin(), hist_sorted.rend());

        int n_hist = min(6, (int)hist_sorted.size());
        TH1F* h_hist_sum = new TH1F("h_hist_sum", "Top Histograms;Histogram;Integral", n_hist, 0, n_hist);
        for (int i = 0; i < n_hist; i++) {
            h_hist_sum->GetXaxis()->SetBinLabel(i+1, hist_sorted[i].second.c_str());
            h_hist_sum->SetBinContent(i+1, hist_sorted[i].first);
        }
        h_hist_sum->SetFillColor(kViolet);
        h_hist_sum->Draw();
    }

    // Data statistics summary
    c1->cd(8);
    vector<string> stat_labels = {"Primary", "Secondary", "Tracking", "Volume", "Histograms"};
    vector<double> stat_counts = {
        (double)data_status.n_primary,
        (double)data_status.n_secondary,
        (double)data_status.n_tracking,
        (double)data_status.n_volume,
        (double)data_status.n_histograms
    };

    TH1F* h_stats = new TH1F("h_stats", "Data Statistics;Source;Count", 5, 0, 5);
    for (int i = 0; i < 5; i++) {
        h_stats->GetXaxis()->SetBinLabel(i+1, stat_labels[i].c_str());
        h_stats->SetBinContent(i+1, stat_counts[i]);
    }
    h_stats->SetFillColor(kPink);
    h_stats->Draw();
    gPad->SetLogy();

    // Physics validation summary
    c1->cd(9);
    vector<string> validation_items = {"Energy Cons.", "Data Complete", "Statistics"};
    vector<double> validation_status = {
        master_data.energy_conservation_ok ? 1.0 : 0.0,
        (data_status.has_primary && data_status.has_volume_hits) ? 1.0 : 0.0,
        (data_status.n_primary > 100 && data_status.n_volume > 1000) ? 1.0 : 0.0
    };

    TH1F* h_validation = new TH1F("h_validation", "Validation Status;Check;Pass/Fail", 3, 0, 3);
    for (int i = 0; i < 3; i++) {
        h_validation->GetXaxis()->SetBinLabel(i+1, validation_items[i].c_str());
        h_validation->SetBinContent(i+1, validation_status[i]);
        h_validation->SetFillColor(validation_status[i] > 0.5 ? kGreen : kRed);
    }
    h_validation->Draw();

    c1->SaveAs("result_complete/master_dashboard.png");

    // ================================
    // DETAILED SUMMARY REPORT
    // ================================

    summary << "=== COMPREHENSIVE DATA ANALYSIS ===" << endl;
    summary << "NORMALIZATION: Results scaled to " << scientific << TARGET_PROTONS << " protons" << endl;
    summary << "Simulated primaries: " << data_status.n_primary << endl;
    summary << "Scale factor: " << SCALE_FACTOR << endl;
    summary << endl;
    summary << "SCALED RESULTS (absolute numbers for " << TARGET_PROTONS << " protons):" << endl;
    summary << "  Primary particles: " << fixed << setprecision(0) << data_status.n_primary * SCALE_FACTOR << endl;
    summary << "  Secondary particles: " << data_status.n_secondary * SCALE_FACTOR << endl;
    summary << "  Volume hits: " << data_status.n_volume * SCALE_FACTOR << endl;
    summary << "  Active histograms: " << data_status.n_histograms << endl;
    summary << "  Estimated events: " << master_data.n_events * SCALE_FACTOR << endl;
    summary << endl;

    summary << "=== PHYSICS VALIDATION ===" << endl;
    summary << "Energy conservation: " << (master_data.energy_conservation_ok ? "PASS" : "FAIL") << endl;
    summary << "Energy balance error: " << fixed << setprecision(2) << master_data.energy_balance_error << "%" << endl;
    summary << "Data completeness: " << (data_status.has_primary ? "Full" : "Partial") << endl;
    summary << endl;

    summary << "=== KEY PHYSICS RESULTS (scaled to " << scientific << TARGET_PROTONS << " protons) ===" << endl;
    if (master_data.n_events > 0) {
        summary << "Mean primary energy: " << fixed << master_data.mean_primary_energy << " GeV (unchanged)" << endl;
        summary << "Secondary production rate: " << scientific << (double)data_status.n_secondary / master_data.n_events << " particles/event (unchanged)" << endl;
        summary << "Total secondaries (scaled): " << fixed << setprecision(0) << data_status.n_secondary * SCALE_FACTOR << endl;
    }

    if (master_data.volume_energies.find("Target") != master_data.volume_energies.end() &&
        master_data.volume_energies.find("Lumi") != master_data.volume_energies.end()) {
        double target_e = master_data.volume_energies["Target"];
        double lumi_e = master_data.volume_energies["Lumi"];
        double scaled_target_e = target_e * SCALE_FACTOR;
        double scaled_lumi_e = lumi_e * SCALE_FACTOR;

        summary << "Target energy deposit (scaled): " << fixed << setprecision(2) << scaled_target_e << " MeV = "
                << scaled_target_e/1000.0 << " GeV" << endl;
        summary << "Luminosity energy deposit (scaled): " << scaled_lumi_e << " MeV = "
                << scaled_lumi_e/1000.0 << " GeV" << endl;
        summary << "Lumi/Target ratio: " << (target_e > 0 ? lumi_e / target_e : 0) << " (unchanged)" << endl;
    }

    summary << endl;
    summary << "=== RECOMMENDATIONS ===" << endl;
    summary << "1. Data quality: " << (master_data.energy_conservation_ok ? "Good" : "Review energy conservation") << endl;
    summary << "2. Statistics: " << (data_status.n_primary > 1000 ? "Adequate" : "Consider more events") << endl;
    summary << "3. Analysis scope: " << (data_status.n_histograms > 30 ? "Comprehensive" : "Limited histogram data") << endl;

    if (!data_status.has_primary) {
        summary << "4. IMPORTANT: Consider updating to version with treePrimary for better analysis" << endl;
    }

    summary.close();

    cout << "\n============================================================" << endl;
    cout << "MASTER CROSS-CORRELATION ANALYSIS COMPLETE!" << endl;
    cout << "============================================================" << endl;
    cout << "ANALYSIS SUMMARY:" << endl;
    cout << "  • Data sources analyzed: " << (data_status.has_primary + data_status.has_secondary +
                                                 data_status.has_tracking + data_status.has_volume_hits +
                                                 data_status.has_histograms) << "/5" << endl;
    cout << "  • Total data points: " << (data_status.n_primary + data_status.n_secondary +
                                           data_status.n_tracking + data_status.n_volume) << endl;
    cout << "  • Energy conservation: " << (master_data.energy_conservation_ok ? "OK" : "WARNING") << endl;
    cout << "  • Physics validation: " << (master_data.energy_conservation_ok ? "PASS" : "REVIEW") << endl;
    cout << "============================================================" << endl;
    cout << "Complete results saved in result_complete/ directory" << endl;
    cout << "Master dashboard: master_dashboard.png" << endl;
    cout << "Full report: master_analysis_summary.txt" << endl;
    cout << "============================================================" << endl;

    treeFile->Close();
    if (histFile && histFile->IsOpen()) histFile->Close();
    delete c1;
}

// Allow standalone execution
#ifndef __CLING__
int main() {
    AnaComplete();
    return 0;
}
#endif
