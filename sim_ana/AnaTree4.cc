/*
 * AnaTree4.cc - Comprehensive Volume-Specific Hit Analysis
 *
 * Analyzes tree4 from tree.root containing detailed volume-specific energy deposits
 * Focus: Target vs Luminosity detector comparison, spatial analysis, particle-specific deposits
 *
 * Usage: root -l AnaTree4.cc
 */

#include <iostream>
#include <map>
#include <vector>
#include <string>
#include <iomanip>
#include <fstream>
#include <set>

void AnaTree4() {

    cout << "============================================================" << endl;
    cout << "        VOLUME-SPECIFIC HIT ANALYSIS (Tree4)               " << endl;
    cout << "============================================================" << endl;

    // Open ROOT file
    TFile* file = new TFile("tree.root", "READ");
    if (!file || !file->IsOpen()) {
        cout << "Error: Cannot open tree.root file!" << endl;
        return;
    }

    // Get tree4 containing volume-specific hits
    TTree* tree4 = (TTree*)file->Get("tree4");
    if (!tree4) {
        cout << "Error: tree4 not found in file!" << endl;
        cout << "Make sure the simulation includes volume-specific hit recording." << endl;
        file->Close();
        return;
    }

    Long64_t entries = tree4->GetEntries();
    cout << "Total volume-specific hits recorded: " << entries << endl;

    if (entries == 0) {
        cout << "No hits recorded in tree4. Check detector setup." << endl;
        file->Close();
        return;
    }

    // Create output directory
    gSystem->mkdir("result_tree4", true);

    // Setup branch addresses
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

    // Analysis containers
    map<string, double> volume_total_edep;
    map<string, int> volume_hit_count;
    map<string, map<string, double>> volume_particle_edep;  // [volume][particle] = energy
    map<string, map<string, int>> volume_particle_count;    // [volume][particle] = count
    map<string, vector<double>> volume_hit_x, volume_hit_y, volume_hit_z;
    map<string, vector<double>> volume_edep_list, volume_ke_list;

    // PDG to particle name mapping for better analysis
    map<int, string> pdg_names = {
        {22, "gamma"}, {11, "e-"}, {-11, "e+"}, {13, "mu-"}, {-13, "mu+"},
        {2212, "proton"}, {2112, "neutron"}, {-2212, "antiproton"},
        {211, "pi+"}, {-211, "pi-"}, {111, "pi0"},
        {321, "K+"}, {-321, "K-"}, {311, "K0"}, {-311, "K0bar"},
        {1000010020, "deuteron"}, {1000020040, "alpha"}
    };

    cout << "Processing " << entries << " hits..." << endl;

    // Event loop
    for (Long64_t i = 0; i < entries; i++) {
        tree4->GetEntry(i);

        string vol_name = *volume_name;
        string part_name = *particle_name;

        // Accumulate statistics
        volume_total_edep[vol_name] += edep;
        volume_hit_count[vol_name]++;
        volume_particle_edep[vol_name][part_name] += edep;
        volume_particle_count[vol_name][part_name]++;

        // Store hit information for spatial analysis
        volume_hit_x[vol_name].push_back(hit_x);
        volume_hit_y[vol_name].push_back(hit_y);
        volume_hit_z[vol_name].push_back(hit_z);
        volume_edep_list[vol_name].push_back(edep);
        volume_ke_list[vol_name].push_back(hit_ke);

        if ((i + 1) % 10000 == 0) {
            cout << "Processed " << (i + 1) << " / " << entries << " hits" << endl;
        }
    }

    // Create analysis summary
    ofstream summary("result_tree4/volume_analysis_summary.txt");
    summary << "=== VOLUME-SPECIFIC HIT ANALYSIS ===" << endl;
    summary << "Total hits processed: " << entries << endl;
    summary << "Analysis date: " << __DATE__ << " " << __TIME__ << endl << endl;

    // Setup plotting
    gStyle->SetOptStat(1111);
    TCanvas* c1 = new TCanvas("c1", "Volume Analysis", 1400, 1000);

    cout << "\n=== VOLUME SUMMARY ===" << endl;
    summary << "=== VOLUME SUMMARY ===" << endl;

    // Print volume statistics
    double total_energy_all_volumes = 0;
    int total_hits_all_volumes = 0;

    for (auto& vol : volume_total_edep) {
        string vol_name = vol.first;
        double total_edep = vol.second;
        int total_hits = volume_hit_count[vol_name];

        total_energy_all_volumes += total_edep;
        total_hits_all_volumes += total_hits;

        cout << vol_name << ":" << endl;
        cout << "  Total energy deposit: " << total_edep << " MeV" << endl;
        cout << "  Total hits: " << total_hits << endl;
        cout << "  Average energy per hit: " << (total_hits > 0 ? total_edep/total_hits : 0) << " MeV" << endl;

        summary << vol_name << ":" << endl;
        summary << "  Energy: " << total_edep << " MeV (" << 100.0*total_edep/total_energy_all_volumes << "%)" << endl;
        summary << "  Hits: " << total_hits << " (" << 100.0*total_hits/total_hits_all_volumes << "%)" << endl;
        summary << "  Avg per hit: " << (total_hits > 0 ? total_edep/total_hits : 0) << " MeV" << endl;

        // Particle breakdown for this volume
        cout << "  Particle contributions:" << endl;
        summary << "  Particle contributions:" << endl;

        vector<pair<double, string>> particle_ranking;
        for (auto& part : volume_particle_edep[vol_name]) {
            particle_ranking.push_back({part.second, part.first});
        }
        sort(particle_ranking.rbegin(), particle_ranking.rend());

        for (auto& p : particle_ranking) {
            double part_edep = p.first;
            string part_name = p.second;
            int part_count = volume_particle_count[vol_name][part_name];
            double fraction = (total_edep > 0 ? 100.0 * part_edep / total_edep : 0);

            if (fraction > 1.0) { // Only show significant contributors
                cout << "    " << part_name << ": " << part_edep << " MeV ("
                     << fixed << setprecision(1) << fraction << "%, "
                     << part_count << " hits)" << endl;
                summary << "    " << part_name << ": " << part_edep << " MeV ("
                       << fraction << "%, " << part_count << " hits)" << endl;
            }
        }
        cout << endl;
        summary << endl;
    }

    // ================================
    // DETAILED PLOTTING SECTION
    // ================================

    cout << "Creating detailed plots..." << endl;

    // 1. Energy Deposition Comparison
    c1->Clear();
    c1->Divide(2, 2);

    // Target energy deposits
    if (volume_edep_list.find("Target") != volume_edep_list.end()) {
        c1->cd(1);
        vector<double>& target_edep = volume_edep_list["Target"];
        TH1F* h_target_edep = new TH1F("h_target_edep", "Target Energy Deposits;Energy (MeV);Hits", 100, 0,
                                       *max_element(target_edep.begin(), target_edep.end()));
        for (double e : target_edep) h_target_edep->Fill(e);
        h_target_edep->SetFillColor(kRed);
        h_target_edep->SetFillStyle(3144);
        h_target_edep->Draw();
        gPad->SetLogy();
    }

    // Luminosity detector energy deposits
    if (volume_edep_list.find("Lumi") != volume_edep_list.end()) {
        c1->cd(2);
        vector<double>& lumi_edep = volume_edep_list["Lumi"];
        TH1F* h_lumi_edep = new TH1F("h_lumi_edep", "Lumi Energy Deposits;Energy (MeV);Hits", 100, 0,
                                     *max_element(lumi_edep.begin(), lumi_edep.end()));
        for (double e : lumi_edep) h_lumi_edep->Fill(e);
        h_lumi_edep->SetFillColor(kBlue);
        h_lumi_edep->SetFillStyle(3145);
        h_lumi_edep->Draw();
        gPad->SetLogy();
    }

    // Kinetic energy distributions
    if (volume_ke_list.find("Target") != volume_ke_list.end()) {
        c1->cd(3);
        vector<double>& target_ke = volume_ke_list["Target"];
        TH1F* h_target_ke = new TH1F("h_target_ke", "Target Particle Kinetic Energy;KE (MeV);Hits", 100, 0, 100);
        for (double ke : target_ke) h_target_ke->Fill(ke);
        h_target_ke->SetFillColor(kGreen);
        h_target_ke->SetFillStyle(3146);
        h_target_ke->Draw();
        gPad->SetLogy();
    }

    if (volume_ke_list.find("Lumi") != volume_ke_list.end()) {
        c1->cd(4);
        vector<double>& lumi_ke = volume_ke_list["Lumi"];
        TH1F* h_lumi_ke = new TH1F("h_lumi_ke", "Lumi Particle Kinetic Energy;KE (MeV);Hits", 100, 0, 100);
        for (double ke : lumi_ke) h_lumi_ke->Fill(ke);
        h_lumi_ke->SetFillColor(kMagenta);
        h_lumi_ke->SetFillStyle(3147);
        h_lumi_ke->Draw();
        gPad->SetLogy();
    }

    c1->SaveAs("result_tree4/energy_distributions.png");

    // 2. Spatial Distribution Analysis
    c1->Clear();
    c1->Divide(2, 3);

    // Target spatial distributions
    if (volume_hit_x.find("Target") != volume_hit_x.end()) {
        // X distribution
        c1->cd(1);
        vector<double>& target_x = volume_hit_x["Target"];
        double x_min = *min_element(target_x.begin(), target_x.end());
        double x_max = *max_element(target_x.begin(), target_x.end());
        TH1F* h_target_x = new TH1F("h_target_x", "Target X Distribution;X (mm);Hits", 100, x_min-5, x_max+5);
        for (double x : target_x) h_target_x->Fill(x);
        h_target_x->SetFillColor(kRed);
        h_target_x->Draw();

        // Y distribution
        c1->cd(2);
        vector<double>& target_y = volume_hit_y["Target"];
        double y_min = *min_element(target_y.begin(), target_y.end());
        double y_max = *max_element(target_y.begin(), target_y.end());
        TH1F* h_target_y = new TH1F("h_target_y", "Target Y Distribution;Y (mm);Hits", 100, y_min-5, y_max+5);
        for (double y : target_y) h_target_y->Fill(y);
        h_target_y->SetFillColor(kRed);
        h_target_y->Draw();

        // Z distribution
        c1->cd(3);
        vector<double>& target_z = volume_hit_z["Target"];
        double z_min = *min_element(target_z.begin(), target_z.end());
        double z_max = *max_element(target_z.begin(), target_z.end());
        TH1F* h_target_z = new TH1F("h_target_z", "Target Z Distribution;Z (mm);Hits", 100, z_min-5, z_max+5);
        for (double z : target_z) h_target_z->Fill(z);
        h_target_z->SetFillColor(kRed);
        h_target_z->Draw();
    }

    // Lumi spatial distributions
    if (volume_hit_x.find("Lumi") != volume_hit_x.end()) {
        c1->cd(4);
        vector<double>& lumi_x = volume_hit_x["Lumi"];
        double x_min = *min_element(lumi_x.begin(), lumi_x.end());
        double x_max = *max_element(lumi_x.begin(), lumi_x.end());
        TH1F* h_lumi_x = new TH1F("h_lumi_x", "Lumi X Distribution;X (mm);Hits", 100, x_min-10, x_max+10);
        for (double x : lumi_x) h_lumi_x->Fill(x);
        h_lumi_x->SetFillColor(kBlue);
        h_lumi_x->Draw();

        c1->cd(5);
        vector<double>& lumi_y = volume_hit_y["Lumi"];
        double y_min = *min_element(lumi_y.begin(), lumi_y.end());
        double y_max = *max_element(lumi_y.begin(), lumi_y.end());
        TH1F* h_lumi_y = new TH1F("h_lumi_y", "Lumi Y Distribution;Y (mm);Hits", 100, y_min-10, y_max+10);
        for (double y : lumi_y) h_lumi_y->Fill(y);
        h_lumi_y->SetFillColor(kBlue);
        h_lumi_y->Draw();

        c1->cd(6);
        vector<double>& lumi_z = volume_hit_z["Lumi"];
        double z_min = *min_element(lumi_z.begin(), lumi_z.end());
        double z_max = *max_element(lumi_z.begin(), lumi_z.end());
        TH1F* h_lumi_z = new TH1F("h_lumi_z", "Lumi Z Distribution;Z (mm);Hits", 100, z_min-10, z_max+10);
        for (double z : lumi_z) h_lumi_z->Fill(z);
        h_lumi_z->SetFillColor(kBlue);
        h_lumi_z->Draw();
    }

    c1->SaveAs("result_tree4/spatial_distributions.png");

    // 3. 2D Spatial Maps
    c1->Clear();
    c1->Divide(2, 2);

    // Target X-Y map
    if (volume_hit_x.find("Target") != volume_hit_x.end()) {
        c1->cd(1);
        vector<double>& target_x = volume_hit_x["Target"];
        vector<double>& target_y = volume_hit_y["Target"];
        TH2F* h_target_xy = new TH2F("h_target_xy", "Target Hit Map;X (mm);Y (mm)", 50, -30, 30, 50, -30, 30);
        for (int i = 0; i < target_x.size(); i++) {
            h_target_xy->Fill(target_x[i], target_y[i]);
        }
        h_target_xy->Draw("COLZ");

        // Target X-Z map
        c1->cd(2);
        vector<double>& target_z = volume_hit_z["Target"];
        TH2F* h_target_xz = new TH2F("h_target_xz", "Target Hit Profile;X (mm);Z (mm)", 50, -30, 30, 50, -100, 100);
        for (int i = 0; i < target_x.size(); i++) {
            h_target_xz->Fill(target_x[i], target_z[i]);
        }
        h_target_xz->Draw("COLZ");
    }

    // Lumi X-Y map
    if (volume_hit_x.find("Lumi") != volume_hit_x.end()) {
        c1->cd(3);
        vector<double>& lumi_x = volume_hit_x["Lumi"];
        vector<double>& lumi_y = volume_hit_y["Lumi"];
        TH2F* h_lumi_xy = new TH2F("h_lumi_xy", "Lumi Hit Map;X (mm);Y (mm)", 50, -150, 150, 50, -150, 150);
        for (int i = 0; i < lumi_x.size(); i++) {
            h_lumi_xy->Fill(lumi_x[i], lumi_y[i]);
        }
        h_lumi_xy->Draw("COLZ");

        // Lumi X-Z map
        c1->cd(4);
        vector<double>& lumi_z = volume_hit_z["Lumi"];
        TH2F* h_lumi_xz = new TH2F("h_lumi_xz", "Lumi Hit Profile;X (mm);Z (mm)", 50, -150, 150, 50, 0, 800);
        for (int i = 0; i < lumi_x.size(); i++) {
            h_lumi_xz->Fill(lumi_x[i], lumi_z[i]);
        }
        h_lumi_xz->Draw("COLZ");
    }

    c1->SaveAs("result_tree4/spatial_maps_2d.png");

    // 4. Energy vs Position Correlations
    c1->Clear();
    c1->Divide(2, 1);

    if (volume_edep_list.find("Target") != volume_edep_list.end()) {
        c1->cd(1);
        vector<double>& target_edep = volume_edep_list["Target"];
        vector<double>& target_z = volume_hit_z["Target"];
        TH2F* h_target_edep_z = new TH2F("h_target_edep_z", "Target: Energy vs Z;Z (mm);Energy (MeV)",
                                         50, -100, 100, 50, 0, 10);
        for (int i = 0; i < target_edep.size(); i++) {
            h_target_edep_z->Fill(target_z[i], target_edep[i]);
        }
        h_target_edep_z->Draw("COLZ");
    }

    if (volume_edep_list.find("Lumi") != volume_edep_list.end()) {
        c1->cd(2);
        vector<double>& lumi_edep = volume_edep_list["Lumi"];
        vector<double>& lumi_z = volume_hit_z["Lumi"];
        TH2F* h_lumi_edep_z = new TH2F("h_lumi_edep_z", "Lumi: Energy vs Z;Z (mm);Energy (MeV)",
                                       50, 0, 800, 50, 0, 10);
        for (int i = 0; i < lumi_edep.size(); i++) {
            h_lumi_edep_z->Fill(lumi_z[i], lumi_edep[i]);
        }
        h_lumi_edep_z->Draw("COLZ");
    }

    c1->SaveAs("result_tree4/energy_vs_position.png");

    // Final summary calculations
    summary << "\n=== FINAL ANALYSIS SUMMARY ===" << endl;
    summary << "Total energy in all volumes: " << total_energy_all_volumes << " MeV" << endl;
    summary << "Total hits in all volumes: " << total_hits_all_volumes << endl;
    summary << "Average energy per hit (global): " << total_energy_all_volumes/total_hits_all_volumes << " MeV" << endl;

    // Volume ratios
    if (volume_total_edep.find("Target") != volume_total_edep.end() &&
        volume_total_edep.find("Lumi") != volume_total_edep.end()) {
        double target_energy = volume_total_edep["Target"];
        double lumi_energy = volume_total_edep["Lumi"];
        summary << "\nTARGET vs LUMI COMPARISON:" << endl;
        summary << "Energy ratio (Lumi/Target): " << (target_energy > 0 ? lumi_energy/target_energy : 0) << endl;
        summary << "Hit ratio (Lumi/Target): " << (double)volume_hit_count["Lumi"]/volume_hit_count["Target"] << endl;
    }

    summary.close();

    cout << "\n============================================================" << endl;
    cout << "VOLUME-SPECIFIC ANALYSIS COMPLETE!" << endl;
    cout << "============================================================" << endl;
    cout << "Results saved in result_tree4/ directory:" << endl;
    cout << "  • Energy distribution plots" << endl;
    cout << "  • Spatial distribution analysis" << endl;
    cout << "  • 2D spatial maps" << endl;
    cout << "  • Energy vs position correlations" << endl;
    cout << "  • Detailed analysis summary" << endl;
    cout << "============================================================" << endl;

    file->Close();
    delete c1;
}

// Allow standalone execution
#ifndef __CLING__
int main() {
    AnaTree4();
    return 0;
}
#endif
