/*
 * AnaTreePrimary.cc - True Primary Particle Analysis
 *
 * Analyzes treePrimary from tree.root containing TRUE primary particles (120 GeV protons)
 * Focus: Beam characteristics, primary-to-secondary correlations, luminosity normalization
 *
 * Usage: root -l AnaTreePrimary.cc
 */

#include <iostream>
#include <map>
#include <set>
#include <vector>
#include <string>
#include <iomanip>
#include <fstream>
#include <algorithm>

void AnaTreePrimary() {

    cout << "============================================================" << endl;
    cout << "         TRUE PRIMARY PARTICLE ANALYSIS                    " << endl;
    cout << "============================================================" << endl;

    // Open ROOT file
    TFile* file = new TFile("tree.root", "READ");
    if (!file || !file->IsOpen()) {
        cout << "Error: Cannot open tree.root file!" << endl;
        return;
    }

    // Get treePrimary containing true primary particles
    TTree* treePrimary = (TTree*)file->Get("treePrimary");
    if (!treePrimary) {
        cout << "Warning: treePrimary not found in file!" << endl;
        cout << "This means you're using an older version of the simulation." << endl;
        cout << "The 'tree' contains SECONDARY particles, not true primaries!" << endl;
        file->Close();
        return;
    }

    Long64_t totalEntries = treePrimary->GetEntries();
    cout << "Total TRUE primary particles: " << totalEntries << endl;

    // Limit entries to prevent memory exhaustion on large datasets
    Long64_t maxEntries = 10000000;  // Process max 10 million entries
    Long64_t entries = std::min(totalEntries, maxEntries);

    if (entries < totalEntries) {
        cout << "NOTE: Processing only " << entries << " / " << totalEntries
             << " entries (" << 100.0 * entries / totalEntries << "%) to prevent memory issues" << endl;
    }

    if (entries == 0) {
        cout << "No primary particles recorded. Check simulation setup." << endl;
        file->Close();
        return;
    }

    // Create output directory
    gSystem->mkdir("result_primary", true);

    // Setup branch addresses for treePrimary
    Int_t primary_pdg, primary_event_id;
    Double_t primary_energy, primary_px, primary_py, primary_pz;

    treePrimary->SetBranchAddress("primary_pdg", &primary_pdg);
    treePrimary->SetBranchAddress("primary_energy", &primary_energy);
    treePrimary->SetBranchAddress("primary_event_id", &primary_event_id);
    treePrimary->SetBranchAddress("primary_px", &primary_px);
    treePrimary->SetBranchAddress("primary_py", &primary_py);
    treePrimary->SetBranchAddress("primary_pz", &primary_pz);

    // Analysis containers
    map<int, int> pdg_count;
    vector<double> energies, momenta_x, momenta_y, momenta_z;
    vector<double> total_momenta, angles_x, angles_y;
    vector<int> event_ids;

    // Per-event beam intensity.  treePrimary holds one row per primary, so
    // counting rows per event_id gives protons-on-target for that RF bucket.
    // This is the denominator for everything below: one "event" is one RF
    // bucket of ~9830 protons, not one proton, so a raw per-event count is not
    // a physically meaningful quantity on its own.
    map<int, long> pot_per_event;

    // tree4 hit information, kept separate by volume.
    map<int, double>   target_edep_event;    // [event] edep in target (MeV)
    map<int, double>   lumi_edep_event;      // [event] edep in lumi monitor (MeV)
    map<int, long>     target_hits_event;    // [event] target steps recorded
    map<int, long>     lumi_hits_event;      // [event] lumi steps recorded
    map<int, set<int>> lumi_species_event;   // [event] distinct species at lumi
    map<int, long>     lumi_hits_pmt;        // [pmt_id] lumi hits

    cout << "Processing " << entries << " primary particles..." << endl;

    // Process primary particles
    for (Long64_t i = 0; i < entries; i++) {
        treePrimary->GetEntry(i);

        pdg_count[primary_pdg]++;
        pot_per_event[primary_event_id]++;
        energies.push_back(primary_energy);
        momenta_x.push_back(primary_px);
        momenta_y.push_back(primary_py);
        momenta_z.push_back(primary_pz);
        event_ids.push_back(primary_event_id);

        // Calculate derived quantities
        double total_p = sqrt(primary_px*primary_px + primary_py*primary_py + primary_pz*primary_pz);
        total_momenta.push_back(total_p);

        // Angular analysis (relative to beam direction, assumed to be -z)
        double angle_x = atan2(primary_px, abs(primary_pz));
        double angle_y = atan2(primary_py, abs(primary_pz));
        angles_x.push_back(angle_x * 1000); // Convert to mrad
        angles_y.push_back(angle_y * 1000); // Convert to mrad

        if ((i + 1) % 500000 == 0) {
            cout << "Processed " << (i + 1) << " / " << entries << " primaries ("
                 << 100.0 * (i + 1) / entries << "%)" << endl;
        }
    }

    // Load tree4 hits, split by volume.
    //
    // Three things this deliberately does not do, because the previous version
    // did and the results were unphysical:
    //
    //   * it filters on volume_id.  tree4 now carries target rows as well as
    //     lumi rows (438316 vs 16 in a 10-bucket run), so an unfiltered loop
    //     reports target statistics under a luminosity label.
    //
    //   * it sums edep, not hit_ke.  tree4 has one row per energy-depositing
    //     STEP, and hit_ke is the track kinetic energy at that step, so a
    //     120 GeV proton contributes ~120 GeV on each of its ~5 steps.  Summing
    //     hit_ke produced a "secondary energy" of ~2.5e6 GeV per event, above
    //     the 1.18e6 GeV of beam energy actually entering the bucket.  Energy
    //     deposit is additive and bounded; kinetic energy at a step is not.
    //
    //   * it does not treat a set of particle_id as a multiplicity.  particle_id
    //     is the PDG code, so that counts distinct species (~10-20 of them),
    //     not particles.  tree4 carries no track id, so a true per-particle
    //     multiplicity cannot be reconstructed from it at all.
    long total_target_rows = 0, total_lumi_rows = 0;
    TTree* tree4 = (TTree*)file->Get("tree4");
    if (tree4) {
        cout << "Loading volume hits (target and lumi kept separate)..." << endl;

        Int_t vol_event_id, vol_particle_id, vol_volume_id, vol_pmt_id;
        Double_t vol_edep, vol_hit_ke;
        tree4->SetBranchAddress("event_id", &vol_event_id);
        tree4->SetBranchAddress("particle_id", &vol_particle_id);
        tree4->SetBranchAddress("volume_id", &vol_volume_id);
        tree4->SetBranchAddress("pmt_id", &vol_pmt_id);
        tree4->SetBranchAddress("edep", &vol_edep);
        tree4->SetBranchAddress("hit_ke", &vol_hit_ke);

        Long64_t vol_entries = tree4->GetEntries();
        cout << "Processing " << vol_entries << " volume hits..." << endl;

        for (Long64_t i = 0; i < vol_entries; i++) {
            tree4->GetEntry(i);

            if (vol_volume_id == 0) {          // Target
                target_edep_event[vol_event_id] += vol_edep;
                target_hits_event[vol_event_id]++;
                total_target_rows++;
            } else if (vol_volume_id == 1) {   // Luminosity monitor
                lumi_edep_event[vol_event_id] += vol_edep;
                lumi_hits_event[vol_event_id]++;
                lumi_species_event[vol_event_id].insert(vol_particle_id);
                lumi_hits_pmt[vol_pmt_id]++;
                total_lumi_rows++;
            }
        }

        cout << "  target rows: " << total_target_rows
             << "   lumi rows: " << total_lumi_rows << endl;
    } else {
        cout << "Warning: tree4 not found - volume analysis skipped" << endl;
    }

    // Create analysis summary
    ofstream summary("result_primary/primary_analysis_summary.txt");
    summary << "=== TRUE PRIMARY PARTICLE ANALYSIS ===" << endl;
    summary << "Total primary particles in file: " << totalEntries << endl;
    summary << "Entries analyzed: " << entries;
    if (entries < totalEntries) {
        summary << " (" << 100.0 * entries / totalEntries << "% sample)";
    }
    summary << endl;
    summary << "Analysis date: " << __DATE__ << " " << __TIME__ << endl << endl;

    // Setup plotting
    // No stats box.  It is drawn over the top-right of the plot, which is
    // where the data usually is, and every number it shows (entries, mean, RMS)
    // is already written to primary_analysis_summary.txt with more precision.
    gStyle->SetOptStat(0);
    TCanvas* c1 = new TCanvas("c1", "Primary Analysis", 1400, 1000);

    cout << "\n=== PRIMARY BEAM CHARACTERISTICS ===" << endl;
    summary << "=== PRIMARY BEAM CHARACTERISTICS ===" << endl;

    // Calculate beam statistics
    double mean_energy = 0, rms_energy = 0;
    for (double e : energies) mean_energy += e;
    mean_energy /= energies.size();

    for (double e : energies) rms_energy += (e - mean_energy) * (e - mean_energy);
    // guard the n=1 case, which otherwise divides by zero and prints nan
    rms_energy = (energies.size() > 1) ? sqrt(rms_energy / (energies.size() - 1)) : 0.0;

    double mean_px = 0, mean_py = 0, mean_pz = 0;
    for (int i = 0; i < momenta_x.size(); i++) {
        mean_px += momenta_x[i];
        mean_py += momenta_y[i];
        mean_pz += momenta_z[i];
    }
    mean_px /= momenta_x.size();
    mean_py /= momenta_y.size();
    mean_pz /= momenta_z.size();

    cout << "Beam Energy: " << mean_energy << " ± " << rms_energy << " GeV" << endl;
    cout << "Mean Momentum: (" << mean_px << ", " << mean_py << ", " << mean_pz << ") GeV/c" << endl;

    summary << "Mean Energy: " << mean_energy << " ± " << rms_energy << " GeV" << endl;
    summary << "Mean Momentum: (" << mean_px << ", " << mean_py << ", " << mean_pz << ") GeV/c" << endl;

    // PDG analysis
    cout << "Primary particle types:" << endl;
    summary << "Primary particle types:" << endl;
    for (auto& p : pdg_count) {
        string particle_name = "unknown";
        if (p.first == 2212) particle_name = "proton";
        else if (p.first == 2112) particle_name = "neutron";
        else if (p.first == 11) particle_name = "electron";
        else if (p.first == -11) particle_name = "positron";
        else if (p.first == 22) particle_name = "gamma";

        cout << "  PDG " << p.first << " (" << particle_name << "): " << p.second << " particles ("
             << 100.0 * p.second / entries << "%)" << endl;
        summary << "  PDG " << p.first << " (" << particle_name << "): " << p.second
                << " (" << 100.0 * p.second / entries << "%)" << endl;
    }

    // ================================
    // DETAILED PLOTTING SECTION
    // ================================

    cout << "\nCreating detailed plots..." << endl;

    // 1. Energy and Momentum Distributions
    c1->Clear();
    c1->Divide(2, 2);

    // Energy distribution
    c1->cd(1);
    double e_min = *min_element(energies.begin(), energies.end());
    double e_max = *max_element(energies.begin(), energies.end());
    TH1F* h_energy = new TH1F("h_energy", "Primary Energy Distribution;Energy (GeV);Count",
                              100, e_min - 1, e_max + 1);
    for (double e : energies) h_energy->Fill(e);
    h_energy->SetFillColor(kBlue);
    h_energy->SetFillStyle(3144);
    h_energy->Draw();

    // Total momentum distribution
    c1->cd(2);
    double p_min = *min_element(total_momenta.begin(), total_momenta.end());
    double p_max = *max_element(total_momenta.begin(), total_momenta.end());
    TH1F* h_momentum = new TH1F("h_momentum", "Primary Total Momentum;Momentum (GeV/c);Count",
                                100, p_min - 1, p_max + 1);
    for (double p : total_momenta) h_momentum->Fill(p);
    h_momentum->SetFillColor(kRed);
    h_momentum->SetFillStyle(3145);
    h_momentum->Draw();

    // Pz distribution (beam direction)
    c1->cd(3);
    double pz_min = *min_element(momenta_z.begin(), momenta_z.end());
    double pz_max = *max_element(momenta_z.begin(), momenta_z.end());
    TH1F* h_pz = new TH1F("h_pz", "Primary Pz Distribution;Pz (GeV/c);Count",
                          100, pz_min - 1, pz_max + 1);
    for (double pz : momenta_z) h_pz->Fill(pz);
    h_pz->SetFillColor(kGreen);
    h_pz->SetFillStyle(3146);
    h_pz->Draw();

    // Event ID distribution (check for event gaps)
    c1->cd(4);
    int event_min = *min_element(event_ids.begin(), event_ids.end());
    int event_max = *max_element(event_ids.begin(), event_ids.end());
    TH1F* h_events = new TH1F("h_events", "Event ID Distribution;Event ID;Count",
                             100, event_min, event_max + 1);
    for (int eid : event_ids) h_events->Fill(eid);
    h_events->SetFillColor(kMagenta);
    h_events->SetFillStyle(3147);
    h_events->Draw();

    c1->SaveAs("result_primary/primary_distributions.png");

    // 2. Beam Profile Analysis
    c1->Clear();
    c1->Divide(2, 2);

    // Transverse momentum components
    c1->cd(1);
    double px_max = max(abs(*min_element(momenta_x.begin(), momenta_x.end())),
                       abs(*max_element(momenta_x.begin(), momenta_x.end())));
    TH1F* h_px = new TH1F("h_px", "Primary Px Distribution;Px (GeV/c);Count",
                          100, -px_max - 0.1, px_max + 0.1);
    for (double px : momenta_x) h_px->Fill(px);
    h_px->SetFillColor(kCyan);
    h_px->Draw();

    c1->cd(2);
    double py_max = max(abs(*min_element(momenta_y.begin(), momenta_y.end())),
                       abs(*max_element(momenta_y.begin(), momenta_y.end())));
    TH1F* h_py = new TH1F("h_py", "Primary Py Distribution;Py (GeV/c);Count",
                          100, -py_max - 0.1, py_max + 0.1);
    for (double py : momenta_y) h_py->Fill(py);
    h_py->SetFillColor(kOrange);
    h_py->Draw();

    // Angular distributions
    c1->cd(3);
    double ax_max = max(abs(*min_element(angles_x.begin(), angles_x.end())),
                       abs(*max_element(angles_x.begin(), angles_x.end())));
    TH1F* h_angle_x = new TH1F("h_angle_x", "Beam Angle X;Angle X (mrad);Count",
                               100, -ax_max - 1, ax_max + 1);
    for (double ax : angles_x) h_angle_x->Fill(ax);
    h_angle_x->SetFillColor(kViolet);
    h_angle_x->Draw();

    c1->cd(4);
    double ay_max = max(abs(*min_element(angles_y.begin(), angles_y.end())),
                       abs(*max_element(angles_y.begin(), angles_y.end())));
    TH1F* h_angle_y = new TH1F("h_angle_y", "Beam Angle Y;Angle Y (mrad);Count",
                               100, -ay_max - 1, ay_max + 1);
    for (double ay : angles_y) h_angle_y->Fill(ay);
    h_angle_y->SetFillColor(kTeal);
    h_angle_y->Draw();

    c1->SaveAs("result_primary/beam_profile.png");

    // 3. 2D Momentum and Angular Correlations
    c1->Clear();
    c1->Divide(2, 2);

    // Px vs Py
    c1->cd(1);
    TH2F* h_px_py = new TH2F("h_px_py", "Px vs Py;Px (GeV/c);Py (GeV/c)",
                            50, -px_max - 0.1, px_max + 0.1, 50, -py_max - 0.1, py_max + 0.1);
    for (int i = 0; i < momenta_x.size(); i++) {
        h_px_py->Fill(momenta_x[i], momenta_y[i]);
    }
    h_px_py->Draw("COLZ");

    // Energy vs Pz
    c1->cd(2);
    TH2F* h_e_pz = new TH2F("h_e_pz", "Energy vs Pz;Pz (GeV/c);Energy (GeV)",
                           50, pz_min - 1, pz_max + 1, 50, e_min - 1, e_max + 1);
    for (int i = 0; i < energies.size(); i++) {
        h_e_pz->Fill(momenta_z[i], energies[i]);
    }
    h_e_pz->Draw("COLZ");

    // Angular correlation
    c1->cd(3);
    TH2F* h_angle_xy = new TH2F("h_angle_xy", "Beam Angles;Angle X (mrad);Angle Y (mrad)",
                               50, -ax_max - 1, ax_max + 1, 50, -ay_max - 1, ay_max + 1);
    for (int i = 0; i < angles_x.size(); i++) {
        h_angle_xy->Fill(angles_x[i], angles_y[i]);
    }
    h_angle_xy->Draw("COLZ");

    // Event vs Energy (check for systematic trends)
    c1->cd(4);
    TH2F* h_event_energy = new TH2F("h_event_energy", "Energy vs Event;Event ID;Energy (GeV)",
                                   50, event_min, event_max + 1, 50, e_min - 1, e_max + 1);
    for (int i = 0; i < event_ids.size(); i++) {
        h_event_energy->Fill(event_ids[i], energies[i]);
    }
    h_event_energy->Draw("COLZ");

    c1->SaveAs("result_primary/correlations_2d.png");

    // 4. Beam intensity and detector response, normalised per POT
    //
    // One event is one RF bucket of ~9830 protons, so a per-event count says
    // more about how many protons happened to be in the bucket than about the
    // physics.  Everything here is either the bucket population itself or a
    // rate per proton.
    if (!pot_per_event.empty()) {
        cout << "Analyzing beam intensity and detector response..." << endl;

        c1->Clear();
        c1->Divide(2, 2);

        // --- protons on target per RF bucket ---------------------------------
        c1->cd(1);
        vector<long> pots;
        for (auto& p : pot_per_event) pots.push_back(p.second);
        long pot_lo = *min_element(pots.begin(), pots.end());
        long pot_hi = *max_element(pots.begin(), pots.end());
        double pot_pad = max(10.0, 0.05 * (pot_hi - pot_lo + 1));

        TH1F* h_pot = new TH1F("h_pot",
            Form("Protons per RF bucket (%zu buckets);POT / bucket;Buckets", pots.size()),
            50, pot_lo - pot_pad, pot_hi + pot_pad);
        for (long n : pots) h_pot->Fill(n);
        h_pot->SetFillColor(kAzure - 9);
        h_pot->Draw();

        double mean_pot = 0;
        for (long n : pots) mean_pot += n;
        mean_pot /= pots.size();

        // --- target energy deposit per proton --------------------------------
        c1->cd(2);
        vector<double> tgt_per_pot;
        for (auto& p : target_edep_event) {
            long pot = pot_per_event.count(p.first) ? pot_per_event[p.first] : 0;
            if (pot > 0) tgt_per_pot.push_back(p.second / pot);   // MeV per proton
        }
        double mean_tgt_pot = 0;
        if (!tgt_per_pot.empty()) {
            double lo = *min_element(tgt_per_pot.begin(), tgt_per_pot.end());
            double hi = *max_element(tgt_per_pot.begin(), tgt_per_pot.end());
            double pad = max(1e-3, 0.05 * (hi - lo));
            TH1F* h_tgt = new TH1F("h_tgt_per_pot",
                "Target energy deposit per proton;E_{dep} / POT (MeV);Buckets",
                50, lo - pad, hi + pad);
            for (double v : tgt_per_pot) h_tgt->Fill(v);
            h_tgt->SetFillColor(kOrange - 3);
            h_tgt->Draw();
            for (double v : tgt_per_pot) mean_tgt_pot += v;
            mean_tgt_pot /= tgt_per_pot.size();
        }

        // --- luminosity monitor hits per bucket ------------------------------
        c1->cd(3);
        long lumi_hi = 0, total_lumi_hits = 0;
        for (auto& p : lumi_hits_event) {
            lumi_hi = max(lumi_hi, p.second);
            total_lumi_hits += p.second;
        }
        if (lumi_hi > 0) {
            TH1F* h_lumi = new TH1F("h_lumi_hits",
                "Luminosity monitor hits per RF bucket;N_{hits} / bucket;Buckets",
                (int)lumi_hi + 2, -0.5, lumi_hi + 1.5);
            // buckets with no lumi hit are real data points, so fill them too
            for (auto& p : pot_per_event) {
                long n = lumi_hits_event.count(p.first) ? lumi_hits_event[p.first] : 0;
                h_lumi->Fill(n);
            }
            h_lumi->SetFillColor(kTeal - 7);
            h_lumi->Draw();
        }

        // --- beam intensity vs monitor response ------------------------------
        // The physically interesting correlation: more protons in the bucket
        // should mean proportionally more hits in the monitor.  This is the
        // luminosity calibration in its rawest form.  Indexed by event_id on
        // both axes, so the two quantities describe the same bucket -- the
        // previous version indexed a per-event array with a per-proton index.
        c1->cd(4);
        if (lumi_hi > 0) {
            TH2F* h_pot_lumi = new TH2F("h_pot_vs_lumi",
                "Monitor response vs beam intensity;POT / bucket;N_{hits} / bucket",
                40, pot_lo - pot_pad, pot_hi + pot_pad,
                (int)lumi_hi + 2, -0.5, lumi_hi + 1.5);
            for (auto& p : pot_per_event) {
                long n = lumi_hits_event.count(p.first) ? lumi_hits_event[p.first] : 0;
                h_pot_lumi->Fill(p.second, n);
            }
            h_pot_lumi->Draw("COLZ");
        }

        c1->SaveAs("result_primary/beam_intensity_and_response.png");

        // --- numbers to the summary ------------------------------------------
        long total_pot = 0;
        for (long n : pots) total_pot += n;

        summary << "\n=== BEAM INTENSITY AND DETECTOR RESPONSE ===" << endl;
        summary << "RF buckets analysed:        " << pots.size() << endl;
        summary << "Total POT:                  " << total_pot << endl;
        summary << "Mean POT per bucket:        " << mean_pot << endl;
        summary << "Target rows in tree4:       " << total_target_rows << endl;
        summary << "Lumi rows in tree4:         " << total_lumi_rows << endl;
        if (!tgt_per_pot.empty())
            summary << "Target edep per POT:        " << mean_tgt_pot << " MeV" << endl;
        if (total_pot > 0) {
            summary << "Lumi hits per POT:          "
                    << (double)total_lumi_hits / total_pot << endl;
            if (total_lumi_hits > 0)
                summary << "  (i.e. 1 hit per "
                        << (double)total_pot / total_lumi_hits << " protons)" << endl;
        }
        if (!lumi_hits_pmt.empty()) {
            summary << "Lumi hits by PMT:" << endl;
            for (auto& p : lumi_hits_pmt)
                summary << "  PMT " << p.first << ": " << p.second << endl;
        }
    }

    // Final summary statistics
    summary << "\n=== BEAM QUALITY ANALYSIS ===" << endl;
    summary << "Energy spread (RMS/Mean): " << 100.0 * rms_energy / mean_energy << "%" << endl;

    double rms_px = 0, rms_py = 0;
    for (double px : momenta_x) rms_px += px * px;
    for (double py : momenta_y) rms_py += py * py;
    rms_px = sqrt(rms_px / momenta_x.size());
    rms_py = sqrt(rms_py / momenta_y.size());

    summary << "Transverse momentum spread: Px_RMS = " << rms_px << " GeV/c, Py_RMS = " << rms_py << " GeV/c" << endl;
    if (rms_px == 0.0 && rms_py == 0.0) {
        summary << "Beam divergence: NOT AVAILABLE" << endl;
        summary << "  HistoManager::RecordPrimaryParticle writes primary_px = primary_py = 0" << endl;
        summary << "  rather than the generated momentum, so the 0.1 mrad divergence" << endl;
        summary << "  sampled in PrimaryGeneratorAction never reaches the file.  The px, py" << endl;
        summary << "  and beam-angle plots are therefore delta functions at zero." << endl;
    } else {
        summary << "Beam divergence: " << sqrt(rms_px*rms_px + rms_py*rms_py) / abs(mean_pz) * 1000 << " mrad" << endl;
    }

    if (!target_edep_event.empty()) {
        // Fraction of beam energy deposited in the target.  Both terms are per
        // bucket, so they are comparable.  The previous version divided a
        // per-bucket energy by a per-proton energy and reported the result as a
        // percentage, which came out in the millions.
        double total_tgt_edep_gev = 0;
        for (auto& p : target_edep_event) total_tgt_edep_gev += p.second / 1000.0;

        long total_pot_all = 0;
        for (auto& p : pot_per_event) total_pot_all += p.second;
        double total_beam_gev = total_pot_all * mean_energy;

        summary << "\n=== ENERGY BALANCE ===" << endl;
        summary << "Total beam energy in:       " << total_beam_gev << " GeV" << endl;
        summary << "Deposited in target:        " << total_tgt_edep_gev << " GeV" << endl;
        if (total_beam_gev > 0)
            summary << "Fraction deposited:         "
                    << 100.0 * total_tgt_edep_gev / total_beam_gev << "%" << endl;
    }

    summary.close();

    cout << "\n============================================================" << endl;
    cout << "PRIMARY PARTICLE ANALYSIS COMPLETE!" << endl;
    cout << "============================================================" << endl;
    cout << "Results saved in result_primary/ directory:" << endl;
    cout << "  • Primary particle distributions" << endl;
    cout << "  • Beam profile analysis" << endl;
    cout << "  • 2D correlation plots" << endl;
    cout << "  • Primary-secondary correlations" << endl;
    cout << "  • Detailed beam quality report" << endl;
    cout << "============================================================" << endl;

    file->Close();
    delete c1;
}

// Allow standalone execution
#ifndef __CLING__
int main() {
    AnaTreePrimary();
    return 0;
}
#endif
