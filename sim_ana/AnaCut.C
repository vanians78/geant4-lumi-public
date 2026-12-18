/*
 * AnaCut.C - apply one discriminator threshold to lumi.root and print the rates.
 *
 * A "count" is one RF bucket in which a counter collected more than the
 * threshold energy, which is what the discriminator-plus-scaler chain does:
 * the PMT integrates the light from the bunch, the discriminator fires if the
 * pulse clears its level, the scaler counts the logic pulse once.
 *
 * Usage:  root -l -b -q 'AnaCut.C(2.0)'        threshold in MeV per bucket
 *         root -l -b -q 'AnaCut.C(2.0,"lumi.root")'
 */
void AnaCut(double thr = 2.0, const char* fname = "lumi.root")
{
    TFile* f = TFile::Open(fname, "READ");
    if (!f || f->IsZombie()) { printf("cannot open %s\n", fname); return; }
    TTree* t = (TTree*)f->Get("lumi");
    if (!t) { printf("no 'lumi' tree in %s\n", fname); return; }

    // Protons on target, summed from the per-bucket counts.
    int n = 0;
    t->SetBranchAddress("n_proton", &n);
    double pot = 0.0;
    const Long64_t nb = t->GetEntries();
    for (Long64_t i = 0; i < nb; ++i) { t->GetEntry(i); pot += n; }
    t->ResetBranchAddresses();

    // Clustering: hits arrive in showers, so counts are not independent and
    // the error is sqrt(fano/N) rather than 1/sqrt(N).
    TH1D hh("hh", "", 200, -0.5, 199.5);
    t->Draw("nhit[0]+nhit[1]+nhit[2]+nhit[3]>>hh", "", "goff");
    const double fano = (hh.GetMean() > 0) ? hh.GetRMS()*hh.GetRMS()/hh.GetMean() : 1.0;

    printf("\nthreshold %.3f MeV per bucket    %lld buckets    %.4g POT\n",
           thr, nb, pot);
    printf("clustering factor %.1f (errors are sqrt(fano/N), not 1/sqrt(N))\n\n", fano);
    printf("%-10s %10s %14s %12s %12s\n",
           "counter", "counts", "rate /POT", "error", "per bucket");

    const char* nm[4] = { "B1", "B2", "B3", "B4" };
    for (int p = 0; p < 4; ++p) {
        const Long64_t c = t->GetEntries(Form("edep[%d]>%.6g", p, thr));
        const double r = c / pot;
        const double e = (c > 0) ? r * sqrt(fano / double(c)) : 0.0;
        printf("%-10s %10lld %14.4e %12.2e %12.4f\n", nm[p], c, r, e, double(c)/nb);
    }

    const TString all  = Form("edep[0]>%.6g && edep[1]>%.6g && edep[2]>%.6g && edep[3]>%.6g",
                              thr, thr, thr, thr);
    const TString p14  = Form("edep[0]>%.6g && edep[3]>%.6g", thr, thr);
    const Long64_t c4  = t->GetEntries(all);
    const Long64_t c14 = t->GetEntries(p14);
    printf("%-10s %10lld %14.4e %12.2e %12.4f\n", "4-fold", c4, c4/pot,
           c4 > 0 ? (c4/pot)*sqrt(fano/double(c4)) : 0.0, double(c4)/nb);
    printf("%-10s %10lld %14.4e %12.2e %12.4f\n", "B1.B4", c14, c14/pot,
           c14 > 0 ? (c14/pot)*sqrt(fano/double(c14)) : 0.0, double(c14)/nb);

    // B4 per proton is what B4/G2SEM measures, so this is the number to
    // compare against the experiment.  The spill scaling cancels in a ratio.
    const Long64_t cB4 = t->GetEntries(Form("edep[3]>%.6g", thr));
    printf("\nB4 per proton (compare with measured B4/G2SEM): %.4e\n\n", cB4/pot);
}
