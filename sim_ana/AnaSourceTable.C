// AnaSourceTable.C - the source census as a TABLE, in absolute units as well
// as fractions, so configs can be compared against each other and not only
// within themselves.
//
//   root -l -b -q 'sim_ana/AnaSourceTable.C'
//   root -l -b -q 'sim_ana/AnaSourceTable.C("sim_root/2026-11-06", 2, 0.30)'
//
// Run from the repository root.  Arguments: run group, counter (1-4, default
// B3), offline threshold in MeV for the COUNTS column.
//
// WHY ABSOLUTE UNITS.  The stack plots normalise every counter to itself, so
// "85% from the cup filling" in NH3 and "55% from the cup filling" in no_cell
// are fractions of totals that differ by a factor of three.  A fraction alone
// cannot answer "how much more signal does ammonia give than helium", which
// is the question the subtraction ladder actually asks.  This table carries
// both: the fraction, and the energy per proton that fraction represents.
//
// WHAT THE NUMBERS ARE.
//   frac   percent of that counter's energy whose chain started in the part
//          -- exactly what the stack plots show
//   keV/Mp counter energy from that part per million protons on target:
//          frac x (total counter energy / POT).  Exact, no threshold, since
//          the census is energy and a discriminator threshold is not.
//   counts counts per million protons at the stated threshold, for the CONFIG
//          as a whole.  Counting is per bucket, so it cannot be split by
//          source the way energy can -- one bucket holds chains from every
//          part at once.  It is here for scale, not for subtraction.

#include "PlotDir.h"
#include "RunInfo.h"
#include "TFile.h"
#include "TTree.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TObjString.h"
#include <vector>
#include <algorithm>

namespace {

struct Part { const char* label; const char* vols; };
const Part kT[] = {
  { "cup filling",            "TargetMidCup" },
  { "KelF cup wall + flange", "TargetCupM,CupFlange" },
  { "cup lid + foil",         "CupLid,CupFoil" },
  { "spare cups",             "TargetTopCup,TargetBotCup" },
  { "LHe bath outside cup",   "NoseLHe" },
  { "ladder + screws",        "SolidLadderBase,SolidLadderSide,ScrewHead,ScrewShank" },
  { "NMR coils",              "NMRcoil1,NMRcoil2,NMRcoil3,NMRcoilT1,NMRcoilT2,"
                              "NMRcoilT3,NMRcoilB1,NMRcoilB2,NMRcoilB3" },
  { "horn",                   "HornLogical" },
  { "nose steel + Al cover",  "Nose,AlCover" },
  { "magnet + shielding",     "StDisc,StCover,IronShield,DiagSupport,RailBase,"
                              "RailSide,ConcreteShield" },
  { "counter assembly",       "Lumi,LumiPad,LumiFoam,LumiShield,LumiDivider,"
                              "LumiPMT,LumiPMTWindow" },
  { "beam / unresolved",      "primary,World,unknown,other" } };
const int kNT = sizeof(kT)/sizeof(kT[0]);

// One run: energy per part for one counter, the counter's total energy, the
// POT, and the counts above threshold.
bool Read(const char* path, int ctr, double thr,
          double part[kNT], double& tot, double& pot, double& counts)
{
  for (int p = 0; p < kNT; ++p) part[p] = 0;
  tot = pot = counts = 0;
  const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
  TFile* f = TFile::Open(path, "READ"); gErrorIgnoreLevel = ke;
  if (!f || f->IsZombie()) { if (f) delete f; return false; }
  TTree* t = (TTree*)f->Get("lumi");
  TNamed* nm = (TNamed*)f->Get("src_volumes");
  if (!t || !nm || !t->GetBranch("edep_anc")) { f->Close(); return false; }

  TObjArray* names = TString(nm->GetTitle()).Tokenize(";");
  const int nSrc = names->GetEntries();
  std::vector<int> map(nSrc, -1);
  for (int i = 0; i < nSrc; ++i) {
    const TString v = ((TObjString*)names->At(i))->GetString();
    for (int p = 0; p < kNT && map[i] < 0; ++p) {
      TObjArray* tk = TString(kT[p].vols).Tokenize(",");
      for (int k = 0; k < tk->GetEntries(); ++k)
        if (((TObjString*)tk->At(k))->GetString() == v) { map[i] = p; break; }
      delete tk;
    }
  }
  delete names;

  std::vector<float> anc(nSrc*4);
  Float_t edep[4]; Int_t np;
  t->SetBranchAddress("edep_anc", anc.data());
  t->SetBranchAddress("edep", edep);
  t->SetBranchAddress("n_proton", &np);
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    pot += np;
    if (edep[ctr] > thr) counts += 1;
    for (int k = 0; k < nSrc; ++k)
      if (map[k] >= 0) part[map[k]] += anc[k*4 + ctr];
  }
  for (int p = 0; p < kNT; ++p) tot += part[p];
  f->Close();
  return pot > 0;
}

} // namespace


void AnaSourceTable(const char* group = "sim_root/2026-11-06",
                    int counter = 3, double thr = 0.30)
{
  const int ctr = std::max(1, std::min(4, counter)) - 1;
  const char* cfg[] = { "nh3", "nd3", "empty_cell_lhe", "no_cell", "empty_cell" };
  const int nc = sizeof(cfg)/sizeof(cfg[0]);
  const char* ppb[] = { "214", "2136", "4273", "6409", "6836", "8973", "13245" };
  const int np = sizeof(ppb)/sizeof(ppb[0]);

  printf("\n  ===== source census, B%d, every config and intensity =====\n", ctr+1);
  printf("  frac   = %% of this counter's energy whose chain started there\n");
  printf("  keV/Mp = counter energy from that part per MILLION protons on target\n");
  printf("  counts = counts per million protons at %.2f MeV, whole config\n", thr);
  printf("  (counts cannot be split by source: one bucket holds every part at once)\n");

  // Read each run ONCE.  The first version looked the intensity up again
  // inside the per-intensity loop, which re-opened every file up to 35 times
  // -- unbearable on the 175 MB p214 runs.
  struct Row { bool ok; double P, part[kNT], tot, pot, counts; };
  std::vector<std::vector<Row> > R(nc, std::vector<Row>(np));
  for (int i = 0; i < nc; ++i)
    for (int j = 0; j < np; ++j) {
      Row& r = R[i][j]; r.ok = false; r.P = 0;
      const TString f = TString::Format("%s/lumi_%s_p%s/lumi.root",
                                        group, cfg[i], ppb[j]);
      if (!Read(f.Data(), ctr, thr, r.part, r.tot, r.pot, r.counts)) continue;
      RunInfo ri = ReadRunInfo(f.Data());
      r.P = ri.ok ? ri.beamPot : 0;
      r.ok = true;
    }

  // --------- totals, one line per run ---------
  printf("\n  --- totals ---\n");
  printf("  %-16s %10s %9s %13s %13s\n",
         "config", "POT/spill", "p/bucket", "keV/Mproton", "counts/Mproton");
  for (int i = 0; i < nc; ++i)
    for (int j = 0; j < np; ++j) {
      const Row& r = R[i][j]; if (!r.ok) continue;
      printf("  %-16s %10.3g %9s %13.4g %13.4g\n", cfg[i], r.P, ppb[j],
             1e3*r.tot/(r.pot/1e6), r.counts/(r.pot/1e6));
    }

  // --------- per-part breakdown, one block per intensity ---------
  for (int j = 0; j < np; ++j) {
    std::vector<int> have;
    for (int i = 0; i < nc; ++i) if (R[i][j].ok) have.push_back(i);
    if (have.empty()) continue;
    printf("\n  --- %s protons/bucket, %.3g POT/spill ---\n",
           ppb[j], R[have[0]][j].P);
    printf("  %-24s", "part");
    for (size_t k = 0; k < have.size(); ++k) printf(" %19s", cfg[have[k]]);
    printf("\n  %-24s", "");
    for (size_t k = 0; k < have.size(); ++k) printf(" %9s %9s", "frac", "keV/Mp");
    printf("\n");
    for (int p = 0; p < kNT; ++p) {
      double mx = 0;
      for (size_t k = 0; k < have.size(); ++k) {
        const Row& r = R[have[k]][j];
        mx = std::max(mx, r.tot > 0 ? 100.0*r.part[p]/r.tot : 0.0);
      }
      if (mx < 0.05) continue;
      printf("  %-24s", kT[p].label);
      for (size_t k = 0; k < have.size(); ++k) {
        const Row& r = R[have[k]][j];
        printf(" %8.2f%% %9.3g", r.tot > 0 ? 100.0*r.part[p]/r.tot : 0.0,
               1e3*r.part[p]/(r.pot/1e6));
      }
      printf("\n");
    }
    printf("  %-24s", "TOTAL");
    for (size_t k = 0; k < have.size(); ++k) {
      const Row& r = R[have[k]][j];
      printf(" %8.2f%% %9.3g", 100.0, 1e3*r.tot/(r.pot/1e6));
    }
    printf("\n");
  }
  printf("\n");
}
