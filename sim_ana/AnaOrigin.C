// AnaOrigin.C -- where the counter energy comes from, three different ways.
//
// lumi.root carries three per-counter censuses of the same energy, each summing
// back to edep[]:
//
//   edep_anc   the volume where the chain that produced the deposit STARTED.
//              This is the old edep_target generalised to every volume.  It
//              answers "what caused this", and it is the number the subtraction
//              ladder should agree with.
//
//   edep_ent   the volume that produced the particle that ENTERED the counter.
//              Delta rays born inside the scintillator are walked back past,
//              so this answers "what crossed the counter" -- the question a
//              telescope is actually built to answer.
//
//   edep_org   the volume where the depositing track itself was BORN.  Mostly
//              the scintillator, because that is where the delta rays carrying
//              the ionisation are made.  Kept because the gap between org and
//              ent is exactly the local-delta-ray fraction, but it is the least
//              useful of the three on its own.
//
// The index -> volume mapping is read from the file (TNamed "src_volumes"), not
// hardcoded here, so adding a volume to the geometry cannot put this macro out
// of step with the data.  Grouping volumes into physical parts happens here, at
// analysis time, so regrouping never costs a re-run.
//
// Usage, from the repository root:
//   root -l -b -q 'sim_ana/AnaOrigin.C'
//   root -l -b -q 'sim_ana/AnaOrigin.C("sim_root/lumi_nd3/lumi.root", 0.10)'

#include "PlotDir.h"
#include "Measured.h"
#include "TFile.h"
#include "TTree.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TCanvas.h"
#include "THStack.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include <vector>
#include <cstring>
#include <map>
#include <algorithm>
#include <utility>

namespace {

// Physical parts, as a list of volume-name prefixes.  First match wins, so the
// order matters: TargetMidCup must be tested before the "Target" catch-alls.
struct Part { const char* label; const char* vols; };

const Part kParts[] = {
  { "sample (NH3/ND3/LHe)", "TargetMidCup" },
  // Not all KelF: the walls and flange are, but the lid is Al6061 and the foil
  // is G4_Al.  The material table splits them; this part is the cell assembly.
  { "cell wall/lid/foil",   "TargetCupM,CupFlange,CupFoil,CupLid" },
  { "spare cups",           "TargetTopCup,TargetBotCup" },
  { "ladder + screws",      "SolidLadderBase,SolidLadderSide,ScrewHead,ScrewShank" },
  { "LHe bath",             "NoseLHe" },
  { "cryostat nose",        "Nose,AlCover" },
  { "NMR coils",            "NMRcoil1,NMRcoil2,NMRcoil3,NMRcoilT1,NMRcoilT2,"
                            "NMRcoilT3,NMRcoilB1,NMRcoilB2,NMRcoilB3" },
  { "magnet (StDisc/Cover)","StDisc,StCover" },
  { "iron shield + support","IronShield,DiagSupport" },
  { "horn / rail / concrete","HornLogical,RailBase,RailSide,ConcreteShield" },
  { "counter assembly",     "Lumi,LumiPad,LumiFoam,LumiShield,LumiDivider,"
                            "LumiPMT,LumiPMTWindow" },
  { "beam proton direct",   "primary" },
  { "world / unresolved",   "World,unknown,other" },
};
const int kNParts = sizeof(kParts)/sizeof(kParts[0]);

// Map each file index onto a part, so unlisted volumes are visible rather than
// quietly folded into something.
void BuildMap(const TObjArray* names, std::vector<int>& part, TString& missing)
{
  const int n = names->GetEntries();
  part.assign(n, -1);
  for (int i = 0; i < n; ++i) {
    const TString v = ((TObjString*)names->At(i))->GetString();
    for (int p = 0; p < kNParts && part[i] < 0; ++p) {
      TObjArray* toks = TString(kParts[p].vols).Tokenize(",");
      for (int k = 0; k < toks->GetEntries(); ++k)
        if (((TObjString*)toks->At(k))->GetString() == v) { part[i] = p; break; }
      delete toks;
    }
    if (part[i] < 0) { missing += " "; missing += v; }
  }
}

// One table of percentages.  Each counter column is normalised to that
// counter's own energy; the last column is normalised to all four together, so
// it is energy-weighted and not the average of the four columns.
void Table(const char* title, const char* what,
           const std::vector<double>& M, const char* const* labels, int nRows)
{
  double colTot[4] = {0,0,0,0}, grand = 0;
  for (int r = 0; r < nRows; ++r)
    for (int c = 0; c < 4; ++c) { colTot[c] += M[r*4+c]; grand += M[r*4+c]; }
  if (grand <= 0) { printf("\n  === %s ===\n  (no energy)\n", title); return; }

  printf("\n  === %s ===\n", title);
  printf("  %s\n", what);
  printf("  %-24s %9s %9s %9s %9s   %8s\n",
         "part", "B1", "B2", "B3", "B4", "all");
  for (int r = 0; r < nRows; ++r) {
    double s = 0; for (int c = 0; c < 4; ++c) s += M[r*4+c];
    if (s <= 0) continue;
    printf("  %-24s", labels[r]);
    for (int c = 0; c < 4; ++c)
      printf(" %9.2f", colTot[c] > 0 ? 100.0*M[r*4+c]/colTot[c] : 0.0);
    printf("   %8.2f\n", 100.0*s/grand);
  }
}

// Group the per-volume census by the material each volume actually held, read
// from the src_materials map written by the run.  Returns false if the file
// has no map, in which case only the per-part tables are available.
bool MaterialTable(TFile* f, const TObjArray* names,
                   const std::vector<double>& M, int nSrc,
                   const char* title, double thr)
{
  TNamed* nm = (TNamed*)f->Get("src_materials");
  if (!nm) return false;
  if ((int)M.size() < nSrc*4) {
    printf("\n  MaterialTable: array is %d long, needs %d -- not drawn\n",
           (int)M.size(), nSrc*4);
    return true;
  }

  // volume -> material, as the run configured it
  std::map<TString, TString> vol2mat;
  TObjArray* pairs = TString(nm->GetTitle()).Tokenize(";");
  for (int i = 0; i < pairs->GetEntries(); ++i) {
    TString kv = ((TObjString*)pairs->At(i))->GetString();
    const Ssiz_t eq = kv.Last('=');
    if (eq == kNPOS) continue;
    vol2mat[TString(kv(0, eq))] = TString(kv(eq + 1, kv.Length() - eq - 1));
  }
  delete pairs;

  // accumulate the census onto materials, keeping the volumes behind each one
  std::map<TString, std::vector<double> > byMat;
  std::map<TString, TString> matVols;
  for (int k = 0; k < nSrc; ++k) {
    double s = 0;
    for (int c = 0; c < 4; ++c) s += M[k*4+c];
    if (s <= 0) continue;
    const TString v = ((TObjString*)names->At(k))->GetString();
    TString mat;
    if (v == "primary")      mat = "(beam proton, no interaction)";
    else if (v == "unknown" || v == "other") mat = "(unresolved volume)";
    else {
      std::map<TString, TString>::const_iterator it = vol2mat.find(v);
      mat = (it != vol2mat.end()) ? it->second : TString("(not in map)");
    }
    if (!byMat.count(mat)) byMat[mat].assign(4, 0.0);
    for (int c = 0; c < 4; ++c) byMat[mat][c] += M[k*4+c];
    if (matVols[mat].Length()) matVols[mat] += ",";
    matVols[mat] += v;
  }

  double colTot[4] = {0,0,0,0}, grand = 0;
  for (std::map<TString, std::vector<double> >::const_iterator it = byMat.begin();
       it != byMat.end(); ++it)
    for (int c = 0; c < 4; ++c) { colTot[c] += it->second[c]; grand += it->second[c]; }
  if (grand <= 0) return true;

  // heaviest contributor first
  std::vector<std::pair<double, TString> > ord;
  for (std::map<TString, std::vector<double> >::const_iterator it = byMat.begin();
       it != byMat.end(); ++it) {
    double s = 0; for (int c = 0; c < 4; ++c) s += it->second[c];
    ord.push_back(std::make_pair(-s, it->first));
  }
  std::sort(ord.begin(), ord.end());

  printf("\n  === %s ===\n", title);
  printf("  percent of each counter's energy, grouped by MATERIAL"
         " (threshold %.2f MeV applies to the fired table only)\n", thr);
  printf("  %-26s %8s %8s %8s %8s %8s   %s\n",
         "material", "B1", "B2", "B3", "B4", "all", "volumes");
  for (size_t i = 0; i < ord.size(); ++i) {
    const TString& mat = ord[i].second;
    const std::vector<double>& v = byMat[mat];
    double s = 0; for (int c = 0; c < 4; ++c) s += v[c];
    printf("  %-26s", mat.Data());
    for (int c = 0; c < 4; ++c)
      printf(" %8.2f", colTot[c] > 0 ? 100.0*v[c]/colTot[c] : 0.0);
    printf(" %8.2f   %s\n", 100.0*s/grand, matVols[mat].Data());
  }
  return true;
}

} // namespace


void AnaOrigin(const char* file = "sim_root/lumi_nh3/lumi.root",
               double thr = 0.10)
{
  TFile* f = TFile::Open(file, "READ");
  if (!f || f->IsZombie()) { printf("cannot open %s\n", file); return; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { printf("no lumi tree in %s\n", file); return; }

  TNamed* nm = (TNamed*)f->Get("src_volumes");
  if (!nm) {
    printf("\n  %s has no src_volumes table.\n", file);
    printf("  It predates the source census -- rebuild and re-run to get it.\n");
    f->Close(); return;
  }
  TObjArray* names = TString(nm->GetTitle()).Tokenize(";");
  const int nSrc = names->GetEntries();

  std::vector<int> part; TString missing;
  BuildMap(names, part, missing);
  if (missing.Length())
    printf("\n  WARNING: volumes not in any part, excluded from the table:%s\n",
           missing.Data());

  std::vector<float> anc(nSrc*4), ent(nSrc*4), org(nSrc*4);
  float gen[6][4], edep[4];
  int np;
  t->SetBranchAddress("edep", edep);
  t->SetBranchAddress("n_proton", &np);
  t->SetBranchAddress("edep_anc", anc.data());
  t->SetBranchAddress("edep_org", org.data());
  t->SetBranchAddress("edep_gen", gen);
  const bool hasEnt = (t->GetBranch("edep_ent") != nullptr);
  if (hasEnt) t->SetBranchAddress("edep_ent", ent.data());

  // Sums over the whole run, and over the buckets that fired each counter.
  std::vector<double> A(kNParts*4,0), E(kNParts*4,0), O(kNParts*4,0);
  std::vector<double> Afire(kNParts*4,0);
  // Per-VOLUME sums as well: the material tables regroup by volume, so they
  // cannot be fed the part-grouped arrays (different shape).
  std::vector<double> Av(nSrc*4,0), Afirev(nSrc*4,0);
  double G[6][4] = {{0}};
  double POT = 0, tot = 0, totFire = 0;
  long nb = 0, fired[4] = {0,0,0,0};

  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i); ++nb; POT += np;
    for (int c = 0; c < 4; ++c) if (edep[c] > thr) ++fired[c];
    for (int k = 0; k < nSrc; ++k) {
      const int p = part[k];
      if (p < 0) continue;
      for (int c = 0; c < 4; ++c) {
        const double a = anc[k*4+c];
        A[p*4+c] += a;  tot += a;
        Av[k*4+c] += a;
        O[p*4+c] += org[k*4+c];
        if (hasEnt) E[p*4+c] += ent[k*4+c];
        if (edep[c] > thr) {
          Afire[p*4+c] += a; Afirev[k*4+c] += a; totFire += a;
        }
      }
    }
    for (int g = 0; g < 6; ++g)
      for (int c = 0; c < 4; ++c) G[g][c] += gen[g][c];
  }

  PickMeasured(file);
  printf("\n  %s\n", file);
  printf("  %ld buckets, %.4g POT, mean %.0f protons/bucket, threshold %.2f MeV\n",
         nb, POT, POT/nb, thr);
  printf("  buckets fired:  B1 %ld   B2 %ld   B3 %ld   B4 %ld\n",
         fired[0], fired[1], fired[2], fired[3]);
  printf("  total counter energy %.3f MeV\n", tot);

  // Row labels for the part tables, and for the generation table.
  std::vector<const char*> partLab(kNParts);
  for (int p = 0; p < kNParts; ++p) partLab[p] = kParts[p].label;
  static const char* const genLab[6] =
    {"primary (gen 0)", "gen 1", "gen 2", "gen 3", "gen 4", "gen >= 5"};

  // The headline: where the chain started, by material and then by part.
  if (!MaterialTable(f, names, Av, nSrc,
        "WHAT CAUSED IT, BY MATERIAL: where the chain started (edep_anc)", thr))
    printf("\n  (no src_materials map in this file -- per-material table"
           " needs a re-run)\n");

  Table("WHAT CAUSED IT, BY PART: volume where the chain started (edep_anc)",
        "percent of each counter's energy", A, partLab.data(), kNParts);

  if (hasEnt)
    Table("WHAT CROSSED IT: volume that made the entering particle (edep_ent)",
          "percent of each counter's energy", E, partLab.data(), kNParts);
  else
    printf("\n  (no edep_ent branch -- this file predates the entrant axis)\n");

  Table("WHERE THE DEPOSITING TRACK WAS BORN (edep_org)",
        "mostly the scintillator itself: these are local delta rays",
        O, partLab.data(), kNParts);

  {
    std::vector<double> Gv(6*4);
    for (int g = 0; g < 6; ++g)
      for (int c = 0; c < 4; ++c) Gv[g*4+c] = G[g][c];
    Table("HOW DEEP THE SHOWER IS, by generation of the depositing track",
          "percent of each counter's energy", Gv, genLab, 6);
  }

  if (totFire > 0)
    MaterialTable(f, names, Afirev, nSrc,
      Form("ABOVE %.2f MeV, BY MATERIAL: where the chain started", thr), thr);

  if (totFire > 0)
    Table(Form("RESTRICTED TO BUCKETS ABOVE %.2f MeV (edep_anc)", thr),
          "the buckets a discriminator at this setting would actually count",
          Afire, partLab.data(), kNParts);

  // ---- the plot: stacked composition per counter, for anc and ent ----
  const TString dir = PlotDirForRun(file);
  const int nPass = hasEnt ? 2 : 1;
  TCanvas* c1 = new TCanvas("c1", "origin", 1400, 600);
  c1->Divide(nPass, 1);
  TLegend* leg = new TLegend(0.0, 0.0, 1.0, 1.0);
  const int col[] = {kRed+1, kOrange+7, kYellow-3, kSpring-6, kGreen+2,
                     kTeal-5, kCyan+2, kAzure+2, kBlue-4, kViolet-4,
                     kMagenta+1, kPink+7, kGray+2};

  for (int pass = 0; pass < nPass; ++pass) {
    c1->cd(pass+1);
    const std::vector<double>& src = pass ? E : A;
    THStack* hs = new THStack(Form("hs%d", pass),
      pass ? "what crossed the counter;counter;percent of counter energy"
           : "what started the chain;counter;percent of counter energy");
    for (int p = 0; p < kNParts; ++p) {
      double col4 = 0;
      for (int c = 0; c < 4; ++c) col4 += src[p*4+c];
      if (col4 <= 0) continue;
      TH1D* h = new TH1D(Form("h%d_%d", pass, p), "", 4, 0.5, 4.5);
      for (int c = 0; c < 4; ++c) {
        double tcol = 0; for (int q = 0; q < kNParts; ++q) tcol += src[q*4+c];
        h->SetBinContent(c+1, tcol > 0 ? 100.0*src[p*4+c]/tcol : 0);
      }
      for (int c = 0; c < 4; ++c) h->GetXaxis()->SetBinLabel(c+1, Form("B%d", c+1));
      h->SetFillColor(col[p % 13]);
      h->SetLineColor(kBlack);
      hs->Add(h);
      if (pass == 0) leg->AddEntry(h, kParts[p].label, "f");
    }
    hs->SetMaximum(100.0);
    hs->Draw("hist");
  }
  gStyle->SetOptStat(0);
  c1->SaveAs(dir + "/origin_composition.png");

  TCanvas* c2 = new TCanvas("c2", "legend", 500, 400);
  leg->SetBorderSize(0); leg->SetFillStyle(0); leg->Draw();
  c2->SaveAs(dir + "/origin_legend.png");

  printf("\n  plots -> %s/origin_composition.png (+ origin_legend.png)\n",
         dir.Data());
  f->Close();
}
