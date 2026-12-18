// RunInfo.h - what a run actually delivered, read from its own lumi.root.
//
// POT is the sum of n_proton over every bucket in the file, never
// buckets x nominal_protons_per_bucket.  The two differ for two reasons and
// both of them bite:
//
//   n_proton is a Poisson draw about the requested mean, so even a complete
//   run lands a fraction of a percent off nominal; and
//
//   a merged run is only the jobs that came back.  Jobs that were held,
//   evicted or killed are simply absent, and nothing in the file says how
//   many were submitted.  A nominal POT then overstates the exposure by
//   exactly the fraction that went missing, which silently inflates every
//   rate per proton computed from it.
//
// bucket_id restarts at 0 in each job, so counting the restarts in a merged
// file counts the jobs that actually landed.  Compare that with the number
// submitted to see what a hold cost.

#ifndef RUNINFO_H
#define RUNINFO_H

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "TError.h"
#include "TNamed.h"
#include <cmath>
#include <vector>
#include <cstring>
#include "TObjArray.h"
#include "TObjString.h"

// RF buckets in one 4.4 s spill, 18.8 ns apart.
static const double kBucketsPerSpill = 4.4/18.8e-9;      // 2.3404e8

struct RunInfo {
  bool    ok;
  TString path;
  TString name;         // the run directory's name
  long    buckets;
  double  pot;          // sum of n_proton: the exposure that actually happened
  double  meanPpb;      // pot / buckets
  double  rmsPpb;
  long    jobs;         // bucket_id restarts: jobs present in the merge
  long    nominalPpb;   // parsed from the name, -1 if the name does not say
  // Provenance.  A run made by a build older than the source census has no
  // src_volumes, and its target material cannot be read back at all -- which
  // is the only way to tell from the file whether the grid node built the
  // source you think it did.
  bool    hasCensus;    // edep_anc/_ent/_org present
  TString targetMat;    // what TargetMidCup actually held, "" if unrecorded
  // Two different POTs, and they must not be confused.  `pot` above is what
  // was SIMULATED: the sum of n_proton over the buckets in this file.
  // `beamPot` is what ONE REAL SPILL delivers at this run's intensity --
  // mean protons per bucket times the 2.340e8 RF buckets in a 4.4 s spill.
  // A measured rate per proton is quoted against the second; a simulated one
  // is only as good as the first.  spillFrac is their ratio, i.e. how much of
  // a single spill this run actually covers, and it is a small number.
  double  beamPot;      // POT in one spill at this intensity
  double  spillFrac;    // pot / beamPot
  // Regression guard.  A counter's rate per proton must not depend on where
  // in the job its bucket sat -- every bucket is the same beam on the same
  // target.  It did once: primaries were stamped at eventID x 18.8 ns, and
  // G4NeutronTrackingCut destroys a neutron past 10 us of GLOBAL time, so
  // from bucket 532 on every neutron died at birth and the counter lost ~77%
  // of its signal.  The run average then depended on buckets per job.  This
  // is the early rate over the late rate; 1.0 is healthy, 4 was the bug.
  double  earlyLate;    // rate(bucket<500) / rate(bucket>700), 0 if untestable
  RunInfo() : ok(false), buckets(0), pot(0), meanPpb(0), rmsPpb(0),
              jobs(0), nominalPpb(-1), hasCensus(false),
              beamPot(0), spillFrac(0), earlyLate(0) {}
};

// "sim_root/lumi_nh3_p4273/lumi.root" -> 4273;  "sim_root/lumi_int_9830/..."
// -> 9830.  Returns -1 when the name carries no intensity.
inline long NominalFromName(const TString& dirName)
{
  const char* tags[2] = {"_p", "_int_"};
  for (int t = 0; t < 2; ++t) {
    Ssiz_t j = dirName.Index(tags[t], 0);
    Ssiz_t best = -1;
    while (j != kNPOS) { best = j; j = dirName.Index(tags[t], j + 1); }
    if (best < 0) continue;
    TString rest = dirName(best + strlen(tags[t]),
                           dirName.Length() - best - strlen(tags[t]));
    if (rest.Length() && rest.IsDigit()) return rest.Atoll();
  }
  return -1;
}

// Config names were changed on 2026-11-05: vacuum -> empty_cell,
// all_lhe -> no_cell, lhe -> empty_cell_lhe.  Runs made before that still sit
// in sim_root under the old names, so every lookup tries the new name first
// and falls back.  Returns the names to try, most current first.
inline std::vector<TString> CfgAliases(const char* cfg)
{
  std::vector<TString> v; v.push_back(cfg);
  const TString c(cfg);
  if      (c == "empty_cell")     { v.push_back("vacuum"); }
  else if (c == "no_cell")        { v.push_back("all_lhe"); }
  else if (c == "empty_cell_lhe") { v.push_back("lhe"); v.push_back("cell_lhe"); }
  return v;
}

// A run path for one config, trying the current name then the older ones.
// `pattern` holds one %s, e.g. "sim_root/2026_11_05/lumi_%s_p4273/lumi.root".
// Returns the first that opens, or the current-name path when none does, so
// the caller still has something to report as missing.
inline TString ResolveRun(const char* pattern, const char* cfg)
{
  const std::vector<TString> a = CfgAliases(cfg);
  for (size_t i = 0; i < a.size(); ++i) {
    TString p = TString::Format(pattern, a[i].Data());
    if (!gSystem->AccessPathName(p.Data())) return p;
  }
  return TString::Format(pattern, cfg);
}

inline RunInfo ReadRunInfo(const char* path)
{
  RunInfo r;
  r.path = path;

  // the directory holding lumi.root is the run's name
  TString p(path);
  Ssiz_t s = p.Last('/');
  if (s != kNPOS) {
    TString dir = p(0, s);
    Ssiz_t s2 = dir.Last('/');
    r.name = (s2 == kNPOS) ? dir : TString(dir(s2 + 1, dir.Length() - s2 - 1));
  } else r.name = p;
  r.nominalPpb = NominalFromName(r.name);

  // A path with no lumi.root is a normal answer here -- the caller globs a
  // directory and asks about each entry -- so do not let ROOT print about it.
  const Int_t keepErr = gErrorIgnoreLevel;
  gErrorIgnoreLevel = kFatal;
  TFile* f = TFile::Open(path, "READ");
  gErrorIgnoreLevel = keepErr;
  if (!f || f->IsZombie()) { if (f) delete f; return r; }
  TTree* t = (TTree*)f->Get("lumi");
  if (!t) { f->Close(); return r; }

  r.hasCensus = (t->GetBranch("edep_anc") != nullptr)
             && (t->GetBranch("edep_ent") != nullptr);
  TNamed* mats = (TNamed*)f->Get("src_materials");
  if (mats) {
    TString ml(mats->GetTitle());
    TObjArray* pr = ml.Tokenize(";");
    for (int i = 0; i < pr->GetEntries(); ++i) {
      TString kv = ((TObjString*)pr->At(i))->GetString();
      if (kv.BeginsWith("TargetMidCup=")) {
        r.targetMat = kv(13, kv.Length() - 13); break;
      }
    }
    delete pr;
  }

  Int_t np = 0, bid = 0;
  Float_t ed[4] = {0,0,0,0};
  t->SetBranchAddress("n_proton", &np);
  const bool hasBid = (t->GetBranch("bucket_id") != nullptr);
  if (hasBid) t->SetBranchAddress("bucket_id", &bid);
  const bool hasEdep = (t->GetBranch("edep") != nullptr);
  if (hasEdep) t->SetBranchAddress("edep", ed);

  double sum = 0, sum2 = 0;
  double potE = 0, cntE = 0, potL = 0, cntL = 0;      // early / late halves
  long prev = -1, nJob = 0;
  const Long64_t n = t->GetEntries();
  for (Long64_t i = 0; i < n; ++i) {
    t->GetEntry(i);
    sum  += np;
    sum2 += (double)np * np;
    if (hasBid) {
      if (bid <= prev || prev < 0) ++nJob;
      prev = bid;
      if (hasEdep) {
        // 500 and 700 straddle bucket 532, where 10 us / 18.8 ns falls.
        if      (bid < 500) { potE += np; if (ed[0] > 0) cntE += 1; }
        else if (bid > 700) { potL += np; if (ed[0] > 0) cntL += 1; }
      }
    }
  }
  r.buckets = (long)n;
  r.pot     = sum;
  r.jobs    = hasBid ? nJob : 0;
  if (n > 0) {
    r.meanPpb = sum / n;
    const double v = sum2/n - r.meanPpb*r.meanPpb;
    r.rmsPpb = (v > 0) ? std::sqrt(v) : 0.0;
    r.beamPot   = r.meanPpb * kBucketsPerSpill;
    r.spillFrac = (r.beamPot > 0) ? r.pot / r.beamPot : 0.0;
    if (potE > 0 && potL > 0 && cntL > 0)
      r.earlyLate = (cntE/potE) / (cntL/potL);
  }
  r.ok = (n > 0);
  f->Close();
  return r;
}

// Per-counter fraction of energy whose chain STARTED in the target cup, read
// from the source census.  This is the same quantity the old edep_target
// branch carried, recovered by name rather than by position so it survives a
// change to the volume table.  Returns false when the run predates the census.
inline bool TargetAncFraction(const char* path, double frac[4])
{
  for (int c = 0; c < 4; ++c) frac[c] = 0.0;
  const Int_t keepErr = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
  TFile* f = TFile::Open(path, "READ");
  gErrorIgnoreLevel = keepErr;
  if (!f || f->IsZombie()) { if (f) delete f; return false; }
  TTree* t = (TTree*)f->Get("lumi");
  TNamed* nm = (TNamed*)f->Get("src_volumes");
  if (!t || !nm || !t->GetBranch("edep_anc")) { f->Close(); return false; }

  TObjArray* names = TString(nm->GetTitle()).Tokenize(";");
  const int nSrc = names->GetEntries();
  int iTgt = -1;
  for (int i = 0; i < nSrc; ++i)
    if (((TObjString*)names->At(i))->GetString() == "TargetMidCup") { iTgt = i; break; }
  delete names;
  if (iTgt < 0) { f->Close(); return false; }

  std::vector<float> anc(nSrc*4);
  t->SetBranchAddress("edep_anc", anc.data());
  double tgt[4] = {0,0,0,0}, tot[4] = {0,0,0,0};
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    for (int c = 0; c < 4; ++c) {
      tgt[c] += anc[iTgt*4 + c];
      for (int k = 0; k < nSrc; ++k) tot[c] += anc[k*4 + c];
    }
  }
  for (int c = 0; c < 4; ++c) frac[c] = (tot[c] > 0) ? tgt[c]/tot[c] : 0.0;
  f->Close();
  return true;
}

// Directories matching a shell glob, e.g. "sim_root/lumi_nh3_p*".
inline std::vector<TString> GlobDirs(const char* glob)
{
  std::vector<TString> out;
  TString ls = gSystem->GetFromPipe(
      TString::Format("ls -d %s 2>/dev/null || true", glob).Data());
  TObjArray* a = ls.Tokenize("\n");
  for (int i = 0; i < a->GetEntries(); ++i) {
    TString d = ((TObjString*)a->At(i))->GetString();
    d = d.Strip(TString::kTrailing, '/');
    if (d.Length()) out.push_back(d);
  }
  delete a;
  return out;
}

// Run directories for one config under a group, trying the newer name first.
inline std::vector<TString> GlobCfg(const char* group, const char* cfg)
{
  const std::vector<TString> a = CfgAliases(cfg);
  for (size_t i = 0; i < a.size(); ++i) {
    std::vector<TString> d =
      GlobDirs(TString::Format("%s/lumi_%s_p*", group, a[i].Data()).Data());
    if (!d.empty()) return d;
  }
  return std::vector<TString>();
}

#endif
