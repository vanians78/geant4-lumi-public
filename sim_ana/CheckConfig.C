// CheckConfig.C - what each run physically contained, read from the file.
//
//   root -l -b -q 'sim_ana/CheckConfig.C("sim_root/2026-11-06")'
//
// The run name does not prove what was in it.  empty_cell before and after
// the 2026-11-08 correction both have TargetMidCup = G4_Galactic and differ
// only in the cup WALL -- KelF in the corrected version, vacuum in the old
// one -- so the target-material column alone cannot tell them apart.

#include "RunInfo.h"
#include "TFile.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TObjString.h"
#include <algorithm>

void CheckConfig(const char* glob = "sim_root/2026-11-06/lumi_*")
{
  std::vector<TString> d = GlobDirs(glob);
  std::sort(d.begin(), d.end());
  if (d.empty()) { printf("\n  nothing matches %s\n\n", glob); return; }
  printf("\n  %-30s %-14s %-14s %-14s %-14s\n", "run",
         "cup filling", "cup WALL", "spare cups", "nose bath");
  const char* want[4] = {"TargetMidCup","TargetCupM","TargetTopCup","NoseLHe"};
  for (size_t i = 0; i < d.size(); ++i) {
    const Int_t ke = gErrorIgnoreLevel; gErrorIgnoreLevel = kFatal;
    TFile* f = TFile::Open(d[i] + "/lumi.root", "READ");
    gErrorIgnoreLevel = ke;
    if (!f || f->IsZombie()) { if (f) delete f; continue; }
    TNamed* nm = (TNamed*)f->Get("src_materials");
    TString name = d[i]; Ssiz_t s = name.Last('/');
    if (s != kNPOS) name = name(s+1, name.Length()-s-1);
    if (!nm) { printf("  %-30s (no src_materials -- predates the census)\n",
                      name.Data()); f->Close(); continue; }
    TString ml(nm->GetTitle()); f->Close();
    printf("  %-30s", name.Data());
    for (int w = 0; w < 4; ++w) {
      TString got = "?";
      TObjArray* a = ml.Tokenize(";");
      for (int k = 0; k < a->GetEntries(); ++k) {
        TString kv = ((TObjString*)a->At(k))->GetString();
        if (kv.BeginsWith(TString(want[w]) + "=")) {
          got = kv(strlen(want[w]) + 1, kv.Length()); break; }
      }
      delete a;
      printf(" %-14s", got.Data());
    }
    printf("\n");
  }
  printf("\n  corrected empty_cell: wall KelF, everything else G4_Galactic\n");
  printf("  old (vacuum) version: wall G4_Galactic too\n\n");
}
