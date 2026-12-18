//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
/// \file hadronic/Hadr01/src/HistoManager.cc
/// \brief Implementation of the HistoManager class
//
// $Id: HistoManager.cc 70761 2013-06-05 12:30:51Z gcosmo $
//
//---------------------------------------------------------------------------
//
// ClassName:   HistoManager
//
//
// Author:      V.Ivanchenko 30/01/01
//
// Modified:
// 04.06.2006 Adoptation of Hadr01 (V.Ivanchenko)
// 16.11.2006 Add beamFlag (V.Ivanchenko)
//
//----------------------------------------------------------------------------
//

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

// ============================================================================
// MEMORY OPTIMIZATION: Control detailed tracking trees
// ============================================================================
// Enable/disable individual trees to reduce file size
// Change 0 to 1 to enable, then recompile with: make
//
// tree2: Secondary particle tracking with process info (~40% of file size)
//        Used by: AnaComplete (optional process statistics)
//        Impact if disabled: Loses process name counting in master summary
#define ENABLE_TREE2 0

// tree3: Detailed step-by-step tracking (~40% of file size)
//        Used by: Currently not used in any analysis
//        Impact if disabled: None - can safely disable
#define ENABLE_TREE3 0

// File size savings (per 100k events):
//   Both enabled:  ~820 MB (current)
//   Both disabled: ~150 MB (saves 80%)
//   tree2 only:    ~450 MB
//   tree3 only:    ~450 MB
// ============================================================================

#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <TObject.h>
#include <TNamed.h>
#include <TString.h>
#include "HistoManager.hh"
#include "G4Track.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Step.hh"
#include "G4UnitsTable.hh"

#include "G4ParticleDefinition.hh"
#include "G4Proton.hh"
#include "G4Neutron.hh"
#include "G4PionZero.hh"
#include "G4PionPlus.hh"
#include "G4PionMinus.hh"
#include "G4KaonPlus.hh"
#include "G4KaonMinus.hh"
#include "G4KaonZeroShort.hh"
#include "G4KaonZeroLong.hh"
#include "G4Lambda.hh"
#include "G4SigmaPlus.hh"
#include "G4SigmaMinus.hh"

#include "G4Gamma.hh"
#include "G4Electron.hh"
#include "G4Positron.hh"
#include "G4MuonPlus.hh"
#include "G4MuonMinus.hh"
#include "G4AntiProton.hh"
#include "G4Deuteron.hh"
#include "G4Triton.hh"
#include "G4He3.hh"
#include "G4Alpha.hh"

#include "Histo.hh"
#include "globals.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4VProcess.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

HistoManager* HistoManager::fManager = 0;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

HistoManager* HistoManager::GetPointer()
{
  if(!fManager) {
    static HistoManager manager;
    fManager = &manager;
  }
  return fManager;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

HistoManager::HistoManager()
: fPrimaryDef(0),
  fNeutron(0),
  fEdepMax(1.0*GeV),
  fLength (300.*mm),
  fLumiLength (300.*mm),
  fPrimaryKineticEnergy(0.0),  
  fVerbose(0),  
  fNBinsE (100),
  fNSlices(300),
  fNHisto (37), // 37 histograms at indices 0-36
  fBeamFlag(true),
  fHistoBooked(false),
  fHisto(0),
  fNsec(0),
  fNevtNoInt(0),
  fFile(0),
  fH1evt(0),
  fDetailedOutput(false),
  fSrcLastIdx(-1),
  fLumiFile(0),
  fLumiTree(0),
  fTree(0),
  fTree2(0),
  fNsecThisEvent(0),
  fTree3(0),
  fTree4(0),
  fCurrentEventID(0)
{
  fHisto     = new Histo();
  fHisto->SetVerbose(fVerbose);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

HistoManager::~HistoManager()
{
  delete fHisto;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

bool HistoManager::IsHadron(const G4ParticleDefinition* pd)
{
    if (!pd) return false;

    static const G4ParticleDefinition* pro = G4Proton::Proton();
    static const G4ParticleDefinition* n = G4Neutron::Neutron();
    static const G4ParticleDefinition* piPlus = G4PionPlus::PionPlus();
    static const G4ParticleDefinition* piMinus = G4PionMinus::PionMinus();
    static const G4ParticleDefinition* KPlus = G4KaonPlus::KaonPlus();
    static const G4ParticleDefinition* KMinus = G4KaonMinus::KaonMinus();
    static const G4ParticleDefinition* lambda = G4Lambda::Lambda();
    static const G4ParticleDefinition* sigmaPlus = G4SigmaPlus::SigmaPlus();
    static const G4ParticleDefinition* sigmaMinus = G4SigmaMinus::SigmaMinus();

    if (pd == pro || pd == n || pd == piPlus || pd == piMinus ||
        pd == KPlus || pd == KMinus || pd == lambda ||
        pd == sigmaPlus || pd == sigmaMinus) {
        return true;
    }

    if (pd->GetParticleType() == "nucleus") {
        return true;
    }

    return false;
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::bookHisto()
{
  fHistoBooked = true;
  fHisto->Add1D("1","Energy deposition (MeV/mm/event) in the target",
               fNSlices,0.0,fLength/mm,MeV/mm);
  fHisto->Add1D("2","Log10 Energy (MeV) of gammas",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("3","Log10 Energy (MeV) of electrons",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("4","Log10 Energy (MeV) of positrons",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("5","Log10 Energy (MeV) of protons",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("6","Log10 Energy (MeV) of neutrons",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("7","Log10 Energy (MeV) of charged pions",fNBinsE,-4.,6.,1.0);
  fHisto->Add1D("8","Log10 Energy (MeV) of pi0",fNBinsE,-4.,6.,1.0);
  fHisto->Add1D("9","Log10 Energy (MeV) of charged kaons",fNBinsE,-4.,6.,1.0);
  fHisto->Add1D("10","Log10 Energy (MeV) of neutral kaons",fNBinsE,-4.,6.,1.0);
  fHisto->Add1D("11","Log10 Energy (MeV) of deuterons and tritons",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("12","Log10 Energy (MeV) of He3 and alpha",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("13","Log10 Energy (MeV) of Generic Ions (nucleus)",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("14","Log10 Energy (MeV) of muons",fNBinsE,-4.,6.,1.0);
  fHisto->Add1D("15","log10 Energy (MeV) of side-leaked neutrons",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("16","log10 Energy (MeV) of forward-leaked neutrons",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("17","log10 Energy (MeV) of backward-leaked neutrons",fNBinsE,-5.,5.,1.0);
  fHisto->Add1D("18","log10 Energy (MeV) of leaking protons",fNBinsE,-4.,6.,1.0);
  fHisto->Add1D("19","log10 Energy (MeV) of leaking charged pions",fNBinsE,-4.,6.,1.0);
  fHisto->Add1D("20","Log10 Energy (MeV) of pi+",fNBinsE,-4.,6.,1.0);
  fHisto->Add1D("21","Log10 Energy (MeV) of pi-",fNBinsE,-4.,6.,1.0);
  fHisto->Add1D("22","Energy deposition in the target normalized to beam energy",110,0.0,1.1,1.0);
  fHisto->Add1D("23","EM energy deposition in the target normalized to beam energy",110,0.0,1.1,1.0);
  fHisto->Add1D("24","Pion energy deposition in the target normalized to beam energy",110,0.0,1.1,1.0);
  fHisto->Add1D("25","Proton energy deposition in the target normalized to beam energy",110,0.0,1.1,1.0);
  fHisto->Add1D("26","N of secondary particles per event",50, 0.0, 50.1, 1.0);
  fHisto->Add1D("27", "Number of secondaries per event", 100, 0, 100, 1.0);

  // Volume-specific energy deposit histograms
  fHisto->Add1D("28","Energy deposit (MeV) in Target per secondary", fNBinsE, 0.0, 1000.0, 1.0);
  fHisto->Add1D("29","Energy deposit (MeV) in Lumi per secondary", fNBinsE, 0.0, 1000.0, 1.0);
  fHisto->Add1D("30","X position (mm) of hits in Target", 100, -50.0, 50.0, 1.0);
  fHisto->Add1D("31","Y position (mm) of hits in Target", 100, -50.0, 50.0, 1.0);
  fHisto->Add1D("32","Z position (mm) of hits in Target", 100, -150.0, 150.0, 1.0);
  fHisto->Add1D("33","X position (mm) of hits in Lumi", 200, -2500.0, -1500.0, 1.0);
  fHisto->Add1D("34","Y position (mm) of hits in Lumi", 200, -200.0, 200.0, 1.0);
  fHisto->Add1D("35","Z position (mm) of hits in Lumi", 200, 0.0, 1000.0, 1.0);
  fHisto->Add1D("36","Radial position (mm) of hits in Target", 100, 0.0, 50.0, 1.0);
  fHisto->Add1D("37","Radial position (mm) of hits in Lumi", 200, 0.0, 200.0, 1.0);
  // Per-counter pulse height.  h29 lumps all four together, but the threshold
  // is set per discriminator and B4 is the counter the measured ratio uses.
  // These are the only place a per-hit spectrum survives a production run,
  // since lumi.root keeps per-bucket sums rather than individual hits.
  fHisto->Add1D("38","Energy deposit (MeV) per hit in B1", 200, 0.0, 20.0, 1.0);
  fHisto->Add1D("39","Energy deposit (MeV) per hit in B2", 200, 0.0, 20.0, 1.0);
  fHisto->Add1D("40","Energy deposit (MeV) per hit in B3", 200, 0.0, 20.0, 1.0);
  fHisto->Add1D("41","Energy deposit (MeV) per hit in B4", 200, 0.0, 20.0, 1.0);


  // Per-bucket summary.  Always written.  MEASURED 2026-11-02 over 150 buckets:
  // 22.6 bytes a row for the counter sums, plus 50.0 for the three source
  // censuses, which are mostly zero and so compress to a fraction of their
  // 42 x 4 shape.  Still nothing next to the detailed trees at 7 MB a bucket,
  // and it means a diagnostic run produces both files so the two paths can be
  // checked against each other on the same events.
  fLumiFile = new TFile("lumi.root", "RECREATE");
  fLumiTree = new TTree("lumi", "Per-RF-bucket luminosity monitor summary");
  fLumiTree->Branch("bucket_id",  &fb_bucket_id,  "bucket_id/I");
  fLumiTree->Branch("n_proton",   &fb_n_proton,   "n_proton/I");
  fLumiTree->Branch("edep",        fb_pmt_edep,     "edep[4]/F");
  fLumiTree->Branch("edep_target", fb_pmt_edep_tgt, "edep_target[4]/F");
  fLumiTree->Branch("nhit",        fb_pmt_nhit,     "nhit[4]/I");
  fLumiTree->Branch("target_edep", &fb_target_edep, "target_edep/F");

  // Source census, per counter.  The leaflists are built from the constants so
  // the shapes cannot drift away from the arrays.
  fLumiTree->Branch("edep_anc", fb_pmt_edep_anc,
                    TString::Format("edep_anc[%d][%d]/F", kNSrc, kNPmt).Data());
  fLumiTree->Branch("edep_org", fb_pmt_edep_org,
                    TString::Format("edep_org[%d][%d]/F", kNSrc, kNPmt).Data());
  fLumiTree->Branch("edep_ent", fb_pmt_edep_ent,
                    TString::Format("edep_ent[%d][%d]/F", kNSrc, kNPmt).Data());
  fLumiTree->Branch("edep_gen", fb_pmt_edep_gen,
                    TString::Format("edep_gen[%d][%d]/F", kNGen, kNPmt).Data());

  if (!fDetailedOutput) {
    G4cout << "HistoManager: slim output, writing lumi.root only "
           << "(/testhadr/DetailedOutput true adds tree.root)" << G4endl;
    fHistoBooked = true;
    return;
  }
  G4cout << "HistoManager: detailed output, writing tree.root as well as "
         << "lumi.root -- about 6 MB per RF bucket" << G4endl;

  fFile = new TFile("tree.root", "RECREATE");
  fH1evt = new TH1D("h1evt", "", 10, 0.5, 10.5);

  // CLARIFIED: This is NOT primary particles - it's secondary hadrons!
  fTree = new TTree("tree", "Secondary hadrons (NOT true primaries - these are products of 120GeV proton interactions)");
  fTree->Branch("pID", &fb_pID);
  fTree->Branch("ke" , &fb_ke );
  fTree->Branch("px" , &fb_px );
  fTree->Branch("py" , &fb_py );
  fTree->Branch("pz" , &fb_pz );
  fTree->SetAutoSave(10000000);  // AutoSave every 10 MB to prevent memory buildup

  fFile->cd();
#if ENABLE_TREE2
  fTree2 = new TTree("tree2", "Secondary particle tracking steps with process info");
  fTree2->Branch("pid" , &fb_pID );
  fTree2->Branch("par" , &fb_par );
  fTree2->Branch("ke0" , &fb_ke0 );
  fTree2->Branch("px0" , &fb_px0 );
  fTree2->Branch("py0" , &fb_py0 );
  fTree2->Branch("pz0" , &fb_pz0 );
  fTree2->Branch("x0"  , &fb_x0  );
  fTree2->Branch("y0"  , &fb_y0  );
  fTree2->Branch("z0"  , &fb_z0  );
  fTree2->Branch("ke1" , &fb_ke1 );
  fTree2->Branch("px1" , &fb_px1 );
  fTree2->Branch("py1" , &fb_py1 );
  fTree2->Branch("pz1" , &fb_pz1 );
  fTree2->Branch("x1"  , &fb_x1  );
  fTree2->Branch("y1"  , &fb_y1  );
  fTree2->Branch("z1"  , &fb_z1  );
  fTree2->Branch("proc"     , &fb_proc);
  fTree2->Branch("proc_sub" , &fb_proc_sub);
  fTree2->Branch("proc_name", &fb_proc_name);
  fTree2->SetAutoSave(10000000);  // AutoSave every 10 MB to prevent memory buildup
#else
  fTree2 = nullptr;  // Disabled for memory optimization
#endif

  fFile->cd();
#if ENABLE_TREE3
  fTree3 = new TTree("tree3", "Detailed tracking steps (currently unused)");
  fTree3->Branch("trk_st", &fb_trk_st);
  fTree3->Branch("ke0"   , &fb_ke0 );
  fTree3->Branch("px0"   , &fb_px0 );
  fTree3->Branch("py0"   , &fb_py0 );
  fTree3->Branch("pz0"   , &fb_pz0 );
  fTree3->Branch("x0"    , &fb_x0  );
  fTree3->Branch("y0"    , &fb_y0  );
  fTree3->Branch("z0"    , &fb_z0  );
  fTree3->Branch("ke1"   , &fb_ke1 );
  fTree3->Branch("proc"     , &fb_proc);
  fTree3->Branch("proc_sub" , &fb_proc_sub);
  fTree3->Branch("proc_name", &fb_proc_name);
  fTree3->SetAutoSave(10000000);  // AutoSave every 10 MB to prevent memory buildup
#else
  fTree3 = nullptr;  // Disabled for memory optimization
#endif

  // New tree for volume-specific hits with PMT identification
  fTree4 = new TTree("tree4", "Volume-specific secondary hits with PMT ID");
  fTree4->Branch("event_id", &fb_event_id);  // Event ID for coincidence analysis
  // Track provenance.  Without these, tree4 rows can only be grouped by
  // (event, pmt), which merges every particle in an RF bucket of ~9830 protons
  // into one pulse and makes true pile-up indistinguishable from a single
  // traversal.  track_id separates particles; origin_volume records where each
  // was produced, which is what separates target signal from cryostat
  // background.
  fTree4->Branch("track_id", &fb_track_id);
  fTree4->Branch("parent_id", &fb_parent_id);
  fTree4->Branch("origin_volume", &fb_origin_volume);
  fTree4->Branch("ancestor_volume", &fb_ancestor_volume);
  fTree4->Branch("volume_id", &fb_volume_id);
  fTree4->Branch("particle_id", &fb_particle_id);
  fTree4->Branch("pmt_id", &fb_pmt_id);  // PMT number (1-4) for coincidence analysis
  fTree4->Branch("edep", &fb_edep);
  fTree4->Branch("hit_x", &fb_hit_x);
  fTree4->Branch("hit_y", &fb_hit_y);
  fTree4->Branch("hit_z", &fb_hit_z);
  fTree4->Branch("hit_ke", &fb_hit_ke);
  fTree4->Branch("volume_name", &fb_volume_name);
  fTree4->Branch("particle_name", &fb_particle_name);
  fTree4->SetAutoSave(10000000);  // AutoSave every 10 MB to prevent memory buildup

  // NEW: Tree for TRUE primary particles (120 GeV protons from gun)
  fTreePrimary = new TTree("treePrimary", "True primary particles from particle gun");
  fTreePrimary->Branch("primary_pdg", &fb_primary_pdg);
  fTreePrimary->Branch("primary_energy", &fb_primary_energy);
  fTreePrimary->Branch("primary_event_id", &fb_primary_event_id);
  fTreePrimary->Branch("primary_px", &fb_primary_px);
  fTreePrimary->Branch("primary_py", &fb_primary_py);
  fTreePrimary->Branch("primary_pz", &fb_primary_pz);
  fTreePrimary->SetAutoSave(10000000);  // AutoSave every 10 MB to prevent memory buildup
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::BeginOfRun()
{
  fAbsZ0       = -0.5*fLength;
  fNevt       = 0;
  fNelec      = 0;
  fNposit     = 0;
  fNgam       = 0;
  fNstep      = 0;
  fNprot_leak = 0;
  fNpiofNleak = 0;
  fNions      = 0;
  fNdeut      = 0;
  fNalpha     = 0;
  fNkaons     = 0;
  fNmuons     = 0;
  fNcpions    = 0;
  fNpi0       = 0;
  fNneutron   = 0;
  fNproton    = 0;
  fNaproton   = 0;
  fNneu_forw  = 0;
  fNneu_leak  = 0;
  fNneu_back  = 0;

  fNsec       = 0;
  fNevtNoInt  = 0;

  fEdepSum     = 0.0;
  fEdepSum2    = 0.0;
  fNsecThisEvent = 0.0; 

  ResetBucket();

  if(!fHistoBooked) { bookHisto(); }
  fHisto->Book();

  if(fVerbose > 0) {
    G4cout << "HistoManager: Histograms are booked and run has been started"
           <<G4endl;
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::EndOfRun()
{

  G4cout << "HistoManager: End of run actions are started" << G4endl;

  // Average values
  G4cout<<"========================================================"<<G4endl;

  G4double x = (G4double)fNevt;
  if(fNevt > 0) { x = 1.0/x; }

  G4double xe = x*(G4double)fNelec;
  G4double xg = x*(G4double)fNgam;
  G4double xp = x*(G4double)fNposit;
  G4double xs = x*(G4double)fNstep;
  G4double xn = x*(G4double)fNneutron;
  G4double xpn = x*(G4double)fNproton;
  G4double xap = x*(G4double)fNaproton;
  G4double xnf = x*(G4double)fNneu_forw;
  G4double xnb = x*(G4double)fNneu_leak;
  G4double xnbw= x*(G4double)fNneu_back;
  G4double xpl = x*(G4double)fNprot_leak;
  G4double xal = x*(G4double)fNpiofNleak;
  G4double xpc = x*(G4double)fNcpions;
  G4double xp0 = x*(G4double)fNpi0;
  G4double xpk = x*(G4double)fNkaons;
  G4double xpm = x*(G4double)fNmuons;
  G4double xid = x*(G4double)fNdeut;
  G4double xia = x*(G4double)fNalpha;
  G4double xio = x*(G4double)fNions;

  fEdepSum  *= x;
  fEdepSum2 *= x;
  fEdepSum2 -= fEdepSum*fEdepSum;
  if(fEdepSum2 > 0.0) { fEdepSum2 = std::sqrt(fEdepSum2); }
  else                { fEdepSum2 = 0.0; }

  G4cout                         << "Beam particle                        "
                                 << fPrimaryDef->GetParticleName() <<G4endl;
  G4cout                         << "Beam Energy(MeV)                     " 
                                 << fPrimaryKineticEnergy/MeV <<G4endl;
  G4cout                         << "Number of events                     " 
                                 << fNevt <<G4endl;
  G4cout << std::setprecision(4) << "Average energy deposit (MeV)         " 
         << fEdepSum/MeV 
         << "   RMS(MeV) " << fEdepSum2/MeV << G4endl;
  G4cout << std::setprecision(4) << "Average number of steps              " 
         << xs << G4endl;
  G4cout << std::setprecision(4) << "Average number of gamma              " 
         << xg << G4endl;
  G4cout << std::setprecision(4) << "Average number of e-                 " 
         << xe << G4endl;
  G4cout << std::setprecision(4) << "Average number of e+                 " 
         << xp << G4endl;
  G4cout << std::setprecision(4) << "Average number of neutrons           " 
         << xn << G4endl;
  G4cout << std::setprecision(4) << "Average number of protons            " 
         << xpn << G4endl;
  G4cout << std::setprecision(4) << "Average number of antiprotons        " 
         << xap << G4endl;
  G4cout << std::setprecision(4) << "Average number of pi+ & pi-          " 
         << xpc << G4endl;
  G4cout << std::setprecision(4) << "Average number of pi0                " 
         << xp0 << G4endl;
  G4cout << std::setprecision(4) << "Average number of kaons              " 
         << xpk << G4endl;
  G4cout << std::setprecision(4) << "Average number of muons              " 
         << xpm << G4endl;
  G4cout << std::setprecision(4) << "Average number of deuterons+tritons  " 
         << xid << G4endl;
  G4cout << std::setprecision(4) << "Average number of He3+alpha          " 
         << xia << G4endl;
  G4cout << std::setprecision(4) << "Average number of ions               " 
         << xio << G4endl;
  G4cout << std::setprecision(4) << "Average number of forward neutrons   " 
         << xnf << G4endl;
  G4cout << std::setprecision(4) << "Average number of reflected neutrons " 
         << xnb << G4endl;
  G4cout << std::setprecision(4) << "Average number of leaked neutrons    " 
         << xnbw << G4endl;
  G4cout << std::setprecision(4) << "Average number of proton leak        " 
         << xpl << G4endl;
  G4cout << std::setprecision(4) << "Average number of pion leak          " 
         << xal << G4endl;
  G4cout<<"========================================================"<<G4endl;
  G4cout<<G4endl;

  G4cout << "DEBUG: Starting histogram scaling (fNHisto=" << fNHisto << ")..." << G4endl;
  // normalise histograms
  for(G4int i=0; i<fNHisto; i++) {
    if (i % 10 == 0) G4cout << "DEBUG: Scaling histogram " << i << "/" << fNHisto << G4endl;
    fHisto->ScaleH1(i,x);
  }
  G4cout << "DEBUG: ✓ Histogram scaling complete" << G4endl;

  G4cout << "DEBUG: Saving histograms to output.root..." << G4endl;
  fHisto->Save();
  G4cout << "DEBUG: ✓ Histograms saved" << G4endl;

  // Per-bucket summary first, since it is written in both output modes.
  if (fLumiFile) {
    fLumiFile->cd();

    // Make the file self-describing: the analysis reads the index -> volume
    // mapping from here rather than carrying its own copy, which would go
    // stale the moment a volume is added to the geometry.  hadd keeps one copy.
    TString srcList;
    for (G4int i = 0; i < kNSrc; ++i) {
      if (i) srcList += ";";
      srcList += kSrcNames[i];
    }
    TNamed srcNames("src_volumes", srcList.Data());
    srcNames.Write("src_volumes", TObject::kOverwrite);

    // Which material each volume actually held in THIS run.  The macro sets
    // them (/testhadr/StDiscMat and friends), so the mapping is a property of
    // the run and not of the source: the analysis has to read it from here to
    // group the census by material rather than by volume.
    TString matList;
    const G4LogicalVolumeStore* lvs = G4LogicalVolumeStore::GetInstance();
    if (lvs) {
      for (size_t i = 0; i < lvs->size(); ++i) {
        const G4LogicalVolume* lv = (*lvs)[i];
        if (!lv) continue;
        if (matList.Length()) matList += ";";
        matList += lv->GetName().c_str();
        matList += "=";
        matList += lv->GetMaterial() ? lv->GetMaterial()->GetName().c_str()
                                     : "none";
      }
    }
    TNamed srcMats("src_materials", matList.Data());
    srcMats.Write("src_materials", TObject::kOverwrite);

    if (!fSrcUnmapped.empty()) {
      G4cout << "HistoManager: WARNING -- " << fSrcUnmapped.size()
             << " volume name(s) were not in kSrcNames and were counted as"
             << " \"other\":" << G4endl;
      for (std::set<G4String>::const_iterator it = fSrcUnmapped.begin();
           it != fSrcUnmapped.end(); ++it)
        G4cout << "    " << *it << G4endl;
      G4cout << "  Add them to kSrcNames in HistoManager.cc and bump kNSrc."
             << G4endl;
    }

    fLumiTree->Write("", TObject::kOverwrite);
    G4cout << "HistoManager: lumi.root written, " << fLumiTree->GetEntries()
           << " RF buckets" << G4endl;
    fLumiFile->Close();
    fLumiFile = 0;
    fLumiTree = 0;
  }

  if (!fDetailedOutput) { return; }

  // Write trees explicitly to avoid ROOT trying to auto-write nullptr trees
  // Use TObject::kOverwrite to handle AutoSave cycles correctly
  G4cout << "DEBUG: Switching to tree.root file..." << G4endl;
  fFile->cd();
  G4cout << "DEBUG: ✓ File switched" << G4endl;

  // Flush any pending AutoSave before final write
  G4cout << "DEBUG: AutoSaving tree..." << G4endl;
  fTree->AutoSave("SaveSelf");
  G4cout << "DEBUG: ✓ tree AutoSaved" << G4endl;

  G4cout << "DEBUG: AutoSaving tree4..." << G4endl;
  fTree4->AutoSave("SaveSelf");
  G4cout << "DEBUG: ✓ tree4 AutoSaved" << G4endl;

  G4cout << "DEBUG: AutoSaving treePrimary..." << G4endl;
  fTreePrimary->AutoSave("SaveSelf");
  G4cout << "DEBUG: ✓ treePrimary AutoSaved" << G4endl;

  G4cout << "DEBUG: Writing tree with kOverwrite..." << G4endl;
  fTree->Write("", TObject::kOverwrite);
  G4cout << "DEBUG: ✓ tree written" << G4endl;

#if ENABLE_TREE2
  if (fTree2) {
    G4cout << "DEBUG: Writing tree2 with kOverwrite..." << G4endl;
    fTree2->Write("", TObject::kOverwrite);
    G4cout << "DEBUG: ✓ tree2 written" << G4endl;
  }
#endif
#if ENABLE_TREE3
  if (fTree3) {
    G4cout << "DEBUG: Writing tree3 with kOverwrite..." << G4endl;
    fTree3->Write("", TObject::kOverwrite);
    G4cout << "DEBUG: ✓ tree3 written" << G4endl;
  }
#endif

  G4cout << "DEBUG: Writing tree4 with kOverwrite..." << G4endl;
  fTree4->Write("", TObject::kOverwrite);
  G4cout << "DEBUG: ✓ tree4 written" << G4endl;

  G4cout << "DEBUG: Writing treePrimary with kOverwrite..." << G4endl;
  fTreePrimary->Write("", TObject::kOverwrite);
  G4cout << "DEBUG: ✓ treePrimary written" << G4endl;

  G4cout << "DEBUG: Writing h1evt histogram..." << G4endl;
  fH1evt->Write("", TObject::kOverwrite);
  G4cout << "DEBUG: ✓ h1evt written" << G4endl;

  G4cout << "DEBUG: Closing tree.root file..." << G4endl;
  fFile->Close();
  G4cout << "DEBUG: ✓ File closed successfully!" << G4endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

// Every logical volume in DetectorConstruction, in beam-to-counter order, with
// three pseudo-sources ahead of them.  Index 0..2 are reserved:
//   primary  the 120 GeV proton depositing directly, with no interaction
//   unknown  a track whose vertex volume could not be resolved
//   other    a volume name not in this table -- reported at end of run
// Adding a volume to the geometry means adding it here and bumping kNSrc.
const char* const HistoManager::kSrcNames[HistoManager::kNSrc] = {
  "primary", "unknown", "other",
  // target cell: the filling first, then what encloses it
  "TargetMidCup", "TargetCupM", "CupFlange", "CupFoil", "CupLid",
  "TargetTopCup", "TargetBotCup",
  // ladder and fasteners
  "SolidLadderBase", "SolidLadderSide", "ScrewHead", "ScrewShank",
  // cryostat
  "NoseLHe", "Nose", "AlCover",
  // NMR coils
  "NMRcoil1", "NMRcoil2", "NMRcoil3",
  "NMRcoilT1", "NMRcoilT2", "NMRcoilT3",
  "NMRcoilB1", "NMRcoilB2", "NMRcoilB3",
  // magnet
  "StDisc", "StCover",
  // hall
  "HornLogical", "IronShield", "DiagSupport",
  "RailBase", "RailSide", "ConcreteShield",
  // the counter assembly -- kept contiguous, but IsCounterSrc matches by name
  "Lumi", "LumiPad", "LumiFoam", "LumiShield", "LumiDivider",
  "LumiPMT", "LumiPMTWindow",
  "World"
};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

G4int HistoManager::SrcIndex(const G4String& volumeName) const
{
  if (fSrcIndexCache.empty()) {
    for (G4int i = 0; i < kNSrc; ++i) fSrcIndexCache[G4String(kSrcNames[i])] = i;

    // The counter assembly, by name rather than by index, so reordering
    // kSrcNames cannot silently change what counts as "inside the counter".
    static const char* const kCounterVols[] = {
      "Lumi", "LumiPad", "LumiFoam", "LumiShield", "LumiDivider",
      "LumiPMT", "LumiPMTWindow" };
    const G4int nCounterVols = sizeof(kCounterVols)/sizeof(kCounterVols[0]);

    fSrcIsCounter.assign(kNSrc, false);
    for (G4int j = 0; j < nCounterVols; ++j)
      for (G4int i = 0; i < kNSrc; ++i)
        if (G4String(kSrcNames[i]) == G4String(kCounterVols[j]))
          fSrcIsCounter[i] = true;
  }

  // Called once per track, and the secondaries of one interaction are all born
  // in the same volume and registered back to back, so a one-entry memo takes
  // most of the traffic off the map.
  if (fSrcLastIdx >= 0 && volumeName == fSrcLastName) return fSrcLastIdx;

  std::map<G4String, G4int>::const_iterator it = fSrcIndexCache.find(volumeName);
  if (it != fSrcIndexCache.end()) {
    fSrcLastName = volumeName;
    fSrcLastIdx  = it->second;
    return it->second;
  }
  fSrcUnmapped.insert(volumeName);
  return 2;                            // "other"
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

G4int HistoManager::GetGeneration(G4int trackID) const
{
  if (trackID < 0 || trackID >= (G4int)fTrackGen.size()) return -1;
  return fTrackGen[trackID];
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

G4bool HistoManager::IsCounterSrc(G4int srcIndex) const
{
  if (srcIndex < 0 || srcIndex >= (G4int)fSrcIsCounter.size()) return false;
  return fSrcIsCounter[srcIndex];
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::RegisterTrackOrigin(G4int trackID, G4int parentID,
                                       const G4String& originVolume)
{
  if (trackID < 0) return;
  if ((G4int)fTrackAncestor.size() <= trackID) fTrackAncestor.resize(trackID + 1, -2);
  if ((G4int)fTrackGen.size() <= trackID) fTrackGen.resize(trackID + 1, -1);
  if ((G4int)fTrackEntrant.size() <= trackID) fTrackEntrant.resize(trackID + 1, 0);

  if (parentID == 0) {
    fTrackAncestor[trackID] = -1;          // a primary; nothing has happened yet
    fTrackGen[trackID] = 0;
    fTrackEntrant[trackID] = 0;            // "primary": the proton itself
    return;
  }

  // Generation counts steps down the chain: a first-generation secondary is 1,
  // its daughter 2, and so on.  An unregistered parent is treated as a primary,
  // the same assumption the ancestor branch below makes.
  {
    const G4int pg = (parentID < (G4int)fTrackGen.size()) ? fTrackGen[parentID] : -1;
    fTrackGen[trackID] = (pg < 0) ? 1 : pg + 1;
  }

  // A track born outside the counter is itself the entrant.  One born inside
  // it -- a delta ray off something crossing the scintillator -- keeps whatever
  // its parent entered as, so the chain is followed back out of the assembly.
  {
    const G4int oidx = SrcIndex(originVolume);
    if (!IsCounterSrc(oidx)) {
      fTrackEntrant[trackID] = oidx;
    } else {
      fTrackEntrant[trackID] = (parentID < (G4int)fTrackEntrant.size())
                             ? fTrackEntrant[parentID] : 0;
    }
  }

  G4int parent = (parentID < (G4int)fTrackAncestor.size())
               ? fTrackAncestor[parentID] : -2;

  if (parent == -1 || parent == -2) {
    // Parent is a primary (or was never registered), so this track is a
    // first-generation secondary and was born where the primary interacted.
    // That vertex is the source we want to attribute the hit to.
    G4int idx = -1;
    for (size_t i = 0; i < fOriginNames.size(); ++i)
      if (fOriginNames[i] == originVolume) { idx = (G4int)i; break; }
    if (idx < 0) { fOriginNames.push_back(originVolume); idx = (G4int)fOriginNames.size() - 1; }
    fTrackAncestor[trackID] = idx;
  } else {
    fTrackAncestor[trackID] = parent;      // inherit down the shower
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

const G4String& HistoManager::GetAncestorOrigin(G4int trackID) const
{
  static const G4String kPrimary = "primary";
  static const G4String kUnknown = "unknown";
  if (trackID < 0 || trackID >= (G4int)fTrackAncestor.size()) return kUnknown;
  G4int idx = fTrackAncestor[trackID];
  if (idx == -1) return kPrimary;
  if (idx < 0 || idx >= (G4int)fOriginNames.size()) return kUnknown;
  return fOriginNames[idx];
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::BeginOfEvent()
{
  fTrackAncestor.clear();   // track IDs restart each event
  fTrackGen.clear();        // same indexing, same lifetime
  fTrackEntrant.clear();
  fEdepEvt = 0.0;
  fEdepEM  = 0.0;
  fEdepPI  = 0.0;
  fEdepP   = 0.0;

  fNsec = 0;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::EndOfEvent()
{
  fEdepSum  += fEdepEvt;
  fEdepSum2 += fEdepEvt*fEdepEvt;
  fHisto->Fill(21,fEdepEvt/fPrimaryKineticEnergy,1.0);
  fHisto->Fill(22,fEdepEM/fPrimaryKineticEnergy,1.0);
  fHisto->Fill(23,fEdepPI/fPrimaryKineticEnergy,1.0);
  fHisto->Fill(24,fEdepP/fPrimaryKineticEnergy,1.0);
  fHisto->Fill(25, fNsec, 1.0);
  fHisto->Fill(26, static_cast<G4double>(fNsecThisEvent), 1.0);

  if (fDetailedOutput && fH1evt) {
    fH1evt->Fill(1);
    if (fNsec == 0) fH1evt->Fill(2);
  }

  // One row per RF bucket, whatever the output mode.
  if (fLumiTree) { fLumiTree->Fill(); }
  ResetBucket();
}

// Cleared after the row is written, not at the start of the event:
// PrimaryGeneratorAction::GeneratePrimaries runs before BeginOfEventAction,
// so the protons of a bucket are counted before the event formally begins and
// a reset in BeginOfEvent would throw them away.
void HistoManager::ResetBucket()
{
  fb_bucket_id = -1;
  fb_n_proton  = 0;
  fb_target_edep = 0.0f;
  for (G4int i = 0; i < kNPmt; ++i) {
    fb_pmt_edep[i] = 0.0f;
    fb_pmt_edep_tgt[i] = 0.0f;
    fb_pmt_nhit[i] = 0;
  }
  for (G4int k = 0; k < kNSrc; ++k)
    for (G4int i = 0; i < kNPmt; ++i) {
      fb_pmt_edep_anc[k][i] = 0.0f;
      fb_pmt_edep_org[k][i] = 0.0f;
      fb_pmt_edep_ent[k][i] = 0.0f;
    }
  for (G4int g = 0; g < kNGen; ++g)
    for (G4int i = 0; i < kNPmt; ++i) fb_pmt_edep_gen[g][i] = 0.0f;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::ScoreNewTrack(const G4Track* track)
{
  const G4ParticleDefinition* pd = track->GetDefinition();
  G4String name = pd->GetParticleName();
  G4double e = track->GetKineticEnergy();

  // Primary track
  if(0 == track->GetParentID()) {

    fNevt++;
    fPrimaryKineticEnergy = e;
    fPrimaryDef = pd;
    G4ThreeVector dir = track->GetMomentumDirection();
    if(1 < fVerbose) 
      G4cout << "### Primary " << name 
             << " kinE(MeV)= " << e/MeV
             << "; m(MeV)= " << pd->GetPDGMass()/MeV
             << "; pos(mm)= " << track->GetPosition()/mm 
             << ";  dir= " << track->GetMomentumDirection() 
             << G4endl;

    // Secondary track
  } else {
    if(1 < fVerbose) 
      G4cout << "=== Secondary " << name 
             << " kinE(MeV)= " << e/MeV
             << "; m(MeV)= " << pd->GetPDGMass()/MeV
             << "; pos(mm)= " << track->GetPosition()/mm 
             << ";  dir= " << track->GetMomentumDirection() 
             << G4endl;
    e = std::log10(e/MeV);
    if(pd == G4Gamma::Gamma()) {
      fNgam++;
      fHisto->Fill(1,e,1.0);
    } else if ( pd == G4Electron::Electron()) {
      fNelec++;
      fHisto->Fill(2,e,1.0);
    } else if ( pd == G4Positron::Positron()) {
      fNposit++;
      fHisto->Fill(3,e,1.0);
    } else if ( pd == G4Proton::Proton()) {
      fNproton++;
      fHisto->Fill(4,e,1.0);
    } else if ( pd == G4Neutron::Neutron()) {
      fNneutron++;
      fHisto->Fill(5,e,1.0);
    } else if ( pd == G4AntiProton::AntiProton()) {
      fNaproton++;
    } else if ( pd == G4PionPlus::PionPlus() ) {
      fNcpions++;
      fHisto->Fill(6,e,1.0);
      fHisto->Fill(19,e,1.0);
    } else if ( pd == G4PionMinus::PionMinus()) {
      fNcpions++;
      fHisto->Fill(6,e,1.0);
      fHisto->Fill(20,e,1.0);
    } else if ( pd == G4PionZero::PionZero()) {
      fNpi0++;
      fHisto->Fill(7,e,1.0);
    } else if ( pd == G4KaonPlus::KaonPlus() || 
                pd == G4KaonMinus::KaonMinus()) {
      fNkaons++;
      fHisto->Fill(8,e,1.0);
    } else if ( pd == G4KaonZeroShort::KaonZeroShort() || 
                pd == G4KaonZeroLong::KaonZeroLong()) {
      fNkaons++;
      fHisto->Fill(9,e,1.0);
    } else if ( pd == G4Deuteron::Deuteron() || pd == G4Triton::Triton()) {
      fNdeut++;
      fHisto->Fill(10,e,1.0);
    } else if ( pd == G4He3::He3() || pd == G4Alpha::Alpha()) {
      fNalpha++;
      fHisto->Fill(11,e,1.0);
    } else if ( pd->GetParticleType() == "nucleus") {
      fNions++;
      fHisto->Fill(12,e,1.0);
    } else if ( pd == G4MuonPlus::MuonPlus() || 
                pd == G4MuonMinus::MuonMinus()) {
      fNmuons++;
      fHisto->Fill(13,e,1.0);    
    }

    if (track->GetParentID() != 0 && IsHadron(track->GetDefinition())
        /*pd != G4Electron::Electron() &&
        pd != G4Positron::Positron() &&
        pd != G4MuonPlus::MuonPlus() &&
        pd != G4MuonMinus::MuonMinus()*/ ) {
      fNsec++;

      fNsecThisEvent++;
      // G4double e = track->GetKineticEnergy();
      //G4ThreeVector pos = track->GetPosition();
      G4ThreeVector mom = track->GetMomentum();
      fb_pID = pd->GetPDGEncoding();
      fb_ke  = track->GetKineticEnergy();
      fb_px  = mom.x();
      fb_py  = mom.y();
      fb_pz  = mom.z();
      if (fDetailedOutput) { fTree->Fill(); }
    }
  }

}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void HistoManager::RecordTrack(const G4Track* track)
{
  const G4ParticleDefinition* pd = track->GetDefinition();
  G4int par = track->GetParentID();
  // Record only secondary tracks (ParentID != 0)
  if (par == 0) return;
  G4int pid = pd->GetPDGEncoding();
  //G4int par = track->GetParentID();
  G4double       ke0 = track->GetVertexKineticEnergy();
  G4ThreeVector pos0 = track->GetVertexPosition();
  G4ThreeVector mom0 = track->GetVertexMomentumDirection();
  mom0 *= sqrt(ke0*ke0 + 2*G4Proton::Proton()->GetPDGMass()*ke0);
  // removed for now if (ke0 < 1*GeV) return; // 10*GeV

  const G4Step*         step = track->GetStep();
  const G4StepPoint* sp_pre  = step->GetPreStepPoint();
  //const G4StepPoint* sp_post = step->GetPostStepPoint();
  G4double       ke1 = sp_pre->GetKineticEnergy();
  G4ThreeVector mom1 = sp_pre->GetMomentum();
  G4ThreeVector pos1 = track->GetPosition(); // = sp_post->GetPosition();
  fb_pID = pid;  //->GetPDGEncoding();
  fb_par  = par;
  fb_ke0  = ke0;
  fb_px0  = mom0.x();
  fb_py0  = mom0.y();
  fb_pz0  = mom0.z();
  fb_x0   = pos0.x();
  fb_y0   = pos0.y();
  fb_z0   = pos0.z();
  fb_ke1  = ke1;
  fb_px1  = mom1.x();
  fb_py1  = mom1.y();
  fb_pz1  = mom1.z();
  fb_x1   = pos1.x();
  fb_y1   = pos1.y();
  fb_z1   = pos1.z();

  const G4VProcess* proc = track->GetCreatorProcess();
  if (proc) {
    fb_proc      = proc->GetProcessType();
    fb_proc_sub  = proc->GetProcessSubType();
    fb_proc_name = proc->GetProcessName();
  } else {
    fb_proc      = -1;
    fb_proc_sub  = -1;
    fb_proc_name = "";
  }

#if ENABLE_TREE2
  fTree2->Fill();
#endif
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void HistoManager::RecordStep(const G4Step* step)
{
  G4Track* track = step->GetTrack();
   G4int par = track->GetParentID();
   //Record only steps of secondary particles
   if (par == 0) return;
  G4int   trk_id = track->GetTrackID();
  if (trk_id != 1) return;

  G4ParticleDefinition* particle = track->GetDefinition();
  if (particle != G4Proton::Proton()) { // return;
    G4cout << "Not proton in RecordStep().  Unexpected!!" << G4endl;
    return;
  }
  //G4double stepLength = step->GetStepLength();
  G4int trk_st = track->GetTrackStatus();
  
  const G4StepPoint* sp_pre = step->GetPreStepPoint();
  G4double       ke0 = sp_pre->GetKineticEnergy();
  G4ThreeVector pos0 = sp_pre->GetPosition();
  G4ThreeVector mom0 = sp_pre->GetMomentum();

  //if (ke0 < 10*GeV) return;

  const G4StepPoint* sp_post = step->GetPostStepPoint();
  const G4VProcess*     proc = sp_post->GetProcessDefinedStep();
  G4double               ke1 = sp_post->GetKineticEnergy();
  //G4ThreeVector mom1 = sp_post->GetMomentum();
  //G4StepStatus stepStatus    = sp_post->GetStepStatus();
  //G4bool transmit = (stepStatus==fGeomBoundary || stepStatus==fWorldBoundary);
  //if (transmit) return;

  fb_trk_st = trk_st;
  fb_ke0    = ke0;
  fb_px0    = mom0.x();
  fb_py0    = mom0.y();
  fb_pz0    = mom0.z();
  fb_x0     = pos0.x();
  fb_y0     = pos0.y();
  fb_z0     = pos0.z();
  fb_ke1    = ke1;
  if (proc) {
    fb_proc      = proc->GetProcessType();
    fb_proc_sub  = proc->GetProcessSubType();
    fb_proc_name = proc->GetProcessName();
  } else {
    fb_proc      = -1;
    fb_proc_sub  = -1;
    fb_proc_name = "";
  }

#if ENABLE_TREE3
  fTree3->Fill();
#endif
}

void HistoManager::AddTargetStep(const G4Step* step)
{
  fNstep++;
  G4double fEdep = step->GetTotalEnergyDeposit();
  if(1 < fVerbose) {
    G4cout << "TargetSD::ProcessHits: beta1= " 
           << step->GetPreStepPoint()->GetVelocity()/c_light
           << "  beta2= " << step->GetPostStepPoint()->GetVelocity()/c_light
           << " weight= " << step->GetTrack()->GetWeight() 
           << G4endl;
  }
  if(fEdep >= DBL_MIN) { 
    const G4Track* track = step->GetTrack();

    G4ThreeVector pos = 
      (step->GetPreStepPoint()->GetPosition() +
       step->GetPostStepPoint()->GetPosition())*0.5;

    G4double z = pos.z() - fAbsZ0;

    // scoring
    fEdepEvt += fEdep;
    fb_target_edep += fEdep/MeV;
    fHisto->Fill(0,z,fEdep);
    const G4ParticleDefinition* pd = track->GetDefinition();

    // Fill volume-specific histograms for Target (indices 27-36 for histograms "28"-"37")
    fHisto->Fill(27, fEdep/MeV, 1.0);  // Energy deposit in Target (histogram "28")
    fHisto->Fill(29, pos.x()/mm, 1.0); // X position in Target (histogram "30")
    fHisto->Fill(30, pos.y()/mm, 1.0); // Y position in Target (histogram "31")
    fHisto->Fill(31, pos.z()/mm, 1.0); // Z position in Target (histogram "32")
    G4double radial = std::sqrt(pos.x()*pos.x() + pos.y()*pos.y());
    fHisto->Fill(35, radial/mm, 1.0);  // Radial position in Target (histogram "36")

    // Fill tree4 for detailed analysis
    fb_event_id = fCurrentEventID;  // Store event ID for coincidence analysis
    fb_track_id  = track->GetTrackID();
    fb_parent_id = track->GetParentID();
    fb_origin_volume = track->GetLogicalVolumeAtVertex()
                     ? track->GetLogicalVolumeAtVertex()->GetName() : "unknown";
    fb_ancestor_volume = GetAncestorOrigin(fb_track_id);
    fb_volume_id = 0;  // 0 = Target
    fb_particle_id = pd->GetPDGEncoding();
    fb_pmt_id = 0;  // 0 = not a PMT (this is target)
    fb_edep = fEdep/MeV;
    fb_hit_x = pos.x()/mm;
    fb_hit_y = pos.y()/mm;
    fb_hit_z = pos.z()/mm;
    fb_hit_ke = track->GetKineticEnergy()/MeV;
    fb_volume_name = "Target";
    fb_particle_name = pd->GetParticleName();
    if (fDetailedOutput) { fTree4->Fill(); }

    if(pd == G4Gamma::Gamma() || pd == G4Electron::Electron()
       || pd == G4Positron::Positron()) {
      fEdepEM += fEdep;
    } else if ( pd == G4PionPlus::PionPlus() ||
                pd == G4PionMinus::PionMinus()) {
      fEdepPI += fEdep;
    } else if ( pd == G4Proton::Proton() ||
                pd == G4AntiProton::AntiProton()) {
      fEdepP  += fEdep;
    }

    if(1 < fVerbose) {
      G4cout << "HistoManager::AddEnergy: e(keV)= " << fEdep/keV
             << "; z(mm)= " << z/mm
             << "; step(mm)= " << step->GetStepLength()/mm
             << " by " << pd->GetParticleName()
             << " E(MeV)= " << track->GetKineticEnergy()/MeV
             << G4endl;
    }
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::AddLumiStep(const G4Step* step)
{
  G4double fEdep = step->GetTotalEnergyDeposit();
  if(fEdep >= DBL_MIN) {
    const G4Track* track = step->GetTrack();
    const G4ParticleDefinition* pd = track->GetDefinition();

    G4ThreeVector pos =
      (step->GetPreStepPoint()->GetPosition() +
       step->GetPostStepPoint()->GetPosition())*0.5;

    // Extract PMT copy number (1-4) from the physical volume
    G4int copyNo = step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber();

    // Per-bucket sums for lumi.root.  copyNo is 1..4 for B1..B4.
    const G4int ipmt = copyNo - 1;
    if (ipmt >= 0 && ipmt < kNPmt) {
      fb_pmt_edep[ipmt] += fEdep/MeV;
      fb_pmt_nhit[ipmt] += 1;
      if (GetAncestorOrigin(track->GetTrackID()) == "TargetMidCup") {
        fb_pmt_edep_tgt[ipmt] += fEdep/MeV;
      }

      // Same energy, split three ways.  edep_anc asks which volume started the
      // chain, edep_org which volume the depositing track itself was born in,
      // edep_gen how far down the chain it is.  Summing any one of them over its
      // first index reproduces edep[ipmt].
      const G4double eMeV = fEdep/MeV;
      fb_pmt_edep_anc[SrcIndex(GetAncestorOrigin(track->GetTrackID()))][ipmt] += eMeV;

      const G4LogicalVolume* lvVtx = track->GetLogicalVolumeAtVertex();
      fb_pmt_edep_org[SrcIndex(lvVtx ? lvVtx->GetName()
                                     : G4String("unknown"))][ipmt] += eMeV;

      const G4int tid = track->GetTrackID();
      fb_pmt_edep_ent[(tid >= 0 && tid < (G4int)fTrackEntrant.size())
                      ? fTrackEntrant[tid] : 1][ipmt] += eMeV;

      const G4int gen = GetGeneration(track->GetTrackID());
      const G4int gBin = (gen < 0) ? kNGen - 1
                                   : (gen >= kNGen - 1 ? kNGen - 1 : gen);
      fb_pmt_edep_gen[gBin][ipmt] += eMeV;
      fHisto->Fill(37 + ipmt, fEdep/MeV, 1.0);   // h38..h41, B1..B4
    }

    // Fill volume-specific histograms for Lumi (indices 27-36 for histograms "28"-"37")
    fHisto->Fill(28, fEdep/MeV, 1.0);  // Energy deposit in Lumi (histogram "29")
    fHisto->Fill(32, pos.x()/mm, 1.0); // X position in Lumi (histogram "33")
    fHisto->Fill(33, pos.y()/mm, 1.0); // Y position in Lumi (histogram "34")
    fHisto->Fill(34, pos.z()/mm, 1.0); // Z position in Lumi (histogram "35")
    G4double radial = std::sqrt(pos.x()*pos.x() + pos.y()*pos.y());
    fHisto->Fill(36, radial/mm, 1.0);  // Radial position in Lumi (histogram "37")

    // Fill tree4 for detailed analysis WITH PMT ID
    fb_event_id = fCurrentEventID;  // Store event ID for coincidence analysis
    fb_track_id  = track->GetTrackID();
    fb_parent_id = track->GetParentID();
    fb_origin_volume = track->GetLogicalVolumeAtVertex()
                     ? track->GetLogicalVolumeAtVertex()->GetName() : "unknown";
    fb_ancestor_volume = GetAncestorOrigin(fb_track_id);
    fb_volume_id = 1;  // 1 = Lumi
    fb_particle_id = pd->GetPDGEncoding();
    fb_pmt_id = copyNo;  // PMT number (1-4) for coincidence studies
    fb_edep = fEdep/MeV;
    fb_hit_x = pos.x()/mm;
    fb_hit_y = pos.y()/mm;
    fb_hit_z = pos.z()/mm;
    fb_hit_ke = track->GetKineticEnergy()/MeV;
    fb_volume_name = "Lumi";
    fb_particle_name = pd->GetParticleName();
    if (fDetailedOutput) { fTree4->Fill(); }

    if(1 < fVerbose) {
      G4cout << "HistoManager::AddLumiStep: e(MeV)= " << fEdep/MeV
             << "; PMT=" << copyNo
             << "; pos(mm)= (" << pos.x()/mm << "," << pos.y()/mm << "," << pos.z()/mm << ")"
             << " by " << pd->GetParticleName()
             << " E(MeV)= " << track->GetKineticEnergy()/MeV
             << G4endl;
    }
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::AddLeakingParticle(const G4Track* track)
{
  const G4ParticleDefinition* pd = track->GetDefinition(); 
  G4double e = std::log10(track->GetKineticEnergy()/MeV);

  G4ThreeVector pos = track->GetPosition();
  G4ThreeVector dir = track->GetMomentumDirection();
  G4double x = pos.x();
  G4double y = pos.y();
  G4double z = pos.z();
 
  G4bool isLeaking = false;

  // Forward 
  if(z > -fAbsZ0 && dir.z() > 0.0) {
    isLeaking = true;
    if(pd == G4Neutron::Neutron()) {
      ++fNneu_forw;
      fHisto->Fill(15,e,1.0);
    } else isLeaking = true;

    // Backward
  } else if (z < fAbsZ0 && dir.z() < 0.0) {
    isLeaking = true;
    if(pd == G4Neutron::Neutron()) {
      ++fNneu_back;
      fHisto->Fill(16,e,1.0);
    } else isLeaking = true;

    // Side
  } else if (std::abs(z) <= -fAbsZ0 && x*dir.x() + y*dir.y() > 0.0) {
    isLeaking = true;
    if(pd == G4Neutron::Neutron()) {
      ++fNneu_leak;
      fHisto->Fill(14,e,1.0);
    } else isLeaking = true;
  }

  // protons and pions
  if(isLeaking) {
    if(pd == G4Proton::Proton()) {
      fHisto->Fill(17,e,1.0);
      ++fNprot_leak;
    } else if (pd == G4PionPlus::PionPlus() || 
               pd == G4PionMinus::PionMinus()) {
      fHisto->Fill(18,e,1.0);
      ++fNpiofNleak;
    }
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::SetVerbose(G4int val)        
{
  fVerbose = val; 
  fHisto->SetVerbose(val);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::RecordPrimaryParticle(G4double energy, G4int pdg_id, G4int event_id)
{
  // Record TRUE primary particle from PrimaryGeneratorAction
  fb_primary_pdg = pdg_id;
  fb_primary_energy = energy / GeV;  // Convert to GeV
  fb_primary_event_id = event_id;
  fb_bucket_id = event_id;
  fb_n_proton += 1;

  // Calculate momentum (assuming along -Z direction as in PrimaryGeneratorAction)
  G4double mass = 0.938272;  // Proton mass in GeV
  G4double p_total = sqrt(energy*energy - mass*mass*GeV*GeV) / GeV;  // Total momentum in GeV

  fb_primary_px = 0.0;
  fb_primary_py = 0.0;
  fb_primary_pz = -p_total;  // Along -Z as configured in macro

  if (fDetailedOutput) { fTreePrimary->Fill(); }

  if(fVerbose > 1) {
    G4cout << "HistoManager::RecordPrimaryParticle: "
           << "Event " << event_id
           << ", PDG=" << pdg_id
           << ", Energy=" << energy/GeV << " GeV"
           << ", Pz=" << fb_primary_pz << " GeV/c"
           << G4endl;
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void HistoManager::Fill(G4int id, G4double x, G4double w)
{
  fHisto->Fill(id, x, w);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
