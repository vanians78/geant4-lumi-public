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
/// \file hadronic/Hadr01/include/HistoManager.hh
/// \brief Definition of the HistoManager class
//
// $Id: HistoManager.hh 73016 2013-08-15 08:59:51Z gcosmo $
//
//---------------------------------------------------------------------------
//
// ClassName:   HistoManager
//
// Description: Singleton class to hold parameters and build histograms.
//              User cannot access to the constructor.
//              The pointer of the only existing object can be got via
//              HistoManager::GetPointer() static method.
//              The first invokation of this static method makes
//              the singleton object.
//
// Author:      V.Ivanchenko 27/09/00
//
// Modified:
// 04.06.2006 Adoptation of Hadr01 (V.Ivanchenko)
// 03.10.2006 Add csFlag (V.Ivanchenko)
// 16.11.2006 Add beamFlag (V.Ivanchenko)
//
//----------------------------------------------------------------------------
//

#ifndef HistoManager_h
#define HistoManager_h 1

#include "globals.hh"
#include <map>
#include <set>
#include <vector>
#include "G4Material.hh"
#include "G4Element.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

class TFile;
class TH1;
class TTree;
class Histo;
class G4Track;
class G4Step;
class G4ParticleDefinition;

class HistoManager
{
public:

  static HistoManager* GetPointer();

private:

  HistoManager();

public: 

  ~HistoManager();

  void bookHisto();

  void BeginOfRun();
  void EndOfRun();
  void BeginOfEvent();

  // Ancestry of secondaries.  origin_volume records where a track itself was
  // created, which for shower products is the detector they were made in --
  // 68% of monitor hits report "Lumi" simply because a photon converted there.
  // To attribute a hit to its source you need the volume where the primary
  // first interacted, which is what these two track.  Called from
  // TrackingAction as each track begins.
  void RegisterTrackOrigin(G4int trackID, G4int parentID,
                           const G4String& originVolume);

  // Index of a volume name in kSrcNames; 2 ("other") for anything unlisted,
  // which is also reported once per name at end of run.
  G4int SrcIndex(const G4String& volumeName) const;
  G4int GetGeneration(G4int trackID) const;
  G4bool IsCounterSrc(G4int srcIndex) const;
  const G4String& GetAncestorOrigin(G4int trackID) const;
  void EndOfEvent();
  void Fill(G4int id, G4double x, G4double w);

  void ScoreNewTrack(const G4Track*);
  void RecordTrack(const G4Track*);
  void RecordStep(const G4Step*);
  void AddTargetStep(const G4Step*);
  void AddLumiStep(const G4Step*);
  void AddLeakingParticle(const G4Track*);
  void RecordPrimaryParticle(G4double energy, G4int pdg_id, G4int event_id);
  void SetCurrentEventID(G4int event_id) { fCurrentEventID = event_id; }

  void SetVerbose(G4int val);        

  // Detailed output writes tree.root: every hit in the target and the
  // monitors, every secondary, every primary.  That is 6.3 MB per RF bucket,
  // so it is for low-statistics diagnostic runs only.  The per-bucket summary
  // in lumi.root is written either way and is what production runs keep.
  void SetDetailedOutput(G4bool val) { fDetailedOutput = val; }
  G4bool DetailedOutput() const      { return fDetailedOutput; }

private:
  void ResetBucket();
public:

  inline void SetTargetLength(G4double val)            {fLength  = val;};
  inline void SetLumiLength(G4double val)            {fLumiLength  = val;};
  inline void SetNumberOfSlices(G4int val)             {fNSlices = val;};
  inline void SetNumberOfBinsE(G4int val)              {fNBinsE  = val;};
  inline void SetDefaultBeamPositionFlag(G4bool f)     {fBeamFlag = f;};        
  inline void SetMaxEnergyDeposit(G4double val)        {fEdepMax = val;};

  inline G4double Length()         const               {return fLength;};
  inline G4double LumiLength()         const               {return fLumiLength;};
  inline G4bool   DefaultBeamPosition() const          {return fBeamFlag;};
  inline G4int    NumberOfSlices() const               {return fNSlices;};
  inline G4int    GetVerbose()     const               {return fVerbose;};

private:

  static HistoManager* fManager;

  const G4ParticleDefinition* fPrimaryDef;
  const G4ParticleDefinition* fNeutron;
  bool IsHadron(const G4ParticleDefinition* pd);
  

  G4double fEdepMax;
  G4double fEdepEvt;
  G4double fEdepEM;
  G4double fEdepPI;
  G4double fEdepP;
  G4double fEdepSum;
  G4double fEdepSum2;
  G4double fLength;
  G4double fLumiLength;
  G4double fAbsZ0;
  G4double fPrimaryKineticEnergy;
 
  G4int fVerbose;
  G4int fNBinsE;
  G4int fNSlices;

  G4int fNevt;
  G4int fNelec;
  G4int fNposit;
  G4int fNgam;
  G4int fNprot_leak;
  G4int fNpiofNleak;
  G4int fNcpions;
  G4int fNpi0;
  G4int fNkaons;
  G4int fNmuons;
  G4int fNions;
  G4int fNdeut;
  G4int fNalpha;
  G4int fNneutron;
  G4int fNproton;
  G4int fNaproton;
  G4int fNneu_forw;
  G4int fNneu_leak;
  G4int fNneu_back;
  G4int fNstep;
  G4int fNHisto;
  G4int fCurrentEventID;

  G4bool fBeamFlag;
  G4bool fHistoBooked;

  Histo* fHisto;

  G4int fNsec; // N of secondary particle
  G4int fNevtNoInt;
  TFile* fFile;

  // Per-bucket summary, written to lumi.root.  One Geant4 event is one RF
  // bucket of about 9830 protons, which is also the window the discriminator
  // and scaler see, so a row per event is a row per counting opportunity.
  // The four counter energies are stored rather than a coincidence flag:
  // the discriminator threshold is the unknown being measured, and keeping
  // the energies means it can be rescanned without re-running the beam.
  static const G4int kNPmt = 4;      // B1-B4, copy numbers 1..4

  // Source census.  Counter energy is split two ways over a fixed table of
  // every logical volume in the geometry: by where the chain that produced it
  // started (edep_anc, which generalises the old single edep_target) and by
  // where the particle that actually deposited was born (edep_org).  The two
  // differ whenever a shower migrates -- a proton interacting in the target
  // whose pion then showers in the magnet steel lands on TargetMidCup in
  // edep_anc and on StDisc in edep_org -- so the pair separates "the target
  // caused this" from "the target made this".
  //
  // The table is fixed at compile time on purpose.  A table discovered at run
  // time would number volumes in whatever order they first appeared, so the
  // same index would mean different volumes in different grid jobs and hadd
  // would silently add unlike columns together.
  static const G4int kNSrc = 42;
  static const G4int kNGen = 6;      // primary, gen 1..4, gen >=5
  static const char* const kSrcNames[kNSrc];
  G4bool fDetailedOutput;
  TFile* fLumiFile;
  TTree* fLumiTree;
  int   fb_bucket_id;
  int   fb_n_proton;                 // protons in this bucket, Poisson about 9830
  float fb_pmt_edep[kNPmt];          // MeV summed over the bucket, per counter
  float fb_pmt_edep_tgt[kNPmt];      // the part whose ancestor is the target
  int   fb_pmt_nhit[kNPmt];
  float fb_pmt_edep_anc[kNSrc][kNPmt];  // by where the chain started
  float fb_pmt_edep_org[kNSrc][kNPmt];  // by where the depositing track was born
  float fb_pmt_edep_ent[kNSrc][kNPmt];  // by what entered the counter assembly
  float fb_pmt_edep_gen[kNGen][kNPmt];  // by generation of the depositing track
  float fb_target_edep;              // MeV in the target over the bucket
  TH1* fH1evt;
  TTree* fTree;          // Secondary hadrons (RENAMED for clarity)
  TTree* fTree2;         // Secondary particle tracks
  TTree* fTree3;         // Tracking steps
  TTree* fTree4;         // Volume-specific hits
  TTree* fTreePrimary;   // TRUE primary particles (120 GeV protons)
  int fb_pID, fb_par;
  double fb_ke, fb_px, fb_py, fb_pz;

  // tree2
  double fb_ke0, fb_px0, fb_py0, fb_pz0, fb_x0, fb_y0, fb_z0;
  double fb_ke1, fb_px1, fb_py1, fb_pz1, fb_x1, fb_y1, fb_z1;
  int    fb_proc, fb_proc_sub;
  std::string fb_proc_name;

  // tree3
  int fb_trk_st;

  // adding new sec plot
  G4int fNsecThisEvent;

  // tree4 variables for volume-specific hits
  // Ancestor lookup.  Indexed by track ID, which Geant4 assigns densely from 1
  // within an event, so a vector costs 4 bytes per track where a map would
  // cost ~40 -- material when EM tracking puts ~10^6 tracks in an RF bucket.
  // Values index fOriginNames; -1 marks a primary.
  std::vector<G4int>    fTrackAncestor;
  std::vector<G4String> fOriginNames;

  // Generation of each track: 0 for a primary, parent + 1 otherwise.  Same
  // indexing and same lifetime as fTrackAncestor.
  std::vector<G4int>    fTrackGen;

  // Entrant volume: the nearest ancestor born outside the counter assembly.
  // edep_org is dominated by delta rays made inside the scintillator itself,
  // which says nothing about what crossed it; this walks back past them to the
  // volume that produced the particle that actually entered the counter.
  std::vector<G4int>    fTrackEntrant;

  // Name -> kSrcNames index, built on first use, and the names that were not
  // in the table.  Mutable so the lookup can stay const.
  mutable std::map<G4String, G4int> fSrcIndexCache;
  mutable std::set<G4String>        fSrcUnmapped;

  // True for the kSrcNames entries that are part of the counter assembly.
  mutable std::vector<bool>         fSrcIsCounter;

  // One-entry memo for SrcIndex, which runs once per track.
  mutable G4String                  fSrcLastName;
  mutable G4int                     fSrcLastIdx;

  int fb_volume_id;      // 0=Target, 1=Lumi
  int fb_particle_id;    // PDG ID
  int fb_pmt_id;         // PMT number (1-4) for luminosity monitor
  int fb_event_id;       // Event number for coincidence analysis
  int fb_track_id;       // G4 track ID, unique within an event
  int fb_parent_id;      // Parent track ID (0 = primary)
  std::string fb_origin_volume;    // Volume the track itself was created in
  std::string fb_ancestor_volume;  // Volume where its shower started
  double fb_edep;        // Energy deposit
  double fb_hit_x, fb_hit_y, fb_hit_z;  // Hit position
  double fb_hit_ke;      // Kinetic energy at hit
  std::string fb_volume_name;
  std::string fb_particle_name;

  // TreePrimary variables for TRUE primary particles
  int fb_primary_pdg;       // Primary particle PDG (2212 for protons)
  double fb_primary_energy; // Primary particle energy (120 GeV)
  int fb_primary_event_id;  // Event number
  double fb_primary_px, fb_primary_py, fb_primary_pz;  // Primary momentum
};

#endif
