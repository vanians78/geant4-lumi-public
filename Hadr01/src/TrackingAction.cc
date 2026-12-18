// Taken from Hadr04
#include "TrackingAction.hh"
#include "HistoManager.hh"
#include "G4RunManager.hh"
#include "G4Track.hh"
#include "G4SystemOfUnits.hh"
#include "G4Proton.hh"
#include "G4LogicalVolume.hh"
using namespace std;
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

TrackingAction::TrackingAction()
  : G4UserTrackingAction()
  , fNbStep1(0)
  , fNbStep2(0)
  , fTrackLen1(0.)
  , fTrackLen2(0.)
  , fTime1(0.)
  , fTime2(0.)
{ }

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void TrackingAction::PreUserTrackingAction(const G4Track* track)
{
  // Record where each track's shower began, so a monitor hit can be attributed
  // to the volume the primary first interacted in rather than to whichever
  // volume the last shower product happened to be created in.  This runs once
  // per track, before it is transported, which is when the vertex volume is
  // available and the parent has already been registered.
  const G4LogicalVolume* lv = track->GetLogicalVolumeAtVertex();
  HistoManager::GetPointer()->RegisterTrackOrigin(
      track->GetTrackID(), track->GetParentID(),
      lv ? lv->GetName() : G4String("unknown"));

//  fNbStep1 = fNbStep2 = 0;
//  fTrackLen1 = fTrackLen2 = 0.;
//  fTime1 = fTime2 = 0.;

//  const G4ParticleDefinition* pd = track->GetDefinition();
//  if (pd != G4Proton::Proton()) return;
//  G4int         trk = track->GetTrackID();
//  G4int         par = track->GetParentID();
//  G4double       ke = track->GetKineticEnergy();  
//  G4double   ke_vtx = track->GetVertexKineticEnergy();
//  G4ThreeVector mom = track->GetMomentum();
//  G4ThreeVector pos0 = track->GetVertexPosition();
//  G4ThreeVector pos1 = track->GetPosition();
//  cout << "Pre : " << trk << " " << par << " " << ke_vtx << " " << pos0.z() << " " << ke << " "<< pos1.z() << " " << mom.z() << endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

//void TrackingAction::UpdateTrackInfo(G4double ekin,G4double trackl,
//                                     G4double time)
//{
//  const G4double thermal = 1*eV;
//  if (ekin > thermal) {
//    fNbStep1++; fTrackLen1 = trackl; fTime1 = time;    
//  } else {
//    fNbStep2++; fTrackLen2 = trackl - fTrackLen1; fTime2 = time - fTime1;  
//  }
//}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void TrackingAction::PostUserTrackingAction(const G4Track* track)
{
//  const G4ParticleDefinition* pd = track->GetDefinition();
//  if (pd != G4Proton::Proton()) return;
//
//  G4int trk = track->GetTrackID();
//  G4int par = track->GetParentID();
//  if (par != 0) return;
//
//  const G4Step* step = track->GetStep();
//  const G4StepPoint* sp0 = step->GetPreStepPoint();
//  const G4StepPoint* sp1 = step->GetPostStepPoint();
//
//  G4double sp0_ke = sp0->GetKineticEnergy();
//  G4double sp1_ke = sp1->GetKineticEnergy();
//  G4ThreeVector sp0_mom = sp0->GetMomentum();
//  G4ThreeVector sp1_mom = sp1->GetMomentum();
//  G4ThreeVector sp0_pos = sp0->GetPosition();
//  G4ThreeVector sp1_pos = sp1->GetPosition();
//
//  G4double       ke0 = track->GetVertexKineticEnergy();
//  G4double       ke1 = track->GetKineticEnergy();  
//  G4ThreeVector  mom = track->GetMomentum();
//  G4ThreeVector pos0 = track->GetVertexPosition();
//  G4ThreeVector pos1 = track->GetPosition();
//  cout << "Post: " << trk << " " << par << " | " << ke0 << " " << pos0.z() << " | " 
//       << ke1 << " "<< pos1.z() << " " << mom.z() << " | "
//       << sp0_ke << " " << sp0_pos.z() << " " << sp0_mom.z() << " | "
//       << sp1_ke << " " << sp1_pos.z() << " " << sp1_mom.z() << " | "
//       << endl;

  auto hm = HistoManager::GetPointer();
  hm->RecordTrack(track);



 // keep only primary neutron
 //
// G4int trackID = track->GetTrackID();
// if (trackID > 1) return;
// 
// Run* run 
//    = static_cast<Run*>(
//        G4RunManager::GetRunManager()->GetNonConstCurrentRun()); 
// run->SumTrackLength(fNbStep1,fNbStep2,fTrackLen1,fTrackLen2,fTime1,fTime2);
// 
// // histograms
// //
// G4AnalysisManager* analysisManager = G4AnalysisManager::Instance();
// analysisManager->FillH1(1,fNbStep1);
// analysisManager->FillH1(2,fTrackLen1);
// analysisManager->FillH1(3,fTime1); 
// analysisManager->FillH1(4,fNbStep2);
// analysisManager->FillH1(5,fTrackLen2);
// analysisManager->FillH1(6,fTime2);     
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

