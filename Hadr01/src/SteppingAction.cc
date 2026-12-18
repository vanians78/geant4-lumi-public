/// Taken from hadronic/Hadr03/src/SteppingAction.cc
#include "SteppingAction.hh"
#include "HistoManager.hh"
#include "G4ParticleTypes.hh"
#include "G4RunManager.hh"
#include "G4HadronicProcess.hh"



// #include "G4Step.hh"              // For G4Step
// #include "G4Track.hh"             // For G4Track and particle info
// #include "G4ParticleDefinition.hh"
// #include "G4Isotope.hh"
// #include "G4AnalysisManager.hh"
/*#include "G4Gamma.hh"
#include "G4Neutron.hh"
#include "G4Proton.hh"
#include "G4Deuteron.hh"
#include "G4Alpha.hh"*/
                           
SteppingAction::SteppingAction()
  : G4UserSteppingAction()
{
  ;
 }

SteppingAction::~SteppingAction()
{
  ;
 }

 void SteppingAction::UserSteppingAction(const G4Step* aStep)
 {
   auto hm = HistoManager::GetPointer();
   hm->RecordStep(aStep);

  // auto particleName = aStep->GetTrack()->GetDefinition()->GetParticleName();
  // auto volumeName = aStep->GetPreStepPoint()->GetPhysicalVolume()->GetName();

  // if (volumeName == "Lumi"  /*|| particleName == "pi+" */) {
  //       auto hm = HistoManager::GetPointer();
  //       hm->RecordStep(aStep);
  //   }
 
  //  // Get current track and process
  //  G4Track* track = aStep->GetTrack();
  //  const G4StepPoint* sp_pre  = aStep->GetPreStepPoint();
  //  const G4StepPoint* sp_post = aStep->GetPostStepPoint();
  //  const G4VProcess* process  = sp_post->GetProcessDefinedStep();
 
  //  // Get particle and its name
  //  const G4ParticleDefinition* particle = track->GetDefinition();
  //  G4String par_name = particle->GetParticleName();
 
  //  // Attempt to cast process to hadronic and get target isotope
  //  //const G4HadronicProcess* hproc = dynamic_cast<const G4HadronicProcess*>(process);
  //  G4HadronicProcess* hproc = dynamic_cast<G4HadronicProcess*>(const_cast<G4VProcess*>(process));

  //  G4String targetName = "unknown";
 
  //  if (hproc && hproc->GetTargetIsotope()) {
  //    const G4Isotope* target = hproc->GetTargetIsotope();
  //    if (target) targetName = target->GetName();
  //  }
 
  //  G4String nuclearChannel = par_name + " + " + targetName + " --> ";
 
  //  // Get analysis manager
  //  G4AnalysisManager* analysis = G4AnalysisManager::Instance();
 
  //  // Scattered primary
  //  if (track->GetTrackStatus() == fAlive) {
  //    G4double energy = sp_post->GetKineticEnergy();      
  //    G4ThreeVector momentum = sp_post->GetMomentum();
  //    // Optionally use these in your output or balance
  //    Q += energy;
  //    Pbalance += momentum;
  //  }  
   
  //  // Secondary loop
  //  const std::vector<const G4Track*>* secondaries = aStep->GetSecondaryInCurrentStep();  
  //  for (size_t lp = 0; lp < secondaries->size(); ++lp) {
  //    const G4Track* sec = (*secondaries)[lp];
  //    const G4ParticleDefinition* secPart = sec->GetDefinition(); 
  //    G4String name = secPart->GetParticleName();
  //    G4String type = secPart->GetParticleType();      
  //    G4double energy = sec->GetKineticEnergy();
 
  //    // Identify histogram index
  //    int ih = 0; 
  //    if      (secPart == G4Gamma::Gamma())       ih = 2;
  //    else if (secPart == G4Neutron::Neutron())   ih = 3;
  //    else if (secPart == G4Proton::Proton())     ih = 4;
  //    else if (secPart == G4Deuteron::Deuteron()) ih = 5;
  //    else if (secPart == G4Alpha::Alpha())       ih = 6;       
  //    else if (type == "nucleus")                 ih = 7;
  //    else if (type == "meson")                   ih = 8;
  //    else if (type == "baryon")                  ih = 9;
 
  //    // Fill energy histogram
  //    if (ih > 0) analysis->FillH1(ih, energy);
 
  //    // Fill A (mass number) if nucleus
  //    if (type == "nucleus") {
  //      G4int A = secPart->GetAtomicMass();
  //      analysis->FillH1(12, A);
  //    }
 
  //    // Add to energy-momentum balance
  //    G4ThreeVector momentum = sec->GetMomentum();
  //    Q        += energy;
  //    Pbalance += momentum;
 
  //    // Count particles
  //    std::map<const G4ParticleDefinition*, G4int> fParticleFlag;
  //    fParticleFlag[secPart]++;
  //  }
 
  //  // (Optional) Clear flags for this step
  //  fParticleFlag.clear();
 
  //  // Optionally abort event to save computation
  //  G4RunManager::GetRunManager()->AbortEvent();  
 }