/// Taken from hadronic/Hadr03/include/SteppingAction.hh
#ifndef SteppingAction_h
#define SteppingAction_h 1
#include "G4UserSteppingAction.hh"
#include "globals.hh"
#include "G4ThreeVector.hh"
#include <map>
class G4ParticleDefinition;

class SteppingAction : public G4UserSteppingAction
{
public:
  SteppingAction();
  ~SteppingAction();
  
  virtual void UserSteppingAction(const G4Step*);
  // void ResetEventBalance() { Q = 0.0; Pbalance = G4ThreeVector(0, 0, 0); }

  
private:
  std::map<G4ParticleDefinition*,G4int> fParticleFlag;  
  // G4double Q = 0.0;                // Accumulated energy of secondaries
  // G4ThreeVector Pbalance = G4ThreeVector(0, 0, 0);  // Accumulated momentum  
};

#endif
