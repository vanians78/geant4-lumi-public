#ifndef PRIMARY_GENERATOR_MESSENGER_HH
#define PRIMARY_GENERATOR_MESSENGER_HH

#include "G4UImessenger.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UIcmdWithADouble.hh"
#include "G4UIcmdWithABool.hh"

class PrimaryGeneratorAction;

class PrimaryGeneratorMessenger : public G4UImessenger {
  public:
    PrimaryGeneratorMessenger(PrimaryGeneratorAction*);
    virtual ~PrimaryGeneratorMessenger();

    virtual void SetNewValue(G4UIcommand*, G4String);

  private:
    PrimaryGeneratorAction* fAction;

    // Beam profile commands
    G4UIcmdWithADoubleAndUnit* fSigmaXCmd;
    G4UIcmdWithADoubleAndUnit* fSigmaYCmd;
    G4UIcmdWithAnInteger* fNumParticlesCmd;
    G4UIcmdWithADoubleAndUnit* fDivergenceCmd;

    // RF structure commands
    G4UIcmdWithABool* fUseRFStructureCmd;
    G4UIcmdWithADoubleAndUnit* fRFPeriodCmd;
    G4UIcmdWithADoubleAndUnit* fBunchLengthCmd;
    G4UIcmdWithADouble* fMeanProtonsPerBucketCmd;
    G4UIcmdWithADouble* fMomentumSpreadCmd;
};

#endif
