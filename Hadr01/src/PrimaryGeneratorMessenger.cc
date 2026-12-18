#include "PrimaryGeneratorMessenger.hh"
#include "PrimaryGeneratorAction.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UIcmdWithADouble.hh"
#include "G4UIcmdWithABool.hh"

PrimaryGeneratorMessenger::PrimaryGeneratorMessenger(PrimaryGeneratorAction* action)
  : fAction(action)
{
  // Beam spatial profile commands
  fSigmaXCmd = new G4UIcmdWithADoubleAndUnit("/beam/sigmaX", this);
  fSigmaXCmd->SetGuidance("Set the beam width in X (Gaussian sigma).");
  fSigmaXCmd->SetParameterName("sigmaX", false);
  fSigmaXCmd->SetUnitCategory("Length");
  fSigmaXCmd->SetDefaultValue(2.0);
  fSigmaXCmd->SetDefaultUnit("mm");

  fSigmaYCmd = new G4UIcmdWithADoubleAndUnit("/beam/sigmaY", this);
  fSigmaYCmd->SetGuidance("Set the beam width in Y (Gaussian sigma).");
  fSigmaYCmd->SetParameterName("sigmaY", false);
  fSigmaYCmd->SetUnitCategory("Length");
  fSigmaYCmd->SetDefaultValue(2.0);
  fSigmaYCmd->SetDefaultUnit("mm");

  fDivergenceCmd = new G4UIcmdWithADoubleAndUnit("/beam/divergence", this);
  fDivergenceCmd->SetGuidance("Set the beam angular divergence (Gaussian sigma).");
  fDivergenceCmd->SetParameterName("divergence", false);
  fDivergenceCmd->SetUnitCategory("Angle");
  fDivergenceCmd->SetDefaultValue(0.1);
  fDivergenceCmd->SetDefaultUnit("mrad");

  fNumParticlesCmd = new G4UIcmdWithAnInteger("/beam/POT", this);
  fNumParticlesCmd->SetGuidance("Set the number of particles on target (legacy mode only).");
  fNumParticlesCmd->SetParameterName("POT", false);

  // RF structure commands
  fUseRFStructureCmd = new G4UIcmdWithABool("/beam/useRFStructure", this);
  fUseRFStructureCmd->SetGuidance("Enable/disable RF bucket structure.");
  fUseRFStructureCmd->SetGuidance("true = RF structure mode, false = legacy mode");
  fUseRFStructureCmd->SetParameterName("useRF", false);
  fUseRFStructureCmd->SetDefaultValue(true);

  fRFPeriodCmd = new G4UIcmdWithADoubleAndUnit("/beam/rfPeriod", this);
  fRFPeriodCmd->SetGuidance("Set the RF bucket period (spacing between buckets).");
  fRFPeriodCmd->SetGuidance("Default: 18.8 ns for 53.104 MHz Main Injector RF");
  fRFPeriodCmd->SetParameterName("rfPeriod", false);
  fRFPeriodCmd->SetUnitCategory("Time");
  fRFPeriodCmd->SetDefaultValue(18.8);
  fRFPeriodCmd->SetDefaultUnit("ns");

  fBunchLengthCmd = new G4UIcmdWithADoubleAndUnit("/beam/bunchLength", this);
  fBunchLengthCmd->SetGuidance("Set the RMS bunch length within RF bucket.");
  fBunchLengthCmd->SetGuidance("Default 1 ns.  Buckets are 18.8 ns apart, so a sigma");
  fBunchLengthCmd->SetGuidance("above ~2 ns starts stamping protons into the wrong bucket.");
  fBunchLengthCmd->SetParameterName("bunchLength", false);
  fBunchLengthCmd->SetUnitCategory("Time");
  fBunchLengthCmd->SetDefaultValue(1.0);
  fBunchLengthCmd->SetDefaultUnit("ns");

  fMeanProtonsPerBucketCmd = new G4UIcmdWithADouble("/beam/meanProtonsPerBucket", this);
  fMeanProtonsPerBucketCmd->SetGuidance("Set mean number of protons per RF bucket (Poisson distributed).");
  fMeanProtonsPerBucketCmd->SetGuidance("Default: 9830 (gives 2.3e12 total over 234M buckets)");
  fMeanProtonsPerBucketCmd->SetParameterName("meanProtons", false);
  fMeanProtonsPerBucketCmd->SetDefaultValue(9830.0);

  fMomentumSpreadCmd = new G4UIcmdWithADouble("/beam/momentumSpread", this);
  fMomentumSpreadCmd->SetGuidance("Set relative momentum spread (ΔP/P).");
  fMomentumSpreadCmd->SetParameterName("momSpread", false);
  fMomentumSpreadCmd->SetDefaultValue(0.001);  // 0.1%
}

PrimaryGeneratorMessenger::~PrimaryGeneratorMessenger()
{
  delete fSigmaXCmd;
  delete fSigmaYCmd;
  delete fDivergenceCmd;
  delete fNumParticlesCmd;
  delete fUseRFStructureCmd;
  delete fRFPeriodCmd;
  delete fBunchLengthCmd;
  delete fMeanProtonsPerBucketCmd;
  delete fMomentumSpreadCmd;
}

void PrimaryGeneratorMessenger::SetNewValue(G4UIcommand* command, G4String newValue)
{
  // Beam spatial profile
  if (command == fSigmaXCmd) {
    fAction->SetBeamSigmaX(fSigmaXCmd->GetNewDoubleValue(newValue));
  }
  else if (command == fSigmaYCmd) {
    fAction->SetBeamSigmaY(fSigmaYCmd->GetNewDoubleValue(newValue));
  }
  else if (command == fDivergenceCmd) {
    fAction->SetBeamDivergence(fDivergenceCmd->GetNewDoubleValue(newValue));
  }
  else if (command == fNumParticlesCmd) {
    fAction->SetNumParticles(fNumParticlesCmd->GetNewIntValue(newValue));
  }
  // RF structure
  else if (command == fUseRFStructureCmd) {
    fAction->SetUseRFStructure(fUseRFStructureCmd->GetNewBoolValue(newValue));
  }
  else if (command == fRFPeriodCmd) {
    fAction->SetRFPeriod(fRFPeriodCmd->GetNewDoubleValue(newValue));
  }
  else if (command == fBunchLengthCmd) {
    fAction->SetBunchLength(fBunchLengthCmd->GetNewDoubleValue(newValue));
  }
  else if (command == fMeanProtonsPerBucketCmd) {
    fAction->SetMeanProtonsPerBucket(fMeanProtonsPerBucketCmd->GetNewDoubleValue(newValue));
  }
  else if (command == fMomentumSpreadCmd) {
    fAction->SetMomentumSpread(fMomentumSpreadCmd->GetNewDoubleValue(newValue));
  }
}


