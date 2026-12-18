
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
/// \file hadronic/Hadr01/src/PrimaryGeneratorAction.cc
/// \brief Implementation of the PrimaryGeneratorAction class
//
// $Id: PrimaryGeneratorAction.cc 70761 2013-06-05 12:30:51Z gcosmo $
//
/////////////////////////////////////////////////////////////////////////
//
// PrimaryGeneratorAction
//
// Created: 31.01.03 V.Ivanchenko
//
// Modified:
// 04.06.2006 Adoptation of Hadr01 (V.Ivanchenko)
// 16.11.2006 Add option allowing to have user defined beam position (VI)
//
////////////////////////////////////////////////////////////////////////
//

#include "PrimaryGeneratorAction.hh"
#include "PrimaryGeneratorMessenger.hh"
#include "G4Event.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"
#include "HistoManager.hh"
#include "Randomize.hh"


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
PrimaryGeneratorAction::PrimaryGeneratorAction()
 : G4VUserPrimaryGeneratorAction(),
   fParticleGun(nullptr),
   fHisto(nullptr),
   fMessenger(nullptr),
   fNumParticles(1),
   fSigmaX(3.5*mm),              // NM3TGT/NM3TG2 read 3.4-4.2 mm horizontally
   fSigmaY(2.5*mm),              // and 2.4-2.9 mm vertically
   fBeamDivergence(0.1*mrad),    // Default: 0.1 mrad divergence
   fUseRFStructure(true),        // Default: RF structure enabled
   fRFPeriod(18.8*ns),           // Default: 18.8 ns (53.104 MHz)
   // RMS of the Gaussian time spread applied to each proton about its bucket
   // centre.  It was 6 ns, which is not a beam the Main Injector can produce:
   // buckets are 18.8 ns apart, so +/-3 sigma spanned 18 ns -- the bunch filled
   // its own bucket and both neighbours, and 11.7% of protons were stamped
   // outside their own bucket.  An RF bucket is a potential well; particles
   // that far out of phase are not captured.
   //
   // The SeaQuest beam micro-structure figure draws the bunch as 1-2 ns against
   // the 18.8 ns period, which is sigma = 0.42-0.85 ns read as FWHM.  The text
   // ("spills are typically 20 cm long in the lab frame") gives 0.67 ns for the
   // full extent, so sigma is smaller again.  1 ns is the conservative round
   // number at the top of that range; it puts the wrong-bucket fraction at
   // zero, which is the part that matters.
   //
   //   sigma    FWHM     +/-3 sigma   protons in the wrong bucket
   //   6.00 ns  14.1 ns    18.0 ns      11.7%
   //   2.00 ns   4.7 ns     6.0 ns       0.0003%
   //   1.00 ns   2.4 ns     3.0 ns       ~0
   //   0.42 ns   1.0 ns     1.3 ns       ~0
   //
   // Nothing reads a particle time today -- the slim output sums edep per event
   // regardless -- so this changes no current result.  It matters for anything
   // time-resolved: bucket-to-bucket pileup, or a pulse-shape/discriminator
   // simulation, which is where the threshold work would go.
   fBunchLength(1.0*ns),
   fMeanProtonsPerBucket(9830.0), // Default: 9830 protons/bucket (2.3e12 total / 234M buckets)
   fMomentumSpread(0.001)        // Default: 0.1% momentum spread
{
  fParticleGun = new G4ParticleGun(1);  // create gun before using

  fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0.,0.,-1.));

  fHisto = HistoManager::GetPointer();

  fMessenger = new PrimaryGeneratorMessenger(this);

  G4cout << "========================================" << G4endl;
  G4cout << "Primary Beam Configuration (COMPILED DEFAULTS -- the macro is"
         << " applied after this and is not reflected here):" << G4endl;
  G4cout << "  Beam size (sigma): " << fSigmaX/mm << " mm (X), " << fSigmaY/mm << " mm (Y)" << G4endl;
  G4cout << "  RF structure: " << (fUseRFStructure ? "ENABLED" : "DISABLED") << G4endl;
  if (fUseRFStructure) {
    G4cout << "  RF period: " << fRFPeriod/ns << " ns" << G4endl;
    G4cout << "  Bunch length (RMS): " << fBunchLength/ns << " ns" << G4endl;
    G4cout << "  Mean protons/bucket: " << fMeanProtonsPerBucket << G4endl;
    G4cout << "  Total protons (234M buckets): " << fMeanProtonsPerBucket * 2.34e8 << G4endl;
  } else {
    G4cout << "  Protons per event: " << fNumParticles << G4endl;
  }
  G4cout << "========================================" << G4endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
  delete fParticleGun;
  delete fMessenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void PrimaryGeneratorAction::SetBeamSigmaX(G4double x) {
  fSigmaX = x;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::SetBeamSigmaY(G4double y) {
  fSigmaY = y;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::SetNumParticles(G4int n) {
  fNumParticles = n;
  // Note: Don't set gun number here, we generate multiple vertices in loop
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::SetRFPeriod(G4double val) {
  fRFPeriod = val;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::SetBunchLength(G4double val) {
  fBunchLength = val;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::SetMeanProtonsPerBucket(G4double val) {
  fMeanProtonsPerBucket = val;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::SetBeamDivergence(G4double val) {
  fBeamDivergence = val;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::SetMomentumSpread(G4double val) {
  fMomentumSpread = val;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::SetUseRFStructure(G4bool val) {
  fUseRFStructure = val;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent)
{
  // Set particle type (proton)
  G4ParticleDefinition* particle = G4ParticleTable::GetParticleTable()->FindParticle("proton");
  fParticleGun->SetParticleDefinition(particle);

  // Starting Z position (upstream of target)
  G4double z0 = (300.0 * mm + fHisto->Length() / 2.0);

  if (fUseRFStructure) {
    // ============================================================
    // RF BUCKET STRUCTURE MODE
    // ============================================================

    // Each Geant4 event represents one RF bucket
    G4int bucketNumber = anEvent->GetEventID();

    // Calculate the center time of this RF bucket
    // Nominal position of this bucket in the train.  Reported only -- it is
    // deliberately NOT added to the primary times; see the temporal sampling
    // below for why.
    G4double bucketCenterTime = bucketNumber * fRFPeriod;

    // Sample number of protons in this bucket from Poisson distribution
    // Mean = 9830, allows for fluctuations and empty buckets
    G4int protonsThisBucket = CLHEP::RandPoisson::shoot(fMeanProtonsPerBucket);

    // Debug output for first 10 buckets
    if (bucketNumber < 10) {
      G4cout << "Event " << bucketNumber
             << ": RF bucket at nominal t=" << bucketCenterTime/ns
             << " ns (not applied to the primaries, see below), "
             << protonsThisBucket << " protons" << G4endl;
    }

    // If this bucket is empty, skip (some buckets have 0 protons)
    if (protonsThisBucket == 0) {
      return;  // No protons in this bucket
    }

    // Generate each proton in this RF bucket
    for (G4int iProton = 0; iProton < protonsThisBucket; iProton++) {

      // ---- Spatial Sampling (Gaussian beam profile) ----
      G4double x = G4RandGauss::shoot(0.0, fSigmaX);
      G4double y = G4RandGauss::shoot(0.0, fSigmaY);
      G4double z = z0;  // Starting position upstream

      // ---- Angular Sampling (Beam divergence) ----
      G4double theta_x = G4RandGauss::shoot(0.0, fBeamDivergence);  // 0.1 mrad RMS
      G4double theta_y = G4RandGauss::shoot(0.0, fBeamDivergence);  // 0.1 mrad RMS

      // Direction vector (mostly along +Z, small X-Y components)
      // For small angles: sin(θ) ≈ θ, cos(θ) ≈ 1
      G4ThreeVector direction(theta_x, theta_y, -1.0);  // Negative Z (beam goes backward)
      direction = direction.unit();  // Normalize

      // ---- Energy Sampling (Momentum spread) ----
      // 120 GeV ± 0.1% Gaussian spread
      G4double energyFactor = 1.0 + G4RandGauss::shoot(0.0, fMomentumSpread);
      G4double energy = 120.0 * GeV * energyFactor;

      // ---- Temporal Sampling (bunch length within the RF bucket) ----
      // Spread about ZERO, not about bucketCenterTime.
      //
      // One Geant4 event is one bucket and nothing carries from one event to
      // the next, so the absolute time of a bucket has no physics in it.  It
      // was not harmless, though: FTFP_BERT includes G4NeutronTrackingCut,
      // which destroys a neutron once its GLOBAL time passes 10 us.  With the
      // offset in, a primary in event n started at n x 18.8 ns, so from event
      // 532 onwards every neutron was born already past the cut and killed
      // immediately.  MEASURED over the 2026-11-05 runs: buckets before the
      // cut give 4.3e-5 counts per proton on B1, buckets after it 1.0e-5 --
      // neutrons are about 77% of the counter signal, and most of a run was
      // losing them.  Worse, the run average then depended on buckets per job,
      // which is only a submission choice.
      //
      // 10 us is ample once every bucket actually gets it: the same runs show
      // the signal saturating by 1-2 us and moving ~4% between 2 and 10 us,
      // so the cut itself is left alone.
      G4double particleTime = G4RandGauss::shoot(0.0, fBunchLength);

      // ---- Set Gun Parameters ----
      fParticleGun->SetParticlePosition(G4ThreeVector(x, y, z));
      fParticleGun->SetParticleMomentumDirection(direction);
      fParticleGun->SetParticleEnergy(energy);
      fParticleGun->SetParticleTime(particleTime);

      // ---- Generate Primary Vertex ----
      fParticleGun->GeneratePrimaryVertex(anEvent);
    }

  } else {
    // ============================================================
    // LEGACY MODE (Simple beam profile, no RF structure)
    // ============================================================

    for (G4int i = 0; i < fNumParticles; ++i) {
      // Sample beam profile
      G4double x = G4RandGauss::shoot(0.0, fSigmaX);
      G4double y = G4RandGauss::shoot(0.0, fSigmaY);
      G4double z = z0;

      // Sample divergence
      G4double theta_x = G4RandGauss::shoot(0.0, fBeamDivergence);
      G4double theta_y = G4RandGauss::shoot(0.0, fBeamDivergence);
      G4ThreeVector direction(theta_x, theta_y, -1.0);
      direction = direction.unit();

      // Energy spread
      G4double energyFactor = 1.0 + G4RandGauss::shoot(0.0, fMomentumSpread);
      G4double energy = 120.0 * GeV * energyFactor;

      fParticleGun->SetParticlePosition(G4ThreeVector(x, y, z));
      fParticleGun->SetParticleMomentumDirection(direction);
      fParticleGun->SetParticleEnergy(energy);
      fParticleGun->SetParticleTime(0.0);  // No time structure

      fParticleGun->GeneratePrimaryVertex(anEvent);
    }
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

