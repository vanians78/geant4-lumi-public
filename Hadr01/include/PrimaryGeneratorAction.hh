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
/// \file hadronic/Hadr01/include/PrimaryGeneratorAction.hh
/// \brief Definition of the PrimaryGeneratorAction class
//
//
// $Id: PrimaryGeneratorAction.hh 68803 2013-04-05 13:59:55Z gcosmo $
//
//
/////////////////////////////////////////////////////////////////////////
//
// PrimaryGeneratorAction
//
// Created: 31.01.03 V.Ivanchenko
//
// Modified:
// 04.06.2006 Adoptation of Hadr01 (V.Ivanchenko)
//
////////////////////////////////////////////////////////////////////////
//

#ifndef PrimaryGeneratorAction_h
#define PrimaryGeneratorAction_h 1

#include "G4VUserPrimaryGeneratorAction.hh"
#include "globals.hh"
#include "PrimaryGeneratorMessenger.hh"


class G4ParticleGun;
class HistoManager;
class PrimaryGeneratorMessenger;


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
{
public:
  PrimaryGeneratorAction();
  virtual ~PrimaryGeneratorAction();
  virtual void GeneratePrimaries(G4Event*);

  //void SetBeamSigmaX(G4double x) { fSigmaX = x; }
  //void SetBeamSigmaY(G4double y) { fSigmaY = y; }
  //void SetNumParticles(G4int n)  { fNumParticles = n; }

  void SetBeamSigmaX(G4double x);
  void SetBeamSigmaY(G4double y);
  void SetNumParticles(G4int n);

  // RF Bucket structure parameters
  void SetRFPeriod(G4double val);
  void SetBunchLength(G4double val);
  void SetMeanProtonsPerBucket(G4double val);
  void SetBeamDivergence(G4double val);
  void SetMomentumSpread(G4double val);
  void SetUseRFStructure(G4bool val);

  G4ParticleGun* GetParticleGun() { return fParticleGun; }  // optional helper

private:

  PrimaryGeneratorAction & operator=(const PrimaryGeneratorAction &right);
  PrimaryGeneratorAction(const PrimaryGeneratorAction&);
  PrimaryGeneratorMessenger* fMessenger;  // Messenger for beam commands
  G4ParticleGun*   fParticleGun;
  HistoManager*    fHisto;

  // Beam spatial profile
  G4double fSigmaX;           // Horizontal beam size (Gaussian sigma)
  G4double fSigmaY;           // Vertical beam size (Gaussian sigma)
  G4double fBeamDivergence;   // Angular divergence (Gaussian sigma)

  // RF bucket structure
  G4bool   fUseRFStructure;         // Enable/disable RF bucket structure
  G4double fRFPeriod;               // RF bucket spacing (18.8 ns for 53.104 MHz)
  G4double fBunchLength;            // RMS bunch length within RF bucket
  G4double fMeanProtonsPerBucket;   // Mean protons per bucket (Poisson distribution)
  G4double fMomentumSpread;         // Relative momentum spread (ΔP/P)

  // Legacy parameter (kept for backward compatibility)
  G4int fNumParticles; // POT per event (used if RF structure disabled)

};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#endif



