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
/// \file hadronic/Hadr01/src/StackingAction.cc
/// \brief Implementation of the StackingAction class
//
// $Id: StackingAction.cc 70761 2013-06-05 12:30:51Z gcosmo $
//
/////////////////////////////////////////////////////////////////////////
//
// StackingAction
//
// Created: 31.04.2006 V.Ivanchenko
//
// Modified:
// 04.06.2006 Adoptation of Hadr01 (V.Ivanchenko)
//
////////////////////////////////////////////////////////////////////////
// 

#include "StackingAction.hh"
#include "HistoManager.hh"
#include "StackingMessenger.hh"
#include "G4Track.hh"
#include "G4ParticleDefinition.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"

#include "G4Gamma.hh"
#include "G4Electron.hh"
#include "G4Positron.hh"
#include "G4PionZero.hh"


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

StackingAction::StackingAction()
 : G4UserStackingAction(),
   fHistoManager(0), fStackMessenger(0), fParticle(0) 
{
  fStackMessenger = new StackingMessenger(this);
  fHistoManager   = HistoManager::GetPointer();
  fKillSecondary  = false;
  // Track electromagnetic secondaries by default.  Stock Hadr01 killed gamma,
  // e- and e+ at creation as a speed-up for hadronic studies; in this geometry
  // they carry 93% of the luminosity monitor signal, so killing them changes
  // the measured rate by more than an order of magnitude.  See SetKillEM.
  fKillEM         = false;
  fParticle       = 0; 
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

StackingAction::~StackingAction()
{
  delete fStackMessenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4ClassificationOfNewTrack
StackingAction::ClassifyNewTrack(const G4Track* aTrack)
{
  G4ClassificationOfNewTrack status = fUrgent;

  if (aTrack->GetTrackStatus() == fAlive) {
    fHistoManager->ScoreNewTrack(aTrack);
  }

  const G4ParticleDefinition* part = aTrack->GetDefinition();

  if(fHistoManager->GetVerbose() > 1 ) {
    G4cout << "Track #"
           << aTrack->GetTrackID() << " of " << part->GetParticleName()
           << " E(MeV)= " << aTrack->GetKineticEnergy()/MeV
           << " produced by Track ID= " << aTrack->GetParentID()
           << G4endl;
  }

  // Optional electromagnetic kill, off by default.
  //
  // This was unconditional, inherited from the stock Hadr01 hadronic-physics
  // example where discarding the EM component is a reasonable speed-up.  For
  // the luminosity monitor it is not: measured over 10 RF buckets (~98k POT)
  // with the same seed,
  //
  //     EM killed :   16 monitor hits,  23.2 MeV deposited
  //     EM tracked:  190 monitor hits, 109.7 MeV deposited
  //
  // 177 of those 190 hits are e-, gamma or e+, so 93% of the signal was being
  // discarded at the vertex.  The cost of keeping it is 1.7x CPU and 2.3x
  // output size.  Note that ScoreNewTrack above runs first either way, which
  // is why the Geant4 run summary reported non-zero gamma and e-
  // multiplicities even while they were being killed.
  if (fKillEM && (part == G4Gamma::Gamma() ||
                  part == G4Electron::Electron() ||
                  part == G4Positron::Positron())) return fKill;
  
  //stack or delete secondaries
  if(aTrack->GetTrackID() > 1) {  
    // doing here for visualization....  if (fKillSecondary || fParticle == part) { status = fKill; }
  }
  return status;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void StackingAction::SetKillEM(G4bool value)
{
  fKillEM = value;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void StackingAction::SetKillStatus(G4bool value)    
{ 
  fKillSecondary = value;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void StackingAction::SetKill(const G4String& name)  
{ 
  fParticle = G4ParticleTable::GetParticleTable()->FindParticle(name);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
