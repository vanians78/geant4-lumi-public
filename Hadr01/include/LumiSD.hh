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
/// \file hadronic/Hadr01/include/LumiSD.hh
/// \brief Definition of the LumiSD class
//
// $Id: LumiSD.hh 68803 2013-04-05 13:59:55Z gcosmo $
//
/////////////////////////////////////////////////////////////////////////
//
// LumiSD
//
// Created: 31.01.2003 V.Ivanchenko
//
// Modified:
// 04.06.2006 Adoptation of Hadr01 (V.Ivanchenko)
//
////////////////////////////////////////////////////////////////////////
// 

#ifndef LumiSD_h
#define LumiSD_h 1

#include "G4VSensitiveDetector.hh"
#include "globals.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

class G4Step;
class G4TouchableHistory;
class G4HCofThisEvent;
class HistoManager;

class LumiSD : public G4VSensitiveDetector
{
public: // Without description

  LumiSD(const G4String& name);
  virtual ~LumiSD() = default;

  // virtual void Initialize(G4HCofThisEvent*);
  void Initialize(G4HCofThisEvent*) override;
  virtual G4bool ProcessHits(G4Step* step,G4TouchableHistory* history) override;
  virtual void EndOfEvent(G4HCofThisEvent*);
  virtual void clear();
  virtual void PrintAll();


  // LumiSD(const G4String& name);
  // ~LumiSD() override;

  // void Initialize(G4HCofThisEvent*) override;
  // G4bool ProcessHits(G4Step*, G4TouchableHistory*) override;
  // void EndOfEvent(G4HCofThisEvent*) override;
  // void clear() override;
  // void DrawAll() override;
  // void PrintAll() override;

private:

  HistoManager*  fHisto;

};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

#endif
