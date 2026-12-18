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
/// \file hadronic/Hadr01/include/DetectorConstruction.hh
/// \brief Definition of the DetectorConstruction class
//
//
/////////////////////////////////////////////////////////////////////////
//
// DetectorConstruction
//
// Created: 31.01.2003 V.Ivanchenko
//
// Modified:
// 04.06.2006 Adoptation of Hadr01 (V.Ivanchenko)
//
////////////////////////////////////////////////////////////////////////
// 

#ifndef DetectorConstruction_h
#define DetectorConstruction_h 1

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"
#include "G4Material.hh"

//class CheckVolumeSD;
class TargetSD;
class LumiSD;
class G4VSolid;
class G4Tubs;
class G4Box;
//class G4Ellipsoid;
class G4EllipticalTube;
class G4ExtrudedSolid;
class G4SubtractionSolid;
class G4LogicalVolume;
class G4VPhysicalVolume;
class DetectorMessenger;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
class DetectorConstruction : public G4VUserDetectorConstruction
{
public:

  DetectorConstruction();
  virtual ~DetectorConstruction();

  virtual G4VPhysicalVolume* Construct();
  virtual void ConstructSDandField();
  void DefineMaterials();  

  void SetWorldMaterial(const G4String&);
  void SetTargetMaterial(const G4String&);
  void SetTargetTopMaterial(const G4String&);
  void SetTargetBotMaterial(const G4String&);
  void SetTargetCupMaterial(const G4String&);
  void SetNMRcoilMaterial(const G4String&);
  void SetHornMaterial(const G4String&);
  void SetLadderMaterial(const G4String&);

  // The cup lid, the cup foil and the mounting screws were built from
  // hardcoded materials with no command of their own, so a macro that emptied
  // the nose left an aluminium lid, an aluminium foil and steel screws
  // standing in it.  These three give them the same handle every other volume
  // in the nose already had.
  void SetCupLidMaterial(const G4String&);
  void SetCupFoilMaterial(const G4String&);
  void SetScrewMaterial(const G4String&);
  void SetNoseLHeMaterial(const G4String&);
  void SetNoseMaterial(const G4String&);
  void SetStDiscMaterial(const G4String&);
  void SetAlCoverMaterial(const G4String&);
  void SetStCoverMaterial(const G4String&);
  void SetLumiMaterial(const G4String&);

//  void SetTargetRadius(G4double val);
//  void SetLumiRadius(G4double val);

private:

  void ComputeGeomParameters();

  DetectorConstruction & operator=(const DetectorConstruction &right);
  DetectorConstruction(const DetectorConstruction&);

  G4Material*  fTargetMaterial;
  G4Material*  fTargetTopMaterial;
  G4Material*  fTargetBotMaterial;
  G4Material*  fTargetCupMaterial;
  G4Material*  fNMRcoilMaterial;
  G4Material*  fHornMaterial;
  G4Material*  fLadderMaterial;
  G4Material*  fLumiMaterial;
  G4Material*  fWorldMaterial;
  G4Material*  fNoseLHeMaterial;
  G4Material*  fNoseMaterial;
  G4Material*  fStDiscMaterial;
  G4Material*  fAlCoverMaterial;
  G4Material*  fStCoverMaterial;
  G4Material*  fConcreteMaterial;

  //G4Ellipsoid* fOvalCut;
  G4Box* boxSolid;
  G4Box* fSolidLadderSide;
  G4VSolid* fSolidLadderBase;
  //G4SubtractionSolid* fSolidA;
  G4SubtractionSolid* subtractShape;
  G4SubtractionSolid* subtractShape2;
  G4SubtractionSolid* subtractShape3;
  //G4SubtractionSolid* fNMRcoil;

  //G4Tubs* fCylinder;
  G4Tubs* fSolidW;
  G4VSolid* fTargetMidCup;
  G4VSolid* fTargetTopCup;
  G4VSolid* fTargetBotCup;

  // G4EllipticalTube* fTargetCupM;
  G4EllipticalTube* fTargetCupT;
  G4EllipticalTube* fTargetCupB;

  G4double fLadderApertureX, fLadderApertureY;  // oval opening in ladder plate
  G4double fFoilZ;   // 0.016 mm Al foil, upstream cup window
  G4LogicalVolume* fLogicCupLid;
  G4LogicalVolume* fLogicCupFoil;
  G4Material* fLidMaterial;
  G4Material* fFoilMaterial;
  G4double fLidZ;    // 0.500 mm Al 6061 lid, downstream cup window

  // Cup and lid mounting screws, 316 SS per drawing E1039 rev 2.
  G4double fScrewShankR;   // M2 thread, through the ladder plate
  G4double fScrewHeadR;
  G4double fScrewHeadZ;
  G4Material* fScrewMaterial;
  G4LogicalVolume* fLogicScrewShank;
  G4LogicalVolume* fLogicScrewHead;
  G4double fLadderBaseWallT;  // formed-sheet wall of the ladder base cradle
  G4double fCupWallT;         // 1.25 mm KelF cup wall, drawing E1039 rev 2
  G4int    fCupSlotN;         // venting slots in the cup wall, 8 per side
  G4double fCupSlotL;
  G4double fCupSlotW;
  G4double fCupSlotZ;         // axial offset of the two staggered rows
  G4double fCupFlangeX;       // rectangular KelF flange at the ladder end
  G4double fCupFlangeY;
  G4LogicalVolume* fLogicCupFlange;

  G4EllipticalTube* outercup;
  G4EllipticalTube* innercup;
  G4VSolid* fTargetCupM;
  // G4SubtractionSolid* fTargetCupT;
  // G4SubtractionSolid* fTargetCupB;

  G4EllipticalTube* outerNMR;
  G4EllipticalTube* innerNMR;
  G4SubtractionSolid* fNMRcoil1;
  G4SubtractionSolid* fNMRcoil2;
  G4SubtractionSolid* fNMRcoil3;
  G4SubtractionSolid* fNMRcoilT1;
  G4SubtractionSolid* fNMRcoilT2;
  G4SubtractionSolid* fNMRcoilT3;
  G4SubtractionSolid* fNMRcoilB1;
  G4SubtractionSolid* fNMRcoilB2;
  G4SubtractionSolid* fNMRcoilB3;

  // G4Tubs* fNMRcoil1;
  // G4Tubs* fNMRcoil2;
  // G4Tubs* fNMRcoil3;
  // G4Tubs* fNMRcoilT1;
  // G4Tubs* fNMRcoilT2;
  // G4Tubs* fNMRcoilT3;
  // G4Tubs* fNMRcoilB1;
  // G4Tubs* fNMRcoilB2;
  // G4Tubs* fNMRcoilB3;
  G4Tubs* fSolidC;
  G4Tubs* fSolidL;
  G4Tubs* fSolidNoseLHe;
  G4Tubs* fSolidNose;
  G4Tubs* fSolidStDisc;
  G4Tubs* fSolidAlCover;
  G4Tubs* fSolidStCover;
  G4SubtractionSolid* fConcreteShield;

  G4LogicalVolume* fLogicTarget;
  G4LogicalVolume* fLogicTargetTop;
  G4LogicalVolume* fLogicTargetBot;
  G4LogicalVolume* fLogicTargetCupM;
  G4LogicalVolume* fLogicTargetCupT;
  G4LogicalVolume* fLogicTargetCupB;
  G4LogicalVolume* fLogicHorn;
  G4LogicalVolume* fLogicLadderSide;
  G4LogicalVolume* fLogicLadderBase;
  G4LogicalVolume* fLogicNMRcoil1;
  G4LogicalVolume* fLogicNMRcoil2;
  G4LogicalVolume* fLogicNMRcoil3;
  G4LogicalVolume* fLogicNMRcoilT1;
  G4LogicalVolume* fLogicNMRcoilT2;
  G4LogicalVolume* fLogicNMRcoilT3;
  G4LogicalVolume* fLogicNMRcoilB1;
  G4LogicalVolume* fLogicNMRcoilB2;
  G4LogicalVolume* fLogicNMRcoilB3;
  G4LogicalVolume* fLogicLumi;
  G4LogicalVolume* fLogicWorld;
  G4LogicalVolume* fLogicNoseLHe;
  G4LogicalVolume* fLogicNose;
  G4LogicalVolume* fLogicStDisc;
  G4LogicalVolume* fLogicAlCover;
  G4LogicalVolume* fLogicStCover;
  G4LogicalVolume* fLogicConcreteShield;

  G4VPhysicalVolume* fPhysWorld;

  DetectorMessenger* fDetectorMessenger;

  //G4double fRadius;
  G4double fRadiusX;
  G4double fRadiusY;
  G4double fRadiusX2;
  G4double fRadiusY2;
  G4double fNMRcoilX1;
  G4double fNMRcoilX2;
  G4double fNMRcoilY1;
  G4double fNMRcoilY2;
  G4double fLadderSideX;
  G4double fLadderSideY;
  G4double fLadderSideZ;
  G4double fLadderBaseX;
  G4double fLadderBaseY;
  G4double fLadderBaseZ;
  G4double fLumiR;
  G4double fWorldR;
  G4double fNoseLHeR;
  G4double fNoseR;
  G4double fAlCoverR;
  G4double fAlCoverR2;
  G4double fStCoverR;
  G4double fStCoverR2;
  G4double fStDiscR;
  G4double fStDiscR2;
  G4double fTargetZ; 
  // G4double sliceThickness;
  // G4int nSlices;
  //G4double fTargetZ2; 
  G4double fNMRcoilZ; 
  //G4double fNMRcoilZ2; 
  G4double fLumiZ; 
  G4double fWorldZ;
  G4double fNoseLHeZ;
  G4double fNoseZ;
  G4double fAlCoverZ;
  G4double fStCoverZ;
  G4double fStDiscZ;
//need to add more information about other Z and R here 

  //G4int fSlices;
  G4bool fInitialized;
};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo.....

#endif
