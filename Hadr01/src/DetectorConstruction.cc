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
/// \file hadronic/Hadr01/src/DetectorConstruction.cc
/// \brief Implementation of the DetectorConstruction class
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

#include "DetectorConstruction.hh"
#include "DetectorMessenger.hh"

#include "G4Tubs.hh"
#include "G4Box.hh"
// #include "G4Ellipsoid.hh"
#include "G4EllipticalTube.hh"
#include "G4SubtractionSolid.hh"
#include "G4UnionSolid.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"

#include "G4RunManager.hh"
#include "G4RotationMatrix.hh"

#include "G4GeometryManager.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4SolidStore.hh"

#include "G4VisAttributes.hh"
#include "G4Colour.hh"

#include "G4UnitsTable.hh"
#include "G4ios.hh"

#include "TargetSD.hh"
#include "LumiSD.hh"

#include "G4SDManager.hh"
#include "HistoManager.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Element.hh"

#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"

#include "G4ExtrudedSolid.hh"
#include "G4TwoVector.hh"
#include <string>
#include "G4Transform3D.hh"

/*#include "G4UniformMagField.hh"
#include "G4FieldManager.hh"
#include "G4TransportationManager.hh"
#include "G4Mag_UsualEqRhs.hh"
#include "G4MagIntegratorStepper.hh"
#include "G4ChordFinder.hh"
#include "G4ClassicalRK4.hh"
#include "CustomMagneticField.hh"*/


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

DetectorConstruction::DetectorConstruction()
    : G4VUserDetectorConstruction(),
      fTargetMaterial(nullptr),
      fTargetTopMaterial(nullptr),
      fTargetBotMaterial(nullptr),
      fNMRcoilMaterial(nullptr),
      fTargetCupMaterial(nullptr),
      fLumiMaterial(nullptr),
      fWorldMaterial(nullptr),
      fNoseLHeMaterial(nullptr),
      fHornMaterial(nullptr),
      fNoseMaterial(nullptr),
      fAlCoverMaterial(nullptr),
      fStCoverMaterial(nullptr),
      fStDiscMaterial(nullptr),
      fConcreteMaterial(nullptr),
      fSolidW(nullptr),
      fTargetMidCup(nullptr),
      fTargetTopCup(nullptr),
      fTargetBotCup(nullptr),
      fNMRcoil1(nullptr),
      fNMRcoil2(nullptr),
      fNMRcoil3(nullptr),
      fNMRcoilT1(nullptr),
      fNMRcoilT2(nullptr),
      fNMRcoilT3(nullptr),
      fNMRcoilB1(nullptr),
      fNMRcoilB2(nullptr),
      fNMRcoilB3(nullptr),
      fLadderMaterial(nullptr),
      fSolidC(nullptr),
      fLogicTarget(nullptr),
      fLogicTargetTop(nullptr),
      fLogicTargetBot(nullptr),
      fLogicNMRcoil1(nullptr),
      fLogicNMRcoil2(nullptr),
      fLogicNMRcoil3(nullptr),
      fLogicNMRcoilT1(nullptr),
      fLogicNMRcoilT2(nullptr),
      fLogicNMRcoilT3(nullptr),
      fLogicNMRcoilB1(nullptr),
      fLogicNMRcoilB2(nullptr),
      fLogicNMRcoilB3(nullptr),
      fLogicLumi(nullptr),
      // fLogicCheck(nullptr),
      fLogicWorld(nullptr),
      fLogicNoseLHe(nullptr),
      fLogicNose(nullptr),
      fLogicAlCover(nullptr),
      fLogicStCover(nullptr),
      fLogicStDisc(nullptr),
      // The rest of the volume pointers, which were left uninitialised.  The
      // Set*Material setters guard on them -- if (fLogicTargetCupM) and so on
      // -- so an uninitialised pointer passes the guard holding garbage and
      // SetMaterial segfaults.  It never showed because every such setter
      // either failed its material lookup (CupMat "kelF") or was handed the
      // value it already had (LadderMat, HornMat), so the guarded block never
      // ran before /run/initialize had filled these in.
      fLogicTargetCupM(nullptr),
      fLogicTargetCupT(nullptr),
      fLogicTargetCupB(nullptr),
      fLogicCupLid(nullptr),
      fLogicCupFoil(nullptr),
      fLogicCupFlange(nullptr),
      fLogicScrewShank(nullptr),
      fLogicScrewHead(nullptr),
      fLogicLadderSide(nullptr),
      fLogicLadderBase(nullptr),
      fLogicHorn(nullptr),
      fLogicConcreteShield(nullptr),
      fSolidL(nullptr),
      fSolidNoseLHe(nullptr),
      fSolidNose(nullptr),
      fSolidAlCover(nullptr),
      fSolidStCover(nullptr),
      fSolidStDisc(nullptr),
      fSolidLadderSide(nullptr),
      fSolidLadderBase(nullptr),
      fPhysWorld(nullptr),
      fInitialized(false)
{
  // Before DefineMaterials(), not after: the ammonia's effective density is
  // 14 g spread through the cup, so it needs the cup dimensions to exist.
  ComputeGeomParameters();
  DefineMaterials();
  fDetectorMessenger = new DetectorMessenger(this);
  G4NistManager *nist = G4NistManager::Instance();
  fTargetMaterial = nist->FindOrBuildMaterial("G4_Al");
  fHornMaterial = nist->FindOrBuildMaterial("G4_Cu");
  // Cups 1 and 3 carry no sample.  The whole assembly is submerged in the
  // nose bath, so what the beam crosses off-axis is liquid helium, not the
  // 92 g aluminium slug each of these volumes used to be.
  fTargetTopMaterial = G4Material::GetMaterial("LiquidHelium");
  fTargetCupMaterial = nist->FindOrBuildMaterial("G4_Al");
  fTargetBotMaterial = G4Material::GetMaterial("LiquidHelium");
  fNMRcoilMaterial = nist->FindOrBuildMaterial("G4_Al");
  fLumiMaterial = G4Material::GetMaterial("EJ200");   // Eljen drawing 4467-2725
  fWorldMaterial = nist->FindOrBuildMaterial("G4_Galactic");
  fNoseLHeMaterial = nist->FindOrBuildMaterial("G4_He");
  fNoseMaterial = nist->FindOrBuildMaterial("G4_Al");
  fAlCoverMaterial = nist->FindOrBuildMaterial("G4_Al");
  fStCoverMaterial = nist->FindOrBuildMaterial("G4_Al");
  fStDiscMaterial = nist->FindOrBuildMaterial("G4_Al");
  fLadderMaterial = G4Material::GetMaterial("Al6061");   // drawing E1039
  fLidMaterial    = G4Material::GetMaterial("Al6061");
  fFoilMaterial   = nist->FindOrBuildMaterial("G4_Al");  // 0.016 mm Al foil
  fScrewMaterial  = G4Material::GetMaterial("SS316");    // mounting screws
  fConcreteMaterial = nist->FindOrBuildMaterial("G4_CONCRETE");

  //
  // define battery material using Bugzilla 2175 data
  //
  G4Element *elH = nist->FindOrBuildElement(1);
  G4Element *elLi = nist->FindOrBuildElement(3);
  G4Element *elC = nist->FindOrBuildElement(6);
  G4Element *elO = nist->FindOrBuildElement(8);
  G4Element *elAl = nist->FindOrBuildElement(13);
  G4Element *elTi = nist->FindOrBuildElement(22);
  G4Element *elCo = nist->FindOrBuildElement(27);
  G4Element *elCu = nist->FindOrBuildElement(29);
  G4Material *bat = new G4Material("Battery", 2.165 * CLHEP::g / CLHEP::cm3, 8);
  bat->AddElement(elC, 0.19518445618745);
  bat->AddElement(elAl, 0.398);
  bat->AddElement(elTi, 0.02);
  bat->AddElement(elCu, 0.084);
  bat->AddElement(elLi, 0.0170098229419813);
  bat->AddElement(elCo, 0.144570016541753);
  bat->AddElement(elO, 0.134206611504321);
  bat->AddElement(elH, 0.0070290928244947);
  bat->GetIonisation()->SetMeanExcitationEnergy(144.88 * eV);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

DetectorConstruction::~DetectorConstruction()
{
  delete fDetectorMessenger;
}

void DetectorConstruction::DefineMaterials()
{
    // Get NIST Manager
    G4NistManager* nist = G4NistManager::Instance();

    // Define Elements needed (mostly already in NIST)
    G4Element* H = nist->FindOrBuildElement("H");  // Hydrogen
    // Deuterium for ND3.  NIST "H" is natural abundance (0.015% D), so the
    // isotope has to be built by hand; AddIsotope with a fraction of 1 makes
    // an element that is pure deuterium.
    G4Isotope* iD = new G4Isotope("Deuteron", 1, 2, 2.0141018 * g/mole);
    G4Element* D = new G4Element("Deuterium", "D", 1);
    D->AddIsotope(iD, 100.0 * perCent);
    G4Element* He = nist->FindOrBuildElement("He"); //Helium
    G4Element* N = nist->FindOrBuildElement("N");  // Nitrogen
    G4Element* Fe = nist->FindOrBuildElement("Fe");  // Iron
    G4Element* Cr = nist->FindOrBuildElement("Cr");  // Chromium
    G4Element* Ni = nist->FindOrBuildElement("Ni");  // Nickel
    G4Element* C  = nist->FindOrBuildElement("C");   // Carbon
    G4Element* Cu = nist->FindOrBuildElement("Cu");  //copper
    G4Element* Ag = nist->FindOrBuildElement("Ag"); //Silver
    G4Element* Cl = nist->FindOrBuildElement("Cl");
    G4Element* F = nist->FindOrBuildElement("F");

    //define density and other important parameters
    G4double density_st = 8.0 * g/cm3;  // Approximate density of StainlessSteel

    // Ammonia bead parameters for 14g in target cup
    G4double density_nh3_solid = 0.817 * g/cm3;  // Solid ammonia density
    G4double target_mass = 14.0 * g;   // Actual ammonia mass in target
    // Derived from the cup rather than hardcoded.  The constant it replaced,
    // 35.19 cm3, was pi x 1.0 x 1.4 x 8.0 -- an 8 cm cup with a 28 mm bore,
    // and by now the cup is 7.7 cm long with a 27.38 mm bore, so it was
    // overstating the volume by 6% and understating the density by as much.
    // Holding the mass rather than the density is the physical choice: the
    // cup holds 14 g of beads whatever its bore, so packing the same mass
    // into a narrower cup raises the column density the beam sees.
    // Bore plus the plate's opening, which the beads carry through now that
    // the lid seals the far face of the plate.
    G4double target_volume = CLHEP::pi * fRadiusX * fRadiusY * fTargetZ
                           + CLHEP::pi * fLadderApertureX * fLadderApertureY * fLadderSideZ;
    // What fraction of the cell the beads themselves occupy, from the mass
    // and the volume rather than assumed.  The 0.60 that used to sit here was
    // never used in the calculation and never agreed with it.
    G4double nh3_volume = target_mass / density_nh3_solid;
    G4double packing_fraction = nh3_volume / target_volume;

    G4double density_lhe = 0.145 * g/cm3; // Define Liquid Helium density ~0.145 g/cm3, temperature ~4.2 K (not always modeled)
    G4double temperature_lhe = 4.2 * kelvin;  // For information, not mandatory here
    G4double pressure_lhe = 101325 * pascal; // Atmospheric pressure

    // The half of the cell that is not bead is liquid helium, not nothing.
    G4double void_volume = target_volume - nh3_volume;
    G4double he_mass     = void_volume * density_lhe;
    G4double cell_mass   = target_mass + he_mass;
    G4double density_cell = cell_mass / target_volume;

    G4Material* stainlessSteel = new G4Material("StainlessSteel", density_st, 4);
    stainlessSteel->AddElement(Fe, 0.70);
    stainlessSteel->AddElement(Cr, 0.18);
    stainlessSteel->AddElement(Ni, 0.10);
    stainlessSteel->AddElement(C, 0.02);

    G4Material* liquidHe = new G4Material("LiquidHelium", density_lhe, 1, kStateLiquid, temperature_lhe, pressure_lhe);
    liquidHe->AddElement(He, 1);

    // Solid ammonia, the bead material itself.  Available as a target material
    // in its own right so a run can be made with the helium taken out and the
    // difference attributed.
    G4Material* nh3Solid = new G4Material("NH3Solid", density_nh3_solid, 2);
    nh3Solid->AddElement(N, 1);
    nh3Solid->AddElement(H, 3);

    // The target cell as it actually is: 14 g of beads with liquid helium
    // standing in the space between them.  It was modelled as ammonia smeared
    // down to fill the cell, which treats the voids as empty and leaves out
    // about 2.5 g of helium that is really there and really in the beam.
    //
    // The name stays "Ammonia" so the macros do not have to change, but it is
    // a mixture now, not a compound; the line printed below says what it is.
    // Helium adds to the denominator of the dilution factor without adding to
    // the numerator, so it matters more for the polarised analysis than its
    // mass alone suggests.
    G4Material* ammonia = new G4Material("Ammonia", density_cell, 2);
    ammonia->AddMaterial(nh3Solid, target_mass / cell_mass);
    ammonia->AddMaterial(liquidHe, he_mass / cell_mass);

    // Deuterated ammonia, the other polarised target.  Run_Class 4 in the
    // commissioning file, 206 spills, and its measured counter ratios
    // (0.374 / 0.285) sit within a few percent of NH3's (0.365 / 0.278) --
    // which is the point: the ratio is geometry, not target.
    //
    // Solid ND3 density from the NH3 value scaled by the molar mass ratio
    // (20.05 / 17.03) at equal molar volume, which gives 0.962 g/cm3.  The
    // literature value is higher, nearer 1.00-1.04, because the deuterated
    // molar volume is slightly smaller.  It matters much less than it used to:
    // the cup is loaded by MASS, so the bead density only sets how much room
    // the beads take and therefore how much helium fits around them.  Going
    // from 0.962 to 1.04 moves the cell density by under 1%.
    G4double density_nd3_solid = density_nh3_solid * (20.05 / 17.03);
    G4Material* nd3Solid = new G4Material("ND3Solid", density_nd3_solid, 2);
    nd3Solid->AddElement(N, 1);
    nd3Solid->AddElement(D, 3);

    // The cup is loaded with 14 g of beads whichever target it is -- it is
    // filled by mass, not by volume.  ND3 beads are denser, so 14 g of them
    // occupies LESS of the cup than 14 g of NH3 and MORE helium stands in the
    // voids.  The helium mass therefore cannot be carried over from NH3; it is
    // recomputed from this target's own void volume.  Holding the bead volume
    // instead, as this did before, put 16.5 g of ND3 in a cup that only ever
    // holds 14 g and overstated the cell density by 11%.
    G4double nd3_mass      = target_mass;                      // the same 14 g
    G4double nd3_volume    = nd3_mass / density_nd3_solid;
    G4double packing_d     = nd3_volume / target_volume;
    G4double void_volume_d = target_volume - nd3_volume;
    G4double he_mass_d     = void_volume_d * density_lhe;
    G4double cell_mass_d   = nd3_mass + he_mass_d;
    G4double density_cell_d = cell_mass_d / target_volume;
    G4Material* nd3 = new G4Material("ND3", density_cell_d, 2);
    nd3->AddMaterial(nd3Solid, nd3_mass / cell_mass_d);
    nd3->AddMaterial(liquidHe, he_mass_d / cell_mass_d);

    // Polarisable nucleons over all nucleons.  For ND3 the deuteron is the
    // polarised object, so both its nucleons count, unlike NH3 where only
    // the free proton does.
    G4double dFracND3 = 3.0 * 2.0141018 / (14.007 + 3.0 * 2.0141018);
    G4cout << "ND3 cell: " << nd3_mass/CLHEP::g << " g ND3 + "
           << he_mass_d/CLHEP::g << " g LHe in " << target_volume/CLHEP::cm3
           << " cm3 -> " << density_cell_d/(CLHEP::g/CLHEP::cm3)
           << " g/cm3, packing fraction " << packing_d
           << ", dilution " << nd3_mass * dFracND3 / cell_mass_d << G4endl;

    // Free protons over all nucleons, by mass.
    G4double hFracNH3 = 3.0 * H->GetA() / (N->GetA() + 3.0 * H->GetA());
    G4double dilution_cell = target_mass * hFracNH3 / cell_mass;
    G4double dilution_bare = hFracNH3;
    G4cout << "Target cell: " << target_mass/CLHEP::g << " g NH3 + "
           << he_mass/CLHEP::g << " g LHe in " << target_volume/CLHEP::cm3
           << " cm3 -> " << density_cell/(CLHEP::g/CLHEP::cm3)
           << " g/cm3, packing fraction " << packing_fraction << G4endl;
    G4cout << "Target cell: dilution " << dilution_cell
           << " (" << dilution_bare << " for the beads alone)" << G4endl;

    G4Material* CopperCladSteelWithSilver = new G4Material("CopperCladSteelWithSilver", 8.5*g/cm3, 3);  //Now define Copper Clad Steel with Silver plating
    CopperCladSteelWithSilver->AddMaterial(nist->FindOrBuildMaterial("G4_Cu"), 0.7);       // 70% Copper (outer layer)
    CopperCladSteelWithSilver->AddMaterial(stainlessSteel, 0.25);                         // 25% Steel (core)
    CopperCladSteelWithSilver->AddMaterial(nist->FindOrBuildMaterial("G4_Ag"), 0.05);     // 5% Silver plating (thin layer)
 
        // Define Kel-F (PCTFE) material
    // Al 6061 - the ladder, ladder base and cup lids per drawing E1039 rev 2.
    // Modelled as the nominal alloy rather than pure Al: it sits directly in
    // the beam, so the Mg/Si/Fe/Cu content is worth carrying.
    G4Element* Mg6061 = nist->FindOrBuildElement("Mg");
    G4Element* Si6061 = nist->FindOrBuildElement("Si");
    G4Element* Fe6061 = nist->FindOrBuildElement("Fe");
    G4Element* Cu6061 = nist->FindOrBuildElement("Cu");
    G4Element* Al6061e = nist->FindOrBuildElement("Al");
    G4Material* al6061 = new G4Material("Al6061", 2.70 * g/cm3, 5);
    al6061->AddElement(Al6061e, 97.9 * perCent);
    al6061->AddElement(Mg6061,   1.0 * perCent);
    al6061->AddElement(Si6061,   0.6 * perCent);
    al6061->AddElement(Fe6061,   0.3 * perCent);
    al6061->AddElement(Cu6061,   0.2 * perCent);

    // 316 stainless - the cup and lid mounting screws (drawing E1039 rev 2).
    // Separate from the generic "StainlessSteel" above, which is a 4-element
    // stand-in: the screws are the only 316 called out by name on the drawing
    // and they sit 17 mm off the beam axis, so they are worth the real alloy.
    G4Element* Mo316 = nist->FindOrBuildElement("Mo");
    G4Element* Mn316 = nist->FindOrBuildElement("Mn");
    G4Material* ss316 = new G4Material("SS316", 8.00 * g/cm3, 6);
    ss316->AddElement(Fe, 65.5 * perCent);
    ss316->AddElement(Cr, 17.0 * perCent);
    ss316->AddElement(Ni, 12.0 * perCent);
    ss316->AddElement(Mo316, 2.5 * perCent);
    ss316->AddElement(Mn316, 2.0 * perCent);
    ss316->AddElement(Si6061, 1.0 * perCent);

    // Luminosity telescope materials, from Eljen drawing 4467-2725
    // (M540-20x5/200-ACU) and the ACU design note of 1 Dec 2022.
    //
    // The scintillator is EJ-200 plastic, not sodium iodide.  Every macro in
    // the repository asked for G4_SODIUM_IODIDE, which is a factor of 3.6 too
    // dense and, far more importantly, high-Z: NaI converts photons readily
    // and plastic is nearly transparent to them.  93% of the hits recorded in
    // these counters are photons and electrons, so the material choice drives
    // the rate more than any dimension does.
    //
    // EJ-200 is polyvinyltoluene with an H:C atom ratio of 1.102.
    G4Material* ej200 = new G4Material("EJ200", 1.023 * g/cm3, 2);
    ej200->AddElement(C, 0.9153);
    ej200->AddElement(H, 0.0847);

    // EJ-560 optical interface pad: silicone, modelled as PDMS.
    G4Element* Si560 = nist->FindOrBuildElement("Si");
    G4Element* O560  = nist->FindOrBuildElement("O");
    G4Material* ej560 = new G4Material("EJ560", 1.03 * g/cm3, 4);
    ej560->AddElement(C,     2);
    ej560->AddElement(H,     6);
    ej560->AddElement(O560,  1);
    ej560->AddElement(Si560, 1);

    // Expanded polystyrene backing disc.  The drawing calls it white
    // styrofoam and does not give a density; 0.05 g/cm3 is typical, and at
    // 12.7 mm it is 0.06 g/cm2 either way -- not a number worth agonising over.
    G4Material* styrofoam = new G4Material("Styrofoam", 0.050 * g/cm3, 2);
    styrofoam->AddElement(C, 8);
    styrofoam->AddElement(H, 8);

    // Mumetal light shield.
    G4Element* Mo_mu = nist->FindOrBuildElement("Mo");
    G4Material* mumetal = new G4Material("Mumetal", 8.70 * g/cm3, 4);
    mumetal->AddElement(Ni, 0.77);
    mumetal->AddElement(Fe, 0.16);
    mumetal->AddElement(Cu, 0.05);
    mumetal->AddElement(Mo_mu, 0.02);

    G4Material* kelF = new G4Material("KelF", 2.1 * g/cm3, 3);
    kelF->AddElement(C, 2);
    kelF->AddElement(Cl, 1);
    kelF->AddElement(F, 3);
    /*kelF->AddElement(elC, 2);
    kelF->AddElement(elCl, 1);
    kelF->AddElement(elF, 3);*/

    //fTargetMaterial = ammonia;


}

void DetectorConstruction::ComputeGeomParameters()
{
  // Sizes
  fWorldR = 300 * cm;
  // Must contain the concrete shield, which is 2 m deep in z (+-1000 mm).
  // At the old 100 cm the shield protruded 50 cm through the world boundary
  // and Geant4 clipped it, so half the shielding was not there at all.
  fWorldZ = 250.0 * cm;
  fLumiR = 101.6 * mm / 2.0;
  fLumiZ = 914.4 * mm; // fTargetZ + CLHEP::mm;

  // fRadius = 40.0*mm/2.0;
  // Cup bore.  The height is the drawing's 27.38, which its section view
  // dimensions wall-inner to wall-inner; the width is not dimensioned, so it
  // keeps the 20 mm it has always had.
  fRadiusX = 20.00 * mm / 2.0;
  fRadiusY = 27.38 * mm / 2.0;
  // 77.00 mm per drawing E1039 rev 2.  Steve Pate's 29 Aug 2024 luminosity
  // note assumes an 8 cm cell (its L_8 values), so areal densities derived
  // from that note are 4% high relative to the built hardware.
  fTargetZ = 7.70 * cm;
  // fTargetZ = 9.539 * cm; for fe

  // Cup wall: 1.25 mm, called out at the free end of the section view.  It
  // was 2.0 mm, which put 60% more KelF around the beam than the drawing has
  // and made the cup 24 mm wide - wider than the 23 mm ladder plate it hangs
  // on, which it cannot be.  At 1.25 the outside comes to 22.5 x 29.88 and
  // fits the plate.
  fCupWallT = 1.25 * mm;
  fRadiusX2 = fRadiusX + fCupWallT;
  fRadiusY2 = fRadiusY + fCupWallT;

  // Venting slots in the cup wall, which is how the liquid helium gets in to
  // the beads.  Sixteen of them, eight to a side, in two staggered axial rows
  // so that neither row runs the whole length and the wall keeps its stiffness.
  // Length and width are scaled off a photograph of the cup, not dimensioned:
  // the slits read as roughly 30-35 mm long and under a millimetre wide, and
  // a millimetre is about the widest that still holds the beads in.
  fCupSlotN = 8;              // per side
  fCupSlotL = 35.0 * mm;
  fCupSlotW = 1.0 * mm;
  fCupSlotZ = 13.5 * mm;

  // The oval body flares into a rectangular flange at the ladder end, of the
  // same 1.25 mm thickness, which the four mounting screws pass through.
  // Width is the plate's 23.00 -- the flange seats on the plate and cannot be
  // wider.  Height is not dimensioned on the drawing; 32.00 puts the screws
  // 2.0 mm inboard of the edge, matching the 2.06 mm the width leaves them.
  fCupFlangeX = 23.00 * mm;
  fCupFlangeY = 32.00 * mm;
  //fTargetZ2 = 7.8 * cm;

  fNMRcoilX1 = 1.88 * cm / 2.0;
  fNMRcoilX2 = 1.9 * cm / 2.0;
  fNMRcoilY1 = 2.68 * cm / 2.0;
  fNMRcoilY2 = 2.7 * cm / 2.0;
  fNMRcoilZ = 0.1 * cm;
  //fNMRcoilZ2 = 0.08 * cm;

  fLadderSideX = 23.00 * mm;
  fLadderSideY = 208.1 * mm;
  fLadderSideZ = 2.32 * mm;
  // Oval opening in the ladder plate that each cup sits in: 18.88 mm wide by
  // 28.00 mm tall (drawing E1039).  The plate was previously modelled solid,
  // so the beam crossed 2.32 mm of material where the hardware has an opening.
  fLadderApertureX = 18.88 * mm / 2.0;
  fLadderApertureY = 28.00 * mm / 2.0;
  // Cup windows: 0.016 mm Al foil upstream, 0.5 mm Al 6061 lid downstream.
  // Beam enters the free end of the cup and leaves through the ladder side.
  fFoilZ = 0.016 * mm;
  fLidZ  = 0.500 * mm;

  // Ladder base.  X is the full width across the cradle, Y its depth below
  // the foot of the plate (the drawing's 10.00), Z its length along the beam.
  fLadderBaseX = 23.00 * mm;
  fLadderBaseY = 10.00 * mm;
  fLadderBaseZ = 77.00 * mm;
  fLadderBaseWallT = 2.32 * mm;

  // Mounting screws, 316 SS.  The drawing gives their positions (the 18.88
  // and 28.00 gaps are dimensioned screw-centre to screw-centre) but not a
  // thread size; the head diameter scales off the drawing at ~3.8 mm, which
  // is an M2 pan head, and M2 is the largest that fits the 2.06 mm of plate
  // left outboard of the opening.
  fScrewShankR = 2.0 * mm / 2.0;
  fScrewHeadR  = 3.8 * mm / 2.0;
  fScrewHeadZ  = 1.3 * mm;

  fNoseLHeR = 95.25 * mm / 2.0;
  fNoseLHeZ = 491. * mm; // 40.14*mm;

  fNoseR = 95.5 * mm / 2.0;
  fNoseZ = 491. * mm;

  // Beam window
  fStDiscR = 119.76 * mm / 2.0;
  fStDiscR2 = 444.5 * mm / 2.0;
  fStDiscZ = 491.0 * mm; // 40.14*mm;

  fAlCoverR = 704.34 * mm / 2.0;
  fAlCoverR2 = 709.92 * mm / 2.0;
  fAlCoverZ = 500. * mm; // 491.0*mm;

  fStCoverR = 747.67 * mm / 2.0;
  fStCoverR2 = 758.75 * mm / 2.0;
  fStCoverZ = 510. * mm; // 491.*mm;

  // fCheckR  = 4.*cm + CLHEP::mm;
  // fCheckZ  = 10.0*cm; //fTargetZ + CLHEP::mm;
  // v fSlices  = HistoManager::GetPointer()->NumberOfSlices();
  // v fSliceZ  = fTargetZ/G4double(fSlices);

  if (fPhysWorld)
  {
    fSolidW->SetOuterRadius(fWorldR);
    fSolidW->SetZHalfLength(fWorldZ / 2.0);
    //??fTargetMidCup->SetOuterRadius(fRadius);
    // fTargetMidCup->SetZHalfLength(fTargetZ/2.0);
    // fCylinder->SetOuterRadius(fRadius);
    // fCylinder->SetZHalfLength(fTargetZ);
    // fOvalCut->SetOuterRadius(R_x);
    // fOvalCut->SetZHalfLength(fTargetZ);
    // fSolidC->SetOuterRadius(fCheckR);
    // fSolidC->SetZHalfLength(fCheckZ);
    fSolidL->SetOuterRadius(fLumiR);
    fSolidL->SetZHalfLength(fLumiZ / 2.0);
    fSolidNoseLHe->SetOuterRadius(fNoseLHeR);
    fSolidNoseLHe->SetZHalfLength(fNoseLHeZ / 2.0);
    fSolidNose->SetInnerRadius(fNoseLHeR);
    fSolidNose->SetOuterRadius(fNoseR);
    fSolidNose->SetZHalfLength(fNoseZ / 2.0);
    fSolidAlCover->SetInnerRadius(fAlCoverR);
    fSolidAlCover->SetOuterRadius(fAlCoverR2);
    fSolidAlCover->SetZHalfLength(fAlCoverZ / 2.0);
    fSolidStCover->SetInnerRadius(fStCoverR);
    fSolidStCover->SetOuterRadius(fStCoverR2);
    fSolidStCover->SetZHalfLength(fStCoverZ / 2.0);
    fSolidStDisc->SetInnerRadius(fStDiscR);
    fSolidStDisc->SetOuterRadius(fStDiscR2);
    fSolidStDisc->SetZHalfLength(fStDiscZ / 2.0);
  }
}

G4VPhysicalVolume *DetectorConstruction::Construct()
{
  if (fPhysWorld)
  {
    return fPhysWorld;
  }
  ComputeGeomParameters();

  G4RotationMatrix *Xrotation = new G4RotationMatrix;
  Xrotation->rotateX(90 * deg);
  G4RotationMatrix *Yrotation = new G4RotationMatrix;
  Yrotation->rotateY(90 * deg);
  G4RotationMatrix *Zrotation = new G4RotationMatrix;
  Zrotation->rotateZ(90 * deg);

  // World
  fSolidW = new G4Tubs("World", 0., fWorldR, fWorldZ / 2.0, 0., twopi);
  fLogicWorld = new G4LogicalVolume(fSolidW, fWorldMaterial, "World");
  fPhysWorld = new G4PVPlacement(nullptr, G4ThreeVector(0., 0., 0.), fLogicWorld, "World", nullptr, false, 0);

  // ----------------------------------------------------------------------
  // Liquid-helium nose.  Built here, before the target assembly, because the
  // whole assembly lives inside it.  The cups, ammonia, NMR coils, horn and
  // ladder used to be placed as world siblings that sat geometrically inside
  // this cylinder, which made them unreachable: once a track entered NoseLHe
  // the navigator only searched NoseLHe's (empty) daughter list, so the beam
  // crossed 95 mm of helium in a single step and never saw the target.
  //
  // NoseLHe is rotated, so its daughters are composed as
  //     lheXform.inverse() * <desired world transform>
  // and NoseLHe itself is placed with that same lheXform.  Composing against
  // the identical transform makes the daughters land at their intended world
  // positions regardless of Geant4's rotation-argument convention.
  // ----------------------------------------------------------------------
  G4RotationMatrix lheRot;
  lheRot.rotateX(90 * deg);
  const G4Transform3D lheXform(lheRot, G4ThreeVector());

  fSolidNoseLHe = new G4Tubs("NoseLHe", 0.0, fNoseLHeR, fNoseLHeZ / 2.0, 0., twopi);
  fLogicNoseLHe = new G4LogicalVolume(fSolidNoseLHe, fNoseLHeMaterial, "NoseLHe");
  new G4PVPlacement(lheXform, fLogicNoseLHe, "NoseLHe", fLogicWorld, false, 0);

  // Nose beam window at 95.25mm a 0.25 mm Al sheet
  fSolidNose = new G4Tubs("Nose", fNoseLHeR, fNoseR, fNoseZ / 2.0, 0., twopi);
  fLogicNose = new G4LogicalVolume(fSolidNose, fNoseMaterial, "Nose");
  new G4PVPlacement(Xrotation, G4ThreeVector(), fLogicNose, "Nose", fLogicWorld, false, 0);

  // Place a world-aligned volume at world position 'w' inside NoseLHe.
  auto inNose = [&lheXform](const G4ThreeVector &w) {
    return lheXform.inverse() * G4Transform3D(G4RotationMatrix(), w);
  };

  // Check volume
  // fSolidC = new G4Tubs("Check",0.,fCheckR,fCheckZ,0.,twopi);
  // fLogicCheck = new G4LogicalVolume(fSolidC, fWorldMaterial, "Check");
  // new G4PVPlacement(nullptr,G4ThreeVector(),fLogicCheck,"Check",fLogicWorld,false,0);

  // Target volume main
  // Replace G4Tubs with G4EllipticalTube
  //fTargetMidCup = new G4EllipticalTube("TargetMidCup", fRadiusX, fRadiusY, fTargetZ / 2.0);
  //fLogicTarget = new G4LogicalVolume(fTargetMidCup, fTargetMaterial, "TargetMidCup");
  //new G4PVPlacement(nullptr, G4ThreeVector(), fLogicTarget, "TargetMidCup", fLogicWorld, false, 0);


  // Single volume rather than 10 stacked slices.  The slices all shared one
  // logical volume and one material, and nothing read their copy number
  // (tree4 hardcodes pmt_id = 0 for target hits and the z-profile uses the hit
  // position), so they scored identically -- but a daughter must sit inside a
  // single mother, and the NMR coil at z = 0 straddled a slice boundary.
  //
  // The target is the cup bore plus the plate's opening.  The lid seals the
  // far face of the plate, so the 2.32 mm of opening is inboard of the seal
  // and the beads carry through it; it was liquid helium, which understated
  // the column by 1.9%.  Built as one solid rather than a second volume so
  // that it scores, and shows up in the origin and ancestor branches of
  // tree4, as the single target it physically is.
  const G4double plugZc = -fTargetZ/2.0 - fLadderSideZ/2.0;
  G4VSolid* targetBore = new G4EllipticalTube("TargetBore", fRadiusX, fRadiusY, fTargetZ / 2.0);
  G4VSolid* targetPlug = new G4EllipticalTube("TargetPlug", fLadderApertureX, fLadderApertureY,
                                              fLadderSideZ / 2.0);
  fTargetMidCup = new G4UnionSolid("TargetMidCup", targetBore, targetPlug,
                                   nullptr, G4ThreeVector(0., 0., plugZc));
  fLogicTarget = new G4LogicalVolume(fTargetMidCup, fTargetMaterial, "TargetMidCup");
  new G4PVPlacement(inNose(G4ThreeVector()), fLogicTarget, "TargetMidCup", fLogicNoseLHe, false, 0);


  // Target top cup
  fTargetTopCup = new G4UnionSolid("TargetTopCup", targetBore, targetPlug,
                                   nullptr, G4ThreeVector(0., 0., plugZc));
  fLogicTargetTop = new G4LogicalVolume(fTargetTopCup, fTargetTopMaterial, "TargetTopCup");
  new G4PVPlacement(inNose(G4ThreeVector(0., 4.32 * cm, 0.)), fLogicTargetTop, "TargetTopCup", fLogicNoseLHe, false, 0);
  // Target bottom cup
  fTargetBotCup = new G4UnionSolid("TargetBotCup", targetBore, targetPlug,
                                   nullptr, G4ThreeVector(0., 0., plugZc));
  fLogicTargetBot = new G4LogicalVolume(fTargetBotCup, fTargetBotMaterial, "TargetBotCup");
  new G4PVPlacement(inNose(G4ThreeVector(0., -4.32 * cm, 0.)), fLogicTargetBot, "TargetBotCup", fLogicNoseLHe, false, 0);

  //Target cup structures

  auto outercup = new G4EllipticalTube("Outer", fRadiusX2, fRadiusY2,  fTargetZ/2.0);
  auto innercup = new G4EllipticalTube("Inner", fRadiusX, fRadiusY,  fTargetZ/2.0 + 1.0*mm); 

  G4VSolid* cupWall = new G4SubtractionSolid("TargetCupWall", outercup, innercup);

  // Cut the venting slots.  Each is a box long along the cup axis, narrow
  // across it and deep enough to punch clean through the 1.25 mm wall,
  // standing on the mid-wall ellipse and turned to face along its normal.
  // The gaps are left to the mother volume, which is the helium bath, so the
  // slots fill themselves with liquid helium without any volume being placed.
  const G4double slotA = (fRadiusX + fRadiusX2) / 2.0;   // mid-wall ellipse
  const G4double slotB = (fRadiusY + fRadiusY2) / 2.0;
  G4Box* slotCutter = new G4Box("CupSlotCutter", 2.0*mm, fCupSlotW/2.0, fCupSlotL/2.0);
  for (G4int k = 0; k < 2 * fCupSlotN; ++k) {
    const G4int j = k % fCupSlotN;
    // Spread across the broad face, then mirrored onto the other side.
    G4double th = (-70.0 + 140.0 * j / (fCupSlotN - 1)) * deg;
    if (k >= fCupSlotN) { th = CLHEP::pi - th; }
    // Outward normal of the ellipse, which is not the radial direction.
    const G4double psi = std::atan2(std::sin(th)/slotB, std::cos(th)/slotA);
    G4RotationMatrix slotRot;
    slotRot.rotateZ(psi);
    const G4ThreeVector slotPos(slotA * std::cos(th), slotB * std::sin(th),
                                (j % 2 == 0) ? +fCupSlotZ : -fCupSlotZ);
    cupWall = new G4SubtractionSolid("TargetCupWall_" + std::to_string(k), cupWall, slotCutter,
                                     G4Transform3D(slotRot, slotPos));
  }
  fTargetCupM = cupWall;
  // fTargetCupM = new G4EllipticalTube("TargetCupM", fRadiusX2, fRadiusY2, fTargetZ2 / 2.0);
  fLogicTargetCupM = new G4LogicalVolume(fTargetCupM, fTargetCupMaterial, "TargetCupM");
  new G4PVPlacement(inNose(G4ThreeVector()), fLogicTargetCupM, "TargetCupM", fLogicNoseLHe, false, 0);

  // fTargetCupT = new G4EllipticalTube("TargetCupT", fRadiusX2, fRadiusY2, fTargetZ / 2.0);
  fLogicTargetCupT = new G4LogicalVolume(fTargetCupM, fTargetCupMaterial, "TargetCupM");
  new G4PVPlacement(inNose(G4ThreeVector(0., 4.32 * cm, 0.)), fLogicTargetCupT, "TargetCupM", fLogicNoseLHe, false, 0);

  // fTargetCupB = new G4EllipticalTube("TargetCupB", fRadiusX2, fRadiusY2, fTargetZ / 2.0);
  fLogicTargetCupB = new G4LogicalVolume(fTargetCupM, fTargetCupMaterial, "TargetCupM");
  new G4PVPlacement(inNose(G4ThreeVector(0., -4.32 * cm, 0.)), fLogicTargetCupB, "TargetCupM", fLogicNoseLHe, false, 0);
  // NMR coils mid cup
  auto outerNMR = new G4EllipticalTube("Outer", fNMRcoilX2, fNMRcoilY2,  fNMRcoilZ/2.0);
  auto innerNMR = new G4EllipticalTube("Inner", fNMRcoilX1, fNMRcoilY1,  fNMRcoilZ/2.0 + 1.0 * mm);
  fNMRcoil1 = new G4SubtractionSolid("NMRcoil1", outerNMR, innerNMR);
  // fNMRcoil1 = new G4Tubs("NMRcoil1", fNMRcoilX1, fNMRcoilX2, fNMRcoilZ / 2.0, 0., twopi);
  fLogicNMRcoil1 = new G4LogicalVolume(fNMRcoil1, fNMRcoilMaterial, "NMRcoil1");
  new G4PVPlacement(nullptr, G4ThreeVector(), fLogicNMRcoil1, "NMRcoil1", fLogicTarget, false, 0);
  // fNMRcoil2 = new G4Tubs("NMRcoil2", fNMRcoilX1, fNMRcoilX2, fNMRcoilZ / 2.0, 0., twopi);
  fNMRcoil2 = new G4SubtractionSolid("NMRcoil2", outerNMR, innerNMR);
  fLogicNMRcoil2 = new G4LogicalVolume(fNMRcoil2, fNMRcoilMaterial, "NMRcoil2");
  new G4PVPlacement(nullptr, G4ThreeVector(0., 0., 2.8 * cm), fLogicNMRcoil2, "NMRcoil2", fLogicTarget, false, 0);
  // fNMRcoil3 = new G4Tubs("NMRcoil3", fNMRcoilX1, fNMRcoilX2, fNMRcoilZ / 2.0, 0., twopi);
  fNMRcoil3 = new G4SubtractionSolid("NMRcoil3", outerNMR, innerNMR);
  fLogicNMRcoil3 = new G4LogicalVolume(fNMRcoil3, fNMRcoilMaterial, "NMRcoil3");
  new G4PVPlacement(nullptr, G4ThreeVector(0., 0., -2.8 * cm), fLogicNMRcoil3, "NMRcoil3", fLogicTarget, false, 0);
  // NMR coild set for top cup
  // fNMRcoilT1 = new G4Tubs("NMRcoilT1", fNMRcoilX1, fNMRcoilX2, fNMRcoilZ / 2.0, 0., twopi);
  fNMRcoilT1 = new G4SubtractionSolid("NMRcoilT1", outerNMR, innerNMR);
  fLogicNMRcoilT1 = new G4LogicalVolume(fNMRcoilT1, fNMRcoilMaterial, "NMRcoilT1");
  new G4PVPlacement(nullptr, G4ThreeVector(), fLogicNMRcoilT1, "NMRcoilT1", fLogicTargetTop, false, 0);
  // fNMRcoilT2 = new G4Tubs("NMRcoilT2", fNMRcoilX1, fNMRcoilX2, fNMRcoilZ / 2.0, 0., twopi);
  fNMRcoilT2 = new G4SubtractionSolid("NMRcoilT2", outerNMR, innerNMR);
  fLogicNMRcoilT2 = new G4LogicalVolume(fNMRcoilT2, fNMRcoilMaterial, "NMRcoilT2");
  new G4PVPlacement(nullptr, G4ThreeVector(0., 0., 2.8 * cm), fLogicNMRcoilT2, "NMRcoilT2", fLogicTargetTop, false, 0);
  // fNMRcoilT3 = new G4Tubs("NMRcoilT3", fNMRcoilX1, fNMRcoilX2, fNMRcoilZ / 2.0, 0., twopi);
  fNMRcoilT3 = new G4SubtractionSolid("NMRcoilT3", outerNMR, innerNMR);
  fLogicNMRcoilT3 = new G4LogicalVolume(fNMRcoilT3, fNMRcoilMaterial, "NMRcoilT3");
  new G4PVPlacement(nullptr, G4ThreeVector(0., 0., -2.8 * cm), fLogicNMRcoilT3, "NMRcoilT3", fLogicTargetTop, false, 0);
  // NMR coild set for bottom cup
  // fNMRcoilB1 = new G4Tubs("NMRcoilB1", fNMRcoilX1, fNMRcoilX2, fNMRcoilZ / 2.0, 0., twopi);
  fNMRcoilB1 = new G4SubtractionSolid("NMRcoilB1", outerNMR, innerNMR);
  fLogicNMRcoilB1 = new G4LogicalVolume(fNMRcoilB1, fNMRcoilMaterial, "NMRcoilB1");
  new G4PVPlacement(nullptr, G4ThreeVector(), fLogicNMRcoilB1, "NMRcoilB1", fLogicTargetBot, false, 0);
  // fNMRcoilB2 = new G4Tubs("NMRcoilB2", fNMRcoilX1, fNMRcoilX2, fNMRcoilZ / 2.0, 0., twopi);
  fNMRcoilB2 = new G4SubtractionSolid("NMRcoilB2", outerNMR, innerNMR);
  fLogicNMRcoilB2 = new G4LogicalVolume(fNMRcoilB2, fNMRcoilMaterial, "NMRcoilB2");
  new G4PVPlacement(nullptr, G4ThreeVector(0., 0., 2.8 * cm), fLogicNMRcoilB2, "NMRcoilB2", fLogicTargetBot, false, 0);
  // fNMRcoilB3 = new G4Tubs("NMRcoilB3", fNMRcoilX1, fNMRcoilX2, fNMRcoilZ / 2.0, 0., twopi);
  fNMRcoilB3 = new G4SubtractionSolid("NMRcoilB3", outerNMR, innerNMR);
  fLogicNMRcoilB3 = new G4LogicalVolume(fNMRcoilB3, fNMRcoilMaterial, "NMRcoilB3");
  new G4PVPlacement(nullptr, G4ThreeVector(0., 0., -2.8 * cm), fLogicNMRcoilB3, "NMRcoilB3", fLogicTargetBot, false, 0);

  // microwave horn
  std::vector<G4TwoVector> outerTriangle;
  outerTriangle.push_back(G4TwoVector(0.0, 0.0));
  outerTriangle.push_back(G4TwoVector(8.0 * cm, 0.0));
  outerTriangle.push_back(G4TwoVector(4.0 * cm, 16.0 * cm));
  G4double outerLength = 2.0 * cm; // thickness along axis (half-length is 1 cm)
  G4ExtrudedSolid *outerPrism = new G4ExtrudedSolid("OuterPrism", outerTriangle, outerLength / 2, G4TwoVector(), 1.0, G4TwoVector(), 1.0);
  std::vector<G4TwoVector> innerTriangle;
  innerTriangle.push_back(G4TwoVector(0.1 * cm, 0.1 * cm));
  innerTriangle.push_back(G4TwoVector(7.9 * cm, 0.1 * cm));
  innerTriangle.push_back(G4TwoVector(4.0 * cm, 15.9 * cm));
  G4double innerLength = 1.8 * cm;
  G4ExtrudedSolid *innerPrism = new G4ExtrudedSolid("InnerPrism", innerTriangle, innerLength / 2, G4TwoVector(), 1.0, G4TwoVector(), 1.0);
  G4SubtractionSolid *hollowTriangularHorn = new G4SubtractionSolid("Horn", outerPrism, innerPrism, 0, /* No rotation*/ G4ThreeVector(0, 0, 0));
  // Assign the member, do not shadow it.  This was a local G4LogicalVolume*
  // of the same name, so the member stayed null and /testhadr/HornMat could
  // never reach the horn.  It went unnoticed because the macro asks for the
  // G4_Cu the constructor already set.
  fLogicHorn = new G4LogicalVolume(hollowTriangularHorn, fHornMaterial, "HornLogical");
  // Yrotation->inverse(), not Yrotation: G4PVPlacement(pRot, ...) takes the
  // rotation of the mother frame (passive) while G4Transform3D takes the
  // rotation of the object (active), so reproducing the original placement
  // needs the inverse.  Passing Yrotation directly turned rotateY(-90) into
  // rotateY(+90), which sent the extruded polygon's local x axis to -z and
  // swung the horn from z = -4..+4 cm (centred on the target, inside the
  // nose) round to z = -4..-12 cm, 7.25 cm outside the helium wall.
  // z tied to the cup length rather than hardcoded: the horn spans the target,
  // and with fTargetZ now 7.7 cm per drawing E1039 a fixed -4 cm left it
  // overhanging the downstream face and clipping the ladder plate by 1 mm.
  new G4PVPlacement(lheXform.inverse() * G4Transform3D(Yrotation->inverse(), G4ThreeVector(0.0 * cm, 6.5 * cm, -fTargetZ/2.0)),
                    fLogicHorn, "HornPhys", fLogicNoseLHe, false, 0);

  //Target Ladder side and base, per drawing E1039 rev 2.
  //
  // Downstream of the cups, so the beam leaves through it (it enters the free
  // end).  The plate carries three oval openings that the cups sit in; it was
  // previously modelled as a solid box, which put 2.32 mm of material across
  // the full beam aperture.  With the plate solid and made of stainless, the
  // beam crossed 1.86 g/cm2 here; with the openings cut and the drawing's
  // Al 6061, it crosses the 0.5 mm lid alone, 0.135 g/cm2.
  //
  // Order along the beam, which travels -z and leaves through this end:
  //
  //     ammonia | plate 2.32 | lid 0.50 | helium
  //            -38.5      -40.82     -41.32 mm
  //
  // The lid seals the opening from the far face of the plate, not from
  // between the cup and the plate: it was built the other way round, which
  // put it on the cup side and pushed the plate 0.5 mm further out.  The
  // drawing agrees - its 77.00 runs from the plate's cup-side face to the
  // free end of the cup, so the cup butts straight against the plate with
  // nothing in between, and the FRONT view shows the lid lying on the outer
  // face with the two lid screws driven through it.
  //
  // The beam crosses the same 0.5 mm of Al 6061 and 2.32 mm of opening
  // either way, so the on-axis budget is unchanged; what changes is which
  // side of the aluminium the seal is on, and therefore that the 2.32 mm of
  // opening is now inboard of it.  See the note on that cavity below.
  const G4double cupY[3] = { 0.0, +4.32*cm, -4.32*cm };
  const G4double plateY  = +4.0*cm;                      // plate centre in y
  const G4double plateZc = -fTargetZ/2.0 - fLadderSideZ/2.0;
  const G4double lidZc   = -fTargetZ/2.0 - fLadderSideZ - fLidZ/2.0;
  const G4double foilZc  = +fTargetZ/2.0 + fFoilZ/2.0;   // foil, just upstream

  G4VSolid* ladderPlate = new G4Box("LadderPlateSolid",
                                    fLadderSideX/2., fLadderSideY/2., fLadderSideZ/2.);
  // Over-long in z so the subtraction leaves no coincident faces.
  G4EllipticalTube* ladderHole = new G4EllipticalTube("LadderHole",
                                    fLadderApertureX, fLadderApertureY, fLadderSideZ);
  for (int i = 0; i < 3; ++i) {
    ladderPlate = new G4SubtractionSolid("LadderPlate_" + std::to_string(i), ladderPlate, ladderHole,
                                         nullptr, G4ThreeVector(0., cupY[i] - plateY, 0.));
  }
  fLogicLadderSide = new G4LogicalVolume(ladderPlate, fLadderMaterial, "SolidLadderSide");
  new G4PVPlacement(inNose(G4ThreeVector(0.0, plateY, plateZc)),
                    fLogicLadderSide, "SolidLadderSide", fLogicNoseLHe, false, 0);

  // Cup windows.  The cup is a tube open at both ends; the ammonia is retained
  // by a 0.5 mm Al 6061 lid on the ladder side and a 0.016 mm Al foil on the
  // free side, while liquid helium permeates through.  Both span the cup bore,
  // which is what the beam actually crosses.
  // Sized to the outside of the cup, not the bore.  With the bore at the
  // drawing's 27.38 it is shorter than the plate's 28.00 opening, so a lid
  // cut to the bore would leave the opening unsealed top and bottom; the
  // hardware's lid covers the cup end face, wall and all.
  G4EllipticalTube* lidSolid  = new G4EllipticalTube("CupLidSolid",  fRadiusX2, fRadiusY2, fLidZ/2.0);
  G4EllipticalTube* foilSolid = new G4EllipticalTube("CupFoilSolid", fRadiusX2, fRadiusY2, fFoilZ/2.0);
  fLogicCupLid  = new G4LogicalVolume(lidSolid,  fLidMaterial,  "CupLid");
  fLogicCupFoil = new G4LogicalVolume(foilSolid, fFoilMaterial, "CupFoil");
  for (int i = 0; i < 3; ++i) {
    new G4PVPlacement(inNose(G4ThreeVector(0., cupY[i], lidZc)),
                      fLogicCupLid,  "CupLid",  fLogicNoseLHe, false, i);
    new G4PVPlacement(inNose(G4ThreeVector(0., cupY[i], foilZc)),
                      fLogicCupFoil, "CupFoil", fLogicNoseLHe, false, i);
  }

  // Ladder base, per drawing E1039 rev 2: a cradle of formed Al 6061 sheet
  // hung from the foot of the plate, with the bottom cup sitting in it.  It
  // was modelled as a solid 23 x 10 x 77 mm bar floating 9 mm clear of the
  // plate, which is neither the shape nor the place: the BACK view shows it
  // end-on as an open U, and the section view cuts it at the centreline and
  // gives a 2.32 mm band, so it is a shell.  Solid, it carried 48 g of
  // aluminium where the hardware has about 16 g.
  const G4double baseAX      = fLadderBaseX / 2.0;   // 11.50 mm half-width
  const G4double baseAY      = fLadderBaseY;         // 10.00 mm deep
  const G4double plateBottom = plateY - fLadderSideY / 2.0;
  G4VSolid* baseOuter = new G4EllipticalTube("LadderBaseOuter", baseAX, baseAY, fLadderBaseZ/2.0);
  // Over-long in z so the subtraction leaves no coincident end faces.
  G4VSolid* baseInner = new G4EllipticalTube("LadderBaseInner", baseAX - fLadderBaseWallT,
                                             baseAY - fLadderBaseWallT, fLadderBaseZ);
  G4VSolid* baseShell = new G4SubtractionSolid("LadderBaseShell", baseOuter, baseInner);
  // Keep the lower half only: the cradle is open upward, where the cup sits.
  G4VSolid* baseTopHalf = new G4Box("LadderBaseTopHalf", baseAX, baseAY, fLadderBaseZ);
  fSolidLadderBase = new G4SubtractionSolid("SolidLadderBase", baseShell, baseTopHalf,
                                            nullptr, G4ThreeVector(0., baseAY, 0.));
  fLogicLadderBase = new G4LogicalVolume(fSolidLadderBase, fLadderMaterial, "SolidLadderBase");
  new G4PVPlacement(inNose(G4ThreeVector(0., plateBottom, 0.)),
                    fLogicLadderBase, "SolidLadderBase", fLogicNoseLHe, false, 0);

  // Cup and lid mounting screws, 316 SS.  Four per cup at the corners of the
  // opening's bounding box - the drawing dimensions 18.88 in x and 28.00 in y
  // screw-centre to screw-centre, which puts them exactly there - plus the
  // two that carry the base at the foot of the plate.  The shanks are placed
  // as daughters of the plate and of the flange, so they displace material
  // without holes having to be cut in either solid.  They are driven from the
  // back, the cup side: the heads sit proud of the flange facing upstream,
  // not out beyond the lid.  They were the other way round.
  // Rectangular KelF flange at the ladder end of each cup.  The body is oval
  // the whole way, but the last 1.25 mm flares out to a rectangle that seats
  // on the plate and carries the four mounting screws.  Cut as the rectangle
  // minus the cup's outside, so it is only the material outboard of the oval
  // and butts against the wall rather than duplicating it.
  const G4double flangeZc = -fTargetZ/2.0 + fCupWallT/2.0;
  G4VSolid* flangePlate = new G4Box("CupFlangeOuter", fCupFlangeX/2., fCupFlangeY/2., fCupWallT/2.);
  // Over-long in z so the subtraction leaves no coincident end faces.
  G4VSolid* flangeBore  = new G4EllipticalTube("CupFlangeBore", fRadiusX2, fRadiusY2, fCupWallT);
  G4VSolid* flangeSolid = new G4SubtractionSolid("CupFlangeSolid", flangePlate, flangeBore);
  fLogicCupFlange = new G4LogicalVolume(flangeSolid, fTargetCupMaterial, "CupFlange");
  for (int i = 0; i < 3; ++i) {
    new G4PVPlacement(inNose(G4ThreeVector(0., cupY[i], flangeZc)),
                      fLogicCupFlange, "CupFlange", fLogicNoseLHe, false, i);
  }

  G4Tubs* screwShank = new G4Tubs("ScrewShankSolid", 0., fScrewShankR, fLadderSideZ/2.0, 0., twopi);
  G4Tubs* screwFlangeShank = new G4Tubs("ScrewFlangeShankSolid", 0., fScrewShankR, fCupWallT/2.0, 0., twopi);
  G4Tubs* screwHead  = new G4Tubs("ScrewHeadSolid",  0., fScrewHeadR,  fScrewHeadZ/2.0, 0., twopi);
  fLogicScrewShank = new G4LogicalVolume(screwShank, fScrewMaterial, "ScrewShank");
  G4LogicalVolume* logicFlangeShank =
      new G4LogicalVolume(screwFlangeShank, fScrewMaterial, "ScrewShank");
  fLogicScrewHead  = new G4LogicalVolume(screwHead,  fScrewMaterial, "ScrewHead");
  const G4double headZc = -fTargetZ/2.0 + fCupWallT + fScrewHeadZ/2.0;
  // The four shanks through the flange go in once, not once per cup: the
  // three flanges share a logical volume, so a daughter comes with each copy.
  G4int nFlangeScrew = 0;
  for (G4int ix = -1; ix <= 1; ix += 2)
    for (G4int iy = -1; iy <= 1; iy += 2)
      new G4PVPlacement(nullptr,
                        G4ThreeVector(ix * fLadderApertureX, iy * fLadderApertureY, 0.),
                        logicFlangeShank, "ScrewShank", fLogicCupFlange, false, nFlangeScrew++);

  G4int nScrew = 0;
  // hasHead is false for the two that carry the base: they are below the
  // bottom cup, with no flange to pass through and nothing to stand proud of.
  auto placeScrew = [&](G4double sx, G4double sy, G4bool hasHead) {
    new G4PVPlacement(nullptr, G4ThreeVector(sx, sy - plateY, 0.),
                      fLogicScrewShank, "ScrewShank", fLogicLadderSide, false, nScrew);
    if (hasHead) {
      new G4PVPlacement(inNose(G4ThreeVector(sx, sy, headZc)),
                        fLogicScrewHead, "ScrewHead", fLogicNoseLHe, false, nScrew);
    }
    ++nScrew;
  };
  for (int i = 0; i < 3; ++i)
    for (G4int ix = -1; ix <= 1; ix += 2)
      for (G4int iy = -1; iy <= 1; iy += 2)
        placeScrew(ix * fLadderApertureX, cupY[i] + iy * fLadderApertureY, true);
  for (G4int ix = -1; ix <= 1; ix += 2)
    placeScrew(ix * fLadderApertureX, plateBottom + 3.0 * mm, false);


  // (NoseLHe and Nose are built near the top of Construct(), before the target
  // assembly, because that assembly is now placed inside NoseLHe.)

  // St steel block (222.25-59.88)mm + some geometry at the end
  boxSolid = new G4Box("boxSolid", 100.07 * mm, 758.76 * mm, 40.16 * mm);
  fSolidStDisc = new G4Tubs("StDisc", fStDiscR, fStDiscR2, fStDiscZ / 2.0, 0., twopi);
  subtractShape = new G4SubtractionSolid("SubtractedTubs", fSolidStDisc, boxSolid, 0, G4ThreeVector());
  fLogicStDisc = new G4LogicalVolume(subtractShape, fStDiscMaterial, "StDisc");
  new G4PVPlacement(Xrotation, G4ThreeVector(), fLogicStDisc, "StDisc", fLogicWorld, false, 0);

  // fSolidStDisc = new G4Tubs("StDisc",fStDiscR,fStDiscR2, fStDiscZ,0.,twopi);
  // fLogicStDisc = new G4LogicalVolume( fSolidStDisc,fStDiscMaterial,"StDisc");
  // new G4PVPlacement(Xrotation,G4ThreeVector(),fLogicStDisc,"StDisc",fLogicWorld,false,0);

  // Al Shield skirt 2.79mm
  fSolidAlCover = new G4Tubs("AlCover", fAlCoverR, fAlCoverR2, fAlCoverZ / 2.0, 0., twopi);
  subtractShape2 = new G4SubtractionSolid("SubtractedTubs2", fSolidAlCover, boxSolid, 0, G4ThreeVector());
  fLogicAlCover = new G4LogicalVolume(subtractShape2, fAlCoverMaterial, "AlCover");
  // fLogicAlCover = new G4LogicalVolume( fTargetMidCuplCover,fAlCoverMaterial,"AlCover");
  new G4PVPlacement(Xrotation, G4ThreeVector(), fLogicAlCover, "AlCover", fLogicWorld, false, 0);

  // St steel outer case thickness 5.54mm
  fSolidStCover = new G4Tubs("StCover", fStCoverR, fStCoverR2, fStCoverZ / 2.0, 0., twopi);
  subtractShape3 = new G4SubtractionSolid("SubtractedTubs3", fSolidStCover, boxSolid, 0, G4ThreeVector());
  fLogicStCover = new G4LogicalVolume(subtractShape3, fStCoverMaterial, "StCover");
  // fLogicStCover = new G4LogicalVolume( fSolidStCover,fStCoverMaterial,"StCover");
  new G4PVPlacement(Xrotation, G4ThreeVector(), fLogicStCover, "StCover", fLogicWorld, false, 0);

  // Luminosity Monitor volume
  /*G4double sliceLumiZ = fLumiZ / 4.0;
  fSolidL = new G4Tubs("Lumi", 0., fLumiR, sliceLumiZ / 2.0, 0., twopi);
  fLogicLumi = new G4LogicalVolume(fSolidL, fLumiMaterial, "Lumi");
  G4double z = sliceLumiZ - fLumiZ;
  for (G4int i = 0; i < 4; i++)
  {
    new G4PVPlacement(Yrotation, G4ThreeVector(-153.035 * cm + z, 0.0, 0.0), fLogicLumi, "Lumi", fLogicWorld, false, i);
    z += sliceLumiZ;
  }*/

// Luminosity telescope, per Eljen drawing 4467-2725 (M540-20x5/200-ACU) and
// the ACU design note of 1 Dec 2022.  Four identical assemblies on a rail in
// a 4 x 4 x 36 inch cavity in the shielding, viewing the target at 90 deg.
//
// The scintillator was 101.6 mm across, which is the *cavity* width, not the
// scintillator: the drawing gives 51 mm.  That is four times the area and so
// about four times the acceptance.  fLumiZ (914.4 mm) is likewise the cavity
// length, which is right for the rail but was being used as the span to
// divide into four.
//
// Assembly internals along the axis, from the scintillator end:
//     styrofoam 12.7 | EJ-200 12.7 | EJ-560 pad 6 | ETEL 9215SB 96 | divider
// inside a mumetal light shield, 200.4 mm long over 63.8 mm diameter.
//
// B1 and B2 are mounted the other way round from B3 and B4 -- the 2019 install
// log records PMT 1 being turned so its photocathode faces the target, to put
// the bases out of the worst of the flux and to lengthen the lever arm of the
// coincidence.  So the scintillators are NOT evenly spaced: within each slot a
// scintillator sits 19 mm from one end of a 200 mm assembly, and which end
// depends on the counter.  Spacing them evenly, as before, put B1 and B2 about
// 150 mm from where they are.
const G4double kIn        = 25.4 * mm;
const G4double asmLen     = 7.89 * kIn;        // 200.4 mm overall
const G4double asmOD      = 2.51 * kIn;        // 63.8 mm over the shield
const G4double shieldWall = 1.0 * mm;          // not dimensioned on the drawing
const G4double scintD     = 51.0 * mm;
const G4double scintT     = 12.7 * mm;
const G4double padD       = 51.0 * mm;
const G4double padT       =  6.0 * mm;
const G4double foamD      = 50.8 * mm;         // the drawing's 2.00 x 0.50 inch
const G4double foamT      = 12.7 * mm;
const G4double pmtOD      = 51.5 * mm;         // 9215B envelope
const G4double pmtLen     = 96.0 * mm;
const G4double pmtWall    =  1.5 * mm;
const G4double divD       = 51.0 * mm;
// The drawing gives a 30 mm envelope behind the PMT for the voltage divider,
// and that envelope used to be filled with SOLID bakelite: 3.75 g/cm2, which
// is 62% of everything a particle crosses in an assembly on axis.  A real
// divider is a PCB carrying resistors -- 1.6 mm of board plus components, so
// nearer 0.25 g/cm2.  A 14x overestimate on the densest item in the stack.
//
// It matters because the counters are in a line: anything reaching B4 crosses
// B1, B2 and B3 first.  At 6.07 g/cm2 per assembly that was 18.2 g/cm2 of
// shadow on B4 (~0.42 X0) that B1 does not have, which is the right shape to
// explain B4/B2 coming out at 0.095 against a measured 0.278.  The rest of
// the envelope is left empty; it is air in the real can, 0.004 g/cm2.
const G4double divT       = 2.0 * mm;          // PCB plus components, smeared

// Distances of each part's centre from the scintillator-end face.
const G4double uFoam  = foamT/2.0;
const G4double uScint = foamT + scintT/2.0;
const G4double uPad   = foamT + scintT + padT/2.0;
const G4double uPmt   = foamT + scintT + padT + pmtLen/2.0;
const G4double uDiv   = foamT + scintT + padT + pmtLen + divT/2.0;   // board sits at the PMT base
const G4double uCentre = asmLen/2.0;           // assembly centre, same datum

fSolidL = new G4Tubs("Lumi", 0., scintD/2.0, scintT/2.0, 0., twopi);
fLogicLumi = new G4LogicalVolume(fSolidL, fLumiMaterial, "Lumi");

G4VSolid* sShield = new G4Tubs("LumiShield", asmOD/2.0 - shieldWall, asmOD/2.0,
                               asmLen/2.0, 0., twopi);
G4VSolid* sFoam   = new G4Tubs("LumiFoam", 0., foamD/2.0, foamT/2.0, 0., twopi);
G4VSolid* sPad    = new G4Tubs("LumiPad",  0., padD/2.0,  padT/2.0,  0., twopi);
G4VSolid* sPmt    = new G4Tubs("LumiPMT",  pmtOD/2.0 - pmtWall, pmtOD/2.0,
                               pmtLen/2.0, 0., twopi);
// The entrance window closes the bore of the envelope, so it is sized to
// the inner radius: a full-diameter disc would sit inside the shell.
G4VSolid* sPmtWin = new G4Tubs("LumiPMTWindow", 0., pmtOD/2.0 - pmtWall, pmtWall/2.0, 0., twopi);
G4VSolid* sDiv    = new G4Tubs("LumiDivider", 0., divD/2.0, divT/2.0, 0., twopi);

G4LogicalVolume* lShield = new G4LogicalVolume(sShield, G4Material::GetMaterial("Mumetal"), "LumiShield");
G4LogicalVolume* lFoam   = new G4LogicalVolume(sFoam, G4Material::GetMaterial("Styrofoam"), "LumiFoam");
G4LogicalVolume* lPad    = new G4LogicalVolume(sPad, G4Material::GetMaterial("EJ560"), "LumiPad");
G4LogicalVolume* lPmt    = new G4LogicalVolume(sPmt, G4NistManager::Instance()->FindOrBuildMaterial("G4_Pyrex_Glass"), "LumiPMT");
G4LogicalVolume* lPmtWin = new G4LogicalVolume(sPmtWin, G4NistManager::Instance()->FindOrBuildMaterial("G4_Pyrex_Glass"), "LumiPMTWindow");
G4LogicalVolume* lDiv    = new G4LogicalVolume(sDiv, G4NistManager::Instance()->FindOrBuildMaterial("G4_BAKELITE"), "LumiDivider");

// Front face of the 36 inch cavity, and the datum for everything in it: the
// telescope, the iron block and the rail all start here and run downstream.
// 60.25 inches from the target centre to the bore's starting face, measured
// in the hall on 2026-10-27.  It had been the 60.25 inches off Pate's slide
// 23, which is a drawing; the measurement agrees with it.
const G4double kCavityFace = -153.035 * cm;

// Slot centres on the rail, keeping the pitch the geometry already had.
const G4double slotPitch = fLumiZ / 4.0;       // 228.6 mm, the 36 inch cavity
for (G4int i = 1; i <= 4; i++) {
    // Assembly i's FRONT FACE sits at kCavityFace - (i-1)*slotPitch, so the
    // first one starts on the bore face rather than 11.6 cm inside it.  The
    // slot centre is half an assembly further downstream.  This keeps the
    // 229/391/229 mm scintillator spacing from the 2019 install log: the
    // whole telescope translates, its internal layout does not change.
    //
    // Four 200.4 mm assemblies on a 228.6 mm pitch span 886.2 mm of the
    // 914.4 mm cavity, leaving 28 mm at the back -- the ACU note's
    // "sized to fill most of" it.
    const G4double slotX = kCavityFace - (i - 1) * slotPitch - asmLen / 2.0;
    // +1 when the scintillator faces the target (B1, B2), -1 when it faces
    // the back of the cavity (B3, B4).  The target is at larger x.
    const G4double sgn = (i <= 2) ? +1.0 : -1.0;
    auto place = [&](G4double u, G4LogicalVolume* lv, const char* nm, G4int copy) {
        new G4PVPlacement(Yrotation,
                          G4ThreeVector(slotX + sgn * (uCentre - u), 0.0, 0.0),
                          lv, nm, fLogicWorld, false, copy);
    };
    place(uScint, fLogicLumi, "Lumi",          i);   // copy 1..4 = B1..B4
    place(uFoam,  lFoam,      "LumiFoam",      i);
    place(uPad,   lPad,       "LumiPad",       i);
    place(uPmt,   lPmt,       "LumiPMT",       i);
    place(uPad + padT/2.0 + pmtWall/2.0, lPmtWin, "LumiPMTWindow", i);
    place(uDiv,   lDiv,       "LumiDivider",   i);
    place(uCentre, lShield,   "LumiShield",    i);
}

// G4double sliceLumiZ = 5.0 * cm;
// G4double lumiSpacing = 23.0 * cm;
// G4double baseX = -153.035 * cm;

// fSolidL = new G4Tubs("Lumi", 0., fLumiR, sliceLumiZ / 2.0, 0., twopi);
// fLogicLumi = new G4LogicalVolume(fSolidL, fLumiMaterial, "Lumi");

// for (G4int i = 0; i < 4; i++) {
//     // Lumi 1 and 2: active volume points in +X
//     if (i == 0 || i == 1) {
//         // Position is the center of 5 cm thick slab starting at: baseX + i * 23 cm
//         G4double xStart = baseX + i * lumiSpacing;
//         G4double xCenter = xStart + sliceLumiZ / 2.0;
//         new G4PVPlacement(Yrotation, G4ThreeVector(xCenter, 0.0, 0.0),
//                           fLogicLumi, "Lumi", fLogicWorld, false, i);
//     } 
//     // Lumi 3 and 4: active volume points in -X
//     else {
//         // Position is the center of 5 cm thick slab ending at: baseX - (i - 2) * 23 cm
//         G4double xEnd = baseX - (i - 2) * lumiSpacing;
//         G4double xCenter = xEnd - sliceLumiZ / 2.0;
//         new G4PVPlacement(Yrotation, G4ThreeVector(xCenter, 0.0, 0.0),
//                           fLogicLumi, "Lumi", fLogicWorld, false, i);
//     }
// }

  // Concrete shielding around lumi monitors
  // Shielding: 2m x 2m x 0.5m box with 10cm x 10cm hole for detectors
  G4double shieldSizeYZ = 2.0 * m;  // 2m x 2m cross-section
  // 1 m along X so the block spans all four NaI discs.  At 0.5 m it reached
  // only x = -2030 mm, covering discs 1 and 2 (x = -1746, -1975) while discs
  // 3 and 4 (x = -2203, -2432) sat outside it entirely.
  G4double shieldThickness = 1.0 * m;  // 1m thick along X
  // The cavity itself, 4 x 4 inches, per the ACU design note of 1 Dec 2022:
  // "Required to fit in a small (4 x 4 x 36 inch) cavity at 90 degree
  // position", and the telescope was "sized to fill most of" it.  The hole is
  // not sized from the detector -- the detector was sized from the hole, which
  // is why the whole stack (rail, carriage, U-channel, assembly) comes in at
  // 2.51 inches over the mumetal.
  //
  // It was 12 cm, widened only so the old 101.6 mm NaI discs would clear it.
  // Those discs were the cavity width mistaken for the scintillator, and with
  // the telescope rebuilt to the drawing the reason for the 12 cm is gone.
  // This sets the acceptance directly: the counters sit inside the bore, so
  // this square is the aperture through which they see the beam line.  At
  // 12 cm B4 accepts 30.7 cm of beam path, at 10.16 cm it accepts 26.0 cm --
  // and 26 cm is what Pate backed out of the measured count-rate ratio.
  G4double holeSize = 10.16 * cm;  // 4 inch square cavity

  // Create outer box
  G4Box* outerShield = new G4Box("OuterShield",
                                  shieldThickness/2.0,
                                  shieldSizeYZ/2.0,
                                  shieldSizeYZ/2.0);

  // Create inner hole (box to subtract)
  G4Box* innerHole = new G4Box("InnerHole",
                                shieldThickness/2.0 + 1.0*mm,  // slightly longer to ensure clean subtraction
                                holeSize/2.0,
                                holeSize/2.0);

  // ----------------------------------------------------------------------
  // Iron shield block, measured in the hall 2026-10-26.
  //
  // The counters do not sit in bare concrete.  An 18 x 18.5 inch iron block
  // runs the full 36 inch length of the telescope, and the 4 x 4 inch bore is
  // NOT centred in it: there is 6 cm of iron between the bore and the block
  // edge on the beam side and below, and about 30 cm on the other two sides.
  // 187 litres of it, ~1470 kg, and none of it was in the model.
  //
  // It matters because iron is a far shorter shield than concrete:
  //   iron     X0  1.76 cm   lambda_I 16.8 cm
  //   concrete X0 11.55 cm   lambda_I 41.2 cm
  // so anything that used to leak sideways through concrete to a counter is
  // stopped here instead, and the bore becomes much closer to the sole
  // aperture.  The off-centre bore also means the four counters do not all
  // see the same shield thickness, which can tilt counter-to-counter ratios.
  const G4double ironZ = 18.0 * 2.54 * cm;      // along the beam
  const G4double ironY = 18.5 * 2.54 * cm;      // vertical
  const G4double ironX = 36.0 * 2.54 * cm;      // along the telescope
  // Bore on the telescope axis, 6 cm in from the beam-side and bottom faces.
  const G4double ironYc = +(ironY/2.0 - (6.0*cm + holeSize/2.0));
  const G4double ironZc = -(ironZ/2.0 - (6.0*cm + holeSize/2.0));
  // Starts on the bore face and runs its full 36 inches downstream, same as
  // the telescope and the rail it carries.  It was -210.19 cm, from centring
  // it on the telescope with the scintillator thickness dropped out of the
  // slot formula -- wrong on both counts.
  const G4double ironXc = kCavityFace - ironX / 2.0;
  G4double shieldXpos = kCavityFace - shieldThickness/2.0;

  G4Box* ironOuter = new G4Box("IronOuter", ironX/2., ironY/2., ironZ/2.);
  G4Box* ironBore  = new G4Box("IronBore",  ironX/2. + 1.0*mm, holeSize/2., holeSize/2.);
  G4VSolid* ironSolid = new G4SubtractionSolid("IronShield", ironOuter, ironBore,
                          nullptr, G4ThreeVector(0., -ironYc, -ironZc));
  G4LogicalVolume* lIron = new G4LogicalVolume(ironSolid,
                          G4NistManager::Instance()->FindOrBuildMaterial("G4_Fe"), "IronShield");
  new G4PVPlacement(nullptr, G4ThreeVector(ironXc, ironYc, ironZc),
                    lIron, "IronShield", fLogicWorld, false, 0);

  // Subtract hole from outer box
  fConcreteShield = new G4SubtractionSolid("ConcreteShield", outerShield, innerHole);
  // ...and carve out the iron block so the two do not overlap.  The iron now
  // starts on the bore face and is 36 inches long, so it sits entirely inside
  // the 1 m of concrete, which runs 8.6 cm further downstream.
  G4Box* ironEnvelope = new G4Box("IronEnvelope", ironX/2., ironY/2., ironZ/2.);
  fConcreteShield = new G4SubtractionSolid("ConcreteShield", fConcreteShield, ironEnvelope,
                      nullptr, G4ThreeVector(ironXc - shieldXpos, ironYc, ironZc));

  // Create logical volume
  fLogicConcreteShield = new G4LogicalVolume(fConcreteShield, fConcreteMaterial, "ConcreteShield");

  // Position: centered at X = -153.035 cm - 25 cm = -178.035 cm (middle of 0.5m thickness)
  new G4PVPlacement(nullptr,
                    G4ThreeVector(shieldXpos, 0.0, 0.0),
                    fLogicConcreteShield,
                    "ConcreteShield",
                    fLogicWorld,
                    false,
                    0);

  // ----------------------------------------------------------------------
  // Diagonal aluminium support, measured in the hall 2026-10-26.
  //
  // Found with a torch shone from the lumi rack toward the magnet: the beam
  // lands on this block, so it is genuinely in the line of sight.  5 cm of Al
  // along the telescope axis is 13.5 g/cm2, 0.56 X0 -- three times the whole
  // beam path through the target, sitting in front of a detector where 93% of
  // hits are photons and electrons.  Whether it suppresses or enhances is not
  // obvious: 0.56 X0 converts most photons but is also where a shower starts
  // building, so it may put out more than it takes in.
  //
  // It does not shadow the whole sightline -- about 60% of the aperture still
  // sees the telescope and the block covers the remaining 40%.  y0 below is
  // tuned to give exactly that: the sightline bundle is only 2.95 cm across
  // at this x, so 1 cm either way takes the shadow to 80% or 23%.
  const G4double diagX = 5.0 * cm;      // along the telescope axis
  const G4double diagY = 100.0 * cm;    // tall
  const G4double diagZ = 10.0 * cm;     // across the beam
  // 4 cm beyond StCover's outer radius, plus half its own thickness.
  const G4double diagXc = -(fStCoverR2 + 4.0*cm + diagX/2.0);
  const G4double diagYc = -7.4 * cm;    // gives 40% shadowing; refine if measured
  G4Box* diagSolid = new G4Box("DiagSupportSolid", diagX/2., diagY/2., diagZ/2.);
  G4LogicalVolume* lDiag = new G4LogicalVolume(diagSolid,
                             G4Material::GetMaterial("Al6061"), "DiagSupport");
  // Top leans toward +z, the side the beam arrives from.  G4Transform3D takes
  // the active rotation, so this is the object's own tilt, not the mother's.
  G4RotationMatrix diagRot; diagRot.rotateX(45.0*deg);
  new G4PVPlacement(G4Transform3D(diagRot, G4ThreeVector(diagXc, diagYc, 0.)),
                    lDiag, "DiagSupport", fLogicWorld, false, 0);

  // ----------------------------------------------------------------------
  // Rail the telescope sits on: an aluminium U-channel running the full
  // length of the cavity.  10 cm base, 2.5 cm sides, 6 mm plate throughout,
  // so 9 cm2 of metal in cross-section and about 2.2 kg in all.  Small next
  // to the iron, but it sits directly under the counters where scattered
  // particles pass.
  const G4double railT = 6.0 * mm, railW = 10.0 * cm, railH = 2.5 * cm;
  const G4double railTop = -(63.8*mm/2.0);          // assemblies rest on it
  G4Material* al6061 = G4Material::GetMaterial("Al6061");
  G4Box* railBase = new G4Box("RailBase", ironX/2., railT/2., railW/2.);
  G4LogicalVolume* lRailBase = new G4LogicalVolume(railBase, al6061, "RailBase");
  new G4PVPlacement(nullptr, G4ThreeVector(ironXc, railTop - railT/2., 0.),
                    lRailBase, "RailBase", fLogicWorld, false, 0);
  G4Box* railSide = new G4Box("RailSide", ironX/2., railH/2., railT/2.);
  G4LogicalVolume* lRailSide = new G4LogicalVolume(railSide, al6061, "RailSide");
  for (G4int sgn = -1; sgn <= 1; sgn += 2)
    new G4PVPlacement(nullptr,
      G4ThreeVector(ironXc, railTop + railH/2., sgn * (railW/2. - railT/2.)),
      lRailSide, "RailSide", fLogicWorld, false, (sgn+1)/2);

  // colors
  G4VisAttributes zero = G4VisAttributes::GetInvisible();
  G4VisAttributes redCcolor(G4Colour(1., 0.0, 0.0));
  G4VisAttributes blueCcolor(G4Colour(.0, 0.0, 1.0));
  G4VisAttributes brownCcolor(G4Colour(0.45, 0.25, 0.0));
  G4VisAttributes whiteCcolor(G4Colour(1.0, 1.0, 1.0));
  G4VisAttributes orangeCcolor(G4Colour(1.0, 0.3, 0.0));
  G4VisAttributes yellowCcolor(G4Colour(1.0, 1.0, 0.0));
  G4VisAttributes greenCcolor(G4Colour(0.0, 1.0, 0.0));
  G4VisAttributes cyanCcolor(G4Colour(0.0, 1.0, 1.0));

  fLogicWorld->SetVisAttributes(zero);
  fLogicTarget->SetVisAttributes(cyanCcolor);
  fLogicTargetTop->SetVisAttributes(redCcolor);
  fLogicTargetBot->SetVisAttributes(redCcolor);
  fLogicTargetCupM->SetVisAttributes(whiteCcolor);
  fLogicTargetCupT->SetVisAttributes(whiteCcolor);
  fLogicTargetCupB->SetVisAttributes(whiteCcolor);
  fLogicNMRcoil1->SetVisAttributes(whiteCcolor);
  fLogicNMRcoil2->SetVisAttributes(whiteCcolor);
  fLogicNMRcoil3->SetVisAttributes(whiteCcolor);
  fLogicNMRcoilT1->SetVisAttributes(whiteCcolor);
  fLogicNMRcoilT2->SetVisAttributes(whiteCcolor);
  fLogicNMRcoilT3->SetVisAttributes(whiteCcolor);
  fLogicNMRcoilB1->SetVisAttributes(whiteCcolor);
  fLogicNMRcoilB2->SetVisAttributes(whiteCcolor);
  fLogicNMRcoilB3->SetVisAttributes(whiteCcolor);
  fLogicHorn->SetVisAttributes(yellowCcolor);
  fLogicLadderSide->SetVisAttributes(whiteCcolor);
  fLogicLadderBase->SetVisAttributes(whiteCcolor);
  fLogicNoseLHe->SetVisAttributes(whiteCcolor);
  fLogicAlCover->SetVisAttributes(redCcolor);
  fLogicNose->SetVisAttributes(yellowCcolor);
  fLogicStCover->SetVisAttributes(blueCcolor);
  fLogicStDisc->SetVisAttributes(greenCcolor);
  fLogicLumi->SetVisAttributes(cyanCcolor);
  fLogicConcreteShield->SetVisAttributes(brownCcolor);
  lIron->SetVisAttributes(blueCcolor);
  lDiag->SetVisAttributes(greenCcolor);
  lRailBase->SetVisAttributes(whiteCcolor);
  lRailSide->SetVisAttributes(whiteCcolor);


  G4cout << *(G4Material::GetMaterialTable()) << G4endl;
  return fPhysWorld;
}

void DetectorConstruction::ConstructSDandField()
{
  if (!fInitialized)
  {
    // Prepare sensitive detectors
    // Target SD
    TargetSD *fTargetSD = new TargetSD("targetSD");
    (G4SDManager::GetSDMpointer())->AddNewDetector(fTargetSD);
    fLogicTarget->SetSensitiveDetector(fTargetSD);

    // Lumi SD
    LumiSD *fLumiSD = new LumiSD("LumiSD");
    (G4SDManager::GetSDMpointer())->AddNewDetector(fLumiSD);
    fLogicLumi->SetSensitiveDetector(fLumiSD);

//    // ========================================
//    // Magnetic Field Setup - Custom Field with Radial Decay
//    // ========================================

//    // Field parameters for SpinQuest superconducting magnet
//    G4double fieldStrength = 5.0*tesla;      // 5T at center
//    G4double uniformRadius = 5.0*cm;         // Uniform field within 5cm (covers 8cm target)
//    G4double decayLength = 10.0*cm;          // Exponential decay characteristic length
//
//    // Create custom magnetic field with radial decay
//    // Field = 5T for r < 5cm, then decays exponentially: B(r) = 5T * exp(-(r-5cm)/10cm)
//    CustomMagneticField* magField = new CustomMagneticField(fieldStrength, uniformRadius, decayLength);

//    // Set field direction to +Y (vertical, upward, transverse to beam)
//    magField->SetFieldDirection(G4ThreeVector(0., 1., 0.));

//    // Create equation of motion for charged particles in magnetic field
//    G4Mag_UsualEqRhs* fEquation = new G4Mag_UsualEqRhs(magField);

//    // Create stepper for integration (Classical Runge-Kutta 4th order)
//    G4MagIntegratorStepper* fStepper = new G4ClassicalRK4(fEquation);

//    // Get global field manager (apply field to entire world)
//    // Since our custom field has built-in spatial dependence, we apply it globally
//    G4FieldManager* globalFieldMgr = G4TransportationManager::GetTransportationManager()->GetFieldManager();
//    globalFieldMgr->SetDetectorField(magField);

//    // Set integration parameters
//    G4double minStep = 0.01*mm;  // Minimum step size for accuracy

//    // Create chord finder with the stepper
//    G4ChordFinder* fChordFinder = new G4ChordFinder(magField, minStep, fStepper);
//    globalFieldMgr->SetChordFinder(fChordFinder);

//    // Set accuracy parameters
//    globalFieldMgr->SetDeltaOneStep(0.01*mm);      // Accuracy of volume intersection
//    globalFieldMgr->SetDeltaIntersection(0.01*mm); // Accuracy at boundaries

//    // Update field
//    globalFieldMgr->CreateChordFinder(magField);

//    G4cout << "========================================" << G4endl;
//    G4cout << "Magnetic Field Configuration (Custom with Radial Decay):" << G4endl;
//    G4cout << "  Field strength (center): " << fieldStrength/tesla << " Tesla" << G4endl;
//    G4cout << "  Field direction: +Y (vertical, upward, transverse to beam)" << G4endl;
//    G4cout << "  Uniform region: r < " << uniformRadius/cm << " cm" << G4endl;
//    G4cout << "  Decay length: " << decayLength/cm << " cm" << G4endl;
//    G4cout << "  Field profile: B(r) = 5T for r<5cm, then 5T*exp(-(r-5cm)/10cm)" << G4endl;
//    G4cout << "  Integration step: " << minStep/mm << " mm" << G4endl;
//    G4cout << "  Applied globally with spatial dependence" << G4endl;
//    G4cout << "========================================" << G4endl;*/

    fInitialized = true;
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetTargetMaterial(const G4String &mat)
{
  G4Material* material = nullptr;
    // Check custom materials first
    if (mat == "Ammonia") {
      material = G4Material::GetMaterial("Ammonia");
    } else {
      // Otherwise find in NIST
      material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
    }
  if (material && material != fTargetMaterial)
  {
    fTargetMaterial = material;
    if (fLogicTarget)
    {
      fLogicTarget->SetMaterial(fTargetMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetTargetTopMaterial(const G4String &mat)
{
  // This application's own table first, NIST second, and say so when neither
  // has it.  Matching one hardcoded name meant any other spelling -- "kelF"
  // for KelF, or any custom material -- fell through to NIST, returned
  // nothing, and changed nothing without a word.
  G4Material* material = G4Material::GetMaterial(mat, false);
  if (!material) {
    material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
  }
  if (!material) {
    G4cout << "SetTargetTopMaterial: no material named " << mat << ", keeping "
           << (fTargetTopMaterial ? fTargetTopMaterial->GetName() : "none") << G4endl;
    return;
  }

  if (material != fTargetTopMaterial)
  {
    fTargetTopMaterial = material;
    if (fLogicTargetTop)
    {
      fLogicTargetTop->SetMaterial(fTargetTopMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetTargetBotMaterial(const G4String &mat)
{
  // This application's own table first, NIST second, and say so when neither
  // has it.  Matching one hardcoded name meant any other spelling -- "kelF"
  // for KelF, or any custom material -- fell through to NIST, returned
  // nothing, and changed nothing without a word.
  G4Material* material = G4Material::GetMaterial(mat, false);
  if (!material) {
    material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
  }
  if (!material) {
    G4cout << "SetTargetBotMaterial: no material named " << mat << ", keeping "
           << (fTargetBotMaterial ? fTargetBotMaterial->GetName() : "none") << G4endl;
    return;
  }

  if (material != fTargetBotMaterial)
  {
    fTargetBotMaterial = material;
    if (fLogicTargetBot)
    {
      fLogicTargetBot->SetMaterial(fTargetBotMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void DetectorConstruction::SetTargetCupMaterial(const G4String &mat)
{
  // This application's own table first, NIST second, and say so when neither
  // has it.  Matching one hardcoded name meant any other spelling -- "kelF"
  // for KelF, or any custom material -- fell through to NIST, returned
  // nothing, and changed nothing without a word.
  G4Material* material = G4Material::GetMaterial(mat, false);
  if (!material) {
    material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
  }
  if (!material) {
    G4cout << "SetTargetCupMaterial: no material named " << mat << ", keeping "
           << (fTargetCupMaterial ? fTargetCupMaterial->GetName() : "none") << G4endl;
    return;
  }

  if (material != fTargetCupMaterial)
  {
    fTargetCupMaterial = material;
    if (fLogicTargetCupM){
      fLogicTargetCupM->SetMaterial(fTargetCupMaterial);
    }
    if (fLogicTargetCupT){
      fLogicTargetCupT->SetMaterial(fTargetCupMaterial);
    }
    if (fLogicTargetCupB){
      fLogicTargetCupB->SetMaterial(fTargetCupMaterial);
    }
    // The flange is built from this same material, so it has to follow it.
    // Without this line the flange kept whatever it was constructed with
    // whenever the command arrived after /run/initialize.
    if (fLogicCupFlange){
      fLogicCupFlange->SetMaterial(fTargetCupMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetNMRcoilMaterial(const G4String &mat)
{
  G4Material* material = nullptr;
    // Check custom materials first
    if (mat == "CopperCladSteelWithSilver") {
      material = G4Material::GetMaterial("CopperCladSteelWithSilver");
    } else {
      // Otherwise find in NIST
      material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
    }
    
  if (material && material != fNMRcoilMaterial)
  {
    fNMRcoilMaterial = material;

    std::vector<G4LogicalVolume*> coils = {fLogicNMRcoil1, fLogicNMRcoil2, fLogicNMRcoil3, fLogicNMRcoilT1, fLogicNMRcoilT2, fLogicNMRcoilT3, fLogicNMRcoilB1, fLogicNMRcoilB2, fLogicNMRcoilB3};
    for (auto coil : coils) {
    if (coil) {
        coil->SetMaterial(fNMRcoilMaterial);
    }
    }
  G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetLumiMaterial(const G4String &mat)
{
  // This application's own table first, NIST second.  Searching only NIST
  // meant EJ200, the scintillator the counters are actually made of, returned
  // nothing and the command changed nothing without saying so.
  G4Material* material = G4Material::GetMaterial(mat, false);
  if (!material) {
    material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
  }
  if (!material) {
    G4cout << "SetLumiMaterial: no material named " << mat << ", keeping "
           << (fLumiMaterial ? fLumiMaterial->GetName() : "none") << G4endl;
    return;
  }

  if (material != fLumiMaterial)
  {
    fLumiMaterial = material;
    if (fLogicLumi)
    {
      fLogicLumi->SetMaterial(fLumiMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetWorldMaterial(const G4String &mat)
{
  // search the material by its name
  G4Material *material = G4NistManager::Instance()->FindOrBuildMaterial(mat);

  if (material && material != fWorldMaterial)
  {
    fWorldMaterial = material;
    if (fLogicWorld)
    {
      fLogicWorld->SetMaterial(fWorldMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetHornMaterial(const G4String &mat)
{
  // search the material by its name
  G4Material *material = G4NistManager::Instance()->FindOrBuildMaterial(mat);

  if (material && material != fHornMaterial)
  {
    fHornMaterial = material;
    if (fLogicHorn)
    {
      fLogicHorn->SetMaterial(fHornMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetCupLidMaterial(const G4String &mat)
{
  // This application's table first, NIST second, and say so when neither has
  // it -- the same lookup every other Set*Material here uses.
  G4Material* material = G4Material::GetMaterial(mat, false);
  if (!material) {
    material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
  }
  if (!material) {
    G4cout << "SetCupLidMaterial: no material named " << mat << ", keeping "
           << (fLidMaterial ? fLidMaterial->GetName() : "none") << G4endl;
    return;
  }
  if (material != fLidMaterial)
  {
    fLidMaterial = material;
    if (fLogicCupLid)  { fLogicCupLid->SetMaterial(fLidMaterial); }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}

void DetectorConstruction::SetCupFoilMaterial(const G4String &mat)
{
  // This application's table first, NIST second, and say so when neither has
  // it -- the same lookup every other Set*Material here uses.
  G4Material* material = G4Material::GetMaterial(mat, false);
  if (!material) {
    material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
  }
  if (!material) {
    G4cout << "SetCupFoilMaterial: no material named " << mat << ", keeping "
           << (fFoilMaterial ? fFoilMaterial->GetName() : "none") << G4endl;
    return;
  }
  if (material != fFoilMaterial)
  {
    fFoilMaterial = material;
    if (fLogicCupFoil) { fLogicCupFoil->SetMaterial(fFoilMaterial); }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}

void DetectorConstruction::SetScrewMaterial(const G4String &mat)
{
  // This application's table first, NIST second, and say so when neither has
  // it -- the same lookup every other Set*Material here uses.
  G4Material* material = G4Material::GetMaterial(mat, false);
  if (!material) {
    material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
  }
  if (!material) {
    G4cout << "SetScrewMaterial: no material named " << mat << ", keeping "
           << (fScrewMaterial ? fScrewMaterial->GetName() : "none") << G4endl;
    return;
  }
  if (material != fScrewMaterial)
  {
    fScrewMaterial = material;
    // Both screw volumes, head and shank; one without the other leaves
    // half the steel in place.
    if (fLogicScrewHead)  { fLogicScrewHead->SetMaterial(fScrewMaterial); }
    if (fLogicScrewShank) { fLogicScrewShank->SetMaterial(fScrewMaterial); }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}

void DetectorConstruction::SetLadderMaterial(const G4String &mat)
{
  // The table this application builds first, NIST second.  Naming the custom
  // materials one at a time meant Al6061, the drawing's ladder material, fell
  // through to the NIST lookup, which does not know it: the command returned
  // nothing, changed nothing and said nothing.
  G4Material* material = G4Material::GetMaterial(mat, false);
  if (!material) {
    material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
  }
  if (!material) {
    G4cout << "SetLadderMaterial: no material named " << mat
           << ", keeping " << (fLadderMaterial ? fLadderMaterial->GetName() : "none")
           << G4endl;
    return;
  }

  if (material != fLadderMaterial)
  {
    fLadderMaterial = material;

    // fLogicLadderSide and fLogicLadderBase, not fLogicNoseLHe.  This setter
    // was pointed at the helium bath, so issuing /testhadr/LadderMat after
    // /run/initialize turned the 95 mm of liquid helium the beam crosses into
    // whatever the ladder was asked to be, and left the ladder itself alone.
    // Every other Set*Material here touches its own volume.
    if (fLogicLadderSide)
    {
      fLogicLadderSide->SetMaterial(fLadderMaterial);
    }
    if (fLogicLadderBase)
    {
      fLogicLadderBase->SetMaterial(fLadderMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetNoseLHeMaterial(const G4String &mat)
{
  // search the material by its name
  G4Material *material = G4NistManager::Instance()->FindOrBuildMaterial(mat);

  if (material && material != fNoseLHeMaterial)
  {
    fNoseLHeMaterial = material;
    if (fLogicNoseLHe)
    {
      fLogicNoseLHe->SetMaterial(fNoseLHeMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void DetectorConstruction::SetNoseMaterial(const G4String &mat)
{
  G4Material* material = nullptr;
    // Check custom materials first
    if (mat == "StainlessSteel") {
      material = G4Material::GetMaterial("StainlessSteel");
    } else {
      // Otherwise find in NIST
      material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
    }
    
  if (material && material != fNoseMaterial)
  {
    fNoseMaterial = material;
    if (fLogicNose)
    {
      fLogicNose->SetMaterial(fNoseMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void DetectorConstruction::SetAlCoverMaterial(const G4String &mat)
{
  // search the material by its name
  G4Material *material = G4NistManager::Instance()->FindOrBuildMaterial(mat);

  if (material && material != fAlCoverMaterial)
  {
    fAlCoverMaterial = material;
    if (fLogicAlCover)
    {
      fLogicAlCover->SetMaterial(fAlCoverMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void DetectorConstruction::SetStCoverMaterial(const G4String &mat)
{
  G4Material* material = nullptr;
    // Check custom materials first
    if (mat == "StainlessSteel") {
      material = G4Material::GetMaterial("StainlessSteel");
    } else {
      // Otherwise find in NIST
      material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
    }

    if (material && material != fStCoverMaterial) {
      fStCoverMaterial = material;
      if (fLogicStCover) {
        fLogicStCover->SetMaterial(fStCoverMaterial);
      }
      G4RunManager::GetRunManager()->PhysicsHasBeenModified();
    }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void DetectorConstruction::SetStDiscMaterial(const G4String &mat)
{
  G4Material* material = nullptr;
    // Check custom materials first
    if (mat == "StainlessSteel") {
      material = G4Material::GetMaterial("StainlessSteel");
    } else {
      // Otherwise find in NIST
      material = G4NistManager::Instance()->FindOrBuildMaterial(mat);
    }

  if (material && material != fStDiscMaterial)
  {
    fStDiscMaterial = material;
    if (fLogicStDisc)
    {
      fLogicStDisc->SetMaterial(fStDiscMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
/*
void DetectorConstruction::SetTargetRadius(G4double val)
{
  if(val > 0.0) {
    fRadius = val;
    ComputeGeomParameters();
  }
}
*/
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

/*void DetectorConstruction::SetLumiRadius(G4double val)
{
  if(val > 0.0) {
    fLumiR = val;
    G4RunManager::GetRunManager()->ReinitializeGeometry();
  }
}
*/
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
