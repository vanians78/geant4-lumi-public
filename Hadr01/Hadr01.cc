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
/// \file hadronic/Hadr01/Hadr01.cc
/// \brief Main program of the hadronic/Hadr01 example
//
//
// $Id: Hadr01.cc 68006 2013-03-13 11:26:13Z gcosmo $
//
// -------------------------------------------------------------
//      GEANT4 Hadr01
//
//  Application demonstrating Geant4 hadronic physics:
//  beam interaction with a target
//
//  Authors: A.Bagulya, I.Gudowska, V.Ivanchenko, N.Starkov
//
//  Modified: 
//  29.12.2009 V.Ivanchenko introduced access to reference PhysLists
//
// -------------------------------------------------------------
//
//
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "G4RunManager.hh"
#include "G4UImanager.hh"
#include "Randomize.hh"

#include "DetectorConstruction.hh"
#include "PrimaryGeneratorAction.hh"
#include "PhysicsList.hh"
#include "G4PhysListFactory.hh"
#include "G4VModularPhysicsList.hh"
#include "PhysicsListMessenger.hh"
//#include "G4EmUserPhysics.hh"

#include "RunAction.hh"
#include "EventAction.hh"
#include "StackingAction.hh"
#include "TrackingAction.hh"
#include "SteppingAction.hh"
#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

int main(int argc,char** argv) {
  // Random engine: Mersenne Twister.  Period 2^19937-1 and well-separated
  // streams for the parallel grid jobs; RanecuEngine's short period and
  // seed-table structure made consecutive seeds produce correlated opening
  // draws.  MTwistEngine rather than MixMaxRng because MixMax only exists
  // from CLHEP 2.4 onward, and the E1039 stack used for gpvm builds ships an
  // older CLHEP than the CVMFS Geant4 the grid jobs build against.
  //
  // The seed below is only a fallback for interactive/local running.  Grid
  // jobs set a deterministic, job-specific seed with /random/setSeeds in the
  // macro, which is applied after this and therefore overrides it.
  long seed = time(0);
  CLHEP::HepRandom::setTheEngine(new CLHEP::MTwistEngine());
  CLHEP::HepRandom::setTheSeed(seed);
  G4cout << "Random engine = MTwistEngine, fallback seed = " << seed << G4endl;


  //choose the Random engine
  //CLHEP::HepRandom::setTheEngine(new CLHEP::RanecuEngine());
  //CLHEP::HepRandom::setTheSeed(time(0));  // This makes it non-reproducible
  //CLHEP::HepRandom::setTheSeed(123456); // Same events every time
  // G4cout << "Random seed: " << CLHEP::HepRandom::getTheSeed() << G4endl;


  //detect interactive mode (if no arguments) and define UI session
  G4UIExecutive* ui = nullptr;
  if (argc == 1) { ui = new G4UIExecutive(argc,argv); }


  //Construct the default run manager
  G4RunManager * runManager = new G4RunManager();

  //set mandatory initialization classes
  runManager->SetUserInitialization(new DetectorConstruction());

  G4PhysListFactory factory;
  G4VModularPhysicsList* phys = 0;
  PhysicsListMessenger* mess = 0;
  G4String physName = "";

  // Physics List name defined via 3nd argument
  if (argc==3) { physName = argv[2]; }

  // Physics List name defined via environment variable
  if("" == physName) {
    char* path = getenv("PHYSLIST");
    if (path) { physName = G4String(path); }
  }

  // reference PhysicsList via its name
  if("" != physName && factory.IsReferencePhysList(physName)) {
    phys = factory.GetReferencePhysList(physName);

    // added extra EM options
    //phys->RegisterPhysics(new G4EmUserPhysics(1));

    // instantiated messenger
    mess = new PhysicsListMessenger();
  } 

  // local Physics List
  if(!phys) { phys = new PhysicsList(); }

  // define physics
  runManager->SetUserInitialization(phys);
  runManager->SetUserAction(new PrimaryGeneratorAction());

  //set user action classes
  runManager->SetUserAction(new RunAction());
  runManager->SetUserAction(new EventAction());
  runManager->SetUserAction(new StackingAction());
  runManager->SetUserAction(new TrackingAction());
  runManager->SetUserAction(new SteppingAction());

  // //get the pointer to the User Interface manager
  // G4UImanager* UImanager = G4UImanager::GetUIpointer();
  // G4UIExecutive* ui = new G4UIExecutive(argc, argv);
  // ui->SessionStart();
  // //visualization manager
  // auto visManager = new G4VisExecutive;
  // visManager->Initialize();


  // if (argc==1)   // Define UI terminal for interactive mode
  //   {
  //     G4String command = "/control/execute ";
  //     G4String fileName = argv[1];
  //     UImanager->ApplyCommand(command+fileName);
  //   }
  // else          // interactive mode
  //   {
  //     //G4String command = "/control/execute ";
  //     //G4String fileName = argv[1];
  //     UImanager->ApplyCommand( "/control/execute init_vis.mac");
  //     delete ui;
  //   }


  //initialize visualization
  G4VisManager* visManager = nullptr;

  //get the pointer to the User Interface manager
  G4UImanager* UImanager = G4UImanager::GetUIpointer();

  if (ui)  {
    //interactive mode
    visManager = new G4VisExecutive;
    visManager->Initialize();
    ui->SessionStart();
    //UImanager->ApplyCommand( "/control/execute init_vis.mac");
    delete ui;
  } else  {
    //batch mode.  The visualization manager is created here too, quietly, so
    //that a macro can drive an offscreen driver (TSG_OFFSCREEN, VRML2FILE,
    //...) and write a picture without a display.  Registering the graphics
    //systems opens nothing by itself, so production macros that never issue
    ///vis/open are unaffected apart from a few microseconds of startup.
    visManager = new G4VisExecutive("quiet");
    visManager->Initialize();
    G4String command = "/control/execute ";
    G4String fileName = argv[1];
    UImanager->ApplyCommand(command+fileName);
  }
  
  //job termination
  delete visManager;
  delete runManager;
  delete mess;

  //  return 0;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
