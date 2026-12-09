// Simulation of the DAMSA beam test setup.
//
//   beamlineSim run.mac       run the macro and exit
//   beamlineSim               interactive session with the geometry display
//   beamlineSim -i run.mac    run the macro, then stay in the session

#include "ActionInitialization.hh"
#include "DetectorConstruction.hh"
#include "PhysicsList.hh"

#include "G4RunManager.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VisExecutive.hh"

int main(int argc, char** argv)
{
    G4String macro;
    bool interactive = false;
    for (int i = 1; i < argc; i++) {
        const G4String arg(argv[i]);
        if (arg == "-i" || arg == "--interactive") interactive = true;
        else macro = arg;
    }

    G4UIExecutive* ui = nullptr;
    if (macro.empty() || interactive) ui = new G4UIExecutive(argc, argv);

    auto runManager = new G4RunManager();
    runManager->SetUserInitialization(new DetectorConstruction());
    runManager->SetUserInitialization(new PhysicsList());
    runManager->SetUserInitialization(new ActionInitialization());

    auto visManager = new G4VisExecutive();
    visManager->Initialize();

    auto uiManager = G4UImanager::GetUIpointer();
    if (!macro.empty()) uiManager->ApplyCommand("/control/execute " + macro);

    if (ui) {
        if (macro.empty()) uiManager->ApplyCommand("/control/execute vis.mac");
        ui->SessionStart();
        delete ui;
    }

    delete visManager;
    delete runManager;
    return 0;
}
