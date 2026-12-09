#include "PhysicsList.hh"
#include "Config.hh"

#include "G4DecayPhysics.hh"
#include "G4EmStandardPhysics.hh"
#include "G4HadronElasticPhysics.hh"
#include "G4HadronPhysicsQGSP_BERT.hh"
#include "G4IonPhysics.hh"
#include "G4OpticalParameters.hh"
#include "G4OpticalPhysics.hh"
#include "G4StoppingPhysics.hh"

PhysicsList::PhysicsList() : G4VModularPhysicsList()
{
    SetVerboseLevel(0);
    RegisterPhysics(new G4DecayPhysics());
    RegisterPhysics(new G4EmStandardPhysics());
    RegisterPhysics(new G4HadronElasticPhysics());
    RegisterPhysics(new G4HadronPhysicsQGSP_BERT());
    RegisterPhysics(new G4IonPhysics());
    RegisterPhysics(new G4StoppingPhysics());

    if (config::Flag("FAST_MODE")) {
        G4cout << "FAST_MODE: no optical physics" << G4endl;
        return;
    }

    auto opticalPhysics = new G4OpticalPhysics();
    opticalPhysics->SetVerboseLevel(0);
    RegisterPhysics(opticalPhysics);

    auto optParams = G4OpticalParameters::Instance();
    if (config::LibraryMode() != config::Library::none) {
        // the primaries are the photons, nothing has to scintillate
        optParams->SetProcessActivation("Scintillation", false);
        optParams->SetProcessActivation("Cerenkov",      false);
        G4cout << "LIBRARY_MODE: scintillation and Cerenkov off" << G4endl;
    } else {
        optParams->SetProcessActivation("Scintillation", true);
        optParams->SetProcessActivation("Cerenkov",      true);
        optParams->SetCerenkovMaxPhotonsPerStep(100);
    }
    optParams->SetProcessActivation("OpAbsorption", true);
    optParams->SetProcessActivation("OpRayleigh",   true);
    optParams->SetProcessActivation("OpWLS",        true);
    optParams->SetProcessActivation("OpBoundary",   true);

    // The default time profile of Geant4 is "delta", which emits every
    // shifted photon exactly WLSTIMECONSTANT after the absorption. The decay
    // of the fiber is exponential.
    optParams->SetWLSTimeProfile("exponential");
}
