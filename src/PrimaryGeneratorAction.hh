#ifndef PRIMARY_GENERATOR_ACTION_HH
#define PRIMARY_GENERATOR_ACTION_HH

#include "Config.hh"
#include "Geometry.hh"

#include "G4VUserPrimaryGeneratorAction.hh"
#include "globals.hh"

class G4Event;
class G4ParticleGun;

// Three generators, chosen with environment variables:
//   default            proton beam from z = 0
//   LIBRARY_MODE       single optical photons on a grid of points in one
//                      detector, for the photon library
//   VALIDATION_MODE    particles starting inside the liquid detector

class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction {
public:
    PrimaryGeneratorAction();
    ~PrimaryGeneratorAction() override;
    void GeneratePrimaries(G4Event*) override;

private:
    void GenerateLibraryPhoton(G4Event*);
    void GenerateValidationParticle(G4Event*);
    void GenerateBeamProton(G4Event*);

    G4ParticleGun* fGun;
    config::Library fLibrary = config::Library::none;
    G4bool fValidation = false;

    geom::LibraryGrid fGrid = {0., 0., 0., 0};
    G4int fPhotonsPerPoint = 5000;
    G4double fDetCenterZ = 0.;
};

#endif
