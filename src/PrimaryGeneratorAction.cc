#include "PrimaryGeneratorAction.hh"
#include "ScintSpectra.hh"

#include "G4Event.hh"
#include "G4OpticalPhoton.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "Randomize.hh"

#include <cmath>
#include <vector>

using namespace geom;

namespace {

const G4double kBeamRadius = 5.0 * mm;

// Point in the local frame of a detector centered at zCenter, in world
// coordinates. The detectors are turned by 45 degrees around x.
G4ThreeVector LocalToWorld(G4double lx, G4double ly, G4double lz,
                           G4double zCenter)
{
    const G4double cosR = std::cos(kDetRotAngle);
    const G4double sinR = std::sin(kDetRotAngle);
    return G4ThreeVector(lx,
                         ly * cosR + lz * sinR + kDetYShift,
                         -ly * sinR + lz * cosR + zCenter);
}

// photon energy from a tabulated spectrum, linear between the points
G4double SampleSpectrum(const std::vector<G4double>& E,
                        const std::vector<G4double>& S)
{
    const std::size_t n = E.size();
    while (true) {
        const G4double e = E[0] + G4UniformRand() * (E[n-1] - E[0]);
        for (std::size_t i = 0; i < n - 1; i++) {
            if (e < E[i+1]) {
                const G4double f = (e - E[i]) / (E[i+1] - E[i]);
                const G4double s = S[i] + f * (S[i+1] - S[i]);
                if (G4UniformRand() < s) return e;
                break;
            }
        }
    }
}

G4ThreeVector IsotropicDirection()
{
    const G4double cosTheta = 2.0 * G4UniformRand() - 1.0;
    const G4double sinTheta = std::sqrt(1.0 - cosTheta * cosTheta);
    const G4double phi = CLHEP::twopi * G4UniformRand();
    return G4ThreeVector(sinTheta * std::cos(phi), sinTheta * std::sin(phi),
                         cosTheta);
}

}

PrimaryGeneratorAction::PrimaryGeneratorAction()
    : fGun(new G4ParticleGun(1))
{
    fLibrary = config::LibraryMode();
    if (fLibrary != config::Library::none) {
        const G4bool liquid = (fLibrary == config::Library::liquid);
        fGrid = liquid ? kLibraryGridLQ : kLibraryGridP1;
        fDetCenterZ = liquid ? kLiquidZ : kPaddle1Z;
        fPhotonsPerPoint = config::Integer("LIBRARY_PHOTONS", 5000);
        fGun->SetParticleDefinition(G4OpticalPhoton::Definition());

        const G4int nPoints = fGrid.n * fGrid.n * fGrid.n;
        G4cout << "\nPhoton library for " << (liquid ? "LQ" : "P1") << "\n"
               << "  grid " << fGrid.n << "^3 = " << nPoints << " points from "
               << fGrid.min/mm << " to "
               << (fGrid.min + (fGrid.n - 1)*fGrid.step)/mm << " mm, step "
               << fGrid.step/mm << " mm\n"
               << "  " << fPhotonsPerPoint << " photons per point, "
               << nPoints * fPhotonsPerPoint << " events needed\n" << G4endl;
        return;
    }

    fValidation = config::Flag("VALIDATION_MODE");
    if (fValidation) {
        fDetCenterZ = kLiquidZ;
        G4cout << "\nVALIDATION_MODE: particles start inside the liquid"
               << G4endl;
    }

    // Beam: 1 GeV protons. The particle and the energy can be changed with
    // the /gun commands. The position and the direction are set event by
    // event in GenerateBeamProton.
    auto proton = G4ParticleTable::GetParticleTable()->FindParticle("proton");
    fGun->SetParticleDefinition(proton);
    fGun->SetParticleEnergy(1.0 * GeV);
    fGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() { delete fGun; }

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
    if (fLibrary != config::Library::none) GenerateLibraryPhoton(event);
    else if (fValidation)                  GenerateValidationParticle(event);
    else                                   GenerateBeamProton(event);
}

// One photon per event. The events go through the grid point by point, with
// fPhotonsPerPoint events at each point, x running fastest. Events after the
// last point are empty.
void PrimaryGeneratorAction::GenerateLibraryPhoton(G4Event* event)
{
    const G4int eventID = event->GetEventID();
    const G4int point   = eventID / fPhotonsPerPoint;
    const G4int nPoints = fGrid.n * fGrid.n * fGrid.n;
    if (point >= nPoints) return;

    const G4int ix = point % fGrid.n;
    const G4int iy = (point / fGrid.n) % fGrid.n;
    const G4int iz = point / (fGrid.n * fGrid.n);
    fGun->SetParticlePosition(LocalToWorld(fGrid.min + ix * fGrid.step,
                                           fGrid.min + iy * fGrid.step,
                                           fGrid.min + iz * fGrid.step,
                                           fDetCenterZ));

    const G4ThreeVector dir = IsotropicDirection();
    fGun->SetParticleMomentumDirection(dir);

    const G4bool liquid = (fLibrary == config::Library::liquid);
    fGun->SetParticleEnergy(
        liquid ? SampleSpectrum(spectra::kLiquidE, spectra::kLiquidS)
               : SampleSpectrum(spectra::kPlasticE, spectra::kPlasticS));

    // random linear polarization
    const G4ThreeVector perp = dir.orthogonal().unit();
    const G4double angle = CLHEP::twopi * G4UniformRand();
    fGun->SetParticlePolarization(std::cos(angle) * perp +
                                  std::sin(angle) * dir.cross(perp).unit());

    fGun->GeneratePrimaryVertex(event);

    if (eventID % 500000 == 0 && eventID > 0)
        G4cout << "  grid point " << point << " of " << nPoints << G4endl;
}

// Proton, pi+, mu- or electron with 50 to 800 MeV, flat in log(E), starting
// at a random point of the liquid in a random direction.
void PrimaryGeneratorAction::GenerateValidationParticle(G4Event* event)
{
    auto table = G4ParticleTable::GetParticleTable();
    const G4double r = G4UniformRand();
    if (r < 0.50)      fGun->SetParticleDefinition(table->FindParticle("proton"));
    else if (r < 0.70) fGun->SetParticleDefinition(table->FindParticle("pi+"));
    else if (r < 0.85) fGun->SetParticleDefinition(table->FindParticle("mu-"));
    else               fGun->SetParticleDefinition(table->FindParticle("e-"));

    const G4double keMin = 50.*MeV, keMax = 800.*MeV;
    fGun->SetParticleEnergy(keMin * std::pow(keMax/keMin, G4UniformRand()));

    const G4double lx = -35.*mm + 70.*mm * G4UniformRand();
    const G4double ly = -35.*mm + 70.*mm * G4UniformRand();
    const G4double lz = -35.*mm + 70.*mm * G4UniformRand();
    fGun->SetParticlePosition(LocalToWorld(lx, ly, lz, fDetCenterZ));

    fGun->SetParticleMomentumDirection(IsotropicDirection());
    fGun->GeneratePrimaryVertex(event);
}

// Beam along +z from a disc of 5 mm radius at z = 0
void PrimaryGeneratorAction::GenerateBeamProton(G4Event* event)
{
    const G4double r   = kBeamRadius * std::sqrt(G4UniformRand());
    const G4double phi = CLHEP::twopi * G4UniformRand();
    fGun->SetParticlePosition(
        G4ThreeVector(r * std::cos(phi), r * std::sin(phi), 0.));
    fGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));
    fGun->GeneratePrimaryVertex(event);
}
