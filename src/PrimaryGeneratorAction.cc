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

// Photon energy from a tabulated spectrum. This is done in the same way as
// in G4Scintillation, so that the photons of the library have the energies
// of the scintillation photons of the full simulation: the spectrum is
// integrated with the trapezoid rule, and the integral is inverted with a
// straight line between two points of the table.
G4double SampleSpectrum(const std::vector<G4double>& E,
                        const std::vector<G4double>& S)
{
    const std::size_t n = E.size();
    std::vector<G4double> integral(n, 0.);
    for (std::size_t i = 1; i < n; i++)
        integral[i] = integral[i-1] + 0.5 * (E[i] - E[i-1]) * (S[i-1] + S[i]);

    const G4double value = G4UniformRand() * integral[n-1];
    std::size_t i = 1;
    while (i < n - 1 && value > integral[i]) i++;
    const G4double step = integral[i] - integral[i-1];
    if (step <= 0.) return E[i];
    return E[i-1] + (value - integral[i-1]) / step * (E[i] - E[i-1]);
}

// True if the point is in the scintillator of a cube: inside the cube and
// outside its three fiber holes. The point is given from the cube center.
G4bool InCubeScintillator(const G4ThreeVector& p)
{
    if (std::abs(p.x()) >= kCubeHalf || std::abs(p.y()) >= kCubeHalf ||
        std::abs(p.z()) >= kCubeHalf) return false;
    const G4double r2 = kHoleRadius * kHoleRadius;
    const G4double x = p.x(), y = p.y(), z = p.z();
    const G4double xs = x - kFiberOffset, ys = y - kFiberOffset,
                   zs = z - kFiberOffset;
    return y*y + zs*zs > r2      // hole along x
        && xs*xs + z*z > r2      // hole along y
        && x*x + ys*ys > r2;     // hole along z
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
               << fGrid.step/mm << " mm, centered at "
               << fGrid.origin/mm << " mm\n"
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

    // Beam: 1 GeV protons along +z from the origin. All of this can be
    // changed with the /gun commands.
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
//
// In the liquid the photon starts exactly at the grid point. In the cube
// detector it starts at a random place of the scintillator within half a
// grid step of the point, so that a point stands for the scintillator around
// it. Some points of the grid are inside a fiber or a hole, where no
// scintillation light is produced.
void PrimaryGeneratorAction::GenerateLibraryPhoton(G4Event* event)
{
    const G4int eventID = event->GetEventID();
    const G4int point   = eventID / fPhotonsPerPoint;
    const G4int nPoints = fGrid.n * fGrid.n * fGrid.n;
    if (point >= nPoints) return;

    const G4int ix = point % fGrid.n;
    const G4int iy = (point / fGrid.n) % fGrid.n;
    const G4int iz = point / (fGrid.n * fGrid.n);
    const G4bool liquid = (fLibrary == config::Library::liquid);
    const G4double first = fGrid.origin + fGrid.min;
    G4ThreeVector start(first + ix * fGrid.step, first + iy * fGrid.step,
                        first + iz * fGrid.step);
    if (!liquid) {
        const G4ThreeVector gridPoint = start;
        const G4ThreeVector cubeCenter(fGrid.origin, fGrid.origin, fGrid.origin);
        do {
            const G4double dx = (G4UniformRand() - 0.5) * fGrid.step;
            const G4double dy = (G4UniformRand() - 0.5) * fGrid.step;
            const G4double dz = (G4UniformRand() - 0.5) * fGrid.step;
            start = gridPoint + G4ThreeVector(dx, dy, dz);
        } while (!InCubeScintillator(start - cubeCenter));
    }
    fGun->SetParticlePosition(
        LocalToWorld(start.x(), start.y(), start.z(), fDetCenterZ));

    const G4ThreeVector dir = IsotropicDirection();
    fGun->SetParticleMomentumDirection(dir);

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

// The particles start from a disc of 5 mm radius. The position of the gun
// is the center of the disc, and the disc is perpendicular to the direction
// of the gun.
void PrimaryGeneratorAction::GenerateBeamProton(G4Event* event)
{
    const G4ThreeVector center = fGun->GetParticlePosition();
    const G4double r   = kBeamRadius * std::sqrt(G4UniformRand());
    const G4double phi = CLHEP::twopi * G4UniformRand();
    G4ThreeVector offset(r * std::cos(phi), r * std::sin(phi), 0.);
    offset.rotateUz(fGun->GetParticleMomentumDirection());

    fGun->SetParticlePosition(center + offset);
    fGun->GeneratePrimaryVertex(event);
    fGun->SetParticlePosition(center);
}
