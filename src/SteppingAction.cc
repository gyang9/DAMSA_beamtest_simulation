#include "SteppingAction.hh"
#include "EventAction.hh"
#include "Geometry.hh"

#include "G4OpticalPhoton.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "Randomize.hh"

#include <algorithm>
#include <cmath>

using namespace geom;

namespace {

// Photon detection efficiency of the Hamamatsu S13360-1325PE, 800 to 300 nm
G4double SiPMEfficiency(G4double energy)
{
    static const G4int N = 20;
    static const G4double E[N] = {
        1.550*eV, 1.771*eV, 1.907*eV, 2.066*eV, 2.138*eV,
        2.214*eV, 2.296*eV, 2.385*eV, 2.480*eV, 2.583*eV,
        2.695*eV, 2.756*eV, 2.818*eV, 2.952*eV, 3.100*eV,
        3.263*eV, 3.444*eV, 3.647*eV, 3.875*eV, 4.133*eV
    };
    static const G4double P[N] = {
        0.01, 0.03, 0.05, 0.08, 0.10,
        0.12, 0.15, 0.18, 0.21, 0.23,
        0.245, 0.25, 0.245, 0.24, 0.22,
        0.19, 0.16, 0.12, 0.07, 0.03
    };
    if (energy <= E[0])   return P[0];
    if (energy >= E[N-1]) return P[N-1];
    for (G4int i = 0; i < N-1; i++) {
        if (energy < E[i+1]) {
            const G4double f = (energy - E[i]) / (E[i+1] - E[i]);
            return P[i] + f * (P[i+1] - P[i]);
        }
    }
    return 0.;
}

// How many levels above the current volume the logical volume `name` is,
// 0 for the volume itself, -1 if the step is not inside it. The deepest
// volume is the fiber core of the cube detector, 4 levels below the inner
// volume (hole, two claddings, core), so 5 levels are enough.
G4int LevelsBelow(const G4TouchableHandle& touch, const G4String& name)
{
    const G4int depth = touch->GetHistoryDepth();
    for (G4int d = 0; d <= std::min(depth, 5); d++)
        if (touch->GetVolume(d)->GetLogicalVolume()->GetName() == name)
            return d;
    return -1;
}

// start of the step in the frame of the volume `level` levels up
G4ThreeVector LocalPosition(const G4Step* step, G4int level)
{
    auto point = step->GetPreStepPoint();
    auto touch = point->GetTouchableHandle();
    return touch->GetHistory()
        ->GetTransform(touch->GetHistoryDepth() - level)
        .TransformPoint(point->GetPosition());
}

G4bool IsOptical(const G4Track* track)
{
    return track->GetDefinition() == G4OpticalPhoton::OpticalPhotonDefinition();
}

// The record at the address of a photon created in this step is left over
// from an earlier photon that had the same address.
void EraseOldPhotonRecords(const G4Step* step, EventAction* event)
{
    auto secondaries = step->GetSecondaryInCurrentStep();
    if (!secondaries) return;
    for (auto sec : *secondaries)
        if (IsOptical(sec)) event->ErasePhotonRecord(sec);
}

// Starts or continues the timing record of the photons created in this step.
// Scintillation and Cerenkov photons start a record. A photon emitted by a
// fiber takes over the record of the photon that was absorbed.
void RegisterNewPhotons(const G4Step* step, EventAction* event, char detector)
{
    auto secondaries = step->GetSecondaryInCurrentStep();
    if (!secondaries || secondaries->empty()) return;

    const G4Track* parent = step->GetTrack();
    const G4bool parentIsOptical = IsOptical(parent);
    const G4double stepTime = step->GetPostStepPoint()->GetGlobalTime() / ns;

    for (auto sec : *secondaries) {
        if (!IsOptical(sec)) continue;
        const G4VProcess* creator = sec->GetCreatorProcess();
        if (!creator) continue;
        const G4String& process = creator->GetProcessName();
        const G4double birthTime = sec->GetGlobalTime() / ns;

        if (parentIsOptical) {
            if (process == "OpWLS")
                event->RegisterWLSPhoton(sec, parent, stepTime, birthTime,
                                         sec->GetPosition());
        } else if (process == "Scintillation") {
            event->RegisterPrimaryPhoton(sec, 'S', detector, stepTime,
                                         birthTime, sec->GetPosition());
        } else if (process == "Cerenkov") {
            event->RegisterPrimaryPhoton(sec, 'C', detector, stepTime,
                                         birthTime, sec->GetPosition());
        }
    }
}

}

SteppingAction::SteppingAction(EventAction* eventAction)
    : fEventAction(eventAction)
{}

void SteppingAction::UserSteppingAction(const G4Step* step)
{
    auto track = step->GetTrack();
    auto prePoint = step->GetPreStepPoint();
    auto volume = prePoint->GetPhysicalVolume();
    if (!volume) return;

    // This has to come first and for every step. A photon can be created
    // outside the two detectors, where no record is started for it.
    EraseOldPhotonRecords(step, fEventAction);

    const G4String& volumeName = volume->GetLogicalVolume()->GetName();

    if (IsOptical(track)) {
        RegisterNewPhotons(step, fEventAction, '?');

        if (volumeName == "P1_SiPM" || volumeName == "LQ_SiPM") {
            // The photon is detected with the efficiency of the SiPM and
            // stops here in any case. The copy number gives the channel,
            // see DetectorConstruction::PlaceFibers.
            if (G4UniformRand() < SiPMEfficiency(track->GetKineticEnergy())) {
                const G4int copyNo = volume->GetCopyNo();
                fEventAction->AddOpticalHit(
                    volumeName[0] == 'P',
                    copyNo % 3,
                    copyNo / (3 * kNCells),
                    (copyNo / 3) % kNCells,
                    prePoint->GetGlobalTime() / ns,
                    track);
            }
            track->SetTrackStatus(fStopAndKill);
        } else if (volumeName == "World" || volumeName == "MagnetYoke"
                   || volumeName == "Target"
                   || volumeName == "P1_Cont" || volumeName == "LQ_Cont"
                   || volumeName == "P1_Env"  || volumeName == "LQ_Env") {
            // light that left the active volume, except inside a fiber
            track->SetTrackStatus(fStopAndKill);
        }
        return;
    }

    // To save time, particles in the air downstream of the magnet are
    // dropped when they are more than 30 cm from the beam axis or go
    // backwards. Inside the detectors every particle is followed.
    const G4ThreeVector pos = prePoint->GetPosition();
    if (volumeName == "World" && pos.z() > 1400.*mm) {
        const G4double rho = std::sqrt(pos.x()*pos.x() + pos.y()*pos.y());
        if (rho > 300.*mm || track->GetMomentumDirection().z() < -0.1) {
            track->SetTrackStatus(fStopAndKill);
            return;
        }
    }

    auto touch = prePoint->GetTouchableHandle();
    const G4double edep = step->GetTotalEnergyDeposit() / MeV;
    const G4double niel = step->GetNonIonizingEnergyDeposit() / MeV;
    const G4double time = prePoint->GetGlobalTime() / ns;
    const G4double stepLength = step->GetStepLength() / mm;

    // cube detector
    const G4int levelP1 = LevelsBelow(touch, "P1_Inner");
    if (levelP1 >= 0) {
        RegisterNewPhotons(step, fEventAction, 'P');
        if (edep > 0.) {
            const G4ThreeVector p = LocalPosition(step, levelP1);
            fEventAction->AddPaddle1Deposit(
                {edep, niel, p.x(), p.y(), p.z(), time, stepLength});
        }
    }

    // liquid detector
    const G4int levelLQ = LevelsBelow(touch, "LQ_Inner");
    if (levelLQ < 0) {
        // a step from outside that ends on the liquid or on a fiber in it
        auto postPoint = step->GetPostStepPoint();
        if (postPoint->GetStepStatus() == fGeomBoundary
            && postPoint->GetPhysicalVolume()
            && LevelsBelow(postPoint->GetTouchableHandle(), "LQ_Inner") >= 0)
            fEventAction->AddLiquidEntry(track->GetTrackID(),
                                         track->GetParticleDefinition());
    } else {
        RegisterNewPhotons(step, fEventAction, 'L');

        const G4int trackID = track->GetTrackID();
        const G4bool entering = (prePoint->GetStepStatus() == fGeomBoundary);
        fEventAction->RegisterLiquidTrack(
            trackID, track->GetParentID(),
            track->GetParticleDefinition()->GetPDGEncoding(), entering);

        if (edep > 0.) {
            const G4int ancestorID = fEventAction->LiquidAncestorID(trackID);
            const G4int ancestorPDG = fEventAction->LiquidAncestorPDG(ancestorID);
            const G4ThreeVector p = LocalPosition(step, levelLQ);
            fEventAction->AddLiquidDeposit(
                {edep, niel, p.x(), p.y(), p.z(), time, stepLength,
                 ancestorID, ancestorPDG});
            fEventAction->AddLiquidAncestorEdep(trackID, edep);
        }
    }
}
