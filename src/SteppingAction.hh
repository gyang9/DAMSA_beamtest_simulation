#ifndef STEPPING_ACTION_HH
#define STEPPING_ACTION_HH

#include "G4UserSteppingAction.hh"

class EventAction;

// Records the energy deposits in the two detectors, the particles entering
// the liquid and the optical photons arriving at the SiPMs.

class SteppingAction : public G4UserSteppingAction {
public:
    explicit SteppingAction(EventAction* eventAction);
    ~SteppingAction() override = default;
    void UserSteppingAction(const G4Step*) override;

private:
    EventAction* fEventAction;
};

#endif
