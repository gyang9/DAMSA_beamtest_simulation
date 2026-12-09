#ifndef RUN_ACTION_HH
#define RUN_ACTION_HH

#include "G4UserRunAction.hh"
#include "globals.hh"
#include <fstream>

// Opens the output files at the start of the run. All of them are CSV
// files, see the README for the columns.

class RunAction : public G4UserRunAction {
public:
    RunAction() = default;
    ~RunAction() override = default;
    void BeginOfRunAction(const G4Run*) override;
    void EndOfRunAction(const G4Run*) override;

    std::ofstream& EventFile()   { return fEventFile; }
    std::ofstream& OpticalFile() { return fOpticalFile; }
    std::ofstream& StepFile()    { return fStepFile; }
    std::ofstream& ChainFile()   { return fChainFile; }
    bool IsFastMode() const   { return fFastMode; }
    bool IsTimingMode() const { return fTimingMode; }

private:
    std::ofstream fEventFile;
    std::ofstream fOpticalFile;
    std::ofstream fStepFile;
    std::ofstream fChainFile;
    bool fFastMode = false;
    bool fTimingMode = false;
};

#endif
