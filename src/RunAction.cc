#include "RunAction.hh"
#include "Config.hh"
#include "Geometry.hh"

#include "G4Run.hh"
#include "G4SystemOfUnits.hh"

#include <string>

void RunAction::BeginOfRunAction(const G4Run* run)
{
    fFastMode   = config::Flag("FAST_MODE");
    fTimingMode = config::Flag("TIMING_MODE");
    const config::Library library = config::LibraryMode();

    // JOB_ID goes into the file names, for jobs running in the same
    // directory. A macro with several /run/beamOn gives one set of files per
    // run, the runs after the first one are numbered.
    const std::string job = config::Text("JOB_ID");
    std::string suffix = job.empty() ? "" : "_" + job;
    if (run->GetRunID() > 0) suffix += "_run" + std::to_string(run->GetRunID());

    // one line per event with a deposit in one of the detectors
    std::string name = "neutron_events" + suffix + ".csv";
    fEventFile.open(name);
    fEventFile << "eventID,nNeutrons,nGammas,nOther,"
               << "lqEdep,lqPE,lqYZ,lqXZ,lqXY,lqVox,lqSel,lqTime,"
               << "p1PE,p1YZ,p1XY,p1Vox,p1Sel,p1Time,"
               << "dt,KE_MeV,"
               << "theta_pca,theta_reg,theta_cen,bothSel,"
               << "lq_nContrib,lq_singlePDG,lq_nProtonAnc,lq_nOtherAnc,"
               << "lqOptPE,p1OptPE\n";
    G4cout << "Events:         " << name << G4endl;

    // one line per photon detected in a SiPM
    std::string detector;
    if (library == config::Library::liquid) detector = "LQ";
    if (library == config::Library::paddle) detector = "P1";
    name = (detector.empty() ? "optical_hits" : "photon_library_" + detector)
           + suffix + ".csv";
    fOpticalFile.open(name);
    fOpticalFile << "eventID,det,view,a,b,time_ns\n";
    G4cout << "Optical hits:   " << name << G4endl;

    // one line per energy deposit
    name = "step_deposits" + suffix + ".csv";
    fStepFile.open(name);
    fStepFile << "eventID,det,edep,niel,x,y,z,time,step_mm,"
              << "ancestorID,ancestorPDG\n";
    G4cout << "Step deposits:  " << name << G4endl;

    // the times along the way of every detected photon
    if (fTimingMode) {
        name = "photon_chain" + suffix + ".csv";
        fChainFile.open(name);
        fChainFile << "eventID,det,view,a,b,tdet_ns,type,"
                   << "dep_ns,emit_ns,wlsAbs_ns,wlsEmit_ns,path_mm,n_wls\n";
        G4cout << "Photon chains:  " << name << G4endl;
    }

    // the grid of the photon library, for the code that reads the library
    if (!detector.empty()) {
        const geom::LibraryGrid grid = (library == config::Library::liquid)
            ? geom::kLibraryGridLQ : geom::kLibraryGridP1;
        name = "library_grid_" + detector + suffix + ".txt";
        std::ofstream meta(name);
        meta << "detector=" << detector << "\n"
             << "grid_min_mm=" << grid.min/mm << "\n"
             << "grid_step_mm=" << grid.step/mm << "\n"
             << "grid_n=" << grid.n << "\n"
             << "photons_per_point="
             << config::Integer("LIBRARY_PHOTONS", 5000) << "\n";
        G4cout << "Library grid:   " << name << G4endl;
    }
}

void RunAction::EndOfRunAction(const G4Run* run)
{
    fEventFile.close();
    fOpticalFile.close();
    fStepFile.close();
    if (fChainFile.is_open()) fChainFile.close();

    G4cout << "\nRun finished, " << run->GetNumberOfEvent() << " events"
           << G4endl;
}
