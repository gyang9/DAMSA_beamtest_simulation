#ifndef EVENT_ACTION_HH
#define EVENT_ACTION_HH

#include "Geometry.hh"

#include "G4ThreeVector.hh"
#include "G4UserEventAction.hh"
#include "globals.hh"

#include <cmath>
#include <unordered_map>
#include <unordered_set>
#include <vector>

class G4ParticleDefinition;
class G4Track;

// Collects what SteppingAction finds in the two detectors and writes the
// output at the end of the event. It also makes a simple reconstruction of
// each detector directly from the energy deposits, with a fixed light yield.

class EventAction : public G4UserEventAction {
public:
    EventAction() = default;
    ~EventAction() override = default;
    void BeginOfEventAction(const G4Event*) override;
    void EndOfEventAction(const G4Event*) override;

    // --- energy deposits, in the local frame of the detector ---
    struct Deposit {
        G4double edep, niel, x, y, z, t, stepLen;
        G4int ancestorID = -1, ancestorPDG = 0;
    };
    void AddLiquidDeposit(const Deposit& d)  { fLiquidDeposits.push_back(d); }
    void AddPaddle1Deposit(const Deposit& d) { fPaddle1Deposits.push_back(d); }

    // --- particles entering the liquid from outside ---
    // Neutrons, gammas and charged particles are counted, each track once.
    void AddLiquidEntry(G4int trackID, const G4ParticleDefinition* particle);

    // Every track in the liquid is assigned to the particle that brought its
    // energy in, its "ancestor". This is the track itself if it enters from
    // outside, otherwise the ancestor of its parent.
    void RegisterLiquidTrack(G4int trackID, G4int parentID, G4int pdg,
                             G4bool entering);
    void AddLiquidAncestorEdep(G4int trackID, G4double edep);
    G4int LiquidAncestorID(G4int trackID) const {
        auto it = fLiquidAncestor.find(trackID);
        return (it != fLiquidAncestor.end()) ? it->second : -1;
    }
    G4int LiquidAncestorPDG(G4int ancestorID) const {
        auto it = fLiquidAncestorPDG.find(ancestorID);
        return (it != fLiquidAncestorPDG.end()) ? it->second : 0;
    }

    // --- photons detected in the SiPMs ---
    void AddOpticalHit(G4bool isP1, G4int view, G4int a, G4int b,
                       G4double time, const G4Track* photon);

    // --- timing of the photons, written with TIMING_MODE=1 ---
    // For every detected photon: time of the energy deposit, emission of the
    // scintillation photon, absorption in a fiber, emission by the fiber.
    //
    // The records are kept per photon track. A secondary has no track ID
    // before it is tracked, so the address of its G4Track is used as the key.
    // It is the same object that is tracked later.
    struct PhotonRecord {
        float depT;              // energy deposit of the parent (ns)
        float emitT;             // creation of the photon (ns)
        float bx, by, bz;        // where it was created (world, mm)
        float wlsAbsT  = -1.f;   // first absorption in a fiber (ns)
        float wlsEmitT = -1.f;   // last emission by a fiber (ns)
        float pathLen  = -1.f;   // straight line from creation to the
                                 // first absorption (mm)
        char  type;              // S scintillation, C Cerenkov
        char  det;               // L liquid, P paddle, ? elsewhere
        unsigned char nWls = 0;  // number of absorptions in a fiber
    };
    void RegisterPrimaryPhoton(const G4Track* photon, char type, char det,
                               G4double depT, G4double emitT,
                               const G4ThreeVector& pos) {
        fPhotonChains[photon] = {(float)depT, (float)emitT,
                                 (float)pos.x(), (float)pos.y(), (float)pos.z(),
                                 -1.f, -1.f, -1.f, type, det, 0};
    }
    // photon emitted by a fiber, it continues the record of the absorbed one
    void RegisterWLSPhoton(const G4Track* photon, const G4Track* parent,
                           G4double absT, G4double emitT,
                           const G4ThreeVector& absPos) {
        auto it = fPhotonChains.find(parent);
        if (it == fPhotonChains.end()) return;
        PhotonRecord r = it->second;
        if (r.wlsAbsT < 0.f) {
            r.wlsAbsT = (float)absT;
            const G4double dx = absPos.x() - r.bx;
            const G4double dy = absPos.y() - r.by;
            const G4double dz = absPos.z() - r.bz;
            r.pathLen = (float)std::sqrt(dx*dx + dy*dy + dz*dz);
        }
        r.wlsEmitT = (float)emitT;
        if (r.nWls < 255) r.nWls++;
        fPhotonChains[photon] = r;
    }
    // The G4Track objects are deleted after tracking and the addresses are
    // used again. The record at the address of a new photon is from a dead
    // one and has to go.
    void ErasePhotonRecord(const G4Track* photon) { fPhotonChains.erase(photon); }

private:
    struct OpticalHit {
        G4int view, a, b;
        G4double time;
    };

    struct DetectorResult {
        G4int nhit[3];        // channels over threshold in YZ, XZ, XY
        G4int nVoxels;
        G4double totalPE;     // sum of the views that are read out
        G4double chanTime;    // mean time of the channels over threshold
        G4bool selected;
    };
    DetectorResult Reconstruct(const std::vector<Deposit>& deposits,
                               G4double pePerMeV, G4int nReadoutViews) const;

    // angle between the track and the local z axis in degrees, -1 if no fit
    static G4double ThetaPCA(const std::vector<Deposit>& deposits);
    static G4double ThetaRegression(const std::vector<Deposit>& deposits);
    static G4double ThetaCentroid(const std::vector<Deposit>& deposits);

    void WriteChain(G4bool isP1, const OpticalHit& hit, const G4Track* photon);

    G4int fEventID = -1;
    G4int fNNeutrons = 0, fNGammas = 0, fNOther = 0;
    G4int fP1OptPE = 0, fLQOptPE = 0;
    std::vector<Deposit> fLiquidDeposits, fPaddle1Deposits;
    std::vector<OpticalHit> fLiquidHits, fPaddle1Hits;
    std::unordered_map<const G4Track*, PhotonRecord> fPhotonChains;

    std::unordered_set<G4int> fEnteredLiquid;                 // tracks counted
    std::unordered_map<G4int, G4int> fLiquidAncestor;         // track -> ancestor
    std::unordered_map<G4int, G4int> fLiquidAncestorPDG;      // ancestor -> PDG
    std::unordered_map<G4int, G4double> fLiquidAncestorEdep;  // ancestor -> MeV

    // Parameters of the simple reconstruction. The photoelectrons per MeV
    // and view are what the optical simulation gives for 1 GeV protons going
    // through the detectors, 14.4 +- 0.2 in the liquid and 5.9 +- 0.1 in the
    // cubes with the default reflectivity of 0.90.
    static constexpr G4double kPEThreshold     = 5.0;   // per channel
    static constexpr G4double kLiquidPEperMeV  = 15.0;
    static constexpr G4double kPaddle1PEperMeV = 6.0;
    static constexpr G4double kProtonMass = 938.272;   // MeV
    static constexpr G4double kC_mm_ns    = 299.792;
};

#endif
