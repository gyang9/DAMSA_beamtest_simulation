#include "EventAction.hh"
#include "RunAction.hh"

#include "G4Event.hh"
#include "G4Gamma.hh"
#include "G4Neutron.hh"
#include "G4ParticleDefinition.hh"
#include "G4RunManager.hh"

#include <algorithm>
#include <cmath>

using namespace geom;

namespace {

RunAction* GetRunAction()
{
    return (RunAction*)G4RunManager::GetRunManager()->GetUserRunAction();
}

}

void EventAction::BeginOfEventAction(const G4Event* event)
{
    fEventID = event->GetEventID();
    fNNeutrons = 0; fNGammas = 0; fNOther = 0;
    fP1OptPE = 0; fLQOptPE = 0;
    fLiquidDeposits.clear();
    fPaddle1Deposits.clear();
    fLiquidHits.clear();
    fPaddle1Hits.clear();
    fPhotonChains.clear();
    fEnteredLiquid.clear();
    fLiquidAncestor.clear();
    fLiquidAncestorPDG.clear();
    fLiquidAncestorEdep.clear();
}

void EventAction::AddOpticalHit(G4bool isP1, G4int view, G4int a, G4int b,
                                G4double time, const G4Track* photon)
{
    const OpticalHit hit = {view, a, b, time};
    if (isP1) { fP1OptPE++; fPaddle1Hits.push_back(hit); }
    else      { fLQOptPE++; fLiquidHits.push_back(hit); }
    if (GetRunAction()->IsTimingMode()) WriteChain(isP1, hit, photon);
}

void EventAction::WriteChain(G4bool isP1, const OpticalHit& hit,
                             const G4Track* photon)
{
    auto& out = GetRunAction()->ChainFile();
    out << fEventID << "," << (isP1 ? "P1" : "LQ") << "," << hit.view << ","
        << hit.a << "," << hit.b << "," << hit.time << ",";

    auto it = fPhotonChains.find(photon);
    if (it == fPhotonChains.end()) {
        out << "?,-1,-1,-1,-1,-1,-1\n";
        return;
    }
    const PhotonRecord& r = it->second;
    out << r.type << "," << r.depT << "," << r.emitT << "," << r.wlsAbsT
        << "," << r.wlsEmitT << "," << r.pathLen << "," << (int)r.nWls << "\n";
}

void EventAction::AddLiquidEntry(G4int trackID,
                                 const G4ParticleDefinition* particle)
{
    if (!fEnteredLiquid.insert(trackID).second) return;
    if (particle == G4Neutron::Definition())    fNNeutrons++;
    else if (particle == G4Gamma::Definition()) fNGammas++;
    else if (particle->GetPDGCharge() != 0.)    fNOther++;
}

void EventAction::RegisterLiquidTrack(G4int trackID, G4int parentID, G4int pdg,
                                      G4bool entering)
{
    if (fLiquidAncestor.count(trackID)) return;

    if (!entering) {
        auto parent = fLiquidAncestor.find(parentID);
        if (parent != fLiquidAncestor.end() && parent->second >= 0) {
            fLiquidAncestor[trackID] = parent->second;
            return;
        }
    }
    // The track enters the liquid, or its parent was never seen in the
    // liquid. The second case also covers a track that was suspended at the
    // boundary to track the optical photons first. When it continues, its
    // first step in the liquid does not start on the boundary any more.
    fLiquidAncestor[trackID] = trackID;
    fLiquidAncestorPDG[trackID] = pdg;
}

void EventAction::AddLiquidAncestorEdep(G4int trackID, G4double edep)
{
    auto it = fLiquidAncestor.find(trackID);
    if (it != fLiquidAncestor.end() && it->second >= 0)
        fLiquidAncestorEdep[it->second] += edep;
}

// The light of a deposit is put on the three fibers that cross its cell,
// pePerMeV on each. A channel is hit if it has at least kPEThreshold. A view
// is used if it has more than 3 hit channels, and the views used are
// combined into voxels. The detector is selected with at least 2 views and
// 3 voxels. With 2 readout views the fibers along y are not read out: their
// view is not used and their light is not in the total.
EventAction::DetectorResult
EventAction::Reconstruct(const std::vector<Deposit>& deposits,
                         G4double pePerMeV, G4int nReadoutViews) const
{
    DetectorResult r{};
    r.chanTime = -1.;
    if (deposits.empty()) return r;

    const G4int N = kNCells;
    // per channel: photoelectrons, energy, and energy weighted time.
    // X, Y, Z is the direction of the fiber.
    G4double peX[N][N]={}, peY[N][N]={}, peZ[N][N]={};
    G4double ewX[N][N]={}, ewY[N][N]={}, ewZ[N][N]={};
    G4double etX[N][N]={}, etY[N][N]={}, etZ[N][N]={};

    for (const auto& d : deposits) {
        const int ix = std::clamp((int)((d.x + kDetInnerHalf) / kCellPitch), 0, N-1);
        const int iy = std::clamp((int)((d.y + kDetInnerHalf) / kCellPitch), 0, N-1);
        const int iz = std::clamp((int)((d.z + kDetInnerHalf) / kCellPitch), 0, N-1);
        const G4double pe = d.edep * pePerMeV;

        peX[iy][iz] += pe; ewX[iy][iz] += d.edep; etX[iy][iz] += d.t * d.edep;
        peY[ix][iz] += pe; ewY[ix][iz] += d.edep; etY[ix][iz] += d.t * d.edep;
        peZ[ix][iy] += pe; ewZ[ix][iy] += d.edep; etZ[ix][iy] += d.t * d.edep;
        r.totalPE += pe * nReadoutViews;
    }

    const G4bool readY = (nReadoutViews >= 3);
    bool hitYZ[N][N]={}, hitXZ[N][N]={}, hitXY[N][N]={};
    G4double timeSum = 0.;
    G4int nChannels = 0;

    for (int a = 0; a < N; a++) {
        for (int b = 0; b < N; b++) {
            if (peX[a][b] >= kPEThreshold) {
                hitYZ[a][b] = true; r.nhit[0]++;
                if (ewX[a][b] > 0.) { timeSum += etX[a][b] / ewX[a][b]; nChannels++; }
            }
            if (peY[a][b] >= kPEThreshold) {
                hitXZ[a][b] = true; r.nhit[1]++;
                if (readY && ewY[a][b] > 0.) { timeSum += etY[a][b] / ewY[a][b]; nChannels++; }
            }
            if (peZ[a][b] >= kPEThreshold) {
                hitXY[a][b] = true; r.nhit[2]++;
                if (ewZ[a][b] > 0.) { timeSum += etZ[a][b] / ewZ[a][b]; nChannels++; }
            }
        }
    }
    r.chanTime = (nChannels > 0) ? timeSum / nChannels : -1.;

    const bool useYZ = (r.nhit[0] > 3);
    const bool useXZ = (readY && r.nhit[1] > 3);
    const bool useXY = (r.nhit[2] > 3);
    const G4int nViews = useYZ + useXZ + useXY;

    // a voxel needs a hit in every view that is used
    if (nViews >= 2) {
        for (int ix = 0; ix < N; ix++)
            for (int iy = 0; iy < N; iy++)
                for (int iz = 0; iz < N; iz++)
                    if ((!useYZ || hitYZ[iy][iz]) &&
                        (!useXZ || hitXZ[ix][iz]) &&
                        (!useXY || hitXY[ix][iy]))
                        r.nVoxels++;
    }

    r.selected = (nViews >= 2 && r.nVoxels >= 3);
    return r;
}

// Direction of the largest spread of the deposits, weighted with the energy
G4double EventAction::ThetaPCA(const std::vector<Deposit>& deposits)
{
    if (deposits.size() < 2) return -1.;

    G4double cx = 0, cy = 0, cz = 0, wt = 0;
    for (const auto& d : deposits) {
        cx += d.x * d.edep; cy += d.y * d.edep;
        cz += d.z * d.edep; wt += d.edep;
    }
    if (wt <= 0.) return -1.;
    cx /= wt; cy /= wt; cz /= wt;

    G4double cov[3][3] = {};
    for (const auto& d : deposits) {
        const G4double dx = d.x - cx, dy = d.y - cy, dz = d.z - cz, w = d.edep;
        cov[0][0] += w*dx*dx; cov[0][1] += w*dx*dy; cov[0][2] += w*dx*dz;
        cov[1][1] += w*dy*dy; cov[1][2] += w*dy*dz; cov[2][2] += w*dz*dz;
    }
    cov[1][0] = cov[0][1]; cov[2][0] = cov[0][2]; cov[2][1] = cov[1][2];

    // largest eigenvector by power iteration
    G4double v[3] = {1., 1., 1.};
    for (int iter = 0; iter < 50; iter++) {
        G4double nv[3] = {};
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                nv[i] += cov[i][j] * v[j];
        const G4double norm = std::sqrt(nv[0]*nv[0] + nv[1]*nv[1] + nv[2]*nv[2]);
        if (norm < 1e-12) return -1.;
        for (int i = 0; i < 3; i++) v[i] = nv[i] / norm;
    }
    return std::acos(std::abs(v[2])) * 180. / M_PI;
}

// Straight line fits of x and y against z, weighted with the energy
G4double EventAction::ThetaRegression(const std::vector<Deposit>& deposits)
{
    if (deposits.size() < 2) return -1.;

    G4double sw = 0, sz = 0, sz2 = 0, sx = 0, sxz = 0, sy = 0, syz = 0;
    for (const auto& d : deposits) {
        const G4double w = d.edep;
        sw  += w;
        sz  += w * d.z;
        sz2 += w * d.z * d.z;
        sx  += w * d.x;
        sxz += w * d.x * d.z;
        sy  += w * d.y;
        syz += w * d.y * d.z;
    }
    const G4double denom = sw * sz2 - sz * sz;
    if (std::abs(denom) < 1e-12) return -1.;

    const G4double bx = (sw * sxz - sz * sx) / denom;
    const G4double by = (sw * syz - sz * sy) / denom;
    return std::atan(std::sqrt(bx*bx + by*by)) * 180. / M_PI;
}

// The deposits are split at the mean z. The direction is the line between
// the centers of the two halves.
G4double EventAction::ThetaCentroid(const std::vector<Deposit>& deposits)
{
    if (deposits.size() < 2) return -1.;

    G4double zMean = 0, wt = 0;
    for (const auto& d : deposits) { zMean += d.z * d.edep; wt += d.edep; }
    if (wt <= 0.) return -1.;
    zMean /= wt;

    G4double x1 = 0, y1 = 0, z1 = 0, w1 = 0;
    G4double x2 = 0, y2 = 0, z2 = 0, w2 = 0;
    for (const auto& d : deposits) {
        if (d.z <= zMean) {
            x1 += d.x*d.edep; y1 += d.y*d.edep; z1 += d.z*d.edep; w1 += d.edep;
        } else {
            x2 += d.x*d.edep; y2 += d.y*d.edep; z2 += d.z*d.edep; w2 += d.edep;
        }
    }
    if (w1 <= 0. || w2 <= 0.) return -1.;
    x1 /= w1; y1 /= w1; z1 /= w1;
    x2 /= w2; y2 /= w2; z2 /= w2;

    const G4double dx = x2 - x1, dy = y2 - y1, dz = z2 - z1;
    const G4double len = std::sqrt(dx*dx + dy*dy + dz*dz);
    if (len < 1e-12) return -1.;
    return std::acos(std::abs(dz) / len) * 180. / M_PI;
}

void EventAction::EndOfEventAction(const G4Event*)
{
    auto run = GetRunAction();

    // The optical hits come first. In library mode there are hits and no
    // deposits.
    if (!fLiquidHits.empty() || !fPaddle1Hits.empty()) {
        auto& out = run->OpticalFile();
        for (const auto& h : fLiquidHits)
            out << fEventID << ",LQ," << h.view << "," << h.a << "," << h.b
                << "," << h.time << "\n";
        for (const auto& h : fPaddle1Hits)
            out << fEventID << ",P1," << h.view << "," << h.a << "," << h.b
                << "," << h.time << "\n";
        if (fEventID % 10000 == 0) out.flush();
    }

    if (fLiquidDeposits.empty() && fPaddle1Deposits.empty()) return;

    {
        auto& out = run->StepFile();
        for (const auto& d : fLiquidDeposits)
            out << fEventID << ",LQ," << d.edep << "," << d.niel << ","
                << d.x << "," << d.y << "," << d.z << "," << d.t << ","
                << d.stepLen << "," << d.ancestorID << "," << d.ancestorPDG
                << "\n";
        for (const auto& d : fPaddle1Deposits)
            out << fEventID << ",P1," << d.edep << "," << d.niel << ","
                << d.x << "," << d.y << "," << d.z << "," << d.t << ","
                << d.stepLen << "," << -1 << "," << 0 << "\n";
        if (fEventID % 10000 == 0) out.flush();
    }

    // Particles that brought energy into the liquid. singlePDG is the
    // particle type if there is only one of them.
    G4int nContrib = 0, singlePDG = 0, nProtonAnc = 0, nOtherAnc = 0;
    for (const auto& anc : fLiquidAncestorEdep) {
        if (anc.second <= 0.) continue;
        nContrib++;
        singlePDG = fLiquidAncestorPDG[anc.first];
        if (singlePDG == 2212) nProtonAnc++;
        else                   nOtherAnc++;
    }
    if (nContrib != 1) singlePDG = 0;

    G4double lqEdep = 0.;
    for (const auto& d : fLiquidDeposits) lqEdep += d.edep;

    const DetectorResult lq = Reconstruct(fLiquidDeposits,  kLiquidPEperMeV,  3);
    const DetectorResult p1 = Reconstruct(fPaddle1Deposits, kPaddle1PEperMeV, 2);

    // kinetic energy from the time of flight between the two detectors,
    // with the proton mass
    G4double dt = -1., KE = -1.;
    if (lq.chanTime > 0. && p1.chanTime > 0.)
        dt = lq.chanTime - p1.chanTime;
    if (dt > 0.1) {
        const G4double beta = kFlightPath / (dt * kC_mm_ns);
        if (beta > 0. && beta < 1.)
            KE = kProtonMass * (1. / std::sqrt(1. - beta * beta) - 1.);
    }

    const G4double thetaPCA = ThetaPCA(fLiquidDeposits);
    const G4double thetaReg = ThetaRegression(fLiquidDeposits);
    const G4double thetaCen = ThetaCentroid(fLiquidDeposits);

    auto& out = run->EventFile();
    out << fEventID << ","
        << fNNeutrons << "," << fNGammas << "," << fNOther << ","
        << lqEdep << "," << lq.totalPE << ","
        << lq.nhit[0] << "," << lq.nhit[1] << "," << lq.nhit[2] << ","
        << lq.nVoxels << "," << (lq.selected ? 1 : 0) << "," << lq.chanTime << ","
        << p1.totalPE << ","
        << p1.nhit[0] << "," << p1.nhit[2] << ","
        << p1.nVoxels << "," << (p1.selected ? 1 : 0) << "," << p1.chanTime << ","
        << dt << "," << KE << ","
        << thetaPCA << "," << thetaReg << "," << thetaCen << ","
        << ((lq.selected && p1.selected) ? 1 : 0) << ","
        << nContrib << "," << singlePDG << ","
        << nProtonAnc << "," << nOtherAnc << ","
        << fLQOptPE << "," << fP1OptPE << "\n";

    // With the optical simulation an event takes long, so every line is
    // flushed. In fast mode this would only slow the job down.
    if (!run->IsFastMode() || (fEventID % 100000 == 0 && fEventID > 0))
        out.flush();

    if (fEventID % 100000 == 0 && fEventID > 0)
        G4cout << "  event " << fEventID << G4endl;
}
