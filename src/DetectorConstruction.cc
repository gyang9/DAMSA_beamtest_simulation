#include "DetectorConstruction.hh"
#include "BeamlineField.hh"
#include "Config.hh"
#include "Geometry.hh"
#include "ScintSpectra.hh"

#include "G4Box.hh"
#include "G4ChordFinder.hh"
#include "G4ClassicalRK4.hh"
#include "G4Colour.hh"
#include "G4FieldManager.hh"
#include "G4LogicalBorderSurface.hh"
#include "G4LogicalVolume.hh"
#include "G4MagIntegratorDriver.hh"
#include "G4Mag_UsualEqRhs.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4OpticalSurface.hh"
#include "G4PVPlacement.hh"
#include "G4RotationMatrix.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4TransportationManager.hh"
#include "G4Tubs.hh"
#include "G4VisAttributes.hh"

#include <sstream>
#include <vector>

using namespace geom;

namespace {

// Photon energies of the optical tables, from 700 nm down to 350 nm.
// For orientation: Y11 absorbs around 431 nm and emits around 476 nm, the
// scintillators emit around 420 nm and the SiPM is most sensitive at 450 nm.
const std::vector<G4double> kPhotonE = {
    1.77*eV, 2.00*eV, 2.21*eV, 2.38*eV, 2.48*eV,
    2.61*eV, 2.76*eV, 2.88*eV, 2.95*eV, 3.10*eV,
    3.31*eV, 3.44*eV, 3.54*eV
};

// a property that does not depend on the photon energy
std::vector<G4double> Flat(G4double value)
{
    return std::vector<G4double>(kPhotonE.size(), value);
}

}

void DetectorConstruction::DefineMaterials()
{
    auto nist = G4NistManager::Instance();
    auto elC = nist->FindOrBuildElement("C");
    auto elH = nist->FindOrBuildElement("H");
    auto elO = nist->FindOrBuildElement("O");

    fAir           = nist->FindOrBuildMaterial("G4_AIR");
    fBeryllium     = nist->FindOrBuildMaterial("G4_Be");
    fIron          = nist->FindOrBuildMaterial("G4_Fe");
    fSilicon       = nist->FindOrBuildMaterial("G4_Si");
    fPolycarbonate = nist->FindOrBuildMaterial("G4_POLYCARBONATE");

    // air needs a refractive index, otherwise there are no boundary processes
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("RINDEX", kPhotonE, Flat(1.0));
        fAir->SetMaterialPropertiesTable(mpt);
    }

    // acrylic, the box of the liquid detector
    fAcrylic = new G4Material("Acrylic", 1.18*g/cm3, 3);
    fAcrylic->AddElement(elC, 5);
    fAcrylic->AddElement(elH, 8);
    fAcrylic->AddElement(elO, 2);
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("RINDEX",    kPhotonE, Flat(1.49));
        mpt->AddProperty("ABSLENGTH", kPhotonE, Flat(5.*m));
        fAcrylic->SetMaterialPropertiesTable(mpt);
    }

    // polystyrene scintillator of the cubes
    fPolystyrene = new G4Material("PlasticScint", 1.023*g/cm3, 2);
    fPolystyrene->AddElement(elC, 8);
    fPolystyrene->AddElement(elH, 8);
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("RINDEX",    kPhotonE, Flat(1.59));
        mpt->AddProperty("ABSLENGTH", kPhotonE, Flat(2.*m));
        mpt->AddProperty("SCINTILLATIONCOMPONENT1",
                         spectra::kPlasticE, spectra::kPlasticS);
        mpt->AddConstProperty("SCINTILLATIONYIELD", 10000./MeV);
        mpt->AddConstProperty("RESOLUTIONSCALE", 1.0);
        mpt->AddConstProperty("SCINTILLATIONTIMECONSTANT1", 2.4*ns);
        fPolystyrene->SetMaterialPropertiesTable(mpt);
        fPolystyrene->GetIonisation()->SetBirksConstant(0.126*mm/MeV);
    }

    // Liquid scintillator, LAB with PPO and bis-MSB. The bis-MSB moves the
    // PPO light to about 420 nm where Y11 absorbs. The scattering length is
    // only 5 mm, so the light stays close to where it is produced.
    fLiquidScint = new G4Material("LiquidScint", 1.03*g/cm3, 2);
    fLiquidScint->AddElement(elC, 9);
    fLiquidScint->AddElement(elH, 10);
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("RINDEX",    kPhotonE, Flat(1.42));
        mpt->AddProperty("ABSLENGTH", kPhotonE, Flat(1.*m));
        mpt->AddProperty("RAYLEIGH",  kPhotonE, Flat(5.*mm));
        mpt->AddProperty("SCINTILLATIONCOMPONENT1",
                         spectra::kLiquidE, spectra::kLiquidS);
        mpt->AddConstProperty("SCINTILLATIONYIELD", 12000./MeV);
        mpt->AddConstProperty("RESOLUTIONSCALE", 1.0);

        // One decay time of 5 ns by default. A second, slow component is
        // added when LQ_TAU_SLOW and LQ_FRAC_FAST are given.
        const G4double tauFast  = config::Number("LQ_TAU_FAST", 5.0);
        const G4double tauSlow  = config::Number("LQ_TAU_SLOW", 0.0);
        const G4double fracFast = config::Number("LQ_FRAC_FAST", 1.0);
        mpt->AddConstProperty("SCINTILLATIONTIMECONSTANT1", tauFast*ns);
        if (tauSlow > 0. && fracFast < 1.0) {
            mpt->AddProperty("SCINTILLATIONCOMPONENT2",
                             spectra::kLiquidE, spectra::kLiquidS);
            mpt->AddConstProperty("SCINTILLATIONTIMECONSTANT2", tauSlow*ns);
            mpt->AddConstProperty("SCINTILLATIONYIELD1", fracFast);
            mpt->AddConstProperty("SCINTILLATIONYIELD2", 1.0 - fracFast);
            G4cout << "Liquid scintillator decay: " << tauFast << " ns ("
                   << fracFast << ") and " << tauSlow << " ns ("
                   << 1.0 - fracFast << ")" << G4endl;
        } else {
            G4cout << "Liquid scintillator decay: " << tauFast << " ns"
                   << G4endl;
        }
        fLiquidScint->SetMaterialPropertiesTable(mpt);
        fLiquidScint->GetIonisation()->SetBirksConstant(0.12*mm/MeV);
    }

    // Core of the Kuraray Y-11(200) fiber. It absorbs the blue light and
    // emits it again in the green.
    fY11 = new G4Material("Y11Core", 1.05*g/cm3, 2);
    fY11->AddElement(elC, 8);
    fY11->AddElement(elH, 8);
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("RINDEX",    kPhotonE, Flat(1.59));
        mpt->AddProperty("ABSLENGTH", kPhotonE, Flat(4.*m));
        mpt->AddProperty("WLSABSLENGTH", kPhotonE,
                         {10.*m, 10.*m, 10.*m, 10.*m, 200.*mm,
                          20.*mm, 1.4*mm, 1.0*mm, 1.2*mm, 3.3*mm,
                          50.*mm, 10.*m, 10.*m});
        mpt->AddProperty("WLSCOMPONENT",
                         {2.00*eV, 2.21*eV, 2.38*eV, 2.48*eV, 2.61*eV,
                          2.76*eV, 2.88*eV, 2.95*eV, 3.10*eV},
                         {0.00, 0.10, 0.58, 0.85, 1.00,
                          0.25, 0.05, 0.00, 0.00});

        // Decay time of Y-11, 7.1 ns (arXiv:2311.07297). WLS_TAU changes it,
        // for example to 3.64 ns for the YS-2 fiber of the same paper.
        const G4double wlsTau = config::Number("WLS_TAU", 7.1);
        mpt->AddConstProperty("WLSTIMECONSTANT", wlsTau*ns);
        G4cout << "WLS fiber decay time: " << wlsTau << " ns" << G4endl;
        fY11->SetMaterialPropertiesTable(mpt);
    }

    // inner cladding, PMMA
    fPMMA = new G4Material("PMMA_clad", 1.19*g/cm3, 3);
    fPMMA->AddElement(elC, 5);
    fPMMA->AddElement(elH, 8);
    fPMMA->AddElement(elO, 2);
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("RINDEX",    kPhotonE, Flat(1.49));
        mpt->AddProperty("ABSLENGTH", kPhotonE, Flat(4.*m));
        fPMMA->SetMaterialPropertiesTable(mpt);
    }

    // outer cladding, fluorinated polymer
    fFluorPolymer = new G4Material("FluorinatedPolymer", 1.43*g/cm3, 2);
    fFluorPolymer->AddElement(elC, 2);
    fFluorPolymer->AddElement(elH, 2);
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("RINDEX",    kPhotonE, Flat(1.42));
        mpt->AddProperty("ABSLENGTH", kPhotonE, Flat(4.*m));
        fFluorPolymer->SetMaterialPropertiesTable(mpt);
    }

    // polycarbonate, the box of the cube detector
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("RINDEX", kPhotonE, Flat(1.58));
        fPolycarbonate->SetMaterialPropertiesTable(mpt);
    }

    // SiPM. It only needs an index to let the photons arrive. Every photon
    // that reaches its face is counted with the detection efficiency and
    // stopped in SteppingAction. This includes the photons that Geant4
    // reflects at the face: they make a step of zero length in the SiPM
    // before they go back. So nothing is lost by reflection here, all
    // losses are in the detection efficiency.
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("RINDEX", kPhotonE, Flat(1.0));
        fSilicon->SetMaterialPropertiesTable(mpt);
    }
}

// Beryllium target and sweeping magnet. The back of the target is 8 cm in
// front of the magnet.
void DetectorConstruction::ConstructMagnetAndTarget(G4LogicalVolume* world)
{
    auto targetSolid = new G4Box("Target", kTargetHalfXY, kTargetHalfXY,
                                 kTargetHalfT);
    auto targetLog = new G4LogicalVolume(targetSolid, fBeryllium, "Target");
    targetLog->SetVisAttributes(new G4VisAttributes(G4Colour(0.7, 0.7, 0.3)));
    new G4PVPlacement(nullptr, G4ThreeVector(0., 0., kTargetZ),
                      targetLog, "Target", world, false, 0, true);

    auto yokeSolid = new G4Tubs("MagnetYoke", kMagnetInnerR, kMagnetOuterR,
                                kMagnetHalfLen, 0., 360.*deg);
    auto yokeLog = new G4LogicalVolume(yokeSolid, fIron, "MagnetYoke");
    yokeLog->SetVisAttributes(new G4VisAttributes(G4Colour(0.4, 0.4, 0.6)));
    new G4PVPlacement(nullptr, G4ThreeVector(0., 0., kMagnetCenterZ),
                      yokeLog, "MagnetYoke", world, false, 0, true);

    // Field at the center of the bore in tesla. 0.4 T is the setting of the
    // neutron runs, where the magnet bends the charged particles away from
    // the beam axis. BEAM_FIELD_T=0 switches the field off.
    const G4double peakField = config::Number("BEAM_FIELD_T", 0.4);
    if (peakField == 0.) {
        G4cout << "Sweeping magnet: field off" << G4endl;
        return;
    }
    G4cout << "Sweeping magnet: " << peakField << " T at the center"
           << G4endl;

    // The field object covers the whole world and is zero outside the bore.
    auto field       = new BeamlineField(kMagnetCenterZ, kMagnetHalfLen,
                                         kMagnetInnerR, peakField*tesla);
    auto eqRhs       = new G4Mag_UsualEqRhs(field);
    auto stepper     = new G4ClassicalRK4(eqRhs);
    auto driver      = new G4MagInt_Driver(0.01*mm, stepper,
                                           stepper->GetNumberOfVariables());
    auto chordFinder = new G4ChordFinder(driver);
    auto fieldMgr    = G4TransportationManager::GetTransportationManager()
                           ->GetFieldManager();
    fieldMgr->SetDetectorField(field);
    fieldMgr->SetChordFinder(chordFinder);
}

// Air envelope, box and inner volume of a detector. The envelope is turned
// by 45 degrees around x and shifted in y.
DetectorConstruction::DetectorBox DetectorConstruction::PlaceDetectorBox(
    G4LogicalVolume* world, const G4String& prefix,
    G4Material* wall, G4Material* filling, G4double zCenter)
{
    DetectorBox box;

    auto envSolid = new G4Box(prefix + "_Env", kEnvelopeHalf, kEnvelopeHalf,
                              kEnvelopeHalf);
    box.envelope = new G4LogicalVolume(envSolid, fAir, prefix + "_Env");
    box.envelope->SetVisAttributes(G4VisAttributes::GetInvisible());

    auto rot = new G4RotationMatrix();
    rot->rotateX(kDetRotAngle);
    new G4PVPlacement(rot, G4ThreeVector(0., kDetYShift, zCenter),
                      box.envelope, prefix + "_Env", world, false, 0, true);

    auto contSolid = new G4Box(prefix + "_Cont", kDetOuterHalf, kDetOuterHalf,
                               kDetOuterHalf);
    box.container = new G4LogicalVolume(contSolid, wall, prefix + "_Cont");
    new G4PVPlacement(nullptr, {}, box.container, prefix + "_Cont",
                      box.envelope, false, 0, true);

    auto innerSolid = new G4Box(prefix + "_Inner", kDetInnerHalf,
                                kDetInnerHalf, kDetInnerHalf);
    box.inner = new G4LogicalVolume(innerSolid, filling, prefix + "_Inner");
    box.innerPhys = new G4PVPlacement(nullptr, {}, box.inner,
                                      prefix + "_Inner", box.container,
                                      false, 0, true);

    return box;
}

// A piece of fiber: core inside the inner cladding inside the outer cladding.
// The outer cladding is returned, it is the volume to place.
G4LogicalVolume* DetectorConstruction::MakeFiber(const G4String& name,
                                                 G4double halfLength)
{
    auto clad2 = new G4LogicalVolume(
        new G4Tubs(name + "_c2", 0., kClad2Radius, halfLength, 0., 360.*deg),
        fFluorPolymer, name + "_c2");
    auto clad1 = new G4LogicalVolume(
        new G4Tubs(name + "_c1", 0., kClad1Radius, halfLength, 0., 360.*deg),
        fPMMA, name + "_c1");
    auto core = new G4LogicalVolume(
        new G4Tubs(name + "_co", 0., kCoreRadius, halfLength, 0., 360.*deg),
        fY11, name + "_co");

    auto cladVis = new G4VisAttributes(G4Colour(0.0, 0.5, 0.0, 0.3));
    clad2->SetVisAttributes(cladVis);
    clad1->SetVisAttributes(cladVis);
    core->SetVisAttributes(new G4VisAttributes(G4Colour(0.0, 0.8, 0.0, 0.5)));

    new G4PVPlacement(nullptr, {}, core, name + "_co", clad1, false, 0, false);
    new G4PVPlacement(nullptr, {}, clad1, name + "_c1", clad2, false, 0, false);
    return clad2;
}

// 8 x 8 fibers along each of the three axes. A fiber is made of a piece in
// the inner volume, one in each wall and a short piece outside each wall.
// The SiPM is at the positive end only.
//
// The copy number of a fiber and of its SiPM is 3 * (8 * a + b) + direction,
// with direction 0, 1, 2 for fibers along x, y, z. For a fiber along x, a and
// b are the cell numbers in y and z, for y they are x and z, for z they are
// x and y. SteppingAction decodes the copy number in the same way.
//
// With readoutY false the fibers along y end at the outside of the box and
// have no SiPM.
//
// With inAirHoles true the piece in the inner volume is inside a tube of air
// with the radius of the holes of the cubes. The air of the holes is then a
// volume of its own, different from the air between the cubes, and the two
// kinds of cube surface can be told apart, see ConstructPaddle1.
void DetectorConstruction::PlaceFibers(const DetectorBox& box,
                                       const G4String& prefix,
                                       G4bool readoutY, G4bool inAirHoles)
{
    const G4double wallHalf = 0.5 * kWallThick;

    auto fiberInner = MakeFiber(prefix + "_fI", kDetInnerHalf);
    auto fiberWall  = MakeFiber(prefix + "_fW", wallHalf);
    auto fiberStub  = MakeFiber(prefix + "_fS", kStubHalfLen);

    if (inAirHoles) {
        auto holeSolid = new G4Tubs(prefix + "_Hole", 0., kHoleRadius,
                                    kDetInnerHalf, 0., 360.*deg);
        auto holeLog = new G4LogicalVolume(holeSolid, fAir, prefix + "_Hole");
        holeLog->SetVisAttributes(G4VisAttributes::GetInvisible());
        new G4PVPlacement(nullptr, {}, fiberInner, prefix + "_fI", holeLog,
                          false, 0, false);
        fiberInner = holeLog;
    }

    auto sipmSolid = new G4Tubs(prefix + "_SiPM", 0., kSiPMRadius, kSiPMHalfT,
                                0., 360.*deg);
    auto sipmLog = new G4LogicalVolume(sipmSolid, fSilicon, prefix + "_SiPM");
    sipmLog->SetVisAttributes(new G4VisAttributes(G4Colour(0.9, 0.1, 0.1)));

    // the tubes are made along z
    auto alongX = new G4RotationMatrix();
    alongX->rotateY(90.*deg);
    auto alongY = new G4RotationMatrix();
    alongY->rotateX(90.*deg);

    const G4double wallCenter = kDetInnerHalf + wallHalf;
    const G4double stubCenter = kDetOuterHalf + kStubHalfLen;
    const G4double sipmCenter = kDetOuterHalf + 2.0*kStubHalfLen + kSiPMHalfT;

    G4int copyNo = 0;

    // one fiber, at the transverse position (c1, c2) of the cell center
    auto placeFiber = [&](G4int dir, G4double c1, G4double c2) {
        // point on the fiber axis at the distance d from the detector center
        auto at = [&](G4double d) -> G4ThreeVector {
            if (dir == 0) return {d, c1, c2 + kFiberOffset};
            if (dir == 1) return {c1 + kFiberOffset, d, c2};
            return {c1, c2 + kFiberOffset, d};
        };
        G4RotationMatrix* rot =
            (dir == 0) ? alongX : (dir == 1) ? alongY : nullptr;

        std::ostringstream ss;
        ss << prefix << "_F" << dir << "_" << copyNo;
        const G4String name = ss.str();

        new G4PVPlacement(rot, at(0.), fiberInner, name + "_in",
                          box.inner, false, copyNo, false);
        new G4PVPlacement(rot, at(-wallCenter), fiberWall, name + "_wN",
                          box.container, false, copyNo, false);
        new G4PVPlacement(rot, at(+wallCenter), fiberWall, name + "_wP",
                          box.container, false, copyNo, false);
        if (readoutY || dir != 1) {
            new G4PVPlacement(rot, at(-stubCenter), fiberStub, name + "_sN",
                              box.envelope, false, copyNo, false);
            new G4PVPlacement(rot, at(+stubCenter), fiberStub, name + "_sP",
                              box.envelope, false, copyNo, false);
            new G4PVPlacement(rot, at(+sipmCenter), sipmLog, name + "_siP",
                              box.envelope, false, copyNo, false);
        }
        copyNo++;
    };

    for (G4int a = 0; a < kNCells; a++) {
        const G4double ca = (a - 0.5*(kNCells - 1)) * kCellPitch;
        for (G4int b = 0; b < kNCells; b++) {
            const G4double cb = (b - 0.5*(kNCells - 1)) * kCellPitch;
            for (G4int dir = 0; dir < 3; dir++) placeFiber(dir, ca, cb);
        }
    }
}

// Cube detector (paddle 1): 8 x 8 x 8 scintillator cubes in a polycarbonate
// box. Only the fibers along x and z are read out.
//
// The cubes have a white TiO2 layer on their six faces. The layer has no
// volume here. It is an optical surface between a cube and the air around
// the cubes: a photon arriving there is reflected in a random direction
// (Lambert) with the probability P1_REFLECTIVITY, 0.90 by default, and is
// absorbed otherwise. Nothing goes through the layer. The walls of the fiber
// holes have no layer. There the light leaves the cube as at any surface
// between polystyrene and air, and this is how it gets to the fibers.
void DetectorConstruction::ConstructPaddle1(G4LogicalVolume* world)
{
    auto box = PlaceDetectorBox(world, "P1", fPolycarbonate, fAir, kPaddle1Z);
    box.container->SetVisAttributes(
        new G4VisAttributes(G4Colour(0.6, 0.6, 0.6, 0.3)));
    box.inner->SetVisAttributes(G4VisAttributes::GetInvisible());

    // Cube with three holes, one along each axis. The holes are shifted from
    // the center by the fiber offset so that they do not cross.
    const G4double holeHalf = kCubeHalf + 0.5*mm;
    auto holeAlongX = new G4RotationMatrix();
    holeAlongX->rotateY(90.*deg);
    auto holeAlongY = new G4RotationMatrix();
    holeAlongY->rotateX(90.*deg);

    auto cubeBox = new G4Box("P1_CubeBox", kCubeHalf, kCubeHalf, kCubeHalf);
    auto holeX = new G4Tubs("P1_HoleX", 0., kHoleRadius, holeHalf, 0., 360.*deg);
    auto holeY = new G4Tubs("P1_HoleY", 0., kHoleRadius, holeHalf, 0., 360.*deg);
    auto holeZ = new G4Tubs("P1_HoleZ", 0., kHoleRadius, holeHalf, 0., 360.*deg);

    auto cube1 = new G4SubtractionSolid("P1_Cube1", cubeBox, holeX, holeAlongX,
                                        G4ThreeVector(0., 0., kFiberOffset));
    auto cube2 = new G4SubtractionSolid("P1_Cube2", cube1, holeY, holeAlongY,
                                        G4ThreeVector(kFiberOffset, 0., 0.));
    auto cubeSolid = new G4SubtractionSolid("P1_Cube", cube2, holeZ, nullptr,
                                            G4ThreeVector(0., kFiberOffset, 0.));

    auto cubeLog = new G4LogicalVolume(cubeSolid, fPolystyrene, "P1_Cube");
    cubeLog->SetVisAttributes(
        new G4VisAttributes(G4Colour(0.2, 0.6, 1.0, 0.4)));

    const G4double reflectivity = config::Number("P1_REFLECTIVITY", 0.90);
    if (reflectivity < 0. || reflectivity > 1.) {
        G4Exception("DetectorConstruction::ConstructPaddle1", "Paddle001",
                    FatalException, "P1_REFLECTIVITY has to be between 0 and 1");
    }
    G4cout << "Cube reflector: reflectivity " << reflectivity << G4endl;

    // "frontpainted" means reflection or absorption only, no refraction
    auto tio2 = new G4OpticalSurface("TiO2Surface");
    tio2->SetType(dielectric_dielectric);
    tio2->SetFinish(groundfrontpainted);
    tio2->SetModel(unified);
    {
        auto mpt = new G4MaterialPropertiesTable();
        mpt->AddProperty("REFLECTIVITY", {1.77*eV, 3.54*eV},
                         {reflectivity, reflectivity});
        tio2->SetMaterialPropertiesTable(mpt);
    }

    G4int id = 0;
    for (G4int ix = 0; ix < kNCells; ix++) {
        const G4double xc = (ix - 0.5*(kNCells - 1)) * kCellPitch;
        for (G4int iy = 0; iy < kNCells; iy++) {
            const G4double yc = (iy - 0.5*(kNCells - 1)) * kCellPitch;
            for (G4int iz = 0; iz < kNCells; iz++) {
                const G4double zc = (iz - 0.5*(kNCells - 1)) * kCellPitch;
                std::ostringstream ss;
                ss << "P1_Cube_" << ix << "_" << iy << "_" << iz;
                auto cube = new G4PVPlacement(nullptr,
                                              G4ThreeVector(xc, yc, zc),
                                              cubeLog, ss.str(), box.inner,
                                              false, id++, false);
                // The surface is given for the two directions, from the
                // cube to the air between the cubes and back. The air in the
                // holes is another volume (see PlaceFibers) and has no
                // surface.
                new G4LogicalBorderSurface("TiO2_out", cube, box.innerPhys,
                                           tio2);
                new G4LogicalBorderSurface("TiO2_in", box.innerPhys, cube,
                                           tio2);
            }
        }
    }

    PlaceFibers(box, "P1", false, true);
}

// Liquid detector: the same box in acrylic, filled with liquid scintillator.
// The fibers are in the liquid and all three directions are read out.
void DetectorConstruction::ConstructLiquid(G4LogicalVolume* world)
{
    auto box = PlaceDetectorBox(world, "LQ", fAcrylic, fLiquidScint, kLiquidZ);
    box.container->SetVisAttributes(
        new G4VisAttributes(G4Colour(0.8, 0.8, 0.9, 0.3)));
    box.inner->SetVisAttributes(
        new G4VisAttributes(G4Colour(0.3, 0.7, 1.0, 0.3)));

    PlaceFibers(box, "LQ", true, false);
}

G4VPhysicalVolume* DetectorConstruction::Construct()
{
    DefineMaterials();

    auto worldSolid = new G4Box("World", kWorldHalfXY, kWorldHalfXY,
                                kWorldHalfZ);
    auto worldLog = new G4LogicalVolume(worldSolid, fAir, "World");
    worldLog->SetVisAttributes(G4VisAttributes::GetInvisible());
    auto worldPhys = new G4PVPlacement(nullptr, {}, worldLog, "World",
                                       nullptr, false, 0, true);

    // BEAM3_MODE=1 is the setup of the beam_3 runs. The target was out of the
    // beam and the magnet was off, so both are left out.
    if (config::Flag("BEAM3_MODE")) {
        G4cout << "BEAM3_MODE: no target, no magnet" << G4endl;
    } else {
        ConstructMagnetAndTarget(worldLog);
    }
    ConstructPaddle1(worldLog);
    ConstructLiquid(worldLog);

    return worldPhys;
}
