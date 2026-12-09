#ifndef GEOMETRY_HH
#define GEOMETRY_HH

#include "G4SystemOfUnits.hh"
#include "globals.hh"

// Dimensions and positions of the setup, used by the geometry, the particle
// generator and the reconstruction. The beam goes along +z and starts at
// z = 0. Positions along the beamline are given in inches.

namespace geom {

constexpr G4double inch = 25.4 * mm;

// world
constexpr G4double kWorldHalfXY = 500.0 * mm;
constexpr G4double kWorldHalfZ  = 6500.0 * mm;

// beryllium target
constexpr G4double kTargetZ      = 32.0 * inch;    // center
constexpr G4double kTargetHalfT  = 0.75 * inch;    // 1.5 inch thick
constexpr G4double kTargetHalfXY = 50.0 * mm;

// sweeping magnet, an iron tube with the field inside the bore
constexpr G4double kMagnetFrontZ  = 36.0 * inch;
constexpr G4double kMagnetHalfLen = 200.0 * mm;
constexpr G4double kMagnetCenterZ = kMagnetFrontZ + kMagnetHalfLen;
constexpr G4double kMagnetInnerR  = 50.0 * mm;
constexpr G4double kMagnetOuterR  = 200.0 * mm;

// the two detectors, both shifted in y and turned around the x axis
constexpr G4double kPaddle1Z    = 132.0 * inch;
constexpr G4double kLiquidZ     = 238.0 * inch;
constexpr G4double kFlightPath  = (238.0 - 132.0) * inch;
constexpr G4double kDetYShift   = 20.0 * mm;
constexpr G4double kDetRotAngle = 45.0 * deg;

// detector box: 8 cm inner cube, 1/4 inch wall, and an air volume around it
// for the fiber ends and the SiPMs
constexpr G4double kDetInnerHalf = 40.0 * mm;
constexpr G4double kWallThick    = 6.35 * mm;
constexpr G4double kDetOuterHalf = kDetInnerHalf + kWallThick;
constexpr G4double kEnvelopeHalf = kDetOuterHalf + 3.0 * mm;

// cells and scintillator cubes
constexpr G4int    kNCells      = 8;
constexpr G4double kCellPitch   = 10.0 * mm;
constexpr G4double kCubeHalf    = 4.85 * mm;
constexpr G4double kHoleRadius  = 0.65 * mm;
constexpr G4double kFiberOffset = 1.5 * mm;    // fiber axis to cell center

// WLS fiber with two claddings, and the SiPM at its end
constexpr G4double kCoreRadius  = 0.50 * mm;
constexpr G4double kClad1Radius = 0.53 * mm;
constexpr G4double kClad2Radius = 0.56 * mm;
constexpr G4double kStubHalfLen = 0.75 * mm;   // fiber piece outside the wall
constexpr G4double kSiPMRadius  = 0.65 * mm;
constexpr G4double kSiPMHalfT   = 0.25 * mm;

// Emission points of the photon library. The same grid is used along x, y
// and z. The grid is centered at `origin` in the frame of the detector, and
// min and step are counted from there.
struct LibraryGrid {
    G4double origin;
    G4double min;
    G4double step;
    G4int n;
};
// the whole liquid
constexpr LibraryGrid kLibraryGridLQ = {0., -40.0 * mm, 4.0 * mm, 21};
// One cube, the one with the cell number 4 in x, y and z. Its center is half
// a cell away from the center of the detector. The grid coordinates are then
// the coordinates inside a cube.
constexpr LibraryGrid kLibraryGridP1 = {0.5 * kCellPitch, -4.0 * mm, 2.0 * mm, 5};

}

#endif
