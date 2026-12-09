#ifndef SCINT_SPECTRA_HH
#define SCINT_SPECTRA_HH

#include "G4SystemOfUnits.hh"
#include "globals.hh"
#include <vector>

// Emission spectra of the two scintillators, relative intensity against
// photon energy. They define the materials, and the photon library is
// generated with the same spectra.

namespace spectra {

// liquid scintillator, LAB + PPO + bis-MSB. Two peaks at 400 and 420 nm and
// some PPO light left at 360 to 375 nm.
inline const std::vector<G4double> kLiquidE = {
    2.25*eV, 2.48*eV, 2.58*eV, 2.70*eV, 2.82*eV,
    2.88*eV, 2.95*eV, 3.02*eV, 3.10*eV, 3.22*eV,
    3.31*eV, 3.44*eV, 3.54*eV, 3.76*eV
};
inline const std::vector<G4double> kLiquidS = {
    0.00, 0.02, 0.05, 0.15, 0.40,
    0.70, 1.00, 0.80, 0.90, 0.35,
    0.25, 0.20, 0.10, 0.00
};

// polystyrene cubes, peak at 420 nm
inline const std::vector<G4double> kPlasticE = {
    2.48*eV, 2.61*eV, 2.76*eV, 2.82*eV,
    2.88*eV, 2.95*eV, 3.10*eV, 3.31*eV, 3.54*eV
};
inline const std::vector<G4double> kPlasticS = {
    0.01, 0.05, 0.20, 0.35,
    0.55, 1.00, 0.40, 0.05, 0.00
};

}

#endif
