#include "BeamlineField.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>

BeamlineField::BeamlineField(G4double zCenter, G4double halfLength,
                             G4double boreRadius, G4double peakField)
    : fZCenter(zCenter), fHalfLength(halfLength),
      fBoreRadius(boreRadius), fPeakField(peakField),
      fEdgeField(0.2 * tesla)
{}

void BeamlineField::GetFieldValue(const G4double point[4],
                                  G4double* bField) const
{
    bField[0] = 0.;
    bField[1] = 0.;
    bField[2] = 0.;

    const G4double x = point[0];
    const G4double y = point[1];
    const G4double z = point[2];

    if (std::sqrt(x * x + y * y) > fBoreRadius) return;

    const G4double dz = std::abs(z - fZCenter);
    if (dz > fHalfLength) return;

    // field along x, a positive particle going along +z is bent towards +y
    bField[0] = fPeakField - (fPeakField - fEdgeField) * dz / fHalfLength;
}
