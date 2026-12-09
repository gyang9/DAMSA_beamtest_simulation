#ifndef BEAMLINE_FIELD_HH
#define BEAMLINE_FIELD_HH

#include "G4MagneticField.hh"

// Field of the sweeping magnet. It points along x and is only there inside
// the bore. Along the magnet it falls linearly from the peak value at the
// center to half of it at the two ends.

class BeamlineField : public G4MagneticField {
public:
    BeamlineField(G4double zCenter, G4double halfLength,
                  G4double boreRadius, G4double peakField);
    ~BeamlineField() override = default;

    void GetFieldValue(const G4double point[4], G4double* bField) const override;

private:
    G4double fZCenter;
    G4double fHalfLength;
    G4double fBoreRadius;
    G4double fPeakField;
    G4double fEdgeField;
};

#endif
