#ifndef DETECTOR_CONSTRUCTION_HH
#define DETECTOR_CONSTRUCTION_HH

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

class G4LogicalVolume;
class G4Material;
class G4VPhysicalVolume;

class DetectorConstruction : public G4VUserDetectorConstruction {
public:
    DetectorConstruction() = default;
    ~DetectorConstruction() override = default;
    G4VPhysicalVolume* Construct() override;

private:
    // the three nested volumes of a detector
    struct DetectorBox {
        G4LogicalVolume* envelope;
        G4LogicalVolume* container;
        G4LogicalVolume* inner;
        G4VPhysicalVolume* innerPhys;
    };

    void DefineMaterials();
    void ConstructMagnetAndTarget(G4LogicalVolume* world);
    void ConstructPaddle1(G4LogicalVolume* world);
    void ConstructLiquid(G4LogicalVolume* world);

    DetectorBox PlaceDetectorBox(G4LogicalVolume* world, const G4String& prefix,
                                 G4Material* wall, G4Material* filling,
                                 G4double zCenter);
    G4LogicalVolume* MakeFiber(const G4String& name, G4double halfLength);
    void PlaceFibers(const DetectorBox& box, const G4String& prefix,
                     G4bool readoutY, G4bool inAirHoles);

    G4Material* fAir = nullptr;
    G4Material* fBeryllium = nullptr;
    G4Material* fIron = nullptr;
    G4Material* fPolycarbonate = nullptr;
    G4Material* fAcrylic = nullptr;
    G4Material* fPolystyrene = nullptr;
    G4Material* fLiquidScint = nullptr;
    G4Material* fY11 = nullptr;
    G4Material* fPMMA = nullptr;
    G4Material* fFluorPolymer = nullptr;
    G4Material* fSilicon = nullptr;
};

#endif
