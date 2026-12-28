#pragma once
#include "G4VUserDetectorConstruction.hh"

class DetectorConstruction : public G4VUserDetectorConstruction {
public:
    explicit DetectorConstruction(double thicknessCm = 2.0);
    G4VPhysicalVolume* Construct() override;

    static double SLAB_THICKNESS;
    static double SLAB_Z0;
    static double sDensity;
};
