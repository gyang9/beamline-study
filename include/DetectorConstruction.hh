#ifndef DETECTORCONSTRUCTION_HH
#define DETECTORCONSTRUCTION_HH

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

class DetectorConstruction : public G4VUserDetectorConstruction {
public:
    DetectorConstruction(const G4String& targetMaterial,
                         G4double targetLength,
                         G4double detDistance,
                         G4double transverseOffset,
                         G4double bFieldTesla,
                         G4double decayPipeLength);
    ~DetectorConstruction() override = default;

    G4VPhysicalVolume* Construct() override;

    /// Change the transverse offset between runs (call ReinitializeGeometry after).
    void SetTransverseOffset(G4double offset) { fTransverseOffset = offset; }

private:
    G4String fTargetMaterial;
    G4double fTargetLength;
    G4double fDetDistance;
    G4double fTransverseOffset;
    G4double fBFieldTesla;
    G4double fDecayPipeLength;
};

#endif
