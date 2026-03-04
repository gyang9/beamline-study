#ifndef BOREFIELD_HH
#define BOREFIELD_HH

#include "G4MagneticField.hh"
#include "globals.hh"

/// Uniform dipole field confined to a cylindrical bore region.
/// Returns B = (0, By, 0) inside the bore, zero everywhere else.
class BoreField : public G4MagneticField {
public:
    BoreField(G4double By, G4double zStart, G4double zEnd, G4double boreRadius);
    ~BoreField() override = default;

    void GetFieldValue(const G4double point[4], G4double* Bfield) const override;

private:
    G4double fBy;
    G4double fZStart;
    G4double fZEnd;
    G4double fBoreR2;  // bore radius squared
};

#endif
