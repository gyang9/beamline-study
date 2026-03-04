#include "BoreField.hh"
#include <cmath>

BoreField::BoreField(G4double By, G4double zStart, G4double zEnd, G4double boreRadius)
    : fBy(By), fZStart(zStart), fZEnd(zEnd), fBoreR2(boreRadius * boreRadius)
{}

void BoreField::GetFieldValue(const G4double point[4], G4double* Bfield) const
{
    G4double x = point[0];
    G4double y = point[1];
    G4double z = point[2];
    G4double r2 = x * x + y * y;

    if (z >= fZStart && z <= fZEnd && r2 <= fBoreR2) {
        Bfield[0] = 0.;
        Bfield[1] = fBy;
        Bfield[2] = 0.;
    } else {
        Bfield[0] = 0.;
        Bfield[1] = 0.;
        Bfield[2] = 0.;
    }
}
