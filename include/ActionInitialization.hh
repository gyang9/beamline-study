#ifndef ACTIONINITIALIZATION_HH
#define ACTIONINITIALIZATION_HH

#include "G4VUserActionInitialization.hh"
#include "globals.hh"

class ActionInitialization : public G4VUserActionInitialization {
public:
    ActionInitialization(G4double beamEnergy, const G4String& particleName = "proton");
    ~ActionInitialization() override = default;

    void Build() const override;

private:
    G4double fBeamEnergy;
    G4String fParticleName;
};

#endif
