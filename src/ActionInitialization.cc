#include "ActionInitialization.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "EventAction.hh"
#include "SteppingAction.hh"

ActionInitialization::ActionInitialization(G4double beamEnergy,
                                           const G4String& particleName)
    : fBeamEnergy(beamEnergy), fParticleName(particleName)
{}

void ActionInitialization::Build() const
{
    SetUserAction(new PrimaryGeneratorAction(fBeamEnergy, fParticleName));
    SetUserAction(new RunAction());
    SetUserAction(new EventAction());
    SetUserAction(new SteppingAction());
}
