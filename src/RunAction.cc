#include "RunAction.hh"
#include "G4Run.hh"

void RunAction::BeginOfRunAction(const G4Run* run)
{
    G4cout << "### Run " << run->GetRunID() << " start." << G4endl;
}

void RunAction::EndOfRunAction(const G4Run* run)
{
    G4int nEvents = run->GetNumberOfEvent();
    G4cout << "### Run " << run->GetRunID() << " end. "
           << nEvents << " events processed." << G4endl;
}
