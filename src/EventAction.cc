#include "EventAction.hh"

#include "G4Event.hh"
#include "G4RunManager.hh"
#include "G4Run.hh"

#include <iostream>
#include <iomanip>

void EventAction::BeginOfEventAction(const G4Event* event)
{
    G4int evtID = event->GetEventID();
    G4int total = G4RunManager::GetRunManager()
                      ->GetCurrentRun()->GetNumberOfEventToBeProcessed();
    if (total <= 0) return;

    // Update every 2% or at least every 100 events
    G4int step = std::max(total / 50, 1);
    if (evtID % step != 0 && evtID != total - 1) return;

    G4int pct = static_cast<G4int>(100.0 * (evtID + 1) / total);
    G4int barLen = 40;
    G4int filled = barLen * (evtID + 1) / total;

    std::cerr << "\r  [";
    for (G4int i = 0; i < barLen; i++)
        std::cerr << (i < filled ? '#' : '.');
    std::cerr << "] " << std::setw(3) << pct << "%  ("
              << (evtID + 1) << "/" << total << ")" << std::flush;

    if (evtID == total - 1)
        std::cerr << std::endl;
}
