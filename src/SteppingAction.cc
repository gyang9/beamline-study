#include "SteppingAction.hh"
#include "DataManager.hh"

#include "G4Step.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4StepPoint.hh"
#include "G4RunManager.hh"
#include "G4Event.hh"
#include "G4SystemOfUnits.hh"

void SteppingAction::UserSteppingAction(const G4Step* step)
{
    auto* dm = DataManager::Instance();
    G4int eventID = G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();

    G4StepPoint* prePoint  = step->GetPreStepPoint();
    G4StepPoint* postPoint = step->GetPostStepPoint();

    G4VPhysicalVolume* preVol = prePoint->GetTouchableHandle()->GetVolume();
    if (!preVol) return;

    const G4Track* track = step->GetTrack();

    // ---- 1) Record particles ENTERING the Detector ----
    if (preVol->GetName() == "Detector" &&
        prePoint->GetStepStatus() == fGeomBoundary)
    {
        dm->AddDetectorHit(
            eventID,
            track->GetDefinition()->GetPDGEncoding(),
            track->GetDefinition()->GetParticleName(),
            prePoint->GetKineticEnergy() / MeV,
            prePoint->GetPosition().x() / mm,
            prePoint->GetPosition().y() / mm,
            prePoint->GetPosition().z() / mm,
            prePoint->GetMomentumDirection().x(),
            prePoint->GetMomentumDirection().y(),
            prePoint->GetMomentumDirection().z());
    }

    // ---- 2) Record particles EXITING the Target ----
    if (dm->IsTargetFileOpen() &&
        preVol->GetName() == "Target" &&
        postPoint->GetStepStatus() == fGeomBoundary)
    {
        dm->AddTargetHit(
            eventID,
            track->GetDefinition()->GetPDGEncoding(),
            track->GetDefinition()->GetParticleName(),
            postPoint->GetKineticEnergy() / MeV,
            postPoint->GetPosition().x() / mm,
            postPoint->GetPosition().y() / mm,
            postPoint->GetPosition().z() / mm,
            postPoint->GetMomentumDirection().x(),
            postPoint->GetMomentumDirection().y(),
            postPoint->GetMomentumDirection().z());
    }

    // ---- 3) Record NEUTRINOS at creation (first step) ----
    // Score every neutrino on its first step, using the decay vertex
    // as position. This captures 100% of neutrino production.
    if (dm->IsNeutrinoFileOpen() &&
        track->GetCurrentStepNumber() == 1)
    {
        G4int pdg = track->GetDefinition()->GetPDGEncoding();
        G4int absPdg = std::abs(pdg);
        if (absPdg == 12 || absPdg == 14 || absPdg == 16) {
            G4ThreeVector vtx = track->GetVertexPosition();
            G4ThreeVector dir = track->GetVertexMomentumDirection();
            G4double pz_clamp = std::max(-1.0, std::min(1.0, dir.z()));
            G4double theta_mrad = std::acos(pz_clamp) * 1000.0;
            dm->AddNeutrinoHit(
                eventID,
                pdg,
                track->GetDefinition()->GetParticleName(),
                track->GetVertexKineticEnergy() / MeV,
                vtx.x() / mm,
                vtx.y() / mm,
                vtx.z() / mm,
                dir.x(),
                dir.y(),
                dir.z(),
                vtx.z() / mm,
                theta_mrad);
        }
    }
}
