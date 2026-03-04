#include "PrimaryGeneratorAction.hh"

#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"

PrimaryGeneratorAction::PrimaryGeneratorAction(G4double energy,
                                               const G4String& particleName)
    : fBeamEnergy(energy)
{
    fParticleGun = new G4ParticleGun(1);

    G4ParticleDefinition* particle =
        G4ParticleTable::GetParticleTable()->FindParticle(particleName);
    if (!particle) {
        G4ExceptionDescription msg;
        msg << "Unknown particle: " << particleName;
        G4Exception("PrimaryGeneratorAction", "Beam001", FatalException, msg);
    }
    fParticleGun->SetParticleDefinition(particle);
    fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));
    fParticleGun->SetParticleEnergy(fBeamEnergy);
}

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
    delete fParticleGun;
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
    // Pencil beam: uniform disk, radius = 0.1 cm
    G4double beamRadius = 0.1 * cm;
    G4double r   = beamRadius * std::sqrt(G4UniformRand());
    G4double phi = CLHEP::twopi * G4UniformRand();
    G4double x0  = r * std::cos(phi);
    G4double y0  = r * std::sin(phi);

    // Start 5 cm upstream of target (target begins at z=0)
    fParticleGun->SetParticlePosition(G4ThreeVector(x0, y0, -5.0*cm));
    fParticleGun->GeneratePrimaryVertex(event);
}
