#include "DetectorConstruction.hh"
#include "BoreField.hh"

#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4FieldManager.hh"
#include "G4ChordFinder.hh"
#include "G4TransportationManager.hh"
#include "G4VisAttributes.hh"
#include "G4Colour.hh"

#include <algorithm>

DetectorConstruction::DetectorConstruction(
    const G4String& targetMaterial,
    G4double targetLength,
    G4double detDistance,
    G4double transverseOffset,
    G4double bFieldTesla,
    G4double decayPipeLength)
    : fTargetMaterial(targetMaterial),
      fTargetLength(targetLength),
      fDetDistance(detDistance),
      fTransverseOffset(transverseOffset),
      fBFieldTesla(bFieldTesla),
      fDecayPipeLength(decayPipeLength)
{}

G4VPhysicalVolume* DetectorConstruction::Construct()
{
    G4NistManager* nist = G4NistManager::Instance();

    // ---- Materials ----
    G4Material* vacuum       = nist->FindOrBuildMaterial("G4_Galactic");
    G4Material* scintillator = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");

    G4Material* targetMat = nullptr;
    if (fTargetMaterial == "Be") {
        targetMat = nist->FindOrBuildMaterial("G4_Be");
    } else if (fTargetMaterial == "C") {
        targetMat = nist->FindOrBuildMaterial("G4_C");
    } else {
        G4ExceptionDescription msg;
        msg << "Unknown target material: " << fTargetMaterial << ". Use 'Be' or 'C'.";
        G4Exception("DetectorConstruction::Construct", "BeamLine001",
                     FatalException, msg);
    }

    // ---- Geometry parameters ----
    G4double beamRadius       = 0.1 * cm;   // 1 mm pencil beam
    G4double magnetLength     = 10.0 * cm;
    G4double magnetBoreR      = 0.5 * 2.54 * cm;  // 1 inch diameter bore = 0.5 inch radius
    G4double magnetOuterR     = 6.0 * 2.54 * cm;  // 12 inch diameter = 6 inch radius

    // Detector: 24 cm (x) x 8 cm (y) x 48 cm (z), face 24x8 toward beam
    G4double detHalfX = 12.0 * cm;
    G4double detHalfY =  4.0 * cm;
    G4double detHalfZ = 24.0 * cm;

    // Neutrino scorer: thin vacuum disk at end of decay pipe
    G4double nuScorerR        = 50.0 * m;   // 50 m radius (large to capture wide neutrino beam)
    G4double nuScorerHalfZ    = 0.5 * cm;   // 1 cm thick

    // ---- Z layout (beam travels +z) ----
    G4double targetCenterZ  = fTargetLength / 2.0;
    G4double magnetStartZ   = fTargetLength;
    G4double magnetCenterZ  = fTargetLength + magnetLength / 2.0;
    G4double magnetExitZ    = fTargetLength + magnetLength;
    G4double detCenterZ     = magnetExitZ + fDetDistance + detHalfZ;

    // Decay pipe: vacuum drift space from magnet exit (world volume is vacuum)
    // Neutrino scorer at the far end
    G4double nuScorerCenterZ = magnetExitZ + fDecayPipeLength;

    // ---- World ----
    G4double worldHalfX = std::max({std::abs(fTransverseOffset) + detHalfX + 1.0*m,
                                    magnetOuterR + 1.0*m,
                                    nuScorerR + 1.0*m});
    G4double worldHalfY = std::max({detHalfY + 1.0*m, magnetOuterR + 1.0*m,
                                    nuScorerR + 1.0*m});
    G4double worldHalfZ = std::max(detCenterZ + detHalfZ,
                                   nuScorerCenterZ + nuScorerHalfZ) + 1.0*m;

    auto* worldSolid   = new G4Box("World", worldHalfX, worldHalfY, worldHalfZ);
    auto* worldLogical = new G4LogicalVolume(worldSolid, vacuum, "World");
    auto* worldPhys    = new G4PVPlacement(
        nullptr, G4ThreeVector(), worldLogical, "World", nullptr, false, 0);

    // ---- Target: cylinder along z ----
    auto* targetSolid   = new G4Tubs("Target", 0, beamRadius,
                                      fTargetLength / 2.0, 0, 360*deg);
    auto* targetLogical = new G4LogicalVolume(targetSolid, targetMat, "Target");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, targetCenterZ),
                      targetLogical, "Target", worldLogical, false, 0);

    // ---- Magnet body: plastic annulus with bore hole (bore = vacuum = World) ----
    // 12-inch OD cylinder of plastic scintillator with 1-inch bore for B-field.
    auto* magnetSolid   = new G4Tubs("Magnet", magnetBoreR, magnetOuterR,
                                      magnetLength / 2.0, 0, 360*deg);
    auto* magnetLogical = new G4LogicalVolume(magnetSolid, scintillator, "Magnet");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, magnetCenterZ),
                      magnetLogical, "Magnet", worldLogical, false, 0);

    // ---- Magnetic field: global field map, non-zero only inside bore ----
    if (std::abs(fBFieldTesla) > 1e-6) {
        auto* boreField = new BoreField(
            fBFieldTesla * CLHEP::tesla,
            magnetStartZ, magnetExitZ, magnetBoreR);
        auto* globalFieldMgr =
            G4TransportationManager::GetTransportationManager()->GetFieldManager();
        globalFieldMgr->SetDetectorField(boreField);
        globalFieldMgr->CreateChordFinder(boreField);
    }

    // ---- Detector: plastic scintillator block ----
    auto* detSolid   = new G4Box("Detector", detHalfX, detHalfY, detHalfZ);
    auto* detLogical = new G4LogicalVolume(detSolid, scintillator, "Detector");
    new G4PVPlacement(nullptr,
                      G4ThreeVector(fTransverseOffset, 0, detCenterZ),
                      detLogical, "Detector", worldLogical, false, 0);

    // ---- Neutrino scorer: thin vacuum disk at end of decay pipe ----
    auto* nuScorerSolid   = new G4Tubs("NeutrinoScorer", 0, nuScorerR,
                                         nuScorerHalfZ, 0, 360*deg);
    auto* nuScorerLogical = new G4LogicalVolume(nuScorerSolid, vacuum, "NeutrinoScorer");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, nuScorerCenterZ),
                      nuScorerLogical, "NeutrinoScorer", worldLogical, false, 0);

    // ---- Visualization ----
    worldLogical->SetVisAttributes(G4VisAttributes::GetInvisible());

    auto* targetVis = new G4VisAttributes(G4Colour(0.0, 0.8, 0.0));
    targetVis->SetForceSolid(true);
    targetLogical->SetVisAttributes(targetVis);

    auto* magnetVis = new G4VisAttributes(G4Colour(0.6, 0.6, 0.6, 0.4));
    magnetVis->SetForceSolid(true);
    magnetLogical->SetVisAttributes(magnetVis);

    auto* detVis = new G4VisAttributes(G4Colour(1.0, 0.2, 0.2, 0.5));
    detVis->SetForceSolid(true);
    detLogical->SetVisAttributes(detVis);

    auto* nuVis = new G4VisAttributes(G4Colour(0.2, 0.2, 1.0, 0.3));
    nuVis->SetForceSolid(true);
    nuScorerLogical->SetVisAttributes(nuVis);

    // ---- Summary ----
    G4cout << "\n=== Beamline Geometry ===" << G4endl;
    G4cout << "Target      : " << fTargetMaterial
           << ", r=" << beamRadius/cm << " cm, L=" << fTargetLength/cm << " cm"
           << ", center z=" << targetCenterZ/cm << " cm" << G4endl;
    G4cout << "Magnet body : Plastic scint., bore r=" << magnetBoreR/cm
           << " cm (1 in), outer r=" << magnetOuterR/cm
           << " cm (6 in), L=" << magnetLength/cm << " cm" << G4endl;
    G4cout << "  B-field   : " << fBFieldTesla << " T in +y (bore only, bends +q to -x, -q to +x)" << G4endl;
    G4cout << "  z range   : " << magnetStartZ/cm << " - " << magnetExitZ/cm << " cm" << G4endl;
    G4cout << "Decay pipe  : " << fDecayPipeLength/m << " m vacuum (world volume)" << G4endl;
    G4cout << "Nu scorer   : r=" << nuScorerR/m << " m, z="
           << nuScorerCenterZ/m << " m" << G4endl;
    G4cout << "Detector    : Plastic scint. "
           << 2*detHalfX/cm << "x" << 2*detHalfY/cm << "x" << 2*detHalfZ/cm
           << " cm^3" << G4endl;
    G4cout << "  Center    : x=" << fTransverseOffset/m << " m, z="
           << detCenterZ/cm << " cm" << G4endl;
    G4cout << "  Front face: z=" << (detCenterZ - detHalfZ)/cm << " cm ("
           << fDetDistance/m << " m from magnet exit)" << G4endl;
    G4cout << "========================\n" << G4endl;

    return worldPhys;
}
