// ============================================================
// Beamline Study: Beam on Be/C target with magnetic separator
// ============================================================
// Usage: beamline_sim <energy_GeV> <material:Be|C> <target_length_cm>
//          <det_distance_m> <bfield_T> [n_events] [particle] [decay_pipe_m]
//          [scan_first_m] [scan_last_m] [scan_step_m] [--vis]
//
// Batch mode : scans transverse offsets (default -10..+10 m, step 2)
//              also records target-exit and neutrino data (first run only)
// --vis mode : interactive event display at offset = 0 m
// ============================================================

#include "DetectorConstruction.hh"
#include "ActionInitialization.hh"
#include "DataManager.hh"

#include "G4RunManagerFactory.hh"
#include "G4UImanager.hh"
#include "G4UIExecutive.hh"
#include "G4VisExecutive.hh"
#include "FTFP_BERT.hh"
#include "G4SystemOfUnits.hh"

#include <iostream>
#include <string>
#include <sstream>
#include <vector>

void PrintUsage() {
    G4cerr << "\nUsage: beamline_sim <energy_GeV> <material:Be|C> <target_length_cm>"
           << "\n         <det_distance_m> <bfield_T> [n_events] [particle] [decay_pipe_m]"
           << "\n         [scan_first_m] [scan_last_m] [scan_step_m] [--vis]"
           << "\n"
           << "\n  energy_GeV       : beam kinetic energy in GeV"
           << "\n  material         : target material, 'Be' or 'C'"
           << "\n  target_length_cm : target length in cm"
           << "\n  det_distance_m   : distance from magnet exit to detector (m)"
           << "\n  bfield_T         : magnetic field strength in Tesla"
           << "\n  n_events         : number of events per offset (default: 10000)"
           << "\n  particle         : Geant4 particle name (default: proton)"
           << "\n                     e.g. proton, pi+, pi-, kaon+, e-, mu-, neutron"
           << "\n  decay_pipe_m     : decay pipe length in meters (default: 100)"
           << "\n  scan_first_m     : first transverse offset in m (default: -10)"
           << "\n  scan_last_m      : last transverse offset in m (default: 10)"
           << "\n  scan_step_m      : step size in m (default: 2)"
           << "\n  --vis            : interactive event display (offset = 0)"
           << "\n"
           << "\nBatch mode scans transverse offsets from scan_first to scan_last."
           << "\nUse '0 0 1' for a single run at offset = 0 (no scan)."
           << "\nAlso records target-exit particles and neutrino flux (first run)."
           << G4endl;
}

int main(int argc, char** argv) {
    // --- Separate flags from positional args ---
    bool useVis = false;
    std::vector<std::string> args;
    for (int i = 1; i < argc; i++) {
        std::string a(argv[i]);
        if (a == "--vis" || a == "-v") {
            useVis = true;
        } else {
            args.push_back(a);
        }
    }

    if (args.size() < 5) {
        PrintUsage();
        return 1;
    }

    // --- Parse positional arguments ---
    G4double energyGeV      = std::stod(args[0]);
    G4String material        = args[1];
    G4double targetLengthCm = std::stod(args[2]);
    G4double detDistanceM   = std::stod(args[3]);
    G4double bFieldT        = std::stod(args[4]);
    G4int    nEvents        = (args.size() > 5) ? std::stoi(args[5]) : 10000;
    G4String particleName   = (args.size() > 6) ? args[6] : "proton";
    G4double decayPipeM     = (args.size() > 7) ? std::stod(args[7]) : 100.0;
    G4double scanFirstM     = (args.size() > 8) ? std::stod(args[8]) : -10.0;
    G4double scanLastM      = (args.size() > 9) ? std::stod(args[9]) :  10.0;
    G4double scanStepM      = (args.size() > 10) ? std::stod(args[10]) : 2.0;

    // Build offset list from scan parameters
    std::vector<double> offsets;
    if (scanStepM <= 0) scanStepM = 1.0;
    for (double x = scanFirstM; x <= scanLastM + scanStepM * 0.01; x += scanStepM) {
        offsets.push_back(x);
    }
    if (offsets.empty()) offsets.push_back(0.0);

    G4cout << "\n========================================" << G4endl;
    G4cout << " Beamline Study Simulation" << G4endl;
    G4cout << "========================================" << G4endl;
    G4cout << " Beam particle  : " << particleName << G4endl;
    G4cout << " Beam energy    : " << energyGeV << " GeV" << G4endl;
    G4cout << " Target         : " << material << ", " << targetLengthCm << " cm" << G4endl;
    G4cout << " B field        : " << bFieldT << " T" << G4endl;
    G4cout << " Det distance   : " << detDistanceM << " m" << G4endl;
    G4cout << " Decay pipe     : " << decayPipeM << " m" << G4endl;
    if (useVis) {
        G4cout << " Mode           : INTERACTIVE VIS" << G4endl;
    } else {
        G4cout << " Mode           : BATCH (" << offsets.size() << " offsets, "
               << scanFirstM << ".." << scanLastM << " m, step " << scanStepM << ")" << G4endl;
        G4cout << " Events/offset  : " << nEvents << G4endl;
    }
    G4cout << "========================================\n" << G4endl;

    // --- Run manager (serial) ---
    auto runManager = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);

    auto* detCon = new DetectorConstruction(
        material, targetLengthCm * cm, detDistanceM * m, 0.0, bFieldT,
        decayPipeM * m);
    runManager->SetUserInitialization(detCon);
    runManager->SetUserInitialization(new FTFP_BERT);
    runManager->SetUserInitialization(new ActionInitialization(energyGeV * GeV, particleName));
    runManager->Initialize();

    auto* dm = DataManager::Instance();

    if (useVis) {
        // --- Interactive event display (offset = 0) ---
        auto visManager = new G4VisExecutive();
        visManager->Initialize();

        int uiArgc = 1;
        char progName[] = "beamline_sim";
        char* uiArgv[] = { progName, nullptr };
        auto ui = new G4UIExecutive(uiArgc, uiArgv);

        auto UImanager = G4UImanager::GetUIpointer();
        UImanager->ApplyCommand("/control/execute vis.mac");

        G4int visEvents = (nEvents > 0) ? nEvents : 1;
        G4cout << "\n--- Firing " << visEvents
               << " events (all accumulated in viewer) ---\n" << G4endl;
        UImanager->ApplyCommand("/run/beamOn " + std::to_string(visEvents));

        ui->SessionStart();
        delete ui;
        delete visManager;

    } else {
        // --- Batch mode: scan transverse offsets ---

        // Target-exit filename (recorded during first offset run only)
        std::ostringstream tgtOss;
        tgtOss << "beamline_E" << args[0] << "GeV_" << args[1]
               << "_L" << args[2] << "cm_target.csv";
        G4String targetFile = tgtOss.str();

        // Neutrino filename (recorded during first offset run only)
        std::ostringstream nuOss;
        nuOss << "beamline_E" << args[0] << "GeV_" << args[1]
              << "_L" << args[2] << "cm_neutrinos.csv";
        G4String neutrinoFile = nuOss.str();

        for (size_t i = 0; i < offsets.size(); i++) {
            double offM = offsets[i];
            G4cout << "\n>>> Scan " << (i+1) << "/" << offsets.size()
                   << " : transverse offset = " << offM << " m <<<\n" << G4endl;

            detCon->SetTransverseOffset(offM * m);
            runManager->ReinitializeGeometry(true);

            // Format offset for filename: use integer if whole number
            std::ostringstream offStr;
            if (offM == (int)offM) {
                offStr << (int)offM;
            } else {
                offStr << offM;
            }

            // Detector output file
            std::ostringstream oss;
            oss << "beamline_E" << args[0] << "GeV_" << args[1]
                << "_L" << args[2] << "cm_B" << args[4]
                << "T_D" << args[3] << "m_X" << offStr.str() << "m.csv";
            G4String detOutFile = oss.str();

            dm->OpenDetectorFile(detOutFile);

            // Record target-exit and neutrino data only during the first offset run
            if (i == 0) {
                dm->OpenTargetFile(targetFile);
                dm->OpenNeutrinoFile(neutrinoFile);
            }

            runManager->BeamOn(nEvents);

            dm->CloseDetectorFile();
            if (i == 0) {
                dm->CloseTargetFile();
                dm->CloseNeutrinoFile();
                G4cout << "  -> " << targetFile << "  (target exit)" << G4endl;
                G4cout << "  -> " << neutrinoFile << "  (neutrinos)" << G4endl;
            }

            G4cout << "  -> " << detOutFile << G4endl;
        }

        G4cout << "\n========================================" << G4endl;
        G4cout << " All " << offsets.size() << " offset runs complete." << G4endl;
        G4cout << " To plot:  python3 plot_results.py "
               << args[0] << " " << args[1] << " " << args[2]
               << " " << args[4] << " " << args[3] << G4endl;
        G4cout << "========================================\n" << G4endl;
    }

    delete runManager;
    return 0;
}
