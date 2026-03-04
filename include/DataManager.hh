#ifndef DATAMANAGER_HH
#define DATAMANAGER_HH

#include "globals.hh"
#include <fstream>
#include <mutex>

/// Singleton managing two CSV output streams:
///   - Detector hits  (particles entering the scintillator)
///   - Target exits   (particles leaving the target)
class DataManager {
public:
    static DataManager* Instance();

    // Detector-hit file (one per offset scan)
    void OpenDetectorFile(const G4String& filename);
    void CloseDetectorFile();
    void AddDetectorHit(G4int eventID, G4int pdg, const G4String& name,
                        G4double KE_MeV,
                        G4double x_mm, G4double y_mm, G4double z_mm,
                        G4double px, G4double py, G4double pz);

    // Target-exit file (recorded once, first run only)
    void OpenTargetFile(const G4String& filename);
    void CloseTargetFile();
    bool IsTargetFileOpen() const { return fTgtFile.is_open(); }
    void AddTargetHit(G4int eventID, G4int pdg, const G4String& name,
                      G4double KE_MeV,
                      G4double x_mm, G4double y_mm, G4double z_mm,
                      G4double px, G4double py, G4double pz);

    // Neutrino file (recorded once, first run only)
    void OpenNeutrinoFile(const G4String& filename);
    void CloseNeutrinoFile();
    bool IsNeutrinoFileOpen() const { return fNuFile.is_open(); }
    void AddNeutrinoHit(G4int eventID, G4int pdg, const G4String& name,
                        G4double KE_MeV,
                        G4double x_mm, G4double y_mm, G4double z_mm,
                        G4double px, G4double py, G4double pz,
                        G4double decayZ_mm, G4double theta_mrad);

private:
    DataManager() = default;
    ~DataManager() = default;

    static DataManager* fInstance;
    std::ofstream fDetFile;
    std::ofstream fTgtFile;
    std::ofstream fNuFile;
    std::mutex    fMutex;
};

#endif
