#include "DataManager.hh"

DataManager* DataManager::fInstance = nullptr;

DataManager* DataManager::Instance()
{
    if (!fInstance) {
        fInstance = new DataManager();
    }
    return fInstance;
}

// ---- Detector file ----

void DataManager::OpenDetectorFile(const G4String& filename)
{
    fDetFile.open(filename);
    if (!fDetFile.is_open()) {
        G4ExceptionDescription msg;
        msg << "Cannot open detector file: " << filename;
        G4Exception("DataManager::OpenDetectorFile", "IO001", FatalException, msg);
    }
    fDetFile << "event,pdg,name,KE_MeV,x_mm,y_mm,z_mm,px,py,pz\n";
}

void DataManager::CloseDetectorFile()
{
    if (fDetFile.is_open()) fDetFile.close();
}

void DataManager::AddDetectorHit(G4int eventID, G4int pdg, const G4String& name,
                                  G4double KE_MeV,
                                  G4double x_mm, G4double y_mm, G4double z_mm,
                                  G4double px, G4double py, G4double pz)
{
    std::lock_guard<std::mutex> lock(fMutex);
    fDetFile << eventID << "," << pdg << "," << name << ","
             << KE_MeV << ","
             << x_mm << "," << y_mm << "," << z_mm << ","
             << px << "," << py << "," << pz << "\n";
}

// ---- Target-exit file ----

void DataManager::OpenTargetFile(const G4String& filename)
{
    fTgtFile.open(filename);
    if (!fTgtFile.is_open()) {
        G4ExceptionDescription msg;
        msg << "Cannot open target file: " << filename;
        G4Exception("DataManager::OpenTargetFile", "IO002", FatalException, msg);
    }
    fTgtFile << "event,pdg,name,KE_MeV,x_mm,y_mm,z_mm,px,py,pz\n";
}

void DataManager::CloseTargetFile()
{
    if (fTgtFile.is_open()) fTgtFile.close();
}

void DataManager::AddTargetHit(G4int eventID, G4int pdg, const G4String& name,
                                G4double KE_MeV,
                                G4double x_mm, G4double y_mm, G4double z_mm,
                                G4double px, G4double py, G4double pz)
{
    std::lock_guard<std::mutex> lock(fMutex);
    fTgtFile << eventID << "," << pdg << "," << name << ","
             << KE_MeV << ","
             << x_mm << "," << y_mm << "," << z_mm << ","
             << px << "," << py << "," << pz << "\n";
}

// ---- Neutrino file ----

void DataManager::OpenNeutrinoFile(const G4String& filename)
{
    fNuFile.open(filename);
    if (!fNuFile.is_open()) {
        G4ExceptionDescription msg;
        msg << "Cannot open neutrino file: " << filename;
        G4Exception("DataManager::OpenNeutrinoFile", "IO003", FatalException, msg);
    }
    fNuFile << "event,pdg,name,KE_MeV,x_mm,y_mm,z_mm,px,py,pz,decay_z_mm,theta_mrad\n";
}

void DataManager::CloseNeutrinoFile()
{
    if (fNuFile.is_open()) fNuFile.close();
}

void DataManager::AddNeutrinoHit(G4int eventID, G4int pdg, const G4String& name,
                                  G4double KE_MeV,
                                  G4double x_mm, G4double y_mm, G4double z_mm,
                                  G4double px, G4double py, G4double pz,
                                  G4double decayZ_mm, G4double theta_mrad)
{
    std::lock_guard<std::mutex> lock(fMutex);
    fNuFile << eventID << "," << pdg << "," << name << ","
            << KE_MeV << ","
            << x_mm << "," << y_mm << "," << z_mm << ","
            << px << "," << py << "," << pz << ","
            << decayZ_mm << "," << theta_mrad << "\n";
}
