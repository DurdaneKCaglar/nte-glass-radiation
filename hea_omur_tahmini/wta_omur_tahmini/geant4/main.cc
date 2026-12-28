#include <cstdlib>
#include <iostream>
#include "G4RunManagerFactory.hh"
#include "G4UImanager.hh"
#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"
#include "FTFP_BERT_HP.hh"
#include "DetectorConstruction.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "SteppingAction.hh"

// Am/Be nötron kaynağı simülasyonu
// Kullanım:
//   ./omur_notron                          → Qt görselleştirme (200 nötron)
//   ./omur_notron <nevents> [E_keV] [t_cm] → batch koşum
// Varsayılan: 4500 keV (4.5 MeV Am/Be ortalama enerjisi), 2 cm slab

int main(int argc, char** argv) {

    double energyKeV   = 4500.0;   // Am/Be ortalama nötron enerjisi
    double thicknessCm = 2.0;

    auto* rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
    rm->SetUserInitialization(new DetectorConstruction(thicknessCm));
    rm->SetUserInitialization(new FTFP_BERT_HP());   // HP: yüksek hassasiyetli nötron
    rm->SetUserAction(new PrimaryGeneratorAction(energyKeV));
    rm->SetUserAction(new RunAction());
    rm->SetUserAction(new SteppingAction());
    rm->Initialize();

    G4UImanager* UI = G4UImanager::GetUIpointer();

    if (argc < 2) {
        G4UIExecutive* uiExec = new G4UIExecutive(argc, argv, "Qt");
        G4VisExecutive* visManager = new G4VisExecutive("Quiet");
        visManager->Initialize();

        UI->ApplyCommand("/vis/open OGL 900x700-0+0");
        UI->ApplyCommand("/vis/drawVolume");
        UI->ApplyCommand("/vis/viewer/set/viewpointThetaPhi 70 20");
        UI->ApplyCommand("/vis/viewer/zoom 1.4");
        UI->ApplyCommand("/vis/scene/add/trajectories smooth");
        UI->ApplyCommand("/vis/scene/endOfEventAction accumulate 100");
        UI->ApplyCommand("/vis/viewer/set/style wireframe");
        UI->ApplyCommand("/tracking/storeTrajectory 1");
        UI->ApplyCommand("/vis/viewer/set/background 0.1 0.1 0.2 1");
        UI->ApplyCommand("/vis/modeling/trajectories/create/drawByParticleID");
        UI->ApplyCommand("/vis/modeling/trajectories/drawByParticleID-0/set neutron cyan");
        UI->ApplyCommand("/vis/modeling/trajectories/drawByParticleID-0/set proton green");
        UI->ApplyCommand("/vis/modeling/trajectories/drawByParticleID-0/set gamma yellow");
        UI->ApplyCommand("/run/beamOn 200");

        uiExec->SessionStart();
        delete uiExec;
        delete visManager;
    } else {
        int nEvents = std::atoi(argv[1]);
        if (argc >= 3) energyKeV    = std::atof(argv[2]);
        if (argc >= 4) thicknessCm  = std::atof(argv[3]);
        UI->ApplyCommand("/run/beamOn " + std::to_string(nEvents));
    }

    delete rm;
    return 0;
}
