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

// W-Ta-Re-Cr HEA nötron zırhlama + PKA dağılımı
// Kullanım:
//   ./omur_notron                                    → Qt görselleştirme
//   ./omur_notron <nevents> [E_keV] [t_cm] [comp]   → batch
// comp: 0=1-1, 1=1-2, 2=1-3, 3=1-4, 4=1-5, 5=1-6, 6=1-7
// Varsayılan: 4500 keV (Am/Be), 2 cm slab, bileşim 1-1

int main(int argc, char** argv) {

    double energyKeV   = 4500.0;
    double thicknessCm = 2.0;
    int    compIdx     = 0;

    // Batch argümanlarını başta oku — run manager doğru compIdx ile kurulsun
    if (argc >= 3) energyKeV    = std::atof(argv[2]);
    if (argc >= 4) thicknessCm  = std::atof(argv[3]);
    if (argc >= 5) compIdx      = std::atoi(argv[4]);

    auto* rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
    rm->SetUserInitialization(new DetectorConstruction(thicknessCm, compIdx));
    rm->SetUserInitialization(new FTFP_BERT_HP());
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
        UI->ApplyCommand("/run/beamOn " + std::to_string(nEvents));
    }

    delete rm;
    return 0;
}
