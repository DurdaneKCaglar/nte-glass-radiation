#include "SteppingAction.hh"
#include "RunAction.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4LogicalVolume.hh"
#include "G4SystemOfUnits.hh"
#include "G4ParticleDefinition.hh"

static int elementIndex(int Z) {
    // Fe=0, Ni=1, Co=2, Cr=3, Cu=4  — HEA elementleri
    switch (Z) {
        case 26: return 0;  // Fe
        case 28: return 1;  // Ni
        case 27: return 2;  // Co
        case 24: return 3;  // Cr
        case 29: return 4;  // Cu
        default: return -1;
    }
}

static int energyBin(double eV) {
    // 7 logaritmik bölme: <1, 1-10, 10-100, 100-1k, 1k-10k, 10k-100k, >100k eV
    if      (eV < 1.0)     return 0;
    else if (eV < 10.0)    return 1;
    else if (eV < 100.0)   return 2;
    else if (eV < 1000.0)  return 3;
    else if (eV < 1.0e4)   return 4;
    else if (eV < 1.0e5)   return 5;
    else                   return 6;
}

void SteppingAction::UserSteppingAction(const G4Step* step) {
    // Mevcut adım HEA hacminde mi?
    G4LogicalVolume* lv = step->GetPreStepPoint()
                              ->GetTouchableHandle()->GetVolume()->GetLogicalVolume();
    if (!lv || lv->GetName() != "HEA") return;

    // 1. Toplam enerji birikimi (eV)
    gEdepTotal += step->GetTotalEnergyDeposit() / eV;

    // 2. Nükleer geri tepme (PKA) tespiti
    // HEA içinde oluşan ikincil nükleer parçacıkları kayıt altına al
    const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
    if (!secs) return;

    for (const G4Track* sec : *secs) {
        G4ParticleDefinition* pd = sec->GetDefinition();
        int Z = pd->GetAtomicNumber();
        int A = pd->GetAtomicMass();
        if (A < 1 || Z < 1) continue;

        int idx = elementIndex(Z);
        if (idx < 0) continue;  // HEA elementi değil

        double ekin_eV = sec->GetKineticEnergy() / eV;
        if (ekin_eV < 0.1) continue;  // 0.1 eV altı yoksay

        ++gPKAhist[idx][energyBin(ekin_eV)];
        ++gPKAtotal[idx];
    }
}
