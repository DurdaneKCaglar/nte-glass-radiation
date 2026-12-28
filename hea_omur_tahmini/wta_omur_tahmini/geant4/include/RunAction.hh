#pragma once
#include "G4UserRunAction.hh"

#define N_EL  5
#define N_BIN 7

extern double gEdepTotal;
extern long   gPKAhist[N_EL][N_BIN];
extern long   gPKAtotal[N_EL];

class RunAction : public G4UserRunAction {
public:
    void BeginOfRunAction(const G4Run*) override;
    void EndOfRunAction(const G4Run*)   override;
};
