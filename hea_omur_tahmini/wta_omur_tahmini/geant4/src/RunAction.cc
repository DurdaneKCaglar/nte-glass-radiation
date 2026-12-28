#include "RunAction.hh"
#include "DetectorConstruction.hh"
#include "G4Run.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>

double gEdepTotal           = 0.0;
long   gPKAhist[N_EL][N_BIN] = {};
long   gPKAtotal[N_EL]      = {};

static const char*  EL_NAME[N_EL]    = {"Fe","Ni","Co","Cr","Cu"};
static const int    EL_Z[N_EL]       = {26, 28, 27, 24, 29};
static const char*  BIN_LABEL[N_BIN] = {
    "<1eV","1-10eV","10-100eV","100eV-1keV",
    "1-10keV","10-100keV",">100keV"
};

void RunAction::BeginOfRunAction(const G4Run*) {
    gEdepTotal = 0.0;
    for (int i = 0; i < N_EL; i++) {
        gPKAtotal[i] = 0;
        for (int j = 0; j < N_BIN; j++) gPKAhist[i][j] = 0;
    }
}

void RunAction::EndOfRunAction(const G4Run* run) {
    int N = run->GetNumberOfEvent();
    if (N == 0) return;

    const double R_cm = 8.0;
    double vol_cm3  = M_PI * R_cm * R_cm * DetectorConstruction::SLAB_THICKNESS;
    double mass_g   = vol_cm3 * DetectorConstruction::sDensity;
    double mass_kg  = mass_g * 1e-3;

    double edep_J         = gEdepTotal * 1.602e-19;
    double dose_Gy_total  = edep_J / mass_kg;
    double dose_Gy_per_n  = dose_Gy_total / N;

    // Am/Be: 3.7e4 n/s (tipik 1 MBq eşdeğeri Am-241/Be kaynağı)
    double ambe_flux_per_s = 3.7e4;
    double area_cm2        = M_PI * 8.0 * 8.0;
    // Kaynak 30 cm uzakta → fluence = aktivite / (4π r²)
    double fluence_per_s   = ambe_flux_per_s / (4 * M_PI * 30.0*30.0) * area_cm2;

    std::cout << "\n========= HEA ÖMÜR TAHMİNİ — Nötron (Am/Be 4.5 MeV) =========\n";
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "Olaylar             : " << N << "\n";
    std::cout << "Toplam E_dep        : " << gEdepTotal/1e6 << " MeV\n";
    std::cout << "E_dep / nötron      : " << gEdepTotal/N   << " eV/nötron\n";
    std::cout << "Kütle               : " << mass_g << " g\n";
    std::cout << std::scientific << std::setprecision(4);
    std::cout << "Doz (tüm olaylar)   : " << dose_Gy_total  << " Gy\n";
    std::cout << "Doz / nötron        : " << dose_Gy_per_n  << " Gy/nötron\n";
    std::cout << "Doz hızı (Am/Be)    : " << dose_Gy_per_n * fluence_per_s * 3600 << " Gy/saat\n";

    long pka_total_all = 0;
    for (int i = 0; i < N_EL; i++) pka_total_all += gPKAtotal[i];
    std::cout << std::fixed << std::setprecision(0);
    std::cout << "\nToplam PKA olayı    : " << pka_total_all << "\n";
    std::cout << "\nPKA DAĞILIMI (element × enerji bölmesi):\n";
    std::cout << std::setw(4) << "El" << std::setw(8) << "Toplam";
    for (int j = 0; j < N_BIN; j++)
        std::cout << std::setw(13) << BIN_LABEL[j];
    std::cout << "\n";
    for (int i = 0; i < N_EL; i++) {
        std::cout << std::setw(4) << EL_NAME[i] << std::setw(8) << gPKAtotal[i];
        for (int j = 0; j < N_BIN; j++)
            std::cout << std::setw(13) << gPKAhist[i][j];
        std::cout << "\n";
    }
    std::cout << "=============================================================\n\n";

    std::ofstream fd("results/notron_doz_sonuc.csv");
    fd << "particle,n_events,edep_total_eV,edep_per_neutron_eV,"
          "dose_Gy_total,dose_Gy_per_neutron,slab_mass_g,slab_thickness_cm\n";
    fd << "neutron," << N << "," << gEdepTotal << "," << gEdepTotal/N << ","
       << dose_Gy_total << "," << dose_Gy_per_n << ","
       << mass_g << "," << DetectorConstruction::SLAB_THICKNESS << "\n";

    std::ofstream fp("results/notron_pka_histogram.csv");
    fp << "element,Z,total";
    for (int j = 0; j < N_BIN; j++) fp << "," << BIN_LABEL[j];
    fp << "\n";
    for (int i = 0; i < N_EL; i++) {
        fp << EL_NAME[i] << "," << EL_Z[i] << "," << gPKAtotal[i];
        for (int j = 0; j < N_BIN; j++) fp << "," << gPKAhist[i][j];
        fp << "\n";
    }
}
