#include "PrimaryGeneratorAction.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"

PrimaryGeneratorAction::PrimaryGeneratorAction(double energyKeV) {
    fParticleGun = new G4ParticleGun(1);
    G4ParticleTable* pt = G4ParticleTable::GetParticleTable();
    fParticleGun->SetParticleDefinition(pt->FindParticle("neutron"));
    fParticleGun->SetParticlePosition(G4ThreeVector(0, 0, -8.0*cm));
    fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0, 0, 1));
    fParticleGun->SetParticleEnergy(energyKeV*keV);
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() { delete fParticleGun; }

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
    fParticleGun->GeneratePrimaryVertex(event);
}
