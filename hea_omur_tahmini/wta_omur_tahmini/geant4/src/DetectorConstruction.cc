#include "DetectorConstruction.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Element.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4VisAttributes.hh"

double DetectorConstruction::SLAB_THICKNESS = 2.0;
double DetectorConstruction::SLAB_Z0        = -1.0;
double DetectorConstruction::sDensity       = 8.30;

DetectorConstruction::DetectorConstruction(double thicknessCm) {
    SLAB_THICKNESS = thicknessCm;
    SLAB_Z0        = -thicknessCm / 2.0;
}

G4VPhysicalVolume* DetectorConstruction::Construct() {
    G4NistManager* nist = G4NistManager::Instance();
    G4Material* air = nist->FindOrBuildMaterial("G4_AIR");

    // Saf FeNiCoCrCu HEA — eşit molar, ağırlık kesirleri
    // Fe:0.194, Ni:0.201, Co:0.204, Cr:0.180, Cu:0.221, rho=8.30 g/cm3
    const double aFe=55.845, aNi=58.693, aCo=58.933, aCr=51.996, aCu=63.546;
    struct El {
        static G4Element* get(const char* n, const char* s, int Z, double A) {
            static std::map<std::string,G4Element*> c;
            if (!c.count(s)) c[s] = new G4Element(n,s,Z,A*g/mole);
            return c[s];
        }
    };
    G4Material* hea = new G4Material("HEA", sDensity*g/cm3, 5);
    hea->AddElement(El::get("Iron",    "Fe",26,aFe), 0.1940);
    hea->AddElement(El::get("Nickel",  "Ni",28,aNi), 0.2010);
    hea->AddElement(El::get("Cobalt",  "Co",27,aCo), 0.2040);
    hea->AddElement(El::get("Chromium","Cr",24,aCr), 0.1800);
    hea->AddElement(El::get("Copper",  "Cu",29,aCu), 0.2210);

    // Dünya
    G4Box* worldBox = new G4Box("World", 15*cm, 15*cm, 15*cm);
    G4LogicalVolume* worldLV = new G4LogicalVolume(worldBox, air, "World");
    worldLV->SetVisAttributes(G4VisAttributes::GetInvisible());
    G4VPhysicalVolume* worldPV = new G4PVPlacement(nullptr,{},worldLV,"World",nullptr,false,0);

    // HEA dilimi
    double half   = SLAB_THICKNESS / 2.0;
    double center = SLAB_Z0 + half;
    G4Tubs* slab = new G4Tubs("HEA", 0, 8*cm, half*cm, 0, 360*deg);
    G4LogicalVolume* slabLV = new G4LogicalVolume(slab, hea, "HEA");
    G4VisAttributes* heaVis = new G4VisAttributes(G4Colour(0.2, 0.6, 1.0, 0.35));
    heaVis->SetForceSolid(true);
    slabLV->SetVisAttributes(heaVis);
    new G4PVPlacement(nullptr, G4ThreeVector(0,0,center*cm), slabLV, "HEA", worldLV, false, 0);

    return worldPV;
}
