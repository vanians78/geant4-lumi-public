//
// ********************************************************************
// * Custom Magnetic Field with Radial Decay                          *
// * For SpinQuest/E1039 Polarized Target Superconducting Magnet     *
// ********************************************************************
//
/// \file CustomMagneticField.cc
/// \brief Implementation of the CustomMagneticField class

#include "CustomMagneticField.hh"
#include "G4SystemOfUnits.hh"
#include <cmath>

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

CustomMagneticField::CustomMagneticField(G4double fieldStrength,
                                         G4double uniformRadius,
                                         G4double decayLength)
    : G4MagneticField(),
      fFieldStrength(fieldStrength),
      fUniformRadius(uniformRadius),
      fDecayLength(decayLength),
      fFieldDirection(0., 1., 0.)  // Default: +Y direction (vertical, upward)
{
    // Normalize field direction
    fFieldDirection = fFieldDirection.unit();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

CustomMagneticField::~CustomMagneticField()
{
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void CustomMagneticField::GetFieldValue(const G4double Point[4], G4double *Bfield) const
{
    // Point[0], Point[1], Point[2] are x, y, z coordinates
    // Point[3] is time (not used for static field)

    // Target cup centered at origin (0, 0, 0)
    G4double x = Point[0];
    G4double y = Point[1];
    G4double z = Point[2];

    // Target cup dimensions (from tab.Tmag analysis):
    // X: ±1.0 cm, Y: ±1.4 cm, Z: ±4.0 cm
    const G4double targetHalfX = 1.0 * cm;
    const G4double targetHalfY = 1.4 * cm;
    const G4double targetHalfZ = 4.0 * cm;

    // Check if point is inside target cup (box-shaped region)
    G4bool insideTargetCup = (std::abs(x) <= targetHalfX) &&
                              (std::abs(y) <= targetHalfY) &&
                              (std::abs(z) <= targetHalfZ);

    if (insideTargetCup) {
        // Inside target cup: constant 5T field in +Y direction
        Bfield[0] = 0.0;                    // Bx = 0
        Bfield[1] = fFieldStrength;         // By = 5T (vertical, upward)
        Bfield[2] = 0.0;                    // Bz = 0
    } else {
        // Outside target cup: zero field (for now)
        // TODO: Add fringe field from field map later
        Bfield[0] = 0.0;
        Bfield[1] = 0.0;
        Bfield[2] = 0.0;
    }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
