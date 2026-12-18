//
// ********************************************************************
// * Custom Magnetic Field with Radial Decay                          *
// * For SpinQuest/E1039 Polarized Target Superconducting Magnet     *
// ********************************************************************
//
/// \file CustomMagneticField.hh
/// \brief Definition of the CustomMagneticField class

#ifndef CustomMagneticField_h
#define CustomMagneticField_h 1

#include "G4MagneticField.hh"
#include "G4ThreeVector.hh"
#include "G4SystemOfUnits.hh"
#include "globals.hh"

class CustomMagneticField : public G4MagneticField
{
public:
    // Constructor
    // Parameters:
    //   fieldStrength: Field strength at center (default 5.0 Tesla)
    //   uniformRadius: Radius of uniform field region (default 5.0 cm)
    //   decayLength: Characteristic decay length (default 10.0 cm)
    CustomMagneticField(G4double fieldStrength = 5.0*tesla,
                        G4double uniformRadius = 5.0*cm,
                        G4double decayLength = 10.0*cm);

    virtual ~CustomMagneticField();

    // Get field value at a given point
    // Point[0,1,2] are x,y,z coordinates
    // Point[3] is time
    // Bfield[0,1,2] will be set to Bx, By, Bz
    virtual void GetFieldValue(const G4double Point[4], G4double *Bfield) const;

    // Set field parameters
    void SetFieldStrength(G4double val) { fFieldStrength = val; }
    void SetUniformRadius(G4double val) { fUniformRadius = val; }
    void SetDecayLength(G4double val) { fDecayLength = val; }
    void SetFieldDirection(G4ThreeVector dir) { fFieldDirection = dir.unit(); }

    // Get field parameters
    G4double GetFieldStrength() const { return fFieldStrength; }
    G4double GetUniformRadius() const { return fUniformRadius; }
    G4double GetDecayLength() const { return fDecayLength; }
    G4ThreeVector GetFieldDirection() const { return fFieldDirection; }

private:
    G4double fFieldStrength;      // Field strength at center (Tesla)
    G4double fUniformRadius;      // Radius of uniform field region (cm)
    G4double fDecayLength;        // Characteristic exponential decay length (cm)
    G4ThreeVector fFieldDirection; // Field direction (unit vector, default +Y)
};

#endif
