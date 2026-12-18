#pragma once
// TrackerDetectorConstruction.h
// Bridges the GeoModel tree into Geant4 via GeoModel2G4, and attaches the
// magnetic field region.

#include "G4VUserDetectorConstruction.hh"

#include <string>

class TrackerDetectorConstruction : public G4VUserDetectorConstruction {
public:
    /// @param fieldMapFile    optional path to a 3-D field-map file. Empty
    ///                        string uses the uniform -0.15 T fallback.
    /// @param frameMaterial   material name for the view frames. Supported
    ///                        values: Aluminum / Aluminium / Al / Mylar / Air.
    ///                        Default: Aluminum.
    /// @param decayVolume     medium of the 6x6x60 m decay vessel upstream of
    ///                        station 0: air (default: no vessel, all air),
    ///                        helium (SHiP) or vacuum.
    TrackerDetectorConstruction(std::string fieldMapFile = "",
                                std::string frameMaterial = "Aluminum",
                                std::string decayVolume = "air");

    G4VPhysicalVolume* Construct() override;
    void ConstructSDandField() override;

private:
    std::string m_fieldMapFile;
    std::string m_frameMaterial;
    std::string m_decayVolume;
};
