// StrawTrackerBuilder.cpp
// ─────────────────────────────────────────────────────────────────────────────
// Full GeoModel geometry description of the straw tracker.
//
// Coordinate convention (GeoModel / Geant4 units are mm):
//   X  — along the straw axis (horizontal, 4 m)
//   Y  — vertical, along the straw pitch direction (unrotated)
//   Z  — beam direction
//
// Hierarchy
// ─────────
//   World  (air box)
//    └── Station_i  (air box, i = 0..3)
//         └── Layer_j  (air box, rotated by stereo angle, j = 0..3)
//              ├── StrawFrame_j   (hollow rectangle, material = Aluminum by
//              │                   default; GeoShapeSubtraction = outer − hole)
//              ├── SubLayer_0     (air slab with N straws, at z = -kStrawRadius)
//              └── SubLayer_1     (air slab, staggered, at z = +kStrawRadius)
//
// Stereo angles (rotation of the layer volume around Z):
//   j=0:  +2.3°   j=1: -2.3°   j=2: +2.3°   j=3: -2.3°
//
// The second sub-layer (k=1) is staggered:
//   - shifted by one straw radius in Z  (+kStrawRadius)
//   - shifted by half a pitch in Y      (+kStrawRadius)
//
// Frame (FairShip-style, one per view):
//   - outer half-sizes: aperture + kFrameWidth* material bar
//   - inner aperture:   slightly larger than the straw pattern so the sub-layer
//                       envelope fits cleanly inside with no geometry overlap
//   - built as (outer_box − inner_box) via GeoShapeSubtraction
//   - placed at z = 0 inside the layer envelope, so it rotates with the view
// ─────────────────────────────────────────────────────────────────────────────

#include "StrawTrackerBuilder.h"
#include "MaterialManager.h"

// GeoModel kernel headers
#include "GeoModelKernel/GeoBox.h"
#include "GeoModelKernel/GeoTube.h"
#include "GeoModelKernel/GeoShapeSubtraction.h"
#include "GeoModelKernel/GeoLogVol.h"
#include "GeoModelKernel/GeoPhysVol.h"
#include "GeoModelKernel/GeoFullPhysVol.h"
#include "GeoModelKernel/GeoTransform.h"
#include "GeoModelKernel/GeoNameTag.h"
#include "GeoModelKernel/GeoIdentifierTag.h"
#include "GeoModelKernel/Units.h"
#include "GeoModelKernel/GeoDefinitions.h"
#include "GeoModelKernel/GeoXF.h"
#include "GeoModelDBManager/GMDBManager.h"
#include "GeoModelWrite/WriteGeoModel.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <string>
#include <iostream>

#include <TFile.h>
#include <TTree.h>

namespace GU = GeoModelKernelUnits;

// ── Geometry constants that are reused across builders ───────────────────────
namespace {
    // Aperture clearance beyond the nominal active area. Needs to be a bit
    // larger than the nominal straw pattern so the staggered sub-layer (which
    // pushes an extra kStrawRadius in Y) and the straw outer radius fit inside.
    constexpr double kApClearX = 5.0;   // mm
    constexpr double kApClearY = 15.0;  // mm

    // Small clearance between layer envelope and frame outer, and between the
    // sub-layer envelope and the frame aperture (to keep Geant4 happy).
    constexpr double kEnvClearance = 5.0; // mm

    // ── Derived half-sizes (pure mm, multiply by GU::mm at use site) ─────────
    // Frame aperture (inner hole).
    inline constexpr double apHalfX_mm() {
        return StrawTrackerBuilder::kStationX / 2.0 + kApClearX;   // 2005
    }
    inline constexpr double apHalfY_mm() {
        return StrawTrackerBuilder::kStationY / 2.0 + kApClearY;   // 3015
    }
    // Frame outer.
    inline constexpr double frHalfX_mm() {
        return apHalfX_mm() + StrawTrackerBuilder::kFrameWidthX;   // 2105
    }
    inline constexpr double frHalfY_mm() {
        return apHalfY_mm() + StrawTrackerBuilder::kFrameWidthY;   // 3115
    }
    // Layer envelope.
    inline constexpr double layHalfX_mm() {
        return frHalfX_mm() + kEnvClearance;                       // 2110
    }
    inline constexpr double layHalfY_mm() {
        return frHalfY_mm() + kEnvClearance;                       // 3120
    }
    inline constexpr double layHalfZ_mm() {
        return StrawTrackerBuilder::kFrameHalfZ + kEnvClearance;   // 27
    }
}

// ── Helper: sign of stereo angle for a given layer index ─────────────────────
static double stereoSign(int layerID) {
    // Alternating: layer 0,2 → +1;  layer 1,3 → -1
    return (layerID % 2 == 0) ? +1.0 : -1.0;
}

// =============================================================================
// buildWorld
// =============================================================================
GeoPhysVol* StrawTrackerBuilder::buildWorld() {
    auto& Mm = MaterialManager::instance();

    // World (12 x 12 m, SHiP z 0..120 m) contains a single SPECTROMETER volume,
    // which in turn contains BOTH the four straw stations AND the whole field
    // map. The field is attached to the spectrometer volume, and the map's own
    // bounds return B = 0 outside itself -- so inside this volume the field IS
    // the map, and zero elsewhere.
    //
    // Sizing the spectrometer to the map (+-5000 mm in x,y; 20 m in z) means a
    // station moved outside the mapped region fails LOUDLY in Geant4, instead
    // of silently reconstructing at the wrong momentum (an undersized 3.5 m
    // field box against a 15 m map previously cost a 50% momentum bias).
    const double worldX = kWorldHalfX * GU::mm;   // half-lengths for GeoBox
    const double worldY = kWorldHalfY * GU::mm;
    const double worldZ = kWorldHalfZ * GU::mm;

    auto* worldBox  = new GeoBox(worldX, worldY, worldZ);
    auto* worldLog  = new GeoLogVol("World", worldBox, Mm.Air());
    auto* worldPhys = new GeoPhysVol(worldLog);

    // ---- Spectrometer volume: holds the stations AND the field map ----------
    auto* specBox  = new GeoBox(kSpecHalfX * GU::mm,
                                kSpecHalfY * GU::mm,
                                kSpecHalfZ * GU::mm);
    auto* specLog  = new GeoLogVol("Spectrometer", specBox, Mm.Air());
    auto* specPhys = new GeoPhysVol(specLog);

    // world-frame z of the spectrometer centre (= the magnet)
    const double specZWorld = (kSpecZ - kWorldZOrigin) * GU::mm;
    worldPhys->add(new GeoNameTag("Spectrometer"));
    worldPhys->add(new GeoIdentifierTag(0));
    worldPhys->add(new GeoTransform(GeoTrf::TranslateZ3D(specZWorld)));
    worldPhys->add(specPhys);

    for (int iStation = 0; iStation < kNStations; ++iStation) {
        GeoPhysVol* stationPhys = buildStation(iStation);

        // Stations are now daughters of the SPECTROMETER, so their placement is
        // relative to its centre (the magnet), not to the world centre.
        const double zPos = (kStationZ[iStation] - kSpecZ) * GU::mm;

        auto* nameTag = new GeoNameTag("Station_" + std::to_string(iStation));
        auto* idTag   = new GeoIdentifierTag(iStation);
        auto* xf      = new GeoTransform(GeoTrf::TranslateZ3D(zPos));

        specPhys->add(nameTag);
        specPhys->add(idTag);
        specPhys->add(xf);
        specPhys->add(stationPhys);
    }

    // ---- Decay vessel (helium / vacuum), upstream of station 0 -------------
    // SHiP-frame extent: [front of station 0 - gap - 60 m, front - gap]. The
    // spectrometer volume (which carries the field) starts at kSpecZ -
    // kSpecHalfZ, inside that range, so the vessel is built in two pieces that
    // abut there: one in the world, one inside the spectrometer (so any fringe
    // field there still acts on it).
    {
        std::string key = m_decayVolMaterial;
        std::transform(key.begin(), key.end(), key.begin(),
                       [](unsigned char c){ return std::tolower(c); });
        GeoMaterial* dvMat = Mm.decayVolumeMaterialByName(m_decayVolMaterial);  // throws on a bad name
        if (key == "air") {
            s_builtDecayVol = "air (no vessel)";
            std::cout << "[StrawTrackerBuilder] decay volume: air (no vessel; whole world air)\n";
        } else {
            const double zHi   = kStationZ[0] - stationHalfZ_mm() - kDecayVolGap;   // SHiP mm
            const double zLo   = zHi - kDecayVolLength;
            const double zSpec = kSpecZ - kSpecHalfZ;                               // spectrometer front
            auto place = [&](GeoPhysVol* mother, double motherZ, double z1, double z2,
                             const std::string& name) {
                if (z2 <= z1) return;
                auto* box  = new GeoBox(kDecayVolHalfX * GU::mm, kDecayVolHalfY * GU::mm,
                                        0.5 * (z2 - z1) * GU::mm);
                auto* log  = new GeoLogVol(name, box, dvMat);
                auto* phys = new GeoPhysVol(log);
                mother->add(new GeoNameTag(name));
                mother->add(new GeoTransform(GeoTrf::TranslateZ3D((0.5 * (z1 + z2) - motherZ) * GU::mm)));
                mother->add(phys);
            };
            // 0.1 mm clear of the spectrometer face on each side: no shared surfaces
            place(worldPhys, kWorldZOrigin, zLo, std::min(zHi, zSpec - 0.1), "DecayVolume");
            place(specPhys,  kSpecZ,        std::max(zLo, zSpec + 0.1), zHi, "DecayVolumeInSpectrometer");
            char buf[200];
            snprintf(buf, sizeof buf, "%s, %.0f x %.0f x %.0f m, SHiP z %.1f-%.1f mm",
                     key.c_str(), 2e-3 * kDecayVolHalfX, 2e-3 * kDecayVolHalfY,
                     1e-3 * kDecayVolLength, zLo, zHi);
            s_builtDecayVol = buf;
            std::cout << "[StrawTrackerBuilder] decay volume: " << s_builtDecayVol << "\n";
        }
    }

    return worldPhys;
}

void StrawTrackerBuilder::writeDB(GeoPhysVol* world, const std::string& filename) {
    // Remove any stale DB from a previous run so GMDBManager starts with a
    // clean schema. Without this, SQLite prints "table already exists" and
    // "UNIQUE constraint failed" errors on every run. `std::remove` silently
    // succeeds if the file is missing, so this is always safe.
    std::remove(filename.c_str());

    GMDBManager db(filename);
    GeoModelIO::WriteGeoModel writer(db);
    world->exec(&writer);
    writer.saveToDB();
    std::cout << "[StrawTrackerBuilder] Geometry written to " << filename << "\n";
}

double StrawTrackerBuilder::stationHalfZ_mm() {
    const double layerGap   = 5.0;
    const double layerPitch = 2.0 * layHalfZ_mm() + layerGap;
    const double stackHalfZ = 0.5 * (kNLayers - 1) * layerPitch + layHalfZ_mm();
    return stackHalfZ + 10.0;
}

// =============================================================================
// buildStation
// =============================================================================
GeoPhysVol* StrawTrackerBuilder::buildStation(int stationID) {
    auto& Mm = MaterialManager::instance();

    // Layer envelope after stereo rotation expands in XY. Compute the
    // bounding box of the rotated rectangle with the worst-case angle.
    const double angleRad = kStereoAngle * M_PI / 180.0;
    const double cosA = std::cos(angleRad);
    const double sinA = std::sin(angleRad);
    const double rotHalfX = layHalfX_mm() * cosA + layHalfY_mm() * sinA;
    const double rotHalfY = layHalfY_mm() * cosA + layHalfX_mm() * sinA;

    const double stHalfX = (rotHalfX + 30.0) * GU::mm;
    const double stHalfY = (rotHalfY + 30.0) * GU::mm;

    // Z stack: 4 layers spaced by layerPitch, centred on the station centre.
    const double layerGap   = 5.0;
    const double layerPitch = 2.0 * layHalfZ_mm() + layerGap;
    const double stHalfZ    = stationHalfZ_mm() * GU::mm;

    auto* stationBox  = new GeoBox(stHalfX, stHalfY, stHalfZ);
    auto* stationLog  = new GeoLogVol("Station", stationBox, Mm.Air());
    auto* stationPhys = new GeoPhysVol(stationLog);

    for (int iLayer = 0; iLayer < kNLayers; ++iLayer) {
        const double signedAngle = stereoSign(iLayer) * kStereoAngle;
        GeoPhysVol* layerPhys = buildLayer(iLayer, signedAngle);

        // Z position of this layer inside the station.
        const double zLay = -0.5 * (kNLayers - 1) * layerPitch + iLayer * layerPitch;
        const double signedAngleRad = signedAngle * M_PI / 180.0;
        GeoTrf::Transform3D xfLayer =
            GeoTrf::TranslateZ3D(zLay * GU::mm) * GeoTrf::RotateZ3D(signedAngleRad);

        auto* nameTag = new GeoNameTag("Layer_" + std::to_string(iLayer));
        auto* idTag   = new GeoIdentifierTag(iLayer);
        auto* xf      = new GeoTransform(xfLayer);

        stationPhys->add(nameTag);
        stationPhys->add(idTag);
        stationPhys->add(xf);
        stationPhys->add(layerPhys);
    }

    return stationPhys;
}

// =============================================================================
// buildLayer  (= one "view" in FairShip terminology)
// =============================================================================
GeoPhysVol* StrawTrackerBuilder::buildLayer(int layerID, double /*stereoAngleDeg*/) {
    // Layer envelope holds a material frame plus 2 sub-layers of straws.
    // The stereo rotation is applied by the parent station when this volume
    // is placed.

    auto& Mm = MaterialManager::instance();

    const double layHalfX = layHalfX_mm() * GU::mm;
    const double layHalfY = layHalfY_mm() * GU::mm;
    const double layHalfZ = layHalfZ_mm() * GU::mm;

    auto* layerBox  = new GeoBox(layHalfX, layHalfY, layHalfZ);
    auto* layerLog  = new GeoLogVol("StrawLayer", layerBox, Mm.Air());
    auto* layerPhys = new GeoPhysVol(layerLog);

    // ── Material frame (FairShip-style, one per view) ────────────────────
    {
        GeoPhysVol* framePhys = buildFrame(layerID);
        auto* nameTag = new GeoNameTag("StrawFrame_" + std::to_string(layerID));
        auto* idTag   = new GeoIdentifierTag(100 + layerID);
        auto* xf      = new GeoTransform(GeoTrf::Transform3D::Identity());
        layerPhys->add(nameTag);
        layerPhys->add(idTag);
        layerPhys->add(xf);
        layerPhys->add(framePhys);
    }

    // ── Two sub-layers of straws ─────────────────────────────────────────
    // Centres are at z = ±(kStrawRadius + 0.05) mm in the layer frame. The
    // extra 0.05 mm separation — on top of the 0.5 mm z-margin inside the
    // sub-layer envelope — is what keeps the two sub-layer envelopes from
    // overlapping each other at z = 0 (they used to overlap by 1 mm in air,
    // which CheckOverlaps flags once pSurfChk is enabled).
    const double dz0 = -(kStrawRadius + 0.55) * GU::mm;  // -10.55 mm
    const double dz1 = +(kStrawRadius + 0.55) * GU::mm;  // +10.55 mm

    {
        GeoPhysVol* sl0 = buildSubLayer(false);
        auto* nameTag = new GeoNameTag("SubLayer_0");
        auto* idTag   = new GeoIdentifierTag(0);
        auto* xf      = new GeoTransform(GeoTrf::TranslateZ3D(dz0));
        layerPhys->add(nameTag);
        layerPhys->add(idTag);
        layerPhys->add(xf);
        layerPhys->add(sl0);
    }

    {
        GeoPhysVol* sl1 = buildSubLayer(true);
        auto* nameTag = new GeoNameTag("SubLayer_1");
        auto* idTag   = new GeoIdentifierTag(1);
        // Only a Z offset here — the half-pitch Y stagger is applied INSIDE
        // buildSubLayer via the `shifted` flag, so both sub-layer envelopes
        // share the same symmetric XY footprint and fit cleanly in the frame.
        auto* xf = new GeoTransform(GeoTrf::TranslateZ3D(dz1));
        layerPhys->add(nameTag);
        layerPhys->add(idTag);
        layerPhys->add(xf);
        layerPhys->add(sl1);
    }

    return layerPhys;
}

// =============================================================================
// buildFrame  (FairShip-style material frame around the view)
// =============================================================================
GeoPhysVol* StrawTrackerBuilder::buildFrame(int layerID) {
    static int frameUID = 0;
    auto& Mm = MaterialManager::instance();

    // Inner hole dimensions: slightly larger than the active straw pattern so
    // the sub-layer envelopes fit inside with clearance and no overlap.
    const double apHalfX = apHalfX_mm() * GU::mm;
    const double apHalfY = apHalfY_mm() * GU::mm;

    // Outer dimensions: aperture + frame bar width.
    const double frHalfX = frHalfX_mm() * GU::mm;
    const double frHalfY = frHalfY_mm() * GU::mm;
    const double frHalfZ = kFrameHalfZ  * GU::mm;

    // Build outer box and (slightly thicker) inner box to punch through cleanly.
    auto* outerBox = new GeoBox(frHalfX, frHalfY, frHalfZ);
    auto* innerBox = new GeoBox(apHalfX, apHalfY, frHalfZ + 1.0 * GU::mm);

    // Subtract: outer − inner = hollow rectangular frame.
    auto* frameShape = new GeoShapeSubtraction(outerBox, innerBox);

    auto* frameMat = Mm.frameMaterialByName(m_frameMaterialName);
    // Globally-unique log-volume name so visualisation can target each frame.
    const std::string logName = "StrawFrameLV_" + std::to_string(frameUID++)
                              + "_layer" + std::to_string(layerID);
    auto* frameLog  = new GeoLogVol(logName, frameShape, frameMat);
    auto* framePhys = new GeoPhysVol(frameLog);

    return framePhys;
}

// =============================================================================
// buildSubLayer
// =============================================================================
GeoPhysVol* StrawTrackerBuilder::buildSubLayer(bool shifted) {
    // A sub-layer is a thin air slab containing kNStraws straws.
    // Both variants (nominal + shifted) have the same symmetric XY footprint
    // so they fit cleanly inside the frame aperture. The half-pitch Y stagger
    // between the two is applied *here* (via the `shifted` flag) rather than
    // as a translation in buildLayer, which would push one envelope into the
    // frame material on the +Y side and cause a sibling-volume overlap.

    static int strawUID = 0;
    auto& Mm = MaterialManager::instance();

    const double pitch = 2.0 * kStrawRadius;  // 20 mm
    // Half-pitch stagger applied per-straw in the shifted sub-layer.
    const double yStagger = shifted ? kStrawRadius : 0.0;   // +10 mm if shifted

    // Sub-layer envelope: symmetric, large enough to contain the staggered
    // straw pattern (which reaches y = ±3000 + kStrawRadius after the
    // stagger), and small enough to fit inside the frame aperture with a
    // kFrameClearance-mm gap on each side.
    const double slHalfX = (apHalfX_mm() - kFrameClearance) * GU::mm;
    const double slHalfY = (apHalfY_mm() - kFrameClearance) * GU::mm;
    const double slHalfZ = (kStrawRadius + 0.5)             * GU::mm;

    const std::string name = shifted ? "SubLayer_shifted" : "SubLayer_nominal";
    auto* slBox  = new GeoBox(slHalfX, slHalfY, slHalfZ);
    auto* slLog  = new GeoLogVol(name, slBox, Mm.Air());
    auto* slPhys = new GeoPhysVol(slLog);

    const double yStart = -(kNStraws - 1) * 0.5 * pitch;

    for (int iStraw = 0; iStraw < kNStraws; ++iStraw) {
        // Nominal sub-layer: straw centers at y = -2990, -2970, ..., +2990
        // Shifted sub-layer: straw centers at y = -2980, -2960, ..., +3000
        const double yStraw = (yStart + iStraw * pitch + yStagger) * GU::mm;

        auto* nameTag = new GeoNameTag("Straw_" + std::to_string(iStraw));
        auto* idTag   = new GeoIdentifierTag(iStraw);
        auto* xf = new GeoTransform(
            GeoTrf::TranslateY3D(yStraw) * GeoTrf::RotateY3D(M_PI / 2.0)
        );

        slPhys->add(nameTag);
        slPhys->add(idTag);
        slPhys->add(xf);
        slPhys->add(buildStraw(strawUID++));
    }

    return slPhys;
}

// =============================================================================
// buildStraw
// =============================================================================
GeoPhysVol* StrawTrackerBuilder::buildStraw(int uid) {
    // A straw is built as a SOLID cylinder (the "wall" LV) filled with Mylar,
    // with a gas daughter that occupies the interior:
    //
    //   Outer tube (wall):  rMin = 0, rMax = kStrawRadius,  Mylar
    //   Inner tube (gas):   rMin = 0, rMax = rGas,          ArCO2
    //
    // Geant4 uses the gas's material inside the gas, and the wall's material
    // everywhere else in the wall, so the physics is identical to the "wall
    // is a hollow shell" model — but now the gas is properly contained
    // inside the wall's shape (no mother-daughter overlap, which Geant4's
    // overlap checker catches on every single straw if the wall is hollow).
    //
    // GeoTube axis is along local Z; the parent sub-layer rotates this to X.

    auto& Mm = MaterialManager::instance();

    const double rGas  = (kStrawRadius - kWallThick) * GU::mm;
    const double rWall = kStrawRadius                 * GU::mm;
    const double half  = (kStrawLength / 2.0)         * GU::mm;

    auto* wallTube = new GeoTube(0.0, rWall, half);
    auto* wallLog  = new GeoLogVol("StrawWall_" + std::to_string(uid), wallTube, Mm.Mylar());
    auto* wallPhys = new GeoPhysVol(wallLog);

    auto* gasTube = new GeoTube(0.0, rGas, half);
    auto* gasLog  = new GeoLogVol("StrawGas_" + std::to_string(uid), gasTube, Mm.ArCO2());
    auto* gasPhys = new GeoPhysVol(gasLog);

    wallPhys->add(new GeoNameTag("StrawGas"));
    wallPhys->add(gasPhys);

    return wallPhys;
}

// =============================================================================
// dumpStrawTable
// One row per wire, in the WORLD frame (SHiP - kWorldZOrigin), matching the
// frame the hits are recorded in. The reco reads this into ShipStrawGeometry to
// build one ACTS StrawSurface per wire. Mirrors buildStation/buildLayer/
// buildSubLayer and reuses the same constants, so it cannot drift out of sync.
// =============================================================================
void StrawTrackerBuilder::dumpStrawTable(const std::string& outFile,
                                         double worldZOriginMM) {
  const double layerGap   = 5.0;                              // mm (buildStation)
  const double layerPitch = 2.0 * layHalfZ_mm() + layerGap;   // 59 mm
  const double dzSub[2]   = { -(kStrawRadius + 0.55),         // SubLayer_0 nominal
                              +(kStrawRadius + 0.55) };       // SubLayer_1 shifted
  const double pitch      = 2.0 * kStrawRadius;               // 20 mm
  const double yStart     = -(kNStraws - 1) * 0.5 * pitch;    // -2990 mm
  const double halfLen    = 0.5 * kStrawLength;               // 2000 mm

  TFile f(outFile.c_str(), "RECREATE");
  TTree t("Straws", "Straw wire geometry (world frame, mm)");
  int    station = 0, layer = 0, subLayer = 0, straw = 0;
  double cx = 0, cy = 0, cz = 0, ux = 0, uy = 0, uz = 0;
  double radius = kStrawRadius, halfLength = halfLen;
  t.Branch("station",   &station);
  t.Branch("layer",     &layer);
  t.Branch("subLayer",  &subLayer);
  t.Branch("straw",     &straw);
  t.Branch("cx", &cx); t.Branch("cy", &cy); t.Branch("cz", &cz);
  t.Branch("ux", &ux); t.Branch("uy", &uy); t.Branch("uz", &uz);
  t.Branch("radius",     &radius);
  t.Branch("halfLength", &halfLength);

  for (int s = 0; s < kNStations; ++s) {
    const double zStation = kStationZ[s] - worldZOriginMM;
    for (int l = 0; l < kNLayers; ++l) {
      const double zLay  = -0.5 * (kNLayers - 1) * layerPitch + l * layerPitch;
      const double alpha = stereoSign(l) * kStereoAngle * M_PI / 180.0;  // rad
      const double ca = std::cos(alpha), sa = std::sin(alpha);
      for (int sub = 0; sub < kNSubLayers; ++sub) {
        const double zWire    = zStation + zLay + dzSub[sub];
        const double yStagger = (sub == 1) ? kStrawRadius : 0.0;
        for (int i = 0; i < kNStraws; ++i) {
          const double yStraw = yStart + i * pitch + yStagger;
          station = s; layer = l; subLayer = sub; straw = i;
          // Wire centre = R_z(alpha) * (0, yStraw, 0) + (0,0,zWire).
          cx = -yStraw * sa;  cy = yStraw * ca;  cz = zWire;
          // Wire direction = R_z(alpha) * X  (straws run along X, then stereo).
          ux = ca;            uy = sa;           uz = 0.0;
          t.Fill();
        }
      }
    }
  }
  t.Write();
  std::cout << "[StrawTrackerBuilder] wrote " << t.GetEntries()
            << " straws to " << outFile
            << "  (world frame = SHiP - " << worldZOriginMM << " mm)\n";
  f.Close();
}
