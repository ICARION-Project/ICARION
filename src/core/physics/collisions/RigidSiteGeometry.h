// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "GrHssVdwParameterSet.h"
#include "core/io/moleculeLoader.h"
#include "core/types/Vec3.h"

#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace ICARION::physics {

inline constexpr const char* GR_HSS_NEUTRAL_GEOMETRIES_FORMAT =
    "icarion-gr-hss-neutral-geometries";
inline constexpr int GR_HSS_NEUTRAL_GEOMETRIES_VERSION = 1;
inline constexpr double GR_HSS_GEOMETRY_COORDINATE_QUANTUM_M = 1e-20;

struct RigidSite {
    std::string element;
    Vec3 position_m;
    double radius_m = 0.0;
    double mass_u = 0.0;
};

struct RigidSiteGeometry {
    std::string species_id;
    std::vector<RigidSite> sites;
    double total_mass_u = 0.0;
    std::string centering = "center_of_mass";
    std::string radius_parameter_set_sha256;
    std::string canonical_json;
    std::string geometry_sha256;
    std::string source_label;
    std::string original_input;
    std::string original_input_sha256;

    bool valid() const;
};

using RigidSiteGeometryMap = std::map<std::string, RigidSiteGeometry>;

RigidSiteGeometry resolve_rigid_site_geometry(
    const std::string& species_id,
    const io::Molecule& molecule,
    const GrHssVdwParameterSet& parameters
);

RigidSiteGeometry load_rigid_site_geometry_file(
    const std::string& species_id,
    const std::filesystem::path& path,
    const GrHssVdwParameterSet& parameters
);

RigidSiteGeometry resolve_monatomic_neutral_geometry(
    const std::string& gas_species,
    const GrHssVdwParameterSet& parameters
);

RigidSiteGeometryMap load_neutral_rigid_site_geometries(
    const std::filesystem::path& path,
    const GrHssVdwParameterSet& parameters
);

} // namespace ICARION::physics
