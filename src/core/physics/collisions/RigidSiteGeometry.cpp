// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "RigidSiteGeometry.h"

#include "core/utils/hash.h"
#include "utils/constants.h"

#include <array>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

#include <json/json.h>

namespace ICARION::physics {
namespace {

std::string read_file_bytes(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        throw std::runtime_error(
            "Cannot open GR-HSS geometry file: " + path.string());
    }
    std::ostringstream bytes;
    bytes << input.rdbuf();
    if (input.bad()) {
        throw std::runtime_error(
            "Failed reading GR-HSS geometry file: " + path.string());
    }
    return bytes.str();
}

Json::Value parse_json(const std::string& bytes, const std::string& label) {
    Json::CharReaderBuilder builder;
    Json::Value document;
    std::string errors;
    std::istringstream input(bytes);
    if (!Json::parseFromStream(builder, input, &document, &errors)) {
        throw std::runtime_error(
            "Invalid GR-HSS geometry JSON in " + label + ": " + errors);
    }
    return document;
}

void require_exact_members(
    const Json::Value& object,
    const std::set<std::string>& allowed,
    const std::string& context
) {
    if (!object.isObject()) {
        throw std::runtime_error(context + " must be an object");
    }
    for (const auto& member : object.getMemberNames()) {
        if (!allowed.contains(member)) {
            throw std::runtime_error(
                context + " contains unknown property '" + member + "'");
        }
    }
}

std::string compact_json(const Json::Value& value) {
    Json::StreamWriterBuilder builder;
    builder["indentation"] = "";
    builder["commentStyle"] = "None";
    return Json::writeString(builder, value);
}

std::string json_string(const std::string& value) {
    std::string encoded = compact_json(Json::Value(value));
    if (!encoded.empty() && encoded.back() == '\n') {
        encoded.pop_back();
    }
    return encoded;
}

std::string canonical_double(double value) {
    std::array<char, 64> buffer{};
    const auto result = std::to_chars(
        buffer.data(), buffer.data() + buffer.size(), value,
        std::chars_format::scientific,
        std::numeric_limits<double>::max_digits10);
    if (result.ec != std::errc{}) {
        throw std::runtime_error("Failed to serialize GR-HSS geometry value");
    }
    return std::string(buffer.data(), result.ptr);
}

void validate_site_input(
    const std::string& species_id,
    size_t index,
    const std::string& element,
    const Vec3& position_m,
    double mass_u
) {
    normalize_element_symbol(element);
    if (!std::isfinite(position_m.x) || !std::isfinite(position_m.y) ||
        !std::isfinite(position_m.z)) {
        throw std::runtime_error(
            "GR-HSS geometry '" + species_id + "' site " +
            std::to_string(index) + " has non-finite coordinates");
    }
    if (!std::isfinite(mass_u) || mass_u <= 0.0) {
        throw std::runtime_error(
            "GR-HSS geometry '" + species_id + "' site " +
            std::to_string(index) + " has invalid mass_u");
    }
}

void reject_duplicate_sites(
    const std::string& species_id,
    const std::vector<RigidSite>& sites
) {
    for (size_t i = 0; i < sites.size(); ++i) {
        for (size_t j = i + 1; j < sites.size(); ++j) {
            const Vec3 delta = sites[i].position_m - sites[j].position_m;
            if (delta.x == 0.0 && delta.y == 0.0 && delta.z == 0.0) {
                throw std::runtime_error(
                    "GR-HSS geometry '" + species_id + "' has duplicate site " +
                    "coordinates at indices " + std::to_string(i) + " and " +
                    std::to_string(j));
            }
        }
    }
}

void finalize_geometry(
    RigidSiteGeometry& geometry,
    const GrHssVdwParameterSet& parameters
) {
    if (geometry.species_id.empty()) {
        throw std::runtime_error("GR-HSS geometry species_id cannot be empty");
    }
    if (geometry.sites.empty()) {
        throw std::runtime_error(
            "GR-HSS geometry '" + geometry.species_id + "' has no sites");
    }

    std::set<std::string> elements;
    geometry.total_mass_u = 0.0;
    Vec3 weighted_center{0.0, 0.0, 0.0};
    for (size_t i = 0; i < geometry.sites.size(); ++i) {
        auto& site = geometry.sites[i];
        site.element = normalize_element_symbol(site.element);
        validate_site_input(
            geometry.species_id, i, site.element, site.position_m, site.mass_u);
        elements.insert(site.element);
        geometry.total_mass_u += site.mass_u;
        weighted_center = weighted_center + site.position_m * site.mass_u;
    }
    parameters.require_elements(elements);

    const Vec3 center = weighted_center / geometry.total_mass_u;
    for (auto& site : geometry.sites) {
        site.position_m = site.position_m - center;
        site.position_m.x = std::round(
            site.position_m.x / GR_HSS_GEOMETRY_COORDINATE_QUANTUM_M) *
            GR_HSS_GEOMETRY_COORDINATE_QUANTUM_M;
        site.position_m.y = std::round(
            site.position_m.y / GR_HSS_GEOMETRY_COORDINATE_QUANTUM_M) *
            GR_HSS_GEOMETRY_COORDINATE_QUANTUM_M;
        site.position_m.z = std::round(
            site.position_m.z / GR_HSS_GEOMETRY_COORDINATE_QUANTUM_M) *
            GR_HSS_GEOMETRY_COORDINATE_QUANTUM_M;
        site.radius_m = parameters.radius_m(site.element);
    }
    reject_duplicate_sites(geometry.species_id, geometry.sites);

    geometry.radius_parameter_set_sha256 = parameters.physical_sha256;
    std::string canonical =
        "{\"centering\":\"center_of_mass\",\"coordinate_quantum_m\":" +
        canonical_double(GR_HSS_GEOMETRY_COORDINATE_QUANTUM_M) +
        ",\"radius_parameter_set_sha256\":" +
        json_string(geometry.radius_parameter_set_sha256) + ",\"sites\":[";
    for (size_t i = 0; i < geometry.sites.size(); ++i) {
        if (i > 0) {
            canonical += ',';
        }
        const auto& site = geometry.sites[i];
        canonical += "{\"element\":" + json_string(site.element) +
            ",\"mass_u\":" + canonical_double(site.mass_u) +
            ",\"position_m\":[" + canonical_double(site.position_m.x) + ',' +
            canonical_double(site.position_m.y) + ',' +
            canonical_double(site.position_m.z) + "],\"radius_m\":" +
            canonical_double(site.radius_m) + '}';
    }
    canonical += "],\"version\":1}";
    geometry.canonical_json = std::move(canonical);
    geometry.geometry_sha256 =
        ICARION::utils::sha256_bytes(geometry.canonical_json);
}

double monatomic_mass_u(const std::string& species) {
    if (species == "He") return 4.002602;
    if (species == "Ne") return 20.1797;
    if (species == "Ar") return 39.948;
    if (species == "Kr") return 83.798;
    if (species == "Xe") return 131.293;
    throw std::runtime_error(
        "GR-HSS cannot auto-generate molecular or unknown neutral '" + species +
        "'; provide it in neutral_geometries_file");
}

RigidSiteGeometry parse_neutral_geometry(
    const std::string& species_id,
    const Json::Value& value,
    const GrHssVdwParameterSet& parameters
) {
    require_exact_members(value, {"sites"},
                          "GR-HSS neutral geometry '" + species_id + "'");
    if (!value.isMember("sites") || !value["sites"].isArray() ||
        value["sites"].empty()) {
        throw std::runtime_error(
            "GR-HSS neutral geometry '" + species_id +
            "' requires a non-empty 'sites' array");
    }

    RigidSiteGeometry geometry;
    geometry.species_id = species_id;
    const auto& sites = value["sites"];
    geometry.sites.reserve(sites.size());
    for (Json::ArrayIndex i = 0; i < sites.size(); ++i) {
        const auto& site_json = sites[i];
        require_exact_members(
            site_json, {"element", "position_A", "mass_u"},
            "GR-HSS neutral geometry '" + species_id + "' site " +
                std::to_string(i));
        if (!site_json.isMember("element") || !site_json["element"].isString()) {
            throw std::runtime_error("GR-HSS neutral site requires string 'element'");
        }
        if (!site_json.isMember("mass_u") || !site_json["mass_u"].isNumeric()) {
            throw std::runtime_error("GR-HSS neutral site requires numeric 'mass_u'");
        }
        if (!site_json.isMember("position_A") ||
            !site_json["position_A"].isArray() ||
            site_json["position_A"].size() != 3) {
            throw std::runtime_error(
                "GR-HSS neutral site requires three-number 'position_A'");
        }
        const auto& position = site_json["position_A"];
        if (!position[0].isNumeric() || !position[1].isNumeric() ||
            !position[2].isNumeric()) {
            throw std::runtime_error(
                "GR-HSS neutral site 'position_A' entries must be numeric");
        }
        geometry.sites.push_back(RigidSite{
            site_json["element"].asString(),
            Vec3{position[0].asDouble() * ANGSTROM_TO_M,
                 position[1].asDouble() * ANGSTROM_TO_M,
                 position[2].asDouble() * ANGSTROM_TO_M},
            0.0,
            site_json["mass_u"].asDouble()
        });
    }
    finalize_geometry(geometry, parameters);
    return geometry;
}

} // namespace

bool RigidSiteGeometry::valid() const {
    return !species_id.empty() && !sites.empty() && total_mass_u > 0.0 &&
        !radius_parameter_set_sha256.empty() && !canonical_json.empty() &&
        geometry_sha256.size() == 64;
}

RigidSiteGeometry resolve_rigid_site_geometry(
    const std::string& species_id,
    const io::Molecule& molecule,
    const GrHssVdwParameterSet& parameters
) {
    if (molecule.name != species_id) {
        throw std::runtime_error(
            "GR-HSS ion geometry species mismatch: requested '" + species_id +
            "' but molecule identifies as '" + molecule.name + "'");
    }
    RigidSiteGeometry geometry;
    geometry.species_id = species_id;
    geometry.sites.reserve(molecule.atoms.size());
    for (const auto& atom : molecule.atoms) {
        geometry.sites.push_back(
            RigidSite{atom.element, atom.pos_m, 0.0, atom.mass_u});
    }
    finalize_geometry(geometry, parameters);
    return geometry;
}

RigidSiteGeometry load_rigid_site_geometry_file(
    const std::string& species_id,
    const std::filesystem::path& path,
    const GrHssVdwParameterSet& parameters
) {
    const std::string bytes = read_file_bytes(path);
    auto geometry = resolve_rigid_site_geometry(
        species_id, io::load_molecule_json(bytes, path.string()), parameters);
    geometry.source_label = path.filename().string();
    geometry.original_input = bytes;
    geometry.original_input_sha256 = ICARION::utils::sha256_bytes(bytes);
    return geometry;
}

RigidSiteGeometry resolve_monatomic_neutral_geometry(
    const std::string& gas_species,
    const GrHssVdwParameterSet& parameters
) {
    RigidSiteGeometry geometry;
    geometry.species_id = gas_species;
    geometry.source_label = "generated-monatomic";
    geometry.sites.push_back(
        RigidSite{gas_species, Vec3{0.0, 0.0, 0.0}, 0.0,
                  monatomic_mass_u(gas_species)});
    finalize_geometry(geometry, parameters);
    geometry.original_input = geometry.canonical_json;
    geometry.original_input_sha256 =
        ICARION::utils::sha256_bytes(geometry.original_input);
    return geometry;
}

RigidSiteGeometryMap load_neutral_rigid_site_geometries(
    const std::filesystem::path& path,
    const GrHssVdwParameterSet& parameters
) {
    const std::string bytes = read_file_bytes(path);
    const Json::Value document = parse_json(bytes, path.string());
    require_exact_members(
        document, {"format", "version", "geometries"},
        "GR-HSS neutral geometries document");
    if (!document.isMember("format") || !document["format"].isString() ||
        document["format"].asString() != GR_HSS_NEUTRAL_GEOMETRIES_FORMAT) {
        throw std::runtime_error(
            std::string("GR-HSS neutral geometry 'format' must be '") +
            GR_HSS_NEUTRAL_GEOMETRIES_FORMAT + "'");
    }
    if (!document.isMember("version") || !document["version"].isInt() ||
        document["version"].asInt() != GR_HSS_NEUTRAL_GEOMETRIES_VERSION) {
        throw std::runtime_error("GR-HSS neutral geometry 'version' must be 1");
    }
    if (!document.isMember("geometries") ||
        !document["geometries"].isObject() ||
        document["geometries"].empty()) {
        throw std::runtime_error(
            "GR-HSS neutral geometries document requires non-empty 'geometries'");
    }

    RigidSiteGeometryMap result;
    for (const auto& species_id : document["geometries"].getMemberNames()) {
        auto geometry = parse_neutral_geometry(
            species_id, document["geometries"][species_id], parameters);
        geometry.source_label = path.filename().string() + ":" + species_id;
        geometry.original_input = bytes;
        geometry.original_input_sha256 =
            ICARION::utils::sha256_bytes(bytes);
        result.emplace(species_id, std::move(geometry));
    }
    return result;
}

} // namespace ICARION::physics
