// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/config/FieldSolverConfigLoader.h"

#include "core/utils/hash.h"

#include <filesystem>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ICARION::fieldsolver {
namespace {

Json::Value parse_json_file(const std::filesystem::path& path) {
    // Shared JSON file reader for both main configs and external geometry files.
    std::ifstream file(path);
    if (!file.is_open()) {
        throw std::runtime_error("Failed to open FieldSolver config file: " + path.string());
    }

    Json::Value root;
    Json::CharReaderBuilder builder;
    std::string errors;
    if (!Json::parseFromStream(builder, file, &root, &errors)) {
        throw std::runtime_error("JSON parse error in " + path.string() + ": " + errors);
    }
    return root;
}

struct GmshPhysicalGroupKey {
    int dimension = 0;
    int tag = 0;

    bool operator<(const GmshPhysicalGroupKey& other) const {
        if (dimension != other.dimension) {
            return dimension < other.dimension;
        }
        return tag < other.tag;
    }
};

struct Gmsh2Metadata {
    std::string msh_version;
    std::string encoding;
    int dimension = 0;
    std::map<GmshPhysicalGroupKey, std::string> physical_names;
    std::map<GmshPhysicalGroupKey, int> element_counts;
};

struct GeneratedPhysicalGroup {
    std::string id;
    std::string name;
    int dimension = -1;
    int tag = -1;
};

int gmsh_element_dimension(int element_type) {
    switch (element_type) {
        case 1:
        case 8:
            return 1;
        case 2:
        case 3:
        case 9:
        case 10:
            return 2;
        case 4:
        case 5:
        case 6:
        case 7:
        case 11:
        case 12:
        case 13:
        case 14:
            return 3;
        case 15:
            return 0;
        default:
            return -1;
    }
}

Gmsh2Metadata read_gmsh2_metadata(const std::filesystem::path& path) {
    std::ifstream input(path);
    if (!input.is_open()) {
        throw std::runtime_error("Failed to open generated FieldSolver mesh: " + path.string());
    }

    Gmsh2Metadata metadata;
    std::string line;
    while (std::getline(input, line)) {
        if (line == "$MeshFormat") {
            std::string format_line;
            if (!std::getline(input, format_line)) {
                throw std::runtime_error("Malformed Gmsh mesh format block: " + path.string());
            }
            std::istringstream stream(format_line);
            std::string encoding;
            stream >> metadata.msh_version >> encoding;
            metadata.encoding = encoding == "0" ? "ascii" : "binary";
        } else if (line == "$PhysicalNames") {
            std::string count_line;
            std::getline(input, count_line);
            const int count = std::stoi(count_line);
            for (int idx = 0; idx < count; ++idx) {
                std::string entry;
                std::getline(input, entry);
                std::istringstream stream(entry);
                GmshPhysicalGroupKey key;
                std::string name;
                stream >> key.dimension >> key.tag >> std::ws;
                std::getline(stream, name);
                if (name.size() >= 2 && name.front() == '"' && name.back() == '"') {
                    name = name.substr(1, name.size() - 2);
                }
                metadata.physical_names[key] = name;
            }
        } else if (line == "$Elements") {
            std::string count_line;
            std::getline(input, count_line);
            const int count = std::stoi(count_line);
            for (int idx = 0; idx < count; ++idx) {
                std::string entry;
                std::getline(input, entry);
                std::istringstream stream(entry);
                int element_id = 0;
                int element_type = 0;
                int tag_count = 0;
                stream >> element_id >> element_type >> tag_count;
                const int dimension = gmsh_element_dimension(element_type);
                if (dimension < 0) {
                    continue;
                }
                metadata.dimension = std::max(metadata.dimension, dimension);
                if (tag_count > 0) {
                    int physical_tag = 0;
                    stream >> physical_tag;
                    if (physical_tag > 0) {
                        ++metadata.element_counts[GmshPhysicalGroupKey{dimension, physical_tag}];
                    }
                }
            }
        }
    }
    if (metadata.msh_version.empty()) {
        throw std::runtime_error("Generated FieldSolver mesh has no Gmsh MeshFormat block: " + path.string());
    }
    return metadata;
}

std::filesystem::path resolve_path(const std::string& path, const std::filesystem::path& base_path) {
    // Geometry file references are resolved relative to the main config file.
    std::filesystem::path candidate(path);
    if (candidate.is_absolute() || base_path.empty()) {
        return candidate.lexically_normal();
    }
    return (base_path / candidate).lexically_normal();
}

const Json::Value& require_object(const Json::Value& json, const char* name) {
    if (!json.isObject()) {
        throw std::runtime_error(std::string(name) + " must be an object");
    }
    return json;
}

void reject_unknown_members(const Json::Value& json, const std::set<std::string>& allowed,
                            const char* context) {
    for (const auto& name : json.getMemberNames()) {
        if (allowed.count(name) == 0) {
            throw std::runtime_error(std::string(context) + " contains unknown property '" + name +
                                     "'");
        }
    }
}

const Json::Value& require_member_object(const Json::Value& json, const char* key, const char* context) {
    if (!json.isMember(key) || !json[key].isObject()) {
        throw std::runtime_error(std::string(context) + " requires object member '" + key + "'");
    }
    return json[key];
}

std::string require_string(const Json::Value& json, const char* key, const char* context) {
    if (!json.isMember(key) || !json[key].isString()) {
        throw std::runtime_error(std::string(context) + " requires string member '" + key + "'");
    }
    return json[key].asString();
}

double require_number(const Json::Value& json, const char* key, const char* context) {
    if (!json.isMember(key) || !json[key].isNumeric() || !std::isfinite(json[key].asDouble())) {
        throw std::runtime_error(std::string(context) + " requires numeric member '" + key + "'");
    }
    return json[key].asDouble();
}

int require_int(const Json::Value& json, const char* key, const char* context) {
    if (!json.isMember(key) || !json[key].isInt()) {
        throw std::runtime_error(std::string(context) + " requires integer member '" + key + "'");
    }
    return json[key].asInt();
}

PublicFieldSolverBackend parse_backend(const std::string& value) {
    // Parse public backend names; aliases can be added here without touching backends.
    if (value == "rotational_symmetric_fd") {
        return PublicFieldSolverBackend::RotationalSymmetricFD;
    }
    if (value == "fem_tet") {
        return PublicFieldSolverBackend::FemTet;
    }
    if (value == "rotational_symmetric_fem") {
        return PublicFieldSolverBackend::RotationalSymmetricFem;
    }
    throw std::runtime_error("Unknown FieldSolver backend: " + value);
}

PublicGeometryType parse_geometry_type(const std::string& value) {
    if (value == "rotational_symmetric") {
        return PublicGeometryType::RotationalSymmetric;
    }
    if (value == "imported_mesh") {
        return PublicGeometryType::ImportedMesh;
    }
    throw std::runtime_error("Unknown FieldSolver geometry type: " + value);
}

PublicBoundaryType parse_boundary_type(const std::string& value) {
    if (value == "dirichlet") {
        return PublicBoundaryType::Dirichlet;
    }
    if (value == "neumann") {
        return PublicBoundaryType::Neumann;
    }
    if (value == "floating_potential") {
        return PublicBoundaryType::FloatingPotential;
    }
    throw std::runtime_error("Unknown FieldSolver boundary type: " + value);
}

PublicRotationalBoundarySurface parse_rotational_boundary_surface(const std::string& value) {
    if (value == "r_min") {
        return PublicRotationalBoundarySurface::RMin;
    }
    if (value == "r_max") {
        return PublicRotationalBoundarySurface::RMax;
    }
    if (value == "z_min") {
        return PublicRotationalBoundarySurface::ZMin;
    }
    if (value == "z_max") {
        return PublicRotationalBoundarySurface::ZMax;
    }
    throw std::runtime_error("Unknown rotational FieldSolver boundary surface: " + value);
}

PublicRotationalPrimitiveKind parse_rotational_primitive_kind(const std::string& value) {
    if (value == "cylinder") {
        return PublicRotationalPrimitiveKind::Cylinder;
    }
    if (value == "ring") {
        return PublicRotationalPrimitiveKind::Ring;
    }
    if (value == "disk") {
        return PublicRotationalPrimitiveKind::Disk;
    }
    throw std::runtime_error("Unknown rotational FieldSolver embedded primitive: " + value);
}

PublicOutputKind parse_output_kind(const std::string& value) {
    if (value == "cartesian_field_array") {
        return PublicOutputKind::CartesianFieldArray;
    }
    if (value == "rotational_symmetric_rz") {
        return PublicOutputKind::RotationalSymmetricRZ;
    }
    if (value == "native_tetrahedral")
        return PublicOutputKind::NativeTet;
    throw std::runtime_error("Unknown FieldSolver output kind: " + value);
}

PublicRotationalDomain parse_rotational_domain(const Json::Value& json) {
    // Public rotational geometry is expressed as physical RZ domain extents.
    require_object(json, "fieldsolver.geometry.domain");
    reject_unknown_members(json, {"r_min_m", "r_max_m", "z_min_m", "z_max_m"}, "fieldsolver.geometry.domain");
    PublicRotationalDomain domain;
    domain.r_min_m = require_number(json, "r_min_m", "fieldsolver.geometry.domain");
    domain.r_max_m = require_number(json, "r_max_m", "fieldsolver.geometry.domain");
    domain.z_min_m = require_number(json, "z_min_m", "fieldsolver.geometry.domain");
    domain.z_max_m = require_number(json, "z_max_m", "fieldsolver.geometry.domain");
    if (domain.r_min_m < 0.0 || domain.r_max_m <= domain.r_min_m || domain.z_max_m <= domain.z_min_m) {
        throw std::runtime_error("fieldsolver.geometry.domain extents are invalid");
    }
    return domain;
}

std::vector<PublicElectrode> parse_electrodes(const Json::Value& json) {
    // Electrodes are public labels; backend-specific regions/tags are resolved later.
    std::vector<PublicElectrode> electrodes;
    if (!json.isMember("electrodes")) {
        return electrodes;
    }
    if (!json["electrodes"].isArray()) {
        throw std::runtime_error("fieldsolver.geometry.electrodes must be an array");
    }
    for (const auto& entry : json["electrodes"]) {
        require_object(entry, "fieldsolver.geometry.electrodes[]");
        reject_unknown_members(entry, {"id", "region", "kind", "file", "physical_group"}, "fieldsolver.geometry.electrodes[]");
        PublicElectrode electrode;
        electrode.id = require_string(entry, "id", "fieldsolver.geometry.electrodes[]");
        if (entry.isMember("region") && entry["region"].isString()) {
            electrode.region = require_string(entry, "region", "fieldsolver.geometry.electrodes[]");
        } else if (entry.isMember("region") && entry["region"].isObject()) {
            const auto& region = entry["region"];
            reject_unknown_members(region, {"surface", "r_min_m", "r_max_m", "z_min_m", "z_max_m"}, "fieldsolver.geometry.electrodes[].region");
            PublicRotationalBoundarySegment segment;
            segment.surface = parse_rotational_boundary_surface(
                require_string(region, "surface", "fieldsolver.geometry.electrodes[].region"));
            if (region.isMember("z_min_m")) {
                segment.z_min_m =
                    require_number(region, "z_min_m", "fieldsolver.geometry.electrodes[].region");
            }
            if (region.isMember("z_max_m")) {
                segment.z_max_m =
                    require_number(region, "z_max_m", "fieldsolver.geometry.electrodes[].region");
            }
            if (region.isMember("r_min_m")) {
                segment.r_min_m =
                    require_number(region, "r_min_m", "fieldsolver.geometry.electrodes[].region");
            }
            if (region.isMember("r_max_m")) {
                segment.r_max_m =
                    require_number(region, "r_max_m", "fieldsolver.geometry.electrodes[].region");
            }
            const bool radial_surface =
                segment.surface == PublicRotationalBoundarySurface::RMin
                || segment.surface == PublicRotationalBoundarySurface::RMax;
            const bool axial_surface =
                segment.surface == PublicRotationalBoundarySurface::ZMin
                || segment.surface == PublicRotationalBoundarySurface::ZMax;
            if (!radial_surface && (segment.z_min_m.has_value() || segment.z_max_m.has_value())) {
                throw std::runtime_error(
                    "Only r_min/r_max FieldSolver regions may define z_min_m/z_max_m");
            }
            if (segment.z_min_m.has_value() != segment.z_max_m.has_value()
                || (segment.z_min_m.has_value() && *segment.z_max_m <= *segment.z_min_m)) {
                throw std::runtime_error(
                    "Segmented radial FieldSolver regions require valid z_min_m/z_max_m");
            }
            if (!axial_surface && (segment.r_min_m.has_value() || segment.r_max_m.has_value())) {
                throw std::runtime_error(
                    "Only z_min/z_max FieldSolver regions may define r_min_m/r_max_m");
            }
            if (segment.r_min_m.has_value() != segment.r_max_m.has_value()
                || (segment.r_min_m.has_value() && *segment.r_max_m <= *segment.r_min_m)) {
                throw std::runtime_error(
                    "Segmented axial FieldSolver regions require valid r_min_m/r_max_m");
            }
            electrode.rotational_segment = segment;
        } else if (entry.isMember("region")) {
            throw std::runtime_error(
                "fieldsolver.geometry.electrodes[].region must be a string or object");
        }
        if (entry.isMember("kind")) {
            electrode.kind = require_string(entry, "kind", "fieldsolver.geometry.electrodes[]");
        }
        if (entry.isMember("file")) {
            electrode.file = require_string(entry, "file", "fieldsolver.geometry.electrodes[]");
        }
        if (entry.isMember("physical_group")) {
            electrode.physical_group = require_string(entry, "physical_group", "fieldsolver.geometry.electrodes[]");
        }
        electrodes.push_back(electrode);
    }
    return electrodes;
}

std::vector<PublicRotationalEmbeddedElectrode> parse_embedded_electrodes(const Json::Value& json) {
    // Embedded electrodes are simple conductor volumes in RZ; the FD backend marks their grid nodes.
    std::vector<PublicRotationalEmbeddedElectrode> embedded;
    if (!json.isMember("embedded_electrodes")) {
        return embedded;
    }
    if (!json["embedded_electrodes"].isArray()) {
        throw std::runtime_error("fieldsolver.geometry.embedded_electrodes must be an array");
    }
    for (const auto& entry : json["embedded_electrodes"]) {
        require_object(entry, "fieldsolver.geometry.embedded_electrodes[]");
        PublicRotationalEmbeddedElectrode electrode;
        electrode.id = require_string(entry, "id", "fieldsolver.geometry.embedded_electrodes[]");
        electrode.kind = parse_rotational_primitive_kind(
            require_string(entry, "type", "fieldsolver.geometry.embedded_electrodes[]"));
        const std::set<std::string> keys = electrode.kind == PublicRotationalPrimitiveKind::Disk
            ? std::set<std::string>{"id", "type", "r_min_m", "r_max_m", "z_center_m", "thickness_m"}
            : electrode.kind == PublicRotationalPrimitiveKind::Cylinder
            ? std::set<std::string>{"id", "type", "r_max_m", "z_min_m", "z_max_m"}
            : std::set<std::string>{"id", "type", "r_min_m", "r_max_m", "z_min_m", "z_max_m"};
        reject_unknown_members(entry, keys, "fieldsolver.geometry.embedded_electrodes[]");

        if (electrode.kind == PublicRotationalPrimitiveKind::Cylinder) {
            electrode.r_min_m = 0.0;
            electrode.r_max_m = require_number(entry, "r_max_m", "fieldsolver.geometry.embedded_electrodes[]");
            electrode.z_min_m = require_number(entry, "z_min_m", "fieldsolver.geometry.embedded_electrodes[]");
            electrode.z_max_m = require_number(entry, "z_max_m", "fieldsolver.geometry.embedded_electrodes[]");
        } else if (electrode.kind == PublicRotationalPrimitiveKind::Ring) {
            electrode.r_min_m = require_number(entry, "r_min_m", "fieldsolver.geometry.embedded_electrodes[]");
            electrode.r_max_m = require_number(entry, "r_max_m", "fieldsolver.geometry.embedded_electrodes[]");
            electrode.z_min_m = require_number(entry, "z_min_m", "fieldsolver.geometry.embedded_electrodes[]");
            electrode.z_max_m = require_number(entry, "z_max_m", "fieldsolver.geometry.embedded_electrodes[]");
        } else {
            electrode.r_min_m = require_number(entry, "r_min_m", "fieldsolver.geometry.embedded_electrodes[]");
            electrode.r_max_m = require_number(entry, "r_max_m", "fieldsolver.geometry.embedded_electrodes[]");
            const double z_center_m =
                require_number(entry, "z_center_m", "fieldsolver.geometry.embedded_electrodes[]");
            const double thickness_m =
                require_number(entry, "thickness_m", "fieldsolver.geometry.embedded_electrodes[]");
            if (thickness_m <= 0.0) {
                throw std::runtime_error("FieldSolver disk embedded electrode requires positive thickness_m");
            }
            electrode.z_min_m = z_center_m - 0.5 * thickness_m;
            electrode.z_max_m = z_center_m + 0.5 * thickness_m;
        }

        if (electrode.r_min_m < 0.0 || electrode.r_max_m <= electrode.r_min_m
            || electrode.z_max_m <= electrode.z_min_m) {
            throw std::runtime_error("FieldSolver embedded electrode extents are invalid");
        }
        embedded.push_back(electrode);
    }
    return embedded;
}

std::vector<PublicBoundaryGroup> parse_boundary_groups(const Json::Value& json) {
    // Geometry files may define reusable groups; actual BC values still come from boundaries.
    std::vector<PublicBoundaryGroup> groups;
    if (!json.isMember("boundary_groups")) {
        return groups;
    }
    if (!json["boundary_groups"].isArray()) {
        throw std::runtime_error("fieldsolver.geometry.boundary_groups must be an array");
    }
    for (const auto& entry : json["boundary_groups"]) {
        require_object(entry, "fieldsolver.geometry.boundary_groups[]");
        reject_unknown_members(entry, {"id", "members"}, "fieldsolver.geometry.boundary_groups[]");
        PublicBoundaryGroup group;
        group.id = require_string(entry, "id", "fieldsolver.geometry.boundary_groups[]");
        if (!entry.isMember("members") || !entry["members"].isArray()) {
            throw std::runtime_error("fieldsolver.geometry.boundary_groups[] requires array member 'members'");
        }
        for (const auto& member : entry["members"]) {
            if (!member.isString()) {
                throw std::runtime_error("fieldsolver.geometry.boundary_groups[].members must contain strings");
            }
            group.members.push_back(member.asString());
        }
        groups.push_back(group);
    }
    return groups;
}

void validate_unique_geometry_ids(const PublicFieldSolverGeometry& geometry) {
    // Boundary targets resolve by ID, so geometry-local names must be unambiguous.
    std::set<std::string> ids;
    auto add_id = [&](const std::string& id) {
        if (!ids.insert(id).second) {
            throw std::runtime_error("Duplicate FieldSolver geometry ID: " + id);
        }
    };
    for (const auto& electrode : geometry.electrodes) {
        add_id(electrode.id);
    }
    for (const auto& electrode : geometry.embedded_electrodes) {
        add_id(electrode.id);
    }
    for (const auto& group : geometry.boundary_groups) {
        add_id(group.id);
    }
}

void validate_generated_geometry_manifest(const Json::Value& json,
                                          const std::filesystem::path& geometry_path) {
    if (!json.isMember("fieldsolver_geometry_format_version")) {
        return;
    }
    const auto version = require_string(
        json, "fieldsolver_geometry_format_version", "fieldsolver.geometry file");
    if (version != "1.0.0") {
        throw std::runtime_error("Unsupported FieldSolver geometry format version: " + version);
    }

    const auto& manifest = require_member_object(json, "mesh_manifest", "fieldsolver.geometry file");
    const auto format = require_string(manifest, "format", "fieldsolver.geometry.mesh_manifest");
    if (format != "gmsh") {
        throw std::runtime_error("fieldsolver.geometry.mesh_manifest.format must be 'gmsh'");
    }
    const auto encoding = require_string(manifest, "encoding", "fieldsolver.geometry.mesh_manifest");
    if (encoding != "ascii") {
        throw std::runtime_error("fieldsolver.geometry.mesh_manifest.encoding must be 'ascii'");
    }
    const auto dimension = require_int(manifest, "dimension", "fieldsolver.geometry.mesh_manifest");
    if (dimension != 2 && dimension != 3) {
        throw std::runtime_error("fieldsolver.geometry.mesh_manifest.dimension must be 2 or 3");
    }

    const auto mesh_path = resolve_path(
        require_string(json, "mesh_file", "fieldsolver.geometry"),
        geometry_path.parent_path());
    const auto expected_sha256 =
        require_string(manifest, "sha256", "fieldsolver.geometry.mesh_manifest");
    const auto actual_sha256 = ICARION::utils::sha256_file(mesh_path.string());
    if (actual_sha256 != expected_sha256) {
        throw std::runtime_error(
            "FieldSolver geometry mesh SHA256 mismatch for " + mesh_path.string());
    }
    const auto mesh_metadata = read_gmsh2_metadata(mesh_path);
    if (mesh_metadata.dimension != dimension) {
        throw std::runtime_error("FieldSolver geometry manifest dimension does not match mesh");
    }
    const auto msh_version = require_string(manifest, "msh_version", "fieldsolver.geometry.mesh_manifest");
    if (mesh_metadata.msh_version != msh_version) {
        throw std::runtime_error("FieldSolver geometry manifest msh_version does not match mesh");
    }
    if (mesh_metadata.encoding != encoding) {
        throw std::runtime_error("FieldSolver geometry manifest encoding does not match mesh");
    }
    if (manifest.isMember("source_spec")) {
        const auto source_spec = resolve_path(
            require_string(manifest, "source_spec", "fieldsolver.geometry.mesh_manifest"),
            geometry_path.parent_path());
        if (std::filesystem::exists(source_spec)) {
            const auto expected_source_hash = require_string(
                manifest, "source_spec_sha256", "fieldsolver.geometry.mesh_manifest");
            const auto actual_source_hash = ICARION::utils::sha256_file(source_spec.string());
            if (actual_source_hash != expected_source_hash) {
                throw std::runtime_error(
                    "FieldSolver geometry source_spec SHA256 mismatch for " + source_spec.string());
            }
        }
    }

    if (!json.isMember("physical_groups") || !json["physical_groups"].isArray()
        || json["physical_groups"].empty()) {
        throw std::runtime_error("fieldsolver.geometry physical_groups must be a non-empty array");
    }
    std::set<std::pair<int, int>> keys;
    std::set<std::pair<int, std::string>> names;
    std::set<GmshPhysicalGroupKey> declared_keys;
    for (const auto& group : json["physical_groups"]) {
        require_object(group, "fieldsolver.geometry.physical_groups[]");
        const auto id = require_string(group, "id", "fieldsolver.geometry.physical_groups[]");
        const auto name = require_string(group, "name", "fieldsolver.geometry.physical_groups[]");
        if (id.empty() || name.empty()) {
            throw std::runtime_error("fieldsolver.geometry.physical_groups[] id/name must be non-empty");
        }
        const auto group_dimension =
            require_int(group, "dimension", "fieldsolver.geometry.physical_groups[]");
        const auto tag = require_int(group, "tag", "fieldsolver.geometry.physical_groups[]");
        if (group_dimension < 0 || group_dimension > dimension || tag <= 0) {
            throw std::runtime_error("fieldsolver.geometry.physical_groups[] dimension/tag are invalid");
        }
        if (!keys.insert({group_dimension, tag}).second) {
            throw std::runtime_error("Duplicate generated physical group dimension/tag in geometry manifest");
        }
        if (!names.insert({group_dimension, name}).second) {
            throw std::runtime_error("Duplicate generated physical group name in geometry manifest");
        }
        const GmshPhysicalGroupKey key{group_dimension, tag};
        declared_keys.insert(key);
        const auto mesh_name = mesh_metadata.physical_names.find(key);
        if (mesh_name == mesh_metadata.physical_names.end()) {
            throw std::runtime_error("Generated physical group is missing from mesh PhysicalNames: " + name);
        }
        if (mesh_name->second != name) {
            throw std::runtime_error("Generated physical group name does not match mesh PhysicalNames: " + name);
        }
        if (!group.isMember("element_count") || !group["element_count"].isInt()) {
            throw std::runtime_error("fieldsolver.geometry.physical_groups[] requires integer member 'element_count'");
        }
        const int declared_element_count = group["element_count"].asInt();
        const auto actual_count = mesh_metadata.element_counts.find(key);
        if (actual_count == mesh_metadata.element_counts.end()
            || actual_count->second != declared_element_count) {
            throw std::runtime_error("Generated physical group element_count does not match mesh: " + name);
        }
    }
    for (const auto& [key, name] : mesh_metadata.physical_names) {
        if (!declared_keys.contains(key)) {
            throw std::runtime_error("Mesh contains undeclared generated physical group: " + name);
        }
    }

    std::set<std::string> boundary_physical_group_ids;
    for (const auto& group : json["physical_groups"]) {
        if (group["dimension"].asInt() == dimension - 1) {
            boundary_physical_group_ids.insert(group["id"].asString());
        }
    }
    std::set<std::string> electrode_ids;
    if (json.isMember("electrodes")) {
        if (!json["electrodes"].isArray()) {
            throw std::runtime_error("fieldsolver.geometry.electrodes must be an array");
        }
        for (const auto& electrode : json["electrodes"]) {
            const auto id = require_string(electrode, "id", "fieldsolver.geometry.electrodes[]");
            electrode_ids.insert(id);
            const auto physical_group =
                require_string(electrode, "physical_group", "fieldsolver.geometry.electrodes[]");
            if (!boundary_physical_group_ids.contains(physical_group)) {
                throw std::runtime_error(
                    "FieldSolver geometry electrode references missing boundary physical_group stable id: "
                    + physical_group);
            }
        }
    }
    if (json.isMember("boundary_groups")) {
        if (!json["boundary_groups"].isArray()) {
            throw std::runtime_error("fieldsolver.geometry.boundary_groups must be an array");
        }
        for (const auto& group : json["boundary_groups"]) {
            require_object(group, "fieldsolver.geometry.boundary_groups[]");
            if (!group.isMember("members") || !group["members"].isArray()) {
                throw std::runtime_error("fieldsolver.geometry.boundary_groups[] requires array member 'members'");
            }
            for (const auto& member : group["members"]) {
                if (!member.isString() || !electrode_ids.contains(member.asString())) {
                    throw std::runtime_error(
                        "FieldSolver geometry boundary_group references unknown electrode: "
                        + member.asString());
                }
            }
        }
    }
}

std::map<std::string, GeneratedPhysicalGroup> generated_physical_group_map(const Json::Value& json) {
    std::map<std::string, GeneratedPhysicalGroup> groups;
    if (!json.isMember("fieldsolver_geometry_format_version") || !json.isMember("physical_groups")) {
        return groups;
    }
    for (const auto& group : json["physical_groups"]) {
        GeneratedPhysicalGroup resolved;
        resolved.id = require_string(group, "id", "fieldsolver.geometry.physical_groups[]");
        resolved.name = require_string(group, "name", "fieldsolver.geometry.physical_groups[]");
        resolved.dimension = require_int(group, "dimension", "fieldsolver.geometry.physical_groups[]");
        resolved.tag = require_int(group, "tag", "fieldsolver.geometry.physical_groups[]");
        groups.emplace(resolved.id, resolved);
    }
    return groups;
}

void normalize_generated_geometry_references(const Json::Value& json,
                                             PublicFieldSolverGeometry& geometry) {
    const auto groups = generated_physical_group_map(json);
    if (groups.empty()) {
        return;
    }
    for (auto& electrode : geometry.electrodes) {
        if (electrode.physical_group.empty()) {
            continue;
        }
        const auto it = groups.find(electrode.physical_group);
        if (it == groups.end()) {
            throw std::runtime_error(
                "FieldSolver generated geometry electrode references unknown stable physical_group id: "
                + electrode.physical_group);
        }
        electrode.physical_group_stable_id = it->second.id;
        electrode.physical_group_dimension = it->second.dimension;
        electrode.physical_group_tag = it->second.tag;
        electrode.physical_group_name = it->second.name;
    }
}

PublicFieldSolverGeometry parse_inline_geometry(const Json::Value& json) {
    // Inline and file-loaded geometry use the same parser after file resolution.
    require_object(json, "fieldsolver.geometry");
    if (json.isMember("boundaries")) {
        throw std::runtime_error("Electrical boundaries belong in fieldsolver.boundaries, not geometry assets");
    }
    if (json.isMember("outputs")) {
        throw std::runtime_error("fieldsolver.geometry must not contain outputs; outputs belong in fieldsolver.outputs");
    }

    reject_unknown_members(json, {"source", "type", "domain", "mesh_file", "electrodes",
        "embedded_electrodes", "boundary_groups", "fieldsolver_geometry_format_version",
        "physical_groups", "mesh_manifest"}, "fieldsolver.geometry");

    PublicFieldSolverGeometry geometry;
    geometry.source = PublicGeometrySource::Inline;
    geometry.type = parse_geometry_type(require_string(json, "type", "fieldsolver.geometry"));
    geometry.electrodes = parse_electrodes(json);
    geometry.embedded_electrodes = parse_embedded_electrodes(json);
    geometry.boundary_groups = parse_boundary_groups(json);
    validate_unique_geometry_ids(geometry);

    if (geometry.type == PublicGeometryType::RotationalSymmetric) {
        geometry.rotational_domain = parse_rotational_domain(
            require_member_object(json, "domain", "fieldsolver.geometry"));
    } else if (geometry.type == PublicGeometryType::ImportedMesh) {
        geometry.mesh_file = require_string(json, "mesh_file", "fieldsolver.geometry");
    }

    return geometry;
}

void resolve_geometry_paths(PublicFieldSolverGeometry& geometry,
                            const std::filesystem::path& base_path) {
    if (geometry.type == PublicGeometryType::ImportedMesh && !geometry.mesh_file.empty()) {
        geometry.mesh_file = resolve_path(geometry.mesh_file, base_path).string();
    }
}

PublicBoundaryCondition parse_boundary(const Json::Value& json) {
    // Boundary entries reference public electrode/group IDs, not backend-local masks.
    require_object(json, "fieldsolver.boundaries[]");
    PublicBoundaryCondition boundary;
    boundary.target = require_string(json, "target", "fieldsolver.boundaries[]");
    boundary.type = parse_boundary_type(require_string(json, "type", "fieldsolver.boundaries[]"));

    if (boundary.type == PublicBoundaryType::Dirichlet) {
        reject_unknown_members(json, {"target", "type", "potential_V"}, "fieldsolver.boundaries[]");
        boundary.potential_V = require_number(json, "potential_V", "fieldsolver.boundaries[]");
    } else if (boundary.type == PublicBoundaryType::Neumann) {
        reject_unknown_members(json, {"target", "type", "normal_dphi_dn_V_per_m"}, "fieldsolver.boundaries[]");
        boundary.normal_dphi_dn_V_per_m =
            require_number(json, "normal_dphi_dn_V_per_m", "fieldsolver.boundaries[]");
    } else {
        const auto& constraint = require_member_object(json, "constraint", "fieldsolver.boundaries[]");
        reject_unknown_members(json, {"target", "type", "constraint"}, "fieldsolver.boundaries[]");
        reject_unknown_members(constraint, {"kind", "value"}, "fieldsolver.boundaries[].constraint");
        const auto kind = require_string(constraint, "kind", "fieldsolver.boundaries[].constraint");
        if (kind != "net_charge_C") {
            throw std::runtime_error("Only floating_potential constraint kind 'net_charge_C' is supported in config");
        }
        PublicFloatingConstraint floating;
        floating.kind = PublicFloatingConstraintKind::NetChargeC;
        floating.value = require_number(constraint, "value", "fieldsolver.boundaries[].constraint");
        boundary.floating_constraint = floating;
    }
    return boundary;
}

std::vector<PublicBoundaryCondition> parse_boundaries(const Json::Value& owner, const char* context) {
    // Electrical boundary conditions belong exclusively to the solve configuration.
    std::vector<PublicBoundaryCondition> boundaries;
    if (!owner.isMember("boundaries")) {
        return boundaries;
    }
    if (!owner["boundaries"].isArray()) {
        throw std::runtime_error(std::string(context) + ".boundaries must be an array");
    }
    for (const auto& boundary_json : owner["boundaries"]) {
        boundaries.push_back(parse_boundary(boundary_json));
    }
    return boundaries;
}

std::vector<double> parse_axis(const Json::Value& json, const char* key, const char* context) {
    std::vector<double> values;
    if (!json.isMember(key)) {
        return values;
    }
    if (!json[key].isArray()) {
        throw std::runtime_error(std::string(context) + "." + key + " must be an array");
    }
    for (const auto& value : json[key]) {
        if (!value.isNumeric() || !std::isfinite(value.asDouble())) {
            throw std::runtime_error(std::string(context) + "." + key + " must contain numbers");
        }
        values.push_back(value.asDouble());
        if (values.size() > 1 && values.back() <= values[values.size() - 2]) {
            throw std::runtime_error(std::string(context) + "." + key + " must be strictly increasing");
        }
    }
    return values;
}

PublicOutputGrid parse_output_grid(const Json::Value& json) {
    // Cartesian outputs accept either explicit axes or min/max/count grid definitions.
    require_object(json, "fieldsolver.outputs[].grid");
    PublicOutputGrid grid;
    grid.x_m = parse_axis(json, "x_m", "fieldsolver.outputs[].grid");
    grid.y_m = parse_axis(json, "y_m", "fieldsolver.outputs[].grid");
    grid.z_m = parse_axis(json, "z_m", "fieldsolver.outputs[].grid");

    if (grid.has_explicit_axes()) {
        reject_unknown_members(json, {"x_m", "y_m", "z_m"}, "fieldsolver.outputs[].grid");
        if (grid.x_m.size() < 2 || grid.y_m.size() < 2 || grid.z_m.size() < 2) {
            throw std::runtime_error("Explicit output grid axes require at least two points per axis");
        }
        return grid;
    }

    reject_unknown_members(json, {"x_min_m", "x_max_m", "nx", "y_min_m", "y_max_m", "ny", "z_min_m", "z_max_m", "nz"}, "fieldsolver.outputs[].grid");
    grid.x_min_m = require_number(json, "x_min_m", "fieldsolver.outputs[].grid");
    grid.x_max_m = require_number(json, "x_max_m", "fieldsolver.outputs[].grid");
    grid.nx = require_int(json, "nx", "fieldsolver.outputs[].grid");
    grid.y_min_m = require_number(json, "y_min_m", "fieldsolver.outputs[].grid");
    grid.y_max_m = require_number(json, "y_max_m", "fieldsolver.outputs[].grid");
    grid.ny = require_int(json, "ny", "fieldsolver.outputs[].grid");
    grid.z_min_m = require_number(json, "z_min_m", "fieldsolver.outputs[].grid");
    grid.z_max_m = require_number(json, "z_max_m", "fieldsolver.outputs[].grid");
    grid.nz = require_int(json, "nz", "fieldsolver.outputs[].grid");
    if (grid.x_max_m <= grid.x_min_m || grid.y_max_m <= grid.y_min_m || grid.z_max_m <= grid.z_min_m
        || grid.nx < 2 || grid.ny < 2 || grid.nz < 2) {
        throw std::runtime_error("fieldsolver.outputs[].grid bounds are invalid");
    }
    return grid;
}

PublicFieldSolverOutput parse_output(const Json::Value& json) {
    // Outputs are main-config-owned products: runtime Cartesian maps or diagnostics.
    require_object(json, "fieldsolver.outputs[]");
    reject_unknown_members(json, {"id", "kind", "path", "grid", "geometry_contract"},
                           "fieldsolver.outputs[]");
    PublicFieldSolverOutput output;
    output.id = require_string(json, "id", "fieldsolver.outputs[]");
    output.kind = parse_output_kind(require_string(json, "kind", "fieldsolver.outputs[]"));
    output.path = require_string(json, "path", "fieldsolver.outputs[]");

    if (output.kind == PublicOutputKind::NativeTet) {
        output.geometry_contract_json = Json::writeString(Json::StreamWriterBuilder{},
            require_member_object(json, "geometry_contract", "fieldsolver.outputs[]"));
    } else if (json.isMember("geometry_contract")) {
        throw std::runtime_error("geometry_contract is specific to native_tetrahedral output");
    }
    if (output.kind == PublicOutputKind::CartesianFieldArray) {
        output.grid = parse_output_grid(require_member_object(json, "grid", "fieldsolver.outputs[]"));
    } else if (json.isMember("grid")) {
        throw std::runtime_error("Native outputs must not define a Cartesian grid");
    }
    return output;
}

std::vector<PublicFieldSolverOutput> parse_outputs(const Json::Value& json) {
    if (!json.isMember("outputs") || !json["outputs"].isArray() || json["outputs"].empty()) {
        throw std::runtime_error("fieldsolver.outputs must be a non-empty array in the main config");
    }
    std::vector<PublicFieldSolverOutput> outputs;
    for (const auto& output_json : json["outputs"]) {
        outputs.push_back(parse_output(output_json));
    }
    return outputs;
}

PublicFieldSolverNumerics parse_numerics(const Json::Value& json) {
    // Numerics are public defaults/overrides; backends should not hide these settings.
    PublicFieldSolverNumerics numerics;
    require_object(json, "fieldsolver.numerics");
    reject_unknown_members(json, {"tolerance", "max_iterations", "relaxation", "preconditioner", "maximum_dofs", "maximum_matrix_bytes", "grid"}, "fieldsolver.numerics");
    if (json.isMember("tolerance")) {
        numerics.tolerance = require_number(json, "tolerance", "fieldsolver.numerics");
    }
    if (json.isMember("max_iterations")) {
        numerics.max_iterations = require_int(json, "max_iterations", "fieldsolver.numerics");
    }
    if (json.isMember("relaxation")) {
        numerics.relaxation = require_number(json, "relaxation", "fieldsolver.numerics");
    }
    if (json.isMember("preconditioner")) {
        numerics.preconditioner =
            require_string(json, "preconditioner", "fieldsolver.numerics");
        if (numerics.preconditioner != "none" && numerics.preconditioner != "jacobi") {
            throw std::runtime_error(
                "fieldsolver.numerics.preconditioner must be 'none' or 'jacobi'");
        }
    }
    if (json.isMember("maximum_dofs")) {
        if (!json["maximum_dofs"].isUInt64()) {
            throw std::runtime_error(
                "fieldsolver.numerics.maximum_dofs must be a positive integer");
        }
        const auto value = json["maximum_dofs"].asUInt64();
        if (value == 0 || value > std::numeric_limits<std::size_t>::max()) {
            throw std::runtime_error(
                "fieldsolver.numerics.maximum_dofs must fit in size_t and be positive");
        }
        numerics.maximum_dofs = static_cast<std::size_t>(value);
    }
    if (json.isMember("maximum_matrix_bytes")) {
        if (!json["maximum_matrix_bytes"].isUInt64()) {
            throw std::runtime_error(
                "fieldsolver.numerics.maximum_matrix_bytes must be a positive integer");
        }
        const auto value = json["maximum_matrix_bytes"].asUInt64();
        if (value == 0 || value > std::numeric_limits<std::size_t>::max()) {
            throw std::runtime_error(
                "fieldsolver.numerics.maximum_matrix_bytes must fit in size_t and be positive");
        }
        numerics.maximum_matrix_bytes = static_cast<std::size_t>(value);
    }
    if (json.isMember("grid")) {
        const auto& grid = require_member_object(json, "grid", "fieldsolver.numerics");
        reject_unknown_members(grid, {"r_nodes", "z_nodes"}, "fieldsolver.numerics.grid");
        if (grid.isMember("r_nodes")) {
            numerics.r_nodes = require_int(grid, "r_nodes", "fieldsolver.numerics.grid");
        }
        if (grid.isMember("z_nodes")) {
            numerics.z_nodes = require_int(grid, "z_nodes", "fieldsolver.numerics.grid");
        }
    }
    if (numerics.relaxation <= 0.0 || numerics.relaxation >= 2.0) {
        throw std::runtime_error("fieldsolver.numerics.relaxation must satisfy 0 < relaxation < 2");
    }
    if (numerics.tolerance <= 0.0 || numerics.max_iterations <= 0) {
        throw std::runtime_error("fieldsolver.numerics values are invalid");
    }
    return numerics;
}

PublicFieldSolverGeometry load_geometry_file(const Json::Value& geometry_ref,
                                             const std::filesystem::path& base_path) {
    // Reusable geometry contains identifiers, never electrical boundary values.
    const auto path = resolve_path(require_string(geometry_ref, "path", "fieldsolver.geometry"), base_path);
    auto geometry_json = parse_json_file(path);
    require_object(geometry_json, "fieldsolver.geometry file");
    if (geometry_json.isMember("outputs")) {
        throw std::runtime_error("FieldSolver geometry files must not contain outputs");
    }
    validate_generated_geometry_manifest(geometry_json, path);

    auto geometry = parse_inline_geometry(geometry_json);
    normalize_generated_geometry_references(geometry_json, geometry);
    geometry.source = PublicGeometrySource::File;
    geometry.source_path = path.string();
    resolve_geometry_paths(geometry, path.parent_path());
    return geometry;
}

PublicFieldSolverGeometry parse_geometry(const Json::Value& fieldsolver_json,
                                         const std::filesystem::path& base_path) {
    // The main config chooses inline geometry or a geometry file reference.
    const auto& geometry_json = require_member_object(fieldsolver_json, "geometry", "fieldsolver");
    const auto source = geometry_json.get("source", "inline").asString();
    if (source == "file") {
        reject_unknown_members(geometry_json, {"source", "path"}, "fieldsolver.geometry");
        return load_geometry_file(geometry_json, base_path);
    }
    if (source != "inline") {
        throw std::runtime_error("fieldsolver.geometry.source must be 'inline' or 'file'");
    }
    auto geometry = parse_inline_geometry(geometry_json);
    resolve_geometry_paths(geometry, base_path);
    return geometry;
}

} // namespace

PublicFieldSolverConfig FieldSolverConfigLoader::load(const std::filesystem::path& config_path) {
    // File-based entry point preserves the config directory for relative geometry paths.
    std::ifstream source(config_path, std::ios::binary);
    if (!source) throw std::runtime_error("Failed to open FieldSolver config file: " + config_path.string());
    const std::string bytes{std::istreambuf_iterator<char>(source), {}};
    if (source.bad()) throw std::runtime_error("Failed to read FieldSolver config file: " + config_path.string());
    std::istringstream stream(bytes);
    Json::Value root;
    Json::CharReaderBuilder builder;
    std::string errors;
    if (!Json::parseFromStream(builder, stream, &root, &errors))
        throw std::runtime_error("JSON parse error in " + config_path.string() + ": " + errors);
    auto config = load_from_json(root, config_path.parent_path());
    config.source_config_path = std::filesystem::absolute(config_path).lexically_normal().string();
    config.source_config_json = bytes;
    return config;
}

PublicFieldSolverConfig FieldSolverConfigLoader::load_from_json(
    const Json::Value& root,
    const std::filesystem::path& base_path,
    bool defer_geometry_file) {
    if (!root.isMember("fieldsolver")
        && (root.isMember("domains") || root.isMember("simulation")
            || root.isMember("fieldsolver_preprocessing"))) {
        throw std::runtime_error(
            "standalone fieldsolver expects a FieldSolver config with root member 'fieldsolver'; "
            "run full trajectory configs with icarion_main instead");
    }
    const Json::Value& fieldsolver_json = root.isMember("fieldsolver") ? root["fieldsolver"] : root;
    require_object(fieldsolver_json, "fieldsolver");
    reject_unknown_members(fieldsolver_json, {"backend", "geometry", "boundaries", "outputs", "numerics", "element_order", "path_base"}, "fieldsolver");

    PublicFieldSolverConfig config;
    config.backend = parse_backend(require_string(fieldsolver_json, "backend", "fieldsolver"));
    if (fieldsolver_json.isMember("element_order")) {
        config.element_order = require_int(fieldsolver_json, "element_order", "fieldsolver");
        if (config.element_order != 1 && config.element_order != 2) {
            throw std::runtime_error("fieldsolver.element_order must be 1 or 2");
        }
        if (config.backend != PublicFieldSolverBackend::FemTet) {
            throw std::runtime_error(
                "fieldsolver.element_order is supported only by the fem_tet backend");
        }
    }

    config.boundaries = parse_boundaries(fieldsolver_json, "fieldsolver");
    if (config.boundaries.empty()) {
        throw std::runtime_error("fieldsolver.boundaries must contain at least one electrical boundary condition in the solve configuration, not the geometry file");
    }
    const auto& geometry_json = require_member_object(fieldsolver_json, "geometry", "fieldsolver");
    if (defer_geometry_file && geometry_json.get("source", "inline").asString() == "file") {
        reject_unknown_members(geometry_json, {"source", "path"}, "fieldsolver.geometry");
        const auto path = require_string(geometry_json, "path", "fieldsolver.geometry");
        if (path.empty()) throw std::runtime_error("Empty FieldSolver geometry path");
        config.geometry.source = PublicGeometrySource::File;
        config.geometry.source_path = resolve_path(path, base_path).string();
    } else {
        config.geometry = parse_geometry(fieldsolver_json, base_path);
    }

    // Outputs are intentionally parsed only from the main FieldSolver config.
    config.outputs = parse_outputs(fieldsolver_json);
    config.numerics = fieldsolver_json.isMember("numerics")
        ? parse_numerics(fieldsolver_json["numerics"])
        : PublicFieldSolverNumerics{};
    if (config.backend != PublicFieldSolverBackend::RotationalSymmetricFD
        && config.numerics.tolerance >= 1.0) {
        throw std::runtime_error("fieldsolver.numerics.tolerance for FEM must satisfy 0 < tolerance < 1");
    }

    const auto path_base = fieldsolver_json.isMember("path_base")
        ? require_string(fieldsolver_json, "path_base", "fieldsolver") : "working_directory";
    if (path_base != "config" && path_base != "working_directory")
        throw std::runtime_error("fieldsolver.path_base must be config or working_directory");
    for (auto& output : config.outputs) {
        if (path_base == "config")
            output.path = std::filesystem::absolute(resolve_path(output.path, base_path)).lexically_normal().string();
    }


    return config;
}

} // namespace ICARION::fieldsolver
