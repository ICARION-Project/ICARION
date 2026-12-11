// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "FieldSolverProvenance.h"
#include "fieldsolver/geometry/NativePhysicalGeometry.h"
#include "core/utils/hash.h"
#include <H5Cpp.h>
#include <filesystem>
#include <fstream>
#include <json/json.h>
#include <stdexcept>
#include <sstream>
#include <map>

namespace ICARION::fieldsolver {
namespace {
std::string resolved_json(const PublicFieldSolverConfig& config) {
    Json::Value root;
    auto& out = root["fieldsolver"];
    out["backend"] = config.backend == PublicFieldSolverBackend::FemTet ? "fem_tet"
        : config.backend == PublicFieldSolverBackend::RotationalSymmetricFD ? "rotational_symmetric_fd" : "rotational_symmetric_fem";
    out["path_base"] = "config";
    if (config.backend == PublicFieldSolverBackend::FemTet) out["element_order"] = config.element_order;
    auto& geometry = out["geometry"];
    geometry["source"] = "inline";
    geometry["type"] = config.geometry.type == PublicGeometryType::ImportedMesh ? "imported_mesh" : "rotational_symmetric";
    if (!config.geometry.mesh_file.empty()) geometry["mesh_file"] = std::filesystem::absolute(config.geometry.mesh_file).string();
    if (config.geometry.rotational_domain) {
        const auto& d = *config.geometry.rotational_domain;
        geometry["domain"]["r_min_m"] = d.r_min_m; geometry["domain"]["r_max_m"] = d.r_max_m;
        geometry["domain"]["z_min_m"] = d.z_min_m; geometry["domain"]["z_max_m"] = d.z_max_m;
    }
    for (const auto& e : config.geometry.electrodes) {
        Json::Value item; item["id"] = e.id;
        if (!e.region.empty()) item["region"] = e.region;
        if (e.rotational_segment) {
            const auto& s = *e.rotational_segment;
            auto& r = item["region"];
            r["surface"] = s.surface == PublicRotationalBoundarySurface::RMin ? "r_min"
                : s.surface == PublicRotationalBoundarySurface::RMax ? "r_max"
                : s.surface == PublicRotationalBoundarySurface::ZMin ? "z_min" : "z_max";
            if (s.r_min_m) r["r_min_m"] = *s.r_min_m;
            if (s.r_max_m) r["r_max_m"] = *s.r_max_m;
            if (s.z_min_m) r["z_min_m"] = *s.z_min_m;
            if (s.z_max_m) r["z_max_m"] = *s.z_max_m;
        }
        if (!e.kind.empty()) item["kind"] = e.kind;
        if (!e.file.empty()) item["file"] = e.file;
        if (!e.physical_group.empty()) item["physical_group"] = e.physical_group_name.empty() ? e.physical_group : e.physical_group_name;
        geometry["electrodes"].append(item);
    }
    for (const auto& e : config.geometry.embedded_electrodes) {
        Json::Value item; item["id"] = e.id;
        // All supported primitives have equivalent closed RZ extents.
        item["type"] = "ring"; item["r_min_m"] = e.r_min_m; item["r_max_m"] = e.r_max_m;
        item["z_min_m"] = e.z_min_m; item["z_max_m"] = e.z_max_m;
        geometry["embedded_electrodes"].append(item);
    }
    for (const auto& g : config.geometry.boundary_groups) {
        Json::Value item; item["id"] = g.id; item["members"] = Json::Value(Json::arrayValue);
        for (const auto& m : g.members) item["members"].append(m);
        geometry["boundary_groups"].append(item);
    }
    for (const auto& b : config.boundaries) {
        Json::Value item; item["target"] = b.target;
        if (b.type == PublicBoundaryType::Dirichlet) {
            item["type"] = "dirichlet"; item["potential_V"] = b.potential_V;
        } else if (b.type == PublicBoundaryType::Neumann) {
            item["type"] = "neumann"; item["normal_dphi_dn_V_per_m"] = b.normal_dphi_dn_V_per_m;
        } else {
            item["type"] = "floating_potential"; item["constraint"]["kind"] = "net_charge_C";
            if (!b.floating_constraint) throw std::runtime_error("Missing floating constraint in resolved config");
            item["constraint"]["value"] = b.floating_constraint->value;
        }
        out["boundaries"].append(item);
    }
    for (const auto& o : config.outputs) {
        Json::Value item; item["id"] = o.id;
        item["path"] = std::filesystem::absolute(o.path).string();
        item["kind"] = o.kind == PublicOutputKind::CartesianFieldArray ? "cartesian_field_array"
                       : o.kind == PublicOutputKind::NativeTet         ? "native_tetrahedral"
                                                                       : "rotational_symmetric_rz";
        if (o.kind == PublicOutputKind::NativeTet)
            item["geometry_contract"] = NativePhysicalGeometry(o.geometry_contract_json).description();
        if (o.grid) {
            const auto& g = *o.grid; auto& grid = item["grid"];
            if (g.has_explicit_axes()) {
                for (auto x : g.x_m) grid["x_m"].append(x);
                for (auto y : g.y_m) grid["y_m"].append(y);
                for (auto z : g.z_m) grid["z_m"].append(z);
            } else {
                grid["x_min_m"] = g.x_min_m; grid["x_max_m"] = g.x_max_m; grid["nx"] = g.nx;
                grid["y_min_m"] = g.y_min_m; grid["y_max_m"] = g.y_max_m; grid["ny"] = g.ny;
                grid["z_min_m"] = g.z_min_m; grid["z_max_m"] = g.z_max_m; grid["nz"] = g.nz;
            }
        }
        out["outputs"].append(item);
    }
    const auto& n = config.numerics; auto& num = out["numerics"];
    num["tolerance"] = n.tolerance; num["max_iterations"] = n.max_iterations;
    if (config.backend == PublicFieldSolverBackend::RotationalSymmetricFD)
        num["relaxation"] = n.relaxation;
    if (config.backend != PublicFieldSolverBackend::FemTet) {
        num["grid"]["r_nodes"] = n.r_nodes; num["grid"]["z_nodes"] = n.z_nodes;
    }
    if (config.backend == PublicFieldSolverBackend::FemTet && config.element_order == 2) {
        num["preconditioner"] = n.preconditioner;
        if (n.maximum_dofs) num["maximum_dofs"] = Json::UInt64(*n.maximum_dofs);
        if (n.maximum_matrix_bytes) num["maximum_matrix_bytes"] = Json::UInt64(*n.maximum_matrix_bytes);
    }
    return Json::writeString(Json::StreamWriterBuilder{}, root);
}

std::string read_bytes(const std::filesystem::path& path) {
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("Cannot snapshot FieldSolver input: " + path.string());
    std::string bytes{std::istreambuf_iterator<char>(file), {}};
    if (file.bad()) throw std::runtime_error("Failed reading FieldSolver input: " + path.string());
    return bytes;
}
void attribute(H5::H5Object& object, const char* name, const std::string& value) {
    H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    auto attr = object.createAttribute(name, type, H5::DataSpace(H5S_SCALAR));
    attr.write(type, value);
}
}

std::string resolved_fieldsolver_json(const PublicFieldSolverConfig& config) {
    return resolved_json(config);
}

std::vector<FieldSolverInputSnapshot> snapshot_fieldsolver_inputs(const PublicFieldSolverConfig& config) {
    std::vector<FieldSolverInputSnapshot> inputs;
    inputs.push_back({"resolved_config", "", resolved_json(config)});
    if (!config.source_config_json.empty())
        inputs.push_back({"source_config", config.source_config_path, config.source_config_json});
    auto snapshot = [&](const char* role, const std::filesystem::path& path) {
        if (!path.empty()) inputs.push_back({role, std::filesystem::absolute(path).lexically_normal().string(), read_bytes(path)});
    };
    snapshot("geometry", config.geometry.source_path);
    snapshot("mesh", config.geometry.mesh_file);
    if (!config.geometry.source_path.empty()) {
        std::ifstream file(config.geometry.source_path);
        Json::Value geometry;
        file >> geometry;
        const auto& manifest = geometry["mesh_manifest"];
        if (manifest.isMember("source_spec")) {
            const auto path = std::filesystem::path(config.geometry.source_path).parent_path()
                / manifest["source_spec"].asString();
            // The generated mesh is sufficient to replay the solve. Preserve its
            // builder spec as well whenever supplied by a generated manifest.
            if (std::filesystem::is_regular_file(path)) snapshot("geometry_build_spec", path);
        }
    }
    return inputs;
}

void append_fieldsolver_provenance(const std::string& output,
    const std::vector<FieldSolverInputSnapshot>& inputs) {
    H5::H5File file(output, H5F_ACC_RDWR);
    write_fieldsolver_provenance(file, inputs, "/fieldsolver_provenance");
}

void write_fieldsolver_provenance(H5::H5File& file,
    const std::vector<FieldSolverInputSnapshot>& inputs, const std::string& group_path,
    const std::string& runtime_interpolation) {
    auto group = file.createGroup(group_path);
    attribute(group, "format_version", "1.0.0");
    attribute(group, "physical_model", "homogeneous_vacuum_electrostatics");
    attribute(group, "runtime_interpolation", runtime_interpolation);
    attribute(group, "replay_contract", "extract input bytes; remap resolved_config geometry.mesh_file and outputs; generated manifest/spec retained separately");
    for (const auto& input : inputs) {
        const hsize_t size = input.bytes.size();
        auto data = group.createDataSet(input.role, H5::PredType::NATIVE_UINT8, H5::DataSpace(1, &size));
        if (size) data.write(input.bytes.data(), H5::PredType::NATIVE_UINT8);
        attribute(data, "source_path", input.path);
        attribute(data, "sha256", utils::sha256_bytes(input.bytes));
    }
}

std::string fieldsolver_coupling_signature(const std::vector<FieldSolverInputSnapshot>& inputs) {
    std::map<std::string, std::string> bytes;
    for (const auto& input : inputs)
        if (!bytes.emplace(input.role, input.bytes).second)
            throw std::runtime_error("Duplicate FieldSolver provenance role");
    if (!bytes.count("mesh") || !bytes.count("resolved_config"))
        throw std::runtime_error("FEM coupling requires embedded mesh and resolved configuration");
    Json::Value root;
    std::string error;
    Json::CharReaderBuilder reader;
    reader["rejectDupKeys"] = true;
    std::istringstream stream(bytes.at("resolved_config"));
    if (!Json::parseFromStream(reader, stream, &root, &error))
        throw std::runtime_error("Invalid FieldSolver provenance JSON: " + error);
    const auto& config = root["fieldsolver"];
    if (config["backend"] != "fem_tet" || config["element_order"].asInt() != 1 ||
        config["geometry"]["type"] != "imported_mesh")
        throw std::runtime_error("FEM coupling requires P1 imported-mesh provenance");
    Json::Value contract;
    contract["mesh_sha256"] = utils::sha256_bytes(bytes.at("mesh"));
    contract["geometry"] = config["geometry"];
    contract["geometry"].removeMember("mesh_file"); // Paths may change when a project is moved.
    if (!config["boundaries"].isArray() || config["boundaries"].empty())
        throw std::runtime_error("FEM coupling requires fixed boundaries");
    for (const auto& boundary : config["boundaries"]) {
        if (boundary["type"] != "dirichlet" || !boundary["target"].isString())
            throw std::runtime_error("FEM coupling requires only fixed Dirichlet electrodes");
        const auto target = boundary["target"].asString();
        if (contract["boundaries"].isMember(target))
            throw std::runtime_error("Duplicate FEM coupling boundary target");
        contract["boundaries"][target] = "dirichlet";
    }
    return utils::sha256_bytes(Json::writeString(Json::StreamWriterBuilder{}, contract));
}

void verify_fieldsolver_coupling(const std::string& field_array,
    const std::vector<FieldSolverInputSnapshot>& expected) {
    const auto signature = fieldsolver_coupling_signature(expected);
    try {
        H5::H5File file(field_array, H5F_ACC_RDONLY);
        const auto group = file.openGroup("/fieldsolver_provenance");
        auto read_attribute = [](const H5::H5Object& object, const char* name) {
            const auto attr = object.openAttribute(name);
            std::string value;
            attr.read(attr.getStrType(), value);
            return value;
        };
        if (read_attribute(group, "format_version") != "1.0.0" ||
            read_attribute(group, "physical_model") != "homogeneous_vacuum_electrostatics")
            throw std::runtime_error("Unsupported FEM coupling provenance contract");
        std::vector<FieldSolverInputSnapshot> actual;
        for (const char* role : {"mesh", "resolved_config"}) {
            const auto dataset = group.openDataSet(role);
            const auto space = dataset.getSpace();
            if (space.getSimpleExtentNdims() != 1 || dataset.getTypeClass() != H5T_INTEGER ||
                dataset.getDataType().getSize() != 1)
                throw std::runtime_error("Invalid FEM provenance byte dataset");
            hsize_t count = 0;
            space.getSimpleExtentDims(&count);
            std::string bytes(static_cast<std::size_t>(count), '\0');
            if (count) dataset.read(bytes.data(), H5::PredType::NATIVE_UINT8);
            if (read_attribute(dataset, "sha256") != utils::sha256_bytes(bytes))
                throw std::runtime_error("FieldSolver provenance checksum mismatch");
            actual.push_back({role, "", std::move(bytes)});
        }
        if (fieldsolver_coupling_signature(actual) != signature)
            throw std::runtime_error("FieldArray and space-charge mesh/electrode contracts differ");
    } catch (const H5::Exception& error) {
        throw std::runtime_error("Cannot verify FieldArray FEM provenance: " + field_array +
                                 ": " + error.getDetailMsg());
    }
}
} // namespace ICARION::fieldsolver
