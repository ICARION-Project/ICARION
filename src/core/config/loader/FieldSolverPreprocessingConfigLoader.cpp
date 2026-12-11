// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "FieldSolverPreprocessingConfigLoader.h"
#include <set>
#include <stdexcept>
#include <fstream>
#include <sstream>
#ifndef ICARION_BUILD_CORE_ONLY
#include "fieldsolver/config/FieldSolverConfigLoader.h"
#endif

namespace ICARION::config {
namespace {
void object_keys(const Json::Value& value, const std::set<std::string>& keys) {
    if (!value.isObject()) throw std::runtime_error("fieldsolver_preprocessing entries must be objects");
    for (const auto& key : value.getMemberNames())
        if (!keys.count(key)) throw std::runtime_error("Unknown fieldsolver_preprocessing property: " + key);
}
std::filesystem::path path(const Json::Value& value, const char* key,
                           const std::filesystem::path& base, bool executable = false) {
    if (!value.isMember(key) || !value[key].isString() || value[key].asString().empty())
        throw std::runtime_error(std::string("fieldsolver_preprocessing requires non-empty path: ") + key);
    auto p = std::filesystem::u8path(value[key].asString());
    if (p.is_absolute() || (executable && !p.has_parent_path())) return p.lexically_normal();
    return std::filesystem::absolute(base / p).lexically_normal();
}
}

FieldSolverPreprocessingConfig load_fieldsolver_preprocessing(
    const Json::Value& value, const std::filesystem::path& base) {
    object_keys(value, {"geometry_builds", "solves"});
    FieldSolverPreprocessingConfig out;
    out.base_path = base.empty() ? std::filesystem::current_path() : std::filesystem::absolute(base).lexically_normal();
    std::set<std::filesystem::path> outputs;
    for (const auto* key : {"geometry_builds", "solves"})
        if (value.isMember(key) && !value[key].isArray())
            throw std::runtime_error(std::string("fieldsolver_preprocessing.") + key + " must be an array");
    for (const auto& job : value["geometry_builds"]) {
        object_keys(job, {"spec", "mesh_output", "geometry_output", "python_executable", "tool"});
        GeometryBuildConfig build;
        build.spec = path(job, "spec", base);
        build.mesh_output = path(job, "mesh_output", base);
        if (job.isMember("geometry_output")) build.geometry_output = path(job, "geometry_output", base);
        if (job.isMember("python_executable")) build.python_executable = path(job, "python_executable", base, true);
        if (job.isMember("tool")) build.tool = path(job, "tool", base, true);
        if (!std::filesystem::is_regular_file(build.spec))
            throw std::runtime_error("Geometry spec does not exist: " + build.spec.string());
        for (const auto& output : {build.mesh_output, build.geometry_output.value_or(build.mesh_output)}) {
            if (output == build.spec) throw std::runtime_error("Geometry output would overwrite its input spec");
        }
        if (!outputs.insert(build.mesh_output).second
            || (build.geometry_output && !outputs.insert(*build.geometry_output).second))
            throw std::runtime_error("Duplicate geometry build output");
        out.geometry_builds.push_back(std::move(build));
    }
    for (const auto& job : value["solves"]) {
        object_keys(job, {"config"});
        auto cfg = path(job, "config", base);
        if (!std::filesystem::is_regular_file(cfg))
            throw std::runtime_error("FieldSolver config does not exist: " + cfg.string());
        if (outputs.count(cfg)) throw std::runtime_error("Geometry output would overwrite a FieldSolver config");
        std::ifstream input(cfg, std::ios::binary);
        std::string bytes{std::istreambuf_iterator<char>(input), {}};
        Json::Value document; std::istringstream stream(bytes); stream >> document;
#ifndef ICARION_BUILD_CORE_ONLY
        const auto& solver = document.isMember("fieldsolver") ? document["fieldsolver"] : document;
        bool generated_geometry = false;
        if (solver["geometry"].isObject() && solver["geometry"].get("source", "inline") == "file") {
            const auto geometry_path = path(solver["geometry"], "path", cfg.parent_path());
            generated_geometry = outputs.count(geometry_path) != 0;
        }
        // Validate all syntax now; only the contents of a declared future geometry
        // product are deferred until after the builder has produced that file.
        fieldsolver::FieldSolverConfigLoader::load_from_json(document, cfg.parent_path(), generated_geometry);
#endif
        out.solves.push_back({std::move(cfg), std::move(bytes)});
    }
#ifdef ICARION_BUILD_CORE_ONLY
    if (!out.empty()) throw std::runtime_error("FieldSolver preprocessing requires a full build");
#endif
    return out;
}
} // namespace ICARION::config
