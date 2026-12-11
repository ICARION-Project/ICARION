// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <filesystem>
#include <optional>
#include <vector>

namespace ICARION::config {

struct GeometryBuildConfig {
    std::filesystem::path spec;
    std::filesystem::path mesh_output;
    std::optional<std::filesystem::path> geometry_output;
    std::optional<std::filesystem::path> python_executable;
    std::optional<std::filesystem::path> tool;
};

struct FieldSolverSolveConfig {
    std::filesystem::path config;
    std::string source_json;
};

struct FieldSolverPreprocessingConfig {
    std::filesystem::path base_path;
    std::vector<GeometryBuildConfig> geometry_builds;
    std::vector<FieldSolverSolveConfig> solves;
    bool empty() const { return geometry_builds.empty() && solves.empty(); }
};

} // namespace ICARION::config
