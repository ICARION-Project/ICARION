// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/config/FieldSolverPublicConfig.h"

#include <filesystem>
#include <json/json.h>

namespace ICARION::fieldsolver {

class FieldSolverConfigLoader {
public:
    static PublicFieldSolverConfig load(const std::filesystem::path& config_path);
    static PublicFieldSolverConfig load_from_json(
        const Json::Value& root,
        const std::filesystem::path& base_path = {},
        bool defer_geometry_file = false);
};

} // namespace ICARION::fieldsolver
