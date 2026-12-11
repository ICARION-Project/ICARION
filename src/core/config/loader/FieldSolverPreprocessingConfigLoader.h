// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "core/config/types/FieldSolverPreprocessingConfig.h"
#include <json/json.h>

namespace ICARION::config {
FieldSolverPreprocessingConfig load_fieldsolver_preprocessing(
    const Json::Value& value, const std::filesystem::path& base_path);
} // namespace ICARION::config
