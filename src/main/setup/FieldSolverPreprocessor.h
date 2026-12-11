// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <filesystem>
#include "core/utils/Process.h"
#include <string>
#include <vector>
#include <stdexcept>
#include "core/config/types/FieldSolverPreprocessingConfig.h"

namespace ICARION::setup {

// Preserve preprocessing test/caller names while sharing the core process runner.
namespace detail {
using ICARION::utils::run_process;
#ifdef _WIN32
using ICARION::utils::detail::utf8_to_wide;
using ICARION::utils::detail::windows_quote_argument;
using ICARION::utils::detail::windows_build_command_line;
using ICARION::utils::detail::windows_cmd_quote_argument;
using ICARION::utils::detail::windows_build_cmd_script_command_line;
#endif
}

class FieldSolverPreprocessor {
public:
#ifdef ICARION_BUILD_CORE_ONLY
    static void run(const config::FieldSolverPreprocessingConfig& plan) {
        if (!plan.empty()) throw std::runtime_error("FieldSolver preprocessing requires a full build");
    }
    static void run_from_simulation_config(const std::filesystem::path&) {}
#else
    static void run(const config::FieldSolverPreprocessingConfig& plan);
    static void run_from_simulation_config(const std::filesystem::path& config_path);
#endif
};

} // namespace ICARION::setup
