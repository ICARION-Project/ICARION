// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "FieldSolverPreprocessor.h"

#include "core/log/Logger.h"
#include "core/config/loader/FieldSolverPreprocessingConfigLoader.h"
#include "fieldsolver/app/FieldSolverRunner.h"
#include "fieldsolver/config/FieldSolverConfigLoader.h"

#include <cstdlib>
#include <cerrno>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _WIN32
#include <algorithm>
#include <cwctype>
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace ICARION::setup {

namespace {

std::filesystem::path resolve_executable_path(const std::filesystem::path& path,
                                               const std::filesystem::path& base_path) {
    if (path.empty() || path.is_absolute()) {
        return path;
    }
    if (!path.has_parent_path()) {
        return path;
    }
    return (base_path / path).lexically_normal();
}

std::string path_to_utf8(const std::filesystem::path& path) {
#ifdef _WIN32
    const auto value = path.u8string();
    return std::string(reinterpret_cast<const char*>(value.data()), value.size());
#else
    return path.string();
#endif
}

std::filesystem::path path_from_utf8(const std::string& value) {
#ifdef _WIN32
    return std::filesystem::path(detail::utf8_to_wide(value));
#else
    return std::filesystem::path(value);
#endif
}

std::filesystem::path current_executable_path() {
#ifdef _WIN32
    std::wstring buffer(32768, L'\0');
    const DWORD length = GetModuleFileNameW(nullptr, buffer.data(), static_cast<DWORD>(buffer.size()));
    if (length == 0 || length >= buffer.size()) {
        return {};
    }
    buffer.resize(length);
    return std::filesystem::path(buffer);
#else
    std::vector<char> buffer(4096, '\0');
    const ssize_t length = readlink("/proc/self/exe", buffer.data(), buffer.size() - 1);
    if (length <= 0) {
        return {};
    }
    return std::filesystem::path(std::string(buffer.data(), static_cast<std::size_t>(length)));
#endif
}

std::filesystem::path source_tree_builder_path() {
#ifdef ICARION_SOURCE_DIR
    return std::filesystem::path(ICARION_SOURCE_DIR) / "tools" / "fieldsolver_geometry_build.py";
#else
    return {};
#endif
}

std::filesystem::path find_on_path(const std::filesystem::path& command) {
    if (command.empty() || command.has_parent_path()) {
        return {};
    }
    const char* path_env = std::getenv("PATH");
    if (path_env == nullptr) {
        return {};
    }

    std::string paths(path_env);
    std::size_t start = 0;
    while (start <= paths.size()) {
        const auto end = paths.find(
#ifdef _WIN32
            ';',
#else
            ':',
#endif
            start);
        const auto entry = paths.substr(start, end == std::string::npos ? std::string::npos : end - start);
        if (!entry.empty()) {
            const auto candidate = std::filesystem::path(entry) / command;
            if (std::filesystem::exists(candidate)) {
                return candidate;
            }
        }
        if (end == std::string::npos) {
            break;
        }
        start = end + 1;
    }
    return {};
}

std::filesystem::path default_builder_path() {
#ifdef _WIN32
    constexpr const char* command_name = "icarion-fieldsolver-geometry-build.bat";
#else
    constexpr const char* command_name = "icarion-fieldsolver-geometry-build";
#endif
    const auto exe_path = current_executable_path();
    if (!exe_path.empty()) {
        const auto bin_dir = exe_path.parent_path();
        const auto install_tool = bin_dir.parent_path()
            / "share" / "icarion" / "tools" / "fieldsolver_geometry_build.py";
        if (std::filesystem::exists(install_tool)) {
            return install_tool;
        }
        const auto next_to_exe = bin_dir / command_name;
        if (std::filesystem::exists(next_to_exe)) {
            return next_to_exe;
        }
    }
    if (const auto path_tool = find_on_path(command_name); !path_tool.empty()) {
        return path_tool;
    }
    const auto source_tool = source_tree_builder_path();
    if (!source_tool.empty() && std::filesystem::exists(source_tool)) {
        return source_tool;
    }
    return command_name;
}

std::string command_for_log(const std::vector<std::string>& argv) {
    std::string out;
    for (const auto& arg : argv) {
        if (!out.empty()) {
            out += " ";
        }
        out += "\"";
        out += arg;
        out += "\"";
    }
    return out;
}

} // namespace

namespace {

void run_geometry_build(const config::GeometryBuildConfig& entry,
                        const std::filesystem::path& config_base_path) {
    const auto& spec = entry.spec;
    const auto& mesh_output = entry.mesh_output;
    const auto geometry_output = entry.geometry_output.value_or(std::filesystem::path{});

    const char* env_python = std::getenv("ICARION_PYTHON");
#ifdef _WIN32
    constexpr const char* default_python = "python";
#else
    constexpr const char* default_python = "python3";
#endif
    const auto python = entry.python_executable.value_or(resolve_executable_path(
        path_from_utf8(env_python != nullptr ? env_python : default_python), config_base_path));

    std::filesystem::path tool;
    if (entry.tool) {
        tool = *entry.tool;
    } else if (const char* env_builder = std::getenv("ICARION_FIELDSOLVER_GEOMETRY_BUILDER")) {
        tool = resolve_executable_path(path_from_utf8(env_builder), config_base_path);
    } else {
        tool = default_builder_path();
    }

    std::vector<std::string> argv;
    if (tool.extension() == ".py") {
        argv.push_back(path_to_utf8(python));
        argv.push_back(path_to_utf8(tool));
    } else {
        argv.push_back(path_to_utf8(tool));
    }
    argv.push_back(path_to_utf8(spec));
    argv.push_back("--mesh-output");
    argv.push_back(path_to_utf8(mesh_output));
    if (!geometry_output.empty()) {
        argv.push_back("--geometry-output");
        argv.push_back(path_to_utf8(geometry_output));
    }

    log::Logger::main()->info("Running FieldSolver geometry build: {}", spec.string());
    log::Logger::main()->debug("FieldSolver geometry build argv: {}", command_for_log(argv));
    const int rc = detail::run_process(argv);
    if (rc != 0) {
        throw std::runtime_error("FieldSolver geometry build failed for " + spec.string());
    }
}

void run_fieldsolver_solve(const config::FieldSolverSolveConfig& entry) {
    const auto& fieldsolver_config_path = entry.config;
    log::Logger::main()->info("Running FieldSolver pre-solve: {}", fieldsolver_config_path.string());
    Json::Value document;
    std::istringstream source(entry.source_json);
    source >> document;
    auto fieldsolver_config = fieldsolver::FieldSolverConfigLoader::load_from_json(
        document, fieldsolver_config_path.parent_path());
    fieldsolver_config.source_config_path = fieldsolver_config_path.string();
    fieldsolver_config.source_config_json = entry.source_json;
    const auto result = fieldsolver::run_fieldsolver(fieldsolver_config);
    for (const auto& output : result.written_outputs) {
        log::Logger::main()->info("  wrote {}", output.string());
    }
}

} // namespace

void FieldSolverPreprocessor::run(const config::FieldSolverPreprocessingConfig& plan) {
    for (const auto& entry : plan.geometry_builds) {
        run_geometry_build(entry, plan.base_path);
    }
    for (const auto& entry : plan.solves) {
        run_fieldsolver_solve(entry);
    }
}

void FieldSolverPreprocessor::run_from_simulation_config(
    const std::filesystem::path& config_path) {
    // Compatibility entry point for standalone callers. The Runtime passes its
    // already loaded FullConfig plan to run(); it never reopens the input JSON.
    std::ifstream input(config_path);
    if (!input) throw std::runtime_error("Failed to open config file: " + config_path.string());
    Json::Value root;
    input >> root;
    if (root.isMember("fieldsolver_preprocessing")) {
        run(config::load_fieldsolver_preprocessing(
            root["fieldsolver_preprocessing"], config_path.parent_path()));
    }
}

} // namespace ICARION::setup
