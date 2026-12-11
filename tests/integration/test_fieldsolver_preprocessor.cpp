// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer

#include "FieldSolverPreprocessor.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#ifndef _WIN32
#include <sys/stat.h>
#include <unistd.h>
#else
#include <process.h>
#include <windows.h>
#endif

using namespace Catch::Matchers;
using ICARION::setup::FieldSolverPreprocessor;

namespace {

std::filesystem::path unique_temp_dir(const std::string& name) {
#ifdef _WIN32
    const auto pid = _getpid();
#else
    const auto pid = getpid();
#endif
    auto dir = std::filesystem::temp_directory_path()
               / ("icarion preprocessor " + name + " " + std::to_string(pid));
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    return dir;
}

void write_text(const std::filesystem::path& path, const std::string& text) {
    std::filesystem::create_directories(path.parent_path());
    std::ofstream out(path);
    out << text;
}

std::string read_text(const std::filesystem::path& path) {
    std::ifstream in(path);
    std::ostringstream buffer;
    buffer << in.rdbuf();
    return buffer.str();
}

void make_executable(const std::filesystem::path& path) {
#ifndef _WIN32
    chmod(path.c_str(), 0755);
#else
    (void)path;
#endif
}

std::string test_python_command() {
    if (const char* python = std::getenv("ICARION_PYTHON")) {
        return python;
    }
#ifdef _WIN32
    return "python";
#else
    return "python3";
#endif
}

std::string path_for_config(const std::filesystem::path& path) {
    return path.generic_string();
}

void write_config(const std::filesystem::path& path,
                  const std::string& geometry_entry) {
    write_text(path,
        "{\n"
        "  \"fieldsolver_preprocessing\": {\n"
        "    \"geometry_builds\": [\n"
        + geometry_entry +
        "    ]\n"
        "  }\n"
        "}\n");
}

std::string geometry_entry(const std::filesystem::path& tool,
                           const std::string& extra = "") {
    std::ostringstream out;
    out << "      {\n"
        << "        \"spec\": \"spec file.json\",\n"
        << "        \"mesh_output\": \"mesh output.msh\",\n"
        << "        \"geometry_output\": \"geometry output.json\"";
    if (!tool.empty()) {
        out << ",\n        \"tool\": \"" << tool.generic_string() << "\"";
    }
    if (!extra.empty()) {
        out << ",\n" << extra;
    }
    out << "\n      }\n";
    return out.str();
}

std::filesystem::path write_python_builder(const std::filesystem::path& path,
                                           const std::filesystem::path& marker,
                                           int exit_code = 0) {
    write_text(path,
        "#!/usr/bin/env python3\n"
        "import pathlib, sys\n"
        "pathlib.Path(" + std::string("\"") + path_for_config(marker) + "\").write_text('\\n'.join(sys.argv), encoding='utf-8')\n"
        "raise SystemExit(" + std::to_string(exit_code) + ")\n");
    make_executable(path);
    return path;
}

void write_spec(const std::filesystem::path& dir) {
    write_text(dir / "spec file.json", "{\"fieldsolver_geometry_build_version\":\"1.0.0\"}\n");
}

std::vector<std::string> roundtrip_arguments() {
    return {
        "simple",
        "path with spaces",
        "argument \"with quotes\"",
        "C:\\path with trailing backslash\\",
        "Unicode-\xc3\xa4\xce\xa9.json",
        "value&with|cmd^metacharacters",
    };
}

void write_argv_echo_script(const std::filesystem::path& path) {
    write_text(path,
        "import pathlib, sys\n"
        "pathlib.Path(sys.argv[1]).write_text('\\n'.join(sys.argv[2:]), encoding='utf-8')\n");
}

std::vector<std::string> read_lines(const std::filesystem::path& path) {
    std::ifstream in(path);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) {
        lines.push_back(line);
    }
    return lines;
}

} // namespace

#ifdef _WIN32
TEST_CASE("Windows preprocessing command-line quoting preserves argv cases", "[fieldsolver][preprocessor]") {
    using ICARION::setup::detail::windows_build_command_line;
    using ICARION::setup::detail::windows_cmd_quote_argument;
    using ICARION::setup::detail::windows_quote_argument;

    CHECK(windows_quote_argument(L"simple") == L"simple");
    CHECK(windows_quote_argument(L"path with spaces") == L"\"path with spaces\"");
    CHECK(windows_quote_argument(L"argument \"with quotes\"") == L"\"argument \\\"with quotes\\\"\"");
    CHECK(windows_quote_argument(L"C:\\path with spaces\\") == L"\"C:\\path with spaces\\\\\"");
    CHECK(windows_quote_argument(L"unicode-\u00e4\u03a9.txt") == L"unicode-\u00e4\u03a9.txt");

    const auto command_line = windows_build_command_line({
        L"tool.exe",
        L"simple",
        L"path with spaces",
        L"argument \"with quotes\"",
        L"C:\\path with spaces\\",
        L"unicode-\u00e4\u03a9.txt",
    });
    CHECK(command_line.find(L"\"path with spaces\"") != std::wstring::npos);
    CHECK(command_line.find(L"\"argument \\\"with quotes\\\"\"") != std::wstring::npos);
    CHECK(command_line.find(L"\"C:\\path with spaces\\\\\"") != std::wstring::npos);
    CHECK(command_line.find(L"unicode-\u00e4\u03a9.txt") != std::wstring::npos);

    CHECK(windows_cmd_quote_argument(L"value&with|cmd^metacharacters")
          == L"\"value^&with^|cmd^^metacharacters\"");
    CHECK(windows_cmd_quote_argument(L"argument \"with quotes\"")
          == L"\"argument ^\"with quotes^\"\"");
    CHECK(ICARION::setup::detail::windows_build_cmd_script_command_line(
              L"C:\\Windows\\System32\\cmd.exe",
              {L"C:\\tool dir\\python wrapper.cmd", L"C:\\input dir\\builder.py"})
          == L"C:\\Windows\\System32\\cmd.exe /d /s /c \"call \"C:\\tool dir\\python wrapper.cmd\" \"C:\\input dir\\builder.py\"\"");
}
#endif

TEST_CASE("FieldSolver preprocessor run_process preserves direct executable argv", "[fieldsolver][preprocessor]") {
    const auto dir = unique_temp_dir("direct argv roundtrip");
    const auto script = dir / "argv echo.py";
    const auto output = dir / "direct argv.txt";
    write_argv_echo_script(script);

    std::vector<std::string> argv = {test_python_command(), path_for_config(script), path_for_config(output)};
    const auto expected = roundtrip_arguments();
    argv.insert(argv.end(), expected.begin(), expected.end());

    CHECK(ICARION::setup::detail::run_process(argv) == 0);
    CHECK(read_lines(output) == expected);
}

TEST_CASE("FieldSolver preprocessor reports missing executable as launch failure", "[fieldsolver][preprocessor]") {
    const auto dir = unique_temp_dir("missing executable");
    write_spec(dir);
    const auto config = dir / "config.json";
    write_config(config, geometry_entry(dir / "does not exist"));

    CHECK_THROWS_WITH(
        FieldSolverPreprocessor::run_from_simulation_config(config),
        ContainsSubstring("Failed to launch child process command"));
}

TEST_CASE("FieldSolver preprocessor propagates child exit codes distinctly", "[fieldsolver][preprocessor]") {
    const auto dir = unique_temp_dir("child exits");
    write_spec(dir);
    const auto config7 = dir / "config7.json";
    const auto marker7 = dir / "exit7.txt";
    const auto exit7 = write_python_builder(dir / "exit7.py", marker7, 7);
    write_config(config7, geometry_entry(exit7));

    CHECK_THROWS_WITH(
        FieldSolverPreprocessor::run_from_simulation_config(config7),
        ContainsSubstring("FieldSolver geometry build failed"));
    CHECK(std::filesystem::exists(marker7));

    const auto config127 = dir / "config127.json";
    const auto marker127 = dir / "exit127.txt";
    const auto exit127 = write_python_builder(dir / "exit127.py", marker127, 127);
    write_config(config127, geometry_entry(exit127));

    try {
        FieldSolverPreprocessor::run_from_simulation_config(config127);
        FAIL("expected child exit 127 to fail");
    } catch (const std::runtime_error& error) {
        CHECK(std::string(error.what()).find("FieldSolver geometry build failed") != std::string::npos);
        CHECK(std::string(error.what()).find("Failed to launch") == std::string::npos);
    }
    CHECK(std::filesystem::exists(marker127));
}

TEST_CASE("FieldSolver preprocessor preserves arguments containing spaces", "[fieldsolver][preprocessor]") {
    const auto dir = unique_temp_dir("arguments with spaces");
    write_spec(dir);
    const auto marker = dir / "argv marker.txt";
    const auto tool = write_python_builder(dir / "builder tool.py", marker);
    const auto config = dir / "config with spaces.json";
    write_config(config, geometry_entry(tool));

    FieldSolverPreprocessor::run_from_simulation_config(config);

    const auto argv = read_text(marker);
    CHECK(argv.find("spec file.json") != std::string::npos);
    CHECK(argv.find("mesh output.msh") != std::string::npos);
    CHECK(argv.find("geometry output.json") != std::string::npos);
}

#ifdef _WIN32
TEST_CASE("FieldSolver preprocessor runs installed py builder with default python", "[fieldsolver][preprocessor]") {
    const auto dir = unique_temp_dir("installed py default python");
    write_spec(dir);
    const auto marker = dir / "installed py marker.txt";
    std::vector<wchar_t> buffer(32768, L'\0');
    const DWORD length = GetModuleFileNameW(nullptr, buffer.data(), static_cast<DWORD>(buffer.size()));
    REQUIRE(length > 0);
    buffer.resize(length);
    const auto exe_dir = std::filesystem::path(buffer.begin(), buffer.end()).parent_path();
    const auto installed_tool = exe_dir.parent_path()
        / "share" / "icarion" / "tools" / "fieldsolver_geometry_build.py";
    const auto old_tool = installed_tool.parent_path() / "fieldsolver_geometry_build.py.test-backup";
    std::filesystem::create_directories(installed_tool.parent_path());
    if (std::filesystem::exists(installed_tool)) {
        std::filesystem::rename(installed_tool, old_tool);
    }
    write_python_builder(installed_tool, marker);
    const auto cleanup = [&]() {
        std::filesystem::remove(installed_tool);
        if (std::filesystem::exists(old_tool)) {
            std::filesystem::rename(old_tool, installed_tool);
        }
    };
    const auto config = dir / "config.json";
    write_config(config, geometry_entry({}));

    _putenv_s("ICARION_PYTHON", "");
    _putenv_s("ICARION_FIELDSOLVER_GEOMETRY_BUILDER", "");
    try {
        FieldSolverPreprocessor::run_from_simulation_config(config);
        cleanup();
    } catch (...) {
        cleanup();
        throw;
    }
    CHECK(std::filesystem::exists(marker));
}
#endif

TEST_CASE("FieldSolver preprocessor supports explicit py tool with relative configured Python", "[fieldsolver][preprocessor]") {
    const auto dir = unique_temp_dir("relative python");
    write_spec(dir);
    const auto tool_marker = dir / "tool marker.txt";
    const auto python_marker = dir / "python marker.txt";
    const auto tool = write_python_builder(dir / "tools" / "builder.py", tool_marker);
#ifdef _WIN32
    write_text(dir / "bin" / "python wrapper.cmd",
        "@echo off\r\n"
        ">" + std::string("\"") + path_for_config(python_marker) + "\" echo used\r\n"
        "\"" + test_python_command() + "\" %*\r\n");
    const auto python_wrapper = "bin/python wrapper.cmd";
#else
    write_text(dir / "bin" / "python wrapper.py",
        "#!/usr/bin/env python3\n"
        "import pathlib, subprocess, sys\n"
        "pathlib.Path('" + path_for_config(python_marker) + "').write_text('used', encoding='utf-8')\n"
        "raise SystemExit(subprocess.run([sys.executable] + sys.argv[1:]).returncode)\n");
    make_executable(dir / "bin" / "python wrapper.py");
    const auto python_wrapper = "bin/python wrapper.py";
#endif
    const auto config = dir / "config.json";
    write_config(config, geometry_entry(tool, std::string("        \"python_executable\": \"") + python_wrapper + "\""));

    FieldSolverPreprocessor::run_from_simulation_config(config);

    CHECK(std::filesystem::exists(tool_marker));
    CHECK(std::filesystem::exists(python_marker));
}

TEST_CASE("FieldSolver preprocessor honors environment-selected builder", "[fieldsolver][preprocessor]") {
    const auto dir = unique_temp_dir("environment builder");
    write_spec(dir);
    const auto marker = dir / "env marker.txt";
    const auto tool = write_python_builder(dir / "env builder.py", marker);
    const auto config = dir / "config.json";
    write_config(config, geometry_entry({}));

#ifdef _WIN32
    _putenv_s("ICARION_FIELDSOLVER_GEOMETRY_BUILDER", tool.string().c_str());
#else
    setenv("ICARION_FIELDSOLVER_GEOMETRY_BUILDER", tool.string().c_str(), 1);
#endif
    FieldSolverPreprocessor::run_from_simulation_config(config);
#ifdef _WIN32
    _putenv_s("ICARION_FIELDSOLVER_GEOMETRY_BUILDER", "");
#else
    unsetenv("ICARION_FIELDSOLVER_GEOMETRY_BUILDER");
#endif
    CHECK(std::filesystem::exists(marker));
}

#ifndef _WIN32
TEST_CASE("FieldSolver preprocessor discovers builder next to running executable", "[fieldsolver][preprocessor]") {
    const auto dir = unique_temp_dir("install tree builder");
    write_spec(dir);
    const auto marker = dir / "install tree marker.txt";
    std::vector<char> buffer(4096, '\0');
    const auto length = readlink("/proc/self/exe", buffer.data(), buffer.size() - 1);
    REQUIRE(length > 0);
    const auto exe_dir = std::filesystem::path(std::string(buffer.data(), static_cast<std::size_t>(length))).parent_path();
    const auto builder = exe_dir / "icarion-fieldsolver-geometry-build";
    const auto old_builder = exe_dir / "icarion-fieldsolver-geometry-build.test-backup";
    if (std::filesystem::exists(builder)) {
        std::filesystem::rename(builder, old_builder);
    }
    write_python_builder(builder, marker);
    const auto cleanup = [&]() {
        std::filesystem::remove(builder);
        if (std::filesystem::exists(old_builder)) {
            std::filesystem::rename(old_builder, builder);
        }
    };
    const auto config = dir / "config.json";
    write_config(config, geometry_entry({}));

    try {
        FieldSolverPreprocessor::run_from_simulation_config(config);
        cleanup();
    } catch (...) {
        cleanup();
        throw;
    }
    CHECK(std::filesystem::exists(marker));
}
#endif
