// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
//
// Standalone FieldSolver: load one public config, solve it, and write every
// configured Cartesian runtime map and native diagnostic output.
#include "fieldsolver/app/FieldSolverRunner.h"
#include "fieldsolver/config/FieldSolverConfigLoader.h"

#include <exception>
#include <iostream>
#include <string>

namespace {

void print_usage() {
    std::cout << "Usage: fieldsolver --config FILE\n";
}

} // namespace

int main(int argc, char** argv) {
    std::string config_path;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        if (argument == "--config" && i + 1 < argc) {
            config_path = argv[++i];
        } else if (argument == "--help" || argument == "-h") {
            print_usage();
            return 0;
        } else {
            std::cerr << "Unknown or incomplete argument: " << argument << '\n';
            print_usage();
            return 2;
        }
    }
    if (config_path.empty()) {
        print_usage();
        return 2;
    }

    try {
        const auto config = ICARION::fieldsolver::FieldSolverConfigLoader::load(config_path);
        const auto result = ICARION::fieldsolver::run_fieldsolver(config);
        for (const auto& output : result.written_outputs) {
            std::cout << "Wrote " << output.string() << '\n';
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "FieldSolver failed: " << error.what() << '\n';
        return 1;
    }
}
