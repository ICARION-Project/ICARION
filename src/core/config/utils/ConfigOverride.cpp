// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "ConfigOverride.h"
#include "../conversion/EnumMapper.h"
#include <iostream>
#include <algorithm>
#include <filesystem>
#include <type_traits>

namespace ICARION::config {

namespace {
const char* database_key(const std::string& key) {
    if (key == "species_database" || key == "database.species") return "species_database";
    if (key == "reaction_database" || key == "database.reactions") return "reaction_database";
    return nullptr;
}

std::map<std::string, std::string> database_selections(
    const std::map<std::string, std::string>& overrides) {
    std::map<std::string, std::string> selections;
    for (const auto& [key, value] : overrides) {
        if (const auto* name = database_key(key)) {
            if (value.empty()) throw std::runtime_error("Database override path must not be empty");
            // CLI paths retain working-directory semantics, independent of path_base.
            selections[name] = std::filesystem::absolute(value).lexically_normal().string();
        }
    }
    return selections;
}
} // namespace

void ConfigOverride::apply_database_selection(Json::Value& root,
    const std::map<std::string, std::string>& overrides) {
    for (const auto& [key, value] : database_selections(overrides)) root[key] = value;
}

void ConfigOverride::apply(FullConfig& config, const std::map<std::string, std::string>& overrides,
                           Json::Value* snapshot) {
    if (overrides.empty()) {
        return;
    }
    
    // A loaded configuration must never be relabelled with different database inputs.
    for (const auto& [key, value] : database_selections(overrides)) {
        const auto& loaded = key == "species_database" ? config.species_database_path
                                                      : config.reaction_database_path;
        if (loaded != value)
            throw std::runtime_error("Database overrides must be selected through ConfigLoader before loading");
    }

    // Record a value in the input snapshot at the same point it is applied.
    // The branch below owns both the accepted key/alias and its canonical path.
    const auto record = [snapshot](const std::string& path, const auto& value) {
        if (snapshot) {
            auto* node = snapshot;
            size_t start = 0;
            for (size_t dot; (dot = path.find('.', start)) != std::string::npos;) {
                node = &(*node)[path.substr(start, dot - start)];
                start = dot + 1;
            }
            if constexpr (std::is_integral_v<std::decay_t<decltype(value)>> &&
                          std::is_unsigned_v<std::decay_t<decltype(value)>> &&
                          !std::is_same_v<std::decay_t<decltype(value)>, bool>)
                (*node)[path.substr(start)] = Json::UInt64(value);
            else
                (*node)[path.substr(start)] = value;
        }
        return value;
    };

    std::cout << "[ConfigOverride] Applying " << overrides.size() << " override(s):\n";
    
    for (const auto& [key, value] : overrides) {
        std::cout << "  " << key << " = " << value << "\n";
        
        // === Simulation section ===
        if (key == "simulation.dt_s" || key == "simulation.timestep") {
            config.simulation.dt_s = record("simulation.dt_s", parse_double(value, key));
        }
        else if (key == "simulation.total_time_s" || key == "simulation.total_time") {
            config.simulation.total_time_s = record("simulation.total_time_s", parse_double(value, key));
        }
        else if (key == "simulation.write_interval") {
            config.simulation.write_interval = record("simulation.write_interval", parse_int(value, key));
        }
        else if (key == "simulation.rng_seed" || key == "simulation.seed") {
            config.simulation.rng_seed = record("simulation.rng_seed", parse_uint(value, key));
        }
        else if (key == "simulation.integrator") {
            config.simulation.integrator = record("simulation.integrator", value);
        }
        else if (key == "simulation.rk45_min_step_s") {
            config.simulation.rk45_min_step_s = record("simulation.rk45_min_step_s", parse_double(value, key));
        }
        else if (key == "simulation.enable_gpu") {
            config.simulation.enable_gpu = record("simulation.enable_gpu", parse_bool(value, key));
        }
        else if (key == "simulation.enable_openmp") {
            config.simulation.enable_openmp = record("simulation.enable_openmp", parse_bool(value, key));
        }
        
        // === Physics section ===
        else if (key == "physics.collision_model") {
            config.physics.collision_model = EnumMapper::parse_collision_model(record("physics.collision_model", value));
            config.physics.collision_model_input_token = value;
            config.physics.collision_model_used_legacy_alias =
                EnumMapper::is_legacy_collision_model_alias(value);
        }
        else if (key == "physics.enable_reactions") {
            config.physics.enable_reactions = record("physics.enable_reactions", parse_bool(value, key));
        }
        else if (key == "physics.enable_space_charge") {
            config.physics.enable_space_charge = record("physics.enable_space_charge", parse_bool(value, key));
        }
        else if (key == "physics.enable_space_charge_gpu") {
            config.physics.enable_space_charge_gpu = record("physics.enable_space_charge_gpu", parse_bool(value, key));
        }
        else if (key == "physics.space_charge_model") {
            config.physics.space_charge_model_type = EnumMapper::parse_space_charge_model(record("physics.space_charge_model", value));
            config.physics.space_charge_model =
                EnumMapper::space_charge_model_to_string(config.physics.space_charge_model_type);
        }
        else if (key == "physics.enable_ou_thermalization") {
            config.physics.enable_ou_thermalization = record("physics.enable_ou_thermalization", parse_bool(value, key));
        }
        else if (key == "physics.collision_time_centered" ||
                 key == "physics.collision_time_randomized") {
            throw std::runtime_error("Config override '" + key +
                                     "' was removed before v1.1.0; use collision subcycling controls instead.");
        }
        else if (key == "physics.collision_multi_event_mode") {
            config.physics.collision_multi_event_mode = record("physics.collision_multi_event_mode", parse_bool(value, key));
        }
        else if (key == "physics.collision_max_events_per_step") {
            config.physics.collision_max_events_per_step = record("physics.collision_max_events_per_step", parse_int(value, key));
        }
        else if (key == "physics.collision_subcycles_per_step") {
            config.physics.collision_subcycles_per_step = record("physics.collision_subcycles_per_step", parse_int(value, key));
        }
        else if (key == "physics.ipm_orientation_mode") {
            config.physics.ipm_orientation_mode_type = EnumMapper::parse_ipm_orientation_mode(record("physics.ipm_orientation_mode", value));
            config.physics.ipm_orientation_mode =
                EnumMapper::ipm_orientation_mode_to_string(config.physics.ipm_orientation_mode_type);
        }
        else if (key == "physics.ipm_fixed_orientation_index") {
            config.physics.ipm_fixed_orientation_index = record("physics.ipm_fixed_orientation_index", parse_int(value, key));
        }
        else if (key == "physics.ipm_vrel_log_prefix") {
            config.physics.ipm_vrel_log_prefix = record("physics.ipm_vrel_log_prefix", value);
        }
        else if (key == "physics.ipm_momentum_log_prefix") {
            config.physics.ipm_momentum_log_prefix = record("physics.ipm_momentum_log_prefix", value);
        }
        
        // === Output section ===
        else if (key == "output.folder") {
            config.output.folder = record("output.folder", value);
        }
        else if (key == "output.trajectory_file" || key == "output.file") {
            config.output.trajectory_file = record("output.trajectory_file", value);
        }
        else if (key == "output.trajectory_mode") {
            config.output.trajectory_mode = record("output.trajectory_mode", value);
        }
        else if (key == "output.print_progress") {
            config.output.print_progress = record("output.print_progress", parse_bool(value, key));
        }
        else if (key == "output.space_charge_energy") {
            config.output.space_charge_energy = record("output.space_charge_energy", parse_bool(value, key));
        }
        else if (key == "output.buffer_byte_cap") {
            config.output.buffer_byte_cap = record("output.buffer_byte_cap", static_cast<size_t>(parse_uint64(value, key)));
        }
        else if (key == "output.deep_analysis.mode" || key == "output.deep_analysis_mode") {
            if (snapshot) (*snapshot)["output"].removeMember("deep_analysis_mode");
            config.output.deep_analysis.mode_type = EnumMapper::parse_deep_analysis_mode(record("output.deep_analysis.mode", value));
            config.output.deep_analysis.mode =
                EnumMapper::deep_analysis_mode_to_string(config.output.deep_analysis.mode_type);
        }
        
        // Database selections were consumed before loading; leave the loaded state intact.
        else if (const auto* name = database_key(key)) {
            if (snapshot) (*snapshot)[name] = name == std::string("species_database")
                ? config.species_database_path : config.reaction_database_path;
            continue;
        }

        // === Unknown key ===
        else {
            std::cerr << "  Warning: Unknown config key '" << key << "' - ignored\n";
        }
    }
    
    std::cout << "[ConfigOverride] Overrides applied successfully\n";
}

// === Helper functions ===

double ConfigOverride::parse_double(const std::string& value, const std::string& key) {
    try {
        return std::stod(value);
    } catch (const std::exception& e) {
        throw std::runtime_error("Invalid double value for '" + key + "': " + value);
    }
}

int ConfigOverride::parse_int(const std::string& value, const std::string& key) {
    try {
        return std::stoi(value);
    } catch (const std::exception& e) {
        throw std::runtime_error("Invalid int value for '" + key + "': " + value);
    }
}

unsigned int ConfigOverride::parse_uint(const std::string& value, const std::string& key) {
    try {
        long val = std::stol(value);
        if (val < 0) {
            throw std::runtime_error("Negative value not allowed");
        }
        return static_cast<unsigned int>(val);
    } catch (const std::exception& e) {
        throw std::runtime_error("Invalid unsigned int value for '" + key + "': " + value);
    }
}

uint64_t ConfigOverride::parse_uint64(const std::string& value, const std::string& key) {
    try {
        long long val = std::stoll(value);
        if (val < 0) {
            throw std::runtime_error("Negative value not allowed");
        }
        return static_cast<uint64_t>(val);
    } catch (const std::exception& e) {
        throw std::runtime_error("Invalid uint64 value for '" + key + "': " + value);
    }
}

bool ConfigOverride::parse_bool(const std::string& value, const std::string& key) {
    std::string lower = value;
    std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
    
    if (lower == "true" || lower == "1" || lower == "yes" || lower == "on") {
        return true;
    } else if (lower == "false" || lower == "0" || lower == "no" || lower == "off") {
        return false;
    } else {
        throw std::runtime_error("Invalid bool value for '" + key + "': " + value + 
                                " (expected: true/false, yes/no, on/off, 1/0)");
    }
}

} // namespace ICARION::config
