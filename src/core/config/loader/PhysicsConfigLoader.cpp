// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "PhysicsConfigLoader.h"

#include <filesystem>

namespace ICARION::config {

namespace {

std::filesystem::path resolve_relative_path(
    const std::string& value,
    const std::filesystem::path& base_path
) {
    std::filesystem::path path(value);
    if (path.is_absolute() || base_path.empty()) {
        return path.lexically_normal();
    }
    return (base_path / path).lexically_normal();
}

void parse_gr_hss_config(
    const Json::Value& json,
    const std::filesystem::path& base_path,
    PhysicsConfig& config
) {
    if (!json.isObject()) {
        throw std::runtime_error("physics.gr_hss must be an object");
    }
    for (const auto& key : json.getMemberNames()) {
        if (key != "vdw_parameter_set" && key != "neutral_geometries_file") {
            throw std::runtime_error("Unknown physics.gr_hss property: " + key);
        }
    }

    if (json.isMember("neutral_geometries_file")) {
        if (!json["neutral_geometries_file"].isString() ||
            json["neutral_geometries_file"].asString().empty()) {
            throw std::runtime_error(
                "physics.gr_hss.neutral_geometries_file must be a non-empty string");
        }
        config.gr_hss_neutral_geometries_file = resolve_relative_path(
            json["neutral_geometries_file"].asString(), base_path).string();
    }

    if (!json.isMember("vdw_parameter_set")) {
        return;
    }
    const auto& selection = json["vdw_parameter_set"];
    if (!selection.isObject()) {
        throw std::runtime_error(
            "physics.gr_hss.vdw_parameter_set must be an object");
    }
    for (const auto& key : selection.getMemberNames()) {
        if (key != "builtin" && key != "file" && key != "inline") {
            throw std::runtime_error(
                "Unknown physics.gr_hss.vdw_parameter_set property: " + key);
        }
    }
    const int selections = static_cast<int>(selection.isMember("builtin")) +
        static_cast<int>(selection.isMember("file")) +
        static_cast<int>(selection.isMember("inline"));
    if (selections != 1) {
        throw std::runtime_error(
            "physics.gr_hss.vdw_parameter_set requires exactly one of "
            "'builtin', 'file', or 'inline'");
    }

    auto& spec = config.gr_hss_vdw_parameter_set;
    if (selection.isMember("builtin")) {
        if (!selection["builtin"].isString() ||
            selection["builtin"].asString().empty()) {
            throw std::runtime_error(
                "physics.gr_hss.vdw_parameter_set.builtin must be a non-empty string");
        }
        spec.source = physics::GrHssVdwParameterSource::Builtin;
        spec.builtin_id = selection["builtin"].asString();
    } else if (selection.isMember("file")) {
        if (!selection["file"].isString() ||
            selection["file"].asString().empty()) {
            throw std::runtime_error(
                "physics.gr_hss.vdw_parameter_set.file must be a non-empty string");
        }
        spec.source = physics::GrHssVdwParameterSource::File;
        spec.file = resolve_relative_path(
            selection["file"].asString(), base_path);
    } else {
        if (!selection["inline"].isObject()) {
            throw std::runtime_error(
                "physics.gr_hss.vdw_parameter_set.inline must be an object");
        }
        spec.source = physics::GrHssVdwParameterSource::Inline;
        spec.inline_document = selection["inline"];
    }
}

} // namespace

PhysicsConfig PhysicsConfigLoader::load(
    const Json::Value& json,
    const std::filesystem::path& base_path
) {
    PhysicsConfig config;
    
    // Collision model (required)
    if (json.isMember("collision_model")) {
        std::string model_str = json["collision_model"].asString();
        config.collision_model = EnumMapper::parse_collision_model(model_str);
        config.collision_model_input_token = model_str;
        config.collision_model_used_legacy_alias =
            EnumMapper::is_legacy_collision_model_alias(model_str);
    } else {
        throw std::runtime_error("Missing required 'collision_model' in physics section");
    }
    
    // Feature flags
    if (json.isMember("enable_reactions") && json["enable_reactions"].isBool()) {
        config.enable_reactions = json["enable_reactions"].asBool();
    }

    if (json.isMember("enable_space_charge")) {
        if (!json["enable_space_charge"].isBool())
            throw std::runtime_error("enable_space_charge must be boolean");
        config.enable_space_charge = json["enable_space_charge"].asBool();
    }

    if (json.isMember("enable_space_charge_gpu")) {
        if (!json["enable_space_charge_gpu"].isBool())
            throw std::runtime_error("enable_space_charge_gpu must be boolean");
        config.enable_space_charge_gpu = json["enable_space_charge_gpu"].asBool();
    }
    if (json.isMember("space_charge_model")) {
        if (!json["space_charge_model"].isString())
            throw std::runtime_error("space_charge_model must be a string");
        config.space_charge_model_type = EnumMapper::parse_space_charge_model(json["space_charge_model"].asString());
    }
    for (const auto* name : {"space_charge_grid_nodes", "space_charge_max_iterations"}) {
        if (!json.isMember(name))
            continue;
        if (!json[name].isInt())
            throw std::runtime_error(std::string(name) + " must be an integer");
        if (std::string(name) == "space_charge_grid_nodes")
            config.space_charge_grid_nodes = json[name].asInt();
        else
            config.space_charge_max_iterations = json[name].asInt();
    }
    if (json.isMember("space_charge_relative_tolerance")) {
        if (!json["space_charge_relative_tolerance"].isNumeric())
            throw std::runtime_error("space_charge_relative_tolerance must be numeric");
        config.space_charge_relative_tolerance = json["space_charge_relative_tolerance"].asDouble();
    }
    if (json.isMember("space_charge_fieldsolver_config")) {
        if (!json["space_charge_fieldsolver_config"].isString() ||
            json["space_charge_fieldsolver_config"].asString().empty())
            throw std::runtime_error("space_charge_fieldsolver_config must be a non-empty path");
        config.space_charge_fieldsolver_config = resolve_relative_path(
            json["space_charge_fieldsolver_config"].asString(), base_path).string();
    }
    for (const auto& key : json.getMemberNames()) {
        if ((key.rfind("space_charge", 0) == 0) && key != "space_charge_model" &&
            key != "space_charge_grid_nodes" && key != "space_charge_relative_tolerance" &&
            key != "space_charge_max_iterations" && key != "space_charge_fieldsolver_config")
            throw std::runtime_error("Unknown physics space-charge property: " + key);
    }
    const auto sc_validation = config.validate_space_charge();
    if (!sc_validation.valid)
        throw std::runtime_error("Invalid or unsupported space-charge configuration");
    // Stochastic collision event handling
    if (json.isMember("collision_multi_event_mode") && json["collision_multi_event_mode"].isBool()) {
        config.collision_multi_event_mode = json["collision_multi_event_mode"].asBool();
    }
    if (json.isMember("collision_max_events_per_step") && json["collision_max_events_per_step"].isInt()) {
        config.collision_max_events_per_step = json["collision_max_events_per_step"].asInt();
    }
    if (json.isMember("collision_subcycles_per_step") && json["collision_subcycles_per_step"].isInt()) {
        config.collision_subcycles_per_step = json["collision_subcycles_per_step"].asInt();
    }
    if (json.isMember("gr_hss")) {
        parse_gr_hss_config(json["gr_hss"], base_path, config);
    }
    if (json.isMember("ipm_orientation_mode") && json["ipm_orientation_mode"].isString()) {
        config.ipm_orientation_mode_type = EnumMapper::parse_ipm_orientation_mode(json["ipm_orientation_mode"].asString());
    }
    if (json.isMember("ipm_fixed_orientation_index") && json["ipm_fixed_orientation_index"].isInt()) {
        config.ipm_fixed_orientation_index = json["ipm_fixed_orientation_index"].asInt();
    }
    if (json.isMember("ipm_energy_accommodation")) {
        throw std::runtime_error(
            "physics.ipm_energy_accommodation has been removed "
            "because inelastic accommodation is not implemented in the runtime collision dynamics");
    }
    if (json.isMember("ipm_vrel_log_prefix") && json["ipm_vrel_log_prefix"].isString()) {
        config.ipm_vrel_log_prefix = json["ipm_vrel_log_prefix"].asString();
    }
    if (json.isMember("ipm_momentum_log_prefix") && json["ipm_momentum_log_prefix"].isString()) {
        config.ipm_momentum_log_prefix = json["ipm_momentum_log_prefix"].asString();
    }
    
    // Thermalization
    if (json.isMember("enable_ou_thermalization") && json["enable_ou_thermalization"].isBool()) {
        config.enable_ou_thermalization = json["enable_ou_thermalization"].asBool();
    }
    
    if (json.isMember("force_ou_for_stochastic") && json["force_ou_for_stochastic"].isBool()) {
        config.force_ou_for_stochastic = json["force_ou_for_stochastic"].asBool();
    }
    
    // Validate
    config.validate();

    config.space_charge_model = EnumMapper::space_charge_model_to_string(config.space_charge_model_type);
    config.ipm_orientation_mode = EnumMapper::ipm_orientation_mode_to_string(config.ipm_orientation_mode_type);

    return config;
}

} // namespace ICARION::config
