// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "DomainConfigLoader.h"
#include "WaveformLoader.h"
#include "../conversion/UnitConverter.h"
#include "core/log/Logger.h"
#include "utils/constants.h"
#include <stdexcept>
#include <iostream>

namespace {

void require_single_source(bool has_first,
                           const char* first_name,
                           bool has_second,
                           const char* second_name,
                           const char* context) {
    if (has_first && has_second) {
        throw std::runtime_error(
            std::string(context) + " must have a single source of truth: use either " +
            first_name + " or " + second_name + ", not both");
    }
}

bool has_ac_dipolar_definition(const Json::Value& ac_json) {
    if (!ac_json.isObject()) {
        return false;
    }
    return ac_json.isMember("dipolar_excitation") || ac_json.isMember("x") || ac_json.isMember("y");
}

}  // namespace

namespace ICARION::config {

DomainConfig DomainConfigLoader::load(
    const Json::Value& json, 
    const std::string& default_integrator,
    const std::map<std::string, Waveform>& global_waveforms
) {
    DomainConfig config;
    
    // === Identification ===
    if (json.isMember("name") && json["name"].isString()) {
        config.name = json["name"].asString();
    } else {
        throw std::runtime_error("Domain missing required 'name' field");
    }
    
    if (json.isMember("instrument") && json["instrument"].isString()) {
        std::string instr_str = json["instrument"].asString();
        config.instrument = EnumMapper::parse_instrument(instr_str);
    } else {
        throw std::runtime_error("Domain '" + config.name + "' missing required 'instrument' field");
    }
    
    // === Geometry ===
    if (json.isMember("geometry")) {
        config.geometry = load_geometry(json["geometry"]);
    } else {
        throw std::runtime_error("Domain '" + config.name + "' missing required 'geometry' section");
    }
    
    // === Environment ===
    if (json.isMember("env") || json.isMember("environment")) {
        // Support both "env" (new) and "environment" (legacy)
        const Json::Value& env_json = json.isMember("env") ? json["env"] : json["environment"];
        config.environment = load_environment(env_json, global_waveforms);
    } else {
        throw std::runtime_error("Domain '" + config.name + "' missing required 'env' section");
    }
    
    // === Fields ===
    if (json.isMember("fields")) {
        config.fields = load_fields(json["fields"], global_waveforms, config.geometry, config.environment);
    }
    // Fields are optional (e.g., pure drift with only gas flow)
    
    // === Boundary ===
    if (json.isMember("boundary")) {
        config.boundary = load_boundary(json["boundary"], config.environment.temperature_K);
    }
    if(config.fields.rf.reference_radius_m && config.instrument!=Instrument::IMS &&
       config.instrument!=Instrument::TWIMS)
        throw std::runtime_error("RF reference_radius_m currently requires IMS/TWIMS");
    // Boundary actions are optional (default: absorption)
    
    // === Solver ===
    // Use domain-specific integrator if provided, otherwise fall back to global simulation.integrator
    std::string solver_str = default_integrator;  // Start with global default
    if (json.isMember("integrator") && json["integrator"].isString()) {
        solver_str = json["integrator"].asString();  // Override with domain-specific
    }
    config.solver = EnumMapper::parse_solver(solver_str);
    
    // === Coordinate transforms (future/multi-domain) ===
    // For now, keep identity transforms
    
    return config;
}

GeometryConfig DomainConfigLoader::load_geometry(const Json::Value& json) {
    GeometryConfig geom;
    
    // Basic dimensions
    if (json.isMember("length_m") && json["length_m"].isNumeric()) {
        geom.length_m = json["length_m"].asDouble();
    }
    
    if (json.isMember("radius_m") && json["radius_m"].isNumeric()) {
        geom.radius_m = json["radius_m"].asDouble();
    }
    
    // Orbitrap-specific
    if (json.isMember("radius_in_m") && json["radius_in_m"].isNumeric()) {
        geom.radius_in_m = json["radius_in_m"].asDouble();
    }
    
    if (json.isMember("radius_out_m") && json["radius_out_m"].isNumeric()) {
        geom.radius_out_m = json["radius_out_m"].asDouble();
    }
    
    if (json.isMember("radius_char_m") && json["radius_char_m"].isNumeric()) {
        geom.radius_char_m = json["radius_char_m"].asDouble();
    }
    
    // Multi-domain specific
    if (json.isMember("acc_length_m") && json["acc_length_m"].isNumeric()) {
        geom.acc_length_m = json["acc_length_m"].asDouble();
    }
    
    if (json.isMember("end_aperture_m") && json["end_aperture_m"].isNumeric()) {
        geom.end_aperture_m = json["end_aperture_m"].asDouble();
    }
    
    // Origin
    if (json.isMember("origin_m")) {
        geom.origin_m = load_vec3(json["origin_m"]);
    }
    
    return geom;
}

EnvironmentConfig DomainConfigLoader::load_environment(
    const Json::Value& json,
    const std::map<std::string, Waveform>& global_waveforms
) {
    EnvironmentConfig env;
    bool gas_velocity_explicit = false;
    
    // Pressure
    if (json.isMember("pressure_Pa")) {
        try {
            env.pressure_Pa_waveform = WaveformLoader::load_value_or_waveform(
                json["pressure_Pa"],
                {},  // no local environment waveform library
                global_waveforms
            );
            env.pressure_Pa = env.pressure_Pa_waveform.evaluate(0.0, global_waveforms);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load environment pressure_Pa: ") + e.what());
        }
    }
    
    // Temperature
    if (json.isMember("temperature_K") && json["temperature_K"].isNumeric()) {
        env.temperature_K = json["temperature_K"].asDouble();
    }
    
    // Gas species
    if (json.isMember("gas_species")) {
        if (!json["gas_species"].isString())
            throw std::runtime_error("gas_species must be a string");
        env.gas_species = json["gas_species"].asString();
    }

    // Gas mixture
    if (json.isMember("gas_mixture")) {
        if (!json["gas_mixture"].isArray())
            throw std::runtime_error("gas_mixture must be an array");
        for (const auto& comp_json : json["gas_mixture"]) {
            if (!comp_json.isObject() || !comp_json["species"].isString() ||
                !comp_json["mole_fraction"].isNumeric())
                throw std::runtime_error("gas_mixture requires species and numeric mole_fraction");
            for (const char* flag : {"participates_in_collisions", "participates_in_reactions"})
                if (comp_json.isMember(flag) && !comp_json[flag].isBool())
                    throw std::runtime_error(std::string("Gas mixture flag must be boolean: ") + flag);
            GasMixtureComponent comp;
            if (comp_json.isMember("species") && comp_json["species"].isString()) {
                comp.species = comp_json["species"].asString();
            }
            if (comp_json.isMember("mole_fraction") && comp_json["mole_fraction"].isNumeric()) {
                comp.mole_fraction = comp_json["mole_fraction"].asDouble();
            }
            if (comp_json.isMember("cross_section_m2") && comp_json["cross_section_m2"].isNumeric()) {
                comp.cross_section_m2 = comp_json["cross_section_m2"].asDouble();
            }
            if (comp_json.isMember("polarizability_m3") && comp_json["polarizability_m3"].isNumeric()) {
                comp.polarizability_m3 = comp_json["polarizability_m3"].asDouble();
            }
            if (comp_json.isMember("participates_in_collisions") && comp_json["participates_in_collisions"].isBool()) {
                comp.participates_in_collisions = comp_json["participates_in_collisions"].asBool();
            }
            if (comp_json.isMember("participates_in_reactions") && comp_json["participates_in_reactions"].isBool()) {
                comp.participates_in_reactions = comp_json["participates_in_reactions"].asBool();
            }
            if (!EnvironmentConfig::supports_gas(comp.species, true) && comp.is_reaction_reservoir() &&
                (!comp_json["participates_in_collisions"].isBool() ||
                 !comp_json["participates_in_reactions"].isBool()))
                throw std::runtime_error("A reaction-only reservoir must explicitly set both participation flags");
            env.gas_mixture.push_back(comp);
        }
    }
    
    // Gas velocity
    if (json.isMember("gas_velocity_m_s")) {
        env.gas_velocity_m_s = load_vec3(json["gas_velocity_m_s"]);
        gas_velocity_explicit = true;
    }

    if (json.isMember("flow_model") && json["flow_model"].isString()) {
        env.flow_model = EnvironmentConfig::parse_flow_model(json["flow_model"].asString());
    }
    if (json.isMember("axial_flow_velocity_m_s") && json["axial_flow_velocity_m_s"].isNumeric()) {
        env.axial_flow_velocity_m_s = json["axial_flow_velocity_m_s"].asDouble();
    }
    if (json.isMember("axial_flow_max_velocity_m_s") && json["axial_flow_max_velocity_m_s"].isNumeric()) {
        env.axial_flow_max_velocity_m_s = json["axial_flow_max_velocity_m_s"].asDouble();
    }
    if (json.isMember("flow_parameters") && json["flow_parameters"].isObject()) {
        const auto& flow = json["flow_parameters"];
        if (flow.isMember("axial_flow_velocity_m_s") && flow["axial_flow_velocity_m_s"].isNumeric()) {
            env.axial_flow_velocity_m_s = flow["axial_flow_velocity_m_s"].asDouble();
        }
        if (flow.isMember("axial_flow_max_velocity_m_s") && flow["axial_flow_max_velocity_m_s"].isNumeric()) {
            env.axial_flow_max_velocity_m_s = flow["axial_flow_max_velocity_m_s"].asDouble();
        }
    }

    // Collision handlers currently consume gas_velocity_m_s directly; keep it
    // synchronized for the common TIMS/flowtube flow models.
    if (!gas_velocity_explicit) {
        if (env.flow_model == FlowModelKind::AxialUniform) {
            env.gas_velocity_m_s = Vec3{0.0, 0.0, env.axial_flow_velocity_m_s};
        } else if (env.flow_model == FlowModelKind::AxialParabolic) {
            env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.5 * env.axial_flow_max_velocity_m_s};
        }
    }
    
    // Compute derived properties (density, mass, radius for mixture components)
    env.compute_derived_properties();
    
    return env;
}

FieldsConfig DomainConfigLoader::load_fields(const Json::Value& json, const std::map<std::string, Waveform>& global_waveforms, const GeometryConfig& geometry, const EnvironmentConfig& environment) {
    FieldsConfig fields;
    
    // v1.1: Load domain-local waveform library first (for @reference resolution)
    if (json.isMember("waveforms") && json["waveforms"].isObject()) {
        try {
            fields.waveform_library = WaveformLoader::load_library(json["waveforms"]);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load waveform library: ") + e.what());
        }
    }
    
    // DC fields (pass both local and global libraries, plus geometry for EN_Td→axial_V conversion)
    if (json.isMember("DC")) {
        fields.dc = load_dc_fields(json["DC"], fields.waveform_library, global_waveforms, geometry, environment);
    }
    
    // RF fields (pass both local and global libraries)
    if (json.isMember("RF")) {
        fields.rf = load_rf_fields(json["RF"], fields.waveform_library, global_waveforms);
    }
    
    // AC fields (pass both local and global libraries)
    const bool has_top_level_dipolar = json.isMember("dipolar_excitation");
    const bool has_nested_ac_dipolar =
        json.isMember("AC") && has_ac_dipolar_definition(json["AC"]);
    require_single_source(has_top_level_dipolar,
                          "fields.dipolar_excitation",
                          has_nested_ac_dipolar,
                          "fields.AC.dipolar_excitation/x/y",
                          "LQIT AC dipolar excitation");

    if (json.isMember("AC")) {
        fields.ac = load_ac_fields(json["AC"], fields.waveform_library, global_waveforms);
    }
    if (has_top_level_dipolar) {
        load_ac_dipolar_excitation(fields.ac, json["dipolar_excitation"], fields.waveform_library, global_waveforms);
    }

    if (json.isMember("TIMS") || json.isMember("tims")) {
        const Json::Value& tims_json = json.isMember("TIMS") ? json["TIMS"] : json["tims"];
        fields.tims = load_tims_fields(tims_json, fields.waveform_library, global_waveforms);
    }
    
    // Magnetic fields
    if (json.isMember("B") || json.isMember("magnetic")) {
        const Json::Value& mag_json = json.isMember("B") ? json["B"] : json["magnetic"];
        fields.magnetic = load_magnetic_fields(mag_json);
    }
    
    // Field arrays
    if (json.isMember("field_array_terms") && json["field_array_terms"].isArray()) {
        for (const auto& term_json : json["field_array_terms"]) {
            FieldsConfig::FieldArrayTerm term;
            
            // Required: file path
            if (term_json.isMember("file") && term_json["file"].isString()) {
                term.file = term_json["file"].asString();
            } else {
                throw std::runtime_error("field_array_term missing required 'file' field");
            }
            
            // Scale type (default: Constant)
            if (term_json.isMember("scale_type") && term_json["scale_type"].isString()) {
                std::string kind_str = term_json["scale_type"].asString();
                if (kind_str == "Constant") {
                    term.kind = FieldsConfig::FieldArrayTerm::ScaleKind::Constant;
                } else if (kind_str == "DC_Axial") {
                    term.kind = FieldsConfig::FieldArrayTerm::ScaleKind::DC_Axial;
                } else if (kind_str == "DC_Quad") {
                    term.kind = FieldsConfig::FieldArrayTerm::ScaleKind::DC_Quad;
                } else if (kind_str == "DC_Radial") {
                    term.kind = FieldsConfig::FieldArrayTerm::ScaleKind::DC_Radial;
                } else if (kind_str == "RF") {
                    term.kind = FieldsConfig::FieldArrayTerm::ScaleKind::RF;
                } else if (kind_str == "TWIMS") {
                    term.kind = FieldsConfig::FieldArrayTerm::ScaleKind::TWIMS;
                } else {
                    throw std::runtime_error("Unknown scale_type: " + kind_str);
                }
            }
            
            // Optional: scaling parameters
            if (term_json.isMember("constant_V") && term_json["constant_V"].isNumeric()) {
                term.constant = term_json["constant_V"].asDouble();
            }
            if (term_json.isMember("phase_rad") && term_json["phase_rad"].isNumeric()) {
                term.phase_rad = term_json["phase_rad"].asDouble();
            }
            if (term_json.isMember("frequency_Hz") && term_json["frequency_Hz"].isNumeric()) {
                term.frequency_Hz = term_json["frequency_Hz"].asDouble();
            }
            if (term_json.isMember("twims_amplitude_V") && term_json["twims_amplitude_V"].isNumeric()) {
                term.twims_amplitude_V = term_json["twims_amplitude_V"].asDouble();
            }
            if (term_json.isMember("twims_offset_V") && term_json["twims_offset_V"].isNumeric()) {
                term.twims_offset_V = term_json["twims_offset_V"].asDouble();
            }
            if (term_json.isMember("twims_frequency_Hz") && term_json["twims_frequency_Hz"].isNumeric()) {
                term.twims_frequency_Hz = term_json["twims_frequency_Hz"].asDouble();
            }
            if (term_json.isMember("twims_wavelength_m") && term_json["twims_wavelength_m"].isNumeric()) {
                term.twims_wavelength_m = term_json["twims_wavelength_m"].asDouble();
            }
            if (term_json.isMember("twims_electrode_position_m") && term_json["twims_electrode_position_m"].isNumeric()) {
                term.twims_electrode_position_m = term_json["twims_electrode_position_m"].asDouble();
            }
            if (term_json.isMember("twims_phase_rad") && term_json["twims_phase_rad"].isNumeric()) {
                term.twims_phase_rad = term_json["twims_phase_rad"].asDouble();
            }
            if (term_json.isMember("twims_waveform") && term_json["twims_waveform"].isString()) {
                const std::string waveform = term_json["twims_waveform"].asString();
                if (waveform == "sinusoidal") {
                    term.twims_waveform = FieldsConfig::FieldArrayTerm::TwimsWaveformKind::Sinusoidal;
                } else if (waveform == "asymmetric_square") {
                    term.twims_waveform = FieldsConfig::FieldArrayTerm::TwimsWaveformKind::AsymmetricSquare;
                } else {
                    throw std::runtime_error("Unknown twims_waveform: " + waveform);
                }
            }
            if (term_json.isMember("twims_duty_cycle") && term_json["twims_duty_cycle"].isNumeric()) {
                term.twims_duty_cycle = term_json["twims_duty_cycle"].asDouble();
                if (term.twims_duty_cycle < 0.0 || term.twims_duty_cycle > 1.0) {
                    throw std::runtime_error("twims_duty_cycle must be in [0,1]");
                }
            }
            if (term_json.isMember("outside_grid_policy") && term_json["outside_grid_policy"].isString()) {
                const std::string policy = term_json["outside_grid_policy"].asString();
                if (policy == "error") {
                    term.outside_grid_policy = FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error;
                } else if (policy == "zero") {
                    term.outside_grid_policy = FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Zero;
                } else if (policy == "absorb") {
                    term.outside_grid_policy = FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Absorb;
                } else {
                    throw std::runtime_error("Unknown outside_grid_policy: " + policy);
                }
            }
            if (term_json.isMember("field_evaluation_method") && term_json["field_evaluation_method"].isString()) {
                const std::string method = term_json["field_evaluation_method"].asString();
                if (method == "stored_field") {
                    term.field_evaluation_method = FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::StoredField;
                } else if (method == "trilinear_phi_gradient") {
                    term.field_evaluation_method = FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::TrilinearPhiGradient;
                } else if (method == "ring_rz") {
                    term.field_evaluation_method = FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::RingRZ;
                } else if (method == "native_fem") {
                    term.field_evaluation_method =
                        FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::NativeFem;
                } else {
                    throw std::runtime_error("Unknown field_evaluation_method: " + method);
                }
            }
            const bool native = term.field_evaluation_method ==
                                FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::NativeFem;
            if (native && (term.kind == FieldsConfig::FieldArrayTerm::ScaleKind::TWIMS ||
                           term.outside_grid_policy !=
                               FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error ||
                           term_json.isMember("potential_interpolation")))
                throw std::runtime_error("native_fem requires error policy and forbids spatial "
                                         "TWIMS/trilinear interpolation");
            const bool ring_rz = term.field_evaluation_method == FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::RingRZ;
            if (ring_rz && (term.outside_grid_policy != FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error ||
                            term.twims_electrode_position_m != 0. || term_json.isMember("potential_interpolation")))
                throw std::runtime_error("ring_rz requires error policy and forbids spatial shifts/interpolation overrides");
            if (term_json.isMember("potential_interpolation")) {
                if (!term_json["potential_interpolation"].isString()
                    || term_json["potential_interpolation"].asString() != "trilinear") {
                    throw std::runtime_error("potential_interpolation must be 'trilinear'");
                }
            }
            if (term_json.isMember("field_derived_from_potential")) {
                if (!term_json["field_derived_from_potential"].isBool()) {
                    throw std::runtime_error("field_derived_from_potential must be boolean");
                }
                const bool expected =
                    term.field_evaluation_method ==
                        FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::TrilinearPhiGradient ||
                    native || ring_rz;
                if (term_json["field_derived_from_potential"].asBool() != expected) {
                    throw std::runtime_error("field_derived_from_potential is inconsistent with field_evaluation_method");
                }
            }
            
            fields.field_array_terms.push_back(term);
        }
    }
    
    return fields;
}

TIMSFieldConfig DomainConfigLoader::load_tims_fields(
    const Json::Value& json,
    const std::map<std::string, Waveform>& local_library,
    const std::map<std::string, Waveform>& global_library
) {
    TIMSFieldConfig tims;

    if (json.isMember("enabled") && json["enabled"].isBool()) {
        tims.enabled = json["enabled"].asBool();
    } else {
        tims.enabled = true;
    }

    if (json.isMember("axial_field_initial_uniform_V_m") && json["axial_field_initial_uniform_V_m"].isNumeric()) {
        tims.axial_field_initial_uniform_V_m = json["axial_field_initial_uniform_V_m"].asDouble();
    }
    if (json.isMember("axial_field_final_uniform_V_m") && json["axial_field_final_uniform_V_m"].isNumeric()) {
        tims.axial_field_final_uniform_V_m = json["axial_field_final_uniform_V_m"].asDouble();
    }
    if (json.isMember("ramp_start_s") && json["ramp_start_s"].isNumeric()) {
        tims.ramp_start_s = json["ramp_start_s"].asDouble();
    }
    if (json.isMember("ramp_end_s") && json["ramp_end_s"].isNumeric()) {
        tims.ramp_end_s = json["ramp_end_s"].asDouble();
    }
    if (json.isMember("ramp_mode") && json["ramp_mode"].isString()) {
        tims.ramp_mode = json["ramp_mode"].asString();
    }
    if (json.isMember("ramp_tau_s") && json["ramp_tau_s"].isNumeric()) {
        tims.ramp_tau_s = json["ramp_tau_s"].asDouble();
    }
    if (json.isMember("ramp_fraction")) {
        try {
            tims.ramp_fraction = WaveformLoader::load_value_or_waveform(
                json["ramp_fraction"], local_library, global_library);
            tims.ramp_fraction_defined = true;
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load TIMS ramp_fraction: ") + e.what());
        }
    }

    auto load_double_array = [](const Json::Value& arr, const std::string& field_name) {
        if (!arr.isArray()) {
            throw std::runtime_error(field_name + " must be an array");
        }
        std::vector<double> values;
        values.reserve(arr.size());
        for (const auto& v : arr) {
            if (!v.isNumeric()) {
                throw std::runtime_error(field_name + " entries must be numeric");
            }
            values.push_back(v.asDouble());
        }
        return values;
    };

    if (json.isMember("z_positions_m")) {
        tims.z_positions_m = load_double_array(json["z_positions_m"], "TIMS.z_positions_m");
    }
    if (json.isMember("axial_field_initial_profile_V_m")) {
        tims.axial_field_initial_profile_V_m = load_double_array(json["axial_field_initial_profile_V_m"], "TIMS.axial_field_initial_profile_V_m");
    }
    if (json.isMember("axial_field_final_profile_V_m")) {
        tims.axial_field_final_profile_V_m = load_double_array(json["axial_field_final_profile_V_m"], "TIMS.axial_field_final_profile_V_m");
    }

    return tims;
}

DCFieldConfig DomainConfigLoader::load_dc_fields(const Json::Value& json, const std::map<std::string, Waveform>& local_library, const std::map<std::string, Waveform>& global_library, const GeometryConfig& geometry, const EnvironmentConfig& environment) {
    DCFieldConfig dc;
    
    bool has_axial_V = json.isMember("axial_V");
    bool has_EN_Td = json.isMember("EN_Td");
    
    // Field strength specification (E/N) - v1.1: can also be waveform
    if (has_EN_Td) {
        try {
            dc.EN_Td = WaveformLoader::load_value_or_waveform(json["EN_Td"], local_library, global_library);
            
            // Convert EN_Td to axial_V using E = (E/N) × N where N = P/(kB×T)
            if (dc.EN_Td.constant_value.has_value()) {
                // Compute EN_Vm2 for storage
                dc.EN_Vm2 = UnitConverter::townsend_to_Vm2(dc.EN_Td.constant_value.value());
                
                // Convert to axial_V: V = E × L where E = (E/N) × N
                const double EN_Td = dc.EN_Td.constant_value.value();
                const double N = environment.pressure_Pa / (BOLTZMANN_CONSTANT * environment.temperature_K);  // m^-3
                const double E_Vm = EN_Td * 1e-21 * N;  // 1 Td = 1e-21 V·m²
                const double axial_V = E_Vm * geometry.length_m;
                
                // Set axial_V from EN_Td (will be overridden if axial_V is explicitly set)
                dc.axial_V.constant_value = axial_V;
                
                if (!has_axial_V) {
                    log::Logger::config()->debug("  Converted EN_Td={:.1f} Td to axial_V={:.1f} V (E={:.0f} V/m, L={:.3f} m, N={:.2e} m⁻³)", 
                                                 EN_Td, axial_V, E_Vm, geometry.length_m, N);
                }
            } else if (!has_axial_V) {
                if (environment.has_dynamic_pressure()) {
                    throw std::runtime_error("Waveform EN_Td with time-dependent pressure requires explicit axial_V");
                }
                const double N = environment.pressure_Pa / (BOLTZMANN_CONSTANT * environment.temperature_K);
                const double volts_per_td = UnitConverter::townsend_to_Vm(1.0, N) * geometry.length_m;
                // The loader resolves named references to a private waveform copy.
                dc.axial_V = dc.EN_Td;
                dc.axial_V.waveform.value().scale_values(volts_per_td);
            }
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load DC EN_Td: ") + e.what());
        }
    }
    
    // v1.1: Voltage specification (static or waveform) - OVERRIDES EN_Td if both present
    if (has_axial_V) {
        try {
            dc.axial_V = WaveformLoader::load_value_or_waveform(json["axial_V"], local_library, global_library);
            
            if (has_EN_Td) {
                log::Logger::config()->warn("  Both 'axial_V' and 'EN_Td' specified - using axial_V={} V (EN_Td ignored)", 
                                           dc.axial_V.constant_value.value_or(0.0));
            }
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load DC axial_V: ") + e.what());
        }
    }
    
    if (json.isMember("quad_V")) {
        try {
            dc.quad_V = WaveformLoader::load_value_or_waveform(json["quad_V"], local_library, global_library);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load DC quad_V: ") + e.what());
        }
    }
    
    if (json.isMember("radial_V")) {
        try {
            dc.radial_V = WaveformLoader::load_value_or_waveform(json["radial_V"], local_library, global_library);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load DC radial_V: ") + e.what());
        }
    }
    
    return dc;
}

RFFieldConfig DomainConfigLoader::load_rf_fields(const Json::Value& json, const std::map<std::string, Waveform>& local_library, const std::map<std::string, Waveform>& global_library) {
    RFFieldConfig rf;
    if(json.isMember("reference_radius_m")) {
        const auto& r=json["reference_radius_m"];
        if(!r.isNumeric() || r.isBool() || !std::isfinite(r.asDouble()) || r.asDouble()<=0)
            throw std::runtime_error("RF reference_radius_m must be finite and positive");
        rf.reference_radius_m=r.asDouble();
    }
    
    // v1.1: voltage_V (static or waveform)
    if (json.isMember("voltage_V")) {
        try {
            rf.voltage_V = WaveformLoader::load_value_or_waveform(json["voltage_V"], local_library, global_library);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load RF voltage_V: ") + e.what());
        }
    }
    
    // v1.1: frequency_Hz (static or waveform for chirps)
    if (json.isMember("frequency_Hz")) {
        try {
            rf.frequency_Hz = WaveformLoader::load_value_or_waveform(json["frequency_Hz"], local_library, global_library);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load RF frequency_Hz: ") + e.what());
        }
    }
    
    if (json.isMember("phase_rad") && json["phase_rad"].isNumeric()) {
        rf.phase_rad = json["phase_rad"].asDouble();
    }
    
    return rf;
}

ACFieldConfig DomainConfigLoader::load_ac_fields(const Json::Value& json, const std::map<std::string, Waveform>& local_library, const std::map<std::string, Waveform>& global_library) {
    ACFieldConfig ac;
    
    // v1.1: voltage_V (static or waveform)
    if (json.isMember("voltage_V")) {
        try {
            ac.voltage_V = WaveformLoader::load_value_or_waveform(json["voltage_V"], local_library, global_library);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load AC voltage_V: ") + e.what());
        }
    }
    
    // v1.1: frequency_Hz (static or waveform)
    if (json.isMember("frequency_Hz")) {
        try {
            ac.frequency_Hz = WaveformLoader::load_value_or_waveform(json["frequency_Hz"], local_library, global_library);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("Failed to load AC frequency_Hz: ") + e.what());
        }
    }

    if (json.isMember("phase_rad") && json["phase_rad"].isNumeric()) {
        ac.phase_rad = json["phase_rad"].asDouble();
    }

    const bool has_nested_dipolar = json.isMember("dipolar_excitation");
    const bool has_shorthand_dipolar = json.isMember("x") || json.isMember("y");
    require_single_source(has_nested_dipolar,
                          "AC.dipolar_excitation",
                          has_shorthand_dipolar,
                          "AC.x/AC.y shorthand",
                          "AC dipolar excitation");

    if (has_nested_dipolar) {
        load_ac_dipolar_excitation(ac, json["dipolar_excitation"], local_library, global_library);
    } else if (has_shorthand_dipolar) {
        load_ac_dipolar_excitation(ac, json, local_library, global_library);
    }
    
    // LQIT phase lock
    if (json.isMember("lqit_lock_enable") && json["lqit_lock_enable"].isBool()) {
        ac.lqit_lock_enable = json["lqit_lock_enable"].asBool();
        
        if (ac.lqit_lock_enable) {
            if (json.isMember("lqit_lock_phase_rad") && json["lqit_lock_phase_rad"].isNumeric()) {
                ac.lqit_lock_phase_rad = json["lqit_lock_phase_rad"].asDouble();
            }
            if (json.isMember("lqit_lock_bandwidth_Hz") && json["lqit_lock_bandwidth_Hz"].isNumeric()) {
                ac.lqit_lock_bandwidth_Hz = json["lqit_lock_bandwidth_Hz"].asDouble();
            }
        }
    }
    
    return ac;
}

ACDipolarAxisConfig DomainConfigLoader::load_ac_dipolar_axis(
    const Json::Value& json,
    const std::map<std::string, Waveform>& local_library,
    const std::map<std::string, Waveform>& global_library,
    const std::string& axis_name
) {
    if (!json.isObject()) {
        throw std::runtime_error("AC dipolar axis '" + axis_name + "' must be an object");
    }

    ACDipolarAxisConfig axis;
    if (json.isMember("enabled")) {
        if (!json["enabled"].isBool()) {
            throw std::runtime_error("AC dipolar axis '" + axis_name + "' enabled must be boolean");
        }
        axis.enabled = json["enabled"].asBool();
    } else {
        axis.enabled = true;
    }

    const bool has_amplitude = json.isMember("amplitude_V");
    const bool has_voltage_alias = json.isMember("voltage_V");
    const std::string axis_context = "AC dipolar axis '" + axis_name + "'";
    require_single_source(has_amplitude,
                          "amplitude_V",
                          has_voltage_alias,
                          "voltage_V alias",
                          axis_context.c_str());

    const char* amplitude_key = nullptr;
    if (has_amplitude) {
        amplitude_key = "amplitude_V";
    } else if (has_voltage_alias) {
        amplitude_key = "voltage_V";
    }
    if (amplitude_key) {
        try {
            axis.amplitude_V = WaveformLoader::load_value_or_waveform(json[amplitude_key], local_library, global_library);
        } catch (const std::exception& e) {
            throw std::runtime_error("Failed to load AC dipolar axis '" + axis_name + "' amplitude_V: " + std::string(e.what()));
        }
    }

    if (json.isMember("frequency_Hz")) {
        try {
            axis.frequency_Hz = WaveformLoader::load_value_or_waveform(json["frequency_Hz"], local_library, global_library);
        } catch (const std::exception& e) {
            throw std::runtime_error("Failed to load AC dipolar axis '" + axis_name + "' frequency_Hz: " + std::string(e.what()));
        }
    }

    if (json.isMember("phase_rad") && json["phase_rad"].isNumeric()) {
        axis.phase_rad = json["phase_rad"].asDouble();
    }

    if (json.isMember("ramp")) {
        try {
            axis.ramp = WaveformLoader::load_value_or_waveform(json["ramp"], local_library, global_library);
        } catch (const std::exception& e) {
            throw std::runtime_error("Failed to load AC dipolar axis '" + axis_name + "' ramp: " + std::string(e.what()));
        }
    }

    return axis;
}

void DomainConfigLoader::load_ac_dipolar_excitation(
    ACFieldConfig& ac,
    const Json::Value& json,
    const std::map<std::string, Waveform>& local_library,
    const std::map<std::string, Waveform>& global_library
) {
    if (!json.isObject()) {
        throw std::runtime_error("dipolar_excitation must be an object");
    }

    ac.dipolar_excitation_defined = true;
    if (json.isMember("x")) {
        ac.dipolar_x = load_ac_dipolar_axis(json["x"], local_library, global_library, "x");
    }
    if (json.isMember("y")) {
        ac.dipolar_y = load_ac_dipolar_axis(json["y"], local_library, global_library, "y");
    }
}

MagneticFieldConfig DomainConfigLoader::load_magnetic_fields(const Json::Value& json) {
    MagneticFieldConfig mag;
    
    if (json.isMember("enabled") && json["enabled"].isBool()) {
        mag.enabled = json["enabled"].asBool();
    } else if (json.isMember("enabled_magnetic_field") && json["enabled_magnetic_field"].isBool()) {
        mag.enabled = json["enabled_magnetic_field"].asBool();
    }
    
    if (json.isMember("field_strength_T")) {
        mag.field_strength_T = load_vec3(json["field_strength_T"]);
        if (!mag.enabled) {
            mag.enabled = true;  // Auto-enable if field specified
        }
    }
    
    if (json.isMember("field_gradient_T_m")) {
        mag.field_gradient_T_m = load_vec3(json["field_gradient_T_m"]);
    }
    
    return mag;
}

Vec3 DomainConfigLoader::load_vec3(const Json::Value& json, const Vec3& default_val) {
    if (!json.isArray() || json.size() < 3) {
        return default_val;
    }
    
    return Vec3{
        json[0].asDouble(),
        json[1].asDouble(),
        json[2].asDouble()
    };
}

BoundaryConfig DomainConfigLoader::load_boundary(const Json::Value& json, double domain_temperature_K) {
    BoundaryConfig boundary;
    
    // Parse boundary action type
    if (json.isMember("type") && json["type"].isString()) {
        std::string type_str = json["type"].asString();
        boundary.type = BoundaryConfig::parse_type(type_str);
    }
    // Default: Absorption (already set in BoundaryConfig constructor)
    
    // Parse accommodation coefficient (for diffuse/thermal reflection)
    if (json.isMember("accommodation_coeff") && json["accommodation_coeff"].isNumeric()) {
        boundary.accommodation_coeff = json["accommodation_coeff"].asDouble();
    }
    
    // Parse wall temperature (defaults to domain environment temperature)
    if (json.isMember("temperature_K") && json["temperature_K"].isNumeric()) {
        boundary.temperature_K = json["temperature_K"].asDouble();
    } else {
        boundary.temperature_K = domain_temperature_K;
    }
    
    return boundary;
}

} // namespace ICARION::config
