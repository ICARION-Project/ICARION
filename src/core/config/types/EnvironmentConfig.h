// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#ifndef ICARION_CONFIG_ENVIRONMENT_CONFIG_H
#define ICARION_CONFIG_ENVIRONMENT_CONFIG_H

#include "core/utils/mathUtils.h"
#include "utils/constants.h"
#include "WaveformConfig.h"
#include "GeometryConfig.h"
#include "../validation/ValidationResult.h"
#include <string>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cctype>
#include <limits>

namespace ICARION::config {

enum class FlowModelKind {
    Constant,       ///< Use gas_velocity_m_s directly
    AxialUniform,   ///< u = (0, 0, u_z)
    AxialParabolic  ///< u_z(r) = u_max * (1 - (r/R)^2)
};

/**
 * @brief Single gas component for mixtures
 */
struct GasMixtureComponent {
    std::string species;          ///< Species ID (e.g., "N2")
    double mole_fraction = 0.0;   ///< Mole fraction (0..1)
    double cross_section_m2 = -1.0;      ///< Optional override for σ [m²], <0 = use default/ion CCS
    double polarizability_m3 = -1.0;     ///< Optional override for α [m³], <0 = use default
    bool participates_in_collisions = true; ///< If false, ignored for collision rates
    bool participates_in_reactions = true;  ///< If false, ignored for reaction concentrations

    // A pure reservoir contributes ideal-gas partial pressure/concentration but
    // never needs, acquires, or supplies collision gas properties.
    bool is_reaction_reservoir() const {
        return !participates_in_collisions && participates_in_reactions;
    }

    // Derived
    double mass_kg = 0.0;
    double radius_m = 0.0;
    double density_m3 = 0.0;
    double resolved_mole_fraction = 0.0; ///< Normalized by the environment SSOT
    double partial_pressure_Pa = 0.0;    ///< Includes the reservoir share of total pressure
    double polarizability_m3_derived = 0.0;
};

/**
 * @brief Environment configuration (gas conditions)
 * 
 * Input parameters + derived thermodynamic quantities.
 * Clean separation: input params are loaded from JSON, derived quantities
 * are computed via compute_derived_properties().
 * 
 * Future: Support time-varying temperature/pressure for gradient simulations.
 */
struct EnvironmentConfig {
    // === Input parameters ===
    double pressure_Pa = 101325.0;          ///< Pressure [Pa] (default: 1 atm)
    ValueOrWaveform pressure_Pa_waveform{101325.0}; ///< Optional pressure waveform (evaluated at runtime)
    double temperature_K = 300.0;           ///< Temperature [K] (default: room temp)
    std::string gas_species = "He";         ///< Buffer gas species ID
    Vec3 gas_velocity_m_s = {0.0, 0.0, 0.0}; ///< Bulk gas flow velocity [m/s]
    FlowModelKind flow_model = FlowModelKind::Constant; ///< Optional gas-flow profile
    double axial_flow_velocity_m_s = 0.0;   ///< Uniform axial flow speed [m/s]
    double axial_flow_max_velocity_m_s = 0.0; ///< Parabolic profile centerline speed [m/s]
    std::vector<GasMixtureComponent> gas_mixture; ///< Optional mixture (if non-empty, overrides gas_species)
    
    // === Derived quantities (computed from input) ===
    double particle_density_m_3 = 0.0;      ///< Number density n = P/(kB·T) [m⁻³]
    double mean_thermal_velocity_m_s = 0.0; ///< v_th = sqrt(8kBT/πm) [m/s]
    double mean_free_path_m = 0.0;          ///< λ = 1/(√2 π d² n) [m]
    
    // Gas properties (set by compute_derived_properties)
    double gas_mass_kg = 0.0;               ///< Molecular mass [kg]
    double gas_polarizability_m3 = 0.0;     ///< Polarizability [m³]
    double gas_radius_m = 0.0;              ///< Hard-sphere radius [m]

    double collision_number_density_m3() const {
        if (gas_mixture.empty()) return particle_density_m_3;
        double total = 0.0, active = 0.0;
        for (const auto& component : gas_mixture) {
            total += component.mole_fraction;
            if (component.participates_in_collisions) active += component.mole_fraction;
        }
        return total > 0.0 ? (active / total) * particle_density_m_3 : 0.0;
    }

    bool has_dynamic_pressure() const {
        return pressure_Pa_waveform.is_time_varying();
    }

    static FlowModelKind parse_flow_model(std::string model_name) {
        std::transform(model_name.begin(), model_name.end(), model_name.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (model_name == "constant" || model_name == "legacy") {
            return FlowModelKind::Constant;
        }
        if (model_name == "axial_uniform" || model_name == "uniform" || model_name == "axial_const") {
            return FlowModelKind::AxialUniform;
        }
        if (model_name == "axial_parabolic" || model_name == "parabolic" || model_name == "poiseuille") {
            return FlowModelKind::AxialParabolic;
        }
        throw std::runtime_error("EnvironmentConfig: unknown flow_model '" + model_name + "'");
    }

    Vec3 gas_velocity_at(const Vec3& global_pos,
                         const GeometryConfig* geometry = nullptr,
                         const Mat3* rotation_global_to_local = nullptr,
                         const Mat3* rotation_local_to_global = nullptr) const {
        const auto to_local_pos = [&](const Vec3& pos) {
            if (geometry && rotation_global_to_local) {
                return (*rotation_global_to_local) * (pos - geometry->origin_m);
            }
            return geometry ? (pos - geometry->origin_m) : pos;
        };
        const auto to_global_vel = [&](const Vec3& vel_local) {
            return rotation_local_to_global ? ((*rotation_local_to_global) * vel_local) : vel_local;
        };

        switch (flow_model) {
            case FlowModelKind::Constant:
                return gas_velocity_m_s;
            case FlowModelKind::AxialUniform:
                return to_global_vel(Vec3{0.0, 0.0, axial_flow_velocity_m_s});
            case FlowModelKind::AxialParabolic: {
                if (!geometry || geometry->radius_m <= 0.0) {
                    return to_global_vel(Vec3{0.0, 0.0, axial_flow_max_velocity_m_s});
                }
                const Vec3 local_pos = to_local_pos(global_pos);
                const double r2 = local_pos.x * local_pos.x + local_pos.y * local_pos.y;
                const double R2 = geometry->radius_m * geometry->radius_m;
                const double rr = (R2 > 0.0) ? r2 / R2 : 0.0;
                const double uz = axial_flow_max_velocity_m_s * std::max(0.0, 1.0 - rr);
                return to_global_vel(Vec3{0.0, 0.0, uz});
            }
            default:
                return gas_velocity_m_s;
        }
    }

    void update_time_dependent(double t_s, const std::map<std::string, Waveform>& waveform_library = {}) {
        if (!has_dynamic_pressure()) {
            return;
        }

        pressure_Pa = pressure_Pa_waveform.evaluate(t_s, waveform_library);
        if (pressure_Pa <= 0.0) {
            throw std::runtime_error("EnvironmentConfig: pressure waveform evaluated to non-positive value");
        }

        compute_derived_properties();
    }
    
    /**
     * @brief Compute derived thermodynamic quantities
     * 
     * Must be called after loading from JSON.
     * Uses constants from utils/constants.h for gas properties.
     */
    // Only these identities have complete built-in neutral properties. Cross-section
    // overrides alone do not define a gas mass or a collision radius.
    static bool supports_gas(const std::string& species, bool mixture = false) {
        return species == "He" || species == "N2" || species == "Ar" ||
               species == "O2" || species == "CO2" || species == "Ne" ||
               (mixture ? species == "H2O" : species == "Air" || species == "Default");
    }

    void compute_derived_properties() {
        if (!supports_gas(gas_species)) {
            throw std::invalid_argument("Unsupported gas_species: '" + gas_species + "'");
        }
        for (const auto& comp : gas_mixture) {
            if (!comp.is_reaction_reservoir() && !supports_gas(comp.species, true)) {
                throw std::invalid_argument("Unsupported gas_mixture species: '" + comp.species + "'");
            }
        }
        if (!std::isfinite(pressure_Pa) || pressure_Pa <= 0.0 ||
            !std::isfinite(temperature_K) || temperature_K <= 0.0)
            throw std::invalid_argument("Gas pressure and temperature must be finite and positive");
        // pressure_Pa includes all mixture components, including reservoirs.
        particle_density_m_3 = pressure_Pa / (BOLTZMANN_CONSTANT * temperature_K);

        // Mixture handling
        if (!gas_mixture.empty()) {
            double frac_sum = 0.0;
            double collision_fraction_sum = 0.0;
            bool has_reservoir = false;
            std::unordered_map<std::string, bool> identities;
            for (const auto& comp : gas_mixture) {
                if (comp.species.empty() || !std::isfinite(comp.mole_fraction) || comp.mole_fraction < 0.0)
                    throw std::invalid_argument("Gas mixture requires nonempty identities and finite nonnegative fractions");
                if (!identities.emplace(comp.species, true).second)
                    throw std::invalid_argument("Duplicate gas mixture species: " + comp.species);
                frac_sum += comp.mole_fraction;
                if (comp.participates_in_collisions) collision_fraction_sum += comp.mole_fraction;
                has_reservoir = has_reservoir || comp.is_reaction_reservoir();
            }
            if (!std::isfinite(frac_sum) || frac_sum <= 0.0)
                throw std::invalid_argument("Gas mixture requires a positive total fraction");
            // Reservoir concentrations are explicit total-pressure mole fractions,
            // not arbitrary legacy mixture weights. This is a roundoff-only check.
            if (has_reservoir && std::abs(frac_sum - 1.0) >
                64.0 * std::numeric_limits<double>::epsilon() * gas_mixture.size())
                throw std::invalid_argument("Mixtures with reaction reservoirs must have mole fractions summing to one");
            const double norm = frac_sum;

            // Derived mixture properties
            gas_mass_kg = 0.0;
            gas_radius_m = 0.0;
            gas_polarizability_m3 = 0.0;

            for (auto& comp : gas_mixture) {
                double f = comp.mole_fraction / norm;
                comp.resolved_mole_fraction = f;
                comp.partial_pressure_Pa = f * pressure_Pa;
                comp.density_m3 = f * particle_density_m_3;

                // Only collision-active components own collision gas properties.
                // Zero means not applicable for a reservoir, never a physical gas.
                comp.mass_kg = comp.radius_m = comp.polarizability_m3_derived = 0.0;
                if (!comp.participates_in_collisions) continue;
                const double collision_weight = collision_fraction_sum > 0.0
                    ? comp.mole_fraction / collision_fraction_sum : 0.0;
                // Lookup gas properties from constants.h
                if (comp.species == "N2") {
                    comp.mass_kg = MOLAR_MASS_N2_KG;
                    comp.radius_m = RADIUS_N2_M;
                    comp.polarizability_m3_derived = POLARIZABILITY_N2_SI;
                } else if (comp.species == "He") {
                    comp.mass_kg = MOLAR_MASS_HE_KG;
                    comp.radius_m = RADIUS_HE_M;
                    comp.polarizability_m3_derived = POLARIZABILITY_HE_SI;
                } else if (comp.species == "Ar") {
                    comp.mass_kg = MOLAR_MASS_AR_KG;
                    comp.radius_m = RADIUS_AR_M;
                    comp.polarizability_m3_derived = POLARIZABILITY_AR_SI;
                } else if (comp.species == "O2") {
                    comp.mass_kg = MOLAR_MASS_O2_KG;
                    comp.radius_m = RADIUS_O2_M;
                    comp.polarizability_m3_derived = POLARIZABILITY_O2_SI;
                } else if (comp.species == "CO2") {
                    comp.mass_kg = MOLAR_MASS_CO2_KG;
                    comp.radius_m = RADIUS_CO2_M;
                    comp.polarizability_m3_derived = POLARIZABILITY_CO2_SI;
                } else if (comp.species == "Ne") {
                    comp.mass_kg = MOLAR_MASS_NE_KG;
                    comp.radius_m = RADIUS_NE_M;
                    comp.polarizability_m3_derived = POLARIZABILITY_NE_SI;
                } else if (comp.species == "H2O") {
                    comp.mass_kg = MOLAR_MASS_H2O_KG;
                    comp.radius_m = RADIUS_H2O_M;
                    comp.polarizability_m3_derived = POLARIZABILITY_H2O_SI;
                } else {
                    throw std::invalid_argument("Unsupported gas_mixture species: '" + comp.species + "'");
                }

                if (comp.polarizability_m3 > 0.0) {
                    comp.polarizability_m3_derived = comp.polarizability_m3;
                }

                gas_mass_kg += collision_weight * comp.mass_kg;
                gas_radius_m += collision_weight * comp.radius_m;
                gas_polarizability_m3 += collision_weight * comp.polarizability_m3_derived;
            }

            if (collision_fraction_sum == 0.0) {
                // No collision bath. Values are explicitly not applicable; no
                // invented fallback gas. Collision handlers see zero active density.
                mean_thermal_velocity_m_s = mean_free_path_m = 0.0;
                return;
            }

            // Mean thermal velocity using mixture-averaged mass
            mean_thermal_velocity_m_s = std::sqrt(
                8.0 * BOLTZMANN_CONSTANT * temperature_K / (M_PI * gas_mass_kg)
            );

            // Mean free path approximate with weighted radius (rough)
            mean_free_path_m = 1.0 / (
                std::sqrt(2.0) * M_PI * gas_radius_m * gas_radius_m * collision_number_density_m3()
            );

            return;
        }

        // Lookup gas properties from constants.h
        if (gas_species == "N2") {
            gas_mass_kg = MOLAR_MASS_N2_KG;
            gas_radius_m = RADIUS_N2_M;
            gas_polarizability_m3 = POLARIZABILITY_N2_SI;
        } else if (gas_species == "He") {
            gas_mass_kg = MOLAR_MASS_HE_KG;
            gas_radius_m = RADIUS_HE_M;
            gas_polarizability_m3 = POLARIZABILITY_HE_SI;
        } else if (gas_species == "Ar") {
            gas_mass_kg = MOLAR_MASS_AR_KG;
            gas_radius_m = RADIUS_AR_M;
            gas_polarizability_m3 = POLARIZABILITY_AR_SI;
        } else if (gas_species == "O2") {
            gas_mass_kg = MOLAR_MASS_O2_KG;
            gas_radius_m = RADIUS_O2_M;
            gas_polarizability_m3 = POLARIZABILITY_O2_SI;
        } else if (gas_species == "CO2") {
            gas_mass_kg = MOLAR_MASS_CO2_KG;
            gas_radius_m = RADIUS_CO2_M;
            gas_polarizability_m3 = POLARIZABILITY_CO2_SI;
        } else if (gas_species == "Ne") {
            gas_mass_kg = MOLAR_MASS_NE_KG;
            gas_radius_m = RADIUS_NE_M;
            gas_polarizability_m3 = POLARIZABILITY_NE_SI;
        } else if (gas_species == "Air") {
            // Approximate as mean of N2, O2, Ar
            gas_mass_kg = 0.78084 * MOLAR_MASS_N2_KG +
                           0.20946 * MOLAR_MASS_O2_KG +
                           0.00934 * MOLAR_MASS_AR_KG;
            gas_radius_m = 0.78084 * RADIUS_N2_M +
                           0.20946 * RADIUS_O2_M +
                           0.00934 * RADIUS_AR_M;
            gas_polarizability_m3 = 0.78084 * POLARIZABILITY_N2_SI +
                                    0.20946 * POLARIZABILITY_O2_SI +
                                    0.00934 * POLARIZABILITY_AR_SI;
        } else if (gas_species == "Default")
        {
            // Retained explicit legacy alias for He; unknown names are rejected above.
            gas_mass_kg = MOLAR_MASS_HE_KG;
            gas_radius_m = RADIUS_HE_M;
            gas_polarizability_m3 = POLARIZABILITY_HE_SI;
        }
        
        // Compute derived quantities
        mean_thermal_velocity_m_s = std::sqrt(
            8.0 * BOLTZMANN_CONSTANT * temperature_K / (M_PI * gas_mass_kg)
        );
        
        mean_free_path_m = 1.0 / (
            std::sqrt(2.0) * M_PI * gas_radius_m * gas_radius_m * particle_density_m_3
        );
    }
    
    /**
     * @brief Validate environment parameters
     */
    ValidationResult validate() const {
        ValidationResult result;

        if (!pressure_Pa_waveform.is_valid()) {
            result.add_error("Pressure waveform configuration is invalid");
        }
        
        if (pressure_Pa <= 0.0) {
            result.add_error("Pressure must be positive");
        }
        if (temperature_K <= 0.0) {
            result.add_error("Temperature must be positive");
        }
        if (temperature_K < 1.0) {
            result.add_warning("Temperature unrealistically low (< 1 K)");
        }
        if (temperature_K > 10000.0) {
            result.add_warning("Temperature unrealistically high (> 10000 K)");
        }
        if (!supports_gas(gas_species)) {
            result.add_error("Unsupported gas_species: '" + gas_species + "'");
        }
        if (flow_model == FlowModelKind::AxialUniform && axial_flow_velocity_m_s < 0.0) {
            result.add_error("axial_flow_velocity_m_s must be >= 0 for axial_uniform flow");
        }
        if (flow_model == FlowModelKind::AxialParabolic && axial_flow_max_velocity_m_s < 0.0) {
            result.add_error("axial_flow_max_velocity_m_s must be >= 0 for axial_parabolic flow");
        }
        double frac_sum = 0.0;
        for (const auto& comp : gas_mixture) {
            if (!comp.is_reaction_reservoir() && !supports_gas(comp.species, true)) {
                result.add_error("Unsupported gas_mixture species: '" + comp.species + "'");
            }
            if (comp.mole_fraction < 0.0) {
                result.add_error("Gas mixture component mole_fraction must be >= 0");
            }
            if (comp.cross_section_m2 >= 0.0 && comp.cross_section_m2 == 0.0) {
                result.add_warning("Gas mixture component cross_section_m2 is zero");
            }
            frac_sum += comp.mole_fraction;
        }
        if (!gas_mixture.empty()) {
            if (frac_sum <= 0.0) {
                result.add_error("Gas mixture mole fractions must sum to > 0");
            } else if (std::abs(frac_sum - 1.0) > 1e-3) {
                result.add_warning("Gas mixture mole fractions do not sum to 1 (sum=" + std::to_string(frac_sum) + ")");
            }
        }
        
        return result;
    }
};

} // namespace ICARION::config

#endif // ICARION_CONFIG_ENVIRONMENT_CONFIG_H
