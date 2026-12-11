// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file FieldArrayTermScaling.h
 * @brief Runtime scaling helpers for precomputed field-array terms.
 */
#pragma once

#include "IFieldProvider.h"
#include "core/config/types/DomainConfig.h"
#include "core/config/types/FieldsConfig.h"
#include "core/io/fieldArrayLoader.h"

#include <algorithm>
#include <cmath>

struct FieldArrayTermRuntime {
    const FieldArray* field_array = nullptr;     ///< Pointer to field data (must remain valid)
    ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind kind =
        ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind::Constant;
    double constant_scale = 1.0;                 ///< Constant scaling factor
    double frequency_Hz = 0.0;                   ///< RF frequency (0 = use domain RF)
    double phase_rad = 0.0;                      ///< RF phase offset
    double twims_amplitude_V = 0.0;              ///< TWIMS amplitude [V]
    double twims_offset_V = 0.0;                 ///< TWIMS offset [V]
    double twims_frequency_Hz = 0.0;             ///< TWIMS frequency [Hz]
    double twims_wavelength_m = 0.0;             ///< TWIMS wavelength [m]
    double twims_electrode_position_m = 0.0;     ///< Electrode z-position [m]
    double twims_phase_rad = 0.0;                ///< TWIMS phase [rad]
    ICARION::config::FieldsConfig::FieldArrayTerm::TwimsWaveformKind twims_waveform =
        ICARION::config::FieldsConfig::FieldArrayTerm::TwimsWaveformKind::Sinusoidal;
    double twims_duty_cycle = 0.25;              ///< Duty cycle for asymmetric square [0..1]
    ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy outside_grid_policy =
        ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error;
    ICARION::config::FieldsConfig::FieldArrayTerm::FieldEvaluationMethod field_evaluation_method =
        ICARION::config::FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::StoredField;
    std::shared_ptr<const IFieldProvider> native_provider;
};

inline FieldEvaluationMethod runtime_field_evaluation_method(const FieldArrayTermRuntime& term) {
    using ConfigMethod = ICARION::config::FieldsConfig::FieldArrayTerm::FieldEvaluationMethod;
    return term.field_evaluation_method == ConfigMethod::TrilinearPhiGradient
        ? FieldEvaluationMethod::TrilinearPhiGradient
        : FieldEvaluationMethod::StoredField;
}

inline double evaluate_field_array_voltage(const ICARION::config::ValueOrWaveform& value,
                                           const ICARION::config::DomainConfig& domain,
                                           double t) {
    if (value.constant_value.has_value()) {
        return value.constant_value.value();
    }
    if (value.waveform.has_value()) {
        return value.waveform->evaluate(t);
    }
    if (value.waveform_ref.has_value()) {
        const auto& waveform_name = value.waveform_ref.value();
        const auto it = domain.fields.waveform_library.find(waveform_name);
        if (it != domain.fields.waveform_library.end()) {
            return it->second.evaluate(t);
        }
    }
    return 0.0;
}

inline std::optional<ICARION::timefield::SquareClock> field_array_square_clock(const FieldArrayTermRuntime& term) {
    using C=ICARION::config::FieldsConfig::FieldArrayTerm;
    if(term.kind!=C::ScaleKind::TWIMS || term.twims_waveform!=C::TwimsWaveformKind::AsymmetricSquare ||
       term.twims_frequency_Hz<=0 || term.twims_wavelength_m<=0 || term.twims_amplitude_V==0)return {};
    const long double turns=static_cast<long double>(term.twims_phase_rad)/(2.L*std::acos(-1.L))
        -static_cast<long double>(term.twims_electrode_position_m)/term.twims_wavelength_m;
    return ICARION::timefield::SquareClock(term.twims_frequency_Hz,turns,
        std::clamp(term.twims_duty_cycle,0.,1.));
}

inline double compute_field_array_scale(const FieldArrayTermRuntime& term,
                                        const ICARION::config::DomainConfig& domain,
                                        double t,
                                        ICARION::timefield::Side side=ICARION::timefield::Side::Point) {
    // One canonical clock supplies both ordinary right-continuous samples
    // and explicit limits. Interval frames use these same coefficient states.
    if(auto clock=field_array_square_clock(term))
        return term.twims_offset_V+(clock->high(t,side)?term.twims_amplitude_V:-term.twims_amplitude_V);
    using ScaleKind = ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind;

    switch (term.kind) {
        case ScaleKind::Constant:
            return term.constant_scale;
        case ScaleKind::DC_Axial:
            return evaluate_field_array_voltage(domain.fields.dc.axial_V, domain, t);
        case ScaleKind::DC_Quad:
            return evaluate_field_array_voltage(domain.fields.dc.quad_V, domain, t);
        case ScaleKind::DC_Radial:
            return evaluate_field_array_voltage(domain.fields.dc.radial_V, domain, t);
        case ScaleKind::RF: {
            const double voltage = evaluate_field_array_voltage(domain.fields.rf.voltage_V, domain, t);
            const double frequency = (term.frequency_Hz > 0.0)
                ? term.frequency_Hz
                : evaluate_field_array_voltage(domain.fields.rf.frequency_Hz, domain, t);
            return voltage * std::cos(2.0 * M_PI * frequency * t + term.phase_rad);
        }
        case ScaleKind::TWIMS: {
            if (term.twims_wavelength_m <= 0.0) {
                return term.twims_offset_V;
            }
            const double phase = 2.0 * M_PI * term.twims_frequency_Hz * t
                - 2.0 * M_PI * term.twims_electrode_position_m / term.twims_wavelength_m
                + term.twims_phase_rad;

            using TwimsWaveformKind = ICARION::config::FieldsConfig::FieldArrayTerm::TwimsWaveformKind;
            // Legacy nonperiodic/zero-amplitude cases have no switching clock.
            if (term.twims_waveform == TwimsWaveformKind::AsymmetricSquare) {
                const double duty = std::clamp(term.twims_duty_cycle, 0.0, 1.0);
                const double two_pi = 2.0 * M_PI;
                const double phase_wrapped = std::fmod(std::fmod(phase, two_pi) + two_pi, two_pi);
                return phase_wrapped < duty * two_pi
                    ? term.twims_offset_V + term.twims_amplitude_V
                    : term.twims_offset_V - term.twims_amplitude_V;
            }

            return term.twims_offset_V + term.twims_amplitude_V * std::sin(phase);
        }
    }

    return 0.0;
}

inline Vec3 sample_position_for_field_array_term(const FieldArrayTermRuntime& term,
                                                 const Vec3& global_pos) {
    using ScaleKind = ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind;
    Vec3 sample_pos = global_pos;
    if (term.kind == ScaleKind::TWIMS) {
        sample_pos.z -= term.twims_electrode_position_m;
    }
    return sample_pos;
}

inline bool can_use_unscaled_grid_provider(const FieldArrayTermRuntime& term) {
    using ScaleKind = ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind;
    return term.field_array && term.kind == ScaleKind::Constant && term.constant_scale == 1.0;
}
