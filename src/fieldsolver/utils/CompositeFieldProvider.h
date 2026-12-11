// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file CompositeFieldProvider.h
 * @brief Field provider supporting superposition of multiple field arrays with time-varying scaling
 */
#pragma once

#include "IFieldProvider.h"
#include "fieldsolver/utils/FieldArrayTermScaling.h"
#include "core/io/fieldArrayLoader.h"
#include "core/io/FieldSampleAbsorption.h"
#include "core/config/types/AnalyticalFieldModel.h"
#include "core/config/types/FieldsConfig.h"
#include "core/config/types/DomainConfig.h"
#include <vector>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>

/**
 * @class CompositeFieldProvider
 * @brief Combines multiple field arrays with time-dependent scaling factors
 * 
 * Implements field superposition:
 *   E_total(r, t) = Σ_i scale_i(t) · E_i(r)
 * 
 * where scale_i(t) depends on the term type:
 * - Constant:  scale = constant_V
 * - DC_Axial:  scale = DC.axial_V(t)
 * - DC_Quad:   scale = DC.quad_V(t)
 * - DC_Radial: scale = DC.radial_V(t)
 * - RF:        scale = RF.voltage_V(t) * cos(2π*f*t + φ)
 * - TWIMS:     scale and sample position are handled by FieldArrayTermScaling
 * 
 * Each field array typically represents a unit-voltage solution (1V applied)
 * from a BEM/FEM solver, which is then scaled by the actual voltage.
 */
class CompositeFieldIntervalView;
class CompositeFieldProvider : public IFieldProvider {
    friend class CompositeFieldIntervalView;
public:
    using FieldTerm = FieldArrayTermRuntime;
    
    /**
     * @brief Construct from field terms and domain configuration
     * 
     * @param terms Field array terms with scaling information
     * @param domain_config Domain configuration (for DC/RF voltages)
     */
    CompositeFieldProvider(
        std::vector<FieldTerm> terms,
        const ICARION::config::DomainConfig* domain_config,
        std::optional<ICARION::config::DomainConfig> analytical_overlay_domain = std::nullopt
    ) : terms_(terms),
        domain_(domain_config),
        analytical_overlay_domain_(std::move(analytical_overlay_domain)) {
        if (!domain_config) {
            throw std::invalid_argument("CompositeFieldProvider: domain_config cannot be null");
        }
        for (const auto& term : terms_) {
            if (term.native_provider) {
                if (term.field_array ||
                    (term.kind == ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind::TWIMS &&
                     (term.field_evaluation_method != ICARION::config::FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::RingRZ || term.twims_electrode_position_m != 0.)) ||
                    term.outside_grid_policy !=
                        ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error)
                    throw std::invalid_argument("Native terms forbid dual payloads, spatial TWIMS "
                                                "shifts and zero fallback");
                auto geometry = term.native_provider->conductor_geometry();
                if (!geometry)
                    throw std::invalid_argument("Native term lacks independent physical geometry");
                if (geometry_ && geometry_->identity() != geometry->identity())
                    throw std::invalid_argument(
                        "Native superposition requires identical physical geometry contracts");
                geometry_ = std::move(geometry);
            }
            if (term.field_array) {
                validate_field_array_strict(*term.field_array);
                if (runtime_field_evaluation_method(term)
                    == FieldEvaluationMethod::TrilinearPhiGradient) {
                    validate_potential_gradient_grid(*term.field_array);
                }
            }
        }
        if (analytical_overlay_domain_) {
            analytical_overlay_model_ =
                std::make_unique<ICARION::config::AnalyticalFieldModel>(*analytical_overlay_domain_);
        }
    }
    
    /**
     * @brief Evaluate electric field at position (time-independent interface)
     * 
     * Uses t=0 for time-varying terms. For accurate time-varying fields,
     * use the time-dependent get_E(pos, t) interface.
     */
    Vec3 get_E(const Vec3& pos) const override {
        return get_E(pos, 0.0);
    }
    
    /**
     * @brief Evaluate electric field at position and time
     * 
     * @param pos Position [m] in simulation domain
     * @param t Current simulation time [s]
     * @return Electric field E [V/m] from superposition
     */
    std::shared_ptr<const ICARION::geometry::IConductorGeometry>
    conductor_geometry() const override {
        return geometry_;
    }
    Vec3 get_E(const Vec3& pos, double t) const override {
        return get_E_for_trajectory(pos, t, 0);
    }
    bool is_discontinuity(double t) const override {
        for(const auto& term:terms_)if(term.field_array || term.native_provider)if(auto clock=field_array_square_clock(term))
            for(auto e:clock->neighbors(t))if(e.time_s==t)return true;
        return false;
    }
    std::unique_ptr<IFieldProvider> interval_view(double,double) const override;
    std::optional<double> next_discontinuity(double t) const override {
        std::optional<double> result;
        for(const auto& term:terms_)if(term.field_array || term.native_provider)if(auto clock=field_array_square_clock(term))
            if(auto e=clock->next(t);e && (!result || e->time_s<*result))result=e->time_s;
        return result;
    }
    Vec3 get_E_for_trajectory(const Vec3& pos, double t, std::size_t id) const override {
        return get_E_for_trajectory_sided(pos,t,id,ICARION::timefield::Side::Point);
    }
    Vec3 get_E_for_trajectory_sided(const Vec3& pos,double t,std::size_t id,
                                   ICARION::timefield::Side side) const override {
        return evaluate_interval(pos,t,id,side,nullptr);
    }
private:
    Vec3 evaluate_interval(const Vec3& pos,double t,std::size_t id,
                          ICARION::timefield::Side side,
                          const std::vector<std::optional<double>>* factors) const {
        const auto interval_scale=[&](std::size_t i){
            return factors && (*factors)[i]?*(*factors)[i]:compute_field_array_scale(terms_[i],*domain_,t,side);
        };
        Vec3 E_total{0.0, 0.0, 0.0};
        
        for (std::size_t term_index = 0; term_index < terms_.size(); ++term_index) {
            const auto& term = terms_[term_index];
            if (term.native_provider) {
                const auto E = term.native_provider->get_E_for_trajectory(pos, t, id);
                E_total = E_total + E * interval_scale(term_index);
                continue;
            }
            if (!term.field_array) continue;
            
            const double scale = interval_scale(term_index);
            const Vec3 sample_pos = sample_position_for_field_array_term(term, pos);

            const auto sample = interpolate_field_checked(
                *term.field_array, sample_pos, runtime_field_evaluation_method(term));
            if (!sample.is_valid()) {
                if (term.outside_grid_policy == ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Absorb
                    && ICARION::is_absorbable_field_status(sample.status))
                    throw ICARION::FieldSampleAbsorption(sample.status, pos);
                if (sample.status == FieldSampleStatus::OutsideGrid
                    && term.outside_grid_policy
                           == ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Zero) {
                    continue;
                }
                std::ostringstream message;
                message << "CompositeFieldProvider: field_array_terms[" << term_index << "] sample failed with "
                        << status_name(sample.status) << " at position (" << sample_pos.x << ", "
                        << sample_pos.y << ", " << sample_pos.z << ")";
                throw std::runtime_error(message.str());
            }
            Vec3 E_i = sample.electric_field;
            E_total.x += scale * E_i.x;
            E_total.y += scale * E_i.y;
            E_total.z += scale * E_i.z;
        }

        if (analytical_overlay_model_) {
            const Vec3 E_analytical = analytical_overlay_model_->E(pos, t);
            E_total.x += E_analytical.x;
            E_total.y += E_analytical.y;
            E_total.z += E_analytical.z;
        }
        
        return E_total;
    }

public:
    /**
     * @brief Get potential at position
     * @return 0.0 (potential reconstruction not implemented)
     */
    double get_phi(const Vec3& pos) const override {
        return get_phi(pos, 0.0);
    }

    double get_phi(const Vec3& pos, double t) const {
        if (analytical_overlay_model_) {
            throw std::runtime_error(
                "CompositeFieldProvider: total potential is unavailable when an analytical overlay is active");
        }
        double phi_total = 0.0;
        for (std::size_t term_index = 0; term_index < terms_.size(); ++term_index) {
            const auto& term = terms_[term_index];
            if (term.native_provider) {
                phi_total += compute_field_array_scale(term, *domain_, t) *
                             term.native_provider->get_phi(pos);
                continue;
            }
            if (!term.field_array) {
                continue;
            }
            const double scale = compute_field_array_scale(term, *domain_, t);
            const Vec3 sample_pos = sample_position_for_field_array_term(term, pos);
            const auto sample = interpolate_field_checked(
                *term.field_array, sample_pos, runtime_field_evaluation_method(term));
            if (!sample.is_valid()) {
                if (sample.status == FieldSampleStatus::OutsideGrid
                    && term.outside_grid_policy
                           == ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Zero) {
                    continue;
                }
                std::ostringstream message;
                message << "CompositeFieldProvider: field_array_terms[" << term_index
                        << "] potential sample failed with " << status_name(sample.status);
                throw std::runtime_error(message.str());
            }
            if (!sample.potential.has_value()) {
                std::ostringstream message;
                message << "CompositeFieldProvider: field_array_terms[" << term_index
                        << "] has no potential dataset";
                throw std::runtime_error(message.str());
            }
            phi_total += scale * *sample.potential;
        }
        return phi_total;
    }
    
    /**
     * @brief Get number of field terms
     */
    void validate_contact_approach(const Vec3& a, const Vec3& b) const override {
        for (const auto& term : terms_)
            if (term.native_provider)
                term.native_provider->validate_contact_approach(a, b);
    }
    size_t num_terms() const { return terms_.size(); }
    
private:
    static const char* status_name(FieldSampleStatus status) {
        switch (status) {
            case FieldSampleStatus::Valid:
                return "Valid";
            case FieldSampleStatus::InvalidField:
                return "InvalidField";
            case FieldSampleStatus::InvalidPosition:
                return "InvalidPosition";
            case FieldSampleStatus::OutsideGrid:
                return "OutsideGrid";
            case FieldSampleStatus::InvalidMask:
                return "InvalidMask";
            case FieldSampleStatus::NonFiniteData:
                return "NonFiniteData";
            case FieldSampleStatus::MissingPotential:
                return "MissingPotential";
            case FieldSampleStatus::InvalidAxisInterval:
                return "InvalidAxisInterval";
        }
        return "Unknown";
    }

    std::shared_ptr<const ICARION::geometry::IConductorGeometry> geometry_;
    std::vector<FieldTerm> terms_;                    ///< Field array terms
    const ICARION::config::DomainConfig* domain_;     ///< Domain config (for DC/RF voltages)
    std::optional<ICARION::config::DomainConfig> analytical_overlay_domain_;
    std::unique_ptr<ICARION::config::AnalyticalFieldModel> analytical_overlay_model_;
};

// An immutable evaluation frame: only supported discontinuous coefficients are
// frozen; smooth coefficients and analytical RF retain the actual stage time.
class CompositeFieldIntervalView final : public IFieldProvider {
    const CompositeFieldProvider& parent_;
    const double begin_,end_;
    const std::vector<std::optional<double>> factors_;
public:
    CompositeFieldIntervalView(const CompositeFieldProvider& parent,double begin,double end,
                               std::vector<std::optional<double>> factors)
        :parent_(parent),begin_(begin),end_(end),factors_(std::move(factors)){}
    Vec3 get_E(const Vec3& p) const override{return get_E(p,begin_);}
    Vec3 get_E(const Vec3& p,double t) const override{return get_E_for_trajectory(p,t,0);}
    Vec3 get_E_for_trajectory(const Vec3& p,double t,std::size_t id) const override {
        if(!std::isfinite(t) || t<begin_ || t>end_)throw std::runtime_error("Field stage outside its owned time interval");
        return parent_.evaluate_interval(p,t,id,ICARION::timefield::Side::Point,&factors_);
    }
    double get_phi(const Vec3& p) const override{return parent_.get_phi(p);}
    std::shared_ptr<const ICARION::geometry::IConductorGeometry> conductor_geometry() const override {
        return parent_.conductor_geometry();
    }
    void validate_contact_approach(const Vec3& a,const Vec3& b) const override {
        parent_.validate_contact_approach(a,b);
    }
};
inline std::unique_ptr<IFieldProvider> CompositeFieldProvider::interval_view(double begin,double end) const {
    if(!(end>begin))throw std::invalid_argument("Nonadvancing field interval");
    if(auto next=next_discontinuity(begin);next && end>*next)
        throw std::invalid_argument("Field interval crosses a discontinuity");
    std::vector<std::optional<double>> factors(terms_.size());bool any=false;
    for(std::size_t i=0;i<terms_.size();++i)if(terms_[i].field_array || terms_[i].native_provider)
        if(auto clock=field_array_square_clock(terms_[i])) {
            factors[i]=terms_[i].twims_offset_V+(clock->high(begin,ICARION::timefield::Side::Right)
                       ?terms_[i].twims_amplitude_V:-terms_[i].twims_amplitude_V);
            any=true;
        }
    if(!any)return {};
    return std::make_unique<CompositeFieldIntervalView>(*this,begin,end,std::move(factors));
}
