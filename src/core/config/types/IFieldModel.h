// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "core/geometry/IConductorGeometry.h"
#include "core/types/Vec3.h"
#include <cstddef>
#include "core/utils/FieldTime.h"
#include <memory>

namespace ICARION::config {

/**
 * @brief Interface for electric/magnetic field models
 *
 * Provides field sampling at a given position/time. Implementations may
 * represent analytical fields or imported maps.
 */
class IFieldModel {
public:
    virtual ~IFieldModel() = default;

    /// Evaluate electric field at global position/time.
    virtual Vec3 E(const Vec3& global_pos, double t) const = 0;
    virtual Vec3 E_for_trajectory(const Vec3& p, double t, std::size_t id) const {
        (void)id;
        return E(p, t);
    }
    virtual Vec3 E_for_trajectory_sided(const Vec3& p, double t, std::size_t id,
            ICARION::timefield::Side side) const {
        (void)side; return E_for_trajectory(p,t,id);
    }
    // Borrowed interval frame: the source model/provider and input arrays
    // must outlive the returned view, as they do for a scoped engine step.
    virtual std::unique_ptr<IFieldModel> prepare_interval(double begin,double end) const {
        (void)begin;(void)end;return {};
    }
    virtual std::optional<double> integration_interval_end() const { return {}; }
    virtual bool is_discontinuity(double t) const {(void)t;return false;}
    virtual std::optional<double> next_discontinuity(double t) const {
        (void)t; return {};
    }
    virtual std::shared_ptr<const geometry::IConductorGeometry> conductor_geometry() const {
        return {};
    }

    virtual void validate_contact_approach(const Vec3& a, const Vec3& b) const {
        (void)a;
        (void)b;
    }

    /// Evaluate magnetic field at global position/time (default zero).
    virtual Vec3 B(const Vec3& global_pos, double t) const { (void)global_pos; (void)t; return Vec3{0.0, 0.0, 0.0}; }

    /// Whether a magnetic field is provided.
    virtual bool has_B() const { return false; }
};

} // namespace ICARION::config
