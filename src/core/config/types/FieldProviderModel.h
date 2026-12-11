// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "IFieldModel.h"
#include <memory>

// Forward declaration of grid/map field provider (lives in global namespace)
class IFieldProvider;

namespace ICARION::config {

/**
 * @brief Field model wrapper around an IFieldProvider (grid/map fields).
 *
 * Provides E-field sampling through the same interface as analytical models,
 * enabling SSOT for field access in forces/integrators.
 */
class FieldProviderModel : public IFieldModel {
public:
    explicit FieldProviderModel(std::shared_ptr<::IFieldProvider> provider)
        : provider_(std::move(provider)) {}

    Vec3 E(const Vec3& global_pos, double t) const override;
    Vec3 E_for_trajectory_sided(const Vec3&,double,std::size_t,timefield::Side) const override;
    std::unique_ptr<IFieldModel> prepare_interval(double,double) const override;
    bool is_discontinuity(double) const override;
    std::optional<double> next_discontinuity(double) const override;
    void validate_contact_approach(const Vec3& a, const Vec3& b) const override;
    Vec3 E_for_trajectory(const Vec3& p, double t, std::size_t id) const override;
    std::shared_ptr<const geometry::IConductorGeometry> conductor_geometry() const override;

  private:
    std::shared_ptr<::IFieldProvider> provider_;
};

} // namespace ICARION::config
