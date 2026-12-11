// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "core/physics/spacecharge/ISpaceChargeModel.h"
#include "fieldsolver/backends/fem_tet/FemTetBackend.h"

namespace ICARION::physics {

struct FemSpaceChargeTimings {
    double packing_seconds = 0.0;
    double pairs_seconds = 0.0;
    double total_seconds = 0.0;
    std::size_t active_ions = 0;
    bool completed = false;
    fieldsolver::fem_tet::FemReactionTimings reaction;
};

// Explicit small-ensemble reference model. Global vacuum mesh, fixed electrodes,
// exact unsoftened pair forces plus the adjoint gradient of discrete induced
// energy (including source dependence). The production
// factory verifies external FieldArray provenance before constructing this model.
class SpaceChargeFemReactionModel final : public ISpaceChargeModel {
  public:
    explicit SpaceChargeFemReactionModel(const fieldsolver::PreparedFieldProblem& problem);
    void update_fields(const core::IonEnsemble& ions, double time_s) override;
    bool supports_energy_diagnostics() const override { return true; }
    SpaceChargeEnergy evaluate_energy(const core::IonEnsemble& ions) override;
    core::Vec3 sample_electric_field(std::size_t ion_idx) const override;
    std::string name() const override {
        return "SpaceChargeFemReactionModel";
    }
    std::size_t updates() const {
        return updates_;
    }
    const FemSpaceChargeTimings& last_timings() const {
        return timings_;
    }

  private:
    fieldsolver::fem_tet::FemTetReactionSolver reaction_;
    std::vector<core::Vec3> fields_;
    std::size_t updates_ = 0;
    FemSpaceChargeTimings timings_;
};

} // namespace ICARION::physics
