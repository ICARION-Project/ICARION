// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "FieldProviderModel.h"
#include "fieldsolver/utils/IFieldProvider.h"

namespace ICARION::config {

std::unique_ptr<IFieldModel> FieldProviderModel::prepare_interval(double begin,double end) const {
    auto view=provider_?provider_->interval_view(begin,end):nullptr;
    if(!view)return {};
    return std::make_unique<FieldProviderModel>(std::shared_ptr<::IFieldProvider>(std::move(view)));
}
bool FieldProviderModel::is_discontinuity(double t) const {return provider_ && provider_->is_discontinuity(t);}
std::optional<double> FieldProviderModel::next_discontinuity(double t) const {
    return provider_?provider_->next_discontinuity(t):std::optional<double>{};
}
Vec3 FieldProviderModel::E_for_trajectory_sided(const Vec3& p,double t,std::size_t id,timefield::Side side) const {
    return provider_?provider_->get_E_for_trajectory_sided(p,t,id,side):Vec3{};
}
Vec3 FieldProviderModel::E(const Vec3& global_pos, double t) const {
    if (!provider_) {
        return Vec3{0.0, 0.0, 0.0};
    }
    return provider_->get_E(global_pos, t);
}

void FieldProviderModel::validate_contact_approach(const Vec3& a, const Vec3& b) const {
    if (provider_)
        provider_->validate_contact_approach(a, b);
}
Vec3 FieldProviderModel::E_for_trajectory(const Vec3& p, double t, std::size_t id) const {
    return provider_ ? provider_->get_E_for_trajectory(p, t, id) : Vec3{};
}
std::shared_ptr<const geometry::IConductorGeometry> FieldProviderModel::conductor_geometry() const {
    return provider_ ? provider_->conductor_geometry() : nullptr;
}
} // namespace ICARION::config
