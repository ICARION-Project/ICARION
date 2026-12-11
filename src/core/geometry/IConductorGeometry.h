// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "core/types/Vec3.h"
#include <optional>
#include <string>

namespace ICARION::geometry {
enum class PhysicalPointKind { Vacuum, Boundary, ConductorInterior };
struct PhysicalPoint {
    PhysicalPointKind kind = PhysicalPointKind::Vacuum;
    double vacuum_distance_m = 0.;
    std::string conductor_id;
};
struct ConductorContact {
    double fraction = 0.;
    Vec3 position_m;
    Vec3 outward_normal;
    std::string conductor_id;
};
// Physical geometry only. Field availability and particle state are not owned here.
class IConductorGeometry {
  public:
    virtual ~IConductorGeometry() = default;
    virtual PhysicalPoint classify(const Vec3& p) const = 0;
    virtual std::optional<ConductorContact> first_contact(const Vec3& a, const Vec3& b) const = 0;
    virtual const std::string& identity() const = 0;
    // Some domains bound field coverage, not a physical cylindrical wall.
    virtual bool radial_domain_is_numerical_limit() const { return false; }
};
} // namespace ICARION::geometry
