// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "core/geometry/IConductorGeometry.h"
#include "fieldsolver/backends/fem_tet/TetMeshIO.h"
#include <json/json.h>
#include <memory>
#include <vector>

namespace ICARION::fieldsolver {
// Version-one scope: exact analytic sphere/exterior sphere and convex halfspaces.
// No implicit equivalence with an arbitrary external STEP/CAD model.
class NativePhysicalGeometry final : public geometry::IConductorGeometry {
  public:
    explicit NativePhysicalGeometry(const Json::Value& description);
    explicit NativePhysicalGeometry(const std::string& description_json);
    geometry::PhysicalPoint classify(const Vec3& p) const override;
    std::optional<geometry::ConductorContact> first_contact(const Vec3& a,
                                                            const Vec3& b) const override;
    const std::string& identity() const override {
        return identity_;
    }
    const Json::Value& description() const {
        return description_;
    }
    bool in_reference_box(const Vec3& p) const;
    // Validates manifold boundary ownership, surface identities/orientation and
    // computes a conservative analytic face-deviation bound, not a CAD assertion.
    double validate_mesh(const fem_tet::TetMesh& mesh) const;
    double maximum_deviation_m() const {
        return maximum_deviation_m_;
    }

  private:
    struct Body {
        std::string id, kind;
        Vec3 center;
        double radius = 0.;
        std::vector<std::array<double, 4>> planes;
        std::vector<int> tags;
        double distance(const Vec3& p) const;
        Vec3 normal(const Vec3& p) const;
        std::optional<double> entry(const Vec3& a, const Vec3& b) const;
        double triangle_deviation(const Vec3& a, const Vec3& b, const Vec3& c) const;
    };
    Json::Value description_;
    std::string identity_;
    Vec3 box_min_, box_max_;
    double maximum_deviation_m_ = 0.;
    std::vector<Body> bodies_;
    std::vector<int> reference_tags_;
};
std::string native_sha256(const void* data, std::size_t bytes);
std::string native_file_sha256(const std::string& path);
} // namespace ICARION::fieldsolver
