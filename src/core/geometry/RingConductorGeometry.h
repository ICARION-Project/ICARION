// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "IConductorGeometry.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace ICARION::geometry {
// Closed, finite annular volumes. Coordinates are global, coaxial with z.
struct RingVolume {
    std::string id;
    double ri, ro, z0, z1;
};
class RingConductorGeometry final : public IConductorGeometry {
  public:
    RingConductorGeometry(std::vector<RingVolume> rings, std::string identity)
        : rings_(std::move(rings)), identity_(std::move(identity)) {
        if (rings_.empty())
            throw std::invalid_argument("No ring conductors");
        std::sort(rings_.begin(), rings_.end(),
                  [](const auto& a, const auto& b) { return a.z0 < b.z0; });
        for (const auto& r : rings_)
            if (r.id.empty() || !(r.ri > 0 && r.ro > r.ri && r.z1 > r.z0) ||
                !std::isfinite(r.ri + r.ro + r.z0 + r.z1))
                throw std::invalid_argument("Invalid ring conductor");
        for (size_t i = 0; i < rings_.size(); ++i)
            if (rings_[i].ri != rings_[0].ri || rings_[i].ro != rings_[0].ro ||
                (i && rings_[i].z0 <= rings_[i - 1].z1))
                throw std::invalid_argument(
                    "Ring stack requires identical radii and disjoint axial slabs");
    }
    const std::string& identity() const override {
        return identity_;
    }
    bool radial_domain_is_numerical_limit() const override {
        return true;
    }
    const std::vector<RingVolume>& rings() const {
        return rings_;
    }
    PhysicalPoint classify(const Vec3& p) const override {
        finite(p);
        PhysicalPoint out;
        out.vacuum_distance_m = std::numeric_limits<double>::infinity();
        const double radius = std::hypot(p.x, p.y);
        const double dr = std::max(rings_[0].ri - radius, radius - rings_[0].ro);
        auto next = std::upper_bound(rings_.begin(), rings_.end(), p.z,
                                     [](double z, const auto& r) { return z < r.z0; });
        double dz = std::numeric_limits<double>::infinity();
        if (next != rings_.end())
            dz = next->z0 - p.z;
        if (next != rings_.begin()) {
            const auto& r = *std::prev(next);
            const double axial = std::max(r.z0 - p.z, p.z - r.z1);
            dz = std::min(dz, axial);
            if (dr <= 0 && axial <= 0) {
                const double d = std::max(dr, axial);
                return {d < 0 ? PhysicalPointKind::ConductorInterior : PhysicalPointKind::Boundary,
                        d, r.id};
            }
        }
        out.vacuum_distance_m = std::hypot(std::max(0., dr), std::max(0., dz));
        return out;
    }
    std::optional<ConductorContact> first_contact(const Vec3& a, const Vec3& b) const override {
        finite(a);
        finite(b);
        std::optional<ConductorContact> best;
        using L = long double;
        const L dx = L(b.x) - a.x, dy = L(b.y) - a.y, dz = L(b.z) - a.z;
        const double zmin = std::min(a.z, b.z), zmax = std::max(a.z, b.z);
        auto first = std::lower_bound(rings_.begin(), rings_.end(), zmin,
                                      [](const auto& r, double z) { return r.z1 < z; });
        for (auto it = first; it != rings_.end() && it->z0 <= zmax; ++it) {
            const auto& r = *it;
            auto candidate = [&](L t, int face) {
                if (t < 0 || t > 1 || (best && t > best->fraction))
                    return;
                const L x = L(a.x) + t * dx, y = L(a.y) + t * dy, z = L(a.z) + t * dz,
                        rr = x * x + y * y;
                if (face < 2) {
                    if (z < L(r.z0) || z > L(r.z1))
                        return;
                } else if (rr < L(r.ri) * r.ri || rr > L(r.ro) * r.ro)
                    return;
                Vec3 p{double(x), double(y), double(z)}, n{0, 0, 0};
                if (face < 2) {
                    const double radius = face == 0 ? r.ri : r.ro;
                    const double h = std::hypot(p.x, p.y);
                    if (!(h > 0))
                        throw std::runtime_error("Invalid ring contact");
                    p.x *= radius / h;
                    p.y *= radius / h;
                    const double sign = face == 0 ? -1. : 1.;
                    n = {sign * p.x / radius, sign * p.y / radius, 0};
                } else {
                    p.z = face == 2 ? r.z0 : r.z1;
                    n.z = face == 2 ? -1. : 1.;
                }
                if (!best || t < L(best->fraction))
                    best = ConductorContact{double(t), p, n, r.id};
            };
            if (dz != 0) {
                candidate((L(r.z0) - a.z) / dz, 2);
                candidate((L(r.z1) - a.z) / dz, 3);
            }
            const L A = dx * dx + dy * dy, B = 2 * (L(a.x) * dx + L(a.y) * dy);
            if (A > 0)
                for (int face = 0; face < 2; ++face) {
                    const L radius = face == 0 ? r.ri : r.ro;
                    const L C = (L(a.x) - radius) * (L(a.x) + radius) + L(a.y) * a.y;
                    const L perpendicular =
                        std::abs(std::fma(L(a.x), dy, -L(a.y) * dx)) / std::sqrt(A);
                    const L D = 4 * A * (radius - perpendicular) * (radius + perpendicular);
                    if (D < 0)
                        continue;
                    const L q = -.5L * (B + std::copysign(std::sqrt(D), B));
                    if (q == 0)
                        candidate(-B / (2 * A), face);
                    else {
                        candidate(q / A, face);
                        candidate(C / q, face);
                    }
                }
        }
        return best;
    }

  private:
    static void finite(const Vec3& p) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
            throw std::invalid_argument("Nonfinite ring query");
    }
    std::vector<RingVolume> rings_;
    std::string identity_;
};
} // namespace ICARION::geometry
