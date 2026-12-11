// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "NativeTetFieldProvider.h"
#include <array>
#include <cmath>
#include <sstream>
#include <stdexcept>
namespace ICARION::fieldsolver {
NativeTetFieldProvider::NativeTetFieldProvider(LoadedNativeTetField field)
    : loaded_(std::move(field)) {
    if (!loaded_.field || !loaded_.physical_geometry)
        throw std::invalid_argument(
            "Native provider requires coefficients and independent physical geometry");
}
NativeTetFieldProvider::NativeTetFieldProvider(const std::filesystem::path& path,
                                               const NativeTetLoadLimits& limits)
    : NativeTetFieldProvider(load_native_tet_field(path, limits)) {}
NativeFieldSample NativeTetFieldProvider::sample_checked(const Vec3& p,
                                                         fem_tet::TetQueryCache& cache) const {
    NativeFieldSample sample;
    if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) {
        sample.status = NativeFieldStatus::InvalidPosition;
        return sample;
    }
    sample.physical = loaded_.physical_geometry->classify(p);
    if (sample.physical.kind == geometry::PhysicalPointKind::ConductorInterior) {
        sample.status = NativeFieldStatus::InsideConductor;
        return sample;
    }
    if (sample.physical.kind == geometry::PhysicalPointKind::Boundary) {
        sample.status = NativeFieldStatus::PhysicalBoundary;
        return sample;
    }
    if (!loaded_.physical_geometry->in_reference_box(p)) {
        sample.status = NativeFieldStatus::OutsideReferenceBox;
        return sample;
    }
    sample.value = loaded_.field->sample_point(p, cache);
    sample.status =
        sample.value.valid ? NativeFieldStatus::ValidVacuum : NativeFieldStatus::VacuumOutsideMesh;
    if (sample.value.valid && (!std::isfinite(sample.value.potential_V) ||
                               !std::isfinite(sample.value.electric_field_V_per_m.x) ||
                               !std::isfinite(sample.value.electric_field_V_per_m.y) ||
                               !std::isfinite(sample.value.electric_field_V_per_m.z)))
        sample.status = NativeFieldStatus::InvalidData;
    return sample;
}
NativeFieldSample NativeTetFieldProvider::require_sample(const Vec3& p,
                                                         fem_tet::TetQueryCache& cache) const {
    auto sample = sample_checked(p, cache);
    if (sample.status != NativeFieldStatus::ValidVacuum) {
        std::ostringstream message;
        message << "NativeTetFieldProvider: " << status_name(sample.status) << " at (" << p.x
                << ", " << p.y << ", " << p.z << ") m; field failure is not a particle-loss event";
        throw std::runtime_error(message.str());
    }
    return sample;
}
Vec3 NativeTetFieldProvider::get_E(const Vec3& p) const {
    fem_tet::TetQueryCache cache;
    return require_sample(p, cache).value.electric_field_V_per_m;
}
Vec3 NativeTetFieldProvider::get_E_for_trajectory(const Vec3& p, double t, std::size_t id) const {
    (void)t;
    // Bounded thread-local direct-mapped cache; sampler owner token invalidates
    // provider switches, so pointer reuse cannot produce stale membership.
    struct Entry {
        std::size_t trajectory = static_cast<std::size_t>(-1);
        fem_tet::TetQueryCache cache;
    };
    thread_local std::array<Entry, 256> entries;
    auto& e = entries[id % entries.size()];
    if (e.trajectory != id) {
        e.trajectory = id;
        e.cache = {};
    }
    return require_sample(p, e.cache).value.electric_field_V_per_m;
}
void NativeTetFieldProvider::validate_contact_approach(const Vec3& a, const Vec3& b) const {
    fem_tet::TetQueryCache cache;
    auto first = loaded_.field->sample_point(a, cache);
    if (!first.valid)
        throw std::runtime_error("Native contact starts outside supported mesh");
    auto last = loaded_.field->sample_point(b, cache);
    std::vector<std::array<double,4>> contact_halfspaces;
    const auto physical = loaded_.physical_geometry->classify(b);
    if (physical.kind == geometry::PhysicalPointKind::Boundary) {
        for (const auto& body : loaded_.physical_geometry->description()["conductors"])
            if (body["id"].asString() == physical.conductor_id && body["kind"] == "halfspaces")
                for (const auto& plane : body["planes"])
                    contact_halfspaces.push_back({plane[0].asDouble(),plane[1].asDouble(),
                                                  plane[2].asDouble(),plane[3].asDouble()});
    }
    if (!last.valid ||
        !loaded_.field->supports_segment(a, b, last.tetrahedron_index, contact_halfspaces))
        throw std::runtime_error("Native contact approach lacks continuous mesh support; no "
                                 "extrapolation or loss inference");
}
double NativeTetFieldProvider::get_phi(const Vec3& p) const {
    fem_tet::TetQueryCache cache;
    return require_sample(p, cache).value.potential_V;
}
const char* NativeTetFieldProvider::status_name(NativeFieldStatus s) {
    switch (s) {
    case NativeFieldStatus::ValidVacuum:
        return "ValidVacuum";
    case NativeFieldStatus::PhysicalBoundary:
        return "PhysicalBoundary";
    case NativeFieldStatus::InsideConductor:
        return "InsideConductor";
    case NativeFieldStatus::OutsideReferenceBox:
        return "OutsideReferenceBox";
    case NativeFieldStatus::VacuumOutsideMesh:
        return "VacuumOutsideMesh";
    case NativeFieldStatus::InvalidPosition:
        return "InvalidPosition";
    case NativeFieldStatus::InvalidData:
        return "InvalidData";
    }
    return "InvalidData";
}
} // namespace ICARION::fieldsolver
