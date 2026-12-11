// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "core/config/types/FieldProviderModel.h"
#include "core/integrator/strategies/RK4Strategy.h"
#include "core/io/fieldArrayLoader.h"
#include "core/physics/forces/ElectricFieldForce.h"
#include "core/physics/forces/ForceRegistry.h"
#include "fieldsolver/backends/fem_tet/FemTetBackend.h"
#include "fieldsolver/backends/fem_tet/TetP2.h"
#include "fieldsolver/utils/IFieldProvider.h"
#include "fieldsolver/utils/NativeTetFieldProvider.h"
#include <algorithm>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>
using namespace ICARION::fieldsolver::fem_tet;
namespace {
TetMesh tilted_tet() {
    TetMesh mesh;
    // Face x+z=0 is tilted with respect to the Cartesian grid.
    mesh.nodes = {{0, 0, 0}, {1, 0, -1}, {0, 1, 0}, {0, 0, 1}};
    mesh.tets.push_back({{0, 1, 2, 3}, 1});
    return mesh;
}
double phi(const Vec3& p, int order) {
    return 3 * p.x - 2 * p.y + 4 * p.z + (order == 2 ? p.x * p.x - p.z * p.z : 0);
}
} // namespace
TEST_CASE("Native FEM lookup preserves P1 and P2 fields near tilted faces", "[native_tet]") {
    for (int order : {1, 2}) {
        auto mesh = tilted_tet();
        std::vector<double> values;
        for (const auto& p : mesh.nodes)
            values.push_back(phi(p, order));
        if (order == 2) {
            auto topology = build_tet_p2_topology(mesh);
            for (const auto& edge : topology.edges) {
                auto midpoint = (mesh.nodes[edge.first] + mesh.nodes[edge.second]) * 0.5;
                values.push_back(phi(midpoint, order));
            }
        }
        auto solved = restore_tet_field(mesh, values, order);
        TetQueryCache cache;
        for (double distance : {1e-3, 1e-6, 1e-9}) {
            Vec3 p{0.2, 0.2, -0.2 + distance};
            auto a = solved->sample_point(p, cache);
            auto b = solved->sample_points({p})[0];
            REQUIRE(a.valid);
            REQUIRE(b.valid);
            // Analytic polynomial reproduction: tolerance only covers binary64
            // affine mapping and basis evaluation, not discretization error.
            CHECK(a.potential_V == Catch::Approx(phi(p, order)).epsilon(0).margin(2e-13));
            CHECK(a.electric_field_V_per_m.x ==
                  Catch::Approx(-3 - (order == 2 ? 2 * p.x : 0)).epsilon(0).margin(2e-13));
            CHECK(a.electric_field_V_per_m.y == Catch::Approx(2).epsilon(0).margin(2e-13));
            CHECK(a.electric_field_V_per_m.z ==
                  Catch::Approx(-4 + (order == 2 ? 2 * p.z : 0)).epsilon(0).margin(2e-13));
            CHECK(a.potential_V == Catch::Approx(b.potential_V).epsilon(0).margin(2e-13));
        }
        CHECK(cache.locality_hits == 2);
        CHECK(cache.indexed_queries == 1);
        CHECK_FALSE(solved->sample_point({0.2, 0.2, -0.3}, cache).valid);
        CHECK_FALSE(solved->sample_point({10, 0, 0}, cache).valid);
        CHECK_THROWS(solved->sample_point({std::numeric_limits<double>::quiet_NaN(), 0, 0}, cache));
    }
}
TEST_CASE("Native FEM restoration rejects corrupted state", "[native_tet]") {
    auto mesh = tilted_tet();
    CHECK_THROWS(restore_tet_field(mesh, {0}, 1));
    CHECK_THROWS(restore_tet_field(mesh, {0, 0, 0, 0}, 3));
    CHECK_THROWS(restore_tet_field(mesh, {0, 0, 0, std::numeric_limits<double>::infinity()}, 1));
    mesh.tets[0].nodes[0] = 9;
    CHECK_THROWS(restore_tet_field(mesh, {0, 0, 0, 0}, 1));
}
TEST_CASE("Native FEM indexed misses remain bounded and cache transitions stay exact",
          "[native_tet]") {
    TetMesh mesh;
    std::vector<double> values;
    for (int k = 0; k < 10; ++k)
        for (int j = 0; j < 10; ++j)
            for (int i = 0; i < 10; ++i) {
                int first = static_cast<int>(mesh.nodes.size());
                const Vec3 offset{2.0 * i, 2.0 * j, 2.0 * k};
                for (const Vec3 p : {Vec3{0, 0, 0}, Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}) {
                    auto x = offset + p;
                    mesh.nodes.push_back(x);
                    values.push_back(phi(x, 1));
                }
                mesh.tets.push_back({{first, first + 1, first + 2, first + 3}, 1});
            }
    auto solved = restore_tet_field(std::move(mesh), std::move(values), 1);
    TetQueryCache cache;
    for (const auto p : {Vec3{0.1, 0.1, 0.1}, Vec3{18.1, 18.1, 18.1}, Vec3{8.1, 10.1, 12.1}}) {
        const auto a = solved->sample_point(p, cache);
        REQUIRE(a.valid);
        CHECK(a.potential_V == Catch::Approx(phi(p, 1)).epsilon(0).margin(1e-12));
    }
    const auto before = cache.tested_tetrahedra;
    CHECK_FALSE(solved->sample_point({9.5, 9.5, 9.5}, cache).valid);
    // This sparse fixture has 1000 elements. A miss must inspect nearby bins,
    // rather than visit every tetrahedron as the legacy fallback does.
    CHECK(cache.tested_tetrahedra - before < 100);
}
TEST_CASE("Vacuum FEM sample does not require a Cartesian stencil through a conductor",
          "[native_tet]") {
    auto mesh = tilted_tet();
    std::vector<double> values;
    for (const auto& p : mesh.nodes)
        values.push_back(phi(p, 1));
    auto solved = restore_tet_field(std::move(mesh), std::move(values), 1);
    FieldArray grid;
    grid.nx = grid.ny = grid.nz = 2;
    grid.xs = {0.15, 0.25};
    grid.ys = {0.15, 0.25};
    grid.zs = {-0.3, -0.1};
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    grid.Ex.assign(8, nan);
    grid.Ey.assign(8, nan);
    grid.Ez.assign(8, nan);
    grid.phi.assign(8, nan);
    grid.valid_mask.assign(8, 0);
    TetQueryCache cache;
    for (std::size_t k = 0; k < 2; ++k)
        for (std::size_t j = 0; j < 2; ++j)
            for (std::size_t i = 0; i < 2; ++i) {
                auto sample = solved->sample_point({grid.xs[i], grid.ys[j], grid.zs[k]}, cache);
                const auto index = i + 2 * (j + 2 * k);
                if (sample.valid) {
                    grid.valid_mask[index] = 1;
                    grid.phi[index] = sample.potential_V;
                    grid.Ex[index] = sample.electric_field_V_per_m.x;
                    grid.Ey[index] = sample.electric_field_V_per_m.y;
                    grid.Ez[index] = sample.electric_field_V_per_m.z;
                }
            }
    const Vec3 p{0.2, 0.2, -0.2 + 1e-6};
    CHECK(interpolate_field_checked(grid, p, FieldEvaluationMethod::TrilinearPhiGradient).status ==
          FieldSampleStatus::InvalidMask);
    CHECK(interpolate_field_checked(grid, p, FieldEvaluationMethod::StoredField).status ==
          FieldSampleStatus::InvalidMask);
    const auto direct = solved->sample_point(p, cache);
    REQUIRE(direct.valid);
    CHECK(direct.potential_V == Catch::Approx(phi(p, 1)).epsilon(0).margin(2e-13));
    // The other side of the tilted face remains unavailable; the native
    // sampler must not extrapolate across it or turn failure into a valid zero.
    CHECK_FALSE(solved->sample_point({0.2, 0.2, -0.2 - 1e-6}, cache).valid);
}

TEST_CASE("Native P2 applied field has convergent collision-free RK4 energy",
          "[native_tet][energy]") {
    auto mesh = tilted_tet();
    auto topology = build_tet_p2_topology(mesh);
    std::vector<double> values;
    for (const auto& p : mesh.nodes)
        values.push_back(phi(p, 2));
    for (const auto& edge : topology.edges)
        values.push_back(phi((mesh.nodes[edge.first] + mesh.nodes[edge.second]) * 0.5, 2));
    auto solved = restore_tet_field(std::move(mesh), std::move(values), 2);
    auto geometry_mesh = solved->native_mesh();
    geometry_mesh.boundary_faces = {{{0, 1, 2}, 1}, {{0, 1, 3}, 1}, {{0, 2, 3}, 1}, {{1, 2, 3}, 1}};
    ICARION::fieldsolver::LoadedNativeTetField loaded;
    loaded.field = restore_tet_field(geometry_mesh, solved->native_potential(), 2);
    Json::Value geometry;
    geometry["contract"] = "analytic_physical_mesh_intersection_v1";
    for (double d : {-2., 2.}) {
        Json::Value p(Json::arrayValue);
        for (int i = 0; i < 3; ++i)
            p.append(d);
        geometry["reference_box_m"].append(p);
    }
    geometry["maximum_conductor_deviation_m"] = 0.;
    geometry["reference_boundary_tags"].append(1);
    geometry["conductors"] = Json::Value(Json::arrayValue);
    loaded.physical_geometry =
        std::make_shared<ICARION::fieldsolver::NativePhysicalGeometry>(geometry);
    loaded.physical_geometry->validate_mesh(geometry_mesh);
    auto provider =
        std::make_shared<ICARION::fieldsolver::NativeTetFieldProvider>(std::move(loaded));
    ICARION::config::DomainConfig domain;
    domain.geometry.radius_m = 2;
    domain.geometry.length_m = 2;
    domain.finalize();
    ICARION::config::FieldProviderModel model(provider);
    ICARION::physics::ForceRegistry registry(domain);
    registry.set_field_model(&model);
    registry.add_force(std::make_unique<ICARION::physics::ElectricFieldForce>(provider));
    // Normalized manufactured particle; all stages remain strictly interior.
    ICARION::core::IonState initial;
    initial.pos = {0.2, 0.2, 0.2};
    initial.vel = {0.1, -0.03, 0.05};
    initial.mass_kg = 1;
    initial.ion_charge_C = 1;
    initial.active = true;
    initial.born = true;
    auto energy = [](Vec3 p, Vec3 v) {
        return 0.5 * (v.x * v.x + v.y * v.y + v.z * v.z) + phi(p, 2);
    };
    const double e0 = energy(initial.pos, initial.vel);
    std::vector<double> errors;
    for (int steps : {2, 4, 8}) {
        auto ions = ICARION::core::IonEnsemble::from_legacy({initial});
        ICARION::integrator::RK4Strategy rk4;
        double drift = 0;
        const double dt = 0.2 / steps;
        for (int i = 0; i < steps; ++i) {
            rk4.step(ions, 0, i * dt, dt, registry);
            auto p = ions.get_pos(0), v = ions.get_vel(0);
            TetQueryCache cache;
            REQUIRE(solved->sample_point(p, cache).valid);
            drift = std::max(drift, std::abs((energy(p, v) - e0) / e0));
        }
        errors.push_back(drift);
        std::cout << "native_P2_RK4 steps=" << steps << " relative_energy_drift=" << drift << '\n';
    }
    // Smooth linear acceleration from a quadratic potential: halving dt must
    // improve substantially before roundoff; the bound is fixture-specific.
    CHECK(errors[1] < errors[0] / 8);
    CHECK(errors[2] < errors[1] / 8);
    CHECK(errors[2] < 1e-8);
}

TEST_CASE("Native restoration enforces an explicit index allocation budget",
          "[native_tet][safety]") {
    CHECK_THROWS(restore_tet_field(tilted_tet(), {0, 0, 0, 0}, 1, 0));
}
