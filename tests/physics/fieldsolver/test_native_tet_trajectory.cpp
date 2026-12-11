// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "core/config/types/FieldProviderModel.h"
#include "core/integrator/boundaries/CylindricalAbsorptionStep.h"
#include "core/physics/forces/ElectricFieldForce.h"
#include "fieldsolver/utils/NativeTetFieldProvider.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <iostream>
using namespace ICARION;
namespace {
Json::Value planar_geometry() {
    Json::Value g;
    g["contract"] = "analytic_physical_mesh_intersection_v1";
    for (double d : {-2., 2.}) {
        Json::Value p(Json::arrayValue);
        for (int i = 0; i < 3; ++i)
            p.append(d);
        g["reference_box_m"].append(p);
    }
    g["maximum_conductor_deviation_m"] = 0.;
    g["reference_boundary_tags"].append(1);
    Json::Value b;
    b["kind"] = "halfspaces";
    b["id"] = "plane";
    b["boundary_tags"].append(2);
    Json::Value plane(Json::arrayValue);
    for (double x : {1., 0., 0., 0.})
        plane.append(x);
    b["planes"].append(plane);
    g["conductors"].append(b);
    return g;
}
std::shared_ptr<fieldsolver::NativeTetFieldProvider> provider() {
    using namespace fieldsolver;
    using namespace fem_tet;
    TetMesh m;
    m.nodes = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    m.tets.push_back({{0, 1, 2, 3}, 1});
    m.boundary_faces = {{{0, 1, 2}, 1}, {{0, 1, 3}, 1}, {{0, 2, 3}, 2}, {{1, 2, 3}, 1}};
    LoadedNativeTetField loaded;
    loaded.physical_geometry = std::make_shared<NativePhysicalGeometry>(planar_geometry());
    loaded.physical_geometry->validate_mesh(m);
    loaded.field = restore_tet_field(m, {0, 1, 0, 0}, 1);
    return std::make_shared<NativeTetFieldProvider>(std::move(loaded));
}
} // namespace
TEST_CASE("Native CPU RK4 localizes physical plane contact without sampling conductor",
          "[native_trajectory]") {
    for (double dt : {.02, .01, .005}) {
        auto p = provider();
        config::FieldProviderModel model(p);
        config::DomainConfig domain;
        domain.geometry.radius_m = 2.;
        domain.geometry.length_m = 2.;
        physics::ForceRegistry registry(domain);
        registry.set_field_model(&model);
        registry.add_force(std::make_unique<physics::ElectricFieldForce>(p));
        IonState initial;
        initial.pos = {.2, .2, .2};
        initial.vel = {-1, 0, 0};
        initial.mass_kg = 1.;
        initial.ion_charge_C = 1.;
        initial.active = initial.born = true;
        auto ensemble = core::IonEnsemble::from_legacy({initial});
        integrator::RK4Strategy rk;
        double t = 0.;
        bool absorbed = false;
        for (int n = 0; n < 100 && !absorbed; ++n) {
            auto result = integrator::step_absorbing_cylinder(rk, ensemble, 0, t, dt, registry,
                                                              domain, &p->physical_geometry());
            t += result.elapsed_s;
            absorbed = result.absorbed;
        }
        REQUIRE(absorbed);
        CHECK(t == Catch::Approx(std::sqrt(1.4) - 1).epsilon(0).margin(3e-12));
        CHECK(ensemble.get_pos(0).x == Catch::Approx(0).epsilon(0).margin(2e-15));
        CHECK(ensemble.get_vel(0).x == Catch::Approx(-std::sqrt(1.4)).epsilon(0).margin(3e-12));
    }
}
TEST_CASE("Native CPU RK4 preserves energy without contact and fails closed at numerical gaps",
          "[native_trajectory]") {
    auto p = provider();
    config::FieldProviderModel model(p);
    config::DomainConfig domain;
    domain.geometry.radius_m = 2.;
    domain.geometry.length_m = 2.;
    physics::ForceRegistry registry(domain);
    registry.set_field_model(&model);
    registry.add_force(std::make_unique<physics::ElectricFieldForce>(p));
    IonState initial;
    initial.pos = {.2, .2, .2};
    initial.vel = {.1, 0, 0};
    initial.mass_kg = 1.;
    initial.ion_charge_C = 1.;
    initial.active = initial.born = true;
    auto ensemble = core::IonEnsemble::from_legacy({initial});
    integrator::RK4Strategy rk;
    double before = .5 * .1 * .1 + p->get_phi(initial.pos);
    for (int i = 0; i < 20; ++i) {
        auto result = integrator::step_absorbing_cylinder(rk, ensemble, 0, i * .001, .001, registry,
                                                          domain, &p->physical_geometry());
        REQUIRE_FALSE(result.absorbed);
    }
    auto v = ensemble.get_vel(0);
    CHECK(.5 * (v.x * v.x + v.y * v.y + v.z * v.z) + p->get_phi(ensemble.get_pos(0)) ==
          Catch::Approx(before).epsilon(0).margin(3e-14));
    ensemble.set_pos(0, {.5, .4, .05});
    ensemble.set_vel(0, {10, 0, 0});
    auto pos = ensemble.get_pos(0), vel = ensemble.get_vel(0);
    CHECK_THROWS(integrator::step_absorbing_cylinder(rk, ensemble, 0, 0., .1, registry, domain,
                                                     &p->physical_geometry()));
    CHECK(ensemble.get_pos(0).x == pos.x);
    CHECK(ensemble.get_vel(0).x == vel.x);
    CHECK(ensemble.is_active(0));
}

TEST_CASE("Physical RK4 segment guard prevents tunneling and resolves grazing contacts",
          "[native_trajectory]") {
    for (int geometry_case : {0, 1, 2, 3})
        for (double dt : {.1, .02, .01}) {
            INFO("geometry_case=" << geometry_case << " dt=" << dt);
            auto g = planar_geometry();
            auto& body = g["conductors"][0];
            if (geometry_case == 0) {
                body["planes"] = Json::Value(Json::arrayValue);
                for (auto a :
                     {std::array<double, 4>{1, 0, 0, .21}, std::array<double, 4>{-1, 0, 0, -.2}}) {
                    Json::Value p(Json::arrayValue);
                    for (double x : a)
                        p.append(x);
                    body["planes"].append(p);
                }
            } else {
                body.removeMember("planes");
                body["kind"] = "sphere";
                body["radius_m"] = .1;
                for (double v : {.5, 0., .5})
                    body["center_m"].append(v);
            }
            fieldsolver::NativePhysicalGeometry physical(g);
            config::DomainConfig domain;
            domain.geometry.radius_m = 2.;
            domain.geometry.length_m = 2.;
            physics::ForceRegistry registry(domain);
            IonState initial;
            initial.pos = {0.,
                           geometry_case == 0   ? 0.
                           : geometry_case == 1 ? .1
                           : geometry_case == 2 ? .100001
                                                : .099999,
                           .5};
            initial.vel = {10., 0, 0};
            initial.mass_kg = 1.;
            initial.active = initial.born = true;
            auto ions = core::IonEnsemble::from_legacy({initial});
            integrator::RK4Strategy rk;
            double t = 0.;
            bool absorbed = false;
            for (int n = 0; n < 100 && !absorbed && t < .1; ++n) {
                auto result = integrator::step_absorbing_cylinder(
                    rk, ions, 0, t, std::min(dt, .1 - t), registry, domain, &physical);
                t += result.elapsed_s;
                absorbed = result.absorbed;
            }
            if (geometry_case == 2) {
                CHECK_FALSE(absorbed);
                CHECK(ions.get_pos(0).x == Catch::Approx(1.).epsilon(0).margin(1e-12));
            } else {
                REQUIRE(absorbed);
                double expected = geometry_case == 0 ? .02
                                  : geometry_case == 1
                                      ? .05
                                      : (.5 - std::sqrt(.1 * .1 - .099999 * .099999)) / 10.;
                std::cout << "native_contact geometry=" << geometry_case << " dt=" << dt
                          << " time_error_s=" << t - expected << '\n';
                // 1 pm localization / 10 m/s is 0.1 ps. The 2 ps bound
                // covers root conditioning and binary64 substep accumulation.
                CHECK(t == Catch::Approx(expected).epsilon(0).margin(2e-12));
            }
        }
}

TEST_CASE("Analytic sphere clearance retains the sign lost by norm subtraction",
          "[native_trajectory][geometry]") {
    auto g = planar_geometry();
    auto& b = g["conductors"][0];
    b.removeMember("planes");
    b["kind"] = "sphere";
    b["radius_m"] = .1;
    for (double v : {.5, 0., .5})
        b["center_m"].append(v);
    fieldsolver::NativePhysicalGeometry physical(g);
    for (double dx : {1e-8, 1e-10, 1e-12}) {
        auto point = physical.classify({.5 - dx, .1, .5});
        REQUIRE(point.kind == geometry::PhysicalPointKind::Vacuum);
        CHECK(point.vacuum_distance_m > 0.);
    }
    CHECK(physical.classify({.5, .1, .5}).kind == geometry::PhysicalPointKind::Boundary);
    CHECK(physical.classify({.5, .099999, .5}).kind ==
          geometry::PhysicalPointKind::ConductorInterior);
}
