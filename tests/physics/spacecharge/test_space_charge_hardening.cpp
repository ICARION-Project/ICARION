// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
#include "core/config/loader/PhysicsConfigLoader.h"
#include "core/config/types/CylindricalGeometry.h"
#include "core/physics/spacecharge/SpaceChargeDirectModel.h"
#include "core/physics/spacecharge/SpaceChargeGridModel.h"
#include "core/physics/spacecharge/SpaceChargeModelFactory.h"
#include "core/physics/spacecharge/poissonSolver.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <numeric>
#include <filesystem>

using namespace ICARION;
using Catch::Approx;
namespace {
core::IonState ion(Vec3 p, double q = ELEM_CHARGE_C) {
    core::IonState a;
    a.pos = p;
    a.ion_charge_C = q;
    a.mass_kg = AMU_TO_KG;
    a.active = true;
    a.born = true;
    return a;
}
config::DomainConfig domain() {
    config::DomainConfig d;
    d.name = "space-charge regression";
    d.instrument = config::Instrument::IMS;
    d.geometry.radius_m = 0.01;
    d.geometry.length_m = 0.02;
    return d;
}
} // namespace

TEST_CASE("Dirichlet values and relative convergence hold at every grid size", "[spacecharge]") {
    for (int n : {16, 32, 48}) {
        const double h = 1.0 / (n - 1);
        Grid3D g(n, n, n, h, h, h);
        PoissonSolver s(g);
        std::vector<char> mask(g.size());
        std::vector<double> values(g.size());
        for (int k = 0; k < n; ++k)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    if (i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1) {
                        mask[g.index(i, j, k)] = 1;
                        values[g.index(i, j, k)] = 1;
                    }
        s.setDirichletMask(mask);
        s.setDirichletValues(values);
        s.solve(EPSILON_0, 1e-10, 3000);
        CHECK(g.phi[g.index(n / 2, n / 2, n / 2)] == Approx(1).margin(1e-8));
        CHECK(g.phi[0] == 1);
        CHECK(s.residualNorm() <= 1.01e-10);
    }
}

TEST_CASE("A failed Poisson solve cannot become a usable field", "[spacecharge]") {
    Grid3D g(16, 16, 16, 0.001, 0.001, 0.001);
    PoissonSolver s(g);
    std::vector<double> rho(g.size());
    rho[g.index(7, 7, 7)] = 1e-6;
    s.setSourceTerm(rho);
    REQUIRE_THROWS(s.solve(EPSILON_0, 1e-12, 1));
    REQUIRE_THROWS(s.setBoundaryConditions(BoundaryConditions::Neumann(0)));
    REQUIRE_THROWS(s.solve(EPSILON_0, 0, 100));
}

TEST_CASE("Space-charge correction vanishes without charge despite applied DC", "[spacecharge]") {
    auto d = domain();
    d.fields.dc.axial_V.constant_value = 10;
    d.fields.dc.radial_V.constant_value = 10;
    physics::SpaceChargeGridModel model(d, std::make_unique<config::CylindricalGeometry>(d), 0, 16);
    auto ions = core::IonEnsemble::from_legacy({ion({0.004, 0, 0.005}, 0)});
    model.update_fields(ions, 0);
    const auto e = model.sample_electric_field(0);
    CHECK(e.x == 0);
    CHECK(e.y == 0);
    CHECK(e.z == 0);
    const auto& g = model.grid();
    CHECK(g.origin_m.z + (g.Nz - 1) * g.dz == Approx(d.geometry.length_m));
    ions.pos_z_data()[0] = 0.019;
    ions.charge_data()[0] = ELEM_CHARGE_C;
    config::CylindricalGeometry geom(d);
    auto rho = deposit_charge(ions, g, &geom);
    CHECK(std::accumulate(rho.begin(), rho.end(), 0.0) * g.dx * g.dy * g.dz ==
          Approx(ELEM_CHARGE_C).epsilon(1e-12));
}

TEST_CASE("CIC conserves charge on the exact upper node and agrees between layouts",
          "[spacecharge]") {
    Grid3D g(8, 8, 8, 1, 1, 1);
    g.origin_m = {0, 0, 0};
    const std::vector<core::IonState> sources{ion({7, 7, 7}), ion({6.5, 3, 2})};
    auto aos = deposit_charge(sources, g);
    auto soa = deposit_charge(core::IonEnsemble::from_legacy(sources), g);
    CHECK(std::accumulate(aos.begin(), aos.end(), 0.0) == Approx(2 * ELEM_CHARGE_C).epsilon(1e-12));
    CHECK(aos == soa);
}

TEST_CASE("Charge removal and sub-threshold stage motion refresh space charge", "[spacecharge]") {
    auto ions = core::IonEnsemble::from_legacy({ion({0.005, 0.005, 0.005}, 1e-14)});
    SpaceChargeSolver s(16, 16, 16, 0.001, 0.001, 0.001, {0, 0, 0});
    s.update(ions);
    const auto before = s.fieldAt({0.007, 0.005, 0.005}).x;
    REQUIRE(before > 0);
    ions.charge_data()[0] = 0;
    s.update(ions);
    CHECK(s.fieldAt({0.007, 0.005, 0.005}).x == 0);
    ions.charge_data()[0] = 1e-14;
    s.update(ions);
    ions.pos_x_data()[0] += 1e-7;
    s.update(ions, true);
    CHECK(s.fieldAt({0.007, 0.005, 0.005}).x != Approx(before).epsilon(1e-7));
}

TEST_CASE("Direct sources exclude inactive and unborn ions", "[spacecharge]") {
    auto a = ion({0, 0, 0}), b = ion({1e-6, 0, 0});
    SECTION("unborn") {
        b.born = false;
    }
    SECTION("inactive") {
        b.active = false;
    }
    auto ions = core::IonEnsemble::from_legacy({a, b});
    physics::SpaceChargeDirectModel model(0);
    model.update_fields(ions, 0);
    CHECK(model.sample_electric_field(0).x == 0);
}

TEST_CASE("Unsupported electrode coupling and GPU requests fail explicitly", "[spacecharge]") {
    config::FullConfig cfg;
    cfg.physics.enable_space_charge = true;
    auto d = domain();
    SECTION("GPU") {
        cfg.physics.space_charge_model_type = config::SpaceChargeModel::GPU;
    }
    SECTION("FieldArray grid") {
        cfg.physics.space_charge_model_type = config::SpaceChargeModel::Grid;
        d.fields.legacy_field_array_file = "field.h5";
    }
    SECTION("curved Orbitrap grid") {
        cfg.physics.space_charge_model_type = config::SpaceChargeModel::Grid;
        d.instrument = config::Instrument::Orbitrap;
    }
    REQUIRE_THROWS(physics::SpaceChargeModelFactory::create(cfg, d, 2));
}

TEST_CASE("Space-charge controls are strict and have shared defaults", "[spacecharge][config]") {
    Json::Value json(Json::objectValue);
    json["collision_model"] = "none";
    const auto defaults = config::PhysicsConfigLoader::load(json);
    CHECK(defaults.space_charge_grid_nodes == physics::space_charge_defaults::grid_nodes);
    CHECK(defaults.space_charge_relative_tolerance ==
          physics::space_charge_defaults::relative_tolerance);
    SECTION("invalid count") {
        json["space_charge_grid_nodes"] = 1;
    }
    SECTION("invalid tolerance") {
        json["space_charge_relative_tolerance"] = 0;
    }
    SECTION("wrong tolerance type") {
        json["space_charge_relative_tolerance"] = "small";
    }
    SECTION("invalid iterations") {
        json["space_charge_max_iterations"] = 0;
    }
    SECTION("unknown control") {
        json["space_charge_tolerence"] = 1e-12;
    }
    SECTION("invalid boolean") {
        json["enable_space_charge"] = "true";
    }
    REQUIRE_THROWS(config::PhysicsConfigLoader::load(json));
}

TEST_CASE("FEM reaction selection requires an explicit reference configuration", "[spacecharge][config]") {
    Json::Value json(Json::objectValue);
    json["collision_model"] = "none";
    json["enable_space_charge"] = true;
    json["space_charge_model"] = "fem_reaction";
    REQUIRE_THROWS(config::PhysicsConfigLoader::load(json));
    json["space_charge_fieldsolver_config"] = "fields/reference.json";
    const auto loaded = config::PhysicsConfigLoader::load(json, "/tmp/icarion-project");
    CHECK(loaded.space_charge_model_type == config::SpaceChargeModel::FemReaction);
    CHECK(std::filesystem::path(loaded.space_charge_fieldsolver_config) == std::filesystem::path("/tmp/icarion-project/fields/reference.json"));
    json["space_charge_model"] = "direct";
    REQUIRE_THROWS(config::PhysicsConfigLoader::load(json));
    json["space_charge_model"] = "fem_reaction";
    json["space_charge_fieldsolver_config"] = 7;
    REQUIRE_THROWS(config::PhysicsConfigLoader::load(json));
}
