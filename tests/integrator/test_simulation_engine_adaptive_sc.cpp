// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "../helpers/TemporaryDirectory.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "core/integrator/SimulationEngine.h"
#include "core/integrator/strategies/RK45Strategy.h"
#include "core/integrator/strategies/RK4Strategy.h"
#include "core/physics/forces/ForceRegistry.h"
#include "core/physics/reactions/NoReactionHandler.h"
#include "core/physics/spacecharge/ISpaceChargeModel.h"
#include "core/types/IonState.h"
#include <cstdlib>
#include <memory>
#include <optional>

using namespace ICARION;
using namespace ICARION::integrator;
using namespace ICARION::physics;
using Catch::Matchers::WithinRel;

namespace {

struct EnvGuard {
    static void set(const char* key, const char* value) {
#ifdef _WIN32
        _putenv_s(key, value ? value : "");
#else
        if (value) setenv(key, value, 1);
        else unsetenv(key);
#endif
    }
    explicit EnvGuard(const char* key, const char* value) : key_(key) {
        const char* existing = std::getenv(key);
        if (existing) prev_ = existing;
        set(key, value);
    }
    ~EnvGuard() {
        if (prev_) {
            set(key_, prev_->c_str());
        } else {
            set(key_, nullptr);
        }
    }
    const char* key_;
    std::optional<std::string> prev_;
};

class DummySpaceChargeModel : public ISpaceChargeModel {
public:
    void update_fields(const core::IonEnsemble&, double) override { ++updates_; }
    core::Vec3 sample_electric_field(std::size_t) const override { return {0.0, 0.0, 0.0}; }
    std::string name() const override { return "dummy_sc"; }
    int updates() const { return updates_; }
private:
    int updates_ = 0;
};

class ConstantSpaceChargeModel : public ISpaceChargeModel {
public:
    explicit ConstantSpaceChargeModel(core::Vec3 field) : field_(field) {}
    void update_fields(const core::IonEnsemble&, double) override { ++updates_; }
    core::Vec3 sample_electric_field(std::size_t) const override { return field_; }
    std::string name() const override { return "constant_sc"; }
    int updates() const { return updates_; }
private:
    core::Vec3 field_;
    int updates_ = 0;
};

config::FullConfig make_config() {
    config::FullConfig cfg;
    cfg.simulation.total_time_s = 2e-9;  // two nanoseconds (one RK45 step)
    cfg.simulation.dt_s = 1e-9;
    cfg.simulation.compute_derived();

    cfg.physics.collision_model = config::CollisionModel::NoCollisions;
    cfg.physics.enable_reactions = false;

    cfg.output.folder = ICARION::tests::temporary_path();
    cfg.output.trajectory_file = "adaptive_sc_test.h5";

    config::DomainConfig dom;
    dom.name = "test";
    dom.instrument = config::Instrument::IMS;
    dom.geometry.length_m = 0.01;
    dom.geometry.radius_m = 0.005;
    dom.environment.temperature_K = 300.0;
    dom.environment.pressure_Pa = 101325.0;
    dom.finalize();
    cfg.domains.push_back(dom);

    return cfg;
}

core::IonState make_ion() {
    core::IonState ion;
    ion.pos = {0.0, 0.0, 0.001};
    ion.vel = {0.0, 0.0, 100.0};
    ion.mass_kg = 100.0 * 1.66053906660e-27;
    ion.ion_charge_C = 1.602176634e-19;
    ion.species_id = "test_species";
    ion.current_domain_index = 0;
    ion.active = true;
    ion.born = true;
    ion.birth_time_s = 0.0;
    return ion;
}

} // namespace

TEST_CASE("SimulationEngine adaptive SC: enabled path executes", "[simulation][adaptive_sc]") {
    EnvGuard adaptive_sc_env("ICARION_ADAPTIVE_SC", nullptr);
    auto cfg = make_config();

    auto sc_model = std::make_shared<DummySpaceChargeModel>();
    auto registry = std::make_shared<ForceRegistry>(cfg.domains[0]);
    registry->set_space_charge_model(sc_model);

    auto integrator = std::make_shared<RK45Strategy>();
    auto reaction_handler = std::make_shared<NoReactionHandler>();

    SimulationEngine engine(cfg, {registry}, integrator, nullptr, reaction_handler);

    std::vector<core::IonState> ions{make_ion()};
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    auto result_ens = engine.run(ensemble);
    auto out = result_ens.to_legacy();

    REQUIRE(out.size() == 1);
    REQUIRE(out[0].pos.z > ions[0].pos.z);
    REQUIRE(sc_model->updates() > 0); // staged SC rebuilds occurred
}

TEST_CASE("Space charge permits an initially empty active set before delayed birth", "[simulation][adaptive_sc]") {
    auto cfg = make_config();
    cfg.simulation.integrator = "RK4";
    auto model = std::make_shared<DummySpaceChargeModel>();
    auto registry = std::make_shared<ForceRegistry>(cfg.domains[0]);
    registry->set_space_charge_model(model);
    auto strategy = std::make_shared<RK4Strategy>();
    auto reactions = std::make_shared<NoReactionHandler>();
    SimulationEngine engine(cfg, {registry}, strategy, nullptr, reactions);
    auto ion = make_ion();
    ion.born = false; ion.active = false; ion.birth_time_s = 1e-9;
    auto ensemble = core::IonEnsemble::from_legacy({ion});
    auto result = engine.run(ensemble);
    CHECK(result.born_data()[0] != 0);
    CHECK(result.pos_z_data()[0] > ion.pos.z);
    CHECK(model->updates() > 1);
}

TEST_CASE("Synchronized SC lands on off-grid births without advancing unborn particles", "[simulation][adaptive_sc]") {
    for (const auto& method : {std::string("RK4"), std::string("RK45")}) {
      for (double birth : {0.75e-9, 1e-14}) {
        auto cfg = make_config();
        cfg.simulation.integrator = method;
        auto model = std::make_shared<DummySpaceChargeModel>();
        auto registry = std::make_shared<ForceRegistry>(cfg.domains[0]);
        registry->set_space_charge_model(model);
        std::shared_ptr<IIntegrationStrategy> strategy;
        if (method == "RK4") strategy = std::make_shared<RK4Strategy>();
        else strategy = std::make_shared<RK45Strategy>();
        SimulationEngine engine(cfg, {registry}, strategy, nullptr, std::make_shared<NoReactionHandler>());
        auto present = make_ion();
        auto delayed = present;
        delayed.birth_time_s = birth;
        delayed.born = false;
        delayed.active = false;
        auto ensemble = core::IonEnsemble::from_legacy({present, delayed});
        const auto result = engine.run(ensemble);
        CHECK(result.born_data()[1]);
        CHECK_THAT(result.time(1), WithinRel(cfg.simulation.total_time_s, 1e-12));
        CHECK_THAT(result.pos_z_data()[1]-delayed.pos.z,
                   WithinRel(delayed.vel.z*(cfg.simulation.total_time_s-delayed.birth_time_s), 1e-8));
        CHECK_THAT(result.pos_z_data()[0]-present.pos.z,
                   WithinRel(present.vel.z*cfg.simulation.total_time_s, 1e-8));
        CHECK(model->updates() < 200);
      }
    }
}

TEST_CASE("SimulationEngine adaptive SC: env guard disables path", "[simulation][adaptive_sc]") {
    EnvGuard guard("ICARION_ADAPTIVE_SC", "0");
    auto cfg = make_config();

    auto sc_model = std::make_shared<DummySpaceChargeModel>();
    auto registry = std::make_shared<ForceRegistry>(cfg.domains[0]);
    registry->set_space_charge_model(sc_model);

    auto integrator = std::make_shared<RK45Strategy>();
    auto reaction_handler = std::make_shared<NoReactionHandler>();

    SimulationEngine engine(cfg, {registry}, integrator, nullptr, reaction_handler);

    std::vector<core::IonState> ions{make_ion()};
    auto ensemble = core::IonEnsemble::from_legacy(ions);

    REQUIRE_THROWS_AS(engine.run(ensemble), std::runtime_error);
}

TEST_CASE("SimulationEngine adaptive SC: constant SC field influences trajectory", "[simulation][adaptive_sc]") {
    EnvGuard adaptive_sc_env("ICARION_ADAPTIVE_SC", nullptr);

    config::FullConfig cfg;
    cfg.simulation.total_time_s = 1e-6;
    cfg.simulation.dt_s = 1e-6;
    cfg.simulation.compute_derived();
    cfg.physics.collision_model = config::CollisionModel::NoCollisions;
    cfg.physics.enable_reactions = false;
    cfg.physics.enable_space_charge = true;
    cfg.output.folder = ICARION::tests::temporary_path();
    cfg.output.trajectory_file = "adaptive_sc_const.h5";

    config::DomainConfig dom;
    dom.name = "test";
    dom.instrument = config::Instrument::IMS;
    dom.geometry.length_m = 0.1;
    dom.geometry.radius_m = 0.05;
    dom.environment.temperature_K = 300.0;
    dom.environment.pressure_Pa = 101325.0;
    dom.finalize();
    cfg.domains.push_back(dom);

    auto sc_model = std::make_shared<ConstantSpaceChargeModel>(core::Vec3{0.0, 0.0, 100.0});
    auto registry = std::make_shared<ForceRegistry>(cfg.domains[0]);
    registry->set_space_charge_model(sc_model);

    RK45Strategy::AdaptiveConfig rk_cfg;
    rk_cfg.atol = 1e-6;
    rk_cfg.rtol = 1e-4;
    rk_cfg.max_step_increase = 1.0;
    rk_cfg.max_step_decrease = 1.0;
    rk_cfg.safety_factor = 0.99;
    auto integrator = std::make_shared<RK45Strategy>(rk_cfg);
    auto reaction_handler = std::make_shared<NoReactionHandler>();

    SimulationEngine engine(cfg, {registry}, integrator, nullptr, reaction_handler);

    core::IonState ion = make_ion();
    ion.vel = {0.0, 0.0, 0.0};
    std::vector<core::IonState> ions{ion};
    auto ensemble = core::IonEnsemble::from_legacy(ions);

    auto result = engine.run(ensemble).to_legacy();

    REQUIRE(result.size() == 1);
    double dt_used = result[0].t;
    double expected = 0.5 * (ion.ion_charge_C * 100.0 / ion.mass_kg) * dt_used * dt_used;
    double delta = result[0].pos.z - ion.pos.z;
    REQUIRE_THAT(delta, WithinRel(expected, 1e-2));
    REQUIRE(sc_model->updates() >= 6); // at least one per RK stage
    REQUIRE_THAT(result[0].t, WithinRel(cfg.simulation.dt_s, 1e-6));
}

TEST_CASE("SimulationEngine adaptive SC: reject when accept_at_dt_min disabled", "[simulation][adaptive_sc]") {
    EnvGuard adaptive_sc_env("ICARION_ADAPTIVE_SC", nullptr);

    config::FullConfig cfg;
    cfg.simulation.total_time_s = 1e-6;
    cfg.simulation.dt_s = 1e-6;
    cfg.simulation.compute_derived();
    cfg.physics.collision_model = config::CollisionModel::NoCollisions;
    cfg.physics.enable_reactions = false;
    cfg.physics.enable_space_charge = true;
    cfg.output.folder = ICARION::tests::temporary_path();
    cfg.output.trajectory_file = "adaptive_sc_reject.h5";

    config::DomainConfig dom;
    dom.name = "test";
    dom.instrument = config::Instrument::IMS;
    dom.geometry.length_m = 0.1;
    dom.geometry.radius_m = 0.05;
    dom.environment.temperature_K = 300.0;
    dom.environment.pressure_Pa = 100.0;
    dom.finalize();
    cfg.domains.push_back(dom);

    auto sc_model = std::make_shared<ConstantSpaceChargeModel>(core::Vec3{0.0, 0.0, 1e8});
    auto registry = std::make_shared<ForceRegistry>(cfg.domains[0]);
    registry->set_space_charge_model(sc_model);

    RK45Strategy::AdaptiveConfig rk_cfg;
    rk_cfg.atol = 1e-30;
    rk_cfg.rtol = 1e-30;
    rk_cfg.absolute_min_step_s = cfg.simulation.dt_s;
    rk_cfg.accept_at_dt_min = false;
    rk_cfg.max_step_decrease = 0.1;
    rk_cfg.safety_factor = 0.9;
    auto integrator = std::make_shared<RK45Strategy>(rk_cfg);
    auto reaction_handler = std::make_shared<NoReactionHandler>();

    SimulationEngine engine(cfg, {registry}, integrator, nullptr, reaction_handler);

    core::IonState ion = make_ion();
    ion.vel = {0.0, 0.0, 0.0};
    std::vector<core::IonState> ions{ion};
    auto ensemble = core::IonEnsemble::from_legacy(ions);

    REQUIRE_THROWS(engine.run(ensemble));
}
