// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "core/integrator/strategies/RK4Strategy.h"
#include "core/integrator/boundaries/CylindricalAbsorptionStep.h"
#include "core/integrator/strategies/IntegrationStrategyFactory.h"
#include "core/physics/forces/ForceRegistry.h"
#include "core/physics/forces/IForce.h"
#include "core/config/types/DomainConfig.h"
#include "core/types/IonEnsemble.h"
#include "core/types/IonState.h"
#include "core/types/Vec3.h"
#include "core/io/FieldSampleAbsorption.h"

#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

using namespace ICARION;
using namespace ICARION::integrator;
using namespace ICARION::physics;
using namespace ICARION::config;
using ICARION::core::IonEnsemble;
using Catch::Matchers::WithinAbs;

class CylinderTestForce : public IForce {
public:
    explicit CylinderTestForce(double acceleration, bool exponential = false, bool invalid = false)
        : a(acceleration), exponential(exponential), invalid(invalid) {}
    Vec3 value(const Vec3& p, double mass) const {
        if (invalid) throw std::runtime_error("InvalidMask regression");
        if (std::hypot(p.x, p.y) > 1. || p.z < 0. || p.z > 2.)
            throw std::runtime_error("OutsideGrid regression");
        return Vec3{mass * (exponential ? p.x : a), 0., 0.};
    }
    Vec3 compute(const IonEnsemble& e, size_t i, double, const ForceContext&) const override {
        return value(e.get_pos(i), e.mass_data()[i]);
    }
    Vec3 compute_soa(const ForceState& s, double, const ForceContext&) const override {
        return value(s.pos, s.mass_kg);
    }
    std::string name() const override { return "CylinderTest"; }
    double a;
    bool exponential, invalid;
};

class EndpointFieldForce : public IForce {
public:
    static Vec3 field_force(const Vec3& pos) {
        if (pos.x < 0.0 || pos.x > 1.0)
            throw FieldSampleAbsorption(FieldSampleStatus::OutsideGrid, pos);
        return Vec3{-100.0 * pos.x, 0.0, 0.0};
    }
    Vec3 compute(const IonEnsemble& ensemble, size_t i, double,
                 const ForceContext&) const override {
        return field_force(ensemble.get_pos(i));
    }
    Vec3 compute_soa(const ForceState& state, double,
                     const ForceContext&) const override {
        return field_force(state.pos);
    }
    std::string name() const override { return "EndpointFieldForce"; }
};

TEST_CASE("RK4 checks the weighted endpoint before committing an absorbing field step",
          "[rk4][boundary][field_endpoint]") {
    DomainConfig domain;
    ForceRegistry forces(domain);
    forces.add_force(std::make_unique<EndpointFieldForce>());
    RK4Strategy rk4;
    IonState ion;
    ion.pos = {0.5, 0.5, 0.5};
    ion.vel = {10.0, 0.0, 0.0};
    ion.mass_kg = 1.0;
    ion.active = ion.born = true;
    auto ensemble = IonEnsemble::from_legacy({ion});

    bool endpoint_queried = false;
    try {
        rk4.step_checked(ensemble, 0, 0.0, 0.1, forces, {}, {}, {},
            [&](const Vec3& endpoint) {
                endpoint_queried = true;
                CHECK_THAT(endpoint.x, WithinAbs(1.1041666666666667, 1e-12));
                (void)EndpointFieldForce::field_force(endpoint);
            });
        FAIL("Expected endpoint field boundary");
    } catch (const FieldSampleAbsorption& event) {
        CHECK(event.status() == FieldSampleStatus::OutsideGrid);
        CHECK(endpoint_queried);
    }
    CHECK_THAT(ensemble.get_pos(0).x, WithinAbs(0.5, 1e-12));
    CHECK_THAT(ensemble.get_vel(0).x, WithinAbs(10.0, 1e-12));

    ion.pos.x = 0.9;
    ensemble = IonEnsemble::from_legacy({ion});
    endpoint_queried = false;
    CHECK_THROWS_AS(rk4.step_checked(ensemble, 0, 0.0, 0.1, forces, {}, {}, {},
        [&](const Vec3&) { endpoint_queried = true; }), FieldSampleAbsorption);
    CHECK_FALSE(endpoint_queried);
    CHECK_THAT(ensemble.get_pos(0).x, WithinAbs(0.9, 1e-12));

    ion.pos.x = 0.5;
    ensemble = IonEnsemble::from_legacy({ion});
    CHECK_THROWS_WITH(rk4.step_checked(ensemble, 0, 0.0, 0.1, forces, {}, {}, {},
        [](const Vec3&) { throw std::runtime_error("unexpected endpoint failure"); }),
        "unexpected endpoint failure");
    CHECK_THAT(ensemble.get_pos(0).x, WithinAbs(0.5, 1e-12));
    CHECK_THAT(ensemble.get_vel(0).x, WithinAbs(10.0, 1e-12));
}

TEST_CASE("Absorbing RK4 localizes first exits and rejects trial excursions", "[rk4][boundary]") {
    DomainConfig d;
    d.geometry.radius_m = 1.; d.geometry.length_m = 2.;
    auto run = [&](Vec3 p, Vec3 v, double a, double dt, bool invalid = false) {
        RK4Strategy rk;
        ForceRegistry forces(d);
        forces.add_force(std::make_unique<CylinderTestForce>(a, false, invalid));
        IonState ion; ion.pos = p; ion.vel = v; ion.mass_kg = 1.; ion.active = ion.born = true;
        auto e = IonEnsemble::from_legacy({ion});
        const auto result = step_absorbing_cylinder(rk, e, 0, 0., dt, forces, d);
        return std::make_pair(result, e.ion_state(0));
    };
    const auto radial = run({0., 0., 1.}, {2., 0., 0.}, 0., 1.);
    REQUIRE(radial.first.absorbed);
    REQUIRE_THAT(radial.first.elapsed_s, WithinAbs(.5, 1e-12));
    REQUIRE_THAT(radial.second.pos.x, WithinAbs(1., 1e-15));
    const auto axial = run({0., 0., 1.}, {0., 0., 2.}, 0., 1.);
    REQUIRE(axial.first.absorbed);
    REQUIRE_THAT(axial.first.elapsed_s, WithinAbs(.5, 1e-12));
    REQUIRE_THAT(axial.second.pos.z, WithinAbs(2., 1e-15));
    // Exact accepted endpoint would return inside: first exit still absorbs.
    const auto recross = run({.9, 0., 1.}, {2., 0., 0.}, -8., .5);
    REQUIRE(recross.first.absorbed);
    REQUIRE_THAT(recross.first.elapsed_s, WithinAbs((2. - std::sqrt(2.4)) / 8., 1e-11));
    // An Euler RK stage leaves the cylinder, but the curved physical path does not.
    const auto rejected = run({.9, 0., 1.}, {1., 0., 0.}, -20., .4);
    REQUIRE_FALSE(rejected.first.absorbed);
    REQUIRE_THAT(rejected.second.pos.x, WithinAbs(-.3, 1e-12));
    // The physical parabola approaches within 1 micrometre of the wall and
    // turns back. Outside Euler trial stages must not manufacture a contact.
    const auto grazing = run({.75-1e-6,0.,1.}, {1.,0.,0.}, -2., 1.);
    REQUIRE_FALSE(grazing.first.absorbed);
    REQUIRE_THAT(grazing.second.pos.x, WithinAbs(.75-1e-6,1e-12));
    REQUIRE_THROWS_WITH(run({0., 0., 1.}, {0., 0., 0.}, 0., .1, true), "InvalidMask regression");
}

TEST_CASE("Absorbing RK4 exit time converges with timestep", "[rk4][boundary][convergence]") {
    DomainConfig d; d.geometry.radius_m = 1.; d.geometry.length_m = 2.;
    std::vector<double> errors;
    for (double dt : {.4, .2, .1}) {
        RK4Strategy rk; ForceRegistry forces(d);
        forces.add_force(std::make_unique<CylinderTestForce>(0., true));
        IonState ion; ion.pos = {.5, 0., 1.}; ion.vel = {0., 0., 0.};
        ion.mass_kg = 1.; ion.active = ion.born = true;
        auto e = IonEnsemble::from_legacy({ion});
        double time = 0.; bool hit = false;
        for (int i = 0; i < 100 && !hit; ++i) {
            const auto result = step_absorbing_cylinder(rk, e, 0, time, dt, forces, d);
            time += result.elapsed_s; hit = result.absorbed;
        }
        REQUIRE(hit);
        errors.push_back(std::abs(time - std::acosh(2.)));
    }
    REQUIRE(errors[1] < errors[0] / 4.);
    REQUIRE(errors[2] < errors[1] / 4.);
    REQUIRE(errors[2] < 1e-5);
}

class FailingFieldForce : public IForce {
public:
    Vec3 compute(const IonEnsemble&, size_t, double t, const ForceContext&) const override {
        if (t >= 0.5) throw std::runtime_error("OutsideGrid regression");
        return Vec3{1., 2., 3.};
    }
    Vec3 compute_soa(const ForceState&, double t, const ForceContext&) const override {
        if (t >= 0.5) throw std::runtime_error("OutsideGrid regression");
        return Vec3{1., 2., 3.};
    }
    std::string name() const override { return "FailingField"; }
};

TEST_CASE("RK4 batch propagates field and refresh failures without accepting a partial step",
          "[integrator][rk4][batch][safety]") {
    for (bool parallel : {false, true}) {
        for (bool fail_refresh : {false, true}) {
            RK4Strategy strategy;
            strategy.set_parallel_enabled(parallel);
            DomainConfig domain;
            auto registry = std::make_shared<ForceRegistry>(domain);
            if (!fail_refresh) registry->add_force(std::make_unique<FailingFieldForce>());
            std::vector<IonState> initial(32);
            for (size_t i = 0; i < initial.size(); ++i) {
                initial[i].pos = Vec3{double(i), 2., 3.};
                initial[i].vel = Vec3{4., 5., 6.};
                initial[i].mass_kg = 1.;
                initial[i].active = initial[i].born = true;
            }
            auto ensemble = IonEnsemble::from_legacy(initial);
            std::vector<std::shared_ptr<ForceRegistry>> registries{registry};
            std::vector<int> domains(initial.size(), 0);
            auto step = [&]() {
                return strategy.step_batch_with_stage_refresh(
                    ensemble, 0., 1., registries, domains,
                    fail_refresh ? RK4Strategy::StageRefreshCallback([](double t) {
                        if (t >= 0.5) throw std::runtime_error("OutsideGrid regression");
                    }) : RK4Strategy::StageRefreshCallback{});
            };
            REQUIRE_THROWS_WITH(step(), "OutsideGrid regression");
            for (size_t i = 0; i < initial.size(); ++i) {
                const auto restored = ensemble.ion_state(i);
                REQUIRE(restored.pos.x == initial[i].pos.x);
                REQUIRE(restored.pos.y == initial[i].pos.y);
                REQUIRE(restored.pos.z == initial[i].pos.z);
                REQUIRE(restored.vel.x == initial[i].vel.x);
                REQUIRE(restored.vel.y == initial[i].vel.y);
                REQUIRE(restored.vel.z == initial[i].vel.z);
                REQUIRE(restored.active);
                REQUIRE(restored.death_time_s == initial[i].death_time_s);
            }
        }
    }
}

// =============================================================================
// TEST FORCE: Constant Gravity (Free Fall)
// =============================================================================
class ConstantGravityForce : public IForce {
public:
    explicit ConstantGravityForce(double g = 9.81) : g_(g) {}
    
    Vec3 compute(const IonEnsemble& ensemble, size_t ion_idx, double t,
                 const ForceContext& ctx) const override {
        (void)t; (void)ctx;
        double m = ensemble.mass_data()[ion_idx];
        return Vec3{0, 0, -m * g_};
    }

    Vec3 compute_soa(const ForceState& state, double t,
                     const ForceContext& ctx) const override {
        (void)t; (void)ctx;
        return Vec3{0, 0, -state.mass_kg * g_};
    }
    
    std::string name() const override { return "ConstantGravity"; }
    
private:
    double g_;
};

// =============================================================================
// TEST FORCE: Harmonic Oscillator (Spring)
// =============================================================================
class HarmonicOscillatorForce : public IForce {
public:
    explicit HarmonicOscillatorForce(double k = 1.0) : k_(k) {}
    
    Vec3 compute(const IonEnsemble& ensemble, size_t ion_idx, double t,
                 const ForceContext& ctx) const override {
        (void)t; (void)ctx;
        Vec3 pos = ensemble.get_pos(ion_idx);
        return pos * (-k_);
    }

    Vec3 compute_soa(const ForceState& state, double t,
                     const ForceContext& ctx) const override {
        (void)t; (void)ctx;
        return state.pos * (-k_);
    }
    
    std::string name() const override { return "HarmonicOscillator"; }
    
private:
    double k_;
};

// =============================================================================
// TEST FORCE: Linear Damping
// =============================================================================
class LinearDampingForce : public IForce {
public:
    explicit LinearDampingForce(double gamma = 0.1) : gamma_(gamma) {}
    
    Vec3 compute(const IonEnsemble& ensemble, size_t ion_idx, double t,
                 const ForceContext& ctx) const override {
        (void)t; (void)ctx;
        Vec3 vel = ensemble.get_vel(ion_idx);
        double mass = ensemble.mass_data()[ion_idx];
        return vel * (-gamma_ * mass);
    }

    Vec3 compute_soa(const ForceState& state, double t,
                     const ForceContext& ctx) const override {
        (void)t; (void)ctx;
        return state.vel * (-gamma_ * state.mass_kg);
    }
    
    std::string name() const override { return "LinearDamping"; }
    
private:
    double gamma_;
};

// =============================================================================
// HELPER: Create minimal DomainConfig
// =============================================================================
DomainConfig create_test_domain() {
    DomainConfig domain;
    domain.geometry.length_m = 1.0;
    domain.geometry.radius_m = 0.1;
    domain.geometry.min_bound = Vec3{-0.1, -0.1, 0.0};
    domain.geometry.max_bound = Vec3{0.1, 0.1, 1.0};
    return domain;
}

// =============================================================================
// TEST SUITE: RK4Strategy
// =============================================================================

TEST_CASE("RK4Strategy: Basic properties", "[integrator][rk4]") {
    RK4Strategy strategy;
    
    SECTION("Name") {
        REQUIRE(strategy.name() == "RK4");
    }
    
    SECTION("Not adaptive") {
        REQUIRE(strategy.is_adaptive() == false);
    }
}

TEST_CASE("RK4Strategy: Free fall (constant acceleration)", "[integrator][rk4]") {
    // Setup
    RK4Strategy strategy;
    DomainConfig domain = create_test_domain();
    ForceRegistry registry(domain);
    registry.add_force(std::make_unique<ConstantGravityForce>(9.81));
    
    // Initial state: ion at rest at height 100m
    IonState ion;
    ion.pos = Vec3{0, 0, 100.0};
    ion.vel = Vec3{0, 0, 0};
    ion.mass_kg = 1.0;
    ion.ion_charge_C = 1e-19;
    IonEnsemble ensemble = IonEnsemble::from_legacy({ion});
    const size_t idx = 0;

    double t = 0.0;
    double dt = 0.001;  // smaller timestep for tighter parity
    
    // Integrate for 1 second
    for (int i = 0; i < 1000; ++i) {
        strategy.step(ensemble, idx, t, dt, registry);
        t += dt;
    }
    IonState ion_out = ensemble.to_legacy()[idx];
    
    // Analytical solution: z(t) = z0 - 0.5*g*t^2
    double t_final = 1.0;
    double z_expected = 100.0 - 0.5 * 9.81 * t_final * t_final;
    double v_expected = -9.81 * t_final;
    
    SECTION("Position after 1s") {
        REQUIRE_THAT(ion_out.pos.z, WithinAbs(z_expected, 0.01));  // 1cm error
    }
    
    SECTION("Velocity after 1s") {
        REQUIRE_THAT(ion_out.vel.z, WithinAbs(v_expected, 0.01));  // 1cm/s error
    }
}

TEST_CASE("RK4Strategy: batch stage refresh callback fires once per RK stage",
          "[integrator][rk4][batch][spacecharge]") {
    RK4Strategy strategy;
    DomainConfig domain = create_test_domain();
    auto registry = std::make_shared<ForceRegistry>(domain);
    registry->add_force(std::make_unique<ConstantGravityForce>(9.81));

    IonState ion;
    ion.pos = Vec3{0, 0, 100.0};
    ion.vel = Vec3{0, 0, 0};
    ion.mass_kg = 1.0;
    ion.ion_charge_C = 1e-19;
    ion.active = true;
    ion.born = true;
    IonEnsemble ensemble = IonEnsemble::from_legacy({ion});

    std::vector<std::shared_ptr<ForceRegistry>> registries{registry};
    std::vector<int> domain_indices{0};
    std::vector<double> stage_times;

    const bool ran = strategy.step_batch_with_stage_refresh(
        ensemble, 0.0, 0.01, registries, domain_indices,
        [&](double stage_time_s) { stage_times.push_back(stage_time_s); });

    REQUIRE(ran);
    REQUIRE(stage_times.size() == 4);
    REQUIRE_THAT(stage_times[0], WithinAbs(0.0, 1e-15));
    REQUIRE_THAT(stage_times[1], WithinAbs(0.005, 1e-15));
    REQUIRE_THAT(stage_times[2], WithinAbs(0.005, 1e-15));
    REQUIRE_THAT(stage_times[3], WithinAbs(0.01, 1e-15));
}

TEST_CASE("RK4Strategy: Harmonic oscillator (periodic motion)", "[integrator][rk4]") {
    // Setup: mass-spring system with ω = 1 rad/s
    RK4Strategy strategy;
    DomainConfig domain = create_test_domain();
    ForceRegistry registry(domain);
    double k = 1.0;  // Spring constant
    registry.add_force(std::make_unique<HarmonicOscillatorForce>(k));
    
    // Initial state: displaced 1m, at rest
    IonState ion;
    ion.pos = Vec3{1.0, 0, 0};  // x0 = 1m
    ion.vel = Vec3{0, 0, 0};     // v0 = 0
    ion.mass_kg = 1.0;
    ion.ion_charge_C = 1e-19;
    IonEnsemble ensemble = IonEnsemble::from_legacy({ion});
    const size_t idx = 0;
    
    double t = 0.0;
    double dt = 0.01;  // 10ms timestep
    double omega = std::sqrt(k / ion.mass_kg);  // ω = 1 rad/s
    
    // Integrate for one period (T = 2π/ω)
    double T = 2.0 * M_PI / omega;
    int steps = static_cast<int>(T / dt);
    
    for (int i = 0; i < steps; ++i) {
        strategy.step(ensemble, idx, t, dt, registry);
        t += dt;
    }
    IonState ion_out = ensemble.to_legacy()[idx];
    
    // After one period, should return to initial position
    SECTION("Position after one period") {
        REQUIRE_THAT(ion_out.pos.x, WithinAbs(1.0, 0.01));  // Return to x=1m
        REQUIRE_THAT(ion_out.vel.x, WithinAbs(0.0, 0.01));  // At rest again
    }
}

TEST_CASE("RK4Strategy: Exponential decay (damping)", "[integrator][rk4]") {
    // Setup: damped motion with γ = 0.5 s^-1
    RK4Strategy strategy;
    DomainConfig domain = create_test_domain();
    ForceRegistry registry(domain);
    double gamma = 0.5;
    registry.add_force(std::make_unique<LinearDampingForce>(gamma));
    
    // Initial state: moving at 10 m/s
    IonState ion;
    ion.pos = Vec3{0, 0, 0};
    ion.vel = Vec3{10.0, 0, 0};  // v0 = 10 m/s
    ion.mass_kg = 1.0;
    ion.ion_charge_C = 1e-19;
    IonEnsemble ensemble = IonEnsemble::from_legacy({ion});
    const size_t idx = 0;
    
    double t = 0.0;
    double dt = 0.01;
    
    // Integrate for 2 seconds
    for (int i = 0; i < 200; ++i) {
        strategy.step(ensemble, idx, t, dt, registry);
        t += dt;
    }
    IonState ion_out = ensemble.to_legacy()[idx];
    
    // Analytical solution: v(t) = v0 * exp(-γ*t)
    double t_final = 2.0;
    double v_expected = 10.0 * std::exp(-gamma * t_final);
    
    SECTION("Velocity after 2s (exponential decay)") {
        REQUIRE_THAT(ion_out.vel.x, WithinAbs(v_expected, 0.01));
    }
}

TEST_CASE("RK4Strategy: Factory creation", "[integrator][factory]") {
    SECTION("Create RK4 via factory") {
        auto strategy = IntegrationStrategyFactory::create("RK4");
        REQUIRE(strategy != nullptr);
        REQUIRE(strategy->name() == "RK4");
        REQUIRE(strategy->is_adaptive() == false);
    }
    
    SECTION("Unknown strategy throws exception") {
        REQUIRE_THROWS_AS(
            IntegrationStrategyFactory::create("InvalidStrategy"),
            std::invalid_argument
        );
    }
    
    SECTION("RK45 implemented (Phase 4B)") {
        auto strategy = IntegrationStrategyFactory::create("RK45");
        REQUIRE(strategy != nullptr);
        REQUIRE(strategy->name() == "RK45");
        REQUIRE(strategy->is_adaptive() == true);
    }
    
    SECTION("Boris implemented (Phase 4B)") {
        auto strategy = IntegrationStrategyFactory::create("Boris");
        REQUIRE(strategy != nullptr);
        REQUIRE(strategy->name() == "Boris");
        REQUIRE(strategy->is_adaptive() == false);
    }
}

TEST_CASE("RK4Strategy: SSOT compliance", "[integrator][ssot]") {
    // Verify RK4 uses DomainConfig (not GlobalParams)
    RK4Strategy strategy;
    // Create DomainConfig (SSOT!)
    DomainConfig domain = create_test_domain();
    ForceRegistry registry(domain);
    registry.add_force(std::make_unique<ConstantGravityForce>());
    
    IonState ion;
    ion.pos = Vec3{0, 0, 0};
    ion.vel = Vec3{0, 0, 0};
    ion.mass_kg = 1.0;
    ion.ion_charge_C = 1e-19;
    IonEnsemble ensemble = IonEnsemble::from_legacy({ion});
    
    // This should compile and run (SSOT-compliant signature)
    REQUIRE_NOTHROW(strategy.step(ensemble, 0, 0.0, 0.01, registry));
}

TEST_CASE("Absorbing RK4 rolls back prior interior substeps on a later field error", "[rk4][boundary][safety]") {
    class LateInvalidField final:public IForce {
    public:
        mutable int calls=0;
        mutable double last_x=0.;
        Vec3 evaluate(const Vec3& p) const {
            last_x=p.x;
            if (++calls==12) throw std::runtime_error("InvalidMask after accepted interior substep");
            return {0.,0.,0.};
        }
        Vec3 compute(const IonEnsemble& e,size_t i,double,const ForceContext&) const override {return evaluate(e.get_pos(i));}
        Vec3 compute_soa(const ForceState& s,double,const ForceContext&) const override {return evaluate(s.pos);}
        std::string name() const override {return "LateInvalidField";}
    };
    DomainConfig domain;domain.geometry.radius_m=1.;domain.geometry.length_m=2.;
    ForceRegistry registry(domain);
    auto force=std::make_unique<LateInvalidField>();auto* observed=force.get();registry.add_force(std::move(force));
    IonState initial;initial.pos={0.,0.,1.};initial.vel={1.,0.,0.};initial.mass_kg=1.;initial.active=initial.born=true;
    auto other=initial;other.pos={.1,.2,1.};other.vel={0.,0.,1.};
    auto ensemble=IonEnsemble::from_legacy({initial,other});RK4Strategy rk;
    REQUIRE_THROWS_WITH(step_absorbing_cylinder(rk,ensemble,0,0.,1.7,registry,domain),"InvalidMask after accepted interior substep");
    REQUIRE(observed->last_x>.8);
    const std::vector<IonState> before{initial,other};
    for (size_t i=0;i<before.size();++i) {
        auto after=ensemble.ion_state(i);
        REQUIRE(after.pos.x==before[i].pos.x);REQUIRE(after.pos.y==before[i].pos.y);REQUIRE(after.pos.z==before[i].pos.z);
        REQUIRE(after.vel.x==before[i].vel.x);REQUIRE(after.vel.y==before[i].vel.y);REQUIRE(after.vel.z==before[i].vel.z);
        REQUIRE(after.active==before[i].active);REQUIRE(after.born==before[i].born);
        REQUIRE(after.death_time_s==before[i].death_time_s);REQUIRE(after.t==before[i].t);
    }
}
