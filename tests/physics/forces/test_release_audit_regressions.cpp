// SPDX-License-Identifier: GPL-3.0-only
#include "core/config/types/AnalyticalFieldModel.h"
#include "core/config/types/SpeciesConfig.h"
#include "core/config/loader/ConfigLoader.h"
#include <filesystem>
#include "core/integrator/strategies/RK4Strategy.h"
#include "core/physics/forces/DampingForce.h"
#include "core/physics/forces/ElectricFieldForce.h"
#include "core/physics/spacecharge/SpaceChargeDirectModel.h"
#include "utils/constants.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <array>
#include <barrier>
#include <thread>
#include <vector>

using namespace ICARION;
namespace {
config::ValueOrWaveform ramp() {
    config::ValueOrWaveform result;
    result.waveform = config::Waveform{"ramp", config::LinearWaveform{0., 1., 0., 1., true}};
    return result;
}
void check_vector(const Vec3& actual, const Vec3& expected) {
    // Algebraic scaling involves a handful of rounded double operations.
    // 2e-13 relative / 1e-14 absolute bounds are roundoff guards, not physical gates.
    REQUIRE(actual.x == Catch::Approx(expected.x).epsilon(2e-13).margin(1e-14));
    REQUIRE(actual.y == Catch::Approx(expected.y).epsilon(2e-13).margin(1e-14));
    REQUIRE(actual.z == Catch::Approx(expected.z).epsilon(2e-13).margin(1e-14));
}
}
TEST_CASE("Analytical dynamic DC propagates time for inline and named waveforms", "[audit][fields]") {
    for (auto instrument : {config::Instrument::TOF, config::Instrument::FTICR,
                            config::Instrument::Orbitrap, config::Instrument::IMS,
                            config::Instrument::LQIT, config::Instrument::QuadrupoleRF}) {
        config::DomainConfig domain;
        domain.instrument = instrument;
        domain.geometry.length_m = .04;
        domain.geometry.acc_length_m = .04;
        domain.geometry.radius_m = .01;
        domain.geometry.radius_char_m = .008;
        domain.geometry.radius_in_m = .002;
        domain.geometry.radius_out_m = .02;
        const Vec3 position{.005, .002, .001};
        domain.fields.dc.axial_V = config::ValueOrWaveform(1.);
        domain.fields.dc.radial_V = config::ValueOrWaveform(1.);
        const Vec3 unit = config::AnalyticalFieldModel(domain).E(position, 0.);
        REQUIRE(std::abs(unit.x) + std::abs(unit.y) + std::abs(unit.z) > 0.);
        for (bool named : {false, true}) {
            auto value = ramp();
            if (named) {
                domain.fields.waveform_library["ramp"] = *value.waveform;
                value.waveform.reset();
                value.waveform_ref = "ramp";
            }
            domain.fields.dc.axial_V = value;
            domain.fields.dc.radial_V = value;
            config::AnalyticalFieldModel model(domain);
            physics::ElectricFieldForce force(domain);
            physics::ForceState state{};
            state.pos = position;
            state.ion_charge_C = 1.;
            for (double time : {0., .25, .5, .75, 1.}) {
                check_vector(model.E(position, time), unit * time);
                check_vector(force.compute_soa(state, time, {}), unit * time);
            }
        }
    }
}
TEST_CASE("RK4 uses actual analytical TOF stage times", "[audit][rk4]") {
    config::DomainConfig domain;
    domain.instrument = config::Instrument::TOF;
    domain.geometry.acc_length_m = 1.;
    domain.fields.dc.axial_V = ramp();
    config::AnalyticalFieldModel model(domain);
    physics::ForceRegistry registry(domain);
    registry.set_field_model(&model);
    registry.add_force(std::make_unique<physics::ElectricFieldForce>(domain));
    IonState ion;
    ion.pos = {0., 0., 0.};
    ion.vel = {0., 0., 0.};
    ion.mass_kg = ion.ion_charge_C = 1.;
    ion.active = ion.born = true;
    auto ions = core::IonEnsemble::from_legacy({ion});
    integrator::RK4Strategy rk;
    double time = 0.;
    for (double dt : {.13, .17, .11, .19}) {
        rk.step(ions, 0, time, dt, registry);
        time += dt;
        // x''=t, exact x=t^3/6 and v=t^2/2. Polynomial is exactly integrated
        // by RK4 aside from roundoff, including all off-lattice stage times.
        REQUIRE(ions.get_vel(0).z == Catch::Approx(time*time/2.).epsilon(2e-13));
        REQUIRE(ions.get_pos(0).z == Catch::Approx(time*time*time/6.).epsilon(2e-13));
    }
}
TEST_CASE("Gas identities reject missing properties without changing known gases", "[audit][config]") {
    for (const std::string name : {"He", "N2", "O2", "Ar", "CO2", "Ne", "Air", "Default"}) {
        config::EnvironmentConfig env;
        env.gas_species = name;
        REQUIRE_NOTHROW(env.compute_derived_properties());
        REQUIRE(env.gas_mass_kg > 0.);
        REQUIRE(env.gas_radius_m > 0.);
    }
    for (const std::string name : {"", "Unobtainium"}) {
        config::EnvironmentConfig env;
        env.gas_species = name;
        REQUIRE_THROWS(env.compute_derived_properties());
    }
    for (const std::string name : {"He", "N2", "O2", "Ar", "CO2", "Ne", "H2O"}) {
        config::EnvironmentConfig env;
        config::GasMixtureComponent comp;
        comp.species = name; comp.mole_fraction = 1.;
        env.gas_mixture = {comp};
        REQUIRE_NOTHROW(env.compute_derived_properties());
        REQUIRE(env.gas_mixture[0].mass_kg > 0.);
    }
    config::EnvironmentConfig env;
    config::GasMixtureComponent comp;
    comp.species = "Unobtainium"; comp.mole_fraction = 1.; comp.cross_section_m2 = 1e-19;
    env.gas_mixture = {comp};
    REQUIRE_THROWS(env.compute_derived_properties());
}
TEST_CASE("Concurrent first-use damping fallback preserves rates", "[audit][threads]") {
    config::EnvironmentConfig env;
    config::GasMixtureComponent comp;
    comp.species = "Ne"; comp.mole_fraction = 1.;
    env.gas_mixture = {comp};
    env.compute_derived_properties();
    config::SpeciesDatabase db; // No per-gas entry: actual first-use warning path.
    physics::ForceState state{};
    state.pos = {}; state.vel = {300., 20., -10.};
    state.mass_kg = 19.02 * AMU_TO_KG; state.ion_charge_C = ELEM_CHARGE_C;
    state.CCS_m2 = 1e-19; state.reduced_mobility_cm2_Vs = 2.;
    state.species_id = "H3O+"; state.active = state.born = true;
    physics::DampingForce reference(env, physics::DampingModel::Friction, &db);
    const auto expected = reference.compute_soa(state, 0., {});
    REQUIRE(expected.x < 0.);
    for (unsigned count : {2u, 8u}) {
        physics::DampingForce shared(env, physics::DampingModel::Friction, &db);
        std::barrier ready(static_cast<std::ptrdiff_t>(count));
        std::vector<std::thread> workers;
        std::vector<Vec3> result(count);
        for (unsigned i = 0; i < count; ++i) workers.emplace_back([&, i] {
            ready.arrive_and_wait();
            for (unsigned repeat = 0; repeat < 256; ++repeat)
                result[i] = shared.compute_soa(state, 0., {});
        });
        for (auto& worker : workers) worker.join();
        for (const auto& value : result) {
            REQUIRE(value.x == expected.x);
            REQUIRE(value.y == expected.y);
            REQUIRE(value.z == expected.z);
        }
    }
}
TEST_CASE("Direct SC existing softening and exclusion are independently quantified", "[audit][spacecharge]") {
    physics::SpaceChargeDirectModel model;
    const double epsilon = model.softening_length();
    REQUIRE(epsilon == 1e-10);
    for (double ratio : {.005, .009, .011, .1, 1., 10., 100., 1e4}) {
        const double distance = ratio * epsilon;
        IonState a, b;
        a.pos = {0., 0., 0.}; b.pos = {distance, 0., 0.};
        a.mass_kg = b.mass_kg = AMU_TO_KG;
        a.ion_charge_C = b.ion_charge_C = ELEM_CHARGE_C;
        a.active = b.active = a.born = b.born = true;
        auto ions = core::IonEnsemble::from_legacy({a, b});
        model.update_fields(ions, 0.);
        const double measured = model.sample_electric_field(1).x;
        if (ratio < .01) REQUIRE(measured == 0.);
        else {
            const double coulomb = COULOMB_CONST * ELEM_CHARGE_C / (distance*distance);
            REQUIRE(measured/coulomb == Catch::Approx(ratio*ratio/(1.+ratio*ratio)).epsilon(2e-13));
            REQUIRE(model.sample_electric_field(0).x == -measured);
        }
    }
}

TEST_CASE("Explicit chemical reservoir has partial density but no collision properties", "[audit][reservoir]") {
    config::EnvironmentConfig env;
    env.pressure_Pa = 200.; env.temperature_K = 300.;
    config::GasMixtureComponent helium, reservoir;
    helium.species = "He"; helium.mole_fraction = .999; helium.participates_in_reactions = false;
    reservoir.species = "Pentanal"; reservoir.mole_fraction = .001;
    reservoir.participates_in_collisions = false; reservoir.participates_in_reactions = true;
    env.gas_mixture = {helium, reservoir}; env.compute_derived_properties();
    const double total = 200./(BOLTZMANN_CONSTANT*300.);
    REQUIRE(env.particle_density_m_3 == total);
    REQUIRE(env.gas_mixture[1].density_m3 == .001*total);
    REQUIRE(env.gas_mixture[1].partial_pressure_Pa == .2);
    REQUIRE(env.gas_mixture[1].resolved_mole_fraction == .001);
    REQUIRE(env.collision_number_density_m3() == .999*total);
    REQUIRE(env.gas_mass_kg == MOLAR_MASS_HE_KG);
    REQUIRE(env.gas_mixture[1].mass_kg == 0.);
    REQUIRE(env.gas_mixture[1].radius_m == 0.);
    REQUIRE(env.gas_mixture[1].polarizability_m3_derived == 0.);
    config::EnvironmentConfig pure;
    pure.pressure_Pa = 200.*.999; pure.temperature_K=300.; pure.compute_derived_properties();
    physics::DampingForce mixed_force(env, physics::DampingModel::Friction);
    physics::DampingForce pure_force(pure, physics::DampingModel::Friction);
    IonState ion; ion.mass_kg=19.02*AMU_TO_KG; ion.ion_charge_C=ELEM_CHARGE_C;
    ion.reduced_mobility_cm2_Vs=2.; ion.CCS_m2=1e-19;
    REQUIRE(mixed_force.relaxation_state(ion).gamma_s_inv ==
            Catch::Approx(pure_force.relaxation_state(ion).gamma_s_inv).epsilon(2e-13));
    env.pressure_Pa_waveform.waveform = config::Waveform{"pressure", config::LinearWaveform{200.,400.,0.,1.,true}};
    env.pressure_Pa_waveform.constant_value.reset(); env.update_time_dependent(.5);
    REQUIRE(env.pressure_Pa == 300.);
    REQUIRE(env.gas_mixture[1].density_m3 == .001*env.particle_density_m_3);
    REQUIRE(env.collision_number_density_m3() == .999*env.particle_density_m_3);
    env.gas_mixture[0].mole_fraction = 0.; env.gas_mixture[1].mole_fraction = 1.;
    env.compute_derived_properties();
    REQUIRE(env.collision_number_density_m3() == 0.);
    REQUIRE(env.gas_mass_kg == 0.);
    REQUIRE(env.mean_thermal_velocity_m_s == 0.);
    REQUIRE(env.gas_mixture[0].mass_kg == MOLAR_MASS_HE_KG);
}
TEST_CASE("Reaction demo has a validated reservoir and one concentration source", "[audit][reservoir][config]") {
    const auto path=std::filesystem::path(ICARION_TEST_SOURCE_DIR)/"examples/reactions/reaction_demo.json";
    auto cfg=config::ConfigLoader::load(path);
    const auto& env=cfg.domains[0].environment;
    REQUIRE(std::filesystem::is_regular_file(cfg.species_database_path));
    REQUIRE(std::filesystem::is_regular_file(cfg.reaction_database_path));
    REQUIRE(env.gas_mixture[1].is_reaction_reservoir());
    REQUIRE(cfg.species_db.get("Pentanal").charge_C == 0.);
    bool found=false;
    for(auto& reaction:cfg.reaction_db.reactions) for(auto& order:reaction.order_terms) {
        if(order.species!="Pentanal") continue;
        found=true;
        std::unordered_map<std::string,double> concentration{{"Pentanal",env.gas_mixture[1].density_m3}};
        REQUIRE(reaction.effective_rate_s(env.temperature_K, concentration) ==
                Catch::Approx(reaction.compute_rate_constant(env.temperature_K)*env.gas_mixture[1].density_m3).epsilon(2e-13));
        order.concentration_m3=1.;
    }
    REQUIRE(found);
    REQUIRE_THROWS(cfg.validate()); // Never silently choose mixture or mechanism concentration.
    cfg=config::ConfigLoader::load(path);cfg.physics.enable_reactions=false;
    REQUIRE_THROWS(cfg.validate());
    cfg=config::ConfigLoader::load(path);cfg.domains[0].environment.gas_mixture[1].species="Unobtainium";
    REQUIRE_THROWS(cfg.validate());
    cfg=config::ConfigLoader::load(path);cfg.domains[0].environment.gas_mixture[1].species="H3O+";
    REQUIRE_THROWS(cfg.validate());
    cfg=config::ConfigLoader::load(path);cfg.domains[0].environment.gas_mixture[1].mole_fraction=.01;
    REQUIRE_THROWS(cfg.domains[0].environment.compute_derived_properties());
}
