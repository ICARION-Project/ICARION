// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file test_ou_collision_handler.cpp
 * @brief Thermalization test for OUCollisionHandler
 * 
 * Production Friction OU owns damping and thermal noise together, using the
 * shared mobility relaxation state. No deterministic DampingForce is added.
 * Fixed-rate constructors below also exercise standalone kernel diagnostics.
 *
 * Tests that OU collision handler correctly thermalizes ions to
 * the environment temperature over many kick steps.
 */

#include "core/physics/collisions/OUCollisionHandler.h"
#include "core/physics/collisions/CollisionHandlerFactory.h"
#include "core/types/IonState.h"
#include "core/types/IonEnsemble.h"
#include "core/config/types/EnvironmentConfig.h"
#include "utils/constants.h"
#include "core/physics/forces/DampingForce.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <cmath>

using namespace ICARION::physics;
using namespace ICARION::config;
using namespace ICARION::core;
using Catch::Approx;

TEST_CASE("Exact OU retains small positive noise variance", "[ou][precision]") {
    EnvironmentConfig env; env.temperature_K = 300.;
    IonState ion; ion.mass_kg = 19.02 * AMU_TO_KG; ion.vel = {0., 0., 0.};
    auto ensemble = IonEnsemble::from_legacy({ion}); auto view = ensemble.collision_data(0);
    OUCollisionHandler handler(1.); PhysicsRng rng(42);
    handler.handle_collision(view, 1e-20, rng, env);
    const auto v = view.kin.vel();
    REQUIRE(std::abs(v.x) + std::abs(v.y) + std::abs(v.z) > 0.);
}

TEST_CASE("Local mobility OU has exact relaxation and equilibrium in the gas frame", "[ou][local]") {
    for (double temperature : {300., 600.}) {
    EnvironmentConfig env;
    env.temperature_K = temperature; env.pressure_Pa = 100.; env.gas_species = "He";
    env.gas_velocity_m_s = {200., -100., 50.}; env.compute_derived_properties();
    IonState ion;
    ion.mass_kg = 19.02 * AMU_TO_KG; ion.ion_charge_C = ELEM_CHARGE_C;
    ion.CCS_m2 = 24.9e-20; ion.reduced_mobility_cm2_Vs = 24.1;
    ion.species_id = "H3O+"; ion.active = ion.born = true;
    const DampingForce rates(env, DampingModel::Friction);
    const double gamma = rates.relaxation_state(ion).gamma_s_inv;
    const double mobility = 24.1e-4 * std::sqrt(STP_TEMP / temperature) * LOSCHMIDT_CONSTANT
                            / env.particle_density_m_3;
    REQUIRE(gamma == Approx(ELEM_CHARGE_C / (ion.mass_kg * mobility)).epsilon(1e-13));
    constexpr int count = 20000;
    for (double duration : {1. / gamma, 20. / gamma}) {
        for (int substeps : {1, 4, 16}) {
            ion.vel = env.gas_velocity_m_s + Vec3{100., 0., 0.};
            auto ensemble = IonEnsemble::from_legacy(std::vector<IonState>(count, ion));
            OUCollisionHandler ou(OUCollisionHandler::LocalMobility{});
            PhysicsRng rng(42);
            for (int step = 0; step < substeps; ++step)
                for (int i = 0; i < count; ++i) {
                    auto view = ensemble.collision_data(i);
                    ou.handle_collision(view, duration / substeps, rng, env);
                }
            const double expected_var = BOLTZMANN_CONSTANT * temperature / ion.mass_kg
                * (-std::expm1(-2. * gamma * duration));
            for (int axis = 0; axis < 3; ++axis) {
                const double* values = axis == 0 ? ensemble.vel_x_data()
                                     : axis == 1 ? ensemble.vel_y_data() : ensemble.vel_z_data();
                double mean = 0., square = 0.;
                for (int i = 0; i < count; ++i) { mean += values[i]; square += values[i] * values[i]; }
                mean /= count;
                const double variance = (square - count * mean * mean) / (count - 1);
                const double u = axis == 0 ? 200. : axis == 1 ? -100. : 50.;
                const double expected_mean = u + (axis == 0 ? 100. * std::exp(-gamma * duration) : 0.);
                // Six sampling standard errors, fixed seed; no physical gate is relaxed.
                REQUIRE(std::abs(mean - expected_mean) < 6. * std::sqrt(expected_var / count));
                REQUIRE(std::abs(variance - expected_var) < 6. * expected_var * std::sqrt(2. / (count - 1)));
            }
        }
    }
    auto heavier = ion; heavier.mass_kg *= 2.;
    REQUIRE(rates.relaxation_state(heavier).gamma_s_inv == Approx(gamma / 2.));
    ion.reduced_mobility_cm2_Vs = 0.;
    auto bad = IonEnsemble::from_legacy({ion}); auto view = bad.collision_data(0);
    OUCollisionHandler local(OUCollisionHandler::LocalMobility{}); PhysicsRng rng(1);
    REQUIRE_THROWS_AS(local.handle_collision(view, 1e-8, rng, env), std::invalid_argument);
    }
}

static bool run_collision(OUCollisionHandler& handler,
                          IonState& ion,
                          double dt,
                          PhysicsRng& rng,
                          const EnvironmentConfig& env) {
    auto ens = IonEnsemble::from_legacy({ion});
    auto view = ens.collision_data(0);
    bool res = handler.handle_collision(view, dt, rng, env);
    ion.vel = view.kin.vel();
    return res;
}

// Use the declared mobility convention, rather than q*K/m (which does not
// have relaxation-rate units). Equilibrium references and tolerances below
// are unchanged; these fixtures must actually span many relaxation times.
static double fixture_mobility_rate(const EnvironmentConfig& env, double mass, double mobility) {
    IonState ion;ion.mass_kg=mass;ion.ion_charge_C=ELEM_CHARGE_C;
    ion.reduced_mobility_cm2_Vs=mobility;
    return DampingForce(env,DampingModel::Friction).relaxation_state(ion).gamma_s_inv;
}

// Helper: Calculate kinetic energy from velocity
double kinetic_energy_eV(const Vec3& vel, double mass_kg) {
    double v2 = vel.x * vel.x + vel.y * vel.y + vel.z * vel.z;
    double KE_J = 0.5 * mass_kg * v2;
    return KE_J / ELEM_CHARGE_C;  // Convert to eV
}

// Helper: Calculate thermal energy (3/2 * kB * T)
double thermal_energy_eV(double T_K) {
    return (1.5 * BOLTZMANN_CONSTANT * T_K) / ELEM_CHARGE_C;
}

TEST_CASE("OUCollisionHandler: Thermalization of H3O+", "[collision][ou][thermalization]") {
    // ================================================================
    // Setup: 1000 H3O+ ions with OU thermalization
    // ================================================================
    
    const int N_IONS = 1000;
    const double T_K = 300.0;
    
    // Environment: He at 300 K, very high pressure
    EnvironmentConfig env;
    env.temperature_K = T_K;
    env.pressure_Pa = 20000.0;
    env.gas_species = "N2";
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.compute_derived_properties();
    
    // Gamma coefficient (typical for Friction model)
    // gamma = |q|/(m*K), with K resolved from reduced mobility and gas state
    // For H3O+ in He: K ~ 2.7 cm²/(V·s)
    const double K_cm2_Vs = 2.7;
    const double mass_kg = 19.0 * AMU_TO_KG;
    const double gamma = fixture_mobility_rate(env, mass_kg, K_cm2_Vs);
    
    // Create handler
    OUCollisionHandler handler(gamma);
    
    // ================================================================
    // Simulate 1000 ions with many kicks each
    // ================================================================
    
    const int N_STEPS = 5000;
    const double dt = 1e-8;
    
    double sum_vx2 = 0.0;
    double sum_vy2 = 0.0;
    double sum_vz2 = 0.0;
    int total_kicks = 0;
    
    #pragma omp parallel for reduction(+:sum_vx2,sum_vy2,sum_vz2,total_kicks)
    for (int ion_idx = 0; ion_idx < N_IONS; ++ion_idx) {
        // Create ion: H3O+ (mass = 19 amu)
        IonState ion;
        ion.species_id = "H3O+";
        ion.mass_kg = mass_kg;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
        ion.pos = Vec3{0.0, 0.0, 0.0};
        ion.vel = Vec3{0.0, 0.0, 0.0};  // Start from rest
        
        // Use different RNG seed for each ion
        PhysicsRng rng(42 + ion_idx);
        
        int kick_count = 0;
        for (int i = 0; i < N_STEPS; ++i) {
            bool kicked = run_collision(handler, ion, dt, rng, env);
            if (kicked) kick_count++;
        }
        
        sum_vx2 += ion.vel.x * ion.vel.x;
        sum_vy2 += ion.vel.y * ion.vel.y;
        sum_vz2 += ion.vel.z * ion.vel.z;
        total_kicks += kick_count;
    }
    
    // ================================================================
    // Verify ensemble-averaged thermalization
    // ================================================================
    
    double mean_v2 = (sum_vx2 + sum_vy2 + sum_vz2) / N_IONS;
    double KE_avg_eV = 0.5 * mass_kg * mean_v2 / ELEM_CHARGE_C;
    double KE_thermal_eV = thermal_energy_eV(T_K);
    
    INFO("Average KE: " << KE_avg_eV << " eV");
    INFO("Thermal KE: " << KE_thermal_eV << " eV");
    INFO("Total kicks: " << total_kicks);
    
    // Ensemble average should match thermal energy very closely
    REQUIRE(KE_avg_eV > 0.0);
    REQUIRE(KE_avg_eV == Approx(KE_thermal_eV).margin(0.1 * KE_thermal_eV));
    REQUIRE(total_kicks == N_IONS * N_STEPS);  // OU applies kicks at every step
}

TEST_CASE("OUCollisionHandler: Thermalization from high energy", "[collision][ou][thermalization]") {
    // ================================================================
    // Setup: 1000 H3O+ ions starting with 10x thermal energy
    // ================================================================
    
    const int N_IONS = 1000;
    const double T_K = 300.0;
    const double mass_kg = 19.0 * AMU_TO_KG;
    const double v_thermal = std::sqrt(3.0 * BOLTZMANN_CONSTANT * T_K / mass_kg);
    
    EnvironmentConfig env;
    env.temperature_K = T_K;
    env.pressure_Pa = 2000.0;
    env.gas_species = "N2";
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.compute_derived_properties();
    
    const double K_cm2_Vs = 2.7;
    const double gamma = fixture_mobility_rate(env, mass_kg, K_cm2_Vs);
    OUCollisionHandler handler(gamma);
    
    // ================================================================
    // Simulate 1000 ions starting with high energy
    // ================================================================
    
    const int N_STEPS = 5000;
    const double dt = 1e-8;
    
    double sum_v2_initial = 0.0;
    double sum_v2_final = 0.0;
    
    #pragma omp parallel for reduction(+:sum_v2_initial,sum_v2_final)
    for (int ion_idx = 0; ion_idx < N_IONS; ++ion_idx) {
        IonState ion;
        ion.species_id = "H3O+";
        ion.mass_kg = mass_kg;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
        ion.pos = Vec3{0.0, 0.0, 0.0};
        ion.vel = Vec3{10.0 * v_thermal, 0.0, 0.0};  // 10x thermal in x-direction
        
        double v_init2 = ion.vel.x * ion.vel.x + ion.vel.y * ion.vel.y + ion.vel.z * ion.vel.z;
        sum_v2_initial += v_init2;
        
        PhysicsRng rng(123 + ion_idx);
        
        for (int i = 0; i < N_STEPS; ++i) {
            run_collision(handler, ion, dt, rng, env);
        }
        
        double v_final2 = ion.vel.x * ion.vel.x + ion.vel.y * ion.vel.y + ion.vel.z * ion.vel.z;
        sum_v2_final += v_final2;
    }
    
    // ================================================================
    // Verify ensemble-averaged energy decreased to thermal level
    // ================================================================
    
    double mean_v2_initial = sum_v2_initial / N_IONS;
    double mean_v2_final = sum_v2_final / N_IONS;
    double KE_initial_avg_eV = 0.5 * mass_kg * mean_v2_initial / ELEM_CHARGE_C;
    double KE_final_avg_eV = 0.5 * mass_kg * mean_v2_final / ELEM_CHARGE_C;
    double KE_thermal_eV = thermal_energy_eV(T_K);
    
    INFO("Initial KE (avg): " << KE_initial_avg_eV << " eV");
    INFO("Final KE (avg): " << KE_final_avg_eV << " eV");
    INFO("Thermal KE: " << KE_thermal_eV << " eV");
    
    REQUIRE(KE_final_avg_eV < KE_initial_avg_eV);  // Energy decreased
    REQUIRE(KE_final_avg_eV == Approx(KE_thermal_eV).margin(0.1 * KE_thermal_eV));
}

TEST_CASE("OUCollisionHandler: Isotropic velocity distribution", "[collision][ou][thermalization]") {
    // ================================================================
    // Setup: 1000 ions with many kicks, verify ensemble isotropy
    // ================================================================
    
    const int N_IONS = 1000;
    const double mass_kg = 19.0 * AMU_TO_KG;
    
    EnvironmentConfig env;
    env.temperature_K = 300.0;
    env.pressure_Pa = 20000.0;
    env.gas_species = "N2";
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.compute_derived_properties();
    
    const double K_cm2_Vs = 2.7;
    const double gamma = fixture_mobility_rate(env, mass_kg, K_cm2_Vs);
    OUCollisionHandler handler(gamma);
    
    // Run many kicks for each ion
    const int N_STEPS = 5000;
    const double dt = 1e-8;
    
    double total_vx2 = 0.0;
    double total_vy2 = 0.0;
    double total_vz2 = 0.0;
    
    #pragma omp parallel for reduction(+:total_vx2,total_vy2,total_vz2)
    for (int ion_idx = 0; ion_idx < N_IONS; ++ion_idx) {
        IonState ion;
        ion.species_id = "H3O+";
        ion.mass_kg = mass_kg;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
        ion.pos = Vec3{0.0, 0.0, 0.0};
        ion.vel = Vec3{1000.0, 0.0, 0.0};  // Start with directed velocity
        
        PhysicsRng rng(999 + ion_idx);
        
        for (int i = 0; i < N_STEPS; ++i) {
            run_collision(handler, ion, dt, rng, env);
        }
        
        total_vx2 += ion.vel.x * ion.vel.x;
        total_vy2 += ion.vel.y * ion.vel.y;
        total_vz2 += ion.vel.z * ion.vel.z;
    }
    
    // Calculate ensemble-averaged velocity components
    double v2_total = total_vx2 + total_vy2 + total_vz2;
    double fraction_x = total_vx2 / v2_total;
    double fraction_y = total_vy2 / v2_total;
    double fraction_z = total_vz2 / v2_total;
    
    INFO("vx² fraction: " << fraction_x);
    INFO("vy² fraction: " << fraction_y);
    INFO("vz² fraction: " << fraction_z);
    
    // Each component should be roughly 1/3 (tighter tolerance with ensemble)
    REQUIRE(fraction_x == Approx(1.0/3.0).margin(0.05));
    REQUIRE(fraction_y == Approx(1.0/3.0).margin(0.05));
    REQUIRE(fraction_z == Approx(1.0/3.0).margin(0.05));
}

TEST_CASE("OUCollisionHandler: Fluctuation-Dissipation balance", "[collision][ou][thermalization]") {
    // ================================================================
    // Test that OU maintains thermal equilibrium over long time (ensemble)
    // ================================================================
    
    const int N_IONS = 1000;
    const double T_K = 300.0;
    const double mass_kg = 19.0 * AMU_TO_KG;
    const double v_thermal = std::sqrt(3.0 * BOLTZMANN_CONSTANT * T_K / mass_kg);
    
    EnvironmentConfig env;
    env.temperature_K = T_K;
    env.pressure_Pa = 2000.0;
    env.gas_species = "N2";
    env.gas_velocity_m_s = Vec3{0.0, 0.0, 0.0};
    env.compute_derived_properties();
    
    const double K_cm2_Vs = 2.7;
    const double gamma = fixture_mobility_rate(env, mass_kg, K_cm2_Vs);
    OUCollisionHandler handler(gamma);
    
    // Run long simulation for each ion
    const int N_STEPS = 5000;
    const double dt = 1e-8;
    
    double sum_vx2 = 0.0;
    double sum_vy2 = 0.0;
    double sum_vz2 = 0.0;
    
    #pragma omp parallel for reduction(+:sum_vx2,sum_vy2,sum_vz2)
    for (int ion_idx = 0; ion_idx < N_IONS; ++ion_idx) {
        IonState ion;
        ion.species_id = "H3O+";
        ion.mass_kg = mass_kg;
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.CCS_m2 = 24.9 * ANGSTROM2_TO_M2;
        ion.pos = Vec3{0.0, 0.0, 0.0};
        ion.vel = Vec3{v_thermal, 0.0, 0.0};  // Start at thermal energy
        
        PhysicsRng rng(777 + ion_idx);
        
        for (int i = 0; i < N_STEPS; ++i) {
            run_collision(handler, ion, dt, rng, env);
        }
        
        sum_vx2 += ion.vel.x * ion.vel.x;
        sum_vy2 += ion.vel.y * ion.vel.y;
        sum_vz2 += ion.vel.z * ion.vel.z;
    }
    
    // ================================================================
    // Verify ensemble maintains thermal equilibrium
    // ================================================================
    
    double mean_v2 = (sum_vx2 + sum_vy2 + sum_vz2) / N_IONS;
    double KE_avg_eV = 0.5 * mass_kg * mean_v2 / ELEM_CHARGE_C;
    double KE_thermal_eV = thermal_energy_eV(T_K);
    
    INFO("Average KE: " << KE_avg_eV << " eV");
    INFO("Thermal KE: " << KE_thermal_eV << " eV");
    
    // Should maintain thermal energy (ensemble average should be stable)
    REQUIRE(KE_avg_eV == Approx(KE_thermal_eV).margin(0.1 * KE_thermal_eV));
}

TEST_CASE("Production OU shares mixture species data and positive mobility drag", "[ou][local][mixture]") {
    EnvironmentConfig env;
    env.temperature_K=450.;env.pressure_Pa=100.;env.gas_species="He";
    env.gas_velocity_m_s={30.,-20.,10.};
    GasMixtureComponent he;he.species="He";he.mass_kg=4.002602*AMU_TO_KG;he.mole_fraction=.4;
    GasMixtureComponent n2;n2.species="N2";n2.mass_kg=28.0134*AMU_TO_KG;n2.mole_fraction=.6;
    env.gas_mixture={he,n2};env.compute_derived_properties();
    SpeciesDatabase database;
    database.species["probe"].ccs_hss_m2={{"He",10e-20},{"N2",80e-20}};
    for (double mass:{20.*AMU_TO_KG,80.*AMU_TO_KG}) {
        IonState ion;ion.mass_kg=mass;ion.ion_charge_C=-ELEM_CHARGE_C;
        ion.reduced_mobility_cm2_Vs=2.;ion.CCS_m2=25e-20;ion.species_id="probe";
        ion.vel={400.,200.,-100.};ion.active=ion.born=true;
        DampingForce authoritative(env,DampingModel::Friction,&database);
        const auto relaxation=authoritative.relaxation_state(ion);
        REQUIRE(relaxation.gamma_s_inv>0.);
        auto positive=ion;positive.ion_charge_C=ELEM_CHARGE_C;
        REQUIRE(authoritative.relaxation_state(positive).gamma_s_inv==relaxation.gamma_s_inv);
        DampingForce without_database(env,DampingModel::Friction);
        REQUIRE(std::abs(without_database.relaxation_state(ion).gamma_s_inv-relaxation.gamma_s_inv)>.01*relaxation.gamma_s_inv);
        PhysicsConfig config;config.collision_model=CollisionModel::Friction;config.enable_ou_thermalization=true;
        auto local=CollisionHandlerFactory::create(config,nullptr,0.,false,&database);
        OUCollisionHandler fixed(relaxation.gamma_s_inv);
        auto a=IonEnsemble::from_legacy({ion}),b=IonEnsemble::from_legacy({ion});
        auto av=a.collision_data(0),bv=b.collision_data(0);PhysicsRng ar(42),br(42);
        const double h=1./relaxation.gamma_s_inv;
        local->handle_collision(av,h,ar,env);fixed.handle_collision(bv,h,br,env);
        REQUIRE(av.kin.vel().x==bv.kin.vel().x);
        REQUIRE(av.kin.vel().y==bv.kin.vel().y);
        REQUIRE(av.kin.vel().z==bv.kin.vel().z);
    }
}
