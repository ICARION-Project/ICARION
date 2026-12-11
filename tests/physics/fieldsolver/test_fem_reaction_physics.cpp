// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
#include "core/integrator/SimulationEngine.h"
#include "core/integrator/strategies/RK45Strategy.h"
#include "core/integrator/strategies/RK4Strategy.h"
#include "core/physics/forces/ForceRegistry.h"
#include "core/physics/reactions/NoReactionHandler.h"
#include "core/physics/spacecharge/SpaceChargeFemReactionModel.h"
#include "core/utils/mathUtils.h"
#include "fieldsolver/config/FieldSolverConfigBridge.h"
#include "utils/constants.h"
#include <algorithm>
#include <array>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace ICARION::fieldsolver;
using ICARION::core::IonEnsemble;
using ICARION::core::IonState;
using ICARION::physics::SpaceChargeFemReactionModel;

// Unique directory, including under concurrent test runs; removed on exceptions.
struct Fixture {
    std::filesystem::path directory;
    Fixture() {
        std::random_device random;
        for (int attempt = 0; attempt < 10; ++attempt) {
            auto path =
                std::filesystem::temp_directory_path() /
                ("icarion-physics-" + std::to_string(random()) + "-" + std::to_string(random()));
            if (std::filesystem::create_directory(path)) {
                directory = path;
                return;
            }
        }
        throw std::runtime_error("Cannot create physics fixture directory");
    }
    ~Fixture() {
        std::error_code error;
        std::filesystem::remove_all(directory, error);
    }

    PreparedFieldProblem box(const std::vector<double>& x, const std::vector<double>& z) {
        std::vector<Vec3> nodes;
        for (double c : z)
            for (double b : x)
                for (double a : x)
                    nodes.push_back({a, b, c});
        auto id = [&](int i, int j, int k) { return (k * int(x.size()) + j) * int(x.size()) + i; };
        std::vector<std::array<int, 4>> tets;
        // Kuhn subdivision: globally conforming face diagonals, six tets/cell.
        for (int k = 0; k + 1 < int(z.size()); ++k)
            for (int j = 0; j + 1 < int(x.size()); ++j)
                for (int i = 0; i + 1 < int(x.size()); ++i) {
                    std::array<int, 3> permutation{0, 1, 2};
                    do {
                        std::array<int, 3> p{i, j, k};
                        std::array<int, 4> tet{id(i, j, k), 0, 0, id(i + 1, j + 1, k + 1)};
                        ++p[permutation[0]];
                        tet[1] = id(p[0], p[1], p[2]);
                        ++p[permutation[1]];
                        tet[2] = id(p[0], p[1], p[2]);
                        tets.push_back(tet);
                    } while (std::next_permutation(permutation.begin(), permutation.end()));
                }
        std::map<std::array<int, 3>, int> faces;
        for (auto tet : tets)
            for (int omitted = 0; omitted < 4; ++omitted) {
                std::array<int, 3> face{};
                int n = 0;
                for (int a = 0; a < 4; ++a)
                    if (a != omitted)
                        face[n++] = tet[a];
                std::sort(face.begin(), face.end());
                ++faces[face];
            }
        std::size_t exterior = 0;
        for (auto [face, count] : faces)
            if (count == 1)
                ++exterior;
        const auto path = directory / "box.msh";
        std::ofstream out(path);
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out << std::setprecision(17) << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
            << "$PhysicalNames\n2\n2 1 \"walls\"\n3 2 \"vacuum\"\n$EndPhysicalNames\n"
            << "$Nodes\n"
            << nodes.size() << '\n';
        for (std::size_t i = 0; i < nodes.size(); ++i)
            out << i + 1 << ' ' << nodes[i].x << ' ' << nodes[i].y << ' ' << nodes[i].z << '\n';
        out << "$EndNodes\n$Elements\n" << exterior + tets.size() << '\n';
        int element = 0;
        for (auto [face, count] : faces)
            if (count == 1)
                out << ++element << " 2 2 1 1 " << face[0] + 1 << ' ' << face[1] + 1 << ' '
                    << face[2] + 1 << '\n';
        for (auto tet : tets)
            out << ++element << " 4 2 2 2 " << tet[0] + 1 << ' ' << tet[1] + 1 << ' ' << tet[2] + 1
                << ' ' << tet[3] + 1 << '\n';
        out << "$EndElements\n";
        out.close();
        FieldSolverConfig config;
        config.geometry.kind = GeometryKind::ImportedMesh;
        config.geometry.mesh_file = path.string();
        config.boundary_conditions.conditions = {{"walls", BoundaryConditionKind::Dirichlet, 0.0}};
        config.numerics.tolerance = 1e-12;
        config.numerics.max_iterations = 20000;
        return prepare_space_charge_correction(config);
    }
};

std::vector<double> refine(std::vector<double> base, int factor) {
    std::vector<double> result;
    for (std::size_t i = 1; i < base.size(); ++i)
        for (int j = 0; j < factor; ++j)
            result.push_back(base[i - 1] + (base[i] - base[i - 1]) * j / factor);
    result.push_back(base.back());
    return result;
}
IonState ion(Vec3 position, double charge = ELEM_CHARGE_C) {
    IonState result;
    result.pos = position;
    result.vel = {0, 0, 0};
    result.ion_charge_C = charge;
    result.mass_kg = AMU_TO_KG;
    result.active = true;
    result.born = true;
    result.current_domain_index = 0;
    return result;
}
using ::norm;
Vec3 difference(Vec3 a, Vec3 b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

// Fall from rest: z''=-A/z^2. Integrating the energy equation gives
// t=sqrt(d^3/(2*A))*(acos(sqrt(u))+sqrt(u*(1-u))), u=z/d.
double plane_fall_height(const IonState& particle, double time) {
    const double d = particle.pos.z;
    const double a =
        COULOMB_CONST * particle.ion_charge_C * particle.ion_charge_C / (4 * particle.mass_kg);
    const double scale = std::sqrt(d * d * d / (2 * a));
    REQUIRE(time < scale * std::acos(-1.0) / 2);
    double low = 0, high = 1;
    for (int iteration = 0; iteration < 80; ++iteration) {
        const double u = (low + high) / 2;
        const double elapsed = scale * (std::acos(std::sqrt(u)) + std::sqrt(u * (1 - u)));
        if (elapsed > time)
            low = u;
        else
            high = u;
    }
    return d * (low + high) / 2;
}
} // namespace

TEST_CASE("FEM near-plane image force approaches analytic attraction under refinement",
          "[fieldsolver][spacecharge][physics-reference]") {
    // Infinite-plane reference: image -q at -d; E_z=-k*q/(4*d^2).
    // Finite grounded box has additional walls: this is an approximation test,
    // not an assertion that its continuum solution equals the infinite plane.
    Fixture fixture;
    std::vector<double> errors;
    std::vector<double> trajectory_errors;
    Vec3 finest_field;
    for (int refinement : {1, 2, 4}) {
        auto problem = fixture.box(refine({-8, -4, -2, -1, 0, 1, 2, 4, 8}, refinement),
                                   refine({0, 0.5, 1, 2, 4, 8}, refinement));
        auto model = std::make_shared<SpaceChargeFemReactionModel>(problem);
        const auto particle = ion({0.07, -0.09, 0.83});
        auto ions = IonEnsemble::from_legacy({particle});
        model->update_fields(ions, 0.0);
        const auto field = model->sample_electric_field(0);
        finest_field = field;
        const Vec3 exact{
            0, 0, -COULOMB_CONST * particle.ion_charge_C / (4 * particle.pos.z * particle.pos.z)};
        const double error = norm(difference(field, exact)) / norm(exact);
        std::cout << "image_plane refinement=" << refinement << " relative_field_error=" << error
                  << '\n';
        CHECK(field.z < 0);
        errors.push_back(error);
        ions.charge_data()[0] = -particle.ion_charge_C;
        model->update_fields(ions, 0.0);
        const auto reversed = model->sample_electric_field(0);
        CHECK(norm({field.x + reversed.x, field.y + reversed.y, field.z + reversed.z}) <
              norm(exact) * 1e-9);
        CHECK(ions.charge_data()[0] * reversed.z < 0); // Attraction for either charge sign.

        // Real production RK4 stage coupling, with an independent analytic
        // infinite-plane trajectory reference and a small fixed temporal error.
        ions = IonEnsemble::from_legacy({particle});
        ICARION::config::DomainConfig domain;
        domain.geometry.radius_m = 20;
        domain.geometry.length_m = 8;
        domain.finalize();
        auto registry = std::make_shared<ICARION::physics::ForceRegistry>(domain);
        registry->set_space_charge_model(model);
        ICARION::integrator::RK4Strategy strategy;
        constexpr double duration = 0.2;
        constexpr int steps = 8;
        for (int step = 0; step < steps; ++step)
            REQUIRE(strategy.step_batch_with_stage_refresh(
                ions, step * duration / steps, duration / steps, {registry}, {0},
                [&](double time) { model->update_fields(ions, time); }));
        const Vec3 expected_position{particle.pos.x, particle.pos.y,
                                     plane_fall_height(particle, duration)};
        const Vec3 final_position{ions.pos_x_data()[0], ions.pos_y_data()[0], ions.pos_z_data()[0]};
        const double trajectory_error = norm(difference(final_position, expected_position)) /
                                        (particle.pos.z - expected_position.z);
        trajectory_errors.push_back(trajectory_error);
        std::cout << "image_plane refinement=" << refinement
                  << " relative_displacement_error=" << trajectory_error << '\n';
    }
    CHECK(errors[1] < errors[0]);
    CHECK(errors[2] < errors[1]);
    CHECK(errors.back() < 0.08);
    CHECK(trajectory_errors[1] < trajectory_errors[0]);
    CHECK(trajectory_errors[2] < trajectory_errors[1]);
    CHECK(trajectory_errors.back() < 0.08);

    // Move ONLY distant walls: keep exactly the same local mesh spacing.
    const auto expanded = fixture.box(refine({-16, -8, -4, -2, -1, 0, 1, 2, 4, 8, 16}, 4),
                                      refine({0, 0.5, 1, 2, 4, 8, 16}, 4));
    SpaceChargeFemReactionModel distant_walls(expanded);
    auto ions = IonEnsemble::from_legacy({ion({0.07, -0.09, 0.83})});
    distant_walls.update_fields(ions, 0);
    const double reference_scale = COULOMB_CONST * ELEM_CHARGE_C / (4 * 0.83 * 0.83);
    const double wall_effect =
        norm(difference(distant_walls.sample_electric_field(0), finest_field)) / reference_scale;
    std::cout << "image_plane relative_wall_extent_effect=" << wall_effect << '\n';
    CHECK(wall_effect < 0.01);

    // Closer to the electrode, also compare both signs against independent
    // mirror charges. Normalize by the sum of image-field magnitudes, not a
    // nearly cancelling net field or the much larger direct pair field.
    for (double sign : {1.0, -1.0}) {
        std::vector<IonState> particles{ion({0.07, -0.09, 0.43}),
                                        ion({0.34, 0.12, 0.61}, sign * ELEM_CHARGE_C)};
        auto pair = IonEnsemble::from_legacy(particles);
        distant_walls.update_fields(pair, 0);
        for (std::size_t i = 0; i < particles.size(); ++i) {
            Vec3 expected{};
            double image_scale = 0;
            for (std::size_t j = 0; j < particles.size(); ++j) {
                const auto& source = particles[j];
                const auto mirror = Vec3{source.pos.x, source.pos.y, -source.pos.z};
                const auto delta = particles[i].pos - mirror;
                const double r = norm(delta);
                const auto image_field =
                    delta * (-COULOMB_CONST * source.ion_charge_C / (r * r * r));
                expected += image_field;
                image_scale += norm(image_field);
                if (i != j) {
                    const auto separation = particles[i].pos - source.pos;
                    const double distance = norm(separation);
                    expected += separation * (COULOMB_CONST * source.ion_charge_C /
                                              (distance * distance * distance));
                }
            }
            const double error =
                norm(distant_walls.sample_electric_field(i) - expected) / image_scale;
            std::cout << "near_plane pair_sign=" << sign << " ion=" << i
                      << " scaled_image_error=" << error << '\n';
            CHECK(error < 0.20);
        }
    }
}

TEST_CASE("FEM two-ion fields preserve signed superposition and exact free-space pair forces",
          "[fieldsolver][spacecharge][physics-reference]") {
    Fixture fixture;
    const auto problem = fixture.box({0, 0.5, 1}, {0, 0.5, 1});
    for (double sign : {1.0, -1.0}) {
        const auto a = ion({0.31, 0.27, 0.21});
        const auto b = ion({0.38, 0.32, 0.25}, sign * ELEM_CHARGE_C);
        SpaceChargeFemReactionModel model(problem);
        auto ions = IonEnsemble::from_legacy({a, b});
        model.update_fields(ions, 0);
        fem_tet::FemTetReactionSolver response(problem);
        const auto ra = response.energy_consistent_fields({{a.pos, a.ion_charge_C}, {b.pos, 0}});
        const auto rb = response.energy_consistent_fields({{a.pos, 0}, {b.pos, b.ion_charge_C}});
        const auto delta = difference(a.pos, b.pos);
        const double r = norm(delta);
        const Vec3 pair{COULOMB_CONST * b.ion_charge_C * delta.x / (r * r * r),
                        COULOMB_CONST * b.ion_charge_C * delta.y / (r * r * r),
                        COULOMB_CONST * b.ion_charge_C * delta.z / (r * r * r)};
        const auto field = model.sample_electric_field(0);
        CHECK(norm(difference(field, {ra[0].x + rb[0].x + pair.x, ra[0].y + rb[0].y + pair.y,
                                      ra[0].z + rb[0].z + pair.z})) < norm(pair) * 1e-10);
        const auto other = model.sample_electric_field(1);
        const auto directA =
            difference(field, {ra[0].x + rb[0].x, ra[0].y + rb[0].y, ra[0].z + rb[0].z});
        const auto directB =
            difference(other, {ra[1].x + rb[1].x, ra[1].y + rb[1].y, ra[1].z + rb[1].z});
        CHECK(norm({a.ion_charge_C * directA.x + b.ion_charge_C * directB.x,
                    a.ion_charge_C * directA.y + b.ion_charge_C * directB.y,
                    a.ion_charge_C * directA.z + b.ion_charge_C * directB.z}) <
              a.ion_charge_C * norm(pair) * 1e-10);
    }
}

TEST_CASE("FEM reaction energy audit includes source and target displacement",
          "[fieldsolver][spacecharge][physics-reference][energy-audit]") {
    Fixture fixture;
    std::vector<double> energy_errors;
    // Off internal tetrahedron faces at every refinement: the derivative audit
    // must not average two discontinuous P1 gradients across an element face.
    const Vec3 position{0.07, -0.09, 0.8317};
    const double q = ELEM_CHARGE_C;
    // Grounded plane: U = 1/2 q phi_reaction = -k q^2/(4z), not q phi_reaction.
    const double plane_energy = -COULOMB_CONST * q*q / (4 * position.z);
    const double plane_force = plane_energy / position.z;
    for (int refinement : {1, 2, 4}) {
        const auto problem = fixture.box(refine({-8, -4, -2, -1, 0, 1, 2, 4, 8}, refinement),
                                          refine({0, 0.5, 1, 2, 4, 8}, refinement));
        fem_tet::FemTetReactionSolver response(problem);
        const auto sample = response.sample_response({{position, q}}, {position}).at(0);
        REQUIRE(sample.valid);
        const double energy = 0.5 * q * sample.potential_V;
        REQUIRE(energy < 0);
        energy_errors.push_back(std::abs(energy / plane_energy - 1));
        const auto field = response.electric_fields({{position, q}}, {position}).at(0);
        CHECK(norm(field - sample.electric_field_V_per_m) < norm(field) * 1e-12);
        auto displaced_energy = [&](double dz) {
            auto moved = position;
            moved.z += dz;
            // Re-solve with the source moved as well as the observation point.
            const auto displaced = response.sample_response({{moved, q}}, {moved}).at(0);
            REQUIRE(displaced.tetrahedron_index == sample.tetrahedron_index);
            return 0.5 * q * displaced.potential_V;
        };
        auto energy_force = [&](double epsilon) {
            return -(displaced_energy(epsilon) - displaced_energy(-epsilon)) / (2 * epsilon);
        };
        const double coarse = energy_force(1e-4);
        const double fine = energy_force(5e-5);
        CHECK(std::abs(coarse - fine) / std::abs(plane_force) < 1e-5);
        CHECK(fine < 0);
        auto fixed_source_potential = [&](double dz) {
            auto target = position;
            target.z += dz;
            const auto displaced = response.sample_response({{position, q}}, {target}).at(0);
            REQUIRE(displaced.tetrahedron_index == sample.tetrahedron_index);
            return displaced.potential_V;
        };
        const double target_force = -q * (fixed_source_potential(5e-5) -
                                           fixed_source_potential(-5e-5)) / 1e-4;
        CHECK(std::abs(target_force - q * field.z) / std::abs(plane_force) < 1e-7);
        const double defect = std::abs(q * field.z - fine) / std::abs(plane_force);
        const auto corrected = response.energy_consistent_fields({{position, q}}).at(0);
        const double corrected_defect = std::abs(q * corrected.z - fine) / std::abs(plane_force);
        CHECK(corrected_defect < 1e-5);
        std::cout << "reaction_energy refinement=" << refinement
                  << " relative_plane_energy_error=" << energy_errors.back()
                  << " force_energy_defect_over_plane_force="
                  << defect << " corrected_defect=" << corrected_defect
                  << " energy_consistent_at_1e-5=" << (corrected_defect < 1e-5)
                  << " relative_plane_energy_force_error=" << std::abs(fine / plane_force - 1)
                  << '\n';
    }
    // Independent energy-reference refinement alongside the adjoint consistency gate.
    CHECK(energy_errors[1] < energy_errors[0]);
    CHECK(energy_errors[2] < energy_errors[1]);
    CHECK(energy_errors[2] < 0.08);
}

TEST_CASE("Coupled FEM trajectories converge in timestep on a fixed mesh",
          "[fieldsolver][spacecharge][physics-reference][integration]") {
    Fixture fixture;
    const auto problem = fixture.box({0, 0.5, 1}, {0, 0.5, 1});
    const auto initial = ion({0.31, 0.27, 0.21});
    const double duration = 0.2;
    const auto run = [&](int steps, bool adaptive, double tolerance) {
        ICARION::config::FullConfig config;
        config.simulation.total_time_s = duration;
        config.simulation.dt_s = duration / steps;
        config.simulation.integrator = adaptive ? "RK45" : "RK4";
        config.simulation.write_interval = 1;
        config.simulation.compute_derived();
        config.physics.collision_model = ICARION::config::CollisionModel::NoCollisions;
        config.physics.enable_reactions = false;
        config.output.folder = fixture.directory.string();
        config.output.trajectory_file = "trajectory.h5";
        ICARION::config::DomainConfig domain;
        domain.name = "convergence";
        domain.instrument = ICARION::config::Instrument::IMS;
        domain.geometry.radius_m = 2;
        domain.geometry.length_m = 1;
        domain.finalize();
        config.domains.push_back(domain);
        auto model = std::make_shared<SpaceChargeFemReactionModel>(problem);
        auto registry = std::make_shared<ICARION::physics::ForceRegistry>(config.domains[0]);
        registry->set_space_charge_model(model);
        std::shared_ptr<ICARION::integrator::IIntegrationStrategy> strategy;
        if (adaptive) {
            ICARION::integrator::RK45Strategy::AdaptiveConfig settings;
            settings.atol = tolerance;
            settings.rtol = tolerance;
            settings.accept_at_dt_min = false;
            strategy = std::make_shared<ICARION::integrator::RK45Strategy>(settings);
        } else
            strategy = std::make_shared<ICARION::integrator::RK4Strategy>();
        auto reactions = std::make_shared<ICARION::physics::NoReactionHandler>();
        ICARION::integrator::SimulationEngine engine(config, {registry}, strategy, nullptr,
                                                     reactions);
        auto ions = IonEnsemble::from_legacy({initial});
        auto result = engine.run(ions);
        REQUIRE(result.active_data()[0]);
        REQUIRE(result.time_data()[0] == Catch::Approx(duration).epsilon(1e-12));
        REQUIRE(model->updates() >= 4);
        return std::array<double, 6>{result.pos_x_data()[0], result.pos_y_data()[0],
                                     result.pos_z_data()[0], result.vel_x_data()[0],
                                     result.vel_y_data()[0], result.vel_z_data()[0]};
    };
    // Temporal reference uses the SAME spatial operator: not a continuum-physics claim.
    const auto reference = run(256, false, 0);
    auto error = [&](const auto& state) {
        double sum = 0;
        for (int i = 0; i < 6; ++i) {
            // Compare length-scale errors: velocity error multiplied by duration.
            const double delta = (state[i] - reference[i]) * (i < 3 ? 1.0 : duration);
            sum += delta * delta;
        }
        return std::sqrt(sum);
    };
    CHECK(error(run(128, false, 0)) < 1e-12);
    std::vector<double> errors;
    for (int steps : {2, 4, 8}) {
        errors.push_back(error(run(steps, false, 0)));
        std::cout << "trajectory RK4 steps=" << steps << " state_error_m=" << errors.back() << '\n';
    }
    CHECK(errors[1] < errors[0] / 8);
    CHECK(errors[2] < errors[1] / 8);
    const double loose = error(run(1, true, 1e-5));
    const double tight = error(run(1, true, 1e-10));
    std::cout << "trajectory RK45 loose=" << loose << " tight=" << tight << '\n';
    CHECK(tight < loose);
    CHECK(tight < 1e-8);
}

TEST_CASE("Adjoint reaction forces equal signed multi-ion energy derivatives in all axes",
          "[fieldsolver][spacecharge][physics-reference][energy-audit]") {
    Fixture fixture;
    for (const auto& axis : {std::vector<double>{0, 1}, std::vector<double>{0, 0.5, 1}}) {
        const auto problem = fixture.box(axis, axis);
        fem_tet::FemTetReactionSolver response(problem);
        for (double sign : {1.0, -1.0}) {
            std::vector<fem_tet::TetPointCharge> sources{
                {{0.31, 0.27, 0.21}, ELEM_CHARGE_C},
                {{0.38, 0.32, 0.263}, sign * ELEM_CHARGE_C}};
            const auto fields = response.energy_consistent_fields(sources);
            auto energy = [&](const auto& charges) {
                const auto samples = response.sample_response(charges,
                    {charges[0].position_m, charges[1].position_m});
                return 0.5 * (charges[0].charge_C * samples[0].potential_V +
                              charges[1].charge_C * samples[1].potential_V);
            };
            for (std::size_t i = 0; i < sources.size(); ++i)
                for (int component = 0; component < 3; ++component) {
                    constexpr double h = 1e-6;
                    auto plus = sources, minus = sources;
                    auto shift = [&](Vec3& p, double amount) {
                        if (component == 0) p.x += amount;
                        else if (component == 1) p.y += amount;
                        else p.z += amount;
                    };
                    shift(plus[i].position_m, h);
                    shift(minus[i].position_m, -h);
                    const double expected = -(energy(plus) - energy(minus)) / (2*h);
                    const double field = component == 0 ? fields[i].x :
                                         component == 1 ? fields[i].y : fields[i].z;
                    const double scale = COULOMB_CONST * ELEM_CHARGE_C * ELEM_CHARGE_C;
                    CHECK(std::abs(sources[i].charge_C * field - expected) / scale < 1e-6);
                }
        }
        const auto neutral = response.energy_consistent_fields({{{0.31, 0.27, 0.21}, 0}});
        CHECK(norm(neutral.at(0)) == 0);
        CHECK(response.energy_consistent_fields({}).empty());
    }
}

TEST_CASE("Coupled FEM trajectory energy drift decreases under timestep refinement",
          "[fieldsolver][spacecharge][physics-reference][energy-audit][integration]") {
    Fixture fixture;
    const auto problem = fixture.box({0, 0.5, 1}, {0, 0.5, 1});
    fem_tet::FemTetReactionSolver response(problem);
    const auto initial = ion({0.31, 0.27, 0.21});
    const double q = initial.ion_charge_C;
    const auto initial_sample = response.sample_response({{initial.pos, q}}, {initial.pos}).at(0);
    const double initial_energy = 0.5 * q * initial_sample.potential_V;
    REQUIRE(initial_energy < 0);
    std::vector<double> errors;
    for (int steps : {2, 4, 8}) {
        auto ions = IonEnsemble::from_legacy({initial});
        auto model = std::make_shared<SpaceChargeFemReactionModel>(problem);
        ICARION::config::DomainConfig domain;
        domain.geometry.radius_m = 2;
        domain.geometry.length_m = 1;
        domain.finalize();
        auto registry = std::make_shared<ICARION::physics::ForceRegistry>(domain);
        registry->set_space_charge_model(model);
        ICARION::integrator::RK4Strategy strategy;
        constexpr double duration = 0.2;
        double drift = 0;
        for (int step = 0; step < steps; ++step) {
            REQUIRE(strategy.step_batch_with_stage_refresh(
                ions, step * duration / steps, duration / steps, {registry}, {0},
                [&](double time) { model->update_fields(ions, time); }));
            const Vec3 p{ions.pos_x_data()[0], ions.pos_y_data()[0], ions.pos_z_data()[0]};
            const Vec3 v{ions.vel_x_data()[0], ions.vel_y_data()[0], ions.vel_z_data()[0]};
            const auto sample = response.sample_response({{p, q}}, {p}).at(0);
            REQUIRE(sample.tetrahedron_index == initial_sample.tetrahedron_index);
            REQUIRE(ions.active_data()[0]);
            const double energy = 0.5 * initial.mass_kg * norm(v)*norm(v) +
                0.5 * q * sample.potential_V;
            REQUIRE(std::isfinite(energy));
            drift = std::max(drift, std::abs((energy-initial_energy)/initial_energy));
        }
        errors.push_back(drift);
        std::cout << "reaction_trajectory steps=" << steps << " relative_energy_drift=" << drift << '\n';
    }
    CHECK(errors[1] < errors[0]/8);
    CHECK(errors[2] < errors[1]/8);
    CHECK(errors[2] < 1e-7);
}

TEST_CASE("FEM trajectories cross element faces with controlled energy drift and RK45 retries",
          "[fieldsolver][spacecharge][physics-reference][mesh-crossing][integration]") {
    Fixture fixture;
    const auto problem = fixture.box({0, 0.25, 0.5, 0.75, 1}, {0, 0.25, 0.5, 0.75, 1});
    fem_tet::FemTetReactionSolver response(problem);
    auto initial = ion({0.18, 0.29, 0.37});
    initial.mass_kg = 1000 * AMU_TO_KG;
    initial.vel = {0.15, 0.03, 0.015};
    constexpr double duration = 3.0; // 15x the smooth-path fixture duration.
    const double q = initial.ion_charge_C;
    const double initial_potential = 0.5 * q * response.sample_response(
        {{initial.pos, q}}, {initial.pos}).at(0).potential_V;
    const double initial_kinetic = 0.5 * initial.mass_kg * norm(initial.vel)*norm(initial.vel);
    const double initial_energy = initial_kinetic + initial_potential;
    const double scale = initial_kinetic + std::abs(initial_potential);
    struct Result {
        Vec3 position, velocity;
        double drift = 0;
        std::size_t rejected = 0;
    };
    auto run = [&](int fixed_steps, double tolerance) {
        auto ions = IonEnsemble::from_legacy({initial});
        auto model = std::make_shared<SpaceChargeFemReactionModel>(problem);
        ICARION::config::DomainConfig domain;
        domain.geometry.radius_m = 2;
        domain.geometry.length_m = 1;
        domain.finalize();
        auto registry = std::make_shared<ICARION::physics::ForceRegistry>(domain);
        registry->set_space_charge_model(model);
        ICARION::integrator::RK4Strategy rk4;
        ICARION::integrator::RK45Strategy::AdaptiveConfig settings;
        settings.atol = settings.rtol = tolerance;
        settings.accept_at_dt_min = false;
        ICARION::integrator::RK45Strategy rk45(settings);
        rk45.enable_stats(true);
        Result result;
        std::set<std::size_t> visited;
        double time = 0, suggested = 0.1;
        std::size_t steps = 0, base_refreshes = 0;
        while (time < duration) {
            REQUIRE(++steps < 10000);
            const std::array<double, 6> base{ions.pos_x_data()[0], ions.pos_y_data()[0],
                ions.pos_z_data()[0], ions.vel_x_data()[0], ions.vel_y_data()[0], ions.vel_z_data()[0]};
            auto refresh = [&](double stage_time) {
                if (stage_time == time) {
                    ++base_refreshes;
                    // Every rejected trial must start again from exactly the
                    // accepted ensemble, not a previous trial's intermediate state.
                    const std::array<double, 6> state{ions.pos_x_data()[0], ions.pos_y_data()[0],
                        ions.pos_z_data()[0], ions.vel_x_data()[0], ions.vel_y_data()[0], ions.vel_z_data()[0]};
                    REQUIRE(state == base);
                }
                model->update_fields(ions, stage_time);
            };
            const double requested = std::min(duration-time,
                fixed_steps ? duration/fixed_steps : std::min(0.1, suggested));
            double used = requested;
            if (fixed_steps) {
                REQUIRE(rk4.step_batch_with_stage_refresh(ions, time, requested, {registry}, {0}, refresh));
            } else {
                const auto step = rk45.step_batch_adaptive(ions, time, requested, {registry}, {0}, refresh);
                REQUIRE(step.accepted);
                REQUIRE(step.dt_used > 0);
                REQUIRE(step.dt_used <= requested);
                used = step.dt_used;
                suggested = step.dt_next;
            }
            REQUIRE(time + used > time);
            time += used;
            REQUIRE(ions.active_data()[0]);
            result.position = {ions.pos_x_data()[0], ions.pos_y_data()[0], ions.pos_z_data()[0]};
            result.velocity = {ions.vel_x_data()[0], ions.vel_y_data()[0], ions.vel_z_data()[0]};
            const auto sample = response.sample_response({{result.position, q}}, {result.position}).at(0);
            visited.insert(sample.tetrahedron_index);
            const double energy = 0.5 * initial.mass_kg * norm(result.velocity)*norm(result.velocity) +
                                  0.5 * q * sample.potential_V;
            REQUIRE(std::isfinite(energy));
            result.drift = std::max(result.drift, std::abs(energy-initial_energy)/scale);
        }
        CHECK(time == Catch::Approx(duration).epsilon(1e-12));
        REQUIRE(visited.size() >= 4);
        if (!fixed_steps) {
            result.rejected = rk45.get_stats().rejected_steps;
            CHECK(base_refreshes == steps + result.rejected);
            CHECK(rk45.get_stats().sum_step_used == Catch::Approx(duration).epsilon(1e-12));
        }
        std::cout << "mesh_crossing fixed_steps=" << fixed_steps << " tolerance=" << tolerance
                  << " accepted=" << steps << " rejected=" << result.rejected
                  << " elements=" << visited.size() << " energy_drift=" << result.drift << '\n';
        return result;
    };
    const auto coarse = run(32, 1e-6);
    const auto medium = run(128, 1e-6);
    const auto fine = run(512, 1e-6);
    CHECK(fine.drift < coarse.drift);
    CHECK(fine.drift < 1e-5);
    const auto loose = run(0, 1e-6);
    const auto intermediate = run(0, 1e-9);
    const auto tight = run(0, 1e-11);
    const auto reference = run(0, 1e-12);
    const auto reference_check = run(0, 1e-13);
    REQUIRE(tight.rejected > 0);
    CHECK(tight.drift < loose.drift);
    CHECK(tight.drift < 1e-7);
    const auto error = [&](const Result& value) {
        return norm(value.position-reference.position) + duration * norm(value.velocity-reference.velocity);
    };
    std::cout << "mesh_crossing state_errors=" << error(coarse) << ',' << error(medium) << ','
              << error(fine) << " adaptive=" << error(loose) << ',' << error(intermediate) << ','
              << error(tight) << " reference_check=" << error(reference_check) << '\n';
    CHECK(error(reference_check) < 1e-8);
    CHECK(error(fine) < error(coarse));
    CHECK(error(tight) < error(loose));
    CHECK(error(tight) < 1e-6);
}

TEST_CASE("FEM eight-ion near-plane clouds converge against image charges",
          "[fieldsolver][spacecharge][physics-reference][cloud-spatial]") {
    Fixture fixture;
    // An independent infinite-plane reference, not another call to the FEM
    // operator. Normalize by summed image magnitudes to expose reaction error
    // even with dominant direct pairs or mixed-sign cancellation.
    std::array<std::vector<double>, 2> errors;
    std::array<std::vector<Vec3>, 2> finest;
    std::array<std::vector<double>, 2> scales;
    for (int refinement : {1, 2, 4, 0}) {
        const bool expanded = refinement == 0;
        const auto problem = expanded
            ? fixture.box(refine({-16, -8, -4, -2, -1, 0, 1, 2, 4, 8, 16}, 4),
                          refine({0, 0.5, 1, 2, 4, 8, 16}, 4))
            : fixture.box(refine({-8, -4, -2, -1, 0, 1, 2, 4, 8}, refinement),
                          refine({0, 0.5, 1, 2, 4, 8}, refinement));
        SpaceChargeFemReactionModel model(problem);
        for (int mixed : {0, 1}) {
            std::vector<IonState> particles;
            for (int i = 0; i < 8; ++i)
                particles.push_back(ion({-0.37 + 0.62*(i%2), -0.29 + 0.54*((i/2)%2),
                                         0.43 + 0.38*(i/4)},
                                        mixed && i%2 ? -ELEM_CHARGE_C : ELEM_CHARGE_C));
            auto ions = IonEnsemble::from_legacy(particles);
            model.update_fields(ions, 0);
            double maximum = 0, extent = 0;
            for (std::size_t i = 0; i < particles.size(); ++i) {
                Vec3 expected{};
                double image_scale = 0;
                for (std::size_t j = 0; j < particles.size(); ++j) {
                    const auto& source = particles[j];
                    const auto delta = particles[i].pos - Vec3{source.pos.x, source.pos.y, -source.pos.z};
                    const double r = norm(delta);
                    const auto image = delta * (-COULOMB_CONST * source.ion_charge_C/(r*r*r));
                    expected += image;
                    image_scale += norm(image);
                    if (i != j) {
                        const auto pair = particles[i].pos-source.pos;
                        const double distance = norm(pair);
                        expected += pair * (COULOMB_CONST * source.ion_charge_C/(distance*distance*distance));
                    }
                }
                const auto field = model.sample_electric_field(i);
                const double error = norm(field-expected)/image_scale;
                REQUIRE(std::isfinite(error));
                maximum = std::max(maximum, error);
                if (refinement == 4) {
                    finest[mixed].push_back(field);
                    scales[mixed].push_back(image_scale);
                }
                if (expanded)
                    extent = std::max(extent, norm(field-finest[mixed].at(i))/scales[mixed].at(i));
            }
            std::cout << "cloud_spatial mixed=" << mixed << " refinement=" << refinement
                      << " max_scaled_image_error=" << maximum << " extent_effect=" << extent << '\n';
            if (expanded) {
                CHECK(extent < 0.01);
                CHECK(maximum < 0.08);
            } else {
                errors[mixed].push_back(maximum);
            }
        }
    }
    for (const auto& sequence : errors) {
        CHECK(sequence[1] < sequence[0]);
        CHECK(sequence[2] < sequence[1]);
        CHECK(sequence[2] < 0.08);
    }
}

TEST_CASE("FEM cloud trajectories converge spatially against independent image dynamics",
          "[fieldsolver][spacecharge][physics-reference][cloud-path-spatial]") {
    Fixture fixture;
    constexpr double duration = 0.2;
    for (bool mixed : {false, true}) {
        std::vector<IonState> initial;
        for (int i = 0; i < 8; ++i) {
            auto p = ion({-0.37+0.62*(i%2), -0.29+0.54*((i/2)%2), 0.43+0.38*(i/4)},
                         mixed && i%2 ? -ELEM_CHARGE_C : ELEM_CHARGE_C);
            p.mass_kg = 10*AMU_TO_KG;
            initial.push_back(p);
        }
        // Independent velocity-Verlet integration of direct and mirror charges.
        // Every acceleration uses one synchronized population, including self images.
        auto reference = [&](int steps) {
            auto state = initial;
            auto acceleration = [&](const std::vector<IonState>& values) {
                std::vector<Vec3> result(values.size());
                for (std::size_t i = 0; i < values.size(); ++i)
                    for (std::size_t j = 0; j < values.size(); ++j) {
                        const auto image = values[i].pos-Vec3{values[j].pos.x, values[j].pos.y, -values[j].pos.z};
                        const double r = norm(image);
                        const double k = COULOMB_CONST*values[i].ion_charge_C*values[j].ion_charge_C/values[i].mass_kg;
                        result[i] += image*(-k/(r*r*r));
                        if (i != j) {
                            const auto pair = values[i].pos-values[j].pos;
                            const double d = norm(pair);
                            result[i] += pair*(k/(d*d*d));
                        }
                    }
                return result;
            };
            const double dt = duration/steps;
            auto a = acceleration(state);
            for (int step = 0; step < steps; ++step) {
                for (std::size_t i = 0; i < state.size(); ++i)
                    state[i].pos += state[i].vel*dt + a[i]*(0.5*dt*dt);
                const auto next = acceleration(state);
                for (std::size_t i = 0; i < state.size(); ++i)
                    state[i].vel += (a[i]+next[i])*(0.5*dt);
                a = next;
            }
            return state;
        };
        const auto exact = reference(4096);
        const auto checked = reference(8192);
        auto distance = [&](const std::vector<IonState>& a, const std::vector<IonState>& b) {
            double result = 0;
            for (std::size_t i = 0; i < a.size(); ++i)
                result = std::max(result, norm(a[i].pos-b[i].pos)+duration*norm(a[i].vel-b[i].vel));
            return result;
        };
        const double scale = distance(exact, initial);
        REQUIRE(scale > 0);
        CHECK(distance(exact, checked)/scale < 1e-6);
        std::vector<double> errors;
        for (int refinement : {1, 2, 4}) {
            const auto problem = fixture.box(refine({-8,-4,-2,-1,0,1,2,4,8}, refinement),
                                              refine({0,0.5,1,2,4,8}, refinement));
            auto run = [&](int steps) {
                auto ions = IonEnsemble::from_legacy(initial);
                auto model = std::make_shared<SpaceChargeFemReactionModel>(problem);
                ICARION::config::DomainConfig domain;
                domain.geometry.radius_m = 20;
                domain.geometry.length_m = 8;
                domain.finalize();
                auto registry = std::make_shared<ICARION::physics::ForceRegistry>(domain);
                registry->set_space_charge_model(model);
                ICARION::integrator::RK4Strategy integrator;
                for (int step = 0; step < steps; ++step)
                    REQUIRE(integrator.step_batch_with_stage_refresh(ions, step*duration/steps,
                        duration/steps, {registry}, std::vector<int>(initial.size(), 0),
                        [&](double time) { model->update_fields(ions, time); }));
                auto result = initial;
                for (std::size_t i = 0; i < result.size(); ++i) {
                    REQUIRE(ions.active_data()[i]);
                    result[i].pos = {ions.pos_x_data()[i], ions.pos_y_data()[i], ions.pos_z_data()[i]};
                    result[i].vel = {ions.vel_x_data()[i], ions.vel_y_data()[i], ions.vel_z_data()[i]};
                    REQUIRE(std::isfinite(norm(result[i].pos)));
                    REQUIRE(std::isfinite(norm(result[i].vel)));
                }
                return result;
            };
            const auto result = run(16);
            errors.push_back(distance(result, exact)/scale);
            if (refinement == 4)
                CHECK(distance(result, run(32))/scale < 1e-3);
            std::cout << "cloud_path_spatial mixed=" << mixed << " refinement=" << refinement
                      << " normalized_state_error=" << errors.back() << '\n';
        }
        CHECK(errors[1] < errors[0]);
        CHECK(errors[2] < errors[1]);
        CHECK(errors[2] < 0.08);
    }
}

TEST_CASE("FEM eight-ion clouds converge through element crossings",
          "[fieldsolver][spacecharge][physics-reference][cloud-convergence]") {
    Fixture fixture;
    const auto problem = fixture.box({0, 0.25, 0.5, 0.75, 1}, {0, 0.25, 0.5, 0.75, 1});
    fem_tet::FemTetReactionSolver response(problem);
    constexpr double duration = 3.0;
    for (bool mixed : {false, true}) {
        std::vector<IonState> initial;
        for (int i = 0; i < 8; ++i) {
            auto particle = ion({0.17 + 0.16*(i%2), 0.23 + 0.28*((i/2)%2),
                                 0.31 + 0.24*(i/4)},
                                mixed && i%2 ? -ELEM_CHARGE_C : ELEM_CHARGE_C);
            particle.mass_kg = 1000 * AMU_TO_KG;
            particle.vel = {0.10, 0.013, 0.007};
            initial.push_back(particle);
        }
        struct Result {
            std::vector<Vec3> positions, velocities;
            double drift = 0;
        };
        auto run = [&](double tolerance) {
            auto ions = IonEnsemble::from_legacy(initial);
            auto model = std::make_shared<SpaceChargeFemReactionModel>(problem);
            ICARION::config::DomainConfig domain;
            domain.geometry.radius_m = 2;
            domain.geometry.length_m = 1;
            domain.finalize();
            auto registry = std::make_shared<ICARION::physics::ForceRegistry>(domain);
            registry->set_space_charge_model(model);
            ICARION::integrator::RK45Strategy::AdaptiveConfig settings;
            settings.atol = settings.rtol = tolerance;
            settings.accept_at_dt_min = false;
            ICARION::integrator::RK45Strategy integrator(settings);
            const auto energy0 = model->evaluate_energy(ions);
            const double total0 = energy0.kinetic_J + energy0.pair_J + energy0.induced_J;
            const double scale = energy0.kinetic_J + std::abs(energy0.pair_J) + std::abs(energy0.induced_J);
            Result result;
            std::vector<std::set<std::size_t>> visited(initial.size());
            double time = 0, suggested = 0.1;
            std::size_t accepted = 0;
            while (time < duration) {
                REQUIRE(++accepted < 10000);
                const double requested = std::min({duration-time, 0.1, suggested});
                const auto step = integrator.step_batch_adaptive(
                    ions, time, requested, {registry}, std::vector<int>(initial.size(), 0),
                    [&](double stage_time) { model->update_fields(ions, stage_time); });
                REQUIRE(step.accepted);
                REQUIRE(step.dt_used > 0);
                REQUIRE(step.dt_used <= requested);
                REQUIRE(time + step.dt_used > time);
                time += step.dt_used;
                suggested = step.dt_next;
                const auto energy = model->evaluate_energy(ions);
                REQUIRE(energy.active_particles == initial.size());
                const double total = energy.kinetic_J + energy.pair_J + energy.induced_J;
                REQUIRE(std::isfinite(total));
                result.drift = std::max(result.drift, std::abs(total-total0)/scale);
                result.positions.clear();
                result.velocities.clear();
                for (std::size_t i = 0; i < initial.size(); ++i) {
                    result.positions.push_back({ions.pos_x_data()[i], ions.pos_y_data()[i], ions.pos_z_data()[i]});
                    result.velocities.push_back({ions.vel_x_data()[i], ions.vel_y_data()[i], ions.vel_z_data()[i]});
                }
                std::vector<fem_tet::TetPointCharge> sources;
                for (std::size_t i = 0; i < initial.size(); ++i)
                    sources.push_back({result.positions[i], initial[i].ion_charge_C});
                const auto samples = response.sample_response(sources, result.positions);
                for (std::size_t i = 0; i < initial.size(); ++i) {
                    REQUIRE(samples[i].valid);
                    visited[i].insert(samples[i].tetrahedron_index);
                }
            }
            for (const auto& elements : visited)
                CHECK(elements.size() >= 2);
            CHECK(time == Catch::Approx(duration).epsilon(1e-12));
            std::cout << "cloud_convergence mixed=" << mixed << " tolerance=" << tolerance
                      << " accepted=" << accepted << " drift=" << result.drift << '\n';
            return result;
        };
        const auto loose = run(1e-6);
        const auto tight = run(1e-11);
        const auto reference = run(1e-12);
        const auto reference_check = run(1e-13);
        auto error = [&](const Result& value) {
            double maximum = 0;
            for (std::size_t i = 0; i < initial.size(); ++i)
                maximum = std::max(maximum, norm(value.positions[i]-reference.positions[i]) +
                    duration*norm(value.velocities[i]-reference.velocities[i]));
            return maximum;
        };
        std::cout << "cloud_convergence mixed=" << mixed << " errors=" << error(loose)
                  << ',' << error(tight) << " reference_check=" << error(reference_check) << '\n';
        CHECK(tight.drift < loose.drift);
        CHECK(tight.drift < 1e-7);
        CHECK(error(tight) < error(loose));
        CHECK(error(tight) < 1e-6);
        CHECK(error(reference_check) < 1e-8);
    }
}

TEST_CASE("FEM multi-ion energy snapshots use accepted state and signed pair energy",
          "[fieldsolver][spacecharge][physics-reference][energy-output]") {
    Fixture fixture;
    const auto problem = fixture.box({0, 0.5, 1}, {0, 0.5, 1});
    fem_tet::FemTetReactionSolver response(problem);
    for (double sign : {1.0, -1.0}) {
        auto a = ion({0.31, 0.27, 0.21});
        auto b = ion({0.68, 0.62, 0.57}, sign * ELEM_CHARGE_C);
        a.mass_kg = b.mass_kg = 10 * AMU_TO_KG;
        a.vel = {0.01, 0.02, -0.01};
        b.vel = {-0.01, 0.01, 0.02};
        auto excluded = ion({2, 2, 2});
        excluded.active = false;
        auto unborn = excluded;
        unborn.active = true;
        unborn.born = false;
        auto ensemble = IonEnsemble::from_legacy({a, b, excluded, unborn});
        SpaceChargeFemReactionModel diagnostic(problem);
        diagnostic.update_fields(ensemble, 0);
        const auto cached = diagnostic.sample_electric_field(0);
        // Deliberately differ from the last force refresh; no stale stage energy.
        ensemble.pos_x_data()[0] += 0.001;
        auto moved = a.pos;
        moved.x += 0.001;
        const auto energy = diagnostic.evaluate_energy(ensemble);
        const auto phi = response.sample_response({{moved, a.ion_charge_C}, {b.pos, b.ion_charge_C}}, {moved, b.pos});
        CHECK(energy.active_particles == 2);
        CHECK(energy.pair_J == Catch::Approx(COULOMB_CONST*a.ion_charge_C*b.ion_charge_C/norm(moved-b.pos)).epsilon(1e-12));
        CHECK(energy.induced_J == Catch::Approx(0.5*(a.ion_charge_C*phi[0].potential_V + b.ion_charge_C*phi[1].potential_V)).epsilon(1e-12));
        CHECK(energy.kinetic_J == Catch::Approx(0.5*a.mass_kg*norm(a.vel)*norm(a.vel) +
                                               0.5*b.mass_kg*norm(b.vel)*norm(b.vel)).epsilon(1e-12));
        CHECK(norm(diagnostic.sample_electric_field(0)-cached) == 0);
        CHECK(diagnostic.updates() == 1);
        ensemble.active_data()[0] = ensemble.active_data()[1] = 0;
        const auto empty = diagnostic.evaluate_energy(ensemble);
        CHECK(empty.active_particles == 0);
        CHECK(empty.kinetic_J == 0);
        CHECK(empty.pair_J == 0);
        CHECK(empty.induced_J == 0);
        ensemble.active_data()[0] = ensemble.active_data()[1] = 1;
        ensemble.pos_x_data()[0] = b.pos.x;
        ensemble.pos_y_data()[0] = b.pos.y;
        ensemble.pos_z_data()[0] = b.pos.z;
        CHECK_THROWS(diagnostic.evaluate_energy(ensemble));
        ensemble.mass_data()[0] = -1;
        CHECK_THROWS(diagnostic.evaluate_energy(ensemble));

        std::vector<double> errors;
        for (int steps : {2, 4, 8}) {
            auto ions = IonEnsemble::from_legacy({a, b});
            auto model = std::make_shared<SpaceChargeFemReactionModel>(problem);
            ICARION::config::DomainConfig domain;
            domain.geometry.radius_m = 2;
            domain.geometry.length_m = 1;
            domain.finalize();
            auto registry = std::make_shared<ICARION::physics::ForceRegistry>(domain);
            registry->set_space_charge_model(model);
            ICARION::integrator::RK4Strategy rk4;
            const auto initial = model->evaluate_energy(ions);
            const double total = initial.kinetic_J + initial.pair_J + initial.induced_J;
            const double scale = initial.kinetic_J + std::abs(initial.pair_J) + std::abs(initial.induced_J);
            double drift = 0;
            for (int step = 0; step < steps; ++step) {
                REQUIRE(rk4.step_batch_with_stage_refresh(ions, step*0.4/steps, 0.4/steps, {registry}, {0, 0},
                    [&](double time) { model->update_fields(ions, time); }));
                const auto current = model->evaluate_energy(ions);
                REQUIRE(current.active_particles == 2);
                drift = std::max(drift, std::abs(current.kinetic_J+current.pair_J+current.induced_J-total)/scale);
            }
            errors.push_back(drift);
            std::cout << "multi_ion_energy sign=" << sign << " steps=" << steps << " drift=" << drift << '\n';
        }
        CHECK(errors[1] < errors[0]/8);
        CHECK(errors[2] < errors[1]/8);
        CHECK(errors[2] < 1e-7);
    }
}
