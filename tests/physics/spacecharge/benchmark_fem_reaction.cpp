// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
#include "core/io/hdf5Writer.h"
#include "core/physics/spacecharge/SpaceChargeFemReactionModel.h"
#include "core/physics/spacecharge/SpaceChargeModelFactory.h"
#include "core/utils/hash.h"
#include "fieldsolver/config/FieldSolverConfigLoader.h"
#include "utils/constants.h"

#include <chrono>
#include <filesystem>
#include <iostream>
#include <json/json.h>
#include <random>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif

// Deliberately not a CTest timing gate: wall time depends on hardware/load.
// This fixture uses a deterministic moving cloud in the interior of a unit cube.
int main(int argc, char** argv) {
    try {
        if (argc != 5 && argc != 6)
            throw std::invalid_argument("Usage: benchmark_fem_reaction unit_cube_fieldsolver.json "
                                        "NEW_output.h5 ions repeats [--energy]");
        const bool energy_enabled = argc == 6;
        if (energy_enabled && std::string(argv[5]) != "--energy")
            throw std::invalid_argument("Unknown benchmark option");
        const auto positive_integer = [](const char* value, std::size_t limit) {
            std::size_t end = 0;
            const std::string token(value);
            if (token.empty() || token.front() == '-')
                throw std::invalid_argument("Invalid count");
            const auto result = std::stoull(token, &end);
            if (end != token.size() || result < 1 || result > limit)
                throw std::invalid_argument("Count out of benchmark bounds");
            return static_cast<std::size_t>(result);
        };
        const auto count = positive_integer(argv[3], 100000);
        const auto repeats = positive_integer(argv[4], 20);
        const std::filesystem::path output(argv[2]);
        if (std::filesystem::exists(output))
            throw std::invalid_argument("Output already exists");
        const auto reference = std::filesystem::absolute(argv[1]);
        const auto field_config = ICARION::fieldsolver::FieldSolverConfigLoader::load(reference);
        ICARION::config::FullConfig config;
        config.physics.enable_space_charge = true;
        config.physics.enable_reactions = false;
        config.physics.collision_model = ICARION::config::CollisionModel::NoCollisions;
        config.physics.space_charge_model_type = ICARION::config::SpaceChargeModel::FemReaction;
        config.physics.space_charge_fieldsolver_config = reference.string();
        config.physics.space_charge_relative_tolerance = 1e-8;
        config.simulation.integrator = "RK4";
        config.simulation.dt_s = 1.0;
        config.simulation.total_time_s = static_cast<double>(repeats);
        config.simulation.compute_derived();
        config.output.folder = output.parent_path().string();
        config.output.trajectory_file = output.filename().string();
        config.output.space_charge_energy = energy_enabled;
        ICARION::config::SpeciesProperties species;
        species.id = "benchmark";
        species.mass_amu = 1.0;
        species.charge = 1;
        species.convert_to_SI();
        config.species_db.species[species.id] = species;
        ICARION::config::DomainConfig domain;
        domain.name = "unit_cube_benchmark";
        domain.geometry.radius_m = 2.0;
        domain.geometry.length_m = 1.0;
        for (const auto& field_output : field_config.outputs) {
            if (field_output.kind != ICARION::fieldsolver::PublicOutputKind::CartesianFieldArray)
                continue;
            ICARION::config::FieldsConfig::FieldArrayTerm term;
            term.file = field_output.path;
            domain.fields.field_array_terms.push_back(term);
            break;
        }
        config.domains.push_back(domain);
        std::mt19937_64 generator(42);
        std::uniform_real_distribution<double> uniform(0.25, 0.75);
        std::vector<ICARION::core::IonState> initial(count);
        for (auto& ion : initial) {
            ion.pos = {uniform(generator), uniform(generator), uniform(generator)};
            ion.vel = {0.0, 0.0, 0.0};
            ion.mass_kg = AMU_TO_KG;
            ion.ion_charge_C = ELEM_CHARGE_C;
            ion.active = true;
            ion.born = true;
            ion.current_domain_index = 0;
            ion.species_id = "benchmark";
        }
        auto ions = ICARION::core::IonEnsemble::from_legacy(initial);
        using Clock = std::chrono::steady_clock;
        auto start = Clock::now();
        const auto model = ICARION::physics::SpaceChargeModelFactory::create(config, domain, count);
        const auto* fem =
            dynamic_cast<const ICARION::physics::SpaceChargeFemReactionModel*>(model.get());
        if (!fem)
            throw std::runtime_error("Expected FEM reaction model");
        const double setup_seconds = std::chrono::duration<double>(Clock::now() - start).count();
        start = Clock::now();
        ICARION::io::HDF5Writer::create_file(
            output.string(), config, ions, "benchmark-see-source-checkout",
            "FEM scaling microbenchmark, not a trajectory simulation");
        const double create_seconds = std::chrono::duration<double>(Clock::now() - start).count();
        Json::StreamWriterBuilder writer;
        writer["indentation"] = "";
        for (std::size_t repeat = 0; repeat < repeats; ++repeat) {
            for (std::size_t i = 0; i < count; ++i) {
                ions.pos_x_data()[i] += 1e-6;
                ions.time_data()[i] = static_cast<double>(repeat);
            }
            model->update_fields(ions, static_cast<double>(repeat));
            const auto timings = fem->last_timings();
            if (!timings.completed)
                throw std::runtime_error("Incomplete benchmark update");
            double checksum = 0.0;
            std::vector<double> field_samples;
            field_samples.reserve(3 * count);
            for (std::size_t i = 0; i < count; ++i) {
                const auto field = model->sample_electric_field(i);
                checksum += field.x + field.y + field.z;
                field_samples.insert(field_samples.end(), {field.x, field.y, field.z});
            }
            std::vector<ICARION::physics::SpaceChargeEnergy> energies;
            double energy_seconds = 0;
            if (energy_enabled) {
                start = Clock::now();
                energies.push_back(model->evaluate_energy(ions));
                energy_seconds = std::chrono::duration<double>(Clock::now() - start).count();
            }
            // Identical flat writer path in both modes: compare the optional
            // energy work, not differences between two writer APIs.
            start = Clock::now();
            std::vector<double> positions, velocities;
            positions.reserve(3*count);
            velocities.reserve(3*count);
            for (std::size_t i = 0; i < count; ++i) {
                positions.insert(positions.end(), {ions.pos_x_data()[i], ions.pos_y_data()[i], ions.pos_z_data()[i]});
                velocities.insert(velocities.end(), {ions.vel_x_data()[i], ions.vel_y_data()[i], ions.vel_z_data()[i]});
            }
            const std::vector<int> domains(count, 0);
            const std::vector<std::uint32_t> species_indices(count, 0);
            const double output_pack_seconds = std::chrono::duration<double>(Clock::now() - start).count();
            start = Clock::now();
            ICARION::io::HDF5Writer::append_trajectory_batch_flat(
                output.string(), {static_cast<double>(repeat)}, count, positions, velocities,
                domains, species_indices, ions.species_pool(), {}, energies);
            const double write_seconds =
                std::chrono::duration<double>(Clock::now() - start).count();
            // Diagnostic samples for numerical comparisons, deliberately outside
            // the timed production trajectory-append call.
            {
                H5::H5File file(output.string(), H5F_ACC_RDWR);
                auto group = repeat == 0 ? file.createGroup("benchmark_field_samples")
                                         : file.openGroup("benchmark_field_samples");
                const hsize_t dims[2] = {count, 3};
                auto data =
                    group.createDataSet("stage_" + std::to_string(repeat),
                                        H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, dims));
                data.write(field_samples.data(), H5::PredType::NATIVE_DOUBLE);
            }
            Json::Value result;
            result["ions"] = Json::UInt64(count);
            result["repeat"] = Json::UInt64(repeat);
            result["seed"] = 42;
            result["algorithm"] = "direct_pairs_and_boundary_sums; cached_reduced_FEM; adjoint_energy_gradient_v1";
            result["energy_enabled"] = energy_enabled;
            result["energy_evaluation_seconds"] = energy_seconds;
            result["output_pack_seconds"] = output_pack_seconds;
            result["relative_tolerance"] = config.physics.space_charge_relative_tolerance;
            result["max_iterations"] = config.physics.space_charge_max_iterations;
            result["setup_seconds"] = setup_seconds;
            result["hdf5_create_seconds"] = create_seconds;
            result["packing_seconds"] = timings.packing_seconds;
            result["pairs_seconds"] = timings.pairs_seconds;
            result["locate_seconds"] = timings.reaction.locate_seconds;
            result["boundary_seconds"] = timings.reaction.boundary_seconds;
            result["solve_seconds"] = timings.reaction.solve_seconds;
            result["sample_seconds"] = timings.reaction.sample_seconds;
            result["update_seconds"] = timings.total_seconds;
            result["hdf5_append_seconds"] = write_seconds;
            result["mesh_nodes"] = Json::UInt64(timings.reaction.mesh_nodes);
            result["mesh_tets"] = Json::UInt64(timings.reaction.mesh_tets);
            result["boundary_nodes"] = Json::UInt64(timings.reaction.boundary_nodes);
            result["free_dofs"] = Json::UInt64(timings.reaction.free_dofs);
            result["field_checksum"] = checksum;
            result["mesh_sha256"] = ICARION::utils::sha256_file(field_config.geometry.mesh_file);
            result["pair_evaluations"] = Json::UInt64(count) * Json::UInt64(count - 1) / 2;
#ifdef _OPENMP
            result["openmp_max_threads"] = omp_get_max_threads();
#else
            result["openmp_max_threads"] = 1;
#endif
            std::cout << Json::writeString(writer, result) << '\n';
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    } catch (const H5::Exception& error) {
        std::cerr << error.getDetailMsg() << '\n';
        return 1;
    }
}
