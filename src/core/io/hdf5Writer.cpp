// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file hdf5Writer.cpp
 * @brief Implementation of modern HDF5 writer using FullConfig
 * 
 * **v1.0.0 Improvements (Nov 2025):**
 * - Consistent metadata hierarchy: All under /metadata/ (no root attributes)
 * - Smart filtering: Only write species/reactions actually used in simulation
 *   - Reduces file size for large databases
 *   - Filters based on ion.species_id references
 *   - Reactions filtered by reactant species presence
 */

#include "hdf5Writer.h"
#include "core/physics/spacecharge/SpaceChargeDefaults.h"
#include "UserAnnotation.h"
#include "core/log/Logger.h"
#include "core/config/conversion/EnumMapper.h"
#include "core/config/types/WaveformConfig.h"
#include "core/utils/hash.h"
#ifndef ICARION_BUILD_CORE_ONLY
#include "fieldsolver/config/FieldSolverConfigLoader.h"
#include "fieldsolver/io/FieldSolverProvenance.h"
#endif
#include "core/physics/collisions/ICollisionHandler.h"
#include <limits>
#include "core/types/IonEnsemble.h"
#include "core/integrator/strategies/RK45Strategy.h"
#include <chrono>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <set>
#include <stdexcept>
#include <cmath>
#include <charconv>
#include <cstdlib>
#include <filesystem>
#include <optional>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef ICARION_USE_GPU
#include <cuda_runtime.h>
#endif

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <sys/utsname.h>
#include <unistd.h>
#endif

namespace ICARION::io {

namespace {
std::string system_hostname() {
#ifdef _WIN32
    char hostname[MAX_COMPUTERNAME_LENGTH + 1] = {};
    DWORD size = sizeof(hostname);
    if (GetComputerNameA(hostname, &size)) {
        return hostname;
    }
    return "unknown";
#else
    char hostname[256] = {};
    if (gethostname(hostname, sizeof(hostname)) == 0) {
        return hostname;
    }
    return "unknown";
#endif
}

std::string system_os_name() {
#ifdef _WIN32
    return "Windows";
#else
    struct utsname sys_info;
    if (uname(&sys_info) == 0) {
        return std::string(sys_info.sysname) + " " + sys_info.release;
    }
    return "unknown";
#endif
}

bool requires_sc_energy(H5::H5File& file) {
    int enabled = 0;
    if (H5Lexists(file.getId(), "/metadata/config/space_charge_energy_enabled", H5P_DEFAULT) > 0)
        file.openDataSet("/metadata/config/space_charge_energy_enabled").read(&enabled, H5::PredType::NATIVE_INT);
    return enabled != 0;
}

std::string system_kernel_name() {
#ifdef _WIN32
    return "Windows";
#else
    struct utsname sys_info;
    if (uname(&sys_info) == 0) {
        return sys_info.version;
    }
    return "unknown";
#endif
}

std::string compiler_version_string() {
#if defined(__GNUC__)
    return __VERSION__;
#elif defined(_MSC_VER)
    return "MSVC " + std::to_string(_MSC_VER);
#else
    return "unknown";
#endif
}
}

// Forward helpers
static void write_string_vector(H5::Group& group, const std::string& name, const std::vector<std::string>& data);
static void write_array_int(H5::Group& group, const std::string& name, const std::vector<int>& data);
static std::vector<std::string> collect_field_array_paths(const std::vector<config::DomainConfig>& domains);
struct EmbeddedInput {
    std::string data;
    std::string status;
};
static EmbeddedInput read_file_if_small(const std::string& path, size_t max_bytes);
static std::optional<size_t> embedding_limit() {
    const char* raw = std::getenv("ICARION_HDF5_MAX_EMBED_BYTES");
    if (!raw) return std::nullopt;
    const std::string value(raw);
    size_t limit = 0;
    const auto result = std::from_chars(value.data(), value.data() + value.size(), limit);
    if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos ||
        result.ec != std::errc{} || result.ptr != value.data() + value.size()) {
        throw std::invalid_argument("ICARION_HDF5_MAX_EMBED_BYTES must be a nonnegative decimal integer representable as size_t");
    }
    return limit;
}
static std::vector<std::string> collect_field_array_paths(const std::vector<config::DomainConfig>& domains);
static std::vector<std::string> collect_field_array_paths(const std::vector<config::DomainConfig>& domains);

// ====================================================================
// Public API
// ====================================================================

void HDF5Writer::create_file(
    const std::string& filename,
    const config::FullConfig& config,
    const core::IonEnsemble& ions,
    const std::string& git_hash,
    const std::string& build_info,
    const physics::CollisionProvenance* collision_provenance
) {
#ifdef ICARION_BUILD_CORE_ONLY
    // Reject unsupported coupling before creating or truncating output, even
    // when the caller constructed FullConfig without going through the factory.
    if (config.physics.enable_space_charge &&
        config.physics.space_charge_model_type == config::SpaceChargeModel::FemReaction)
        throw std::runtime_error("fem_reaction requires a full build; unavailable in core-only");
#endif
    log::Logger::hdf5()->info("Creating HDF5 file: {}", filename);
    // Reject invalid settings before creating/truncating output.
    (void)embedding_limit();
    
    try {
        H5::H5File file(filename, H5F_ACC_TRUNC);
        
        write_config_metadata(file, config);
        write_reproducibility_metadata(
            file, config, git_hash, build_info, collision_provenance);
        write_system_metadata(file);
        if (config.user_annotation.present) {
            auto metadata = file.openGroup("/metadata");
            write_annotation_hdf5(metadata, config.user_annotation);
        }
        
        write_species_metadata(file, config.species_db, ions);
        
        if (config.physics.enable_reactions && !config.reaction_db.reactions.empty()) {
            write_reactions_metadata(file, config.reaction_db, ions, config.species_db);
        }
        
        write_domains(file, config.domains);
        
        write_ion_metadata(file, ions);
        
        file.createGroup("/trajectory");
        
        file.close();
        log::Logger::hdf5()->info("HDF5 file created successfully");
        
    } catch (const H5::Exception& e) {
        log::Logger::hdf5()->error("Failed to create HDF5 file: {}", e.getCDetailMsg());
        throw;
    }
}

void HDF5Writer::append_trajectory(
    const std::string& filename,
    double time,
    const core::IonEnsemble& ions
) {
    if (ions.empty()) {
        log::Logger::hdf5()->warn("Skipping trajectory append - no ions");
        return;
    }

    const size_t n_ions = ions.size();
    std::vector<double> positions;
    std::vector<double> velocities;
    std::vector<int> domain_indices;
    std::vector<const char*> species_ids;

    positions.reserve(n_ions * 3);
    velocities.reserve(n_ions * 3);
    domain_indices.reserve(n_ions);
    species_ids.reserve(n_ions);

    const auto* pos_x = ions.pos_x_data();
    const auto* pos_y = ions.pos_y_data();
    const auto* pos_z = ions.pos_z_data();
    const auto* vel_x = ions.vel_x_data();
    const auto* vel_y = ions.vel_y_data();
    const auto* vel_z = ions.vel_z_data();

    for (size_t i = 0; i < n_ions; ++i) {
        positions.push_back(pos_x[i]);
        positions.push_back(pos_y[i]);
        positions.push_back(pos_z[i]);

        velocities.push_back(vel_x[i]);
        velocities.push_back(vel_y[i]);
        velocities.push_back(vel_z[i]);

        domain_indices.push_back(ions.domain_index(i));
        species_ids.push_back(ions.species_id(i).c_str());
    }

    // Reuse AoS append implementation with flattened buffers
    try {
        H5::H5File file(filename, H5F_ACC_RDWR);
        if (requires_sc_energy(file))
            throw std::invalid_argument("SC energy output requires the energy-aware flat batch writer");
        H5::Group traj_group = file.openGroup("/trajectory");

        auto append_1d = [&](const std::string& name, const void* data, H5::PredType type, size_t count) {
            H5::DataSet dataset;
            if (traj_group.nameExists(name)) {
                H5::DataSet ds = traj_group.openDataSet(name);
                H5::DataSpace filespace = ds.getSpace();
                hsize_t old_dim = filespace.getSimpleExtentNpoints();
                hsize_t new_dim = old_dim + count;
                ds.extend(&new_dim);

                filespace = ds.getSpace();
                hsize_t start[1] = {old_dim};
                hsize_t write_count[1] = {count};
                H5::DataSpace memspace(1, write_count);
                filespace.selectHyperslab(H5S_SELECT_SET, write_count, start);
                ds.write(data, type, memspace, filespace);
            } else {
                hsize_t dims[1] = {count};
                hsize_t max_dims[1] = {H5S_UNLIMITED};
                H5::DataSpace space(1, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[1] = {std::min(count, size_t(1000))};
                plist.setChunk(1, chunk);
                plist.setDeflate(6);
                H5::DataSet ds = traj_group.createDataSet(name, type, space, plist);
                ds.write(data, type);
            }
        };

        auto append_2d = [&](const std::string& name, const void* data, H5::PredType type, 
                             size_t dim0, size_t dim1) {
            H5::DataSet dataset;
            if (traj_group.nameExists(name)) {
                dataset = traj_group.openDataSet(name);
                H5::DataSpace filespace = dataset.getSpace();
                hsize_t old_dims[2];
                filespace.getSimpleExtentDims(old_dims);

                hsize_t new_dims[2] = {old_dims[0] + dim0, old_dims[1]};
                dataset.extend(new_dims);

                filespace = dataset.getSpace();
                hsize_t start[2] = {old_dims[0], 0};
                hsize_t count[2] = {dim0, dim1};
                H5::DataSpace memspace(2, count);
                filespace.selectHyperslab(H5S_SELECT_SET, count, start);
                dataset.write(data, type, memspace, filespace);

            } else {
                hsize_t dims[2] = {dim0, dim1};
                hsize_t max_dims[2] = {H5S_UNLIMITED, dim1};
                H5::DataSpace space(2, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[2] = {std::min(dim0, size_t(100)), dim1};
                plist.setChunk(2, chunk);
                plist.setDeflate(6);
                dataset = traj_group.createDataSet(name, type, space, plist);
                dataset.write(data, type);
            }
        };

        auto append_3d = [&](const std::string& name, const std::vector<double>& data, 
                             size_t dim0, size_t dim1, size_t dim2) {
            H5::DataSet dataset;
            if (traj_group.nameExists(name)) {
                dataset = traj_group.openDataSet(name);
                H5::DataSpace filespace = dataset.getSpace();
                hsize_t old_dims[3];
                filespace.getSimpleExtentDims(old_dims);

                hsize_t new_dims[3] = {old_dims[0] + dim0, old_dims[1], old_dims[2]};
                dataset.extend(new_dims);

                filespace = dataset.getSpace();
                hsize_t start[3] = {old_dims[0], 0, 0};
                hsize_t count[3] = {dim0, dim1, dim2};
                H5::DataSpace memspace(3, count);
                filespace.selectHyperslab(H5S_SELECT_SET, count, start);
                dataset.write(data.data(), H5::PredType::NATIVE_DOUBLE, memspace, filespace);

            } else {
                hsize_t dims[3] = {dim0, dim1, dim2};
                hsize_t max_dims[3] = {H5S_UNLIMITED, dim1, dim2};
                H5::DataSpace space(3, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[3] = {std::min(dim0, size_t(100)), dim1, dim2};
                plist.setChunk(3, chunk);
                plist.setDeflate(6);
                dataset = traj_group.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space, plist);
                dataset.write(data.data(), H5::PredType::NATIVE_DOUBLE);
            }
        };

        append_1d("time", &time, H5::PredType::NATIVE_DOUBLE, 1);
        append_3d("positions", positions, 1, n_ions, 3);
        append_3d("velocities", velocities, 1, n_ions, 3);
        append_2d("domain_indices", domain_indices.data(), H5::PredType::NATIVE_INT, 1, n_ions);

        H5::StrType str_type(H5::PredType::C_S1, H5T_VARIABLE);
        H5::DataSet dataset_species;
        if (traj_group.nameExists("species_ids")) {
            dataset_species = traj_group.openDataSet("species_ids");
            H5::DataSpace filespace = dataset_species.getSpace();
            hsize_t old_dims[2];
            filespace.getSimpleExtentDims(old_dims);

            hsize_t new_dims[2] = {old_dims[0] + 1, old_dims[1]};
            dataset_species.extend(new_dims);

            filespace = dataset_species.getSpace();
            hsize_t start[2] = {old_dims[0], 0};
            hsize_t count[2] = {1, n_ions};
            H5::DataSpace memspace(2, count);
            filespace.selectHyperslab(H5S_SELECT_SET, count, start);
            dataset_species.write(species_ids.data(), str_type, memspace, filespace);
        } else {
            hsize_t dims[2] = {1, n_ions};
            hsize_t max_dims[2] = {H5S_UNLIMITED, n_ions};
            H5::DataSpace space(2, dims, max_dims);
            H5::DSetCreatPropList plist;
            hsize_t chunk[2] = {1, n_ions};
            plist.setChunk(2, chunk);
            plist.setDeflate(6);
            dataset_species = traj_group.createDataSet("species_ids", str_type, space, plist);
            dataset_species.write(species_ids.data(), str_type);
        }

        H5Fflush(file.getId(), H5F_SCOPE_GLOBAL);
        file.close();
    } catch (const H5::Exception& e) {
        log::Logger::hdf5()->error("Failed to append trajectory (SoA): {}", e.getCDetailMsg());
        throw;
    }
}

void HDF5Writer::append_trajectory_batch(
    const std::string& filename,
    const std::vector<double>& times,
    const std::vector<core::IonEnsemble>& trajectories
) {
    if (times.empty() || trajectories.empty()) {
        log::Logger::hdf5()->warn("Skipping trajectory batch append - no data");
        return;
    }
    if (times.size() != trajectories.size()) {
        throw std::invalid_argument("HDF5Writer::append_trajectory_batch (SoA): times and trajectories size mismatch");
    }
    const size_t n_timesteps = times.size();
    const size_t n_ions = trajectories[0].size();
    for (size_t t = 0; t < n_timesteps; ++t) {
        if (trajectories[t].size() != n_ions) {
            throw std::invalid_argument("HDF5Writer::append_trajectory_batch (SoA): inconsistent ion count across timesteps");
        }
    }

    try {
        H5::H5File file(filename, H5F_ACC_RDWR);
        H5::Group traj_group = file.openGroup("/trajectory");

        if (requires_sc_energy(file))
            throw std::invalid_argument("SC energy output requires the energy-aware flat batch writer");
        std::vector<double> all_times;
        std::vector<double> all_positions, all_velocities;
        std::vector<int> all_domain_indices;
        std::vector<const char*> all_species_ids;

        all_times.reserve(n_timesteps);
        all_positions.reserve(n_timesteps * n_ions * 3);
        all_velocities.reserve(n_timesteps * n_ions * 3);
        all_domain_indices.reserve(n_timesteps * n_ions);
        all_species_ids.reserve(n_timesteps * n_ions);

        for (size_t t = 0; t < n_timesteps; ++t) {
            all_times.push_back(times[t]);
            const auto& ens = trajectories[t];

            const auto* pos_x = ens.pos_x_data();
            const auto* pos_y = ens.pos_y_data();
            const auto* pos_z = ens.pos_z_data();
            const auto* vel_x = ens.vel_x_data();
            const auto* vel_y = ens.vel_y_data();
            const auto* vel_z = ens.vel_z_data();

            for (size_t i = 0; i < n_ions; ++i) {
                all_positions.push_back(pos_x[i]);
                all_positions.push_back(pos_y[i]);
                all_positions.push_back(pos_z[i]);

                all_velocities.push_back(vel_x[i]);
                all_velocities.push_back(vel_y[i]);
                all_velocities.push_back(vel_z[i]);

                all_domain_indices.push_back(ens.domain_index(i));
                all_species_ids.push_back(ens.species_id(i).c_str());
            }
        }

        auto append_1d_batch = [&](const std::string& name, const void* data, H5::PredType type, size_t count) {
            H5::DataSet dataset;
            if (traj_group.nameExists(name)) {
                dataset = traj_group.openDataSet(name);
                H5::DataSpace filespace = dataset.getSpace();
                hsize_t old_dim = filespace.getSimpleExtentNpoints();
                hsize_t new_dim = old_dim + count;
                dataset.extend(&new_dim);

                filespace = dataset.getSpace();
                hsize_t start[1] = {old_dim};
                hsize_t write_count[1] = {count};
                H5::DataSpace memspace(1, write_count);
                filespace.selectHyperslab(H5S_SELECT_SET, write_count, start);
                dataset.write(data, type, memspace, filespace);
            } else {
                hsize_t dims[1] = {count};
                hsize_t max_dims[1] = {H5S_UNLIMITED};
                H5::DataSpace space(1, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[1] = {std::min(count, size_t(1000))};
                plist.setChunk(1, chunk);
                plist.setDeflate(6);
                dataset = traj_group.createDataSet(name, type, space, plist);
                dataset.write(data, type);
            }
        };

        auto append_2d_batch = [&](const std::string& name, const void* data, H5::PredType type, 
                                    size_t dim0, size_t dim1) {
            H5::DataSet dataset;
            if (traj_group.nameExists(name)) {
                dataset = traj_group.openDataSet(name);
                H5::DataSpace filespace = dataset.getSpace();
                hsize_t old_dims[2];
                filespace.getSimpleExtentDims(old_dims);

                hsize_t new_dims[2] = {old_dims[0] + dim0, old_dims[1]};
                dataset.extend(new_dims);

                filespace = dataset.getSpace();
                hsize_t start[2] = {old_dims[0], 0};
                hsize_t count[2] = {dim0, dim1};
                H5::DataSpace memspace(2, count);
                filespace.selectHyperslab(H5S_SELECT_SET, count, start);
                dataset.write(data, type, memspace, filespace);
            } else {
                hsize_t dims[2] = {dim0, dim1};
                hsize_t max_dims[2] = {H5S_UNLIMITED, dim1};
                H5::DataSpace space(2, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[2] = {std::min(dim0, size_t(100)), dim1};
                plist.setChunk(2, chunk);
                plist.setDeflate(6);
                dataset = traj_group.createDataSet(name, type, space, plist);
                dataset.write(data, type);
            }
        };

        auto append_3d_batch = [&](const std::string& name, const std::vector<double>& data, 
                                    size_t dim0, size_t dim1, size_t dim2) {
            H5::DataSet dataset;
            if (traj_group.nameExists(name)) {
                dataset = traj_group.openDataSet(name);
                H5::DataSpace filespace = dataset.getSpace();
                hsize_t old_dims[3];
                filespace.getSimpleExtentDims(old_dims);

                hsize_t new_dims[3] = {old_dims[0] + dim0, old_dims[1], old_dims[2]};
                dataset.extend(new_dims);

                filespace = dataset.getSpace();
                hsize_t start[3] = {old_dims[0], 0, 0};
                hsize_t count[3] = {dim0, dim1, dim2};
                H5::DataSpace memspace(3, count);
                filespace.selectHyperslab(H5S_SELECT_SET, count, start);
                dataset.write(data.data(), H5::PredType::NATIVE_DOUBLE, memspace, filespace);
            } else {
                hsize_t dims[3] = {dim0, dim1, dim2};
                hsize_t max_dims[3] = {H5S_UNLIMITED, dim1, dim2};
                H5::DataSpace space(3, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[3] = {std::min(dim0, size_t(100)), dim1, dim2};
                plist.setChunk(3, chunk);
                plist.setDeflate(6);
                dataset = traj_group.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space, plist);
                dataset.write(data.data(), H5::PredType::NATIVE_DOUBLE);
            }
        };

        append_1d_batch("time", all_times.data(), H5::PredType::NATIVE_DOUBLE, n_timesteps);
        append_3d_batch("positions", all_positions, n_timesteps, n_ions, 3);
        append_3d_batch("velocities", all_velocities, n_timesteps, n_ions, 3);
        append_2d_batch("domain_indices", all_domain_indices.data(), H5::PredType::NATIVE_INT, n_timesteps, n_ions);

        H5::StrType str_type(H5::PredType::C_S1, H5T_VARIABLE);
        H5::DataSet dataset_species;
        if (traj_group.nameExists("species_ids")) {
            dataset_species = traj_group.openDataSet("species_ids");
            H5::DataSpace filespace = dataset_species.getSpace();
            hsize_t old_dims[2];
            filespace.getSimpleExtentDims(old_dims);

            hsize_t new_dims[2] = {old_dims[0] + n_timesteps, old_dims[1]};
            dataset_species.extend(new_dims);

            filespace = dataset_species.getSpace();
            hsize_t start[2] = {old_dims[0], 0};
            hsize_t count[2] = {n_timesteps, n_ions};
            H5::DataSpace memspace(2, count);
            filespace.selectHyperslab(H5S_SELECT_SET, count, start);
            dataset_species.write(all_species_ids.data(), str_type, memspace, filespace);
        } else {
            hsize_t dims[2] = {n_timesteps, n_ions};
            hsize_t max_dims[2] = {H5S_UNLIMITED, n_ions};
            H5::DataSpace space(2, dims, max_dims);
            H5::DSetCreatPropList plist;
            hsize_t chunk[2] = {100, n_ions};
            plist.setChunk(2, chunk);
            plist.setDeflate(6);
            dataset_species = traj_group.createDataSet("species_ids", str_type, space, plist);
            dataset_species.write(all_species_ids.data(), str_type);
        }

        H5Fflush(file.getId(), H5F_SCOPE_GLOBAL);
        file.close();
    } catch (const H5::Exception& e) {
        log::Logger::hdf5()->error("Failed to append trajectory batch (SoA): {}", e.getCDetailMsg());
        throw;
    }
}

void HDF5Writer::append_trajectory_batch_flat(
    const std::string& filename,
    const std::vector<double>& times,
    size_t n_ions,
    const std::vector<double>& positions,
    const std::vector<double>& velocities,
    const std::vector<int>& domain_indices,
    const std::vector<uint32_t>& species_indices,
    const std::vector<std::string>* species_pool,
    const std::vector<double>& per_ion_times,
    const std::vector<physics::SpaceChargeEnergy>& energies
) {
    if (times.empty()) {
        log::Logger::hdf5()->warn("Skipping trajectory batch append - no data");
        return;
    }
    const size_t n_steps = times.size();
    const size_t expected_vec = n_steps * n_ions;
    const size_t expected_vec3 = expected_vec * 3;
    if (positions.size() != expected_vec3 ||
        velocities.size() != expected_vec3 ||
        domain_indices.size() != expected_vec ||
        species_indices.size() != expected_vec) {
        throw std::invalid_argument("HDF5Writer::append_trajectory_batch_flat: buffer size mismatch");
    }
    if (!per_ion_times.empty() && per_ion_times.size() != expected_vec) {
        throw std::invalid_argument("HDF5Writer::append_trajectory_batch_flat: per_ion_times size mismatch");
    }
    if (!energies.empty() && energies.size() != n_steps)
        throw std::invalid_argument("SC energy/trajectory batch size mismatch");
    for (const auto& energy : energies)
        if (!std::isfinite(energy.kinetic_J) || !std::isfinite(energy.pair_J) ||
            !std::isfinite(energy.induced_J) ||
            !std::isfinite(energy.kinetic_J + energy.pair_J + energy.induced_J) ||
            energy.active_particles > n_ions)
            throw std::invalid_argument("Invalid SC energy snapshot");

    try {
        H5::H5File file(filename, H5F_ACC_RDWR);
        H5::Group traj_group = file.openGroup("/trajectory");

        auto append_1d_batch = [&](const std::string& name, const void* data, H5::PredType type, size_t count) {
            H5::DataSet dataset;
            if (traj_group.nameExists(name)) {
                dataset = traj_group.openDataSet(name);
                H5::DataSpace filespace = dataset.getSpace();
                hsize_t old_dim = filespace.getSimpleExtentNpoints();
                hsize_t new_dim = old_dim + count;
                dataset.extend(&new_dim);

                filespace = dataset.getSpace();
                hsize_t start[1] = {old_dim};
                hsize_t write_count[1] = {count};
                H5::DataSpace memspace(1, write_count);
                filespace.selectHyperslab(H5S_SELECT_SET, write_count, start);
                dataset.write(data, type, memspace, filespace);
            } else {
                hsize_t dims[1] = {count};
                hsize_t max_dims[1] = {H5S_UNLIMITED};
                H5::DataSpace space(1, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[1] = {std::min(count, size_t(1000))};
                plist.setChunk(1, chunk);
                plist.setDeflate(2);
                dataset = traj_group.createDataSet(name, type, space, plist);
                dataset.write(data, type);
            }
        };

        auto append_3d_batch = [&](const std::string& name, const std::vector<double>& data,
                                   size_t dim0, size_t dim1, size_t dim2) {
            H5::DataSet dataset;
            if (traj_group.nameExists(name)) {
                dataset = traj_group.openDataSet(name);
                H5::DataSpace filespace = dataset.getSpace();
                hsize_t old_dims[3];
                filespace.getSimpleExtentDims(old_dims);

                hsize_t new_dims[3] = {old_dims[0] + dim0, old_dims[1], old_dims[2]};
                dataset.extend(new_dims);

                filespace = dataset.getSpace();
                hsize_t start[3] = {old_dims[0], 0, 0};
                hsize_t count[3] = {dim0, dim1, dim2};
                H5::DataSpace memspace(3, count);
                filespace.selectHyperslab(H5S_SELECT_SET, count, start);
                dataset.write(data.data(), H5::PredType::NATIVE_DOUBLE, memspace, filespace);
            } else {
                hsize_t dims[3] = {dim0, dim1, dim2};
                hsize_t max_dims[3] = {H5S_UNLIMITED, dim1, dim2};
                H5::DataSpace space(3, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[3] = {std::min(dim0, size_t(100)), dim1, dim2};
                plist.setChunk(3, chunk);
                plist.setDeflate(2);
                dataset = traj_group.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space, plist);
                dataset.write(data.data(), H5::PredType::NATIVE_DOUBLE);
            }
        };

        auto append_2d_batch_int = [&](const std::string& name, const void* data, H5::PredType type,
                                       size_t dim0, size_t dim1) {
            H5::DataSet dataset;
            if (traj_group.nameExists(name)) {
                dataset = traj_group.openDataSet(name);
                H5::DataSpace filespace = dataset.getSpace();
                hsize_t old_dims[2];
                filespace.getSimpleExtentDims(old_dims);

                hsize_t new_dims[2] = {old_dims[0] + dim0, old_dims[1]};
                dataset.extend(new_dims);

                filespace = dataset.getSpace();
                hsize_t start[2] = {old_dims[0], 0};
                hsize_t count[2] = {dim0, dim1};
                H5::DataSpace memspace(2, count);
                filespace.selectHyperslab(H5S_SELECT_SET, count, start);
                dataset.write(data, type, memspace, filespace);
            } else {
                hsize_t dims[2] = {dim0, dim1};
                hsize_t max_dims[2] = {H5S_UNLIMITED, dim1};
                H5::DataSpace space(2, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[2] = {std::min(dim0, size_t(100)), dim1};
                plist.setChunk(2, chunk);
                plist.setDeflate(2);
                dataset = traj_group.createDataSet(name, type, space, plist);
                dataset.write(data, type);
            }
        };

        if (requires_sc_energy(file) != !energies.empty())
            throw std::invalid_argument("SC energy output disagrees with file configuration");
        if (!energies.empty()) {
            const auto old_count = traj_group.nameExists("time")
                ? traj_group.openDataSet("time").getSpace().getSimpleExtentNpoints() : 0;
            for (const auto* name : {"sc_energy_kinetic_J", "sc_energy_pair_J", "sc_energy_induced_J",
                                     "kinetic_plus_sc_energy_J", "sc_energy_active_particles"}) {
                if ((traj_group.nameExists(name) && traj_group.openDataSet(name).getSpace().getSimpleExtentNpoints() != old_count) ||
                    (!traj_group.nameExists(name) && old_count != 0))
                    throw std::runtime_error("Misaligned SC energy dataset");
            }
            std::vector<double> kinetic, pairs, induced, subtotal;
            std::vector<std::uint64_t> active;
            for (const auto& energy : energies) {
                kinetic.push_back(energy.kinetic_J);
                pairs.push_back(energy.pair_J);
                induced.push_back(energy.induced_J);
                subtotal.push_back(energy.kinetic_J + energy.pair_J + energy.induced_J);
                active.push_back(energy.active_particles);
            }
            append_1d_batch("sc_energy_kinetic_J", kinetic.data(), H5::PredType::NATIVE_DOUBLE, n_steps);
            append_1d_batch("sc_energy_pair_J", pairs.data(), H5::PredType::NATIVE_DOUBLE, n_steps);
            append_1d_batch("sc_energy_induced_J", induced.data(), H5::PredType::NATIVE_DOUBLE, n_steps);
            append_1d_batch("kinetic_plus_sc_energy_J", subtotal.data(), H5::PredType::NATIVE_DOUBLE, n_steps);
            append_1d_batch("sc_energy_active_particles", active.data(), H5::PredType::NATIVE_UINT64, n_steps);
        }
        append_1d_batch("time", times.data(), H5::PredType::NATIVE_DOUBLE, n_steps);
        append_3d_batch("positions", positions, n_steps, n_ions, 3);
        append_3d_batch("velocities", velocities, n_steps, n_ions, 3);
        append_2d_batch_int("domain_indices", domain_indices.data(), H5::PredType::NATIVE_INT, n_steps, n_ions);
        append_2d_batch_int("species_id_indices", species_indices.data(), H5::PredType::NATIVE_UINT32, n_steps, n_ions);
        if (!per_ion_times.empty()) {
            append_2d_batch_int("time_per_ion", per_ion_times.data(), H5::PredType::NATIVE_DOUBLE, n_steps, n_ions);
        }

        if (species_pool && !species_pool->empty()) {
            if (traj_group.nameExists("species_pool"))
                H5Ldelete(traj_group.getId(), "species_pool", H5P_DEFAULT);
            write_string_vector(traj_group, "species_pool", *species_pool);
        }

        // Compatibility: also write species_ids (varlen strings) if pool available
        if (species_pool && !species_pool->empty()) {
            std::vector<const char*> species_ids;
            species_ids.reserve(expected_vec);
            for (size_t idx : species_indices) {
                if (idx < species_pool->size()) {
                    species_ids.push_back(species_pool->at(idx).c_str());
                } else {
                    species_ids.push_back("");
                }
            }

            H5::StrType str_type(H5::PredType::C_S1, H5T_VARIABLE);
            H5::DataSet dataset_species;
            if (traj_group.nameExists("species_ids")) {
                dataset_species = traj_group.openDataSet("species_ids");
                H5::DataSpace filespace = dataset_species.getSpace();
                hsize_t old_dims[2];
                filespace.getSimpleExtentDims(old_dims);

                hsize_t new_dims[2] = {old_dims[0] + n_steps, old_dims[1]};
                dataset_species.extend(new_dims);

                filespace = dataset_species.getSpace();
                hsize_t start[2] = {old_dims[0], 0};
                hsize_t count[2] = {n_steps, n_ions};
                H5::DataSpace memspace(2, count);
                filespace.selectHyperslab(H5S_SELECT_SET, count, start);
                dataset_species.write(species_ids.data(), str_type, memspace, filespace);
            } else {
                hsize_t dims[2] = {n_steps, n_ions};
                hsize_t max_dims[2] = {H5S_UNLIMITED, n_ions};
                H5::DataSpace space(2, dims, max_dims);
                H5::DSetCreatPropList plist;
                hsize_t chunk[2] = {std::min(n_steps, size_t(100)), n_ions};
                plist.setChunk(2, chunk);
                plist.setDeflate(2);
                dataset_species = traj_group.createDataSet("species_ids", str_type, space, plist);
                dataset_species.write(species_ids.data(), str_type);
            }
        }

        H5Fflush(file.getId(), H5F_SCOPE_GLOBAL);
        file.close();
    } catch (const H5::Exception& e) {
        log::Logger::hdf5()->error("Failed to append trajectory batch (flat SoA): {}", e.getCDetailMsg());
        throw;
    }
}

void HDF5Writer::update_death_times(
    const std::string& filename,
    const core::IonEnsemble& final_ensemble
) {
    std::vector<double> death_times;
    std::vector<std::uint8_t> boundary_status;
    death_times.reserve(final_ensemble.size());
    boundary_status.reserve(final_ensemble.size());
    const auto* death_ptr = final_ensemble.death_time_data();
    const auto* boundary_ptr = final_ensemble.field_boundary_status_data();
    for (size_t i = 0; i < final_ensemble.size(); ++i) {
        death_times.push_back(death_ptr ? death_ptr[i] : -1.0);
        boundary_status.push_back(boundary_ptr ? boundary_ptr[i] : 0);
    }
    try {
        H5::H5File file(filename, H5F_ACC_RDWR);
        H5::Group ion_group = file.openGroup("/ions");
        hsize_t dims[1] = {death_times.size()};
        H5::DataSpace space(1, dims);
        H5::DataSet dataset = ion_group.openDataSet("death_time_s");
        dataset.write(death_times.data(), H5::PredType::NATIVE_DOUBLE);
        H5::DataSet boundary_dataset = ion_group.openDataSet("field_boundary_status");
        boundary_dataset.write(boundary_status.data(), H5::PredType::NATIVE_UCHAR);
        file.close();
        log::Logger::hdf5()->debug("Updated death_time_s for {} ions (SoA)", death_times.size());
    } catch (const H5::Exception& e) {
        log::Logger::hdf5()->error("Failed to update death times (SoA): {}", e.getCDetailMsg());
        throw;
    }
}

void HDF5Writer::write_minimal_transport_summary(
    const std::string& filename,
    const core::IonEnsemble& final_ensemble
) {
    const size_t n = final_ensemble.size();
    if (n == 0) {
        return;
    }

    try {
        H5::H5File file(filename, H5F_ACC_RDWR);
        H5::Group analysis_group;
        if (H5Lexists(file.getId(), "/analysis", H5P_DEFAULT) > 0) {
            analysis_group = file.openGroup("/analysis");
        } else {
            analysis_group = file.createGroup("/analysis");
        }

        if (H5Lexists(analysis_group.getId(), "minimal_transport", H5P_DEFAULT) > 0) {
            (void)H5Ldelete(analysis_group.getId(), "minimal_transport", H5P_DEFAULT);
        }
        H5::Group minimal = analysis_group.createGroup("minimal_transport");

        std::vector<double> pos_x, pos_y, pos_z;
        std::vector<double> vel_x, vel_y, vel_z;
        std::vector<int32_t> domain_index;
        std::vector<uint8_t> active, born;
        std::vector<double> ion_time_s;
        std::vector<double> birth_time_s;
        std::vector<double> death_time_s;
        std::vector<uint32_t> species_id_indices;

        pos_x.reserve(n);
        pos_y.reserve(n);
        pos_z.reserve(n);
        vel_x.reserve(n);
        vel_y.reserve(n);
        vel_z.reserve(n);
        domain_index.reserve(n);
        active.reserve(n);
        born.reserve(n);
        ion_time_s.reserve(n);
        birth_time_s.reserve(n);
        death_time_s.reserve(n);
        species_id_indices.reserve(n);

        const auto* p_x = final_ensemble.pos_x_data();
        const auto* p_y = final_ensemble.pos_y_data();
        const auto* p_z = final_ensemble.pos_z_data();
        const auto* v_x = final_ensemble.vel_x_data();
        const auto* v_y = final_ensemble.vel_y_data();
        const auto* v_z = final_ensemble.vel_z_data();
        const auto* d_idx = final_ensemble.domain_index_data();
        const auto* is_active = final_ensemble.active_data();
        const auto* is_born = final_ensemble.born_data();
        const auto* ion_t = final_ensemble.time_data();
        const auto* birth_t = final_ensemble.birth_time_data();
        const auto* death_t = final_ensemble.death_time_data();
        const auto* sp_idx = final_ensemble.species_id_indices();

        for (size_t i = 0; i < n; ++i) {
            pos_x.push_back(p_x[i]);
            pos_y.push_back(p_y[i]);
            pos_z.push_back(p_z[i]);
            vel_x.push_back(v_x[i]);
            vel_y.push_back(v_y[i]);
            vel_z.push_back(v_z[i]);
            domain_index.push_back(d_idx[i]);
            active.push_back(is_active ? is_active[i] : 0);
            born.push_back(is_born ? is_born[i] : 1);
            ion_time_s.push_back(ion_t ? ion_t[i] : 0.0);
            birth_time_s.push_back(birth_t ? birth_t[i] : 0.0);
            death_time_s.push_back(death_t ? death_t[i] : -1.0);
            species_id_indices.push_back(sp_idx[i]);
        }

        write_array(minimal, "final_pos_x", pos_x);
        write_array(minimal, "final_pos_y", pos_y);
        write_array(minimal, "final_pos_z", pos_z);
        write_array(minimal, "final_vel_x", vel_x);
        write_array(minimal, "final_vel_y", vel_y);
        write_array(minimal, "final_vel_z", vel_z);
        write_array(minimal, "ion_time_s", ion_time_s);
        write_array(minimal, "birth_time_s", birth_time_s);
        write_array(minimal, "death_time_s", death_time_s);

        auto write_i32 = [&](const std::string& name, const std::vector<int32_t>& data) {
            hsize_t dims[1] = {data.size()};
            H5::DataSpace space(1, dims);
            H5::DataSet ds = minimal.createDataSet(name, H5::PredType::NATIVE_INT32, space);
            ds.write(data.data(), H5::PredType::NATIVE_INT32);
        };
        auto write_u32 = [&](const std::string& name, const std::vector<uint32_t>& data) {
            hsize_t dims[1] = {data.size()};
            H5::DataSpace space(1, dims);
            H5::DataSet ds = minimal.createDataSet(name, H5::PredType::NATIVE_UINT32, space);
            ds.write(data.data(), H5::PredType::NATIVE_UINT32);
        };
        auto write_u8 = [&](const std::string& name, const std::vector<uint8_t>& data) {
            hsize_t dims[1] = {data.size()};
            H5::DataSpace space(1, dims);
            H5::DataSet ds = minimal.createDataSet(name, H5::PredType::NATIVE_UINT8, space);
            ds.write(data.data(), H5::PredType::NATIVE_UINT8);
        };

        write_i32("domain_index", domain_index);
        write_u32("species_id_indices", species_id_indices);
        write_u8("active", active);
        write_u8("born", born);

        if (const auto* species_pool = final_ensemble.species_pool(); species_pool && !species_pool->empty()) {
            write_string_vector(minimal, "species_pool", *species_pool);
        }

        write_string(minimal, "description", "Compact per-ion final-state output for output.trajectory_mode=minimal");
        file.close();
    } catch (const H5::Exception& e) {
        log::Logger::hdf5()->error("Failed to write minimal transport summary: {}", e.getCDetailMsg());
        throw;
    }
}

void HDF5Writer::finalize(
    const std::string& filename,
    bool success,
    double final_time,
    size_t active_ions
) {
    try {
        H5::H5File file(filename, H5F_ACC_RDWR);
        H5::Group meta = file.openGroup("/metadata");
        
        // Create completion subgroup
        // Make finalize idempotent: if a previous finalize attempt created the group,
        // remove it so we can recreate it cleanly.
        if (H5Lexists(meta.getId(), "completion", H5P_DEFAULT) > 0) {
            (void)H5Ldelete(meta.getId(), "completion", H5P_DEFAULT);
        }
        H5::Group completion = meta.createGroup("completion");
        
        write_scalar(completion, "success", success ? 1 : 0);
        write_scalar(completion, "final_time_s", final_time);
        write_scalar(completion, "active_ions", static_cast<int>(active_ions));
        
        // Timestamp
        auto now = std::chrono::system_clock::now();
        time_t now_time = std::chrono::system_clock::to_time_t(now);
        char timestamp_buf[64];
        strftime(timestamp_buf, sizeof(timestamp_buf), "%Y-%m-%dT%H:%M:%SZ", gmtime(&now_time));
        write_string(completion, "completion_timestamp", timestamp_buf);
        
        // Note: Root-level attributes removed in v1.0.0 for consistency
        // All metadata now under /metadata/ hierarchy
        
        file.close();
        log::Logger::hdf5()->info("HDF5 file finalized");
        
    } catch (const H5::Exception& e) {
        log::Logger::hdf5()->error("Failed to finalize HDF5 file: {}", e.getCDetailMsg());
        throw;
    }
}

void HDF5Writer::write_deep_collision_diagnostics(
    const std::string& filename,
    const std::string& mode,
    int domain_filter_index,
    int sample_every_n,
    int max_events_per_ion,
    const std::vector<int32_t>& collisions_total,
    const std::vector<int32_t>& cooling_axial_count,
    const std::vector<int32_t>& heating_axial_count,
    const std::vector<double>& sum_delta_px_kgms,
    const std::vector<double>& sum_delta_px2_kg2m2s2,
    const std::vector<double>& sum_delta_py_kgms,
    const std::vector<double>& sum_delta_py2_kg2m2s2,
    const std::vector<double>& sum_delta_pz_kgms,
    const std::vector<double>& sum_delta_pz2_kg2m2s2,
    const std::vector<double>& sum_delta_ke_eV,
    const std::vector<double>& mean_delta_px_kgms,
    const std::vector<double>& mean_delta_py_kgms,
    const std::vector<double>& mean_delta_pz_kgms,
    const std::vector<double>& mean_delta_ke_eV,
    const std::vector<double>& event_time_s,
    const std::vector<uint32_t>& event_ion_index,
    const std::vector<int32_t>& event_domain_index,
    const std::vector<double>& event_delta_px_kgms,
    const std::vector<double>& event_delta_py_kgms,
    const std::vector<double>& event_delta_pz_kgms,
    const std::vector<double>& event_delta_ke_eV,
    const std::vector<double>& event_vx_before_ms,
    const std::vector<double>& event_vx_after_ms,
    const std::vector<double>& event_vy_before_ms,
    const std::vector<double>& event_vy_after_ms,
    const std::vector<double>& event_vz_before_ms,
    const std::vector<double>& event_vz_after_ms,
    const std::vector<double>& event_v_rel_before_ms,
    const std::vector<double>& event_sigma_event_m2,
    const std::vector<double>& event_sigma_mt_m2,
    const std::vector<double>& event_x_m,
    const std::vector<double>& event_y_m,
    const std::vector<double>& event_z_m,
    const std::vector<double>& event_radius_m,
    const std::vector<double>& event_vr_before_ms,
    const std::vector<uint8_t>& event_ejected_flag
) {
    const size_t n = collisions_total.size();
    if (n == 0) {
        return;
    }

    auto same_size = [n](size_t s) { return s == n; };
    if (!same_size(cooling_axial_count.size()) ||
        !same_size(heating_axial_count.size()) ||
        !same_size(sum_delta_px_kgms.size()) ||
        !same_size(sum_delta_px2_kg2m2s2.size()) ||
        !same_size(sum_delta_py_kgms.size()) ||
        !same_size(sum_delta_py2_kg2m2s2.size()) ||
        !same_size(sum_delta_pz_kgms.size()) ||
        !same_size(sum_delta_pz2_kg2m2s2.size()) ||
        !same_size(sum_delta_ke_eV.size()) ||
        !same_size(mean_delta_px_kgms.size()) ||
        !same_size(mean_delta_py_kgms.size()) ||
        !same_size(mean_delta_pz_kgms.size()) ||
        !same_size(mean_delta_ke_eV.size())) {
        throw std::invalid_argument("write_deep_collision_diagnostics: per-ion dataset size mismatch");
    }

    const size_t e = event_time_s.size();
    auto same_event_size = [e](size_t s) { return s == e; };
    if (!same_event_size(event_ion_index.size()) ||
        !same_event_size(event_domain_index.size()) ||
        !same_event_size(event_delta_px_kgms.size()) ||
        !same_event_size(event_delta_py_kgms.size()) ||
        !same_event_size(event_delta_pz_kgms.size()) ||
        !same_event_size(event_delta_ke_eV.size()) ||
        !same_event_size(event_vx_before_ms.size()) ||
        !same_event_size(event_vx_after_ms.size()) ||
        !same_event_size(event_vy_before_ms.size()) ||
        !same_event_size(event_vy_after_ms.size()) ||
        !same_event_size(event_vz_before_ms.size()) ||
        !same_event_size(event_vz_after_ms.size()) ||
        !same_event_size(event_v_rel_before_ms.size()) ||
        !same_event_size(event_sigma_event_m2.size()) ||
        !same_event_size(event_sigma_mt_m2.size()) ||
        !same_event_size(event_x_m.size()) ||
        !same_event_size(event_y_m.size()) ||
        !same_event_size(event_z_m.size()) ||
        !same_event_size(event_radius_m.size()) ||
        !same_event_size(event_vr_before_ms.size()) ||
        !same_event_size(event_ejected_flag.size())) {
        throw std::invalid_argument("write_deep_collision_diagnostics: event dataset size mismatch");
    }

    try {
        H5::H5File file(filename, H5F_ACC_RDWR);

        H5::Group analysis_group;
        if (H5Lexists(file.getId(), "/analysis", H5P_DEFAULT) > 0) {
            analysis_group = file.openGroup("/analysis");
        } else {
            analysis_group = file.createGroup("/analysis");
        }

        if (H5Lexists(analysis_group.getId(), "deep_collision", H5P_DEFAULT) > 0) {
            (void)H5Ldelete(analysis_group.getId(), "deep_collision", H5P_DEFAULT);
        }
        H5::Group deep = analysis_group.createGroup("deep_collision");

        write_string(deep, "mode", mode);
        write_scalar(deep, "domain_filter_index", domain_filter_index);
        write_scalar(deep, "sample_every_n", sample_every_n);
        write_scalar(deep, "max_events_per_ion", max_events_per_ion);

        auto write_i32 = [&](const std::string& name, const std::vector<int32_t>& data) {
            hsize_t dims[1] = {data.size()};
            H5::DataSpace space(1, dims);
            H5::DataSet ds = deep.createDataSet(name, H5::PredType::NATIVE_INT32, space);
            ds.write(data.data(), H5::PredType::NATIVE_INT32);
        };

        write_i32("collisions_total", collisions_total);
        write_i32("cooling_axial_count", cooling_axial_count);
        write_i32("heating_axial_count", heating_axial_count);
        write_array(deep, "sum_delta_px_kgms", sum_delta_px_kgms);
        write_array(deep, "sum_delta_px2_kg2m2s2", sum_delta_px2_kg2m2s2);
        write_array(deep, "sum_delta_py_kgms", sum_delta_py_kgms);
        write_array(deep, "sum_delta_py2_kg2m2s2", sum_delta_py2_kg2m2s2);
        write_array(deep, "sum_delta_pz_kgms", sum_delta_pz_kgms);
        write_array(deep, "sum_delta_pz2_kg2m2s2", sum_delta_pz2_kg2m2s2);
        write_array(deep, "sum_delta_ke_eV", sum_delta_ke_eV);
        write_array(deep, "mean_delta_px_kgms", mean_delta_px_kgms);
        write_array(deep, "mean_delta_py_kgms", mean_delta_py_kgms);
        write_array(deep, "mean_delta_pz_kgms", mean_delta_pz_kgms);
        write_array(deep, "mean_delta_ke_eV", mean_delta_ke_eV);

        if (e > 0) {
            H5::Group events = deep.createGroup("events");

            auto write_u32 = [&](const std::string& name, const std::vector<uint32_t>& data) {
                hsize_t dims[1] = {data.size()};
                H5::DataSpace space(1, dims);
                H5::DataSet ds = events.createDataSet(name, H5::PredType::NATIVE_UINT32, space);
                ds.write(data.data(), H5::PredType::NATIVE_UINT32);
            };
            auto write_ev_i32 = [&](const std::string& name, const std::vector<int32_t>& data) {
                hsize_t dims[1] = {data.size()};
                H5::DataSpace space(1, dims);
                H5::DataSet ds = events.createDataSet(name, H5::PredType::NATIVE_INT32, space);
                ds.write(data.data(), H5::PredType::NATIVE_INT32);
            };

            write_array(events, "time_s", event_time_s);
            write_u32("ion_index", event_ion_index);
            write_ev_i32("domain_index", event_domain_index);
            write_array(events, "delta_px_kgms", event_delta_px_kgms);
            write_array(events, "delta_py_kgms", event_delta_py_kgms);
            write_array(events, "delta_pz_kgms", event_delta_pz_kgms);
            write_array(events, "delta_ke_eV", event_delta_ke_eV);
            write_array(events, "vx_before_ms", event_vx_before_ms);
            write_array(events, "vx_after_ms", event_vx_after_ms);
            write_array(events, "vy_before_ms", event_vy_before_ms);
            write_array(events, "vy_after_ms", event_vy_after_ms);
            write_array(events, "vz_before_ms", event_vz_before_ms);
            write_array(events, "vz_after_ms", event_vz_after_ms);
            write_array(events, "v_rel_before_ms", event_v_rel_before_ms);
            write_array(events, "sigma_event_m2", event_sigma_event_m2);
            write_array(events, "sigma_mt_m2", event_sigma_mt_m2);
            write_array(events, "x_m", event_x_m);
            write_array(events, "y_m", event_y_m);
            write_array(events, "z_m", event_z_m);
            write_array(events, "radius_m", event_radius_m);
            write_array(events, "vr_before_ms", event_vr_before_ms);
            hsize_t dims[1] = {event_ejected_flag.size()};
            H5::DataSpace space(1, dims);
            H5::DataSet ds = events.createDataSet("ejected_flag", H5::PredType::NATIVE_UINT8, space);
            ds.write(event_ejected_flag.data(), H5::PredType::NATIVE_UINT8);
        }

        file.close();
    } catch (const H5::Exception& e_h5) {
        log::Logger::hdf5()->error("Failed to write deep collision diagnostics: {}", e_h5.getCDetailMsg());
        throw;
    }
}

// ====================================================================
// Metadata Writers
// ====================================================================

void HDF5Writer::write_config_metadata(
    H5::H5File& file,
    const config::FullConfig& config
) {
    H5::Group meta = file.createGroup("/metadata");
    H5::Group cfg_group = meta.createGroup("config");
    H5::Group physics_group = meta.createGroup("physics");
    
    // === Write format version ===
    write_string(cfg_group, "format_version", "2.0.0");
    
    // === Write key parameters as datasets (for quick access) ===
    write_scalar(cfg_group, "dt_s", config.simulation.dt_s);
    write_scalar(cfg_group, "total_time_s", config.simulation.total_time_s);
    write_scalar(cfg_group, "total_steps", static_cast<int>(config.simulation.total_steps));
    write_scalar(cfg_group, "write_interval", config.simulation.write_interval);
    
    write_string(cfg_group, "integrator", config.simulation.integrator);  // Already a string
    write_string(cfg_group, "collision_model", config::EnumMapper::collision_model_to_string(config.physics.collision_model));
    const std::string collision_model_input_token =
        config.physics.collision_model_input_token.empty()
            ? config::EnumMapper::collision_model_to_string(config.physics.collision_model)
            : config.physics.collision_model_input_token;
    write_string(cfg_group, "collision_model_input_token",
                 collision_model_input_token);
    write_scalar(cfg_group, "collision_model_used_legacy_alias",
                 config.physics.collision_model_used_legacy_alias);
    
    write_scalar(cfg_group, "enable_reactions", config.physics.enable_reactions);
    write_scalar(cfg_group, "enable_space_charge", config.physics.enable_space_charge);
    write_scalar(cfg_group, "space_charge_energy_enabled", config.output.space_charge_energy);
    write_string(cfg_group, "space_charge_energy_contract", config.output.space_charge_energy
        ? "v1; joules; active_born_only; accepted_snapshot; K + unsoftened_pairs + half_sum_q_phi_reaction; excludes_applied_fields_collisions_reactions; not_total_energy"
        : "not_recorded");
    write_scalar(cfg_group, "enable_space_charge_gpu", config.physics.enable_space_charge_gpu);
    write_scalar(cfg_group, "space_charge_grid_nodes", config.physics.space_charge_grid_nodes);
    write_scalar(cfg_group, "space_charge_relative_tolerance",
                 config.physics.space_charge_relative_tolerance);
    write_scalar(cfg_group, "space_charge_max_iterations",
                 config.physics.space_charge_max_iterations);
    write_string(cfg_group, "space_charge_boundary_contract",
                 config.physics.space_charge_model_type == config::SpaceChargeModel::Grid
                     ? "homogeneous_dirichlet_on_transport_domain; not_FieldSolver_mesh"
                 : config.physics.space_charge_model_type == config::SpaceChargeModel::FemReaction
                     ? "fixed_Dirichlet_on_verified_FieldSolver_mesh; direct_pairs_plus_FEM_reaction"
                     : "free_space_no_electrode_response");
    write_string(cfg_group, "space_charge_update_contract", "every_requested_RK_stage");
    write_string(cfg_group, "space_charge_selected_model",
                 !config.physics.enable_space_charge ? "disabled"
                 : config.physics.space_charge_model_type == config::SpaceChargeModel::Grid
                     ? "grid"
                 : config.physics.space_charge_model_type == config::SpaceChargeModel::FemReaction
                     ? "fem_reaction"
                     : "direct");
#ifndef ICARION_BUILD_CORE_ONLY
    if (config.physics.enable_space_charge &&
        config.physics.space_charge_model_type == config::SpaceChargeModel::FemReaction) {
        const auto reference = fieldsolver::FieldSolverConfigLoader::load(
            config.physics.space_charge_fieldsolver_config);
        const auto inputs = fieldsolver::snapshot_fieldsolver_inputs(reference);
        for (const auto& domain : config.domains)
            for (const auto& term : domain.fields.field_array_terms)
                fieldsolver::verify_fieldsolver_coupling(term.file, inputs);
        write_string(cfg_group, "space_charge_fieldsolver_config",
                     config.physics.space_charge_fieldsolver_config);
        write_string(cfg_group, "space_charge_coupling_sha256",
                     fieldsolver::fieldsolver_coupling_signature(inputs));
        write_string(cfg_group, "space_charge_self_field_contract",
                     "exclude_free_space_self; retain_own_electrode_response; unsoftened_pairs");
        write_string(cfg_group, "space_charge_force_contract",
                     "p1_reaction_energy_gradient_adjoint_v1");
        write_string(cfg_group, "space_charge_provenance_role",
                     "reference_FieldSolver_inputs; SC_numerics_in_metadata/config");
        fieldsolver::write_fieldsolver_provenance(file, inputs, "/space_charge_provenance",
            "direct unsoftened Coulomb pairs plus adjoint P1 reaction energy gradient");
    }
#endif
    write_string(cfg_group, "space_charge_field_snapshots", "not_recorded");
    write_string(cfg_group, "space_charge_model",
                 config::EnumMapper::space_charge_model_to_string(config.physics.space_charge_model_type));
    write_scalar(cfg_group, "enable_gpu", config.simulation.enable_gpu);
    
    write_string(cfg_group, "output_file", config.output.trajectory_file);
    write_string(cfg_group, "trajectory_mode", config.output.trajectory_mode);
    write_scalar(cfg_group, "embed_field_arrays", config.output.embed_field_arrays);

    // Integrator metadata (useful for reproducibility)
    H5::Group integrator_group = cfg_group.createGroup("integrator_params");
    write_string(integrator_group, "name", config.simulation.integrator);
    if (config.simulation.integrator == "RK45") {
        // Prefer runtime settings captured from RK45Strategy; fallback to defaults
        integrator::RK45Strategy::AdaptiveConfig defaults;
        const auto& rt = config.simulation.rk45_runtime_settings;
        write_scalar(integrator_group, "rk45_atol", rt ? rt->atol : defaults.atol);
        write_scalar(integrator_group, "rk45_rtol", rt ? rt->rtol : defaults.rtol);
        write_scalar(integrator_group, "rk45_safety_factor", rt ? rt->safety_factor : defaults.safety_factor);
        write_scalar(integrator_group, "rk45_min_step_factor", rt ? rt->min_step_factor : defaults.min_step_factor);
        write_scalar(integrator_group, "rk45_max_step_factor", rt ? rt->max_step_factor : defaults.max_step_factor);
        write_scalar(integrator_group, "rk45_min_step_s", rt ? rt->absolute_min_step_s : config.simulation.rk45_min_step_s);
        write_scalar(integrator_group, "rk45_max_step_increase", rt ? rt->max_step_increase : defaults.max_step_increase);
        write_scalar(integrator_group, "rk45_max_step_decrease", rt ? rt->max_step_decrease : defaults.max_step_decrease);
        write_scalar(integrator_group, "rk45_absolute_min_step_s", rt ? rt->absolute_min_step_s : defaults.absolute_min_step_s);
    }
    write_scalar(integrator_group, "openmp_enabled", config.simulation.enable_openmp);
    write_scalar(integrator_group, "gpu_collision_threshold", 5000);
    // GPU SC is not part of the validated Runtime boundary contract.
    write_scalar(integrator_group, "gpu_space_charge_threshold", 0);

    // Derived summary (helps reproducibility without full serialization)
    H5::Group derived_group = cfg_group.createGroup("derived_summary");
    write_scalar(derived_group, "num_domains", static_cast<int>(config.domains.size()));
    write_scalar(derived_group, "num_species_db", static_cast<int>(config.species_db.size()));
    write_scalar(derived_group, "num_reactions_db", static_cast<int>(config.reaction_db.reactions.size()));

    // Physics handlers
    write_string(physics_group, "collision_handler", config::EnumMapper::collision_model_to_string(config.physics.collision_model));
    write_string(physics_group, "collision_model_input_token",
                 collision_model_input_token);
    write_scalar(physics_group, "collision_model_used_legacy_alias",
                 config.physics.collision_model_used_legacy_alias);
    write_string(physics_group, "reaction_handler", config.physics.enable_reactions ? "StochasticReactionHandler" : "None");
    write_scalar(physics_group, "reaction_gpu_threshold", 2000);
    write_scalar(physics_group, "collision_gpu_threshold", 5000);
    write_string(physics_group, "collision_mixture_limit", "8 (GPU helper)");

    // Embed resolved config JSON if available (prefer in-memory snapshot from FullConfig)
    try {
        if (!config.resolved_config_json.empty()) {
            write_string(cfg_group, "config_json", config.resolved_config_json);
            log::Logger::hdf5()->debug("Embedded config snapshot from memory");
        } else {
            std::filesystem::path out_dir = config.output.folder;
            std::filesystem::path traj_file = config.output.trajectory_file;
            std::string base = traj_file.stem().string();
            if (base.empty()) {
                base = "config_snapshot";
            }
            std::filesystem::path snapshot_path = out_dir / (base + ".config.json");
            if (const auto limit = embedding_limit()) {
                auto input = read_file_if_small(snapshot_path.string(), *limit);
                if (input.status == "missing" && !config.config_file_path.empty()) {
                    input = read_file_if_small(config.config_file_path, *limit);
                }
                write_string(cfg_group, "config_json_status", input.status);
                if (input.status == "embedded") write_string(cfg_group, "config_json", input.data);
                return;
            }
            std::ifstream in(snapshot_path);
            if (!in && !config.config_file_path.empty()) {
                in.open(config.config_file_path);
            }
            if (!in) {
                if (config.config_file_path.empty()) {
                    // Tests/alternate entrypoints may not set config_file_path; embed empty with warning
                    write_string(cfg_group, "config_json", "{}");
                    log::Logger::hdf5()->warn("Config snapshot not found and no config_file_path set; embedding empty object");
                    return;
                }
                throw std::runtime_error("Config snapshot not found: " + snapshot_path.string());
            }

            std::ostringstream buffer;
            buffer << in.rdbuf();
            write_string(cfg_group, "config_json", buffer.str());
            log::Logger::hdf5()->debug("Embedded config snapshot: {}", snapshot_path.string());
        }
    } catch (const std::exception& e) {
        log::Logger::hdf5()->error("Failed to embed config snapshot: {}", e.what());
        throw;
    }
    
    log::Logger::hdf5()->debug("Wrote config metadata");
}

void HDF5Writer::write_reproducibility_metadata(
    H5::H5File& file,
    const config::FullConfig& config,
    const std::string& git_hash,
    const std::string& build_info,
    const physics::CollisionProvenance* collision_provenance
) {
    H5::Group repro = file.openGroup("/metadata").createGroup("reproducibility");
    
    // === RNG ===
    write_scalar(repro, "global_seed", config.simulation.rng_seed);
    write_string(repro, "rng_algorithm", "std::mt19937_64");
    write_string(repro, "seed_scheme", "global_seed + ion_index");
    write_string(repro, "per_ion_rng_scope", "collisions,reactions,stochastic_forces");
    
    // === Git info ===
    write_string(repro, "git_hash", git_hash);
    
    #ifdef GIT_DIRTY
        write_scalar(repro, "git_dirty", true);
    #else
        write_scalar(repro, "git_dirty", false);
    #endif
    
    #ifdef ICARION_VERSION
        write_string(repro, "code_version", ICARION_VERSION);
    #else
        write_string(repro, "code_version", "unknown");
    #endif
    
    // === Build info ===
    #ifdef NDEBUG
        write_string(repro, "build_type", "Release");
    #else
        write_string(repro, "build_type", "Debug");
    #endif
    
    write_string(repro, "compiler_cxx", compiler_version_string());
    write_string(repro, "build_info", build_info);
    write_string(repro, "build_identity_epoch", ICARION_BUILD_EPOCH);
    write_string(repro, "build_identity_epoch_origin", ICARION_BUILD_EPOCH_ORIGIN);
    auto direct_policy = repro.createGroup("direct_space_charge_policy");
    namespace sc_defaults = ICARION::physics::space_charge_defaults;
    write_string(direct_policy, "contract", "fixed_regularized_free_space_v1");
    write_string(direct_policy, "scope", "public_CPU_direct_model_only_including_auto_when_selected");
    write_scalar(direct_policy, "softening_m", sc_defaults::direct_softening_m);
    write_scalar(direct_policy, "exclusion_softening_squared_ratio", sc_defaults::direct_exclusion_softening_squared_ratio);
    write_scalar(direct_policy, "exclusion_min_distance_squared_m2", sc_defaults::direct_exclusion_min_distance_squared_m2);
    write_scalar(direct_policy, "effective_exclusion_distance_squared_m2",
                 sc_defaults::direct_exclusion_distance_squared(sc_defaults::direct_softening_m));
    write_string(direct_policy, "pair_predicate", "skip_if_r_squared_less_than_effective_exclusion_squared");
    write_string(direct_policy, "radial_kernel", "k*q/(r_squared+softening_squared)");
    
    #ifdef ICARION_USE_GPU
        write_string(repro, "cuda_version", 
                     std::to_string(CUDART_VERSION / 1000) + "." + 
                     std::to_string((CUDART_VERSION % 100) / 10));
    #endif
    
    // === Execution ===
    bool openmp_enabled = false;
    int openmp_threads = 1;
    #ifdef _OPENMP
        openmp_enabled = true;
        openmp_threads = omp_get_max_threads();
    #endif
    write_scalar(repro, "openmp_enabled", openmp_enabled);
    write_scalar(repro, "openmp_threads", openmp_threads);

    if (collision_provenance) {
        const auto& provenance = *collision_provenance;
        H5::Group collision = repro.createGroup("collision_model");
        write_string(collision, "canonical_model", provenance.canonical_model);
        write_string(collision, "input_token", config.physics.collision_model_input_token);
        write_scalar(collision, "legacy_alias_used",
                     config.physics.collision_model_used_legacy_alias);
        write_string(collision, "execution_path", provenance.execution_path);
        write_string(collision, "backend", provenance.backend);
        write_scalar(collision, "cuda_requested", provenance.cuda_requested);
        write_scalar(collision, "whole_handler_cpu_fallback_count",
                     static_cast<unsigned int>(
                         provenance.whole_handler_cpu_fallback_count));
        write_string(collision, "contact_rule", provenance.contact_rule);
        write_string(collision, "orientation_sampler", provenance.orientation_sampler);

        H5::Group parameters = collision.createGroup("vdw_parameter_set");
        write_string(parameters, "name", provenance.vdw_parameter_set_name);
        write_string(parameters, "source_kind", provenance.vdw_parameter_set_source);
        write_string(parameters, "canonical_json",
                     provenance.vdw_parameter_set_canonical_json);
        write_string(parameters, "physical_sha256",
                     provenance.vdw_parameter_set_sha256);
        write_string(parameters, "original_input",
                     provenance.vdw_parameter_set_original_input);
        write_string(parameters, "original_input_sha256",
                     provenance.vdw_parameter_set_original_input_sha256);

        H5::Group geometries = collision.createGroup("geometries");
        write_scalar(geometries, "count",
                     static_cast<unsigned int>(provenance.geometries.size()));
        for (std::size_t index = 0; index < provenance.geometries.size(); ++index) {
            const auto& geometry = provenance.geometries[index];
            H5::Group entry = geometries.createGroup("geometry_" + std::to_string(index));
            write_string(entry, "role", geometry.role);
            write_string(entry, "species_id", geometry.species_id);
            write_string(entry, "source_label", geometry.source_label);
            write_string(entry, "canonical_json", geometry.canonical_json);
            write_string(entry, "geometry_sha256", geometry.geometry_sha256);
            write_string(entry, "original_input", geometry.original_input);
            write_string(entry, "original_input_sha256",
                         geometry.original_input_sha256);
        }

        H5::Group precomputes = collision.createGroup("precomputes");
        write_scalar(precomputes, "count",
                     static_cast<unsigned int>(provenance.precomputes.size()));
        for (std::size_t index = 0; index < provenance.precomputes.size(); ++index) {
            const auto& precompute = provenance.precomputes[index];
            H5::Group entry = precomputes.createGroup(
                "precompute_" + std::to_string(index));
            write_string(entry, "ion_species", precompute.ion_species);
            write_string(entry, "neutral_species", precompute.neutral_species);
            write_string(entry, "scientific_content_sha256",
                         precompute.scientific_content_sha256);
            write_string(entry, "source_filename", precompute.source_filename);
        }
    }
    
    // === Input file hashes (SHA256) ===
    H5::Group hash_group = repro.createGroup("input_hash");
    
    // Config file hash
    if (!config.config_file_path.empty()) {
        std::string config_hash = utils::sha256_file_safe(config.config_file_path, "N/A");
        write_string(hash_group, "config_sha256", config_hash);
        if (config_hash != "N/A" && config_hash != "ERROR") {
            log::Logger::hdf5()->debug("Config SHA256: {}", config_hash);
        } else {
            log::Logger::hdf5()->warn("Could not hash config file: {}", config.config_file_path);
        }
    } else {
        write_string(hash_group, "config_sha256", "N/A");
    }
    
    // Species database hash (if external file exists)
    if (!config.species_database_path.empty()) {
        std::string species_hash = utils::sha256_file_safe(config.species_database_path, "N/A");
        write_string(hash_group, "species_db_sha256", species_hash);
    } else {
        write_string(hash_group, "species_db_sha256", "N/A");
    }
    
    // Reaction database hash (if external file exists)
    if (!config.reaction_database_path.empty()) {
        std::string reaction_hash = utils::sha256_file_safe(config.reaction_database_path, "N/A");
        write_string(hash_group, "reaction_db_sha256", reaction_hash);
    } else {
        write_string(hash_group, "reaction_db_sha256", "N/A");
    }

    // Field array hashes (paths from domains)
    auto field_paths = collect_field_array_paths(config.domains);
    std::vector<std::string> field_hashes;
    std::vector<size_t> field_sources;
    field_hashes.reserve(field_paths.size());
    for (size_t i = 0; i < field_paths.size(); ++i) {
        size_t source = i;
        for (size_t j = 0; j < i; ++j) {
            std::error_code ec;
            if (std::filesystem::equivalent(field_paths[i], field_paths[j], ec) && !ec) {
                source = field_sources[j];
                break;
            }
        }
        field_sources.push_back(source);
        field_hashes.push_back(source == i ? utils::sha256_file_safe(field_paths[i], "N/A")
                                          : field_hashes[source]);
    }
    H5::Group field_hash_group = hash_group.createGroup("field_arrays");
    write_string_vector(field_hash_group, "files", field_paths);
    write_string_vector(field_hash_group, "sha256", field_hashes);
    H5::Group details = field_hash_group.createGroup("details");
    for (size_t i = 0; i < field_paths.size(); ++i) {
        auto entry = details.createGroup("field_" + std::to_string(i));
        const auto& path = field_paths[i];
        write_string(entry, "filename", path);
        write_string(entry, "sha256", field_hashes[i]);
        write_string(entry, "payload_source", "blob_" + std::to_string(field_sources[i]));
        std::error_code ec;
        const auto resolved = std::filesystem::canonical(path, ec);
        if (!ec) write_string(entry, "resolved_filename", resolved.string());
        const auto size = std::filesystem::file_size(path, ec);
        if (!ec) {
            const auto bytes = static_cast<unsigned long long>(size);
            auto dataset = entry.createDataSet("size_bytes", H5::PredType::STD_U64LE,
                                              H5::DataSpace(H5S_SCALAR));
            dataset.write(&bytes, H5::PredType::NATIVE_ULLONG);
            // Copy only small descriptive attributes, never field datasets.
            if (H5Fis_hdf5(path.c_str()) > 0) {
                H5::H5File input(path, H5F_ACC_RDONLY);
                for (const char* name : {"field_array_format_version", "native_fem_format",
                                         "native_fem_format_version", "coordinate_system",
                                         "axis_order", "storage_order", "indexing_semantics",
                                         "electric_field_convention", "validity_semantics",
                                         "units_coordinates", "units_field", "units_potential"}) {
                    if (input.attrExists(name)) {
                        auto attr = input.openAttribute(name);
                        if (attr.getTypeClass() == H5T_STRING &&
                            attr.getSpace().getSimpleExtentNpoints() == 1) {
                            std::string value;
                            attr.read(attr.getStrType(), value);
                            write_string(entry, name, value);
                        }
                    }
                }
            }
        }
    }

    // Optional: embed external inputs for maximal reproducibility
    H5::Group blobs = repro.createGroup("input_blobs");
    const auto explicit_limit = embedding_limit();
    const size_t max_embed_bytes = explicit_limit.value_or(std::numeric_limits<size_t>::max());
    if (explicit_limit) {
        static_assert(sizeof(size_t) <= sizeof(unsigned long long));
        const auto value = static_cast<unsigned long long>(*explicit_limit);
        auto dataset = repro.createDataSet("embed_max_bytes", H5::PredType::STD_U64LE,
                                          H5::DataSpace(H5S_SCALAR));
        dataset.write(&value, H5::PredType::NATIVE_ULLONG);
    }

    auto embed_json = [&](const std::string& name, const std::string& path) {
        const auto input = read_file_if_small(path, max_embed_bytes);
        write_string(blobs, name + "_status", input.status);
        write_string(blobs, name + "_filename", path);
        if (input.status == "embedded") write_string(blobs, name, input.data);
    };

    // Config JSON
    embed_json("config_json", config.config_file_path);

    // Species / reaction DBs
    embed_json("species_db_json", config.species_database_path);
    embed_json("reaction_db_json", config.reaction_database_path);

    // Opt-in only: the default path never reads an entire field into memory.
    H5::Group field_blobs = blobs.createGroup("field_arrays");
    std::vector<std::string> field_statuses;
    for (size_t i = 0; i < field_paths.size(); ++i) {
        const auto& path = field_paths[i];
        const std::string dataset = "blob_" + std::to_string(i);
        write_string(field_blobs, dataset + "_filename", path);
        std::string status = "disabled_by_config";
        if (config.output.embed_field_arrays) {
            if (field_sources[i] != i) {
                status = field_statuses[field_sources[i]];
                if (status == "embedded") {
                    const auto original = "blob_" + std::to_string(field_sources[i]);
                    if (H5Lcreate_hard(field_blobs.getId(), original.c_str(), field_blobs.getId(),
                                       dataset.c_str(), H5P_DEFAULT, H5P_DEFAULT) < 0)
                        throw std::runtime_error("Cannot link repeated FieldArray payload");
                }
            } else {
                const auto input = read_file_if_small(path, max_embed_bytes);
                status = input.status;
                if (status == "embedded") write_blob(field_blobs, dataset, input.data);
            }
        }
        field_statuses.push_back(status);
        write_string(field_blobs, dataset + "_status", status);
    }
    
    log::Logger::hdf5()->debug("Wrote reproducibility metadata with file hashes");
}

void HDF5Writer::write_system_metadata(H5::H5File& file) {
    H5::Group sys = file.openGroup("/metadata").createGroup("system");
    
    // === Hostname ===
    write_string(sys, "hostname", system_hostname());
    
    // === Username ===
    char* username = getenv("USER");
    if (!username) {
        username = getenv("USERNAME");
    }
    if (username) {
        write_string(sys, "username", username);
    }
    
    // === OS ===
    write_string(sys, "os", system_os_name());
    write_string(sys, "kernel", system_kernel_name());
    
    // === CPU ===
    std::ifstream cpuinfo("/proc/cpuinfo");
    if (cpuinfo) {
        std::string line, cpu_model;
        int cpu_cores = 0;
        while (std::getline(cpuinfo, line)) {
            if (line.find("model name") != std::string::npos && cpu_model.empty()) {
                cpu_model = line.substr(line.find(":") + 2);
            }
            if (line.find("processor") != std::string::npos) {
                cpu_cores++;
            }
        }
        write_string(sys, "cpu_model", cpu_model);
        write_scalar(sys, "cpu_cores", cpu_cores);
    }
    
    // === Memory ===
    std::ifstream meminfo("/proc/meminfo");
    if (meminfo) {
        std::string line;
        long mem_total_kb = 0;
        while (std::getline(meminfo, line)) {
            if (line.find("MemTotal:") == 0) {
                std::istringstream(line.substr(10)) >> mem_total_kb;
                break;
            }
        }
        if (mem_total_kb > 0) {
            write_scalar(sys, "memory_gb", mem_total_kb / 1024.0 / 1024.0);
        }
    }
    
    // === GPU ===
    #ifdef ICARION_USE_GPU
        int device_count;
        cudaGetDeviceCount(&device_count);
        if (device_count > 0) {
            cudaDeviceProp prop;
            cudaGetDeviceProperties(&prop, 0);
            write_string(sys, "gpu_model", prop.name);
            write_scalar(sys, "gpu_memory_gb", prop.totalGlobalMem / 1024.0 / 1024.0 / 1024.0);
            
            int driver_version;
            cudaDriverGetVersion(&driver_version);
            write_string(sys, "driver_version", 
                         std::to_string(driver_version / 1000) + "." + 
                         std::to_string((driver_version % 100) / 10));
        }
    #endif
    
    // === Timestamp (ISO 8601) ===
    auto now = std::chrono::system_clock::now();
    time_t now_time = std::chrono::system_clock::to_time_t(now);
    char timestamp_buf[64];
    strftime(timestamp_buf, sizeof(timestamp_buf), "%Y-%m-%dT%H:%M:%SZ", gmtime(&now_time));
    write_string(sys, "timestamp", timestamp_buf);
    
    log::Logger::hdf5()->debug("Wrote system metadata");
}

void HDF5Writer::write_species_metadata(
    H5::H5File& file,
    const config::SpeciesDatabase& species_db,
    const core::IonEnsemble& ions
) {
    if (species_db.size() == 0) {
        log::Logger::hdf5()->warn("No species in database - skipping species metadata");
        return;
    }

    std::set<std::string> used_species;
    const auto* species_pool = ions.species_pool();
    const auto* idx = ions.species_id_indices();
    for (size_t i = 0; i < ions.size(); ++i) {
        used_species.insert((*species_pool)[idx[i]]);
    }

    if (used_species.empty()) {
        log::Logger::hdf5()->warn("No ions provided - skipping species metadata");
        return;
    }

    H5::Group species_group = file.openGroup("/metadata").createGroup("species");

    std::vector<std::string> names;
    std::vector<double> masses_kg;
    std::vector<double> charges_C;
    std::vector<double> mobilities_m2Vs;
    std::vector<double> ccs_m2;

    for (const auto& species_name : used_species) {
        auto it = species_db.species.find(species_name);
        if (it == species_db.species.end()) {
            log::Logger::hdf5()->warn("Ion references unknown species '{}' - skipping", species_name);
            continue;
        }

        const auto& species = it->second;
        names.push_back(species_name);
        masses_kg.push_back(species.mass_kg);
        charges_C.push_back(species.charge_C);
        mobilities_m2Vs.push_back(species.mobility_m2Vs);
        ccs_m2.push_back(species.CCS_m2);
    }

    size_t n = names.size();
    if (n == 0) {
        log::Logger::hdf5()->warn("No valid species found - skipping species metadata");
        return;
    }

    hsize_t dims[1] = {n};
    H5::DataSpace space(1, dims);

    H5::StrType str_type(H5::PredType::C_S1, H5T_VARIABLE);
    H5::DataSet ds_names = species_group.createDataSet("names", str_type, space);
    std::vector<const char*> name_ptrs;
    for (const auto& name : names) {
        name_ptrs.push_back(name.c_str());
    }
    ds_names.write(name_ptrs.data(), str_type);

    write_array(species_group, "mass_kg", masses_kg);
    write_array(species_group, "charge_C", charges_C);
    write_array(species_group, "mobility_m2Vs", mobilities_m2Vs);
    write_array(species_group, "ccs_m2", ccs_m2);

    log::Logger::hdf5()->info("Wrote {} species to metadata (filtered from {} total)", n, species_db.size());
}

void HDF5Writer::write_reactions_metadata(
    H5::H5File& file,
    const config::ReactionDatabase& reaction_db,
    const core::IonEnsemble& ions,
    const config::SpeciesDatabase& species_db
) {
    if (reaction_db.reactions.empty()) {
        return;
    }
    (void)species_db; // currently unused; reactions metadata derived from reaction_db and ions only

    std::set<std::string> used_species;
    const auto* species_pool = ions.species_pool();
    const auto* idx = ions.species_id_indices();
    for (size_t i = 0; i < ions.size(); ++i) {
        used_species.insert((*species_pool)[idx[i]]);
    }

    std::vector<std::string> ids;
    std::vector<std::string> reactant_1;
    std::vector<std::string> reactant_2;
    std::vector<std::string> product_1;
    std::vector<double> rate_constants, base_rate_constants;
    std::vector<int> types, neutral_orders;
    std::vector<std::string> rate_units, rate_models;

    for (const auto& rxn : reaction_db.reactions) {
        if (used_species.count(rxn.reactant) == 0) {
            continue;
        }

        ids.push_back(rxn.id);
        reactant_1.push_back(rxn.reactant);
        reactant_2.push_back("");
        product_1.push_back(rxn.product);
        int neutral_order = 0;
        for (const auto& term : rxn.order_terms) neutral_order += term.exponent;
        neutral_orders.push_back(neutral_order);
        const auto unavailable = std::numeric_limits<double>::quiet_NaN();
        const bool independent = !rxn.reverse_dynamic_from_equilibrium;
        base_rate_constants.push_back(independent ? rxn.rate_constant : unavailable);
        rate_constants.push_back(independent && neutral_order == 1 ? rxn.rate_constant : unavailable);
        types.push_back(neutral_order == 1 ? 2 : 0);
        rate_units.push_back(!independent ? "not_applicable"
            : neutral_order == 0 ? "s^-1"
            : "m^" + std::to_string(3LL * neutral_order) + " s^-1");
        if (!independent) {
            rate_models.push_back("equilibrium_reverse");
        } else {
            switch (rxn.rate_model) {
                case config::RateModel::Constant: rate_models.push_back("constant"); break;
                case config::RateModel::Arrhenius: rate_models.push_back("arrhenius"); break;
                case config::RateModel::ModifiedArrhenius: rate_models.push_back("modified_arrhenius"); break;
                default: throw std::invalid_argument("Unsupported reaction rate model in metadata");
            }
        }
    }

    size_t n = ids.size();
    if (n == 0) {
        log::Logger::hdf5()->warn("No reactions matched used species");
        return;
    }

    H5::Group rxn_group = file.openGroup("/metadata").createGroup("reactions");
    write_string_vector(rxn_group, "id", ids);
    write_string_vector(rxn_group, "reactant_1", reactant_1);
    write_string_vector(rxn_group, "reactant_2", reactant_2);
    write_string_vector(rxn_group, "product_1", product_1);
    write_array_int(rxn_group, "type", types);

    write_array(rxn_group, "rate_constant_m3s", rate_constants);
    write_string(rxn_group, "metadata_contract", "reaction_summary_v1");
    write_array(rxn_group, "base_rate_constant", base_rate_constants);
    write_string_vector(rxn_group, "base_rate_constant_units", rate_units);
    write_array_int(rxn_group, "neutral_concentration_order", neutral_orders);
    write_string_vector(rxn_group, "rate_model", rate_models);
    write_string(rxn_group, "legacy_fields_contract",
        "rate_constant_m3s: base k0/A only for independent neutral order 1, otherwise NaN; "
        "type: 2 for neutral order 1, otherwise 0 (not representable by legacy two-body code); not RateModel");

    log::Logger::hdf5()->info("Wrote {} reactions to metadata (filtered from {} total)", n, reaction_db.reactions.size());
}

// ====================================================================
// Domain Writers
// ====================================================================

void HDF5Writer::write_domains(
    H5::H5File& file,
    const std::vector<config::DomainConfig>& domains
) {
    H5::Group domains_group = file.createGroup("/domains");
    
    for (size_t i = 0; i < domains.size(); ++i) {
        write_domain(domains_group, domains[i], i);
    }
    
    log::Logger::hdf5()->debug("Wrote {} domains", domains.size());
}

void HDF5Writer::write_domain(
    H5::Group& parent,
    const config::DomainConfig& domain,
    size_t index
) {
    std::string group_name = "domain_" + std::to_string(index);
    H5::Group dom_group = parent.createGroup(group_name);
    
    // === Identification ===
    write_string(dom_group, "name", domain.name);
    write_string(dom_group, "instrument", config::EnumMapper::instrument_to_string(domain.instrument));
    write_string(dom_group, "solver", config::EnumMapper::solver_to_string(domain.solver));
    
    // === Geometry ===
    H5::Group geom = dom_group.createGroup("geometry");
    write_scalar(geom, "length_m", domain.geometry.length_m);
    write_scalar(geom, "radius_m", domain.geometry.radius_m);
    write_scalar(geom, "radius_in_m", domain.geometry.radius_in_m);
    write_scalar(geom, "radius_out_m", domain.geometry.radius_out_m);
    write_vec3(geom, "origin_m", domain.geometry.origin_m);
    
    // === Environment ===
    H5::Group env = dom_group.createGroup("environment");
    write_scalar(env, "pressure_Pa", domain.environment.pressure_Pa);
    write_scalar(env, "temperature_K", domain.environment.temperature_K);
    write_string(env, "gas_species", domain.environment.gas_species);
    write_scalar(env, "particle_density_m3", domain.environment.particle_density_m_3);
    write_scalar(env, "mean_thermal_velocity_ms", domain.environment.mean_thermal_velocity_m_s);
    write_vec3(env, "gas_velocity_ms", domain.environment.gas_velocity_m_s);
    write_string(env, "pressure_convention", "total_ideal_gas_pressure_including_reaction_reservoirs");
    write_scalar(env, "collision_particle_density_m3", domain.environment.collision_number_density_m3());
    write_scalar(env, "collision_properties_applicable", domain.environment.collision_number_density_m3() > 0.0);
    write_string(env, "mixture_property_basis", "collision_active_mole_fraction_normalized");
    auto mixture = env.createGroup("gas_mixture");
    for (size_t i = 0; i < domain.environment.gas_mixture.size(); ++i) {
        const auto& component = domain.environment.gas_mixture[i];
        auto group = mixture.createGroup("component_" + std::to_string(i));
        write_string(group, "species", component.species);
        write_string(group, "role", component.is_reaction_reservoir() ? "reaction_reservoir" :
                     component.participates_in_collisions ? "collision_gas" : "inactive_defined_gas");
        write_scalar(group, "participates_in_collisions", component.participates_in_collisions);
        write_scalar(group, "participates_in_reactions", component.participates_in_reactions);
        write_scalar(group, "mole_fraction_input", component.mole_fraction);
        write_scalar(group, "mole_fraction_resolved", component.resolved_mole_fraction);
        write_scalar(group, "partial_pressure_Pa", component.partial_pressure_Pa);
        write_scalar(group, "density_m3", component.density_m3);
        write_scalar(group, "cross_section_override_m2", component.cross_section_m2);
        write_scalar(group, "polarizability_override_m3", component.polarizability_m3);
        if (component.participates_in_collisions) {
            write_scalar(group, "neutral_mass_kg", component.mass_kg);
            write_scalar(group, "neutral_radius_m", component.radius_m);
            write_scalar(group, "neutral_polarizability_m3", component.polarizability_m3_derived);
        }
    }
    
    // === Fields ===
    H5::Group fields = dom_group.createGroup("fields");
    
    // Waveform library (v1.1: store for reproducibility)
    // Collect both named waveforms AND inline waveforms
    std::map<std::string, config::Waveform> all_waveforms = domain.fields.waveform_library;
    
    // Helper to add inline waveform if present
    auto add_inline = [&](const std::string& field_name, const config::ValueOrWaveform& vow) {
        if (vow.waveform.has_value()) {
            all_waveforms[field_name + "_inline"] = vow.waveform.value();
        }
    };
    
    // Collect all inline waveforms from fields
    add_inline("dc_axial_V", domain.fields.dc.axial_V);
    add_inline("dc_radial_V", domain.fields.dc.radial_V);
    add_inline("dc_EN_Td", domain.fields.dc.EN_Td);
    add_inline("dc_quad_V", domain.fields.dc.quad_V);
    add_inline("rf_voltage_V", domain.fields.rf.voltage_V);
    add_inline("rf_frequency_Hz", domain.fields.rf.frequency_Hz);
    add_inline("ac_voltage_V", domain.fields.ac.voltage_V);
    add_inline("ac_frequency_Hz", domain.fields.ac.frequency_Hz);
    
    // Write all waveforms (both named and inline)
    if (!all_waveforms.empty()) {
        H5::Group waveform_group = fields.createGroup("waveforms");
        write_waveform_library(waveform_group, all_waveforms);
    }
    
    // Helper lambda to safely extract t=0 value (returns 0.0 if not set)
    auto get_t0_value = [&](const config::ValueOrWaveform& vow) -> double {
        if (vow.constant_value.has_value()) {
            return vow.constant_value.value();
        }
        try {
            return vow.evaluate(0.0, domain.fields.waveform_library);
        } catch (...) {
            return 0.0;  // Field not configured
        }
    };
    
    // DC (v1.0.0: write static value or t=0 evaluation)
    H5::Group dc = fields.createGroup("dc");
    write_scalar(dc, "axial_V", get_t0_value(domain.fields.dc.axial_V));
    write_scalar(dc, "EN_Td", get_t0_value(domain.fields.dc.EN_Td));
    write_scalar(dc, "quad_V", get_t0_value(domain.fields.dc.quad_V));
    write_scalar(dc, "radial_V", get_t0_value(domain.fields.dc.radial_V));
    
    // RF (v1.0.0: write static value or t=0 evaluation)
    H5::Group rf = fields.createGroup("rf");
    write_scalar(rf, "voltage_V", get_t0_value(domain.fields.rf.voltage_V));
    write_scalar(rf, "frequency_Hz", get_t0_value(domain.fields.rf.frequency_Hz));
    write_scalar(rf, "phase_rad", domain.fields.rf.phase_rad);
    
    // AC (v1.0.0: write static value or t=0 evaluation)
    H5::Group ac = fields.createGroup("ac");
    write_scalar(ac, "voltage_V", get_t0_value(domain.fields.ac.voltage_V));
    write_scalar(ac, "frequency_Hz", get_t0_value(domain.fields.ac.frequency_Hz));
}

// ====================================================================
// Ion Metadata
// ====================================================================

void HDF5Writer::write_ion_metadata(
    H5::H5File& file,
    const core::IonEnsemble& ions
) {
    if (ions.empty()) {
        log::Logger::hdf5()->warn("No ions - skipping ion metadata");
        return;
    }

    H5::Group ion_group = file.createGroup("/ions");
    size_t n = ions.size();

    std::vector<std::string> species_ids;
    std::vector<double> initial_pos_x, initial_pos_y, initial_pos_z;
    std::vector<double> initial_vel_x, initial_vel_y, initial_vel_z;
    std::vector<double> birth_times;
    std::vector<double> death_times;
    std::vector<double> charges;

    species_ids.reserve(n);
    initial_pos_x.reserve(n);
    initial_pos_y.reserve(n);
    initial_pos_z.reserve(n);
    initial_vel_x.reserve(n);
    initial_vel_y.reserve(n);
    initial_vel_z.reserve(n);
    birth_times.reserve(n);
    death_times.reserve(n);
    charges.reserve(n);

    const auto* pos_x = ions.pos_x_data();
    const auto* pos_y = ions.pos_y_data();
    const auto* pos_z = ions.pos_z_data();
    const auto* vel_x = ions.vel_x_data();
    const auto* vel_y = ions.vel_y_data();
    const auto* vel_z = ions.vel_z_data();
    const auto* birth = ions.birth_time_data();
    const auto* death = ions.death_time_data();
    const auto* charge = ions.charge_data();
    const auto* species_pool = ions.species_pool();
    const auto* species_idx = ions.species_id_indices();

    for (size_t i = 0; i < n; ++i) {
        species_ids.push_back((*species_pool)[species_idx[i]]);
        initial_pos_x.push_back(pos_x[i]);
        initial_pos_y.push_back(pos_y[i]);
        initial_pos_z.push_back(pos_z[i]);
        initial_vel_x.push_back(vel_x[i]);
        initial_vel_y.push_back(vel_y[i]);
        initial_vel_z.push_back(vel_z[i]);
        birth_times.push_back(birth ? birth[i] : 0.0);
        death_times.push_back(death ? death[i] : -1.0);
        charges.push_back(charge[i]);
    }

    hsize_t dims[1] = {n};
    H5::DataSpace space(1, dims);

    H5::StrType str_type(H5::PredType::C_S1, H5T_VARIABLE);
    H5::DataSet ds_species = ion_group.createDataSet("initial_species_id", str_type, space);
    std::vector<const char*> species_ptrs;
    for (const auto& s : species_ids) species_ptrs.push_back(s.c_str());
    ds_species.write(species_ptrs.data(), str_type);

    write_array(ion_group, "initial_pos_x", initial_pos_x);
    write_array(ion_group, "initial_pos_y", initial_pos_y);
    write_array(ion_group, "initial_pos_z", initial_pos_z);
    write_array(ion_group, "initial_vel_x", initial_vel_x);
    write_array(ion_group, "initial_vel_y", initial_vel_y);
    write_array(ion_group, "initial_vel_z", initial_vel_z);
    write_array(ion_group, "birth_time_s", birth_times);
    write_array(ion_group, "death_time_s", death_times);
    {
        hsize_t status_dims[1] = {n};
        H5::DataSpace status_space(1, status_dims);
        H5::DataSet status_dataset = ion_group.createDataSet(
            "field_boundary_status", H5::PredType::NATIVE_UCHAR, status_space);
        status_dataset.write(ions.field_boundary_status_data(), H5::PredType::NATIVE_UCHAR);
    }
    write_array(ion_group, "charge_C", charges);

    log::Logger::hdf5()->debug("Wrote metadata for {} ions (SoA)", n);
}

// ====================================================================
// Helper Functions
// ====================================================================

void HDF5Writer::write_scalar(H5::Group& group, const std::string& name, double value) {
    H5::DataSpace space(H5S_SCALAR);
    H5::DataSet dataset = group.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space);
    dataset.write(&value, H5::PredType::NATIVE_DOUBLE);
}

void HDF5Writer::write_scalar(H5::Group& group, const std::string& name, int value) {
    H5::DataSpace space(H5S_SCALAR);
    H5::DataSet dataset = group.createDataSet(name, H5::PredType::NATIVE_INT, space);
    dataset.write(&value, H5::PredType::NATIVE_INT);
}

void HDF5Writer::write_scalar(H5::Group& group, const std::string& name, unsigned int value) {
    H5::DataSpace space(H5S_SCALAR);
    H5::DataSet dataset = group.createDataSet(name, H5::PredType::NATIVE_UINT, space);
    dataset.write(&value, H5::PredType::NATIVE_UINT);
}

void HDF5Writer::write_scalar(H5::Group& group, const std::string& name, bool value) {
    H5::DataSpace space(H5S_SCALAR);
    H5::DataSet dataset = group.createDataSet(name, H5::PredType::NATIVE_HBOOL, space);
    hbool_t hval = value ? 1 : 0;
    dataset.write(&hval, H5::PredType::NATIVE_HBOOL);
}

static void write_string_vector(H5::Group& group, const std::string& name, const std::vector<std::string>& data) {
    if (data.empty()) return;
    hsize_t dims[2] = {data.size(), 1};
    H5::DataSpace space(2, dims);
    H5::StrType str_type(H5::PredType::C_S1, H5T_VARIABLE);
    std::vector<const char*> ptrs;
    ptrs.reserve(data.size());
    for (const auto& s : data) ptrs.push_back(s.c_str());
    H5::DataSet ds = group.createDataSet(name, str_type, space);
    ds.write(ptrs.data(), str_type);
}

static void write_array_int(H5::Group& group, const std::string& name, const std::vector<int>& data) {
    if (data.empty()) return;
    hsize_t dims[1] = {data.size()};
    H5::DataSpace space(1, dims);
    H5::DataSet ds = group.createDataSet(name, H5::PredType::NATIVE_INT, space);
    ds.write(data.data(), H5::PredType::NATIVE_INT);
}

void HDF5Writer::write_string(H5::Group& group, const std::string& name, const std::string& value) {
    H5::StrType str_type(H5::PredType::C_S1, value.size() + 1);
    H5::DataSpace space(H5S_SCALAR);
    H5::DataSet dataset = group.createDataSet(name, str_type, space);
    dataset.write(value.c_str(), str_type);
}

void HDF5Writer::write_blob(H5::Group& group, const std::string& name, const std::string& data) {
    hsize_t dims[1] = {data.size()};
    H5::DataSpace space(1, dims);
    H5::DataSet dataset = group.createDataSet(name, H5::PredType::NATIVE_UCHAR, space);
    if (!data.empty()) dataset.write(data.data(), H5::PredType::NATIVE_UCHAR);
}

void HDF5Writer::write_array(H5::Group& group, const std::string& name, const std::vector<double>& data) {
    if (data.empty()) return;
    
    hsize_t dims[1] = {data.size()};
    H5::DataSpace space(1, dims);
    H5::DataSet dataset = group.createDataSet(name, H5::PredType::NATIVE_DOUBLE, space);
    dataset.write(data.data(), H5::PredType::NATIVE_DOUBLE);
}

static std::vector<std::string> collect_field_array_paths(const std::vector<config::DomainConfig>& domains) {
    std::vector<std::string> paths;
    for (const auto& dom : domains) {
        const auto& fields = dom.fields;
        if (!fields.legacy_field_array_file.empty()) {
            paths.push_back(fields.legacy_field_array_file);
        }
        for (const auto& term : fields.field_array_terms) {
            if (!term.file.empty()) {
                paths.push_back(term.file);
            }
        }
    }
    return paths;
}

static EmbeddedInput read_file_if_small(const std::string& path, size_t max_bytes) {
    if (path.empty()) return {{}, "not_configured"};
    std::error_code ec;
    const auto status = std::filesystem::status(path, ec);
    if (status.type() == std::filesystem::file_type::not_found) return {{}, "missing"};
    if (ec || !std::filesystem::is_regular_file(status)) return {{}, "read_error"};
    const auto file_size = std::filesystem::file_size(path, ec);
    if (ec) return {{}, "read_error"};
    if (file_size > max_bytes) return {{}, "skipped_size_limit"};
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) return {{}, "read_error"};
    std::streamsize size = in.tellg();
    if (size < 0) return {{}, "read_error"};
    if (static_cast<uintmax_t>(size) > max_bytes) return {{}, "skipped_size_limit"};
    in.seekg(0, std::ios::beg);
    std::string buffer(static_cast<size_t>(size), '\0');
    if (size && !in.read(buffer.data(), size)) return {{}, "read_error"};
    // Do not silently embed a prefix if the source grew during the read.
    if (in.peek() != std::char_traits<char>::eof() || in.bad()) return {{}, "read_error"};
    return {std::move(buffer), "embedded"};
}

void HDF5Writer::write_vec3(H5::Group& group, const std::string& name, const Vec3& vec) {
    std::vector<double> data = {vec.x, vec.y, vec.z};
    write_array(group, name, data);
}

void HDF5Writer::write_waveform_library(
    H5::Group& parent,
    const std::map<std::string, config::Waveform>& library
) {
    for (const auto& [name, waveform] : library) {
        write_waveform(parent, name, waveform);
    }
    log::Logger::hdf5()->debug("Wrote {} waveforms to library", library.size());
}

void HDF5Writer::write_waveform(
    H5::Group& parent,
    const std::string& name,
    const config::Waveform& waveform
) {
    H5::Group wf_group = parent.createGroup(name);
    
    std::visit([&](const auto& w) {
        using T = std::decay_t<decltype(w)>;
        
        if constexpr (std::is_same_v<T, config::ConstantWaveform>) {
            write_string(wf_group, "type", "constant");
            write_scalar(wf_group, "value", w.value);
        }
        else if constexpr (std::is_same_v<T, config::LinearWaveform>) {
            write_string(wf_group, "type", "linear");
            write_scalar(wf_group, "start_value", w.start_value);
            write_scalar(wf_group, "end_value", w.end_value);
            write_scalar(wf_group, "start_time_s", w.start_time_s);
            write_scalar(wf_group, "end_time_s", w.end_time_s);
            write_scalar(wf_group, "clamp", w.clamp);
        }
        else if constexpr (std::is_same_v<T, config::QuadraticWaveform>) {
            write_string(wf_group, "type", "quadratic");
            write_scalar(wf_group, "a", w.a);
            write_scalar(wf_group, "b", w.b);
            write_scalar(wf_group, "c", w.c);
            write_scalar(wf_group, "start_time_s", w.start_time_s);
            write_scalar(wf_group, "end_time_s", w.end_time_s);
        }
        else if constexpr (std::is_same_v<T, config::ExponentialWaveform>) {
            write_string(wf_group, "type", "exponential");
            write_scalar(wf_group, "offset", w.offset);
            write_scalar(wf_group, "amplitude", w.amplitude);
            write_scalar(wf_group, "rate_per_s", w.rate_per_s);
            write_scalar(wf_group, "start_time_s", w.start_time_s);
            write_scalar(wf_group, "end_time_s", w.end_time_s);
            write_scalar(wf_group, "clamp", w.clamp);
        }
        else if constexpr (std::is_same_v<T, config::SinusoidalWaveform>) {
            write_string(wf_group, "type", "sinusoidal");
            write_scalar(wf_group, "offset", w.offset);
            write_scalar(wf_group, "amplitude", w.amplitude);
            write_scalar(wf_group, "frequency_Hz", w.frequency_Hz);
            write_scalar(wf_group, "phase_rad", w.phase_rad);
        }
        else if constexpr (std::is_same_v<T, config::PWMWaveform>) {
            write_string(wf_group, "type", "pwm");
            write_scalar(wf_group, "low_value", w.low_value);
            write_scalar(wf_group, "high_value", w.high_value);
            write_scalar(wf_group, "frequency_Hz", w.frequency_Hz);
            write_scalar(wf_group, "duty_cycle", w.duty_cycle);
            write_scalar(wf_group, "phase_rad", w.phase_rad);
            write_scalar(wf_group, "start_time_s", w.start_time_s);
            write_scalar(wf_group, "end_time_s", w.end_time_s);
            write_scalar(wf_group, "clamp", w.clamp);
        }
        else if constexpr (std::is_same_v<T, config::PulsedWaveform>) {
            write_string(wf_group, "type", "pulsed");
            write_scalar(wf_group, "low_value", w.low_value);
            write_scalar(wf_group, "high_value", w.high_value);
            write_scalar(wf_group, "pulse_start_s", w.pulse_start_s);
            write_scalar(wf_group, "pulse_width_s", w.pulse_width_s);
        }
        else if constexpr (std::is_same_v<T, config::ArbitraryWaveform>) {
            write_string(wf_group, "type", "arbitrary");
            write_array(wf_group, "times_s", w.times_s);
            write_array(wf_group, "values", w.values);
            std::string interp_str;
            switch (w.interp) {
                case config::ArbitraryWaveform::Interpolation::Linear: interp_str = "linear"; break;
                case config::ArbitraryWaveform::Interpolation::Step: interp_str = "step"; break;
                case config::ArbitraryWaveform::Interpolation::Cubic: interp_str = "cubic"; break;
            }
            write_string(wf_group, "interpolation", interp_str);
        }
    }, waveform.data);
}

} // namespace ICARION::io
