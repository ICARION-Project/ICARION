// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @brief Integration tests for HDF5Writer v2
 * 
 * Tests the complete HDF5 v2.0 output format with FullConfig.
 * Verifies file structure, metadata writing, trajectory appending, and finalization.
 */

#include "../helpers/TemporaryDirectory.h"
#include "../helpers/Hdf5TestUtils.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "core/io/hdf5Writer.h"
#include "core/config/types/FullConfig.h"
#include "core/config/loader/ConfigLoader.h"
#include "core/config/loader/OutputConfigLoader.h"
#include "core/types/IonState.h"
#include "core/types/IonEnsemble.h"
#include "core/physics/collisions/ICollisionHandler.h"
#include <H5Cpp.h>
#include <filesystem>
#include <fstream>
#include <atomic>
#include <chrono>
#include <limits>
#include <cstdlib>
#include <optional>
#include "core/utils/hash.h"

using namespace ICARION;
using Catch::Approx;

namespace {
    struct EmbedEnvironment {
        std::optional<std::string> previous;
        explicit EmbedEnvironment(const char* value) {
            if (const char* old = std::getenv("ICARION_HDF5_MAX_EMBED_BYTES")) previous = old;
            set(value);
        }
        static void set(const char* value) {
#ifdef _WIN32
            _putenv_s("ICARION_HDF5_MAX_EMBED_BYTES", value ? value : "");
#else
            if (value) setenv("ICARION_HDF5_MAX_EMBED_BYTES", value, 1);
            else unsetenv("ICARION_HDF5_MAX_EMBED_BYTES");
#endif
        }
        ~EmbedEnvironment() { set(previous ? previous->c_str() : nullptr); }
    };

    std::string read_text(H5::H5File& file, const std::string& path) {
        auto ds = file.openDataSet(path);
        std::string text;
        text = ICARION::tests::read_hdf5_string(ds);
        return text;
    }
    std::string get_test_file() {
        static std::atomic<unsigned long long> sequence{0};
        const auto unique = std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count()) + "_" +
            std::to_string(sequence.fetch_add(1));
        return (std::filesystem::temp_directory_path() / ("test_hdf5_v2_" + unique + ".h5")).string();
    }
    
    config::FullConfig create_minimal_config() {
        config::FullConfig cfg;
        
        // Simulation
        cfg.simulation.dt_s = 1e-9;
        cfg.simulation.total_time_s = 1e-6;
        cfg.simulation.total_steps = 1000;
        cfg.simulation.write_interval = 100;
        cfg.simulation.rng_seed = 42;
        cfg.simulation.integrator = "RK4";
        cfg.simulation.enable_gpu = false;
        
        // Physics
        cfg.physics.collision_model = config::CollisionModel::GRHSS;
        cfg.physics.collision_model_input_token = "GR-HSS";
        cfg.physics.enable_reactions = false;
        cfg.physics.enable_space_charge = false;
        
        // Output
        cfg.output.trajectory_file = "test.h5";
        cfg.output.folder = "./output";
        
        // Species
        config::SpeciesProperties h3o;
        h3o.id = "H3O+";
        h3o.mass_amu = 19.02;
        h3o.charge = 1;
        h3o.mobility_cm2Vs = 2.8e-4;
        h3o.CCS_A2 = 110.0;
        h3o.convert_to_SI();  // Convert to SI units
        cfg.species_db.species["H3O+"] = h3o;
        
        config::SpeciesProperties no2;
        no2.id = "NO2+";
        no2.mass_amu = 46.0;
        no2.charge = 1;
        no2.mobility_cm2Vs = 2.5e-4;
        no2.CCS_A2 = 120.0;
        no2.convert_to_SI();
        cfg.species_db.species["NO2+"] = no2;
        
        // Domain
        config::DomainConfig domain;
        domain.name = "test_domain";
        domain.instrument = config::Instrument::IMS;
        domain.solver = config::SolverType::RK4;
        domain.domain_index = 0;
        domain.geometry.length_m = 0.1;
        domain.geometry.radius_m = 0.01;
        domain.environment.pressure_Pa = 200.0;
        domain.environment.temperature_K = 300.0;
        domain.environment.gas_species = "N2";
        cfg.domains.push_back(domain);
        
        return cfg;
    }
    
    std::vector<core::IonState> create_test_ions() {
        std::vector<core::IonState> ions;
        
        for (int i = 0; i < 10; ++i) {
            core::IonState ion;
            ion.species_id = (i % 2 == 0) ? "H3O+" : "NO2+";
            ion.pos = core::Vec3(0.001 * i, 0.0001 * i, 0);
            ion.vel = core::Vec3(100, 10, 0);
            ion.mass_kg = (i % 2 == 0) ? 19.02 * 1.66e-27 : 46.0 * 1.66e-27;
            ion.ion_charge_C = 1.602e-19;
            ion.birth_time_s = 0.0;
            ion.current_domain_index = 0;
            ion.active = true;
            ions.push_back(ion);
        }
        
        return ions;
    }

    core::IonEnsemble to_ensemble(const std::vector<core::IonState>& ions) {
        return core::IonEnsemble::from_legacy(ions);
    }
}

TEST_CASE("HDF5 energy batches reject incomplete or nonfinite diagnostic rows", "[hdf5][io][energy]") {
    const auto path = get_test_file();
    auto config = create_minimal_config();
    config.output.space_charge_energy = true; // Writer contract test; no physics run.
    const auto ions = core::IonEnsemble::from_legacy(create_test_ions());
    io::HDF5Writer::create_file(path, config, ions, "test", "test");
    const std::vector<double> xyz(3*ions.size(), 0);
    const std::vector<int> domains(ions.size(), 0);
    const std::vector<std::uint32_t> species(ions.size(), 0);
    auto append = [&](const std::vector<physics::SpaceChargeEnergy>& energy) {
        io::HDF5Writer::append_trajectory_batch_flat(path, {0.0}, ions.size(), xyz, xyz,
            domains, species, ions.species_pool(), {}, energy);
    };
    REQUIRE_THROWS_AS(append({}), std::invalid_argument);
    REQUIRE_THROWS_AS(append({{}, {}}), std::invalid_argument);
    physics::SpaceChargeEnergy invalid;
    invalid.kinetic_J = std::numeric_limits<double>::quiet_NaN();
    REQUIRE_THROWS_AS(append({invalid}), std::invalid_argument);
    REQUIRE_THROWS_AS(io::HDF5Writer::append_trajectory(path, 0, ions), std::invalid_argument);
    REQUIRE_THROWS_AS(io::HDF5Writer::append_trajectory_batch(path, {0}, {ions}), std::invalid_argument);
    {
        H5::H5File file(path, H5F_ACC_RDONLY);
        CHECK_FALSE(file.openGroup("/trajectory").nameExists("time"));
    }
    REQUIRE_NOTHROW(append({{1.0, 2.0, -0.5, 1}}));
    {
        H5::H5File file(path, H5F_ACC_RDONLY);
        double subtotal = 0;
        file.openDataSet("/trajectory/kinetic_plus_sc_energy_J").read(&subtotal, H5::PredType::NATIVE_DOUBLE);
        CHECK(subtotal == Approx(2.5));
    }
    std::filesystem::remove(path);
}

TEST_CASE("HDF5 library is available and functional", "[hdf5][io][smoke]") {
    std::string test_file = ICARION::tests::temporary_path("test_hdf5_smoke.h5");
    
    if (std::filesystem::exists(test_file)) {
        std::filesystem::remove(test_file);
    }
    
    // Create file with basic structure
    {
        H5::H5File file(test_file, H5F_ACC_TRUNC);
        H5::Group group = file.createGroup("/test_group");
        
        // Write integer dataset
        hsize_t dims[1] = {5};
        H5::DataSpace dataspace(1, dims);
        H5::DataSet dataset = group.createDataSet("test_data", 
                                                   H5::PredType::NATIVE_INT, 
                                                   dataspace);
        int data[5] = {1, 2, 3, 4, 5};
        dataset.write(data, H5::PredType::NATIVE_INT);
        
        dataset.close();
        group.close();
        file.close();
    }
    
    REQUIRE(std::filesystem::exists(test_file));
    
    // Verify read-back
    {
        H5::H5File file(test_file, H5F_ACC_RDONLY);
        REQUIRE(file.nameExists("/test_group"));
        REQUIRE(file.nameExists("/test_group/test_data"));
        
        H5::Group group = file.openGroup("/test_group");
        H5::DataSet dataset = group.openDataSet("test_data");
        
        int read_data[5];
        dataset.read(read_data, H5::PredType::NATIVE_INT);
        
        REQUIRE(read_data[0] == 1);
        REQUIRE(read_data[2] == 3);
        REQUIRE(read_data[4] == 5);
        
        dataset.close();
        group.close();
        file.close();
    }
    
    // Cleanup
    std::filesystem::remove(test_file);
}

TEST_CASE("HDF5Writer v2 creates correct file structure", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    
    // Create file with metadata
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    io::HDF5Writer::create_file(test_file, config, ensemble, "test_git_hash", "gcc 11.4.0 -O3");
    
    REQUIRE(std::filesystem::exists(test_file));
    
    // Verify structure
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    
    // Check main groups
    REQUIRE(file.nameExists("/metadata"));
    REQUIRE(file.nameExists("/metadata/config"));
    REQUIRE_FALSE(file.nameExists("/metadata/annotations"));
    REQUIRE(file.nameExists("/metadata/reproducibility"));
    REQUIRE(file.nameExists("/metadata/system"));
    REQUIRE(file.nameExists("/metadata/species"));
    REQUIRE(file.nameExists("/trajectory"));
    REQUIRE(file.nameExists("/ions"));
    REQUIRE(file.nameExists("/domains"));
    REQUIRE(file.nameExists("/domains/domain_0"));
    
    file.close();
}

TEST_CASE("HDF5Writer writes optional user annotation", "[hdf5][io][annotation]") {
    const std::string test_file = get_test_file();
    const std::string other_file = get_test_file();
    auto config = create_minimal_config();
    config.user_annotation = io::resolve_inline_annotation("simulation note\nline two");
    io::HDF5Writer::create_file(test_file, config, to_ensemble(create_test_ions()), "test", "test");
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    REQUIRE(file.nameExists("/metadata/annotations/note"));
    auto metadata = file.openGroup("/metadata");
    const auto annotation = io::read_annotation_hdf5(metadata);
    REQUIRE(annotation.note == "simulation note\nline two");
    REQUIRE(annotation.source == "inline");
    metadata.close();
    file.close();
    auto other_config = create_minimal_config();
    other_config.user_annotation = io::resolve_inline_annotation("different context");
    const auto ensemble = to_ensemble(create_test_ions());
    io::HDF5Writer::create_file(other_file, other_config, ensemble, "test", "test");
    io::HDF5Writer::append_trajectory(test_file, 0.0, ensemble);
    io::HDF5Writer::append_trajectory(other_file, 0.0, ensemble);
    H5::H5File first(test_file, H5F_ACC_RDONLY), second(other_file, H5F_ACC_RDONLY);
    std::vector<double> first_positions(ensemble.size() * 3), second_positions(ensemble.size() * 3);
    first.openDataSet("/trajectory/positions").read(first_positions.data(), H5::PredType::NATIVE_DOUBLE);
    second.openDataSet("/trajectory/positions").read(second_positions.data(), H5::PredType::NATIVE_DOUBLE);
    REQUIRE(first_positions == second_positions);
    first.close(); second.close();
    std::filesystem::remove(test_file);
    std::filesystem::remove(other_file);
}

TEST_CASE("HDF5Writer v2 writes simulation metadata correctly", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    
    io::HDF5Writer::create_file(test_file, config, ensemble, "abc123def", "gcc 11.4.0");
    
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    H5::Group cfg_group = file.openGroup("/metadata/config");
    
    // Check timestep
    H5::DataSet ds_dt = cfg_group.openDataSet("dt_s");
    double dt;
    ds_dt.read(&dt, H5::PredType::NATIVE_DOUBLE);
    REQUIRE(dt == Approx(1e-9));
    
    // Check total time
    H5::DataSet ds_time = cfg_group.openDataSet("total_time_s");
    double total_time;
    ds_time.read(&total_time, H5::PredType::NATIVE_DOUBLE);
    REQUIRE(total_time == Approx(1e-6));
    
    // Check integrator
    H5::DataSet ds_integ = cfg_group.openDataSet("integrator");
    H5::StrType str_type = ds_integ.getStrType();
    std::string integrator;
    integrator = ICARION::tests::read_hdf5_string(ds_integ);
    REQUIRE(integrator == "RK4");
    
    file.close();
}

TEST_CASE("FieldArray embedding is a strict opt-in", "[hdf5][config][embedding]") {
    Json::Value json(Json::objectValue);
    REQUIRE_FALSE(config::OutputConfigLoader::load(json).embed_field_arrays);
    for (bool value : {false, true}) {
        json["embed_field_arrays"] = value;
        REQUIRE(config::OutputConfigLoader::load(json).embed_field_arrays == value);
    }
    for (const auto& value : {Json::Value(), Json::Value(0), Json::Value(1),
                              Json::Value("false"), Json::Value(Json::arrayValue),
                              Json::Value(Json::objectValue)}) {
        json["embed_field_arrays"] = value;
        REQUIRE_THROWS_AS(config::OutputConfigLoader::load(json), std::runtime_error);
    }
}

TEST_CASE("HDF5Writer embedding limit enforces per-file boundaries", "[hdf5][io][embedding]") {
    const auto directory = std::filesystem::path(get_test_file() + "_inputs");
    std::filesystem::create_directory(directory);
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() { std::error_code ec; std::filesystem::remove_all(path, ec); }
    } cleanup{directory};
    auto cfg = create_minimal_config();
    cfg.output.embed_field_arrays = true;
    const auto ions = core::IonEnsemble::from_legacy(create_test_ions());
    for (const char* setting : {static_cast<const char*>(nullptr), "1024", "0"}) {
        EmbedEnvironment environment(setting);
        const size_t cap = setting ? std::stoull(setting) : std::numeric_limits<size_t>::max();
        for (size_t size : {size_t{0}, size_t{16}, size_t{1024}, size_t{1025}}) {
            const auto input = directory / "input";
            { std::ofstream stream(input, std::ios::binary); stream << std::string(size, 'x'); }
            cfg.config_file_path = input.string();
            cfg.species_database_path = input.string();
            cfg.reaction_database_path = input.string();
            cfg.domains[0].fields.legacy_field_array_file = input.string();
            const auto output = directory / "output.h5";
            io::HDF5Writer::create_file(output.string(), cfg, ions, "test", "test");
            H5::H5File file(output.string(), H5F_ACC_RDONLY);
            const std::string repro = "/metadata/reproducibility/";
            REQUIRE(file.nameExists(repro + "embed_max_bytes") == (setting != nullptr));
            if (setting) {
                unsigned long long actual = 0;
                auto ds = file.openDataSet(repro + "embed_max_bytes");
                REQUIRE(ds.getIntType().getSize() == 8);
                ds.read(&actual, H5::PredType::NATIVE_ULLONG);
                REQUIRE(actual == cap);
            }
            for (const auto& name : {"config_json", "species_db_json", "reaction_db_json", "field_arrays/blob_0"}) {
                const auto path = repro + "input_blobs/" + name;
                REQUIRE(read_text(file, path + "_status") == (size <= cap ? "embedded" : "skipped_size_limit"));
                REQUIRE(file.nameExists(path) == (size <= cap));
                if (size <= cap) {
                    if (std::string(name).starts_with("field_arrays")) {
                        auto ds = file.openDataSet(path);
                        REQUIRE(ds.getTypeClass() == H5T_INTEGER);
                        REQUIRE(ds.getSpace().getSimpleExtentNpoints() == static_cast<hssize_t>(size));
                        std::string actual(size, '\0');
                        if (size) ds.read(actual.data(), H5::PredType::NATIVE_UCHAR);
                        REQUIRE(actual == std::string(size, 'x'));
                    } else REQUIRE(read_text(file, path) == std::string(size, 'x'));
                }
            }
            for (const auto& name : {"config_sha256", "species_db_sha256", "reaction_db_sha256"}) {
                REQUIRE(read_text(file, repro + "input_hash/" + name) == utils::sha256_file(input.string()));
            }
        }
    }
}

TEST_CASE("HDF5Writer rejects invalid embedding limits before touching output", "[hdf5][io][embedding]") {
    const auto output = get_test_file();
    auto cfg = create_minimal_config();
    auto ions = core::IonEnsemble::from_legacy(create_test_ions());
    for (const char* value : {"-1", "garbage", "184467440737095516160", "1x", "+1", " 1", "1 "}) {
        EmbedEnvironment environment(value);
        REQUIRE_THROWS_AS(io::HDF5Writer::create_file(output, cfg, ions, "test", "test"), std::invalid_argument);
        REQUIRE_FALSE(std::filesystem::exists(output));
    }
#ifndef _WIN32
    EmbedEnvironment environment("");
    REQUIRE_THROWS_AS(io::HDF5Writer::create_file(output, cfg, ions, "test", "test"), std::invalid_argument);
#endif
}

TEST_CASE("HDF5Writer records missing and unreadable inputs and maximum size_t", "[hdf5][io][embedding]") {
    const auto maximum = std::to_string(std::numeric_limits<size_t>::max());
    EmbedEnvironment environment(maximum.c_str());
    const auto output = get_test_file();
    auto cfg = create_minimal_config();
    cfg.config_file_path = output + "_missing";
    cfg.resolved_config_json = "{}"; // Runtime snapshot remains available when its source disappears.
    // A directory is a deterministic unreadable-as-file input, also when tests run as root.
    cfg.species_database_path = std::filesystem::temp_directory_path().string();
    cfg.reaction_database_path.clear();
    auto ions = core::IonEnsemble::from_legacy(create_test_ions());
    io::HDF5Writer::create_file(output, cfg, ions, "test", "test");
    H5::H5File file(output, H5F_ACC_RDONLY);
    const std::string repro = "/metadata/reproducibility/";
    REQUIRE(read_text(file, repro + "input_blobs/config_json_status") == "missing");
    REQUIRE(read_text(file, repro + "input_blobs/species_db_json_status") == "read_error");
    REQUIRE(read_text(file, repro + "input_blobs/reaction_db_json_status") == "not_configured");
    for (const auto& name : {"config_sha256", "species_db_sha256", "reaction_db_sha256"})
        REQUIRE(read_text(file, repro + "input_hash/" + name) == "N/A");
    unsigned long long actual = 0;
    file.openDataSet(repro + "embed_max_bytes").read(&actual, H5::PredType::NATIVE_ULLONG);
    REQUIRE(actual == std::numeric_limits<size_t>::max());
    file.close();
    std::filesystem::remove(output);
}

TEST_CASE("HDF5Writer v2 writes reproducibility metadata", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    
    io::HDF5Writer::create_file(test_file, config, ensemble, "abc123def", "gcc 11.4.0");
    
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    H5::Group repro = file.openGroup("/metadata/reproducibility");
    
    // Check RNG seed
    H5::DataSet ds_seed = repro.openDataSet("global_seed");
    unsigned int seed;
    ds_seed.read(&seed, H5::PredType::NATIVE_UINT);
    REQUIRE(seed == 42);
    
    // Check git hash
    H5::DataSet ds_git = repro.openDataSet("git_hash");
    H5::StrType str_type = ds_git.getStrType();
    std::string git_hash;
    git_hash = ICARION::tests::read_hdf5_string(ds_git);
    REQUIRE(git_hash == "abc123def");
    
    file.close();
}

TEST_CASE("HDF5Writer records portable GR-HSS provenance", "[hdf5][io][gr-hss]") {
    const std::string test_file = get_test_file();
    auto config = create_minimal_config();
    config.physics.collision_model_input_token = "ehss";
    config.physics.collision_model_used_legacy_alias = true;
    const auto ensemble = core::IonEnsemble::from_legacy(create_test_ions());
    physics::CollisionProvenance provenance;
    provenance.canonical_model = "GR-HSS";
    provenance.execution_path = "online";
    provenance.backend = "cpu";
    provenance.cuda_requested = true;
    provenance.whole_handler_cpu_fallback_count = 1;
    provenance.contact_rule = "additive-vdw-earliest-single-contact-v1";
    provenance.orientation_sampler = "uniform-s2-shoemake-so3-v1";
    provenance.vdw_parameter_set_name = "mantina-2009";
    provenance.vdw_parameter_set_source = "builtin";
    provenance.vdw_parameter_set_canonical_json = "{\"radii\":{}}";
    provenance.vdw_parameter_set_sha256 = std::string(64, 'a');
    provenance.vdw_parameter_set_original_input = "{\"builtin\":true}";
    provenance.vdw_parameter_set_original_input_sha256 = std::string(64, 'b');
    provenance.geometries.push_back({
        "ion", "H3O+", "H3O+.json", "{\"sites\":[]}",
        std::string(64, 'c'), "{\"atoms\":[]}", std::string(64, 'd')});

    io::HDF5Writer::create_file(
        test_file, config, ensemble, "abc123", "test", &provenance);
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    const auto read_string = [&](const std::string& path) {
        auto dataset = file.openDataSet(path);
        auto type = dataset.getStrType();
        std::string value;
        value = ICARION::tests::read_hdf5_string(dataset);
        return value;
    };
    REQUIRE(read_string("/metadata/reproducibility/collision_model/canonical_model") == "GR-HSS");
    REQUIRE(read_string("/metadata/reproducibility/collision_model/input_token") == "ehss");
    REQUIRE(read_string("/metadata/reproducibility/collision_model/execution_path") == "online");
    REQUIRE(read_string("/metadata/reproducibility/collision_model/backend") == "cpu");
    REQUIRE(read_string("/metadata/reproducibility/collision_model/geometries/geometry_0/source_label") == "H3O+.json");
    REQUIRE(read_string("/metadata/reproducibility/collision_model/vdw_parameter_set/physical_sha256") == std::string(64, 'a'));
    REQUIRE_FALSE(read_string("/metadata/reproducibility/collision_model/geometries/geometry_0/source_label").starts_with("/"));
    file.close();
    std::filesystem::remove(test_file);
}

TEST_CASE("HDF5Writer v2 writes species metadata in tabular format", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    
    io::HDF5Writer::create_file(test_file, config, ensemble, "test", "test");
    
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    H5::Group species_group = file.openGroup("/metadata/species");
    
    // Check names dataset
    H5::DataSet ds_names = species_group.openDataSet("names");
    H5::DataSpace space = ds_names.getSpace();
    hsize_t dims[1];
    space.getSimpleExtentDims(dims);
    REQUIRE(dims[0] == 2);  // H3O+ and NO2+
    
    // Check mass dataset
    H5::DataSet ds_mass = species_group.openDataSet("mass_kg");
    space = ds_mass.getSpace();
    space.getSimpleExtentDims(dims);
    REQUIRE(dims[0] == 2);
    
    std::vector<double> masses(2);
    ds_mass.read(masses.data(), H5::PredType::NATIVE_DOUBLE);
    REQUIRE(masses[0] > 0.0);
    REQUIRE(masses[1] > 0.0);
    
    file.close();
}

TEST_CASE("HDF5Writer v2 writes domain configuration", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    
    io::HDF5Writer::create_file(test_file, config, ensemble, "test", "test");
    
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    H5::Group domain = file.openGroup("/domains/domain_0");
    
    // Check domain name
    H5::DataSet ds_name = domain.openDataSet("name");
    H5::StrType str_type = ds_name.getStrType();
    std::string name;
    name = ICARION::tests::read_hdf5_string(ds_name);
    REQUIRE(name == "test_domain");
    
    // Check geometry group exists
    REQUIRE(file.nameExists("/domains/domain_0/geometry"));
    H5::Group geom = domain.openGroup("geometry");
    
    H5::DataSet ds_length = geom.openDataSet("length_m");
    double length;
    ds_length.read(&length, H5::PredType::NATIVE_DOUBLE);
    REQUIRE(length == Approx(0.1));
    
    file.close();
}

TEST_CASE("HDF5Writer v2 writes ion initial conditions", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    
    io::HDF5Writer::create_file(test_file, config, ensemble, "test", "test");
    
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    H5::Group ion_group = file.openGroup("/ions");
    
    // Check number of ions
    H5::DataSet ds_species = ion_group.openDataSet("initial_species_id");
    H5::DataSpace space = ds_species.getSpace();
    hsize_t dims[1];
    space.getSimpleExtentDims(dims);
    REQUIRE(dims[0] == 10);
    
    // Check position data
    H5::DataSet ds_pos_x = ion_group.openDataSet("initial_pos_x");
    space = ds_pos_x.getSpace();
    space.getSimpleExtentDims(dims);
    REQUIRE(dims[0] == 10);
    
    std::vector<double> pos_x(10);
    ds_pos_x.read(pos_x.data(), H5::PredType::NATIVE_DOUBLE);
    REQUIRE(pos_x[0] == Approx(0.0));
    REQUIRE(pos_x[9] == Approx(0.009));
    
    file.close();
}

TEST_CASE("HDF5Writer v2 appends trajectory data correctly", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    
    io::HDF5Writer::create_file(test_file, config, ensemble, "test", "test");
    
    // Append first timestep
    for (auto& ion : ions) {
        ion.pos.x += 0.0001;
        ion.vel.x += 1.0;
    }
    io::HDF5Writer::append_trajectory(test_file, 0.0, to_ensemble(ions));
    
    // Append second timestep
    for (auto& ion : ions) {
        ion.pos.x += 0.0001;
        ion.vel.x += 1.0;
    }
    io::HDF5Writer::append_trajectory(test_file, 1e-9, to_ensemble(ions));
    
    // Append third timestep
    for (auto& ion : ions) {
        ion.pos.x += 0.0001;
        ion.vel.x += 1.0;
    }
    io::HDF5Writer::append_trajectory(test_file, 2e-9, to_ensemble(ions));
    
    // Verify trajectory data
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    H5::Group traj = file.openGroup("/trajectory");
    
    // Check time array
    H5::DataSet ds_time = traj.openDataSet("time");
    H5::DataSpace space = ds_time.getSpace();
    hsize_t dims[1];
    space.getSimpleExtentDims(dims);
    REQUIRE(dims[0] == 3);  // 3 timesteps
    
    std::vector<double> times(3);
    ds_time.read(times.data(), H5::PredType::NATIVE_DOUBLE);
    REQUIRE(times[0] == Approx(0.0));
    REQUIRE(times[1] == Approx(1e-9));
    REQUIRE(times[2] == Approx(2e-9));
    
    // Check positions array [T × N × 3]
    H5::DataSet ds_pos = traj.openDataSet("positions");
    space = ds_pos.getSpace();
    hsize_t pos_dims[3];
    space.getSimpleExtentDims(pos_dims);
    REQUIRE(pos_dims[0] == 3);   // 3 timesteps
    REQUIRE(pos_dims[1] == 10);  // 10 ions
    REQUIRE(pos_dims[2] == 3);   // x,y,z
    
    // Check velocities array [T × N × 3]
    H5::DataSet ds_vel = traj.openDataSet("velocities");
    space = ds_vel.getSpace();
    hsize_t vel_dims[3];
    space.getSimpleExtentDims(vel_dims);
    REQUIRE(vel_dims[0] == 3);
    REQUIRE(vel_dims[1] == 10);
    REQUIRE(vel_dims[2] == 3);
    
    file.close();
}

TEST_CASE("HDF5Writer v2 finalization writes completion metadata", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    
    io::HDF5Writer::create_file(test_file, config, ensemble, "test", "test");
    
    // Simulate some trajectory steps
    io::HDF5Writer::append_trajectory(test_file, 0.0, to_ensemble(ions));
    io::HDF5Writer::append_trajectory(test_file, 1e-9, to_ensemble(ions));
    
    // Finalize
    io::HDF5Writer::finalize(test_file, true, 2e-9, 8);
    
    // Verify completion metadata
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    REQUIRE(file.nameExists("/metadata/completion"));
    
    H5::Group completion = file.openGroup("/metadata/completion");
    
    // Check success flag
    H5::DataSet ds_success = completion.openDataSet("success");
    hbool_t success;
    ds_success.read(&success, H5::PredType::NATIVE_HBOOL);
    REQUIRE(success);
    
    // Check final time
    H5::DataSet ds_time = completion.openDataSet("final_time_s");
    double final_time;
    ds_time.read(&final_time, H5::PredType::NATIVE_DOUBLE);
    REQUIRE(final_time == Approx(2e-9));
    
    // Check active ions
    H5::DataSet ds_active = completion.openDataSet("active_ions");
    int active;
    ds_active.read(&active, H5::PredType::NATIVE_INT);
    REQUIRE(active == 8);
    
    file.close();
}

TEST_CASE("HDF5Writer v2 handles empty reaction database", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    
    // reactions vector is already empty by default
    REQUIRE(config.reaction_db.reactions.empty());
    
    // Should not crash when writing empty reactions
    REQUIRE_NOTHROW(io::HDF5Writer::create_file(test_file, config, to_ensemble(ions), "test", "test"));
    
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    // Reactions group should still exist but be empty
    // (Implementation detail - may or may not create group for empty database)
    file.close();
}

TEST_CASE("HDF5Writer v2 writes reaction metadata correctly", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    
    // Enable reactions and add test reaction
    config.physics.enable_reactions = true;
    
    config::Reaction rxn;
    rxn.id = "charge_transfer_1";
    rxn.reactant = "H3O+";
    rxn.product = "NO2+";
    rxn.rate_constant = 1.5e-15;
    rxn.order_terms.push_back({"neutral", 1, -1.0});
    config.reaction_db.reactions.push_back(rxn);
    
    io::HDF5Writer::create_file(test_file, config, to_ensemble(ions), "test", "test");
    
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    
    // Check reactions metadata exists
    REQUIRE(file.nameExists("/metadata/reactions"));
    H5::Group rxn_group = file.openGroup("/metadata/reactions");
    
    // Check reaction ID
    H5::DataSet ds_ids = rxn_group.openDataSet("id");
    H5::DataSpace space = ds_ids.getSpace();
    hsize_t dims[1];
    space.getSimpleExtentDims(dims);
    REQUIRE(dims[0] == 1);  // 1 reaction
    
    // Check rate constant (stored with units in the name)
    H5::DataSet ds_rate = rxn_group.openDataSet("rate_constant_m3s");
    std::vector<double> rates(1);
    ds_rate.read(rates.data(), H5::PredType::NATIVE_DOUBLE);
    REQUIRE(rates[0] == Approx(1.5e-15));
    
    file.close();
}

TEST_CASE("HDF5Writer v2 writes multiple domains correctly", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    
    // Add second domain
    config::DomainConfig domain2;
    domain2.name = "drift_region_2";
    domain2.instrument = config::Instrument::TOF;
    domain2.solver = config::SolverType::RK45;
    domain2.domain_index = 1;
    domain2.geometry.length_m = 0.2;
    domain2.geometry.radius_m = 0.015;
    domain2.environment.pressure_Pa = 100.0;
    domain2.environment.temperature_K = 320.0;
    domain2.environment.gas_species = "He";
    config.domains.push_back(domain2);
    
    // Add third domain
    config::DomainConfig domain3;
    domain3.name = "detector";
    domain3.instrument = config::Instrument::NoFixedInstrument;
    domain3.solver = config::SolverType::RK4;
    domain3.domain_index = 2;
    domain3.geometry.length_m = 0.05;
    domain3.geometry.radius_m = 0.02;
    domain3.environment.pressure_Pa = 1e-3;
    domain3.environment.temperature_K = 300.0;
    domain3.environment.gas_species = "Vacuum";
    config.domains.push_back(domain3);
    
    io::HDF5Writer::create_file(test_file, config, to_ensemble(ions), "test", "test");
    
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    
    // Check all domain groups exist
    REQUIRE(file.nameExists("/domains/domain_0"));
    REQUIRE(file.nameExists("/domains/domain_1"));
    REQUIRE(file.nameExists("/domains/domain_2"));
    
    // Verify domain 1 details
    H5::Group dom1 = file.openGroup("/domains/domain_1");
    H5::DataSet ds_name = dom1.openDataSet("name");
    H5::StrType str_type = ds_name.getStrType();
    std::string name;
    name = ICARION::tests::read_hdf5_string(ds_name);
    REQUIRE(name == "drift_region_2");
    
    H5::DataSet ds_instr = dom1.openDataSet("instrument");
    std::string instrument;
    instrument = ICARION::tests::read_hdf5_string(ds_instr);
    REQUIRE(instrument == "TOF");
    
    // Verify domain 2 geometry
    H5::Group dom2 = file.openGroup("/domains/domain_2");
    H5::Group geom2 = dom2.openGroup("geometry");
    H5::DataSet ds_length = geom2.openDataSet("length_m");
    double length;
    ds_length.read(&length, H5::PredType::NATIVE_DOUBLE);
    REQUIRE(length == Approx(0.05));
    
    file.close();
}

TEST_CASE("HDF5Writer v2 writes system metadata correctly", "[hdf5][io]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    auto ions = create_test_ions();
    
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    io::HDF5Writer::create_file(test_file, config, ensemble, "abc123", "gcc 11.4.0");
    
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    H5::Group system = file.openGroup("/metadata/system");
    
    // Check hostname exists
    REQUIRE(file.nameExists("/metadata/system/hostname"));
    H5::DataSet ds_host = system.openDataSet("hostname");
    H5::StrType str_type = ds_host.getStrType();
    std::string hostname;
    hostname = ICARION::tests::read_hdf5_string(ds_host);
    REQUIRE(hostname.length() > 0);
    
    // Check OS information exists
    REQUIRE(file.nameExists("/metadata/system/os"));
#ifdef __linux__
    REQUIRE(file.nameExists("/metadata/system/cpu_model"));
#endif
    if (file.nameExists("/metadata/system/cpu_model")) {
        REQUIRE_FALSE(ICARION::tests::read_hdf5_string(
            file.openDataSet("/metadata/system/cpu_model")).empty());
    }
    
    file.close();
}

TEST_CASE("HDF5Writer v2 handles large ion ensembles", "[hdf5][io][performance]") {
    std::string test_file = get_test_file();
    auto config = create_minimal_config();
    
    // Create large ensemble (1000 ions)
    std::vector<core::IonState> ions;
    ions.reserve(1000);
    
    for (int i = 0; i < 1000; ++i) {
        core::IonState ion;
        ion.species_id = (i % 3 == 0) ? "H3O+" : "NO2+";
        ion.pos = core::Vec3(0.001 * i, 0.0001 * i, 0.00001 * i);
        ion.vel = core::Vec3(100 + i * 0.1, 10, 0);
        ion.mass_kg = 19.02 * 1.66e-27;
        ion.ion_charge_C = 1.602e-19;
        ion.birth_time_s = 0.0;
        ion.current_domain_index = 0;
        ion.active = true;
        ions.push_back(ion);
    }
    
    // Should handle large ensemble without issues
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    REQUIRE_NOTHROW(io::HDF5Writer::create_file(test_file, config, ensemble, "test", "test"));
    
    // Append trajectory snapshots
    for (int step = 0; step < 5; ++step) {
        for (auto& ion : ions) {
            ion.pos.x += 0.0001;
        }
        REQUIRE_NOTHROW(io::HDF5Writer::append_trajectory(test_file, step * 1e-9, to_ensemble(ions)));
    }
    
    // Verify data integrity
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    H5::Group traj = file.openGroup("/trajectory");
    
    H5::DataSet ds_pos = traj.openDataSet("positions");
    H5::DataSpace space = ds_pos.getSpace();
    hsize_t dims[3];
    space.getSimpleExtentDims(dims);
    REQUIRE(dims[0] == 5);     // 5 timesteps
    REQUIRE(dims[1] == 1000);  // 1000 ions
    REQUIRE(dims[2] == 3);     // x,y,z
    
    file.close();
}

TEST_CASE("HDF5Writer v2 SHA256 hashing with ConfigLoader integration", "[hdf5][io][integration][hash]") {
    std::string test_file = get_test_file();
    
    // Create a real config file
    std::string config_path = ICARION::tests::temporary_path("test_sha256_config.json");
    // Create a simple ion cloud file first
    std::string ion_cloud_path = ICARION::tests::temporary_path("test_ion_cloud.json");
    std::ofstream ion_file(ion_cloud_path);
    ion_file << R"({"ions": [
        {"species": "test", "mass": 100, "charge": 1, "pos": [0,0,0], "vel": [0,0,0]}
    ]})";
    ion_file.close();
    
    std::ofstream ofs(config_path);
    ofs << R"({
        "simulation": {"dt_s": 1e-9, "total_time_s": 1e-6, "integrator": "RK4", "write_interval": 100},
        "physics": {"collision_model": "NoCollisions"},
        "output": {"folder": "./output", "trajectory_file": "test.h5"},
        "ions": {"from_file": "test_ion_cloud.json"},
        "domains": [{
            "name": "test_domain",
            "domain_index": 0,
            "instrument": "IMS",
            "solver": "rk45",
            "geometry": {"length_m": 0.1, "radius_m": 0.01},
            "environment": {"pressure_Pa": 101325.0, "temperature_K": 300.0, "gas_species": "He"},
            "fields": {"dc": {"axial_V": 0.0}}
        }]
    })";
    ofs.close();
    
    // Load config via ConfigLoader (should set config_file_path)
    auto config = config::ConfigLoader::load(config_path);
    
    // Verify config_file_path is set
    REQUIRE(!config.config_file_path.empty());
    REQUIRE(std::filesystem::exists(config.config_file_path));
    
    // Create test ions
    auto ions = create_test_ions();
    
    // Create HDF5 file with SHA256 hashing
    auto ensemble = core::IonEnsemble::from_legacy(ions);
    io::HDF5Writer::create_file(test_file, config, ensemble, "abc123", "gcc 11.4.0");
    
    // Open and verify SHA256 hash was written
    H5::H5File file(test_file, H5F_ACC_RDONLY);
    H5::Group hash_group = file.openGroup("/metadata/reproducibility/input_hash");
    
    // Read SHA256 hash
    H5::DataSet ds_hash = hash_group.openDataSet("config_sha256");
    H5::StrType str_type = ds_hash.getStrType();
    std::string stored_hash;
    stored_hash = ICARION::tests::read_hdf5_string(ds_hash);
    
    // Should NOT be "N/A" or "ERROR" (should be actual hash)
    REQUIRE(stored_hash != "N/A");
    REQUIRE(stored_hash != "ERROR");
    
    // Should be valid SHA256 (64 hex characters)
    REQUIRE(stored_hash.length() == 64);
    REQUIRE(stored_hash.find_first_not_of("0123456789abcdef") == std::string::npos);
    
    file.close();
    
    // Cleanup
    std::filesystem::remove(config_path);
    std::filesystem::remove(ion_cloud_path);
}

TEST_CASE("Flat trajectory output preserves the authoritative species pool across batches", "[hdf5][species]") {
    const auto path = get_test_file();
    const auto cfg = create_minimal_config();
    auto ions = to_ensemble(create_test_ions());
    ions.prepopulate_species_pool({"reaction_product_only"});
    const auto* pool = ions.species_pool();
    const auto product_index = static_cast<std::uint32_t>(pool->size() - 1);
    io::HDF5Writer::create_file(path, cfg, ions, "test", "test");
    const std::vector<double> xyz(3 * ions.size(), 0.0);
    const std::vector<int> domains(ions.size(), 0);
    const std::vector<std::uint32_t> indices(ions.size(), product_index);
    for (double t : {0.0, 1.0})
        io::HDF5Writer::append_trajectory_batch_flat(path, {t}, ions.size(), xyz, xyz,
                                                   domains, indices, pool);
    {
        H5::H5File file(path, H5F_ACC_RDONLY);
        auto dataset = file.openDataSet("/trajectory/species_pool");
        hsize_t dims[2];
        dataset.getSpace().getSimpleExtentDims(dims);
        REQUIRE(dims[0] == pool->size());
        REQUIRE(dims[1] == 1);
        std::vector<char*> names(pool->size(), nullptr);
        dataset.read(names.data(), dataset.getStrType());
        CHECK(std::string(names[product_index]) == "reaction_product_only");
        for (auto* name : names) H5free_memory(name);
        CHECK(file.openDataSet("/trajectory/time").getSpace().getSimpleExtentNpoints() == 2);
    }
    std::filesystem::remove(path);
}

TEST_CASE("Reaction metadata distinguishes order units and independent rate models", "[hdf5][reactions]") {
    const auto path = get_test_file();
    auto cfg = create_minimal_config();
    cfg.physics.enable_reactions = true;
    for (int order = 0; order != 3; ++order) {
        config::Reaction rxn;
        rxn.id = "order_" + std::to_string(order);
        rxn.reactant = "H3O+";
        rxn.product = "NO2+";
        rxn.rate_constant = 1.5e-15;
        if (order) rxn.order_terms.push_back({"neutral", order, -1.0});
        cfg.reaction_db.reactions.push_back(rxn);
    }
    auto reverse = cfg.reaction_db.reactions.front();
    reverse.id = "dynamic_reverse";
    reverse.reverse_dynamic_from_equilibrium = true;
    reverse.rate_constant = 1e-30;
    cfg.reaction_db.reactions.push_back(reverse);
    io::HDF5Writer::create_file(path, cfg, to_ensemble(create_test_ions()), "test", "test");
    {
        H5::H5File file(path, H5F_ACC_RDONLY);
        auto group = file.openGroup("/metadata/reactions");
        std::vector<double> legacy(4), base(4);
        group.openDataSet("rate_constant_m3s").read(legacy.data(), H5::PredType::NATIVE_DOUBLE);
        group.openDataSet("base_rate_constant").read(base.data(), H5::PredType::NATIVE_DOUBLE);
        CHECK(std::isnan(legacy[0]));
        CHECK(legacy[1] == Approx(1.5e-15));
        CHECK(std::isnan(legacy[2]));
        CHECK(std::isnan(legacy[3]));
        CHECK(base[0] == Approx(1.5e-15));
        CHECK(std::isnan(base[3]));
        std::vector<int> type(4);
        group.openDataSet("type").read(type.data(), H5::PredType::NATIVE_INT);
        CHECK(type == std::vector<int>{0, 2, 0, 0});
    }
    std::filesystem::remove(path);
}
