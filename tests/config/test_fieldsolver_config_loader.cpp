// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "fieldsolver/config/FieldSolverConfigBridge.h"
#include "fieldsolver/config/FieldSolverConfigLoader.h"
#include "core/utils/hash.h"

#include <filesystem>
#include <fstream>
#include <sstream>

using namespace ICARION::fieldsolver;
using Catch::Approx;

namespace {

Json::Value parse_json_string(const std::string& text) {
    Json::Value root;
    Json::CharReaderBuilder builder;
    std::string errors;
    std::istringstream stream(text);
    REQUIRE(Json::parseFromStream(builder, stream, &root, &errors));
    return root;
}

std::filesystem::path write_tmp_json(const std::string& filename, const std::string& content) {
    const auto path = std::filesystem::temp_directory_path() / filename;
    std::ofstream out(path);
    REQUIRE(out.is_open());
    out << content;
    return path;
}

std::string minimal_outputs_json() {
    return R"([
      {
        "id": "runtime_cartesian",
        "kind": "cartesian_field_array",
        "path": "fields/runtime_field.h5",
        "grid": {
          "x_min_m": -0.01,
          "x_max_m": 0.01,
          "nx": 3,
          "y_min_m": -0.01,
          "y_max_m": 0.01,
          "ny": 3,
          "z_min_m": 0.0,
          "z_max_m": 0.1,
          "nz": 3
        }
      },
      {
        "id": "rz_diagnostic",
        "kind": "rotational_symmetric_rz",
        "path": "fields/rz_diagnostic.h5"
      }
    ])";
}

} // namespace

TEST_CASE("FieldSolverConfigLoader parses inline rotational public config", "[fieldsolver][config]") {
    // Baseline standalone config: inline geometry, main-config boundaries, two output products.
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "rotational_symmetric_fd",
        "geometry": {
          "source": "inline",
          "type": "rotational_symmetric",
          "domain": {
            "r_min_m": 0.0,
            "r_max_m": 0.01,
            "z_min_m": 0.0,
            "z_max_m": 0.1
          },
          "electrodes": [
            {"id": "inlet", "region": "z_min"},
            {"id": "outlet", "region": "z_max"},
            {"id": "outer_wall", "region": "r_max"}
          ]
        },
        "boundaries": [
          {"target": "inlet", "type": "dirichlet", "potential_V": 100.0},
          {"target": "outlet", "type": "dirichlet", "potential_V": 0.0},
          {"target": "outer_wall", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0}
        ],
        "outputs": )" + minimal_outputs_json() + R"(,
        "numerics": {
          "tolerance": 1e-6,
          "max_iterations": 20000,
          "relaxation": 1.8,
          "grid": {"r_nodes": 129, "z_nodes": 513}
        }
      }
    })");

    auto config = FieldSolverConfigLoader::load_from_json(root);

    CHECK(config.backend == PublicFieldSolverBackend::RotationalSymmetricFD);
    CHECK(config.geometry.source == PublicGeometrySource::Inline);
    REQUIRE(config.geometry.rotational_domain.has_value());
    CHECK(config.geometry.electrodes.size() == 3);
    CHECK(config.boundaries.size() == 3);
    REQUIRE(config.outputs.size() == 2);
    CHECK(config.outputs.front().kind == PublicOutputKind::CartesianFieldArray);
    REQUIRE(config.outputs.front().grid.has_value());
    CHECK(config.outputs.front().grid->nx == 3);
    CHECK(config.outputs.back().kind == PublicOutputKind::RotationalSymmetricRZ);
    CHECK(config.numerics.r_nodes == 129);
    CHECK(config.numerics.z_nodes == 513);
}

TEST_CASE("FieldSolverConfigLoader parses fem_tet P2 and resource numerics",
          "[fieldsolver][config][P2]") {
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "fem_tet",
        "element_order": 2,
        "geometry": {
          "source": "inline",
          "type": "imported_mesh",
          "mesh_file": "mesh.msh",
          "electrodes": [{"id": "wall", "physical_group": "wall"}]
        },
        "boundaries": [{"target": "wall", "type": "dirichlet", "potential_V": 1.0}],
        "outputs": [{
          "id": "field", "kind": "cartesian_field_array", "path": "field.h5",
          "grid": {"x_min_m": 0.0, "x_max_m": 1.0, "nx": 2,
                   "y_min_m": 0.0, "y_max_m": 1.0, "ny": 2,
                   "z_min_m": 0.0, "z_max_m": 1.0, "nz": 2}
        }],
        "numerics": {
          "tolerance": 1e-9,
          "max_iterations": 1234,
          "preconditioner": "jacobi",
          "maximum_dofs": 500000,
          "maximum_matrix_bytes": 4000000000
        }
      }
    })");

    const auto config = FieldSolverConfigLoader::load_from_json(root);
    CHECK(config.element_order == 2);
    CHECK(config.numerics.preconditioner == "jacobi");
    REQUIRE(config.numerics.maximum_dofs.has_value());
    CHECK(*config.numerics.maximum_dofs == 500000);
    REQUIRE(config.numerics.maximum_matrix_bytes.has_value());
    CHECK(*config.numerics.maximum_matrix_bytes == 4000000000ULL);
    const auto internal = make_internal_fieldsolver_problem_config(config);
    CHECK(internal.fem_element_order == 2);
    CHECK(internal.numerics.preconditioner == "jacobi");
}

TEST_CASE("FieldSolverConfigLoader defaults fem_tet element order to P1",
          "[fieldsolver][config][P2]") {
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "fem_tet",
        "geometry": {
          "source": "inline", "type": "imported_mesh", "mesh_file": "mesh.msh",
          "electrodes": [{"id": "wall", "physical_group": "wall"}]
        },
        "boundaries": [{"target": "wall", "type": "dirichlet", "potential_V": 0.0}],
        "outputs": [{
          "id": "field", "kind": "cartesian_field_array", "path": "field.h5",
          "grid": {"x_min_m": 0.0, "x_max_m": 1.0, "nx": 2,
                   "y_min_m": 0.0, "y_max_m": 1.0, "ny": 2,
                   "z_min_m": 0.0, "z_max_m": 1.0, "nz": 2}
        }]
      }
    })");
    CHECK(FieldSolverConfigLoader::load_from_json(root).element_order == 1);
}

TEST_CASE("FieldSolver omitted numerics match public and internal defaults",
          "[fieldsolver][config][defaults]") {
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "fem_tet",
        "geometry": {
          "source": "inline", "type": "imported_mesh", "mesh_file": "mesh.msh",
          "electrodes": [{"id": "wall", "physical_group": "wall"}]
        },
        "boundaries": [{"target": "wall", "type": "dirichlet", "potential_V": 0.0}],
        "outputs": [{
          "id": "field", "kind": "cartesian_field_array", "path": "field.h5",
          "grid": {"x_min_m": 0.0, "x_max_m": 1.0, "nx": 2,
                   "y_min_m": 0.0, "y_max_m": 1.0, "ny": 2,
                   "z_min_m": 0.0, "z_max_m": 1.0, "nz": 2}
        }]
      }
    })");

    const auto public_config = FieldSolverConfigLoader::load_from_json(root);
    const auto internal = make_internal_fieldsolver_problem_config(public_config);

    CHECK(public_config.numerics.tolerance == defaults::tolerance);
    CHECK(public_config.numerics.max_iterations == defaults::max_iterations);
    CHECK(public_config.numerics.relaxation == defaults::relaxation);
    CHECK(public_config.numerics.preconditioner == defaults::preconditioner);
    CHECK(public_config.numerics.r_nodes == defaults::r_nodes);
    CHECK(public_config.numerics.z_nodes == defaults::z_nodes);
    CHECK(internal.numerics.tolerance == public_config.numerics.tolerance);
    CHECK(internal.numerics.max_iterations == public_config.numerics.max_iterations);
    CHECK(internal.numerics.relaxation == public_config.numerics.relaxation);
    CHECK(internal.numerics.preconditioner == public_config.numerics.preconditioner);
    CHECK(internal.numerics.r_nodes == public_config.numerics.r_nodes);
    CHECK(internal.numerics.z_nodes == public_config.numerics.z_nodes);
}

TEST_CASE("FieldSolverConfigLoader rejects unsupported element orders",
          "[fieldsolver][config][P2]") {
    for (const int order : {0, 3}) {
        auto root = parse_json_string(R"({
          "fieldsolver": {
            "backend": "fem_tet",
            "geometry": {
              "source": "inline", "type": "imported_mesh", "mesh_file": "mesh.msh",
              "electrodes": [{"id": "wall", "physical_group": "wall"}]
            },
            "boundaries": [{"target": "wall", "type": "dirichlet", "potential_V": 0.0}],
            "outputs": [{
              "id": "field", "kind": "cartesian_field_array", "path": "field.h5",
              "grid": {"x_min_m": 0.0, "x_max_m": 1.0, "nx": 2,
                       "y_min_m": 0.0, "y_max_m": 1.0, "ny": 2,
                       "z_min_m": 0.0, "z_max_m": 1.0, "nz": 2}
            }]
          }
        })");
        root["fieldsolver"]["element_order"] = order;
        CHECK_THROWS_WITH(
            FieldSolverConfigLoader::load_from_json(root),
            Catch::Matchers::ContainsSubstring("element_order must be 1 or 2"));
    }
}

TEST_CASE("FieldSolverConfigLoader rejects removed output properties", "[fieldsolver][config]") {
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "rotational_symmetric_fd",
        "geometry": {
          "source": "inline", "type": "rotational_symmetric",
          "domain": {"r_min_m": 0.0, "r_max_m": 0.01, "z_min_m": 0.0, "z_max_m": 0.1},
          "electrodes": [{"id": "inlet", "region": "z_min"}]
        },
        "boundaries": [{"target": "inlet", "type": "dirichlet", "potential_V": 0.0}],
        "outputs": [{
          "id": "bad", "kind": "cartesian_field_array", "path": "bad.h5",
          "field_gradient_method": "raw_p1",
          "grid": {"x_min_m": 0.0, "x_max_m": 0.01, "nx": 2,
                   "y_min_m": 0.0, "y_max_m": 0.01, "ny": 2,
                   "z_min_m": 0.0, "z_max_m": 0.1, "nz": 2}
        }]
      }
    })");

    CHECK_THROWS_WITH(
        FieldSolverConfigLoader::load_from_json(root),
        Catch::Matchers::ContainsSubstring("unknown property 'field_gradient_method'"));
}

TEST_CASE("FieldSolverConfigLoader rejects full trajectory configs with a clear hint", "[fieldsolver][config]") {
    auto root = parse_json_string(R"({
      "simulation": {"total_time_s": 1e-6, "dt_s": 1e-9},
      "fieldsolver_preprocessing": {
        "solves": [{"config": "../fieldsolver/ims_runtime_fd_fieldsolver.json"}]
      },
      "domains": []
    })");

    try {
        (void)FieldSolverConfigLoader::load_from_json(root);
        FAIL("Expected trajectory config to be rejected by standalone FieldSolver loader");
    } catch (const std::runtime_error& error) {
        const std::string message = error.what();
        CHECK(message.find("standalone fieldsolver expects a FieldSolver config") != std::string::npos);
        CHECK(message.find("icarion_main") != std::string::npos);
    }
}

TEST_CASE("FieldSolverConfigBridge builds internal runtime config from public config", "[fieldsolver][config]") {
    // Public labels are resolved once here; backends receive only canonical internal regions.
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "rotational_symmetric_fd",
        "geometry": {
          "source": "inline",
          "type": "rotational_symmetric",
          "domain": {
            "r_min_m": 0.0,
            "r_max_m": 0.01,
            "z_min_m": -0.05,
            "z_max_m": 0.05
          },
          "electrodes": [
            {"id": "inlet", "region": "z_min"},
            {"id": "outlet", "region": "z_max"},
            {"id": "outer_wall", "region": "r_max"}
          ]
        },
        "boundaries": [
          {"target": "inlet", "type": "dirichlet", "potential_V": 100.0},
          {"target": "outlet", "type": "dirichlet", "potential_V": -25.0},
          {"target": "outer_wall", "type": "neumann", "normal_dphi_dn_V_per_m": 12.5}
        ],
        "outputs": )" + minimal_outputs_json() + R"(,
        "numerics": {
          "tolerance": 2e-7,
          "max_iterations": 3456,
          "relaxation": 1.6,
          "grid": {"r_nodes": 41, "z_nodes": 81}
        }
      }
    })");

    const auto public_config = FieldSolverConfigLoader::load_from_json(root);
    const auto config = make_internal_fieldsolver_config(public_config);

    CHECK(config.backend == FieldSolverBackendKind::RotationalSymmetricFD);
    CHECK(config.geometry.kind == GeometryKind::RotationalSymmetric);
    REQUIRE(config.geometry.origin_m.size() == 2);
    REQUIRE(config.geometry.size_m.size() == 2);
    CHECK(config.geometry.origin_m[0] == Approx(0.0));
    CHECK(config.geometry.origin_m[1] == Approx(-0.05));
    CHECK(config.geometry.size_m[0] == Approx(0.01));
    CHECK(config.geometry.size_m[1] == Approx(0.1));
    CHECK(config.output_path == "fields/runtime_field.h5");
    REQUIRE(config.output_grid.x_m.size() == 3);
    CHECK(config.output_grid.x_m[0] == Approx(-0.01));
    CHECK(config.output_grid.x_m[1] == Approx(0.0));
    CHECK(config.output_grid.x_m[2] == Approx(0.01));
    CHECK(config.numerics.tolerance == Approx(2e-7));
    CHECK(config.numerics.max_iterations == 3456);
    CHECK(config.numerics.relaxation == Approx(1.6));
    CHECK(config.numerics.r_nodes == 41);
    CHECK(config.numerics.z_nodes == 81);

    REQUIRE(config.boundary_conditions.conditions.size() == 3);
    CHECK(config.boundary_conditions.conditions[0].target == "z_min");
    CHECK(config.boundary_conditions.conditions[0].potential_V == Approx(100.0));
    CHECK(config.boundary_conditions.conditions[1].target == "z_max");
    CHECK(config.boundary_conditions.conditions[1].potential_V == Approx(-25.0));
    CHECK(config.boundary_conditions.conditions[2].target == "r_max");
    CHECK(config.boundary_conditions.conditions[2].kind == BoundaryConditionKind::Neumann);
    CHECK(config.boundary_conditions.conditions[2].normal_dphi_dn_V_per_m == Approx(12.5));
}

TEST_CASE("FieldSolverConfigBridge selects requested Cartesian output", "[fieldsolver][config]") {
    // Diagnostic RZ outputs are kept public-side; the runtime bridge selects one Cartesian map.
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "rotational_symmetric_fd",
        "geometry": {
          "source": "inline",
          "type": "rotational_symmetric",
          "domain": {
            "r_min_m": 0.0,
            "r_max_m": 0.01,
            "z_min_m": 0.0,
            "z_max_m": 0.1
          }
        },
        "boundaries": [
          {"target": "z_min", "type": "dirichlet", "potential_V": 1.0}
        ],
        "outputs": [
          {
            "id": "coarse",
            "kind": "cartesian_field_array",
            "path": "fields/coarse.h5",
            "grid": {
              "x_min_m": -0.01, "x_max_m": 0.01, "nx": 3,
              "y_min_m": -0.01, "y_max_m": 0.01, "ny": 3,
              "z_min_m": 0.0, "z_max_m": 0.1, "nz": 3
            }
          },
          {
            "id": "fine",
            "kind": "cartesian_field_array",
            "path": "fields/fine.h5",
            "grid": {
              "x_m": [-0.01, 0.0, 0.01],
              "y_m": [-0.01, 0.0, 0.01],
              "z_m": [0.0, 0.05, 0.1]
            }
          }
        ]
      }
    })");

    const auto public_config = FieldSolverConfigLoader::load_from_json(root);
    const auto config = make_internal_fieldsolver_config(public_config, "fine");

    CHECK(config.output_path == "fields/fine.h5");
    REQUIRE(config.output_grid.z_m.size() == 3);
    CHECK(config.output_grid.z_m[1] == Approx(0.05));
    CHECK_THROWS_AS(make_internal_fieldsolver_config(public_config, "missing"), std::runtime_error);
}

TEST_CASE("FieldSolverConfigBridge expands boundary groups", "[fieldsolver][config]") {
    // Group expansion happens before the backend sees the problem.
    const auto geometry_path = write_tmp_json("icarion_fieldsolver_bridge_geometry.json", R"({
      "type": "rotational_symmetric",
      "domain": {
        "r_min_m": 0.0,
        "r_max_m": 0.015,
        "z_min_m": 0.0,
        "z_max_m": 0.25
      },
      "electrodes": [
        {"id": "outer_insulator", "region": "r_max"},
        {"id": "exit", "region": "z_max"}
      ],
      "boundary_groups": [
        {"id": "open_boundaries", "members": ["outer_insulator", "exit"]}
      ]
    })");

    Json::Value root;
    root["fieldsolver"]["backend"] = "rotational_symmetric_fd";
    root["fieldsolver"]["geometry"]["source"] = "file";
    root["fieldsolver"]["geometry"]["path"] = geometry_path.filename().string();
    root["fieldsolver"]["boundaries"][0]["target"] = "open_boundaries";
    root["fieldsolver"]["boundaries"][0]["type"] = "neumann";
    root["fieldsolver"]["boundaries"][0]["normal_dphi_dn_V_per_m"] = 0.0;
    root["fieldsolver"]["outputs"] = parse_json_string(minimal_outputs_json());

    const auto public_config = FieldSolverConfigLoader::load_from_json(root, geometry_path.parent_path());
    const auto config = make_internal_fieldsolver_config(public_config);

    REQUIRE(config.boundary_conditions.conditions.size() == 2);
    CHECK(config.boundary_conditions.conditions[0].target == "r_max");
    CHECK(config.boundary_conditions.conditions[1].target == "z_max");
}

TEST_CASE("FieldSolverConfigBridge preserves floating potential boundary type", "[fieldsolver][config]") {
    // The public bridge keeps the semantic type; backend support is added separately.
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "rotational_symmetric_fd",
        "geometry": {
          "source": "inline",
          "type": "rotational_symmetric",
          "domain": {
            "r_min_m": 0.0,
            "r_max_m": 0.01,
            "z_min_m": 0.0,
            "z_max_m": 0.1
          },
          "electrodes": [
            {"id": "floating_ring", "region": "r_max"}
          ]
        },
        "boundaries": [
          {
            "target": "floating_ring",
            "type": "floating_potential",
            "constraint": {"kind": "net_charge_C", "value": 0.0}
          }
        ],
        "outputs": )" + minimal_outputs_json() + R"(
      }
    })");

    const auto public_config = FieldSolverConfigLoader::load_from_json(root);
    const auto config = make_internal_fieldsolver_config(public_config);

    REQUIRE(config.boundary_conditions.conditions.size() == 1);
    CHECK(config.boundary_conditions.conditions[0].target == "r_max");
    CHECK(config.boundary_conditions.conditions[0].kind == BoundaryConditionKind::FloatingPotential);
    CHECK(config.boundary_conditions.conditions[0].floating_net_charge_C == Approx(0.0));
}

TEST_CASE("FieldSolverConfigBridge preserves rotational electrode segments", "[fieldsolver][config]") {
    // Electrode identity remains public while the bridge carries its physical wall interval.
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "rotational_symmetric_fd",
        "geometry": {
          "source": "inline",
          "type": "rotational_symmetric",
          "domain": {
            "r_min_m": 0.0,
            "r_max_m": 0.01,
            "z_min_m": 0.0,
            "z_max_m": 0.1
          },
          "electrodes": [
            {
              "id": "detector",
              "region": {"surface": "r_max", "z_min_m": 0.04, "z_max_m": 0.06}
            }
          ]
        },
        "boundaries": [
          {
            "target": "detector",
            "type": "floating_potential",
            "constraint": {"kind": "net_charge_C", "value": 2.0e-15}
          }
        ],
        "outputs": )" + minimal_outputs_json() + R"(
      }
    })");

    const auto public_config = FieldSolverConfigLoader::load_from_json(root);
    REQUIRE(public_config.geometry.electrodes.front().rotational_segment.has_value());
    const auto config = make_internal_fieldsolver_config(public_config);

    REQUIRE(config.boundary_conditions.conditions.size() == 1);
    const auto& boundary = config.boundary_conditions.conditions.front();
    CHECK(boundary.target == "r_max");
    CHECK(boundary.kind == BoundaryConditionKind::FloatingPotential);
    REQUIRE(boundary.z_min_m.has_value());
    REQUIRE(boundary.z_max_m.has_value());
    CHECK(*boundary.z_min_m == Approx(0.04));
    CHECK(*boundary.z_max_m == Approx(0.06));
    CHECK(boundary.floating_net_charge_C == Approx(2.0e-15));
}

TEST_CASE("FieldSolverConfigBridge preserves axial surface radial segments", "[fieldsolver][config]") {
    // z-plane electrodes use radial RZ intervals; the bridge keeps those intervals canonical.
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "rotational_symmetric_fd",
        "geometry": {
          "source": "inline",
          "type": "rotational_symmetric",
          "domain": {
            "r_min_m": 0.001,
            "r_max_m": 0.01,
            "z_min_m": 0.0,
            "z_max_m": 0.1
          },
          "electrodes": [
            {
              "id": "annular_inlet",
              "region": {"surface": "z_min", "r_min_m": 0.003, "r_max_m": 0.006}
            }
          ]
        },
        "boundaries": [
          {"target": "annular_inlet", "type": "dirichlet", "potential_V": 5.0}
        ],
        "outputs": )" + minimal_outputs_json() + R"(
      }
    })");

    const auto public_config = FieldSolverConfigLoader::load_from_json(root);
    const auto config = make_internal_fieldsolver_config(public_config);

    REQUIRE(config.boundary_conditions.conditions.size() == 1);
    const auto& boundary = config.boundary_conditions.conditions.front();
    CHECK(boundary.target == "z_min");
    REQUIRE(boundary.r_min_m.has_value());
    REQUIRE(boundary.r_max_m.has_value());
    CHECK(*boundary.r_min_m == Approx(0.003));
    CHECK(*boundary.r_max_m == Approx(0.006));
}

TEST_CASE("FieldSolverConfigBridge resolves embedded rotational electrodes", "[fieldsolver][config]") {
    // Embedded conductor IDs resolve like surface electrodes, but carry geometry as RZ primitive bounds.
    auto root = parse_json_string(R"({
      "fieldsolver": {
        "backend": "rotational_symmetric_fd",
        "geometry": {
          "source": "inline",
          "type": "rotational_symmetric",
          "domain": {
            "r_min_m": 0.0,
            "r_max_m": 0.01,
            "z_min_m": 0.0,
            "z_max_m": 0.1
          },
          "embedded_electrodes": [
            {
              "id": "center_pin",
              "type": "cylinder",
              "r_max_m": 0.001,
              "z_min_m": 0.02,
              "z_max_m": 0.03
            },
            {
              "id": "guard_ring",
              "type": "ring",
              "r_min_m": 0.003,
              "r_max_m": 0.005,
              "z_min_m": 0.04,
              "z_max_m": 0.06
            },
            {
              "id": "pickup_disk",
              "type": "disk",
              "r_min_m": 0.006,
              "r_max_m": 0.008,
              "z_center_m": 0.08,
              "thickness_m": 0.01
            }
          ]
        },
        "boundaries": [
          {"target": "guard_ring", "type": "dirichlet", "potential_V": 25.0}
        ],
        "outputs": )" + minimal_outputs_json() + R"(
      }
    })");

    const auto public_config = FieldSolverConfigLoader::load_from_json(root);
    REQUIRE(public_config.geometry.embedded_electrodes.size() == 3);
    CHECK(public_config.geometry.embedded_electrodes[0].id == "center_pin");
    CHECK(public_config.geometry.embedded_electrodes[1].id == "guard_ring");
    CHECK(public_config.geometry.embedded_electrodes[2].id == "pickup_disk");
    CHECK(public_config.geometry.embedded_electrodes[2].z_min_m == Approx(0.075));
    CHECK(public_config.geometry.embedded_electrodes[2].z_max_m == Approx(0.085));

    const auto config = make_internal_fieldsolver_config(public_config);
    REQUIRE(config.rotational_embedded_electrodes.size() == 3);
    CHECK(config.rotational_embedded_electrodes[1].id == "guard_ring");
    REQUIRE(config.boundary_conditions.conditions.size() == 1);
    CHECK(config.boundary_conditions.conditions.front().target == "embedded:guard_ring");
    CHECK(config.boundary_conditions.conditions.front().potential_V == Approx(25.0));
}

TEST_CASE("FieldSolverConfigLoader rejects electrical boundaries in reusable geometry", "[fieldsolver][config]") {
    // Complex geometries can live in separate files and still be combined with main-config outputs.
    const auto geometry_path = write_tmp_json("icarion_fieldsolver_geometry.json", R"({
      "type": "rotational_symmetric",
      "domain": {
        "r_min_m": 0.0,
        "r_max_m": 0.015,
        "z_min_m": 0.0,
        "z_max_m": 0.25
      },
      "electrodes": [
        {"id": "entrance", "region": "z_min"},
        {"id": "exit", "region": "z_max"},
        {"id": "outer_insulator", "region": "r_max"}
      ],
      "boundary_groups": [
        {"id": "insulators", "members": ["outer_insulator"]}
      ],
      "boundaries": [
        {"target": "outer_insulator", "type": "neumann", "normal_dphi_dn_V_per_m": 0.0}
      ]
    })");

    Json::Value root;
    root["fieldsolver"]["backend"] = "rotational_symmetric_fd";
    root["fieldsolver"]["geometry"]["source"] = "file";
    root["fieldsolver"]["geometry"]["path"] = geometry_path.filename().string();
    root["fieldsolver"]["boundaries"][0]["target"] = "entrance";
    root["fieldsolver"]["boundaries"][0]["type"] = "dirichlet";
    root["fieldsolver"]["boundaries"][0]["potential_V"] = 100.0;
    root["fieldsolver"]["outputs"] = parse_json_string(minimal_outputs_json());

    CHECK_THROWS_WITH(FieldSolverConfigLoader::load_from_json(root, geometry_path.parent_path()),
                     Catch::Matchers::ContainsSubstring("fieldsolver.boundaries"));
    Json::Value asset;
    { std::ifstream input(geometry_path); input >> asset; }
    asset.removeMember("boundaries");
    { std::ofstream output(geometry_path); output << asset; }
    const auto config = FieldSolverConfigLoader::load_from_json(root, geometry_path.parent_path());
    CHECK(config.geometry.electrodes.size() == 3);
    CHECK(config.geometry.boundary_groups.size() == 1);
    REQUIRE(config.boundaries.size() == 1);
    CHECK(config.boundaries.front().target == "entrance");
}

TEST_CASE("FieldSolverConfigLoader validates generated geometry mesh manifests", "[fieldsolver][config]") {
    const auto mesh_path = std::filesystem::temp_directory_path() / "icarion_generated_geometry_mesh.msh";
    {
        std::ofstream mesh(mesh_path);
        REQUIRE(mesh.is_open());
        mesh << "$MeshFormat\n"
             << "2.2 0 8\n"
             << "$EndMeshFormat\n"
             << "$PhysicalNames\n"
             << "2\n"
             << "2 1 \"bottom\"\n"
             << "3 1 \"volume\"\n"
             << "$EndPhysicalNames\n"
             << "$Elements\n"
             << "2\n"
             << "1 2 2 1 0 1 2 3\n"
             << "2 4 2 1 0 1 2 3 4\n"
             << "$EndElements\n";
    }
    const auto mesh_sha256 = ICARION::utils::sha256_file(mesh_path.string());
    const auto geometry_path = write_tmp_json(
        "icarion_generated_geometry_manifest.json",
        std::string(R"({
      "source": "inline",
      "type": "imported_mesh",
      "fieldsolver_geometry_format_version": "1.0.0",
      "mesh_file": ")") + mesh_path.filename().string() + R"(",
      "mesh_manifest": {
        "format": "gmsh",
        "msh_version": "2.2",
        "encoding": "ascii",
        "dimension": 3,
        "sha256": ")" + mesh_sha256 + R"(",
        "source_spec": "geometry_build.json",
        "source_spec_sha256": "0000000000000000000000000000000000000000000000000000000000000000",
        "builder": "icarion-fieldsolver-geometry-build"
      },
      "physical_groups": [
        {"id": "bottom", "name": "bottom", "dimension": 2, "tag": 1, "entity_count": 1, "element_count": 1},
        {"id": "volume", "name": "volume", "dimension": 3, "tag": 1, "entity_count": 1, "element_count": 1}
      ],
      "electrodes": [
        {"id": "bottom", "physical_group": "bottom"}
      ]
    })");

    Json::Value root;
    root["fieldsolver"]["backend"] = "fem_tet";
    root["fieldsolver"]["geometry"]["source"] = "file";
    root["fieldsolver"]["geometry"]["path"] = geometry_path.filename().string();
    root["fieldsolver"]["boundaries"][0]["target"] = "bottom";
    root["fieldsolver"]["boundaries"][0]["type"] = "dirichlet";
    root["fieldsolver"]["boundaries"][0]["potential_V"] = 0.0;
    root["fieldsolver"]["outputs"] = parse_json_string(minimal_outputs_json());

    auto config = FieldSolverConfigLoader::load_from_json(root, geometry_path.parent_path());
    CHECK(config.geometry.mesh_file == mesh_path.string());

    const auto bad_geometry_path = write_tmp_json(
        "icarion_generated_geometry_manifest_bad_name.json",
        std::string(R"({
      "source": "inline",
      "type": "imported_mesh",
      "fieldsolver_geometry_format_version": "1.0.0",
      "mesh_file": ")") + mesh_path.filename().string() + R"(",
      "mesh_manifest": {
        "format": "gmsh",
        "msh_version": "2.2",
        "encoding": "ascii",
        "dimension": 3,
        "sha256": ")" + mesh_sha256 + R"(",
        "source_spec": "geometry_build.json",
        "source_spec_sha256": "0000000000000000000000000000000000000000000000000000000000000000",
        "builder": "icarion-fieldsolver-geometry-build"
      },
      "physical_groups": [
        {"id": "bottom", "name": "renamed_bottom", "dimension": 2, "tag": 1, "entity_count": 1, "element_count": 1},
        {"id": "volume", "name": "volume", "dimension": 3, "tag": 1, "entity_count": 1, "element_count": 1}
      ],
      "electrodes": [
        {"id": "bottom", "physical_group": "bottom"}
      ]
    })");
    root["fieldsolver"]["geometry"]["path"] = bad_geometry_path.filename().string();
    CHECK_THROWS_WITH(
        FieldSolverConfigLoader::load_from_json(root, geometry_path.parent_path()),
        Catch::Matchers::ContainsSubstring("PhysicalNames"));

    root["fieldsolver"]["geometry"]["path"] = geometry_path.filename().string();
    {
        std::ofstream mesh(mesh_path, std::ios::app);
        REQUIRE(mesh.is_open());
        mesh << "$Nodes\n0\n$EndNodes\n";
    }
    CHECK_THROWS_WITH(
        FieldSolverConfigLoader::load_from_json(root, geometry_path.parent_path()),
        Catch::Matchers::ContainsSubstring("SHA256 mismatch"));
}

TEST_CASE("FieldSolverConfigLoader rejects outputs in geometry files", "[fieldsolver][config]") {
    // Output requests are deliberately owned by the main config, not reusable geometry files.
    const auto geometry_path = write_tmp_json("icarion_fieldsolver_bad_geometry.json", R"({
      "type": "rotational_symmetric",
      "domain": {
        "r_min_m": 0.0,
        "r_max_m": 0.015,
        "z_min_m": 0.0,
        "z_max_m": 0.25
      },
      "outputs": [
        {"id": "bad", "kind": "rotational_symmetric_rz", "path": "bad.h5"}
      ]
    })");

    Json::Value root;
    root["fieldsolver"]["backend"] = "rotational_symmetric_fd";
    root["fieldsolver"]["geometry"]["source"] = "file";
    root["fieldsolver"]["geometry"]["path"] = geometry_path.filename().string();
    root["fieldsolver"]["boundaries"][0]["target"] = "entrance";
    root["fieldsolver"]["boundaries"][0]["type"] = "dirichlet";
    root["fieldsolver"]["boundaries"][0]["potential_V"] = 100.0;
    root["fieldsolver"]["outputs"] = parse_json_string(minimal_outputs_json());

    CHECK_THROWS_AS(FieldSolverConfigLoader::load_from_json(root, geometry_path.parent_path()), std::runtime_error);
}
