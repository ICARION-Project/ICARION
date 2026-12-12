// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer

#include "../../helpers/TemporaryDirectory.h"
#include <catch2/catch_test_macros.hpp>

#include "fieldsolver/app/FieldSolverRunner.h"
#include "fieldsolver/backends/fem_tet/FemTetBackend.h"
#include "fieldsolver/backends/fem_tet/TetMeshIO.h"
#include "fieldsolver/backends/fem_tet/TetP2.h"
#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricFiniteDifferenceBackend.h"
#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricPoissonSolver.h"
#include "fieldsolver/backends/rotational_symmetric_fem/RotationalSymmetricFemBackend.h"
#include "fieldsolver/config/FieldSolverConfigBridge.h"
#include "fieldsolver/core/FieldSolverPipeline.h"
#include "utils/constants.h"
#include "core/physics/spacecharge/SpaceChargeFemReactionModel.h"
#include "core/integrator/SimulationEngine.h"
#include "core/integrator/strategies/RK4Strategy.h"
#include "core/integrator/strategies/RK45Strategy.h"
#include "core/physics/forces/ForceRegistry.h"
#include "core/physics/reactions/NoReactionHandler.h"

#include <H5Cpp.h>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <algorithm>
#include <fstream>
#include <filesystem>
#include <memory>
#include <limits>
#include <numeric>

using namespace Catch;
using namespace ICARION::fieldsolver;
using ICARION::fieldsolver::fem_tet::build_tet_p2_topology;
using ICARION::fieldsolver::fem_tet::evaluate_tet_p2;
using ICARION::fieldsolver::fem_tet::FemTetBackend;
using ICARION::fieldsolver::fem_tet::ISolvedTetField;
using ICARION::fieldsolver::fem_tet::load_gmsh2_tet_mesh;
using ICARION::fieldsolver::fem_tet::reset_tet_spatial_index_build_count_for_tests;
using ICARION::fieldsolver::fem_tet::tet_p2_boundary_dofs;
using ICARION::fieldsolver::fem_tet::tet_p2_constant_neumann_load;
using ICARION::fieldsolver::fem_tet::tet_p2_local_stiffness;
using ICARION::fieldsolver::fem_tet::tet_spatial_index_build_count_for_tests;
using ICARION::fieldsolver::rotational_symmetric_fd::GridRZ;
using ICARION::fieldsolver::rotational_symmetric_fd::RotationalSymmetricFiniteDifferenceBackend;
using ICARION::fieldsolver::rotational_symmetric_fd::RotationalSymmetricPoissonSolver;
using ICARION::fieldsolver::rotational_symmetric_fem::RotationalSymmetricFemBackend;

namespace {

FieldArray make_field() {
    FieldArray field;
    field.nx = 2;
    field.ny = 2;
    field.nz = 2;
    field.xs = {0.0, 1.0};
    field.ys = {0.0, 1.0};
    field.zs = {0.0, 1.0};
    field.Ex.assign(8, 1.0);
    field.Ey.assign(8, 0.0);
    field.Ez.assign(8, 0.0);
    return field;
}

std::string read_hdf5_string_attr(const std::filesystem::path& path, const std::string& name) {
    H5::H5File file(path.string(), H5F_ACC_RDONLY);
    auto attr = file.openAttribute(name);
    H5::StrType type = attr.getStrType();
    std::string value;
    attr.read(type, value);
    return value;
}

bool hdf5_has_attr(const std::filesystem::path& path, const std::string& name) {
    H5::H5File file(path.string(), H5F_ACC_RDONLY);
    return H5Aexists(file.getId(), name.c_str()) > 0;
}

int read_hdf5_int_attr(const std::filesystem::path& path, const std::string& name) {
    H5::H5File file(path.string(), H5F_ACC_RDONLY);
    auto attr = file.openAttribute(name);
    int value = 0;
    attr.read(H5::PredType::NATIVE_INT, &value);
    return value;
}

std::vector<double> read_hdf5_double_dataset(const std::filesystem::path& path, const std::string& name) {
    H5::H5File file(path.string(), H5F_ACC_RDONLY);
    auto dataset = file.openDataSet(name);
    auto space = dataset.getSpace();
    const auto points = static_cast<std::size_t>(space.getSimpleExtentNpoints());
    std::vector<double> values(points);
    dataset.read(values.data(), H5::PredType::NATIVE_DOUBLE);
    return values;
}

std::vector<unsigned char> read_hdf5_mask_dataset(const std::filesystem::path& path) {
    H5::H5File file(path.string(), H5F_ACC_RDONLY);
    auto dataset = file.openDataSet("valid_mask");
    auto space = dataset.getSpace();
    const auto points = static_cast<std::size_t>(space.getSimpleExtentNpoints());
    std::vector<unsigned char> values(points);
    dataset.read(values.data(), H5::PredType::NATIVE_UCHAR);
    return values;
}

void compare_fieldarray_outputs(const std::filesystem::path& lhs,
                                const std::filesystem::path& rhs,
                                double tolerance) {
    for (const auto* axis : {"x", "y", "z"}) {
        CHECK(read_hdf5_double_dataset(lhs, axis) == read_hdf5_double_dataset(rhs, axis));
    }
    for (const auto* field : {"phi", "Ex", "Ey", "Ez"}) {
        const auto a = read_hdf5_double_dataset(lhs, field);
        const auto b = read_hdf5_double_dataset(rhs, field);
        REQUIRE(a.size() == b.size());
        for (std::size_t idx = 0; idx < a.size(); ++idx) {
            CHECK(a[idx] == Approx(b[idx]).margin(tolerance));
        }
    }
    CHECK(read_hdf5_mask_dataset(lhs) == read_hdf5_mask_dataset(rhs));
    for (const auto* attr : {"source_backend", "geometry_kind", "source_mesh_file"}) {
        const bool lhs_has_attr = hdf5_has_attr(lhs, attr);
        const bool rhs_has_attr = hdf5_has_attr(rhs, attr);
        CHECK(lhs_has_attr == rhs_has_attr);
        if (lhs_has_attr && rhs_has_attr) {
            CHECK(read_hdf5_string_attr(lhs, attr) == read_hdf5_string_attr(rhs, attr));
        }
    }
}

FieldSolverConfig make_config() {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::FemTet;
    config.geometry.kind = GeometryKind::Box;
    config.geometry.origin_m = {0.0, 0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0, 1.0};
    config.boundary_conditions.conditions.push_back({"z_min", BoundaryConditionKind::Dirichlet, 1.0});
    config.output_grid.x_m = {0.0, 1.0};
    config.output_grid.y_m = {0.0, 1.0};
    config.output_grid.z_m = {0.0, 1.0};
    return config;
}

PublicFieldSolverConfig make_public_standalone_config() {
    PublicFieldSolverConfig config;
    config.backend = PublicFieldSolverBackend::RotationalSymmetricFD;
    config.geometry.type = PublicGeometryType::RotationalSymmetric;
    config.geometry.rotational_domain = PublicRotationalDomain{0.0, 1.0, 0.0, 1.0};
    PublicBoundaryCondition inlet;
    inlet.target = "z_min";
    inlet.type = PublicBoundaryType::Dirichlet;
    inlet.potential_V = 10.0;
    PublicBoundaryCondition outlet;
    outlet.target = "z_max";
    outlet.type = PublicBoundaryType::Dirichlet;
    PublicBoundaryCondition wall;
    wall.target = "r_max";
    wall.type = PublicBoundaryType::Neumann;
    config.boundaries = {inlet, outlet, wall};
    config.numerics.r_nodes = 9;
    config.numerics.z_nodes = 17;
    return config;
}

class StubBackend : public IFieldSolverBackend {
public:
    explicit StubBackend(bool supported, bool native_rz = false)
        : supported_(supported), native_rz_(native_rz)
    {
    }

    std::string name() const override {
        return "stub";
    }

    bool supports(const PreparedFieldProblem&) const override {
        return supported_;
    }

    class StubSolvedField final : public ISolvedField {
    public:
        explicit StubSolvedField(StubBackend& owner)
            : owner_(owner) {
            metadata_.source_backend = owner_.name();
        }

        const FieldMapMetadata& metadata() const override {
            return metadata_;
        }

        FieldArray sample_cartesian(const SolverGridSpec&) const override {
            ++owner_.sample_count;
            return make_field();
        }

        std::optional<RotationalSymmetricFieldMap> native_rotational_field() const override {
            if (!owner_.native_rz_) {
                return std::nullopt;
            }
            return RotationalSymmetricFieldMap{
                2,
                2,
                {0.0, 1.0},
                {0.0, 1.0},
                {0.0, 0.0, 0.0, 0.0},
                {0.0, 0.0, 0.0, 0.0},
                {0.0, 0.0, 0.0, 0.0},
            };
        }

    private:
        StubBackend& owner_;
        FieldMapMetadata metadata_;
    };

    std::unique_ptr<ISolvedField> solve(const PreparedFieldProblem&) override {
        ++solve_count;
        return std::make_unique<StubSolvedField>(*this);
    }

    int solve_count = 0;
    mutable int sample_count = 0;

private:
    bool supported_ = true;
    bool native_rz_ = false;
};

PublicFieldSolverOutput make_cartesian_output(const std::string& id) {
    PublicFieldSolverOutput output;
    output.id = id;
    output.kind = PublicOutputKind::CartesianFieldArray;
    output.path = (std::filesystem::temp_directory_path() / ("icarion_" + id + ".h5")).string();
    output.grid = PublicOutputGrid{};
    output.grid->x_m = {0.0, 1.0};
    output.grid->y_m = {0.0, 1.0};
    output.grid->z_m = {0.0, 1.0};
    return output;
}

PublicFieldSolverOutput make_rz_output(const std::string& id) {
    PublicFieldSolverOutput output;
    output.id = id;
    output.kind = PublicOutputKind::RotationalSymmetricRZ;
    output.path = (std::filesystem::temp_directory_path() / ("icarion_" + id + ".h5")).string();
    return output;
}

std::filesystem::path write_imported_rz_mesh(const std::string& name) {
    const auto path = std::filesystem::temp_directory_path() / name;
    std::ofstream file(path);
    file
        << "$MeshFormat\n"
        << "2.2 0 8\n"
        << "$EndMeshFormat\n"
        << "$PhysicalNames\n"
        << "5\n"
        << "1 1 \"z_min_group\"\n"
        << "1 2 \"r_max_group\"\n"
        << "1 3 \"z_max_group\"\n"
        << "1 4 \"r_min_group\"\n"
        << "2 1 \"domain_group\"\n"
        << "$EndPhysicalNames\n"
        << "$Nodes\n"
        << "4\n"
        << "1 0 0 0\n"
        << "2 1 0 0\n"
        << "3 1 1 0\n"
        << "4 0 1 0\n"
        << "$EndNodes\n"
        << "$Elements\n"
        << "6\n"
        << "1 1 2 1 0 1 2\n"
        << "2 1 2 2 0 2 3\n"
        << "3 1 2 3 0 3 4\n"
        << "4 1 2 4 0 4 1\n"
        << "5 2 2 10 0 1 2 3\n"
        << "6 2 2 10 0 1 3 4\n"
        << "$EndElements\n";
    return path;
}

std::filesystem::path write_imported_tet_mesh(const std::string& name) {
    const auto path = std::filesystem::temp_directory_path() / name;
    std::ofstream file(path);
    file
        << "$MeshFormat\n"
        << "2.2 0 8\n"
        << "$EndMeshFormat\n"
        << "$PhysicalNames\n"
        << "3\n"
        << "2 1 \"z_min_group\"\n"
        << "2 2 \"z_max_group\"\n"
        << "3 1 \"volume_group\"\n"
        << "$EndPhysicalNames\n"
        << "$Nodes\n"
        << "9\n"
        << "1 0 0 0\n"
        << "2 1 0 0\n"
        << "3 1 1 0\n"
        << "4 0 1 0\n"
        << "5 0 0 1\n"
        << "6 1 0 1\n"
        << "7 1 1 1\n"
        << "8 0 1 1\n"
        << "9 0.5 0.5 0.5\n"
        << "$EndNodes\n"
        << "$Elements\n"
        << "24\n"
        << "1 2 2 1 0 1 2 3\n"
        << "2 2 2 1 0 1 3 4\n"
        << "3 2 2 2 0 5 6 7\n"
        << "4 2 2 2 0 5 7 8\n"
        << "5 2 2 3 0 1 4 8\n"
        << "6 2 2 3 0 1 8 5\n"
        << "7 2 2 3 0 2 6 7\n"
        << "8 2 2 3 0 2 7 3\n"
        << "9 2 2 3 0 1 5 6\n"
        << "10 2 2 3 0 1 6 2\n"
        << "11 2 2 3 0 4 3 7\n"
        << "12 2 2 3 0 4 7 8\n"
        << "13 4 2 10 0 1 2 3 9\n"
        << "14 4 2 10 0 1 3 4 9\n"
        << "15 4 2 10 0 5 6 7 9\n"
        << "16 4 2 10 0 5 7 8 9\n"
        << "17 4 2 10 0 1 4 8 9\n"
        << "18 4 2 10 0 1 8 5 9\n"
        << "19 4 2 10 0 2 6 7 9\n"
        << "20 4 2 10 0 2 7 3 9\n"
        << "21 4 2 10 0 1 5 6 9\n"
        << "22 4 2 10 0 1 6 2 9\n"
        << "23 4 2 10 0 4 3 7 9\n"
        << "24 4 2 10 0 4 7 8 9\n"
        << "$EndElements\n";
    return path;
}

std::filesystem::path write_single_tet_boundary_mesh(const std::string& name) {
    const auto path = std::filesystem::temp_directory_path() / name;
    std::ofstream file(path);
    file
        << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
        << "$PhysicalNames\n3\n"
        << "2 1 \"face_a\"\n"
        << "2 2 \"face_b\"\n"
        << "3 1 \"volume\"\n"
        << "$EndPhysicalNames\n"
        << "$Nodes\n4\n"
        << "1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n"
        << "$EndNodes\n"
        << "$Elements\n5\n"
        << "1 2 2 1 0 1 2 3\n"
        << "2 2 2 2 0 1 2 4\n"
        << "3 2 2 2 0 1 3 4\n"
        << "4 2 2 2 0 2 3 4\n"
        << "5 4 2 1 0 1 2 3 4\n"
        << "$EndElements\n";
    return path;
}

} // namespace

TEST_CASE("FieldSolverConfig validates physical contracts and pipeline validates output grids", "[fieldsolver]") {
    auto config = make_config();
    CHECK(config.is_valid());

    config.boundary_conditions.conditions.front().target.clear();
    CHECK_FALSE(config.is_valid());

    config = make_config();
    config.output_grid.z_m = {0.0};
    CHECK(config.is_valid());
    {
        StubBackend backend(true);
        FieldSolverPipeline pipeline(backend);
        CHECK_THROWS_AS(pipeline.run(config), std::invalid_argument);
    }

    config = make_config();
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file.reset();
    CHECK_FALSE(config.is_valid());
}

TEST_CASE("BoundaryConditionSet accepts floating-potential electrodes", "[fieldsolver]") {
    BoundaryConditionSet boundaries;
    boundaries.conditions.push_back({"floating_electrode", BoundaryConditionKind::FloatingPotential, 0.0});

    CHECK(boundaries.is_valid());
}

TEST_CASE("Space-charge correction preserves geometry and boundary kinds", "[fieldsolver][spacecharge]") {
    auto config = make_config();
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, -0.5};
    config.geometry.size_m = {1.0, 2.0};
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 12.0},
        {"z_max", BoundaryConditionKind::Neumann, 0.0, 2.5},
        {"r_max", BoundaryConditionKind::FloatingPotential, 0.0, 0.0, 1.5e-15},
    };
    const auto original = prepare_field_problem(config);
    const auto correction = prepare_space_charge_correction(config);
    CHECK(correction.backend == original.backend);
    CHECK(correction.geometry == original.geometry);
    CHECK(correction.rotational_domain.z_min_m == original.rotational_domain.z_min_m);
    CHECK(correction.rotational_domain.z_max_m == original.rotational_domain.z_max_m);
    CHECK(correction.rotational_domain.r_max_m == original.rotational_domain.r_max_m);
    CHECK(correction.rotational_domain.r_nodes == original.rotational_domain.r_nodes);
    REQUIRE(correction.boundaries.size() == original.boundaries.size());
    for (std::size_t i = 0; i < correction.boundaries.size(); ++i) {
        const auto& boundary = correction.boundaries[i];
        CHECK(boundary.region == original.boundaries[i].region);
        CHECK(boundary.kind == original.boundaries[i].kind);
        CHECK(boundary.potential_V == 0.0);
        CHECK(boundary.normal_dphi_dn_V_per_m == 0.0);
        CHECK(boundary.floating_net_charge_C == 0.0);
    }
    // Preparing the correction must not modify the external-field configuration.
    CHECK(config.boundary_conditions.conditions[0].potential_V == 12.0);
    CHECK(config.boundary_conditions.conditions[1].normal_dphi_dn_V_per_m == 2.5);
    CHECK(config.boundary_conditions.conditions[2].floating_net_charge_C == 1.5e-15);
    config.geometry.size_m[0] = -1.0;
    REQUIRE_THROWS(prepare_space_charge_correction(config));
}

TEST_CASE("PreparedFieldProblem preserves Neumann derivative values", "[fieldsolver]") {
    auto config = make_config();
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"z_max", BoundaryConditionKind::Neumann, 0.0, 2.5},
    };

    const auto problem = prepare_field_problem(config);

    REQUIRE(problem.boundaries.size() == 1);
    CHECK(problem.boundaries.front().region == BoundaryRegion::ZMax);
    CHECK(problem.boundaries.front().kind == BoundaryConditionKind::Neumann);
    CHECK(problem.boundaries.front().normal_dphi_dn_V_per_m == Approx(2.5));
}

TEST_CASE("PreparedFieldProblem preserves floating-potential net charge", "[fieldsolver]") {
    auto config = make_config();
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"r_max", BoundaryConditionKind::FloatingPotential, 0.0, 0.0, 1.5e-15},
    };

    const auto problem = prepare_field_problem(config);

    REQUIRE(problem.boundaries.size() == 1);
    CHECK(problem.boundaries.front().region == BoundaryRegion::RMax);
    CHECK(problem.boundaries.front().kind == BoundaryConditionKind::FloatingPotential);
    CHECK(problem.boundaries.front().floating_net_charge_C == Approx(1.5e-15));
}

TEST_CASE("PreparedFieldProblem validates rotational boundary segment extents", "[fieldsolver]") {
    auto config = make_config();
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};

    BoundaryCondition segment{"r_max", BoundaryConditionKind::Dirichlet, 10.0};
    segment.z_min_m = 0.2;
    segment.z_max_m = 0.4;
    BoundaryCondition lower_wall{"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0};
    lower_wall.z_min_m = 0.0;
    lower_wall.z_max_m = 0.2;
    BoundaryCondition upper_wall{"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0};
    upper_wall.z_min_m = 0.4;
    upper_wall.z_max_m = 1.0;
    config.boundary_conditions.conditions = {segment, lower_wall, upper_wall};
    const auto problem = prepare_field_problem(config);
    REQUIRE(problem.boundaries.front().z_min_m.has_value());
    CHECK(*problem.boundaries.front().z_min_m == Approx(0.2));

    segment.z_max_m = 1.1;
    config.boundary_conditions.conditions = {segment};
    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);

    segment.target = "z_min";
    segment.z_max_m = 0.4;
    config.boundary_conditions.conditions = {segment};
    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);

    BoundaryCondition radial_segment{"z_min", BoundaryConditionKind::Dirichlet, 10.0};
    radial_segment.r_min_m = 0.2;
    radial_segment.r_max_m = 0.4;
    BoundaryCondition inner_plane{"z_min", BoundaryConditionKind::Neumann, 0.0, 0.0};
    inner_plane.r_min_m = 0.0;
    inner_plane.r_max_m = 0.2;
    BoundaryCondition outer_plane{"z_min", BoundaryConditionKind::Neumann, 0.0, 0.0};
    outer_plane.r_min_m = 0.4;
    outer_plane.r_max_m = 1.0;
    config.boundary_conditions.conditions = {radial_segment, inner_plane, outer_plane};
    const auto radial_problem = prepare_field_problem(config);
    REQUIRE(radial_problem.boundaries.front().r_min_m.has_value());
    CHECK(*radial_problem.boundaries.front().r_min_m == Approx(0.2));

    radial_segment.r_max_m = 1.1;
    config.boundary_conditions.conditions = {radial_segment};
    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);
}

TEST_CASE("PreparedFieldProblem rejects invalid rotational segment partitions", "[fieldsolver]") {
    auto config = make_config();
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};

    BoundaryCondition first{"r_max", BoundaryConditionKind::Dirichlet, 10.0};
    first.z_min_m = 0.0;
    first.z_max_m = 0.4;
    BoundaryCondition second{"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0};
    second.z_min_m = 0.4;
    second.z_max_m = 1.0;
    config.boundary_conditions.conditions = {first, second};
    CHECK_NOTHROW(prepare_field_problem(config));

    second.z_min_m = 0.35;
    config.boundary_conditions.conditions = {first, second};
    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);

    second.z_min_m = 0.5;
    config.boundary_conditions.conditions = {first, second};
    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);
}

TEST_CASE("PreparedFieldProblem rejects r_min boundary on symmetry axis", "[fieldsolver]") {
    auto config = make_config();
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"r_min", BoundaryConditionKind::Dirichlet, 1.0},
    };

    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);
}

TEST_CASE("PreparedFieldProblem validates embedded rotational electrodes", "[fieldsolver]") {
    auto config = make_config();
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.rotational_embedded_electrodes = {
        {"guard", RotationalEmbeddedPrimitiveKind::Ring, 0.2, 0.3, 0.4, 0.6},
    };
    config.boundary_conditions.conditions = {
        {"embedded:guard", BoundaryConditionKind::Dirichlet, 5.0},
    };

    const auto problem = prepare_field_problem(config);
    REQUIRE(problem.rotational_embedded_electrodes.size() == 1);
    REQUIRE(problem.boundaries.size() == 1);
    CHECK(problem.boundaries.front().region == BoundaryRegion::Embedded);
    CHECK(problem.boundaries.front().embedded_id == "guard");

    config.boundary_conditions.conditions = {
        {"embedded:guard", BoundaryConditionKind::Neumann, 0.0, 0.0},
    };
    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);

    config.boundary_conditions.conditions = {
        {"embedded:guard", BoundaryConditionKind::Dirichlet, 5.0},
    };
    config.rotational_embedded_electrodes.push_back(
        {"overlap", RotationalEmbeddedPrimitiveKind::Disk, 0.25, 0.4, 0.45, 0.55});
    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);

    config.rotational_embedded_electrodes = {
        {"touching_outer", RotationalEmbeddedPrimitiveKind::Ring, 0.2, 1.0, 0.4, 0.6},
    };
    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);
}

TEST_CASE("FieldSolverPipeline rejects invalid or unsupported configs before solving", "[fieldsolver]") {
    StubBackend backend(true);
    FieldSolverPipeline pipeline(backend);

    auto invalid = make_config();
    invalid.output_grid.x_m.clear();
    CHECK_THROWS_AS(pipeline.run(invalid), std::invalid_argument);

    StubBackend unsupported(false);
    FieldSolverPipeline unsupported_pipeline(unsupported);
    CHECK_THROWS_AS(unsupported_pipeline.run(make_config()), std::invalid_argument);
}

TEST_CASE("FieldSolverPipeline returns a valid runtime field solution", "[fieldsolver]") {
    StubBackend backend(true);
    FieldSolverPipeline pipeline(backend);

    auto solution = pipeline.run(make_config());

    REQUIRE(solution.is_valid());
    CHECK(solution.metadata.source_backend == "stub");
    CHECK(solution.field.Ex.size() == 8);
}

TEST_CASE("Standalone FieldSolver solves once and samples each Cartesian output", "[fieldsolver]") {
    auto config = make_public_standalone_config();
    config.outputs = {
        make_cartesian_output("count_cart_a"),
        make_cartesian_output("count_cart_b"),
        make_cartesian_output("count_cart_c"),
    };
    StubBackend backend(true);

    const auto result = run_fieldsolver_with_backend(config, backend);

    CHECK(result.written_outputs.size() == 3);
    CHECK(backend.solve_count == 1);
    CHECK(backend.sample_count == 3);
    for (const auto& output : config.outputs) {
        std::filesystem::remove(output.path);
    }
}

TEST_CASE("Standalone FieldSolver exports native RZ without extra Cartesian sampling", "[fieldsolver]") {
    auto config = make_public_standalone_config();
    config.outputs = {
        make_cartesian_output("count_cart_d"),
        make_cartesian_output("count_cart_e"),
        make_rz_output("count_rz"),
    };
    StubBackend backend(true, true);

    const auto result = run_fieldsolver_with_backend(config, backend);

    CHECK(result.written_outputs.size() == 3);
    CHECK(backend.solve_count == 1);
    CHECK(backend.sample_count == 2);
    for (const auto& output : config.outputs) {
        std::filesystem::remove(output.path);
    }
}

TEST_CASE("Standalone FieldSolver native-only run performs no Cartesian sampling", "[fieldsolver]") {
    auto config = make_public_standalone_config();
    config.outputs = {make_rz_output("count_rz_only")};
    StubBackend backend(true, true);

    const auto result = run_fieldsolver_with_backend(config, backend);

    CHECK(result.written_outputs.size() == 1);
    CHECK(backend.solve_count == 1);
    CHECK(backend.sample_count == 0);
    for (const auto& output : config.outputs) {
        std::filesystem::remove(output.path);
    }
}

TEST_CASE("Standalone FieldSolver rejects unsupported native output before solving", "[fieldsolver]") {
    auto config = make_public_standalone_config();
    config.backend = PublicFieldSolverBackend::FemTet;
    config.outputs = {make_rz_output("unsupported_rz")};
    StubBackend backend(true, true);

    CHECK_THROWS_WITH(run_fieldsolver_with_backend(config, backend),
                      Catch::Matchers::ContainsSubstring("native rotational RZ"));
    CHECK(backend.solve_count == 0);
}

TEST_CASE("TetMeshIO rejects duplicate same-dimension physical groups", "[fieldsolver]") {
    const auto path = write_imported_tet_mesh("icarion_fieldsolver_duplicate_physical.msh");
    {
        std::ofstream file(path);
        file
            << "$MeshFormat\n"
            << "2.2 0 8\n"
            << "$EndMeshFormat\n"
            << "$PhysicalNames\n"
            << "2\n"
            << "2 1 \"first\"\n"
            << "2 1 \"second\"\n"
            << "$EndPhysicalNames\n"
            << "$Nodes\n"
            << "4\n"
            << "1 0 0 0\n"
            << "2 1 0 0\n"
            << "3 0 1 0\n"
            << "4 0 0 1\n"
            << "$EndNodes\n"
            << "$Elements\n"
            << "2\n"
            << "1 2 2 1 0 1 2 3\n"
            << "2 4 2 10 0 1 2 3 4\n"
            << "$EndElements\n";
    }

    CHECK_THROWS_WITH(load_gmsh2_tet_mesh(path.string()),
                      Catch::Matchers::ContainsSubstring("Duplicate Gmsh physical group"));
    std::filesystem::remove(path);
}

TEST_CASE("Standalone FieldSolver writes Cartesian and native outputs", "[fieldsolver]") {
    const std::filesystem::path cartesian_path = ICARION::tests::temporary_path("icarion_fieldsolver_standalone_cart.h5");
    const std::filesystem::path rz_path = ICARION::tests::temporary_path("icarion_fieldsolver_standalone_rz.h5");
    auto config = make_public_standalone_config();

    PublicFieldSolverOutput cartesian;
    cartesian.id = "runtime";
    cartesian.kind = PublicOutputKind::CartesianFieldArray;
    cartesian.path = cartesian_path.string();
    cartesian.grid = PublicOutputGrid{};
    cartesian.grid->x_m = {-0.5, 0.0, 0.5};
    cartesian.grid->y_m = {-0.5, 0.0, 0.5};
    cartesian.grid->z_m = {0.0, 0.5, 1.0};
    PublicFieldSolverOutput diagnostic;
    diagnostic.id = "diagnostic";
    diagnostic.kind = PublicOutputKind::RotationalSymmetricRZ;
    diagnostic.path = rz_path.string();
    config.outputs = {cartesian, diagnostic};

    const auto result = run_fieldsolver(config);

    CHECK(result.written_outputs.size() == 2);
    CHECK(std::filesystem::exists(cartesian_path));
    CHECK(std::filesystem::exists(rz_path));
    std::filesystem::remove(cartesian_path);
    std::filesystem::remove(rz_path);
}

TEST_CASE("Standalone FieldSolver supports native-only output", "[fieldsolver]") {
    const std::filesystem::path rz_path = ICARION::tests::temporary_path("icarion_fieldsolver_native_only.h5");
    auto config = make_public_standalone_config();
    PublicFieldSolverOutput diagnostic;
    diagnostic.id = "diagnostic";
    diagnostic.kind = PublicOutputKind::RotationalSymmetricRZ;
    diagnostic.path = rz_path.string();
    config.outputs = {diagnostic};

    const auto result = run_fieldsolver(config);

    REQUIRE(result.written_outputs.size() == 1);
    CHECK(result.written_outputs.front() == rz_path);
    CHECK(std::filesystem::exists(rz_path));
    std::filesystem::remove(rz_path);
}

TEST_CASE("RotationalSymmetricFiniteDifferenceBackend solves a parallel-plate field", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max", BoundaryConditionKind::Neumann, 0.0},
    };
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {-0.5, 0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFiniteDifferenceBackend backend;
    FieldSolverPipeline pipeline(backend);
    auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    CHECK(solution.metadata.source_backend == "rotational_symmetric_fd");

    const Vec3 center{0.0, 0.0, 0.5};
    const auto field = interpolate_field(solution.field, center);
    CHECK(field.x == Approx(0.0).margin(1e-8));
    CHECK(field.y == Approx(0.0).margin(1e-8));
    CHECK(field.z == Approx(10.0).margin(1e-2));
}

TEST_CASE("RotationalSymmetricFemBackend solves a parallel-plate field through prepared contract", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFem;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
    };
    config.numerics.r_nodes = 17;
    config.numerics.z_nodes = 33;
    config.numerics.tolerance = 1e-10;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {-0.5, 0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFemBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    CHECK(solution.metadata.source_backend == "rotational_symmetric_fem");
    CHECK(solution.metadata.solver_stopping_measure == "recursive_residual_l2_relative_to_rhs");
    CHECK_FALSE(solution.metadata.solver_relaxation.has_value());
    CHECK(solution.metadata.solver_preconditioner == "none");
    CHECK(solution.metadata.solver_converged == 1);
    REQUIRE(solution.rotational_symmetric_field.has_value());
    const auto field = interpolate_field(solution.field, Vec3{0.0, 0.0, 0.5});
    CHECK(field.x == Approx(0.0).margin(1e-8));
    CHECK(field.y == Approx(0.0).margin(1e-8));
    CHECK(field.z == Approx(10.0).margin(2e-1));
}

TEST_CASE("RZ FEM relative convergence preserves voltage scaling", "[fieldsolver][rz-relative]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFem;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 1.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
    };
    config.numerics.r_nodes = 9;
    config.numerics.z_nodes = 17;
    config.numerics.tolerance = 1e-6;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {0.0, 0.25, 0.5};
    config.output_grid.y_m = {0.0, 0.25, 0.5};
    config.output_grid.z_m = {0.25, 0.5, 0.75};
    RotationalSymmetricFemBackend backend;
    FieldSolverPipeline pipeline(backend);

    SECTION("Nonzero amplitudes have the same normalized potential and field") {
        const auto reference = pipeline.run(config);
        REQUIRE(reference.rotational_symmetric_field.has_value());
        const auto& normal = *reference.rotational_symmetric_field;
        // Linear phi=1-z is represented exactly by P1 triangles. These bounds
        // allow algebraic error from tol=1e-6 and its amplification by spatial
        // differentiation (dz=1/16), not discretization error or a voltage floor.
        constexpr double potential_bound = 1e-4;
        constexpr double field_bound = 1e-3;
        for (const double scale : {1e-8, 1e-180, 1e180}) {
            CAPTURE(scale);
            config.boundary_conditions.conditions.front().potential_V = scale;
            const auto solution = pipeline.run(config);
            REQUIRE(solution.rotational_symmetric_field.has_value());
            CHECK(solution.metadata.solver_stopping_measure == "recursive_residual_l2_relative_to_rhs");
            CHECK(solution.metadata.solver_converged == 1);
            const auto& scaled = *solution.rotational_symmetric_field;
            for (std::size_t i = 0; i < normal.potential_V.size(); ++i) {
                const auto iz = i / static_cast<std::size_t>(normal.nr);
                const double phi = scaled.potential_V[i] / scale;
                const double er = scaled.electric_r_V_per_m[i] / scale;
                const double ez = scaled.electric_z_V_per_m[i] / scale;
                CHECK(std::isfinite(phi));
                CHECK(phi == Approx(normal.potential_V[i]).margin(potential_bound));
                CHECK(phi == Approx(1.0 - normal.z_m[iz]).margin(potential_bound));
                CHECK(er == Approx(normal.electric_r_V_per_m[i]).margin(field_bound));
                CHECK(ez == Approx(normal.electric_z_V_per_m[i]).margin(field_bound));
                CHECK(er == Approx(0.0).margin(field_bound));
                CHECK(ez == Approx(1.0).margin(field_bound));
            }
            const auto field = interpolate_field(solution.field, Vec3{0.25, 0.25, 0.5});
            CHECK(field.z / scale == Approx(1.0).margin(field_bound));
        }
    }
    SECTION("Zero RHS returns an exact zero field and potential") {
        config.boundary_conditions.conditions.front().potential_V = 0.0;
        config.numerics.max_iterations = 1;
        const auto solution = pipeline.run(config);
        REQUIRE(solution.rotational_symmetric_field.has_value());
        CHECK(solution.metadata.solver_converged == 1);
        const auto& rz = *solution.rotational_symmetric_field;
        for (const auto* values : {&rz.potential_V, &rz.electric_r_V_per_m, &rz.electric_z_V_per_m}) {
            for (const double value : *values) CHECK(value == 0.0);
        }
    }
    SECTION("Iteration exhaustion still throws at normal and small amplitude") {
        config.numerics.max_iterations = 1;
        for (const double scale : {1.0, 1e-8}) {
            config.boundary_conditions.conditions.front().potential_V = scale;
            CHECK_THROWS_WITH(pipeline.run(config),
                Catch::Matchers::ContainsSubstring("Rotational FEM solve failed after 1 iterations; relative residual="));
        }
    }
}

TEST_CASE("RotationalSymmetricFemBackend rejects unsupported prepared features", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFem;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"outer_box", BoundaryConditionKind::Dirichlet, 0.0},
    };
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {-0.5, 0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFemBackend backend;
    FieldSolverPipeline pipeline(backend);
    CHECK_THROWS_AS(pipeline.run(config), std::invalid_argument);

    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"embedded:guard", BoundaryConditionKind::Neumann, 0.0, 0.0},
    };
    config.rotational_embedded_electrodes = {
        {"guard", RotationalEmbeddedPrimitiveKind::Ring, 0.2, 0.3, 0.4, 0.6},
    };
    CHECK_THROWS_AS(pipeline.run(config), std::invalid_argument);
}

TEST_CASE("RotationalSymmetricFemBackend supports zero-charge floating sidewall", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFem;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max", BoundaryConditionKind::FloatingPotential, 0.0, 0.0, 0.0},
    };
    config.numerics.r_nodes = 17;
    config.numerics.z_nodes = 33;
    config.numerics.tolerance = 1e-10;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {-0.5, 0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFemBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    REQUIRE(solution.rotational_symmetric_field.has_value());
    const auto field = interpolate_field(solution.field, Vec3{0.0, 0.0, 0.5});
    CHECK(field.x == Approx(0.0).margin(1e-8));
    CHECK(field.y == Approx(0.0).margin(1e-8));
    CHECK(field.z > 0.0);
    CHECK(field.z == Approx(10.0).margin(5e-1));

    const auto& rz = *solution.rotational_symmetric_field;
    const auto first = rz.potential_V[static_cast<std::size_t>(rz.nr - 1)
                                      + static_cast<std::size_t>(rz.nr)];
    const auto second = rz.potential_V[static_cast<std::size_t>(rz.nr - 1)
                                       + static_cast<std::size_t>(rz.nr) * (rz.nz - 2)];
    CHECK(first == Approx(second).margin(1e-8));
}

TEST_CASE("RotationalSymmetricFemBackend supports embedded Dirichlet conductors", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFem;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.rotational_embedded_electrodes = {
        {"guard", RotationalEmbeddedPrimitiveKind::Ring, 0.35, 0.45, 0.45, 0.55},
    };
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0},
        {"embedded:guard", BoundaryConditionKind::Dirichlet, 10.0},
    };
    config.numerics.r_nodes = 41;
    config.numerics.z_nodes = 41;
    config.numerics.tolerance = 1e-10;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFemBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    REQUIRE(solution.rotational_symmetric_field.has_value());
    const auto& rz = *solution.rotational_symmetric_field;
    const auto center_idx = static_cast<std::size_t>(16) + static_cast<std::size_t>(rz.nr) * 20;
    CHECK(rz.potential_V[center_idx] == Approx(10.0).margin(1e-10));
}

TEST_CASE("RotationalSymmetricFemBackend keeps embedded floating conductors equipotential", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFem;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.rotational_embedded_electrodes = {
        {"floating_guard", RotationalEmbeddedPrimitiveKind::Ring, 0.35, 0.45, 0.45, 0.55},
    };
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0},
        {"embedded:floating_guard", BoundaryConditionKind::FloatingPotential, 0.0, 0.0, 0.0},
    };
    config.numerics.r_nodes = 41;
    config.numerics.z_nodes = 41;
    config.numerics.tolerance = 1e-10;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFemBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    REQUIRE(solution.rotational_symmetric_field.has_value());
    const auto& rz = *solution.rotational_symmetric_field;
    const auto first = rz.potential_V[static_cast<std::size_t>(15) + static_cast<std::size_t>(rz.nr) * 18];
    const auto second = rz.potential_V[static_cast<std::size_t>(18) + static_cast<std::size_t>(rz.nr) * 22];
    CHECK(first == Approx(second).margin(1e-8));
}

TEST_CASE("RotationalSymmetricFemBackend solves imported Gmsh RZ mesh physical groups", "[fieldsolver]") {
    const auto mesh_path = write_imported_rz_mesh("icarion_fieldsolver_imported_rz.msh");
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFem;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::Dirichlet, 10.0},
        {"z_max_group", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max_group", BoundaryConditionKind::Neumann, 0.0, 0.0},
    };
    config.output_grid.x_m = {0.0, 0.5};
    config.output_grid.y_m = {0.0, 0.25};
    config.output_grid.z_m = {0.0, 0.5, 1.0};
    config.numerics.tolerance = 1e-12;
    config.numerics.max_iterations = 20000;

    RotationalSymmetricFemBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    REQUIRE(solution.rotational_symmetric_field.has_value());
    CHECK(solution.rotational_symmetric_field->nr == config.numerics.r_nodes);
    CHECK(solution.rotational_symmetric_field->nz == config.numerics.z_nodes);
    const auto field = interpolate_field(solution.field, Vec3{0.0, 0.0, 0.5});
    CHECK(field.x == Approx(0.0).margin(1e-8));
    CHECK(field.y == Approx(0.0).margin(1e-8));
    CHECK(field.z == Approx(10.0).margin(1e-8));
    std::filesystem::remove(mesh_path);
}

TEST_CASE("FemTetBackend solves imported Gmsh tetra mesh physical groups", "[fieldsolver]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_imported_tet.msh");
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::FemTet;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max_group", BoundaryConditionKind::Dirichlet, 1.0},
    };
    config.output_grid.x_m = {0.25, 0.75};
    config.output_grid.y_m = {0.25, 0.75};
    config.output_grid.z_m = {0.25, 0.75};
    config.numerics.tolerance = 1e-12;
    config.numerics.max_iterations = 20000;

    FemTetBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    CHECK(solution.metadata.source_backend == "fem_tet");
    REQUIRE(solution.metadata.solver_iterations.has_value());
    REQUIRE(solution.metadata.solver_relative_residual.has_value());
    CHECK(*solution.metadata.solver_relative_residual <= config.numerics.tolerance);
    CHECK(solution.metadata.solver_preconditioner == "none");
    CHECK(solution.metadata.solver_converged == 1);
    CHECK_FALSE(solution.metadata.estimated_matrix_storage_bytes.has_value());
    CHECK_FALSE(solution.rotational_symmetric_field.has_value());
    const auto field = interpolate_field(solution.field, Vec3{0.5, 0.5, 0.5});
    CHECK(field.x == Approx(0.0).margin(1e-10));
    CHECK(field.y == Approx(0.0).margin(1e-10));
    CHECK(field.z == Approx(-1.0).margin(1e-10));
    CHECK(solution.field.phi.front() == Approx(0.25).margin(1e-10));

    std::filesystem::remove(mesh_path);
}

TEST_CASE("FemTetBackend assembles P1 point charges with SI weak-form scaling",
          "[fieldsolver][spacecharge]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_point_sources.msh");
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::FemTet;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::Dirichlet, 12.0},
        {"z_max_group", BoundaryConditionKind::Dirichlet, 12.0},
    };
    config.numerics.tolerance = 1e-12;
    const auto correction = prepare_space_charge_correction(config);
    FemTetBackend backend;
    const auto center_potential = [&](const std::vector<ICARION::fieldsolver::fem_tet::TetPointCharge>& sources) {
        const auto solved = backend.solve_with_point_charges(correction, sources);
        const auto* tet_field = dynamic_cast<const ISolvedTetField*>(solved.get());
        REQUIRE(tet_field != nullptr);
        const auto values = tet_field->sample_points({Vec3{0.5, 0.5, 0.5}});
        REQUIRE(values.front().valid);
        return values.front().potential_V;
    };
    // All eight corner DOFs are fixed. Twelve tetrahedra of volume 1/12 m^3,
    // each with |grad N_center|=2/m, give K_center,center = 4 m.
    // At the central vertex partition of unity deposits the entire charge there.
    for (const double charge : {1e-15, -1e-15, 1e-24}) {
        CHECK(center_potential({{Vec3{0.5, 0.5, 0.5}, charge}}) ==
              Approx(charge / (4.0 * EPSILON_0)).epsilon(1e-10));
        // Halfway to the lower face: N_center=1/2, remaining load on fixed DOFs.
        CHECK(center_potential({{Vec3{0.5, 0.5, 0.25}, charge}}) ==
              Approx(charge / (8.0 * EPSILON_0)).epsilon(1e-10));
    }
    CHECK(center_potential({}) == 0.0);
    CHECK(center_potential({{Vec3{0.5, 0.5, 0.5}, 1e-15},
                            {Vec3{0.5, 0.5, 0.5}, -1e-15}}) == 0.0);
    REQUIRE_THROWS(center_potential({{Vec3{2.0, 0.5, 0.5}, 1e-15}}));
    REQUIRE_THROWS(center_potential({{Vec3{0.5, 0.5, 0.5},
                                      std::numeric_limits<double>::infinity()}}));
    auto p2 = correction;
    p2.fem_element_order = 2;
    REQUIRE_THROWS(backend.solve_with_point_charges(p2, {{Vec3{0.5, 0.5, 0.5}, 1e-15}}));
    const double charge = 1e-15;
    const auto total = backend.solve_with_point_charges(
        prepare_field_problem(config), {{Vec3{0.5, 0.5, 0.5}, charge}});
    const auto* total_tet = dynamic_cast<const ISolvedTetField*>(total.get());
    REQUIRE(total_tet != nullptr);
    CHECK(total_tet->sample_points({Vec3{0.5, 0.5, 0.5}}).front().potential_V ==
          Approx(12.0 + charge / (4.0 * EPSILON_0)).epsilon(1e-12));
    // Tying floating nodes together does not fix the constant-potential gauge.
    config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::FloatingPotential, 0.0},
        {"z_max_group", BoundaryConditionKind::FloatingPotential, 0.0},
    };
    REQUIRE_THROWS(backend.solve_with_point_charges(
        prepare_space_charge_correction(config), {{Vec3{0.5, 0.5, 0.5}, charge}}));
    std::filesystem::remove(mesh_path);
}

TEST_CASE("FEM reaction coupling retains own electrode response without Coulomb self force",
          "[fieldsolver][spacecharge]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_reaction.msh");
    FieldSolverConfig config;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::Dirichlet, 12.0},
        {"z_max_group", BoundaryConditionKind::Dirichlet, -3.0},
        {"3", BoundaryConditionKind::Dirichlet, 5.0},
    };
    const auto problem = prepare_space_charge_correction(config);
    using ICARION::physics::SpaceChargeFemReactionModel;
    ICARION::core::IonState ion;
    ion.pos = {0.5, 0.5, 0.25};
    ion.ion_charge_C = 1e-15;
    ion.mass_kg = AMU_TO_KG;
    ion.active = true;
    ion.born = true;
    auto ions = ICARION::core::IonEnsemble::from_legacy({ion});
    ICARION::fieldsolver::fem_tet::reset_tet_spatial_index_build_count_for_tests();
    SpaceChargeFemReactionModel model(problem);
    model.update_fields(ions, 0.0);
    const auto field = model.sample_electric_field(0);
    CHECK(model.last_timings().completed);
    CHECK(model.last_timings().active_ions == 1);
    CHECK(model.last_timings().reaction.mesh_nodes == 9);
    CHECK(model.last_timings().reaction.free_dofs == 1);
    CHECK(model.last_timings().total_seconds >= model.last_timings().pairs_seconds);
    // Discrete cube solution: each z face has constant Coulomb potential at
    // its four vertices, and the central node has their arithmetic mean.
    const double target_gradient = -COULOMB_CONST * ion.ion_charge_C *
        (1.0 / std::sqrt(0.5 + 0.25 * 0.25) - 1.0 / std::sqrt(0.5 + 0.75 * 0.75));
    // Add the derivative of the nodal boundary data as the source moves.
    const double expected = 0.5 * target_gradient + 0.5 * COULOMB_CONST * ion.ion_charge_C *
        0.25 * 0.75 * (std::pow(0.5 + 0.75 * 0.75, -1.5) - std::pow(0.5 + 0.25 * 0.25, -1.5));
    CHECK(field.z == Approx(expected).epsilon(1e-10));
    CHECK(field.z < 0.0);
    // This triangulation does not preserve lateral reflection symmetry of the
    // discrete source response. All-axis energy derivatives are tested separately.
    CHECK(std::isfinite(field.x));
    ions.pos_z_data()[0] = 0.5;
    model.update_fields(ions, 1.0);
    CHECK(model.sample_electric_field(0).z == Approx(0.0).margin(1e-15));
    CHECK(ICARION::fieldsolver::fem_tet::tet_spatial_index_build_count_for_tests() == 1);
    ions.born_data()[0] = 0;
    ions.pos_z_data()[0] = 2.0; // Excluded sources need not lie in this mesh.
    model.update_fields(ions, 2.0);
    CHECK(model.sample_electric_field(0).z == 0.0);
    ions.born_data()[0] = 1;
    REQUIRE_THROWS(model.update_fields(ions, 3.0));
    CHECK_FALSE(model.last_timings().completed);
    REQUIRE_THROWS(model.sample_electric_field(0)); // No stale field after failure.
    ions.pos_z_data()[0] = 0.0;
    REQUIRE_THROWS(model.update_fields(ions, 4.0));
    auto second = ion;
    second.pos.z = 0.75;
    auto pair = ICARION::core::IonEnsemble::from_legacy({ion, second});
    ICARION::fieldsolver::fem_tet::FemTetReactionSolver reaction(problem);
    const auto response = reaction.energy_consistent_fields(
        {{ion.pos, ion.ion_charge_C}, {second.pos, second.ion_charge_C}});
    model.update_fields(pair, 5.0);
    CHECK(model.sample_electric_field(0).z ==
          Approx(response[0].z - COULOMB_CONST * second.ion_charge_C / 0.25).epsilon(1e-10));
    CHECK(model.sample_electric_field(1).z ==
          Approx(response[1].z + COULOMB_CONST * ion.ion_charge_C / 0.25).epsilon(1e-10));
    pair.active_data()[1] = 0;
    model.update_fields(pair, 6.0);
    CHECK(model.sample_electric_field(0).z == Approx(expected).epsilon(1e-10));
    CHECK(model.sample_electric_field(1).z == 0.0);
    pair.active_data()[1] = 1;
    pair.pos_z_data()[1] = ion.pos.z;
    REQUIRE_THROWS(model.update_fields(pair, 7.0));
    auto p2 = problem;
    p2.fem_element_order = 2;
    REQUIRE_THROWS(SpaceChargeFemReactionModel(p2));
    config.boundary_conditions.conditions.pop_back();
    REQUIRE_THROWS(SpaceChargeFemReactionModel(prepare_space_charge_correction(config)));
    config.boundary_conditions.conditions[0].kind = BoundaryConditionKind::FloatingPotential;
    REQUIRE_THROWS(SpaceChargeFemReactionModel(prepare_space_charge_correction(config)));
    std::filesystem::remove(mesh_path);
}

TEST_CASE("SimulationEngine stages drive FEM electrode-response trajectories",
          "[fieldsolver][spacecharge][integration]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_reaction_trajectory.msh");
    FieldSolverConfig field_config;
    field_config.geometry.kind = GeometryKind::ImportedMesh;
    field_config.geometry.mesh_file = mesh_path.string();
    field_config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max_group", BoundaryConditionKind::Dirichlet, 0.0},
        {"3", BoundaryConditionKind::Dirichlet, 0.0},
    };
    for (const bool adaptive : {false, true}) {
        ICARION::config::FullConfig cfg;
        cfg.simulation.total_time_s = 2e-3;
        cfg.simulation.dt_s = 1e-3;
        cfg.simulation.integrator = adaptive ? "RK45" : "RK4";
        cfg.simulation.write_interval = 1;
        cfg.simulation.compute_derived();
        cfg.physics.collision_model = ICARION::config::CollisionModel::NoCollisions;
        cfg.physics.enable_reactions = false;
        cfg.output.folder = std::filesystem::temp_directory_path().string();
        cfg.output.trajectory_file = adaptive ? "icarion_reaction_rk45_test.h5"
                                               : "icarion_reaction_rk4_test.h5";
        ICARION::config::DomainConfig domain;
        domain.name = "reaction_test";
        domain.instrument = ICARION::config::Instrument::IMS;
        domain.geometry.radius_m = 2.0;
        domain.geometry.length_m = 1.0;
        domain.finalize();
        cfg.domains.push_back(domain);
        auto model = std::make_shared<ICARION::physics::SpaceChargeFemReactionModel>(
            prepare_space_charge_correction(field_config));
        auto registry = std::make_shared<ICARION::physics::ForceRegistry>(cfg.domains[0]);
        registry->set_space_charge_model(model);
        auto reactions = std::make_shared<ICARION::physics::NoReactionHandler>();
        ICARION::core::IonState ion;
        ion.pos = {0.5, 0.5, 0.25};
        ion.vel = {0.0, 0.0, 0.0};
        ion.ion_charge_C = ELEM_CHARGE_C;
        ion.mass_kg = AMU_TO_KG;
        ion.active = true;
        ion.born = true;
        ion.current_domain_index = 0;
        auto ions = ICARION::core::IonEnsemble::from_legacy({ion});
        const auto run = [&](auto strategy) {
            ICARION::integrator::SimulationEngine engine(cfg, {registry}, strategy, nullptr, reactions);
            return engine.run(ions);
        };
        const auto result = adaptive
            ? run(std::make_shared<ICARION::integrator::RK45Strategy>())
            : run(std::make_shared<ICARION::integrator::RK4Strategy>());
        CHECK(result.pos_z_data()[0] < ion.pos.z);
        CHECK(std::isfinite(result.pos_z_data()[0]));
        CHECK(model->updates() >= 4);
        CHECK(result.time_data()[0] == Approx(cfg.simulation.total_time_s).epsilon(1e-12));
        const double target_field = -COULOMB_CONST * ion.ion_charge_C *
            (1.0 / std::sqrt(0.5 + 0.25 * 0.25) - 1.0 / std::sqrt(0.5 + 0.75 * 0.75));
        const double initial_field = 0.5 * target_field + 0.5 * COULOMB_CONST * ion.ion_charge_C *
            0.25 * 0.75 * (std::pow(0.5 + 0.75 * 0.75, -1.5) - std::pow(0.5 + 0.25 * 0.25, -1.5));
        const double initial_acceleration = ion.ion_charge_C * initial_field / ion.mass_kg;
        CHECK(result.vel_z_data()[0] == Approx(initial_acceleration * cfg.simulation.total_time_s)
              .epsilon(1e-4));
        {
            H5::H5File output((std::filesystem::path(cfg.output.folder) /
                              cfg.output.trajectory_file).string(), H5F_ACC_RDONLY);
            const auto times_dataset = output.openDataSet("/trajectory/time");
            hsize_t count = 0;
            times_dataset.getSpace().getSimpleExtentDims(&count);
            REQUIRE(count > 0);
            std::vector<double> times(static_cast<std::size_t>(count));
            times_dataset.read(times.data(), H5::PredType::NATIVE_DOUBLE);
            CHECK(times.back() == Approx(cfg.simulation.total_time_s));
            const auto positions_dataset = output.openDataSet("/trajectory/positions");
            hsize_t shape[3]{};
            REQUIRE(positions_dataset.getSpace().getSimpleExtentNdims() == 3);
            positions_dataset.getSpace().getSimpleExtentDims(shape);
            REQUIRE(shape[0] == count);
            REQUIRE(shape[1] == 1);
            REQUIRE(shape[2] == 3);
            std::vector<double> positions(static_cast<std::size_t>(count * 3));
            positions_dataset.read(positions.data(), H5::PredType::NATIVE_DOUBLE);
            CHECK(positions.back() == Approx(result.pos_z_data()[0]).epsilon(1e-12));
        }
        std::filesystem::remove(std::filesystem::path(cfg.output.folder) / cfg.output.trajectory_file);
    }
    std::filesystem::remove(mesh_path);
}

TEST_CASE("FemTetBackend supports zero-charge floating physical groups", "[fieldsolver]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_imported_tet_floating.msh");
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::FemTet;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max_group", BoundaryConditionKind::FloatingPotential, 0.0, 0.0, 0.0},
    };
    config.output_grid.x_m = {0.25, 0.75};
    config.output_grid.y_m = {0.25, 0.75};
    config.output_grid.z_m = {0.25, 0.75};
    config.numerics.tolerance = 1e-12;
    config.numerics.max_iterations = 20000;

    FemTetBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    for (const auto potential : solution.field.phi) {
        CHECK(potential == Approx(0.0).margin(1e-10));
    }
    for (const auto ez : solution.field.Ez) {
        CHECK(ez == Approx(0.0).margin(1e-10));
    }
    std::filesystem::remove(mesh_path);
}

TEST_CASE("FieldSolver public imported mesh electrodes resolve physical groups", "[fieldsolver]") {
    const auto mesh_path = write_imported_rz_mesh("icarion_fieldsolver_public_imported_rz.msh");
    PublicFieldSolverConfig public_config;
    public_config.backend = PublicFieldSolverBackend::RotationalSymmetricFem;
    public_config.geometry.type = PublicGeometryType::ImportedMesh;
    public_config.geometry.mesh_file = mesh_path.string();
    public_config.geometry.electrodes = {
        PublicElectrode{"inlet", "", std::nullopt, "", "", "z_min_group"},
        PublicElectrode{"outlet", "", std::nullopt, "", "", "z_max_group"},
        PublicElectrode{"wall", "", std::nullopt, "", "", "r_max_group"},
    };
    PublicBoundaryCondition inlet;
    inlet.target = "inlet";
    inlet.type = PublicBoundaryType::Dirichlet;
    inlet.potential_V = 10.0;
    PublicBoundaryCondition outlet;
    outlet.target = "outlet";
    outlet.type = PublicBoundaryType::Dirichlet;
    outlet.potential_V = 0.0;
    PublicBoundaryCondition wall;
    wall.target = "wall";
    wall.type = PublicBoundaryType::Neumann;
    wall.normal_dphi_dn_V_per_m = 0.0;
    public_config.boundaries = {inlet, outlet, wall};
    PublicFieldSolverOutput output;
    output.id = "cartesian";
    output.kind = PublicOutputKind::CartesianFieldArray;
    output.path = ICARION::tests::temporary_path("icarion_fieldsolver_public_imported_rz.h5");
    output.grid = PublicOutputGrid{};
    output.grid->x_m = {0.0, 0.5};
    output.grid->y_m = {0.0, 0.25};
    output.grid->z_m = {0.0, 0.5, 1.0};
    public_config.outputs = {output};

    const auto internal_config = make_internal_fieldsolver_config(public_config, "cartesian");
    RotationalSymmetricFemBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(internal_config);

    REQUIRE(solution.is_valid());
    const auto field = interpolate_field(solution.field, Vec3{0.0, 0.0, 0.5});
    CHECK(field.z == Approx(10.0).margin(1e-8));
    std::filesystem::remove(mesh_path);
}

TEST_CASE("Standalone FieldSolver writes imported fem_tet Cartesian output", "[fieldsolver]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_runner_imported_tet.msh");
    const auto cartesian_path = std::filesystem::temp_directory_path()
                                / "icarion_fieldsolver_runner_imported_tet.h5";
    std::filesystem::remove(cartesian_path);

    PublicFieldSolverConfig config;
    config.backend = PublicFieldSolverBackend::FemTet;
    config.geometry.type = PublicGeometryType::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.geometry.electrodes = {
        PublicElectrode{"inlet", "", std::nullopt, "", "", "z_min_group"},
        PublicElectrode{"outlet", "", std::nullopt, "", "", "z_max_group"},
    };
    PublicBoundaryCondition inlet;
    inlet.target = "inlet";
    inlet.type = PublicBoundaryType::Dirichlet;
    inlet.potential_V = 0.0;
    PublicBoundaryCondition outlet;
    outlet.target = "outlet";
    outlet.type = PublicBoundaryType::Dirichlet;
    outlet.potential_V = 1.0;
    config.boundaries = {inlet, outlet};

    PublicFieldSolverOutput cartesian;
    cartesian.id = "cartesian";
    cartesian.kind = PublicOutputKind::CartesianFieldArray;
    cartesian.path = cartesian_path.string();
    cartesian.grid = PublicOutputGrid{};
    cartesian.grid->x_m = {0.25, 0.75};
    cartesian.grid->y_m = {0.25, 0.75};
    cartesian.grid->z_m = {0.25, 0.75};
    config.outputs = {cartesian};

    const auto result = run_fieldsolver(config);

    REQUIRE(result.written_outputs.size() == 1);
    CHECK(std::filesystem::exists(cartesian_path));
    std::filesystem::remove(mesh_path);
    std::filesystem::remove(cartesian_path);
}

TEST_CASE("Standalone fem_tet multi-output run builds spatial index once", "[fieldsolver]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_runner_imported_tet_multi.msh");

    PublicFieldSolverConfig config;
    config.backend = PublicFieldSolverBackend::FemTet;
    config.geometry.type = PublicGeometryType::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.geometry.electrodes = {
        PublicElectrode{"inlet", "", std::nullopt, "", "", "z_min_group"},
        PublicElectrode{"outlet", "", std::nullopt, "", "", "z_max_group"},
    };
    PublicBoundaryCondition inlet;
    inlet.target = "inlet";
    inlet.type = PublicBoundaryType::Dirichlet;
    inlet.potential_V = 0.0;
    PublicBoundaryCondition outlet;
    outlet.target = "outlet";
    outlet.type = PublicBoundaryType::Dirichlet;
    outlet.potential_V = 1.0;
    config.boundaries = {inlet, outlet};

    auto a = make_cartesian_output("tet_multi_a");
    auto b = make_cartesian_output("tet_multi_b");
    auto c = make_cartesian_output("tet_multi_c");
    a.grid->x_m = {0.25, 0.75};
    a.grid->y_m = {0.25, 0.75};
    a.grid->z_m = {0.25, 0.75};
    b.grid = a.grid;
    c.grid = a.grid;
    config.outputs = {a, b, c};

    reset_tet_spatial_index_build_count_for_tests();
    const auto result = run_fieldsolver(config);

    REQUIRE(result.written_outputs.size() == 3);
    CHECK(tet_spatial_index_build_count_for_tests() == 1);
    std::filesystem::remove(mesh_path);
    for (const auto& output : config.outputs) {
        std::filesystem::remove(output.path);
    }
}

TEST_CASE("rotational_symmetric_fd multi-output matches independent single-output runs", "[fieldsolver]") {
    auto multi = make_public_standalone_config();
    multi.backend = PublicFieldSolverBackend::RotationalSymmetricFD;
    auto coarse = make_cartesian_output("fd_multi_coarse");
    coarse.grid->x_m = {0.0, 0.5};
    coarse.grid->y_m = {0.0, 0.25};
    coarse.grid->z_m = {0.25, 0.75};
    auto dense = make_cartesian_output("fd_multi_dense");
    dense.grid->x_m = {0.0, 0.25, 0.5};
    dense.grid->y_m = {0.0, 0.25};
    dense.grid->z_m = {0.0, 0.5, 1.0};
    multi.outputs = {coarse, dense};

    const auto result = run_fieldsolver(multi);
    REQUIRE(result.written_outputs.size() == 2);

    auto single_coarse = multi;
    auto single_coarse_output = coarse;
    single_coarse_output.path = (std::filesystem::temp_directory_path()
                                 / "icarion_fd_single_coarse.h5").string();
    single_coarse.outputs = {single_coarse_output};
    auto single_dense = multi;
    auto single_dense_output = dense;
    single_dense_output.path = (std::filesystem::temp_directory_path()
                                / "icarion_fd_single_dense.h5").string();
    single_dense.outputs = {single_dense_output};

    REQUIRE(run_fieldsolver(single_coarse).written_outputs.size() == 1);
    REQUIRE(run_fieldsolver(single_dense).written_outputs.size() == 1);
    compare_fieldarray_outputs(coarse.path, single_coarse_output.path, 0.0);
    compare_fieldarray_outputs(dense.path, single_dense_output.path, 0.0);

    for (const auto& output : {coarse, dense, single_coarse_output, single_dense_output}) {
        std::filesystem::remove(output.path);
    }
}

TEST_CASE("rotational_symmetric_fem multi-output matches independent single-output runs", "[fieldsolver]") {
    const auto mesh_path = write_imported_rz_mesh("icarion_fieldsolver_multi_equiv_rz.msh");
    PublicFieldSolverConfig multi;
    multi.backend = PublicFieldSolverBackend::RotationalSymmetricFem;
    multi.geometry.type = PublicGeometryType::ImportedMesh;
    multi.geometry.mesh_file = mesh_path.string();
    multi.geometry.electrodes = {
        PublicElectrode{"inlet", "", std::nullopt, "", "", "z_min_group"},
        PublicElectrode{"outlet", "", std::nullopt, "", "", "z_max_group"},
        PublicElectrode{"wall", "", std::nullopt, "", "", "r_max_group"},
    };
    multi.boundaries = {
        PublicBoundaryCondition{"inlet", PublicBoundaryType::Dirichlet, 10.0},
        PublicBoundaryCondition{"outlet", PublicBoundaryType::Dirichlet, 0.0},
        PublicBoundaryCondition{"wall", PublicBoundaryType::Neumann, 0.0, 0.0},
    };
    auto coarse = make_cartesian_output("rz_fem_multi_coarse");
    coarse.grid->x_m = {0.0, 0.5};
    coarse.grid->y_m = {0.0, 0.25};
    coarse.grid->z_m = {0.0, 0.5, 1.0};
    auto dense = make_cartesian_output("rz_fem_multi_dense");
    dense.grid->x_m = {0.0, 0.25, 0.5};
    dense.grid->y_m = {-0.25, 0.0, 0.25};
    dense.grid->z_m = {0.0, 0.5, 1.0};
    multi.outputs = {coarse, dense};

    REQUIRE(run_fieldsolver(multi).written_outputs.size() == 2);

    auto single_coarse = multi;
    auto single_coarse_output = coarse;
    single_coarse_output.path = (std::filesystem::temp_directory_path()
                                 / "icarion_rz_fem_single_coarse.h5").string();
    single_coarse.outputs = {single_coarse_output};
    auto single_dense = multi;
    auto single_dense_output = dense;
    single_dense_output.path = (std::filesystem::temp_directory_path()
                                / "icarion_rz_fem_single_dense.h5").string();
    single_dense.outputs = {single_dense_output};

    REQUIRE(run_fieldsolver(single_coarse).written_outputs.size() == 1);
    REQUIRE(run_fieldsolver(single_dense).written_outputs.size() == 1);
    compare_fieldarray_outputs(coarse.path, single_coarse_output.path, 0.0);
    compare_fieldarray_outputs(dense.path, single_dense_output.path, 0.0);

    std::filesystem::remove(mesh_path);
    for (const auto& output : {coarse, dense, single_coarse_output, single_dense_output}) {
        std::filesystem::remove(output.path);
    }
}

TEST_CASE("fem_tet multi-output matches independent single-output runs", "[fieldsolver]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_multi_equiv_tet.msh");
    PublicFieldSolverConfig multi;
    multi.backend = PublicFieldSolverBackend::FemTet;
    multi.geometry.type = PublicGeometryType::ImportedMesh;
    multi.geometry.mesh_file = mesh_path.string();
    multi.geometry.electrodes = {
        PublicElectrode{"inlet", "", std::nullopt, "", "", "z_min_group"},
        PublicElectrode{"outlet", "", std::nullopt, "", "", "z_max_group"},
    };
    multi.boundaries = {
        PublicBoundaryCondition{"inlet", PublicBoundaryType::Dirichlet, 0.0},
        PublicBoundaryCondition{"outlet", PublicBoundaryType::Dirichlet, 1.0},
    };
    auto coarse = make_cartesian_output("tet_multi_equiv_coarse");
    coarse.grid->x_m = {0.25, 0.75};
    coarse.grid->y_m = {0.25, 0.75};
    coarse.grid->z_m = {0.25, 0.75};
    auto dense = make_cartesian_output("tet_multi_equiv_dense");
    dense.grid->x_m = {0.25, 0.5, 0.75};
    dense.grid->y_m = {0.25, 0.5, 0.75};
    dense.grid->z_m = {0.25, 0.5, 0.75};
    multi.outputs = {coarse, dense};

    REQUIRE(run_fieldsolver(multi).written_outputs.size() == 2);

    auto single_coarse = multi;
    auto single_coarse_output = coarse;
    single_coarse_output.path = (std::filesystem::temp_directory_path()
                                 / "icarion_tet_single_coarse.h5").string();
    single_coarse.outputs = {single_coarse_output};
    auto single_dense = multi;
    auto single_dense_output = dense;
    single_dense_output.path = (std::filesystem::temp_directory_path()
                                / "icarion_tet_single_dense.h5").string();
    single_dense.outputs = {single_dense_output};

    REQUIRE(run_fieldsolver(single_coarse).written_outputs.size() == 1);
    REQUIRE(run_fieldsolver(single_dense).written_outputs.size() == 1);
    compare_fieldarray_outputs(coarse.path, single_coarse_output.path, 0.0);
    compare_fieldarray_outputs(dense.path, single_dense_output.path, 0.0);

    std::filesystem::remove(mesh_path);
    for (const auto& output : {coarse, dense, single_coarse_output, single_dense_output}) {
        std::filesystem::remove(output.path);
    }
}

TEST_CASE("Standalone FieldSolver writes imported FEM Cartesian and RZ outputs", "[fieldsolver]") {
    const auto mesh_path = write_imported_rz_mesh("icarion_fieldsolver_runner_imported_rz.msh");
    const auto cartesian_path = std::filesystem::temp_directory_path()
                                / "icarion_fieldsolver_runner_imported_cartesian.h5";
    const auto rz_path = std::filesystem::temp_directory_path()
                         / "icarion_fieldsolver_runner_imported_rz.h5";
    std::filesystem::remove(cartesian_path);
    std::filesystem::remove(rz_path);

    PublicFieldSolverConfig config;
    config.backend = PublicFieldSolverBackend::RotationalSymmetricFem;
    config.geometry.type = PublicGeometryType::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.geometry.electrodes = {
        PublicElectrode{"inlet", "", std::nullopt, "", "", "z_min_group"},
        PublicElectrode{"outlet", "", std::nullopt, "", "", "z_max_group"},
        PublicElectrode{"wall", "", std::nullopt, "", "", "r_max_group"},
    };
    PublicBoundaryCondition inlet;
    inlet.target = "inlet";
    inlet.type = PublicBoundaryType::Dirichlet;
    inlet.potential_V = 10.0;
    PublicBoundaryCondition outlet;
    outlet.target = "outlet";
    outlet.type = PublicBoundaryType::Dirichlet;
    outlet.potential_V = 0.0;
    PublicBoundaryCondition wall;
    wall.target = "wall";
    wall.type = PublicBoundaryType::Neumann;
    wall.normal_dphi_dn_V_per_m = 0.0;
    config.boundaries = {inlet, outlet, wall};

    PublicFieldSolverOutput cartesian;
    cartesian.id = "cartesian";
    cartesian.kind = PublicOutputKind::CartesianFieldArray;
    cartesian.path = cartesian_path.string();
    cartesian.grid = PublicOutputGrid{};
    cartesian.grid->x_m = {0.0, 0.5};
    cartesian.grid->y_m = {-0.25, 0.25};
    cartesian.grid->z_m = {0.0, 0.5, 1.0};
    PublicFieldSolverOutput rz;
    rz.id = "rz";
    rz.kind = PublicOutputKind::RotationalSymmetricRZ;
    rz.path = rz_path.string();
    config.outputs = {cartesian, rz};

    const auto result = run_fieldsolver(config);

    CHECK(result.written_outputs.size() == 2);
    CHECK(std::filesystem::exists(cartesian_path));
    CHECK(std::filesystem::exists(rz_path));
    CHECK(read_hdf5_string_attr(cartesian_path, "source_backend") == "rotational_symmetric_fem");
    CHECK(read_hdf5_string_attr(cartesian_path, "geometry_kind") == "imported_mesh");
    CHECK(read_hdf5_string_attr(cartesian_path, "source_mesh_file") == mesh_path.string());
    CHECK(read_hdf5_string_attr(rz_path, "source_backend") == "rotational_symmetric_fem");
    CHECK(read_hdf5_string_attr(rz_path, "geometry_kind") == "imported_mesh");
    CHECK(read_hdf5_string_attr(rz_path, "source_mesh_file") == mesh_path.string());
    std::filesystem::remove(mesh_path);
    std::filesystem::remove(cartesian_path);
    std::filesystem::remove(rz_path);
}

TEST_CASE("RotationalSymmetricFemBackend supports axial Neumann boundaries", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFem;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max", BoundaryConditionKind::Neumann, 0.0, 1.0},
    };
    config.numerics.r_nodes = 17;
    config.numerics.z_nodes = 33;
    config.numerics.tolerance = 1e-10;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {-0.5, 0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFemBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    const auto field = interpolate_field(solution.field, Vec3{0.0, 0.0, 0.5});
    CHECK(field.x == Approx(0.0).margin(1e-8));
    CHECK(field.y == Approx(0.0).margin(1e-8));
    CHECK(field.z == Approx(-1.0).margin(2e-1));
}

TEST_CASE("Standalone FieldSolver can run rotational FEM via shared runner", "[fieldsolver]") {
    const std::filesystem::path rz_path = ICARION::tests::temporary_path("icarion_fieldsolver_rotational_fem_rz.h5");
    PublicFieldSolverConfig config;
    config.backend = PublicFieldSolverBackend::RotationalSymmetricFem;
    config.geometry.type = PublicGeometryType::RotationalSymmetric;
    config.geometry.rotational_domain = PublicRotationalDomain{0.0, 1.0, 0.0, 1.0};
    PublicBoundaryCondition inlet;
    inlet.target = "z_min";
    inlet.type = PublicBoundaryType::Dirichlet;
    inlet.potential_V = 10.0;
    PublicBoundaryCondition outlet;
    outlet.target = "z_max";
    outlet.type = PublicBoundaryType::Dirichlet;
    outlet.potential_V = 0.0;
    config.boundaries = {inlet, outlet};
    config.numerics.r_nodes = 9;
    config.numerics.z_nodes = 17;

    PublicFieldSolverOutput diagnostic;
    diagnostic.id = "diagnostic";
    diagnostic.kind = PublicOutputKind::RotationalSymmetricRZ;
    diagnostic.path = rz_path.string();
    config.outputs = {diagnostic};

    const auto result = run_fieldsolver(config);

    REQUIRE(result.written_outputs.size() == 1);
    CHECK(std::filesystem::exists(rz_path));
    std::filesystem::remove(rz_path);
}

TEST_CASE("RotationalSymmetricFiniteDifferenceBackend supports nonzero axial Neumann", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 0.0, 0.0},
        {"z_max", BoundaryConditionKind::Neumann, 0.0, 1.0},
        {"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0},
    };
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {-0.5, 0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFiniteDifferenceBackend backend;
    FieldSolverPipeline pipeline(backend);
    auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    const Vec3 center{0.0, 0.0, 0.5};
    const auto field = interpolate_field(solution.field, center);
    CHECK(field.x == Approx(0.0).margin(1e-8));
    CHECK(field.y == Approx(0.0).margin(1e-8));
    CHECK(field.z == Approx(-1.0).margin(6e-2));
}

TEST_CASE("RotationalSymmetricFiniteDifferenceBackend supports zero-charge floating sidewall", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max", BoundaryConditionKind::FloatingPotential, 0.0, 0.0, 0.0},
    };
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {-0.5, 0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFiniteDifferenceBackend backend;
    FieldSolverPipeline pipeline(backend);
    auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    const Vec3 center{0.0, 0.0, 0.5};
    const auto field = interpolate_field(solution.field, center);
    CHECK(field.x == Approx(0.0).margin(1e-8));
    CHECK(field.y == Approx(0.0).margin(1e-8));
    CHECK(field.z > 0.0);
    CHECK(field.z == Approx(9.8).margin(4e-1));
}

TEST_CASE("RotationalSymmetricFiniteDifferenceBackend solves annular radial field", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.2, 0.0};
    config.geometry.size_m = {0.8, 1.0};
    config.boundary_conditions.conditions = {
        {"r_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"r_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_min", BoundaryConditionKind::Neumann, 0.0, 0.0},
        {"z_max", BoundaryConditionKind::Neumann, 0.0, 0.0},
    };
    config.numerics.r_nodes = 41;
    config.numerics.z_nodes = 21;
    config.numerics.tolerance = 1e-7;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {0.5, 0.6, 0.7};
    config.output_grid.y_m = {-0.05, 0.0, 0.05};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFiniteDifferenceBackend backend;
    FieldSolverPipeline pipeline(backend);
    auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    const auto field = interpolate_field(solution.field, Vec3{0.6, 0.0, 0.5});
    CHECK(field.x > 0.0);
    CHECK(field.y == Approx(0.0).margin(1e-8));
    CHECK(field.z == Approx(0.0).margin(5e-2));
    CHECK(field.x == Approx(10.0 / (std::log(1.0 / 0.2) * 0.6)).margin(6e-1));
}

TEST_CASE("RotationalSymmetricFiniteDifferenceBackend masks annular samples below r_min", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.2, 0.0};
    config.geometry.size_m = {0.8, 1.0};
    config.boundary_conditions.conditions = {
        {"r_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"r_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_min", BoundaryConditionKind::Neumann, 0.0, 0.0},
        {"z_max", BoundaryConditionKind::Neumann, 0.0, 0.0},
    };
    config.output_grid.x_m = {0.0, 0.2, 0.6};
    config.output_grid.y_m = {0.0, 0.2};
    config.output_grid.z_m = {0.0, 0.5};

    RotationalSymmetricFiniteDifferenceBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    const auto inside_hole = field_array_index(0, 0, 1, solution.field.nx, solution.field.ny);
    CHECK(solution.field.valid_mask[inside_hole] == 0);
    CHECK(std::isnan(solution.field.phi[inside_hole]));
    CHECK(std::isnan(solution.field.Ex[inside_hole]));
    CHECK(std::isnan(solution.field.Ey[inside_hole]));
    CHECK(std::isnan(solution.field.Ez[inside_hole]));

    const auto boundary = field_array_index(1, 0, 1, solution.field.nx, solution.field.ny);
    CHECK(solution.field.valid_mask[boundary] == 1);
    CHECK(std::isfinite(solution.field.phi[boundary]));
}

TEST_CASE("FemTetBackend masks output nodes outside imported mesh", "[fieldsolver]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_imported_tet_outside.msh");
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::FemTet;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max_group", BoundaryConditionKind::Dirichlet, 1.0},
    };
    config.output_grid.x_m = {0.5, 1.5};
    config.output_grid.y_m = {0.5, 1.5};
    config.output_grid.z_m = {0.5, 1.5};

    FemTetBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    const auto inside = field_array_index(0, 0, 0, solution.field.nx, solution.field.ny);
    CHECK(solution.field.valid_mask[inside] == 1);
    CHECK(solution.field.phi[inside] == Approx(0.5).margin(1e-10));
    const auto outside = field_array_index(1, 1, 1, solution.field.nx, solution.field.ny);
    CHECK(solution.field.valid_mask[outside] == 0);
    CHECK(std::isnan(solution.field.phi[outside]));
    CHECK(std::isnan(solution.field.Ex[outside]));
    CHECK(std::isnan(solution.field.Ey[outside]));
    CHECK(std::isnan(solution.field.Ez[outside]));

    std::filesystem::remove(mesh_path);
}

TEST_CASE("RotationalSymmetricFiniteDifferenceBackend supports embedded Dirichlet conductors", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.rotational_embedded_electrodes = {
        {"guard", RotationalEmbeddedPrimitiveKind::Ring, 0.35, 0.45, 0.45, 0.55},
    };
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0},
        {"embedded:guard", BoundaryConditionKind::Dirichlet, 10.0},
    };
    config.numerics.r_nodes = 41;
    config.numerics.z_nodes = 41;
    config.numerics.tolerance = 1e-6;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFiniteDifferenceBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    REQUIRE(solution.rotational_symmetric_field.has_value());
    const auto& rz = *solution.rotational_symmetric_field;
    const auto center_idx = static_cast<std::size_t>(16) + static_cast<std::size_t>(rz.nr) * 20;
    CHECK(rz.potential_V[center_idx] == Approx(10.0).margin(1e-10));
}

TEST_CASE("RotationalSymmetricFiniteDifferenceBackend supports multiple embedded conductor primitives", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.rotational_embedded_electrodes = {
        {"center_pin", RotationalEmbeddedPrimitiveKind::Cylinder, 0.0, 0.10, 0.40, 0.60},
        {"pickup_disk", RotationalEmbeddedPrimitiveKind::Disk, 0.55, 0.70, 0.475, 0.525},
    };
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0},
        {"embedded:center_pin", BoundaryConditionKind::Dirichlet, 5.0},
        {"embedded:pickup_disk", BoundaryConditionKind::Dirichlet, -5.0},
    };
    config.numerics.r_nodes = 41;
    config.numerics.z_nodes = 41;
    config.numerics.tolerance = 1e-6;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {-0.7, 0.0, 0.7};
    config.output_grid.y_m = {0.0, 0.7};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFiniteDifferenceBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    REQUIRE(solution.rotational_symmetric_field.has_value());
    const auto& rz = *solution.rotational_symmetric_field;
    CHECK(rz.potential_V[static_cast<std::size_t>(2) + static_cast<std::size_t>(rz.nr) * 20]
          == Approx(5.0).margin(1e-10));
    CHECK(rz.potential_V[static_cast<std::size_t>(24) + static_cast<std::size_t>(rz.nr) * 20]
          == Approx(-5.0).margin(1e-10));
}

TEST_CASE("RotationalSymmetricFiniteDifferenceBackend keeps embedded floating conductors equipotential", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.rotational_embedded_electrodes = {
        {"floating_guard", RotationalEmbeddedPrimitiveKind::Ring, 0.35, 0.45, 0.45, 0.55},
    };
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 10.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0},
        {"embedded:floating_guard", BoundaryConditionKind::FloatingPotential, 0.0, 0.0, 0.0},
    };
    config.numerics.r_nodes = 41;
    config.numerics.z_nodes = 41;
    config.numerics.tolerance = 1e-6;
    config.numerics.max_iterations = 20000;
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFiniteDifferenceBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto solution = pipeline.run(config);

    REQUIRE(solution.is_valid());
    REQUIRE(solution.rotational_symmetric_field.has_value());
    const auto& rz = *solution.rotational_symmetric_field;
    const auto first = rz.potential_V[static_cast<std::size_t>(15) + static_cast<std::size_t>(rz.nr) * 18];
    const auto second = rz.potential_V[static_cast<std::size_t>(18) + static_cast<std::size_t>(rz.nr) * 22];
    CHECK(first == Approx(second).margin(1e-10));
}

TEST_CASE("RotationalSymmetricFiniteDifferenceBackend rejects under-resolved embedded primitives", "[fieldsolver]") {
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.rotational_embedded_electrodes = {
        {"thin_guard", RotationalEmbeddedPrimitiveKind::Ring, 0.41, 0.42, 0.49, 0.51},
    };
    config.boundary_conditions.conditions = {
        {"z_min", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max", BoundaryConditionKind::Dirichlet, 0.0},
        {"r_max", BoundaryConditionKind::Neumann, 0.0, 0.0},
        {"embedded:thin_guard", BoundaryConditionKind::Dirichlet, 10.0},
    };
    config.numerics.r_nodes = 11;
    config.numerics.z_nodes = 11;
    config.output_grid.x_m = {-0.5, 0.0, 0.5};
    config.output_grid.y_m = {0.0, 0.5};
    config.output_grid.z_m = {0.0, 0.5, 1.0};

    RotationalSymmetricFiniteDifferenceBackend backend;
    FieldSolverPipeline pipeline(backend);
    CHECK_THROWS_AS(pipeline.run(config), std::invalid_argument);
}

TEST_CASE("Rotational boundary segments select disjoint outer-wall nodes", "[fieldsolver]") {
    // Five adjacent wall regions exercise driven electrodes, insulators and a floating detector.
    GridRZ grid(5, 11, 0.0, 1.0, 0.0, 1.0);
    RotationalSymmetricPoissonSolver solver(std::move(grid));
    solver.set_radial_dirichlet_boundary(10.0, 0.0, 0.2);
    solver.set_radial_neumann_boundary(0.0, 0.2, 0.4);
    solver.set_radial_floating_boundary(0.0, 0.4, 0.6);
    solver.set_radial_neumann_boundary(0.0, 0.6, 0.8);
    solver.set_radial_dirichlet_boundary(-10.0, 0.8, 1.0);

    const int i = solver.grid().Nr - 1;
    CHECK(solver.grid().dirichlet_mask[solver.grid().index(i, 0)] == 1);
    CHECK(solver.grid().dirichlet_values[solver.grid().index(i, 0)] == Approx(10.0));
    CHECK(solver.grid().radial_neumann_mask[solver.grid().index(i, 2)] == 1);
    CHECK(solver.grid().dirichlet_mask[solver.grid().index(i, 4)] == 1);
    CHECK(solver.grid().radial_neumann_mask[solver.grid().index(i, 6)] == 1);
    CHECK(solver.grid().dirichlet_values[solver.grid().index(i, 10)] == Approx(-10.0));
}

TEST_CASE("Rotational boundary segments cover r_min and axial faces", "[fieldsolver]") {
    GridRZ grid(6, 6, 0.1, 0.6, -0.5, 0.5);
    RotationalSymmetricPoissonSolver solver(std::move(grid));
    solver.set_r_min_dirichlet_boundary(4.0, -0.5, 0.0);
    solver.set_r_min_neumann_boundary(0.0, 0.0, 0.5);
    solver.set_z_min_dirichlet_boundary(7.0, 0.1, 0.35);
    solver.set_z_max_floating_boundary(0.0, 0.35, 0.6);

    CHECK(solver.grid().dirichlet_values[solver.grid().index(0, 1)] == Approx(4.0));
    CHECK(solver.grid().r_min_neumann_mask[solver.grid().index(0, 3)] == 1);
    CHECK(solver.grid().dirichlet_values[solver.grid().index(1, 0)] == Approx(7.0));
    CHECK(solver.grid().dirichlet_mask[solver.grid().index(4, solver.grid().Nz - 1)] == 1);
}

TEST_CASE("Rotational embedded floating conductors mark conductor nodes", "[fieldsolver]") {
    GridRZ grid(11, 11, 0.0, 1.0, 0.0, 1.0);
    RotationalSymmetricPoissonSolver solver(std::move(grid));
    const auto center = solver.grid().index(5, 5);

    solver.set_embedded_floating_nodes({center}, 0.0);

    CHECK(solver.grid().dirichlet_mask[center] == 1);
}

TEST_CASE("FieldSolver problem preparation rejects unsupported boundary targets", "[fieldsolver]") {
    auto config = make_config();
    config.backend = FieldSolverBackendKind::RotationalSymmetricFD;
    config.geometry.kind = GeometryKind::RotationalSymmetric;
    config.geometry.origin_m = {0.0, 0.0};
    config.geometry.size_m = {1.0, 1.0};
    config.boundary_conditions.conditions = {
        {"ring_17", BoundaryConditionKind::Dirichlet, 1.0},
    };

    CHECK_THROWS_AS(prepare_field_problem(config), std::invalid_argument);
}

TEST_CASE("P2 tetrahedral topology uses deterministic unique edge DOFs", "[fieldsolver][P2]") {
    ICARION::fieldsolver::fem_tet::TetMesh mesh;
    mesh.nodes.resize(5);
    mesh.tets = {
        {{{0, 1, 2, 3}}, 1},
        {{{4, 2, 1, 3}}, 1},
    };
    const auto topology = build_tet_p2_topology(mesh);

    CHECK(topology.vertex_dofs == 5);
    CHECK(topology.edge_dofs() == 9);
    CHECK(topology.total_dofs() == 14);
    CHECK(topology.edges == std::vector<ICARION::fieldsolver::fem_tet::TetP2Edge>{
        {0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3},
        {1, 4}, {2, 3}, {2, 4}, {3, 4},
    });
    CHECK(topology.element_dofs[0] == std::array<std::size_t, 10>{
        0, 1, 2, 3, 5, 6, 7, 8, 9, 11,
    });
    CHECK(topology.element_dofs[1] == std::array<std::size_t, 10>{
        4, 2, 1, 3, 12, 10, 13, 8, 11, 9,
    });

    auto permuted = mesh;
    std::reverse(permuted.tets.begin(), permuted.tets.end());
    permuted.tets[0].nodes = {{3, 1, 2, 4}};
    permuted.tets[1].nodes = {{2, 0, 3, 1}};
    const auto permuted_topology = build_tet_p2_topology(permuted);
    CHECK(permuted_topology.edges == topology.edges);
    CHECK(permuted_topology.edge_dof == topology.edge_dof);

    ICARION::fieldsolver::fem_tet::TetMesh renumbered;
    renumbered.nodes.resize(5);
    const std::array<int, 5> old_to_new{{3, 0, 4, 1, 2}};
    for (std::size_t old_node = 0; old_node < old_to_new.size(); ++old_node) {
        renumbered.nodes[static_cast<std::size_t>(old_to_new[old_node])] =
            mesh.nodes[old_node];
    }
    for (const auto& tet : mesh.tets) {
        auto mapped = tet;
        for (auto& node : mapped.nodes) {
            node = old_to_new[static_cast<std::size_t>(node)];
        }
        renumbered.tets.push_back(mapped);
    }
    const auto renumbered_topology = build_tet_p2_topology(renumbered);
    std::vector<ICARION::fieldsolver::fem_tet::TetP2Edge> mapped_edges;
    mapped_edges.reserve(topology.edges.size());
    for (const auto& [first, second] : topology.edges) {
        mapped_edges.push_back(ICARION::fieldsolver::fem_tet::make_tet_p2_edge(
            old_to_new[static_cast<std::size_t>(first)],
            old_to_new[static_cast<std::size_t>(second)]));
    }
    std::sort(mapped_edges.begin(), mapped_edges.end());
    CHECK(renumbered_topology.edges == mapped_edges);
}

TEST_CASE("P2 boundary topology constrains vertices and surface edges only", "[fieldsolver][P2]") {
    ICARION::fieldsolver::fem_tet::TetMesh mesh;
    mesh.nodes.resize(5);
    mesh.tets = {
        {{{0, 1, 2, 3}}, 1},
        {{{0, 1, 3, 4}}, 1},
    };
    const auto topology = build_tet_p2_topology(mesh);
    const auto first = tet_p2_boundary_dofs(topology, {{{0, 1, 2}}, 1});
    const auto adjacent = tet_p2_boundary_dofs(topology, {{{0, 1, 3}}, 1});
    const auto shared = topology.edge_dof.at({0, 1});
    const auto interior = topology.edge_dof.at({3, 4});

    CHECK(std::count(first.begin(), first.end(), shared) == 1);
    CHECK(std::count(adjacent.begin(), adjacent.end(), shared) == 1);
    CHECK(std::find(first.begin(), first.end(), interior) == first.end());
    CHECK(std::find(adjacent.begin(), adjacent.end(), interior) == adjacent.end());
}

TEST_CASE("P2 constant Neumann triangle load is exact and conservative",
          "[fieldsolver][P2]") {
    const auto load = tet_p2_constant_neumann_load(6.0, 2.0);
    CHECK(load == std::array<double, 6>{{0.0, 0.0, 0.0, 4.0, 4.0, 4.0}});
    CHECK(std::accumulate(load.begin(), load.end(), 0.0) == Approx(12.0));
    CHECK_THROWS(tet_p2_constant_neumann_load(0.0, 1.0));
    CHECK_THROWS(tet_p2_constant_neumann_load(
        1.0, std::numeric_limits<double>::infinity()));
}

TEST_CASE("P2 local stiffness matches independent scikit-fem fixture", "[fieldsolver][P2]") {
    const std::array<Vec3, 4> gradients{{
        {-1.0, -1.0, -1.0},
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0},
    }};
    const auto matrix = tet_p2_local_stiffness(1.0 / 6.0, gradients);
    const std::array<std::array<double, 10>, 10> expected{{
        {{.3, 1./30., 1./30., 1./30., -.2, -.2, -.2, 1./15., 1./15., 1./15.}},
        {{1./30., .1, 0., 0., -2./15., 1./30., 1./30., -1./30., -1./30., 0.}},
        {{1./30., 0., .1, 0., 1./30., -2./15., 1./30., -1./30., 0., -1./30.}},
        {{1./30., 0., 0., .1, 1./30., 1./30., -2./15., 0., -1./30., -1./30.}},
        {{-.2, -2./15., 1./30., 1./30., .8, 2./15., 2./15., -4./15., -4./15., -4./15.}},
        {{-.2, 1./30., -2./15., 1./30., 2./15., .8, 2./15., -4./15., -4./15., -4./15.}},
        {{-.2, 1./30., 1./30., -2./15., 2./15., 2./15., .8, -4./15., -4./15., -4./15.}},
        {{1./15., -1./30., -1./30., 0., -4./15., -4./15., -4./15., 8./15., 2./15., 2./15.}},
        {{1./15., -1./30., 0., -1./30., -4./15., -4./15., -4./15., 2./15., 8./15., 2./15.}},
        {{1./15., 0., -1./30., -1./30., -4./15., -4./15., -4./15., 2./15., 2./15., 8./15.}},
    }};
    for (std::size_t row = 0; row < 10; ++row) {
        double null_sum = 0.0;
        for (std::size_t column = 0; column < 10; ++column) {
            CHECK(matrix[row][column] == Approx(expected[row][column]).margin(2e-15));
            CHECK(matrix[row][column] == Approx(matrix[column][row]).margin(1e-15));
            null_sum += matrix[row][column];
        }
        CHECK(null_sum == Approx(0.0).margin(2e-15));
    }
    for (const auto& vector : std::array<std::array<double, 10>, 4>{{
             {{1, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
             {{1, -2, 3, -4, 5, -6, 7, -8, 9, -10}},
             {{1, 1, 1, 1, 1, 1, 1, 1, 1, 1}},
             {{.1, .7, -.2, .4, -.5, .9, .3, -.8, .6, -.1}},
         }}) {
        double quadratic_form = 0.0;
        for (std::size_t row = 0; row < 10; ++row) {
            for (std::size_t column = 0; column < 10; ++column) {
                quadratic_form += vector[row] * matrix[row][column] * vector[column];
            }
        }
        CHECK(quadratic_form >= -1e-13);
    }
    const auto doubled = tet_p2_local_stiffness(1.0 / 3.0, gradients);
    CHECK(doubled[4][4] == Approx(2.0 * matrix[4][4]).margin(1e-15));
}

TEST_CASE("P2 direct evaluation is exact for affine and general quadratic potentials",
          "[fieldsolver][P2]") {
    const std::array<Vec3, 4> vertices{{
        {0.0, 0.0, 0.0},
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0},
    }};
    const std::array<Vec3, 4> gradients{{
        {-1.0, -1.0, -1.0},
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0},
    }};
    const auto potential = [](const Vec3& point) {
        return 1.0 + 2.0 * point.x - 3.0 * point.y + 4.0 * point.z
               + point.x * point.x + 2.0 * point.y * point.y
               - point.z * point.z + 0.5 * point.x * point.y
               - 0.25 * point.x * point.z + 0.75 * point.y * point.z;
    };
    std::array<double, 10> local{};
    for (std::size_t vertex = 0; vertex < 4; ++vertex) {
        local[vertex] = potential(vertices[vertex]);
    }
    for (std::size_t edge = 0;
         edge < ICARION::fieldsolver::fem_tet::TET_P2_LOCAL_EDGES.size();
         ++edge) {
        const auto pair = ICARION::fieldsolver::fem_tet::TET_P2_LOCAL_EDGES[edge];
        local[4 + edge] = potential(
            (vertices[static_cast<std::size_t>(pair[0])]
             + vertices[static_cast<std::size_t>(pair[1])]) * 0.5);
    }
    const Vec3 point{0.17, 0.23, 0.31};
    const std::array<double, 4> barycentric{{
        1.0 - point.x - point.y - point.z, point.x, point.y, point.z,
    }};
    const auto evaluated = evaluate_tet_p2(barycentric, gradients, local);
    const Vec3 analytic_gradient{
        2.0 + 2.0 * point.x + 0.5 * point.y - 0.25 * point.z,
        -3.0 + 4.0 * point.y + 0.5 * point.x + 0.75 * point.z,
        4.0 - 2.0 * point.z - 0.25 * point.x + 0.75 * point.y,
    };
    CHECK(evaluated.potential_V == Approx(potential(point)).margin(2e-14));
    CHECK(evaluated.electric_field_V_per_m.x == Approx(-analytic_gradient.x).margin(2e-14));
    CHECK(evaluated.electric_field_V_per_m.y == Approx(-analytic_gradient.y).margin(2e-14));
    CHECK(evaluated.electric_field_V_per_m.z == Approx(-analytic_gradient.z).margin(2e-14));
}

TEST_CASE("FemTetBackend P2 solves and samples direct quadratic basis metadata",
          "[fieldsolver][P2]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_p2_affine.msh");
    const auto output_path =
        std::filesystem::temp_directory_path() / "icarion_fieldsolver_p2_affine.h5";
    PublicFieldSolverConfig config;
    config.backend = PublicFieldSolverBackend::FemTet;
    config.element_order = 2;
    config.geometry.type = PublicGeometryType::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.geometry.electrodes = {
        PublicElectrode{"inlet", "", std::nullopt, "", "", "z_min_group"},
        PublicElectrode{"outlet", "", std::nullopt, "", "", "z_max_group"},
    };
    config.boundaries = {
        PublicBoundaryCondition{"inlet", PublicBoundaryType::Dirichlet, 0.0},
        PublicBoundaryCondition{"outlet", PublicBoundaryType::Dirichlet, 1.0},
    };
    config.numerics.tolerance = 1e-11;
    config.numerics.max_iterations = 5000;
    config.numerics.preconditioner = "jacobi";
    auto output = make_cartesian_output("p2_affine");
    output.path = output_path.string();
    output.grid->x_m = {0.25, 0.75};
    output.grid->y_m = {0.25, 0.75};
    output.grid->z_m = {0.25, 0.75};
    config.outputs = {output};

    REQUIRE(run_fieldsolver(config).written_outputs.size() == 1);
    const auto field = load_field_array(output_path.string());
    for (std::size_t index = 0; index < field.phi.size(); ++index) {
        CHECK(field.Ez[index] == Approx(-1.0).margin(2e-10));
    }
    CHECK(read_hdf5_int_attr(output_path, "fem_element_order") == 2);
    CHECK(read_hdf5_int_attr(output_path, "geometric_element_order") == 1);
    CHECK(read_hdf5_string_attr(output_path, "potential_basis") == "P2");
    CHECK(read_hdf5_string_attr(output_path, "field_source") == "direct_fem_gradient");
    REQUIRE(field.metadata.fem_element_order.has_value());
    CHECK(*field.metadata.fem_element_order == 2);
    REQUIRE(field.metadata.fem_edge_dofs.has_value());
    CHECK(*field.metadata.fem_edge_dofs > 0);
    REQUIRE(field.metadata.solver_relative_residual.has_value());
    CHECK(*field.metadata.solver_relative_residual <= config.numerics.tolerance);

    const auto internal = make_internal_fieldsolver_problem_config(config);
    FemTetBackend backend;
    auto solved = backend.solve(prepare_field_problem(internal));
    const auto* solved_tet = dynamic_cast<const ISolvedTetField*>(solved.get());
    REQUIRE(solved_tet != nullptr);
    const auto samples = solved_tet->sample_points({
        {0.25, 0.25, 0.25},
        {2.0, 2.0, 2.0},
    });
    REQUIRE(samples.size() == 2);
    CHECK(samples[0].valid);
    CHECK(samples[0].tetrahedron_index < load_gmsh2_tet_mesh(mesh_path.string()).tets.size());
    CHECK(samples[0].potential_V == Approx(0.25).margin(2e-10));
    CHECK(samples[0].electric_field_V_per_m.z == Approx(-1.0).margin(2e-10));
    CHECK_FALSE(samples[1].valid);

    std::filesystem::remove(mesh_path);
    std::filesystem::remove(output_path);
}

TEST_CASE("FemTetBackend omitted element order is exactly explicit P1",
          "[fieldsolver][P1][P2]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_p1_compatibility.msh");
    auto omitted = make_public_standalone_config();
    omitted.backend = PublicFieldSolverBackend::FemTet;
    omitted.geometry.type = PublicGeometryType::ImportedMesh;
    omitted.geometry.mesh_file = mesh_path.string();
    omitted.geometry.electrodes = {
        PublicElectrode{"inlet", "", std::nullopt, "", "", "z_min_group"},
        PublicElectrode{"outlet", "", std::nullopt, "", "", "z_max_group"},
    };
    omitted.boundaries = {
        PublicBoundaryCondition{"inlet", PublicBoundaryType::Dirichlet, 0.0},
        PublicBoundaryCondition{"outlet", PublicBoundaryType::Dirichlet, 1.0},
    };
    auto omitted_output = make_cartesian_output("p1_omitted");
    auto explicit_output = make_cartesian_output("p1_explicit");
    omitted.outputs = {omitted_output};
    auto explicit_p1 = omitted;
    explicit_p1.element_order = 1;
    explicit_p1.outputs = {explicit_output};

    REQUIRE(run_fieldsolver(omitted).written_outputs.size() == 1);
    REQUIRE(run_fieldsolver(explicit_p1).written_outputs.size() == 1);
    compare_fieldarray_outputs(omitted_output.path, explicit_output.path, 0.0);
    CHECK(read_hdf5_int_attr(omitted_output.path, "fem_element_order") == 1);
    CHECK(read_hdf5_string_attr(omitted_output.path, "potential_basis") == "P1");

    std::filesystem::remove(mesh_path);
    std::filesystem::remove(omitted_output.path);
    std::filesystem::remove(explicit_output.path);
}

TEST_CASE("FemTetBackend P2 solves the analytical nonzero Neumann field",
          "[fieldsolver][P1][P2]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_p2_neumann.msh");
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::FemTet;
    config.fem_element_order = 2;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max_group", BoundaryConditionKind::Neumann, 0.0, 2.5},
    };
    config.output_grid.x_m = {0.25, 0.75};
    config.output_grid.y_m = {0.25, 0.75};
    config.output_grid.z_m = {0.25, 0.75};
    config.numerics.tolerance = 1e-12;
    config.numerics.max_iterations = 20000;
    FemTetBackend backend;
    FieldSolverPipeline pipeline(backend);
    const auto p2 = pipeline.run(config);
    REQUIRE(p2.is_valid());
    for (std::size_t index = 0; index < p2.field.phi.size(); ++index) {
        const std::size_t plane_size =
            config.output_grid.x_m.size() * config.output_grid.y_m.size();
        const double z = config.output_grid.z_m[index / plane_size];
        CHECK(p2.field.phi[index] == Approx(2.5 * z).margin(2e-9));
        CHECK(p2.field.Ex[index] == Approx(0.0).margin(2e-9));
        CHECK(p2.field.Ey[index] == Approx(0.0).margin(2e-9));
        CHECK(p2.field.Ez[index] == Approx(-2.5).margin(2e-9));
    }

    config.fem_element_order = 1;
    const auto p1 = pipeline.run(config);
    REQUIRE(p1.is_valid());
    for (std::size_t index = 0; index < p1.field.phi.size(); ++index) {
        CHECK(p1.field.phi[index] == Approx(p2.field.phi[index]).margin(2e-9));
        CHECK(p1.field.Ez[index] == Approx(p2.field.Ez[index]).margin(2e-9));
    }
    std::filesystem::remove(mesh_path);
}

TEST_CASE("FemTetBackend P2 floating conductors preserve charge sign reversal",
          "[fieldsolver][P2]") {
    constexpr double epsilon_0 = 8.8541878128e-12;
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_p2_floating.msh");
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::FemTet;
    config.fem_element_order = 2;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.output_grid.x_m = {0.25, 0.75};
    config.output_grid.y_m = {0.25, 0.75};
    config.output_grid.z_m = {0.25, 0.75};
    config.numerics.tolerance = 1e-12;
    config.numerics.max_iterations = 20000;
    FemTetBackend backend;
    FieldSolverPipeline pipeline(backend);

    std::array<FieldSolution, 3> solutions;
    const std::array<double, 3> voltages{{0.0, 0.75, -0.75}};
    for (std::size_t case_index = 0; case_index < voltages.size(); ++case_index) {
        const double voltage = voltages[case_index];
        config.boundary_conditions.conditions = {
            {"z_min_group", BoundaryConditionKind::Dirichlet, 0.0},
            {"z_max_group", BoundaryConditionKind::FloatingPotential, 0.0, 0.0,
             epsilon_0 * voltage},
        };
        solutions[case_index] = pipeline.run(config);
        REQUIRE(solutions[case_index].is_valid());
        for (std::size_t index = 0; index < solutions[case_index].field.phi.size(); ++index) {
            const std::size_t plane_size =
                config.output_grid.x_m.size() * config.output_grid.y_m.size();
            const double z = config.output_grid.z_m[index / plane_size];
            CHECK(solutions[case_index].field.phi[index]
                  == Approx(voltage * z).margin(2e-9));
            CHECK(solutions[case_index].field.Ez[index]
                  == Approx(-voltage).margin(2e-9));
        }
    }
    for (std::size_t index = 0; index < solutions[1].field.phi.size(); ++index) {
        CHECK(solutions[1].field.phi[index]
              == Approx(-solutions[2].field.phi[index]).margin(2e-9));
        CHECK(solutions[1].field.Ez[index]
              == Approx(-solutions[2].field.Ez[index]).margin(2e-9));
    }
    std::filesystem::remove(mesh_path);
}

TEST_CASE("FemTetBackend P2 enforces preflight resource limits",
          "[fieldsolver][P2]") {
    const auto mesh_path = write_imported_tet_mesh("icarion_fieldsolver_p2_preflight.msh");
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::FemTet;
    config.fem_element_order = 2;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.boundary_conditions.conditions = {
        {"z_min_group", BoundaryConditionKind::Dirichlet, 0.0},
        {"z_max_group", BoundaryConditionKind::Dirichlet, 1.0},
    };
    config.output_grid.x_m = {0.25, 0.75};
    config.output_grid.y_m = {0.25, 0.75};
    config.output_grid.z_m = {0.25, 0.75};
    config.numerics.maximum_dofs = 10;
    FemTetBackend backend;
    FieldSolverPipeline pipeline(backend);
    CHECK_THROWS_WITH(
        pipeline.run(config),
        Catch::Matchers::ContainsSubstring("preflight rejected allocation"));
    std::filesystem::remove(mesh_path);
}

TEST_CASE("FemTetBackend P2 detects shared boundary DOF conflicts",
          "[fieldsolver][P2]") {
    const auto mesh_path =
        write_single_tet_boundary_mesh("icarion_fieldsolver_p2_boundary_conflict.msh");
    FieldSolverConfig config;
    config.backend = FieldSolverBackendKind::FemTet;
    config.fem_element_order = 2;
    config.geometry.kind = GeometryKind::ImportedMesh;
    config.geometry.mesh_file = mesh_path.string();
    config.boundary_conditions.conditions = {
        {"face_a", BoundaryConditionKind::Dirichlet, 0.0},
        {"face_b", BoundaryConditionKind::Dirichlet, 1.0},
    };
    config.output_grid.x_m = {0.1, 0.2};
    config.output_grid.y_m = {0.1, 0.2};
    config.output_grid.z_m = {0.1, 0.2};
    FemTetBackend backend;
    FieldSolverPipeline pipeline(backend);
    CHECK_THROWS_WITH(
        pipeline.run(config),
        Catch::Matchers::ContainsSubstring("shared boundary DOF"));

    config.boundary_conditions.conditions[1].potential_V = 0.0;
    CHECK_NOTHROW(pipeline.run(config));

    config.boundary_conditions.conditions = {
        {"face_a", BoundaryConditionKind::Dirichlet, 0.0},
        {"face_b", BoundaryConditionKind::FloatingPotential, 0.0, 0.0, 0.0},
    };
    CHECK_THROWS_WITH(
        pipeline.run(config),
        Catch::Matchers::ContainsSubstring("floating and Dirichlet boundaries overlap"));
    std::filesystem::remove(mesh_path);
}
