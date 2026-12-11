// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include "fieldsolver/config/FieldSolverConfigLoader.h"
#include "core/config/loader/FieldSolverPreprocessingConfigLoader.h"
#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricFieldSampler.h"
#include "fieldsolver/io/FieldSolverProvenance.h"
#include <sstream>
#include <cmath>
#include <algorithm>

using namespace ICARION::fieldsolver;
namespace {
Json::Value minimal_config() {
    std::istringstream input(R"({"fieldsolver": {
      "backend":"rotational_symmetric_fd",
      "geometry":{"source":"inline","type":"rotational_symmetric",
        "domain":{"r_min_m":0,"r_max_m":1,"z_min_m":0,"z_max_m":1}},
      "boundaries":[{"target":"z_min","type":"dirichlet","potential_V":0},
                    {"target":"z_max","type":"dirichlet","potential_V":1}],
      "outputs":[{"id":"field","kind":"cartesian_field_array","path":"field.h5",
        "grid":{"x_m":[0.1,0.2],"y_m":[0,0.1],"z_m":[0.1,0.9]}}]
    }})");
    Json::Value root; input >> root; return root;
}
}

TEST_CASE("FieldSolver rejects malformed and unsupported physical inputs", "[fieldsolver][config]") {
    auto root = minimal_config();
    SECTION("wrong numerics type") { root["fieldsolver"]["numerics"] = "not an object"; }
    SECTION("typo in tolerance") { root["fieldsolver"]["numerics"]["tolerence"] = 1e-12; }
    SECTION("unsupported dielectric") { root["fieldsolver"]["geometry"]["relative_permittivity"] = 4.4; }
    SECTION("unknown top level option") { root["fieldsolver"]["rho_C_m3"] = 1; }
    SECTION("unsorted axis") { root["fieldsolver"]["outputs"][0]["grid"]["x_m"][1] = 0; }
    SECTION("ambiguous grid") { root["fieldsolver"]["outputs"][0]["grid"]["nx"] = 3; }
    SECTION("wrong boundary data") { root["fieldsolver"]["boundaries"][0]["normal_dphi_dn_V_per_m"] = 1; }
    REQUIRE_THROWS(FieldSolverConfigLoader::load_from_json(root));
}

TEST_CASE("Portable FieldSolver output paths have a stable config base", "[fieldsolver][config]") {
    auto root = minimal_config();
    auto base = std::filesystem::temp_directory_path() / "portable project";
    root["fieldsolver"]["path_base"] = "config";
    const auto config = FieldSolverConfigLoader::load_from_json(root, base);
    CHECK(config.outputs[0].path == (base / "field.h5").string());
    root["fieldsolver"].removeMember("path_base");
    CHECK(FieldSolverConfigLoader::load_from_json(root, base).outputs[0].path == "field.h5");
}

TEST_CASE("FieldSolver numerical intervals and run-owned boundaries", "[fieldsolver][config]") {
    auto fd = minimal_config();
    fd["fieldsolver"]["numerics"]["tolerance"] = 2.0;
    CHECK_NOTHROW(FieldSolverConfigLoader::load_from_json(fd));
    for (const auto backend : {"fem_tet", "rotational_symmetric_fem"}) {
        for (const double tolerance : {0.0, -0.1, 1.0, 2.0}) {
            auto root = minimal_config();
            root["fieldsolver"]["backend"] = backend;
            root["fieldsolver"]["numerics"]["tolerance"] = tolerance;
            CHECK_THROWS(FieldSolverConfigLoader::load_from_json(root));
        }
        auto root = minimal_config();
        root["fieldsolver"]["backend"] = backend;
        root["fieldsolver"]["numerics"]["tolerance"] = 1e-8;
        CHECK_NOTHROW(FieldSolverConfigLoader::load_from_json(root));
    }
    for (const double relaxation : {-1.0, 0.0, 2.0, 2.1}) {
        auto root = minimal_config();
        root["fieldsolver"]["numerics"]["relaxation"] = relaxation;
        CHECK_THROWS(FieldSolverConfigLoader::load_from_json(root));
    }
    auto root = minimal_config();
    root["fieldsolver"].removeMember("boundaries");
    CHECK_THROWS(FieldSolverConfigLoader::load_from_json(root));
    root["fieldsolver"]["geometry"] = Json::Value(Json::objectValue);
    root["fieldsolver"]["geometry"]["source"] = "file";
    root["fieldsolver"]["geometry"]["path"] = "not-built-yet.json";
    CHECK_THROWS(FieldSolverConfigLoader::load_from_json(root, {}, true));
    root = minimal_config();
    root["fieldsolver"]["geometry"]["boundaries"] = root["fieldsolver"]["boundaries"];
    CHECK_THROWS(FieldSolverConfigLoader::load_from_json(root));
    root = minimal_config();
    root["fieldsolver"]["boundaries"][0].removeMember("potential_V");
    CHECK_THROWS(FieldSolverConfigLoader::load_from_json(root));
}

TEST_CASE("Preprocessing rejects invalid plans before launching a child", "[fieldsolver][config]") {
    Json::Value plan;
    SECTION("wrong array type") { plan["solves"] = "invalid"; }
    SECTION("unknown key") { plan["solve"] = Json::Value(Json::arrayValue); }
    SECTION("missing solve config") { plan["solves"][0]["config"] = "nonexistent-fieldsolver-config.json"; }
    REQUIRE_THROWS(ICARION::config::load_fieldsolver_preprocessing(plan, {}));
}

TEST_CASE("Snapshots describe effective boundary values after programmatic overrides", "[fieldsolver][provenance]") {
    auto config = FieldSolverConfigLoader::load_from_json(minimal_config());
    config.boundaries[1].potential_V = 7.5;
    const auto inputs = snapshot_fieldsolver_inputs(config);
    REQUIRE(inputs[0].role == "resolved_config");
    Json::Value snapshot; std::istringstream input(inputs[0].bytes); input >> snapshot;
    CHECK(snapshot["fieldsolver"]["boundaries"][1]["potential_V"].asDouble() == 7.5);
    REQUIRE_NOTHROW(FieldSolverConfigLoader::load_from_json(snapshot));
}

TEST_CASE("A conductor between Cartesian nodes cannot become a valid interpolation cell", "[fieldsolver][mask]") {
    using namespace rotational_symmetric_fd;
    GridRZ rz(11, 11, 0, 1, 0, 1);
    SolverGridSpec output{{0.1, 0.9}, {0, 0.1}, {0.1, 0.9}};
    PreparedRotationalEmbeddedElectrode ring;
    ring.r_min_m = 0.4; ring.r_max_m = 0.6; ring.z_min_m = 0.4; ring.z_max_m = 0.6;
    const auto masked = sample_cartesian_field_array(rz, output, {ring});
    for (auto flag : masked.valid_mask) CHECK(flag == 0);
    CHECK(interpolate_field_checked(masked, {0.5, 0.05, 0.5}).status == FieldSampleStatus::InvalidMask);
    output.x_m = {0.05, 0.1};
    const auto clear = sample_cartesian_field_array(rz, output, {ring});
    for (auto flag : clear.valid_mask) CHECK(flag == 1);
    CHECK(interpolate_field_checked(clear, {0.075, 0.05, 0.5}).is_valid());
}

TEST_CASE("Non-affine runtime fields distinguish stored interpolation from potential gradients", "[fieldsolver][conservative]") {
    FieldArray f; f.nx = f.ny = f.nz = 2;
    f.xs = {0, 1}; f.ys = {0, 1}; f.zs = {0, 1};
    f.Ex.resize(8); f.Ey.resize(8); f.Ez.assign(8, 0); f.phi.resize(8); f.valid_mask.assign(8, 1);
    // Harmonic phi=x^3-3*x*y^2, with exact nodal E=-grad(phi).
    for (std::size_t i = 0; i < 2; ++i) for (std::size_t j = 0; j < 2; ++j) for (std::size_t k = 0; k < 2; ++k) {
        auto idx = field_array_index(i,j,k,2,2); double x = f.xs[i], y = f.ys[j];
        f.phi[idx] = x*x*x-3*x*y*y; f.Ex[idx] = -3*x*x+3*y*y; f.Ey[idx] = 6*x*y;
    }
    const Vec3 points[] = {{0.2,0.1,0.5},{0.8,0.1,0.5},{0.8,0.6,0.5},{0.2,0.6,0.5},{0.2,0.1,0.5}};
    auto work = [&](FieldEvaluationMethod method) {
        double sum = 0;
        for (int i=0;i<4;++i) {
            auto a=interpolate_field_checked(f,points[i],method), b=interpolate_field_checked(f,points[i+1],method);
            REQUIRE(a.is_valid()); REQUIRE(b.is_valid());
            sum += 0.5*(a.electric_field.x+b.electric_field.x)*(points[i+1].x-points[i].x)
                 + 0.5*(a.electric_field.y+b.electric_field.y)*(points[i+1].y-points[i].y);
        }
        return sum;
    };
    CHECK(std::abs(work(FieldEvaluationMethod::StoredField)) > 0.1);
    CHECK(work(FieldEvaluationMethod::TrilinearPhiGradient) == Catch::Approx(0).margin(1e-12));
    // Unit mass/charge, velocity-Verlet: check energy against the same stored
    // interpolated potential, independently of the analytical continuum phi.
    auto energy_drift = [&](FieldEvaluationMethod method, double dt) {
        Vec3 p{0.4,0.3,0.5}, v{0.2,0.1,0};
        auto sample = interpolate_field_checked(f,p,method);
        const double initial = 0.5*(v.x*v.x+v.y*v.y) + *sample.potential;
        const int steps = static_cast<int>(std::round(0.2/dt));
        for (int step = 0; step < steps; ++step) {
            v.x += 0.5*dt*sample.electric_field.x; v.y += 0.5*dt*sample.electric_field.y;
            p.x += dt*v.x; p.y += dt*v.y;
            sample = interpolate_field_checked(f,p,method);
            REQUIRE(sample.is_valid()); REQUIRE(sample.potential.has_value());
            v.x += 0.5*dt*sample.electric_field.x; v.y += 0.5*dt*sample.electric_field.y;
        }
        return std::abs(0.5*(v.x*v.x+v.y*v.y) + *sample.potential - initial);
    };
    const auto coarse = energy_drift(FieldEvaluationMethod::TrilinearPhiGradient,0.01);
    const auto fine = energy_drift(FieldEvaluationMethod::TrilinearPhiGradient,0.005);
    CHECK(fine < 0.3*coarse);
    CHECK(fine < 1e-6);
    CHECK(energy_drift(FieldEvaluationMethod::StoredField,0.005) > 1e-3);
}

TEST_CASE("Non-affine Runtime interpolation converges under independent output grid refinement", "[fieldsolver][conservative]") {
    double previous_stored_error = 1e9, previous_gradient_error = 1e9;
    for (const int cells : {4, 8, 16}) {
        FieldArray f;
        f.nx = f.ny = cells + 1; f.nz = 2;
        for (int i = 0; i <= cells; ++i) { f.xs.push_back(double(i)/cells); f.ys.push_back(double(i)/cells); }
        f.zs = {0, 1};
        const auto count = f.nx*f.ny*f.nz;
        f.Ex.resize(count); f.Ey.resize(count); f.Ez.assign(count, 0); f.phi.resize(count); f.valid_mask.assign(count, 1);
        for (int i = 0; i <= cells; ++i) for (int j = 0; j <= cells; ++j) for (int k = 0; k < 2; ++k) {
            const auto idx = field_array_index(i,j,k,f.nx,f.ny);
            const double x = f.xs[i], y = f.ys[j];
            f.phi[idx] = x*x*x - 3*x*y*y; f.Ex[idx] = -3*x*x + 3*y*y; f.Ey[idx] = 6*x*y;
        }
        double stored_error = 0, gradient_error = 0;
        for (int i = 0; i < cells; ++i) for (int j = 0; j < cells; ++j) {
            const Vec3 p{(i+0.3)/cells, (j+0.6)/cells, 0.5};
            auto error = [&](FieldEvaluationMethod method) {
                const auto sample = interpolate_field_checked(f,p,method);
                REQUIRE(sample.is_valid());
                return std::hypot(sample.electric_field.x - (-3*p.x*p.x+3*p.y*p.y),
                                  sample.electric_field.y - 6*p.x*p.y);
            };
            stored_error = std::max(stored_error,error(FieldEvaluationMethod::StoredField));
            gradient_error = std::max(gradient_error,error(FieldEvaluationMethod::TrilinearPhiGradient));
        }
        CHECK(stored_error < previous_stored_error*0.3);
        CHECK(gradient_error < previous_gradient_error*0.6);
        CHECK(stored_error < 0.1/(cells*cells));
        CHECK(gradient_error < 3.0/cells);
        previous_stored_error = stored_error; previous_gradient_error = gradient_error;
    }
}
