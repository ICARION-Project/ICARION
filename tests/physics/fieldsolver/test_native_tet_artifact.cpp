// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/utils/CompositeFieldProvider.h"
#include "fieldsolver/utils/NativeTetFieldProvider.h"
#include <H5Cpp.h>
#include <atomic>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <thread>
using namespace ICARION::fieldsolver;
using namespace ICARION::fieldsolver::fem_tet;
namespace {
struct File {
    std::filesystem::path path;
    File() {
        static std::atomic<unsigned> serial{0};
        path = std::filesystem::temp_directory_path() /
               ("icarion-native-artifact-" +
                std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + "-" +
                std::to_string(serial++) + ".h5");
    }
    ~File() {
        std::error_code e;
        std::filesystem::remove(path, e);
    }
};
TetMesh fixture() {
    TetMesh m;
    m.nodes = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    m.tets.push_back({{0, 1, 2, 3}, 1});
    m.boundary_faces = {{{0, 1, 2}, 1}, {{0, 1, 3}, 1}, {{0, 2, 3}, 1}, {{1, 2, 3}, 2}};
    return m;
}
Json::Value contract(bool sphere = false) {
    Json::Value j;
    j["contract"] = "analytic_physical_mesh_intersection_v1";
    for (auto v : {-2., 2.}) {
        Json::Value p(Json::arrayValue);
        for (int i = 0; i < 3; ++i)
            p.append(v);
        j["reference_box_m"].append(p);
    }
    j["maximum_conductor_deviation_m"] = sphere ? .5 : 0.;
    j["reference_boundary_tags"].append(1);
    j["conductors"] = Json::Value(Json::arrayValue);
    if (!sphere)
        j["reference_boundary_tags"].append(2);
    else {
        Json::Value b;
        b["id"] = "outer-shell";
        b["kind"] = "exterior_sphere";
        b["radius_m"] = 1.;
        for (int i = 0; i < 3; ++i)
            b["center_m"].append(0.);
        b["boundary_tags"].append(2);
        j["conductors"].append(b);
    }
    return j;
}
Json::Value provenance() {
    Json::Value p;
    p["backend"] = "fem_tet";
    p["source_identity"] = "synthetic-regression";
    p["input_mesh_sha256"] = std::string(64, '0');
    p["coefficient_origin"] = "manufactured_reference";
    return p;
}
double potential(Vec3 p, int order) {
    return 2 * p.x - 3 * p.y + 4 * p.z + (order == 2 ? p.x * p.x - p.y * p.y : 0.);
}
std::unique_ptr<ISolvedTetField> field(int order = 2) {
    auto m = fixture();
    std::vector<double> p;
    for (auto x : m.nodes)
        p.push_back(potential(x, order));
    if (order == 2)
        for (auto e : build_tet_p2_topology(m).edges)
            p.push_back(potential((m.nodes[e.first] + m.nodes[e.second]) * .5, order));
    return restore_tet_field(std::move(m), std::move(p), order);
}
} // namespace
TEST_CASE("Native artifact roundtrip preserves P1 P2 coefficients and explicit semantics",
          "[native_artifact]") {
    for (int order : {1, 2}) {
        File f;
        auto solved = field(order);
        write_native_tet_field(f.path, *solved, contract(), provenance());
        NativeTetFieldProvider p(f.path);
        TetQueryCache cache;
        for (Vec3 x : {Vec3{.1, .2, .3}, Vec3{0, .2, .3}, Vec3{.2, .2, .6}}) {
            auto s = p.sample_checked(x, cache);
            REQUIRE(s.status == NativeFieldStatus::ValidVacuum);
            CHECK(s.value.potential_V ==
                  Catch::Approx(potential(x, order)).epsilon(0).margin(2e-13));
            CHECK(s.value.electric_field_V_per_m.x ==
                  Catch::Approx(-2 - (order == 2 ? 2 * x.x : 0)).epsilon(0).margin(2e-13));
            CHECK(s.value.electric_field_V_per_m.y ==
                  Catch::Approx(3 + (order == 2 ? 2 * x.y : 0)).epsilon(0).margin(2e-13));
            CHECK(s.value.electric_field_V_per_m.z == Catch::Approx(-4).epsilon(0).margin(2e-13));
        }
        CHECK(cache.locality_hits == 2);
        CHECK_THROWS(write_native_tet_field(f.path, *solved, contract(), provenance()));
        NativeTetLoadLimits limits;
        limits.maximum_payload_bytes = 32;
        CHECK_THROWS(load_native_tet_field(f.path, limits));
    }
}
TEST_CASE("Native physical vacuum and faceted numerical support are independently classified",
          "[native_artifact]") {
    File f;
    auto solved = field();
    auto g = contract(true);
    write_native_tet_field(f.path, *solved, g, provenance());
    NativeTetFieldProvider p(f.path);
    TetQueryCache c;
    CHECK(p.sample_checked({.1, .2, .3}, c).status == NativeFieldStatus::ValidVacuum);
    CHECK(p.sample_checked({.5, .5, .5}, c).status == NativeFieldStatus::VacuumOutsideMesh);
    CHECK(p.sample_checked({1.1, 0, 0}, c).status == NativeFieldStatus::InsideConductor);
    CHECK(p.sample_checked({1, 0, 0}, c).status == NativeFieldStatus::PhysicalBoundary);
    CHECK(p.loaded().geometry_deviation_bound_m ==
          Catch::Approx(1 - 1 / std::sqrt(3.)).epsilon(0).margin(2e-15));
    CHECK_THROWS(p.get_E({.5, .5, .5}));
    auto hit = p.physical_geometry().first_contact({0, 0, 0}, {2, 0, 0});
    REQUIRE(hit);
    CHECK(hit->fraction == Catch::Approx(.5));
    g["maximum_conductor_deviation_m"] = .4;
    CHECK_THROWS(NativePhysicalGeometry(g).validate_mesh(fixture()));
}
TEST_CASE("Native artifacts reject missing coefficients corrupt data versions and units",
          "[native_artifact]") {
    for (int mode = 0; mode < 5; ++mode) {
        File f;
        auto solved = field();
        write_native_tet_field(f.path, *solved, contract(), provenance());
        {
            H5::H5File h(f.path.string(), H5F_ACC_RDWR);
            if (mode == 0)
                H5Ldelete(h.getId(), "native_tet/potential_V", H5P_DEFAULT);
            if (mode == 1) {
                auto d = h.openDataSet("native_tet/potential_V");
                std::vector<double> v(10, 0);
                v[0] = std::numeric_limits<double>::quiet_NaN();
                d.write(v.data(), H5::PredType::NATIVE_DOUBLE);
            }
            if (mode == 2) {
                auto a = h.openAttribute("units_coordinates");
                std::string s = "q";
                a.write(a.getStrType(), s);
            }
            if (mode == 3) {
                auto a = h.openAttribute("native_fem_format_version");
                std::string s = "9.0.0";
                a.write(a.getStrType(), s);
            }
            if (mode == 4) {
                auto d = h.openDataSet("native_tet/tetrahedra");
                std::int64_t v[4] = {0, 1, 2, 999};
                d.write(v, H5::PredType::NATIVE_INT64);
            }
        }
        CHECK_THROWS(load_native_tet_field(f.path));
    }
}
TEST_CASE("Native provider is immutable across threads and cache ownership changes",
          "[native_artifact]") {
    File f;
    auto solved = field();
    write_native_tet_field(f.path, *solved, contract(), provenance());
    NativeTetFieldProvider p(f.path);
    std::atomic<int> failures{0};
    std::vector<std::thread> workers;
    for (int n = 0; n < 4; ++n)
        workers.emplace_back([&] {
            TetQueryCache cache;
            for (int i = 0; i < 1000; ++i) {
                auto s = p.sample_checked({.1, .2, .3}, cache);
                if (s.status != NativeFieldStatus::ValidVacuum ||
                    std::abs(s.value.potential_V - potential({.1, .2, .3}, 2)) > 2e-13)
                    ++failures;
            }
        });
    for (auto& t : workers)
        t.join();
    CHECK(failures == 0);
    TetQueryCache c;
    p.sample_checked({.1, .2, .3}, c);
    auto owner = c.owner;
    NativeTetFieldProvider other(f.path);
    other.sample_checked({.1, .2, .3}, c);
    CHECK(c.owner != owner);
    CHECK(c.locality_hits == 0);
}

TEST_CASE("Native analytic contact rejects thin-conductor tunneling and distinguishes grazing",
          "[native_artifact][boundary]") {
    auto g = contract();
    g["conductors"] = Json::Value(Json::arrayValue);
    Json::Value body;
    body["id"] = "thin-slab";
    body["kind"] = "halfspaces";
    body["boundary_tags"].append(3);
    for (auto plane : {std::array<double, 4>{1, 0, 0, .21}, std::array<double, 4>{-1, 0, 0, -.2}}) {
        Json::Value p(Json::arrayValue);
        for (auto v : plane)
            p.append(v);
        body["planes"].append(p);
    }
    g["conductors"].append(body);
    NativePhysicalGeometry geometry(g);
    CHECK(geometry.classify({0, 0, 0}).kind == ICARION::geometry::PhysicalPointKind::Vacuum);
    CHECK(geometry.classify({1, 0, 0}).kind == ICARION::geometry::PhysicalPointKind::Vacuum);
    auto hit = geometry.first_contact({0, 0, 0}, {1, 0, 0});
    REQUIRE(hit);
    CHECK(hit->fraction == Catch::Approx(.2));
    CHECK(geometry.classify({.205, 0, 0}).kind ==
          ICARION::geometry::PhysicalPointKind::ConductorInterior);
    CHECK_THROWS(
        geometry.validate_mesh(fixture())); // unsupported hidden body is not silently certified
    auto sphere = contract(true);
    sphere["conductors"][0]["kind"] = "sphere";
    NativePhysicalGeometry curved(sphere);
    auto grazing = curved.first_contact({-2, 1, 0}, {2, 1, 0});
    REQUIRE(grazing);
    CHECK(grazing->fraction == Catch::Approx(.5));
    CHECK_FALSE(curved.first_contact({-2, 1.001, 0}, {2, 1.001, 0}));
    CHECK(curved.first_contact({-2, .999, 0}, {2, .999, 0}));
}

TEST_CASE("Native physical classifier rejects conductor lens inside a faceted vacuum tetrahedron",
          "[native_artifact]") {
    auto m = fixture();
    m.nodes = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}};
    m.boundary_faces = {{{0, 1, 2}, 2}, {{0, 1, 3}, 1}, {{0, 2, 3}, 1}, {{1, 2, 3}, 1}};
    auto g = contract(true);
    g["conductors"][0]["kind"] = "sphere";
    auto solved = restore_tet_field(m, {0, 0, 0, 0}, 1);
    File file;
    write_native_tet_field(file.path, *solved, g, provenance());
    NativeTetFieldProvider p(file.path);
    TetQueryCache cache;
    REQUIRE(solved->sample_point({.5, .5, .5}, cache).valid);
    CHECK(p.sample_checked({.5, .5, .5}, cache).status == NativeFieldStatus::InsideConductor);
    CHECK_THROWS(p.get_E({.5, .5, .5}));
}

TEST_CASE("Native artifact rejects non-self-contained HDF5 payloads", "[native_artifact]") {
    File f;
    auto solved = field();
    write_native_tet_field(f.path, *solved, contract(), provenance());
    {
        H5::H5File h(f.path.string(), H5F_ACC_RDWR);
        H5Ldelete(h.getId(), "native_tet/potential_V", H5P_DEFAULT);
        H5Lcreate_soft("/native_tet/vertices_m", h.getId(), "native_tet/potential_V", H5P_DEFAULT,
                       H5P_DEFAULT);
    }
    CHECK_THROWS(load_native_tet_field(f.path));
}

TEST_CASE("Native superposition preserves Constant DC RF scales and rejects geometry mismatch",
          "[native_artifact][superposition]") {
    File f;
    auto solved = field();
    write_native_tet_field(f.path, *solved, contract(), provenance());
    auto p = std::make_shared<NativeTetFieldProvider>(f.path);
    ICARION::config::DomainConfig domain;
    domain.fields.dc.axial_V = ICARION::config::ValueOrWaveform(3.);
    domain.fields.rf.voltage_V = ICARION::config::ValueOrWaveform(2.);
    domain.fields.rf.frequency_Hz = ICARION::config::ValueOrWaveform(5.);
    CompositeFieldProvider::FieldTerm constant, dc, rf;
    constant.native_provider = p;
    constant.constant_scale = 2.;
    dc.native_provider = p;
    dc.kind = decltype(dc.kind)::DC_Axial;
    rf.native_provider = p;
    rf.kind = decltype(rf.kind)::RF;
    CompositeFieldProvider composite({constant, dc, rf}, &domain);
    const Vec3 x{.1, .2, .3};
    for (double t : {0., .05, .1}) {
        auto expected = p->get_E(x) * (5. + 2. * std::cos(10. * M_PI * t));
        auto actual = composite.get_E_for_trajectory(x, t, 19);
        CHECK(actual.x == Catch::Approx(expected.x).epsilon(0).margin(2e-13));
        CHECK(actual.y == Catch::Approx(expected.y).epsilon(0).margin(2e-13));
        CHECK(actual.z == Catch::Approx(expected.z).epsilon(0).margin(2e-13));
        CHECK(composite.get_phi(x, t) ==
              Catch::Approx(p->get_phi(x) * (5. + 2. * std::cos(10. * M_PI * t)))
                  .epsilon(0)
                  .margin(2e-13));
    }
    CHECK(composite.conductor_geometry()->identity() == p->physical_geometry().identity());
    File other;
    write_native_tet_field(other.path, *solved, contract(true), provenance());
    dc.native_provider = std::make_shared<NativeTetFieldProvider>(other.path);
    CHECK_THROWS(CompositeFieldProvider({constant, dc}, &domain));
    dc.native_provider = p;
    dc.kind = decltype(dc.kind)::TWIMS;
    CHECK_THROWS(CompositeFieldProvider({dc}, &domain));
}

TEST_CASE("Native provider serves tilted physical vacuum despite a masked Cartesian stencil",
          "[native_artifact][geometry]") {
    TetMesh mesh;
    mesh.nodes = {{0, 0, 0}, {1, 0, -1}, {0, 1, 0}, {0, 0, 1}};
    mesh.tets.push_back({{0, 1, 2, 3}, 1});
    mesh.boundary_faces = {{{0, 1, 2}, 2}, {{0, 1, 3}, 1}, {{0, 2, 3}, 1}, {{1, 2, 3}, 1}};
    auto solved = restore_tet_field(mesh, {0, -1, -2, 4}, 1);
    auto geometry = contract();
    geometry["reference_boundary_tags"] = Json::Value(Json::arrayValue);
    geometry["reference_boundary_tags"].append(1);
    Json::Value body;
    body["id"] = "tilted-plane";
    body["kind"] = "halfspaces";
    body["boundary_tags"].append(2);
    Json::Value plane(Json::arrayValue);
    for (double v : {1., 0., 1., 0.})
        plane.append(v);
    body["planes"].append(plane);
    geometry["conductors"].append(body);
    File f;
    write_native_tet_field(f.path, *solved, geometry, provenance());
    NativeTetFieldProvider provider(f.path);
    TetQueryCache cache;
    const Vec3 p{.2, .2, -.2 + 1e-9};
    auto sample = provider.sample_checked(p, cache);
    REQUIRE(sample.status == NativeFieldStatus::ValidVacuum);
    CHECK(sample.value.electric_field_V_per_m.x == Catch::Approx(-3).epsilon(0).margin(2e-13));
    SolverGridSpec grid;
    grid.x_m = {.1, .3};
    grid.y_m = {.1, .3};
    grid.z_m = {-.3, -.1};
    auto array = solved->sample_cartesian(grid);
    CHECK(interpolate_field_checked(array, p, FieldEvaluationMethod::TrilinearPhiGradient).status ==
          FieldSampleStatus::InvalidMask);
    CHECK(provider.sample_checked({.2, .2, -.2 - 1e-9}, cache).status ==
          NativeFieldStatus::InsideConductor);
}

TEST_CASE("Native provider preserves disconnected vacuum components across a thin conductor",
          "[native_artifact][geometry]") {
    TetMesh m;
    m.nodes = {{0, 0, 0},   {0, 1, 0},   {0, 0, 1},   {-1, 0, 0},
               {.01, 0, 0}, {.01, 1, 0}, {.01, 0, 1}, {1.01, 0, 0}};
    m.tets = {{{0, 1, 2, 3}, 1}, {{4, 5, 6, 7}, 2}};
    m.boundary_faces = {{{0, 1, 2}, 2}, {{0, 1, 3}, 1}, {{0, 2, 3}, 1}, {{1, 2, 3}, 1},
                        {{4, 5, 6}, 3}, {{4, 5, 7}, 1}, {{4, 6, 7}, 1}, {{5, 6, 7}, 1}};
    auto solved = restore_tet_field(m, {0, 0, 0, 1, 0, 0, 0, 1}, 1);
    auto geometry = contract();
    geometry["reference_boundary_tags"] = Json::Value(Json::arrayValue);
    geometry["reference_boundary_tags"].append(1);
    Json::Value b;
    b["id"] = "thin-slab";
    b["kind"] = "halfspaces";
    b["boundary_tags"].append(2);
    b["boundary_tags"].append(3);
    for (auto a : {std::array<double, 4>{-1, 0, 0, 0}, std::array<double, 4>{1, 0, 0, .01}}) {
        Json::Value plane(Json::arrayValue);
        for (double v : a)
            plane.append(v);
        b["planes"].append(plane);
    }
    geometry["conductors"].append(b);
    File f;
    write_native_tet_field(f.path, *solved, geometry, provenance());
    NativeTetFieldProvider provider(f.path);
    TetQueryCache cache;
    for (auto p : {Vec3{-.1, .1, .1}, Vec3{.11, .1, .1}}) {
        auto s = provider.sample_checked(p, cache);
        REQUIRE(s.status == NativeFieldStatus::ValidVacuum);
        CHECK(s.value.potential_V == Catch::Approx(.1).epsilon(0).margin(2e-13));
        CHECK(s.value.electric_field_V_per_m.x ==
              Catch::Approx(p.x < 0 ? 1. : -1.).epsilon(0).margin(2e-13));
    }
    CHECK(provider.sample_checked({.005, .1, .1}, cache).status ==
          NativeFieldStatus::InsideConductor);
    CHECK_THROWS(provider.get_E({.005, .1, .1}));
    auto contact = provider.physical_geometry().first_contact({-.1, .1, .1}, {.11, .1, .1});
    REQUIRE(contact);
    CHECK(contact->position_m.x == Catch::Approx(0.).epsilon(0).margin(2e-15));
}
