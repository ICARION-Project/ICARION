// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "core/config/types/FieldProviderModel.h"
#include "core/integrator/boundaries/CylindricalAbsorptionStep.h"
#include "core/physics/forces/ElectricFieldForce.h"
#include "fieldsolver/utils/NativeTetFieldProvider.h"
#include <algorithm>
#include <atomic>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <cmath>
#include <limits>
#include <map>
#include <thread>
using namespace ICARION;
using namespace ICARION::fieldsolver;
using namespace ICARION::fieldsolver::fem_tet;
namespace {
void box(TetMesh& mesh, double lo, double hi, int cells = 1) {
    const int offset = static_cast<int>(mesh.nodes.size());
    for (int x = 0; x <= cells; ++x)
        for (int y = 0; y < 2; ++y)
            for (int z = 0; z < 2; ++z)
                mesh.nodes.push_back({lo + (hi - lo) * x / cells, double(y), double(z)});
    auto node = [&](std::array<int, 3> p) { return offset + 4 * p[0] + 2 * p[1] + p[2]; };
    for (int x = 0; x < cells; ++x) {
        std::array<int, 3> permutation{0, 1, 2};
        do {
            std::array<int, 3> p{x, 0, 0};
            TetElement tet;
            tet.physical_tag = 1;
            tet.nodes[0] = node(p);
            for (int i = 0; i < 3; ++i) {
                ++p[permutation[i]];
                tet.nodes[i + 1] = node(p);
            }
            mesh.tets.push_back(tet);
        } while (std::next_permutation(permutation.begin(), permutation.end()));
    }
}
std::unique_ptr<ISolvedTetField> zero(TetMesh mesh, int order = 1) {
    const auto n = order == 1 ? mesh.nodes.size() : build_tet_p2_topology(mesh).total_dofs();
    return restore_tet_field(std::move(mesh), std::vector<double>(n, 0.), order);
}
std::shared_ptr<NativeTetFieldProvider> provider(TetMesh mesh, bool conductor,
                                                 double plane_position = 1.) {
    std::map<std::array<int, 3>, unsigned> faces;
    for (auto& tet : mesh.tets)
        for (int omitted = 0; omitted < 4; ++omitted) {
            std::array<int, 3> f{};
            int j = 0;
            for (int i = 0; i < 4; ++i)
                if (i != omitted)
                    f[j++] = tet.nodes[i];
            std::sort(f.begin(), f.end());
            ++faces[f];
        }
    for (auto& [f, count] : faces)
        if (count == 1) {
            const bool electrode = conductor && std::all_of(f.begin(), f.end(), [&](int i) {
                                       return mesh.nodes[i].x == plane_position;
                                   });
            mesh.boundary_faces.push_back({f, electrode ? 2 : 1});
        }
    Json::Value g;
    g["contract"] = "analytic_physical_mesh_intersection_v1";
    for (double v : {-2., 2.}) {
        Json::Value p(Json::arrayValue);
        for (int i = 0; i < 3; ++i)
            p.append(v);
        g["reference_box_m"].append(p);
    }
    g["maximum_conductor_deviation_m"] = 0.;
    g["reference_boundary_tags"].append(1);
    g["conductors"] = Json::Value(Json::arrayValue);
    if (conductor) {
        Json::Value body;
        body["id"] = "plane";
        body["kind"] = "halfspaces";
        body["boundary_tags"].append(2);
        Json::Value plane(Json::arrayValue);
        for (double v : {-1., 0., 0., -plane_position})
            plane.append(v);
        body["planes"].append(plane);
        g["conductors"].append(body);
    }
    LoadedNativeTetField loaded;
    loaded.physical_geometry = std::make_shared<NativePhysicalGeometry>(g);
    loaded.physical_geometry->validate_mesh(mesh);
    loaded.field = zero(std::move(mesh), 2);
    return std::make_shared<NativeTetFieldProvider>(std::move(loaded));
}
} // namespace
TEST_CASE("Native contact rejects an endpoint admitted only by barycentric roundoff",
          "[native_segment]") {
    TetMesh mesh;
    mesh.nodes = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    mesh.tets = {{{0, 1, 2, 3}, 1}};
    auto contact = provider(mesh, false);
    const Vec3 a{.2, .2, .2}, b{.5, .5, 5e-15};
    TetQueryCache cache;
    const auto first = contact->loaded().field->sample_point(a, cache);
    const auto last = contact->loaded().field->sample_point(b, cache);
    REQUIRE(first.valid);
    REQUIRE(last.valid);
    REQUIRE(first.tetrahedron_index == last.tetrahedron_index);
    REQUIRE_FALSE(contact->loaded().field->supports_segment(a, b));
    CHECK_THROWS(contact->validate_contact_approach(a, b));
}
TEST_CASE("Native support certifies same and multiple consecutive elements without changing fields",
          "[native_segment]") {
    for (int order : {1, 2}) {
        TetMesh mesh;
        box(mesh, 0., 6., 6);
        auto field = zero(mesh, order);
        const auto coefficients = field->native_potential();
        CHECK(field->supports_segment({.1, .2, .3}, {.15, .2, .3}));
        CHECK(field->supports_segment({.1, .2, .3}, {5.9, .2, .3}));
        CHECK(field->supports_segment({5.9, .2, .3}, {.1, .2, .3}));
        CHECK(field->supports_segment({.1, .2, .3}, {.1, .2, .3}));
        CHECK(field->supports_segment({.1, 1., .5}, {5.9, 1., .5}));
        CHECK(field->supports_segment({.1, 0., 0.}, {5.9, 0., 0.}));
        CHECK_FALSE(field->supports_segment({-.1, .2, .3}, {.1, .2, .3}));
        CHECK_FALSE(field->supports_segment({.1, .2, .3}, {6.1, .2, .3}));
        CHECK_FALSE(
            field->supports_segment({std::numeric_limits<double>::quiet_NaN(), 0, 0}, {0, 0, 0}));
        CHECK(field->native_potential() == coefficients);
    }
}
TEST_CASE("Native support joins shared face edge and vertex intervals exactly",
          "[native_segment]") {
    TetMesh face;
    face.nodes = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}};
    face.tets = {{{0, 1, 2, 3}, 1}, {{1, 2, 3, 4}, 1}};
    CHECK(zero(face)->supports_segment({.2, .2, .2}, {.5, .5, .5}));
    TetMesh vertex;
    vertex.nodes = {{0, 0, 0}, {-1, 0, 0}, {0, -1, 0}, {0, 0, -1}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    vertex.tets = {{{0, 1, 2, 3}, 1}, {{0, 4, 5, 6}, 1}};
    CHECK(zero(vertex)->supports_segment({-.1, -.1, -.1}, {.1, .1, .1}));
    TetMesh edge;
    edge.nodes = {{0, 0, 0}, {0, 0, 1}, {-1, 0, 0}, {0, -1, 0}, {1, 0, 0}, {0, 1, 0}};
    edge.tets = {{{0, 1, 2, 3}, 1}, {{0, 1, 4, 5}, 1}};
    CHECK(zero(edge)->supports_segment({-.1, -.1, .2}, {.1, .1, .2}));
    // Keep the old containment allowance out of interval joins. Even a gap
    // smaller than 64*epsilon is real, not an approximate adjacency relation.
    const double gap = std::ldexp(1., -48);
    vertex.nodes.push_back({gap, gap, gap});
    vertex.tets[1].nodes[0] = 7;
    CHECK_FALSE(zero(vertex)->supports_segment({-.1, -.1, -.1}, {.1, .1, .1}));
    vertex.nodes[7] = {0, 0, 0}; // coincident but disconnected FEM component
    CHECK_FALSE(zero(vertex)->supports_segment({-.1, -.1, -.1}, {.1, .1, .1}));
}
TEST_CASE("Native interval certificates reject gaps even within one mesh vertex component",
          "[native_segment]") {
    for (double width : {.1, std::ldexp(1., -48)}) {
        TetMesh m;
        m.nodes = {{0, 0, 1},  {-1, -1, 0}, {-1, 1, 0},   {-width, 0, 0},
                   {1, -1, 0}, {1, 1, 0},   {width, 0, 0}};
        m.tets = {{{0, 1, 2, 3}, 1}, {{0, 4, 5, 6}, 1}};
        auto field = zero(m);
        TetQueryCache cache;
        const auto first = field->sample_point({-.3, 0, .2}, cache);
        const auto last = field->sample_point({.3, 0, .2}, cache);
        REQUIRE(first.valid);
        REQUIRE(last.valid);
        CHECK_FALSE(field->supports_segment({-.3, 0, .2}, {.3, 0, .2}, last.tetrahedron_index,
                                            {{-1, 0, 0, -.3}}));
        CHECK_FALSE(field->supports_segment({-.3, 0, .2}, {.3, 0, .2}));
        CHECK_FALSE(field->supports_segment({.3, 0, .2}, {-.3, 0, .2}));
    }
}
TEST_CASE(
    "Native contact endpoint admission preserves point roundoff without padding internal joins",
    "[native_segment]") {
    TetMesh m;
    box(m, 0., 1., 2);
    for (auto& p : m.nodes) {
        const auto x = p.x, z = p.z;
        p.x = x + z;
        p.z = z - x;
    }
    auto field = zero(m, 2);
    const Vec3 a{.4, .2, .2}, b{.9, .2, std::nextafter(-.9, -1.)};
    TetQueryCache cache;
    const auto first = field->sample_point(a, cache), last = field->sample_point(b, cache);
    REQUIRE(first.valid);
    REQUIRE(last.valid);
    REQUIRE(first.tetrahedron_index != last.tetrahedron_index);
    CHECK_FALSE(field->supports_segment(a, b)); // exact dyadic endpoint lies just outside
    CHECK(field->supports_segment(a, b, last.tetrahedron_index, {{1, 0, 1, 0}}));
    CHECK_FALSE(field->supports_segment(a, b, last.tetrahedron_index, {{1, 0, 1, -1e-8}}));
    CHECK_FALSE(
        field->supports_segment(a, b, last.tetrahedron_index, {{1, 0, 1, 0}, {0, 1, 0, .1}}));
    CHECK_FALSE(
        field->supports_segment(a, {.9, .2, -.900001}, last.tetrahedron_index, {{1, 0, 1, 0}}));
}
TEST_CASE("Native support handles admitted thin elements and remains bounded", "[native_segment]") {
    TetMesh thin;
    thin.nodes = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1e-8}, {0, 0, -1e-8}};
    thin.tets = {{{0, 1, 2, 3}, 1}, {{0, 1, 2, 4}, 1}};
    CHECK(zero(thin)->supports_segment({.1, .1, 1e-9}, {.1, .1, -1e-9}));
    TetMesh large;
    box(large, 0, 800, 800);
    CHECK_FALSE(zero(large)->supports_segment({.1, .2, .3}, {799.9, .2, .3}));
}
TEST_CASE("Native contact keeps physical classification and rejects a tiny unsupported approach",
          "[native_segment]") {
    TetMesh whole;
    box(whole, 0., 1., 2);
    auto valid = provider(whole, true);
    CHECK_NOTHROW(valid->validate_contact_approach({.8, .3, .3}, {.9, .3, .3}));
    CHECK_NOTHROW(valid->validate_contact_approach({.2, .3, .3}, {1., .3, .3}));
    TetQueryCache cache;
    CHECK(valid->sample_checked({1.1, .3, .3}, cache).status == NativeFieldStatus::InsideConductor);
    const Vec3 rounded_inside{std::nextafter(1., 2.), .3, .3};
    CHECK(valid->sample_checked(rounded_inside, cache).status ==
          NativeFieldStatus::InsideConductor);
    CHECK_THROWS(valid->get_E(rounded_inside));
    TetMesh gap;
    box(gap, -1., -3e-13);
    box(gap, -2e-13, 0.);
    auto unavailable = provider(gap, true, 0.);
    const Vec3 a{-5e-13, .3, .3}, b{0., .3, .3};
    const auto first = unavailable->loaded().field->sample_point(a, cache);
    const auto last = unavailable->loaded().field->sample_point(b, cache);
    REQUIRE(first.valid);
    REQUIRE(last.valid);
    CHECK_FALSE(unavailable->loaded().field->supports_segment(a, b, last.tetrahedron_index,
                                                              {{-1, 0, 0, 0}}));
    CHECK_FALSE(unavailable->loaded().field->supports_segment(a, b));
    CHECK_THROWS_WITH(unavailable->validate_contact_approach(a, b),
                      "Native contact approach lacks continuous mesh support; no extrapolation or "
                      "loss inference");
    config::DomainConfig domain;
    domain.geometry.origin_m = {0, 0, -2};
    domain.geometry.radius_m = 2.;
    domain.geometry.length_m = 4.;
    auto propagate = [&](std::shared_ptr<NativeTetFieldProvider> p, Vec3 start, Vec3 velocity,
                         double dt) {
        config::FieldProviderModel model(p);
        physics::ForceRegistry forces(domain);
        forces.set_field_model(&model);
        forces.add_force(std::make_unique<physics::ElectricFieldForce>(p));
        IonState state;
        state.pos = start;
        state.vel = velocity;
        state.mass_kg = 1.;
        state.ion_charge_C = 1.;
        state.active = state.born = true;
        auto ions = core::IonEnsemble::from_legacy({state});
        integrator::RK4Strategy rk;
        if (p == unavailable) {
            CHECK_THROWS_WITH(integrator::step_absorbing_cylinder(rk, ions, 0, 0., dt, forces,
                                                                  domain, &p->physical_geometry()),
                              "Native contact approach lacks continuous mesh support; no "
                              "extrapolation or loss inference");
            CHECK(ions.get_pos(0).x == start.x);
            CHECK(ions.get_vel(0).x == velocity.x);
            CHECK(ions.is_active(0));
        } else {
            auto result = integrator::step_absorbing_cylinder(rk, ions, 0, 0., dt, forces, domain,
                                                              &p->physical_geometry());
            CHECK(result.absorbed);
            CHECK(result.elapsed_s == Catch::Approx(.2).epsilon(0).margin(2e-12));
            CHECK(ions.get_pos(0).x == Catch::Approx(1.).epsilon(0).margin(1e-12));
        }
    };
    propagate(unavailable, a, {1, 0, 0}, 1e-12);
    propagate(valid, {.8, .3, .3}, {1, 0, 0}, .25);
}
TEST_CASE("Native segment certificates are immutable across independent query threads",
          "[native_segment]") {
    TetMesh mesh;
    box(mesh, 0., 6., 6);
    auto field = zero(mesh, 2);
    std::atomic<int> failures{0};
    std::vector<std::thread> threads;
    for (int n = 0; n < 4; ++n)
        threads.emplace_back([&] {
            try {
                for (int i = 0; i < 10; ++i)
                    if (!field->supports_segment({.1, .2, .3}, {5.9, .2, .3}))
                        ++failures;
            } catch (...) {
                ++failures;
            }
        });
    for (auto& thread : threads)
        thread.join();
    CHECK(failures.load() == 0);
}
