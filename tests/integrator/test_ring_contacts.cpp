// SPDX-License-Identifier: GPL-3.0-only
#include "core/config/types/AnalyticalFieldModel.h"
#include "core/config/types/FieldProviderModel.h"
#include "core/geometry/RingConductorGeometry.h"
#include "core/integrator/boundaries/CylindricalAbsorptionStep.h"
#include "core/physics/forces/ElectricFieldForce.h"
#include "fieldsolver/utils/RingRZFieldProvider.h"
#include "fieldsolver/utils/CompositeFieldProvider.h"
#ifndef ICARION_BUILD_CORE_ONLY
#include "fieldsolver/io/FieldSolverProvenance.h"
#endif
#include <functional>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <filesystem>
using namespace ICARION;
using namespace ICARION::geometry;
namespace {
std::shared_ptr<RingConductorGeometry> rings() {
    return std::make_shared<RingConductorGeometry>(
        std::vector<RingVolume>{{"r0", .0044, .0054, .01, .012}, {"r1", .0044, .0054, .02, .022}},
        "test-rings");
}
class EmptyField final : public IFieldProvider {
  public:
    std::shared_ptr<RingConductorGeometry> geom = rings();
    Vec3 get_E(const Vec3& p) const override {
        if (geom->classify(p).kind != PhysicalPointKind::Vacuum)
            throw std::runtime_error("sample in metal");
        return {0, 0, 0};
    }
    std::shared_ptr<const IConductorGeometry> conductor_geometry() const override {
        return geom;
    }
};
} // namespace
TEST_CASE("Finite annular conductor contact does not close ring gaps", "[rings]") {
    auto g = rings();
    CHECK(g->classify({.0041, 0, .011}).kind == PhysicalPointKind::Vacuum);
    CHECK(g->classify({.0045, 0, .011}).kind == PhysicalPointKind::ConductorInterior);
    CHECK(g->classify({.0044, 0, .011}).kind == PhysicalPointKind::Boundary);
    CHECK_FALSE(g->first_contact({.0039, 0, .015}, {.0056, 0, .015}));
    auto hit = g->first_contact({.0039, 0, .011}, {.0058, 0, .011});
    REQUIRE(hit);
    CHECK(hit->conductor_id == "r0");
    CHECK(hit->position_m.x == Catch::Approx(.0044).margin(1e-18));
    CHECK(hit->outward_normal.x == -1);
    hit = g->first_contact({.0058, 0, .011}, {.0039, 0, .011});
    REQUIRE(hit);
    CHECK(hit->position_m.x == Catch::Approx(.0054).margin(1e-18));
    CHECK(hit->outward_normal.x == 1);
    hit = g->first_contact({.005, 0, .015}, {.005, 0, .025});
    REQUIRE(hit);
    CHECK(hit->position_m.z == .02);
    CHECK(hit->conductor_id == "r1");
    // Both endpoints vacuum, but the path crosses finite metal.
    REQUIRE(g->first_contact({-.006, 0, .011}, {.006, 0, .011}));
    CHECK_FALSE(g->first_contact({-.006, std::nextafter(.0054, 1.), .011},
                                 {.006, std::nextafter(.0054, 1.), .011}));
    REQUIRE(g->first_contact({-.006, .0054, .011}, {.006, .0054, .011}));
    REQUIRE(g->first_contact({.0044, 0, .009}, {.0044, 0, .013}));
    CHECK_FALSE(g->first_contact({std::nextafter(.0044, 0.), 0, .009},
                                 {std::nextafter(.0044, 0.), 0, .013}));
    CHECK_THROWS(g->classify({NAN, 0, 0}));
    CHECK_THROWS(g->first_contact({0, 0, 0}, {INFINITY, 0, 0}));
}
TEST_CASE("RK4 terminates on ring metal, permits gaps and rejects a numerical outer exit",
          "[rings]") {
    auto provider = std::make_shared<EmptyField>();
    config::FieldProviderModel model(provider);
    config::DomainConfig domain;
    domain.geometry.radius_m = .006;
    domain.geometry.length_m = .05;
    physics::ForceRegistry registry(domain);
    registry.set_field_model(&model);
    registry.add_force(std::make_unique<physics::ElectricFieldForce>(provider));
    auto initial = [&](double z) {
        IonState ion;
        ion.pos = {.0039, 0, z};
        ion.vel = {1000, 0, 0};
        ion.mass_kg = 1.;
        ion.ion_charge_C = 1.;
        ion.active = ion.born = true;
        return core::IonEnsemble::from_legacy({ion});
    };
    integrator::RK4Strategy rk;
    for (double dt : {.25e-6, 1e-6, 2e-6}) {
        auto ions = initial(.011);
        double time = 0;
        bool absorbed = false;
        for (int n = 0; n < 10 && !absorbed; ++n) {
            auto step = integrator::step_absorbing_cylinder(rk, ions, 0, time, dt, registry, domain,
                                                            provider->geom.get());
            time += step.elapsed_s;
            absorbed = step.absorbed;
        }
        REQUIRE(absorbed);
        CHECK(time == Catch::Approx(.5e-6).epsilon(0).margin(2e-15));
        CHECK(ions.get_pos(0).x == Catch::Approx(.0044).epsilon(0).margin(2e-15));
    }
    auto gap = initial(.015);
    auto step = integrator::step_absorbing_cylinder(rk, gap, 0, 0, 1.5e-6, registry, domain,
                                                    provider->geom.get());
    CHECK_FALSE(step.absorbed);
    CHECK(gap.get_pos(0).x == Catch::Approx(.0054).margin(1e-15));
    auto outside = initial(.015);
    auto pos = outside.get_pos(0);
    CHECK_THROWS(integrator::step_absorbing_cylinder(rk, outside, 0, 0, 4e-6, registry, domain,
                                                     provider->geom.get()));
    CHECK(outside.get_pos(0).x == pos.x);
    CHECK(outside.is_active(0));
}
namespace {
std::string artifact(bool corrupt = false, bool aligned = true) {
    const auto path =
        (std::filesystem::temp_directory_path() / "icarion_ring_rz_contact_test.h5").string();
    H5::H5File f(path, H5F_ACC_TRUNC);
    auto attr = [&](const char* k, const char* v) {
        H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
        auto a = f.createAttribute(k, type, H5::DataSpace(H5S_SCALAR));
        std::string value = v;
        a.write(type, value);
    };
    for (auto kv : {std::pair{"icarion_artifact_type", "rotational_symmetric_field"},
                    {"rotational_field_format_version", "1.0.0"},
                    {"coordinate_system", "cylindrical_rz"},
                    {"axis_order", "r,z"},
                    {"indexing_semantics", "field[ir,iz]"},
                    {"units_coordinates", "m"},
                    {"units_field", "V/m"},
                    {"units_potential", "V"},
                    {"electric_field_convention", "E=-grad(phi)"}})
        attr(kv.first, kv.second);
    const std::vector<double> r{0, .001, .002, .003, .004, .0044, .0054, .006},
        z{0, .01, .012, .02, .022, .05};
    auto axis = [&](const char* k, const std::vector<double>& x) {
        hsize_t n = x.size();
        auto d = f.createDataSet(k, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(1, &n));
        d.write(x.data(), H5::PredType::NATIVE_DOUBLE);
    };
    axis("r", r);
    axis("z", z);
    Json::Value config;
    auto& fs = config["fieldsolver"];
    fs["backend"] = "rotational_symmetric_fd";
    auto& geo = fs["geometry"];
    geo["source"] = "inline";
    geo["type"] = "rotational_symmetric";
    geo["domain"]["r_min_m"] = r.front();
    geo["domain"]["r_max_m"] = r.back();
    geo["domain"]["z_min_m"] = z.front();
    geo["domain"]["z_max_m"] = z.back();
    auto physical = rings();
    for (auto ring : physical->rings()) {
        Json::Value e;
        e["id"] = ring.id;
        e["type"] = "ring";
        e["r_min_m"] = aligned ? ring.ri : ring.ri + 1e-6;
        e["r_max_m"] = ring.ro;
        e["z_min_m"] = ring.z0;
        e["z_max_m"] = ring.z1;
        geo["embedded_electrodes"].append(e);
    }
    Json::StreamWriterBuilder w;
    std::string text = Json::writeString(w, config);
#ifndef ICARION_BUILD_CORE_ONLY
    // Exercise the actual production provenance writer without a field solve.
    fieldsolver::write_fieldsolver_provenance(f, {{"resolved_config", "", text}},
                                               "/fieldsolver_provenance");
#else
    // Core-only intentionally excludes the solver writer; use its byte contract.
    auto group = f.createGroup("fieldsolver_provenance");
    H5::StrType group_str(H5::PredType::C_S1, H5T_VARIABLE);
    for (auto kv : {std::pair{"format_version", "1.0.0"},
                    {"physical_model", "homogeneous_vacuum_electrostatics"}}) {
        auto a = group.createAttribute(kv.first, group_str, H5::DataSpace(H5S_SCALAR));
        a.write(group_str, std::string(kv.second));
    }
    hsize_t bytes = text.size();
    auto json = f.createDataSet("fieldsolver_provenance/resolved_config",
                                H5::PredType::NATIVE_UINT8, H5::DataSpace(1, &bytes));
    json.write(text.data(), H5::PredType::NATIVE_UINT8);
    H5::StrType str(H5::PredType::C_S1, H5T_VARIABLE);
    auto checksum = json.createAttribute("sha256", str, H5::DataSpace(H5S_SCALAR));
    checksum.write(str, utils::sha256_bytes(text));
#endif
    std::vector<double> phi;
    std::vector<unsigned char> mask;
    for (double rr : r)
        for (double zz : z) {
            phi.push_back(rr < .0044 ? 1 - rr * rr / (.0044 * .0044) : 0);
            mask.push_back(rings()->classify({rr, 0, zz}).kind == PhysicalPointKind::Vacuum ? 1
                                                                                            : 0);
        }
    if (corrupt)
        phi[0] = NAN;
    hsize_t shape[2] = {r.size(), z.size()};
    auto d = f.createDataSet("solver_phi", H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, shape));
    d.write(phi.data(), H5::PredType::NATIVE_DOUBLE);
    auto m = f.createDataSet("valid_mask", H5::PredType::NATIVE_UINT8, H5::DataSpace(2, shape));
    m.write(mask.data(), H5::PredType::NATIVE_UINT8);
    return path;
}
} // namespace
TEST_CASE("Native aligned RZ cells retain boundary values without crossing metal", "[rings]") {
    auto path = artifact();
    RingRZFieldProvider field(path);
    CHECK(field.get_E({0, 0, .015}).x == 0);
    CHECK(field.get_E({.0002, 0, .015}).x ==
          Catch::Approx(2 * .0002 / (.0044 * .0044)).epsilon(1e-12));
    CHECK(field.get_E({.0015, 0, .015}).x ==
          Catch::Approx(2 * .0015 / (.0044 * .0044)).epsilon(1e-12));
    CHECK_NOTHROW(field.get_E({.0044 - 1e-12, 0, .011}));
    CHECK_NOTHROW(field.get_E({.005, 0, .015}));
    CHECK_THROWS(field.get_E({.0044, 0, .011}));
    CHECK_THROWS(field.get_E({.005, 0, .011}));
    CHECK_THROWS(field.get_E({.0061, 0, .015}));
    CHECK_THROWS(field.get_E({NAN, 0, .015}));
    CHECK_NOTHROW(field.validate_contact_approach({.0043, 0, .011}, {.0044, 0, .011}));
    CHECK_THROWS(field.validate_contact_approach({.0043, 0, .011}, {.0058, 0, .011}));
    CHECK_THROWS(RingRZFieldProvider(artifact(true)));
    CHECK_THROWS(RingRZFieldProvider(artifact(false, false)));
    std::filesystem::remove(path);
}
TEST_CASE("Extending field coverage preserves the original analytical RF field", "[rings]") {
    config::DomainConfig original;
    original.instrument = config::Instrument::TWIMS;
    original.geometry.radius_m = .004;
    original.geometry.length_m = .05;
    original.fields.rf.voltage_V = config::ValueOrWaveform(180.);
    original.fields.rf.frequency_Hz = config::ValueOrWaveform(2e6);
    auto enlarged = original;
    enlarged.geometry.radius_m = .006;
    enlarged.fields.rf.reference_radius_m = .004;
    config::AnalyticalFieldModel before(original), after(enlarged);
    for (double time : {0., 1e-9, 125e-9, 250e-9, 1e-6})
        for (double x : {0., .001, .0039}) {
            auto a = before.E({x, .0005, .02}, time), b = after.E({x, .0005, .02}, time);
            CHECK(a.x == b.x);
            CHECK(a.y == b.y);
            CHECK(a.z == b.z);
        }
    enlarged.fields.rf.reference_radius_m = 0;
    CHECK_FALSE(enlarged.fields.rf.validate().valid);
}

namespace {
// Mutation controls operate only on a fresh synthetic artifact, never retained evidence.
void replace_snapshot(const std::string& path, const std::string& text, bool stale = false) {
    H5::H5File f(path, H5F_ACC_RDWR);
    auto old = f.openDataSet("fieldsolver_provenance/resolved_config");
    std::string hash;
    auto attr = old.openAttribute("sha256");
    attr.read(attr.getStrType(), hash);
    old.close();
    H5Ldelete(f.getId(), "fieldsolver_provenance/resolved_config", H5P_DEFAULT);
    hsize_t n = text.size();
    auto d = f.createDataSet("fieldsolver_provenance/resolved_config",
                             H5::PredType::NATIVE_UINT8, H5::DataSpace(1, &n));
    if (n) d.write(text.data(), H5::PredType::NATIVE_UINT8);
    H5::StrType str(H5::PredType::C_S1, H5T_VARIABLE);
    auto a = d.createAttribute("sha256", str, H5::DataSpace(H5S_SCALAR));
    a.write(str, stale ? hash : utils::sha256_bytes(text));
}
std::string snapshot(const std::string& path) {
    H5::H5File f(path, H5F_ACC_RDONLY);
    auto d = f.openDataSet("fieldsolver_provenance/resolved_config");
    hsize_t n;
    d.getSpace().getSimpleExtentDims(&n);
    std::string text(n, '\0');
    d.read(text.data(), H5::PredType::NATIVE_UINT8);
    return text;
}
void change_config(const std::string& path, const std::function<void(Json::Value&)>& change,
                   bool stale = false) {
    Json::Value config;
    std::istringstream in(snapshot(path));
    in >> config;
    change(config);
    replace_snapshot(path, Json::writeString(Json::StreamWriterBuilder{}, config), stale);
}
}
TEST_CASE("Ring provenance rejects stale radius snapshots before geometry use", "[rings][provenance]") {
    auto path = artifact();
    RingRZFieldProvider original(path);
    const Vec3 p{.0042, 0, .011};
    CHECK(original.conductor_geometry()->classify(p).kind == PhysicalPointKind::Vacuum);
    CHECK_NOTHROW(original.get_E(p));
    change_config(path, [](Json::Value& c) {
        for (auto& e : c["fieldsolver"]["geometry"]["embedded_electrodes"])
            e["r_min_m"] = .004; // Existing grid node: formerly accepted geometry mutation.
    }, true);
    CHECK_THROWS_WITH(RingRZFieldProvider(path), "RZ provenance SHA256 mismatch");
    std::filesystem::remove(path);
}
TEST_CASE("Ring provenance missing and malformed metadata fail closed", "[rings][provenance]") {
    auto path = artifact();
    SECTION("missing group") {
        H5::H5File f(path, H5F_ACC_RDWR);
        H5Ldelete(f.getId(), "fieldsolver_provenance", H5P_DEFAULT);
    }
    SECTION("unsupported provenance version") {
        H5::H5File f(path, H5F_ACC_RDWR);
        auto a = f.openGroup("fieldsolver_provenance").openAttribute("format_version");
        a.write(a.getStrType(), std::string("2.0.0"));
    }
    SECTION("wrong physical model") {
        H5::H5File f(path, H5F_ACC_RDWR);
        auto a = f.openGroup("fieldsolver_provenance").openAttribute("physical_model");
        a.write(a.getStrType(), std::string("dielectric"));
    }
    SECTION("missing snapshot") {
        H5::H5File f(path, H5F_ACC_RDWR);
        H5Ldelete(f.getId(), "fieldsolver_provenance/resolved_config", H5P_DEFAULT);
    }
    SECTION("wrong byte type") {
        const auto text = snapshot(path);
        H5::H5File f(path, H5F_ACC_RDWR);
        H5Ldelete(f.getId(), "fieldsolver_provenance/resolved_config", H5P_DEFAULT);
        hsize_t n = text.size();
        f.createDataSet("fieldsolver_provenance/resolved_config", H5::PredType::NATIVE_DOUBLE,
                        H5::DataSpace(1, &n));
    }
    SECTION("wrong snapshot rank") {
        H5::H5File f(path, H5F_ACC_RDWR);
        H5Ldelete(f.getId(), "fieldsolver_provenance/resolved_config", H5P_DEFAULT);
        hsize_t dims[2] = {1,1};
        f.createDataSet("fieldsolver_provenance/resolved_config", H5::PredType::NATIVE_UINT8,
                        H5::DataSpace(2, dims));
    }
    SECTION("missing checksum") {
        H5::H5File f(path, H5F_ACC_RDWR);
        auto d = f.openDataSet("fieldsolver_provenance/resolved_config");
        H5Adelete(d.getId(), "sha256");
    }
    SECTION("malformed digest") {
        H5::H5File f(path, H5F_ACC_RDWR);
        auto a = f.openDataSet("fieldsolver_provenance/resolved_config").openAttribute("sha256");
        a.write(a.getStrType(), std::string("not-a-sha256"));
    }
    SECTION("numeric digest") {
        H5::H5File f(path, H5F_ACC_RDWR);
        auto d = f.openDataSet("fieldsolver_provenance/resolved_config");
        H5Adelete(d.getId(), "sha256");
        auto a = d.createAttribute("sha256", H5::PredType::NATIVE_INT, H5::DataSpace(H5S_SCALAR));
        int n = 1; a.write(H5::PredType::NATIVE_INT, &n);
    }
    SECTION("array digest") {
        H5::H5File f(path, H5F_ACC_RDWR);
        auto d = f.openDataSet("fieldsolver_provenance/resolved_config");
        H5Adelete(d.getId(), "sha256");
        hsize_t n = 1;
        d.createAttribute("sha256", H5::PredType::NATIVE_INT, H5::DataSpace(1, &n));
    }
    SECTION("empty bytes") { replace_snapshot(path, ""); }
    SECTION("malformed JSON with valid digest") { replace_snapshot(path, "{broken"); }
    SECTION("trailing JSON") { replace_snapshot(path, snapshot(path) + " {}"); }
    SECTION("duplicate JSON keys") {
        replace_snapshot(path, "{\"fieldsolver\":{},\"fieldsolver\":{}}");
    }
    CHECK_THROWS(RingRZFieldProvider(path));
    std::filesystem::remove(path);
}
TEST_CASE("Ring provenance rejects unsupported or inconsistent geometry", "[rings][provenance]") {
    auto path = artifact();
    SECTION("wrong backend") { change_config(path, [](auto& c){c["fieldsolver"]["backend"]="fem_tet";}); }
    SECTION("wrong source") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"]["source"]="external";}); }
    SECTION("wrong type") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"]["type"]="imported_mesh";}); }
    SECTION("missing domain") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"].removeMember("domain");}); }
    SECTION("axis mismatch") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"]["domain"]["r_max_m"] = .007;}); }
    SECTION("missing rings") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"].removeMember("embedded_electrodes");}); }
    SECTION("not an array") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"]["embedded_electrodes"] = Json::objectValue;}); }
    SECTION("empty rings") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"]["embedded_electrodes"] = Json::arrayValue;}); }
    SECTION("wrong primitive") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"]["embedded_electrodes"][0]["type"] = "sphere";}); }
    SECTION("duplicate ID") { change_config(path, [](auto& c){auto& a=c["fieldsolver"]["geometry"]["embedded_electrodes"]; a[1]["id"]=a[0]["id"];}); }
    SECTION("numeric ID") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"]["embedded_electrodes"][0]["id"] = 3;}); }
    SECTION("non-numeric extent") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"]["embedded_electrodes"][0]["r_min_m"] = "0.0044";}); }
    SECTION("overlap") { change_config(path, [](auto& c){c["fieldsolver"]["geometry"]["embedded_electrodes"][1]["z_min_m"] = .01;}); }
    CHECK_THROWS(RingRZFieldProvider(path));
    std::filesystem::remove(path);
}
TEST_CASE("Ring phases permit potential changes but require identical physical geometry", "[rings][provenance]") {
    auto path = artifact();
    auto a = std::make_shared<RingRZFieldProvider>(path);
    // Reformatting bytes with a matching digest preserves the geometry identity.
    Json::Value c; std::istringstream in(snapshot(path)); in >> c;
    Json::StreamWriterBuilder compact; compact["indentation"] = "";
    replace_snapshot(path, Json::writeString(compact, c));
    auto b = std::make_shared<RingRZFieldProvider>(path);
    config::DomainConfig domain;
    FieldArrayTermRuntime t;
    t.native_provider = a;
    t.field_evaluation_method = config::FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::RingRZ;
    auto u = t; u.native_provider = b;
    CHECK_NOTHROW(CompositeFieldProvider({t,u}, &domain));
    for (Vec3 p : {Vec3{0,0,.015}, Vec3{.0042,0,.011}, Vec3{.005,0,.015}}) {
        CHECK(a->get_phi(p) == b->get_phi(p));
        CHECK(a->get_E(p).x == b->get_E(p).x);
        CHECK(a->get_E(p).z == b->get_E(p).z);
        CHECK(a->conductor_geometry()->classify(p).kind == b->conductor_geometry()->classify(p).kind);
    }
    {
        H5::H5File f(path, H5F_ACC_RDWR);
        auto d = f.openDataSet("solver_phi");
        hsize_t dims[2]; d.getSpace().getSimpleExtentDims(dims);
        std::vector<double> values(dims[0] * dims[1]);
        d.read(values.data(), H5::PredType::NATIVE_DOUBLE);
        for (auto& value : values) value += 1.;
        d.write(values.data(), H5::PredType::NATIVE_DOUBLE);
    }
    u.native_provider = std::make_shared<RingRZFieldProvider>(path);
    CHECK_NOTHROW(CompositeFieldProvider({t,u}, &domain));
    CHECK(a->conductor_geometry()->identity() == u.native_provider->conductor_geometry()->identity());
    change_config(path, [](auto& config) {
        for (auto& e : config["fieldsolver"]["geometry"]["embedded_electrodes"])
            e["r_min_m"] = .004;
    }); // Internally valid checksum, but a different physical identity.
    u.native_provider = std::make_shared<RingRZFieldProvider>(path);
    CHECK_THROWS(CompositeFieldProvider({t,u}, &domain));
    std::filesystem::remove(path);
}
