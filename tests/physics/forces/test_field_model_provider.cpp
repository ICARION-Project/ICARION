// SPDX-License-Identifier: GPL-3.0-only
// SPDX-FileCopyrightText: 2026 Christoph Schaefer

#include <catch2/catch_test_macros.hpp>
#include "core/config/types/FieldProviderModel.h"
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "core/physics/forces/ElectricFieldForce.h"
#include "core/types/IonEnsemble.h"
#include "core/config/types/DomainConfig.h"
#include "core/config/types/InstrumentTypes.h"
#include "core/utils/mathUtils.h"
#include "fieldsolver/utils/IFieldProvider.h"
#include "fieldsolver/utils/CompositeFieldProvider.h"
#include "fieldsolver/utils/GridFieldProvider.h"
#include "core/io/FieldSampleAbsorption.h"

#include <limits>
#include <vector>

using ICARION::config::FieldProviderModel;
using ICARION::config::DomainConfig;
using ICARION::config::Instrument;
using ICARION::physics::ElectricFieldForce;
using ICARION::physics::ForceContext;
using ICARION::core::Vec3;
using ICARION::core::IonState;
using Catch::Approx;

namespace {

using OutsideGridPolicy = ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy;

class ConstantFieldProvider : public ::IFieldProvider {
public:
    explicit ConstantFieldProvider(const Vec3& E) : E_(E) {}
    Vec3 get_E(const Vec3& /*pos*/) const override { return E_; }
private:
    Vec3 E_;
};

DomainConfig make_dummy_domain() {
    DomainConfig dom;
    dom.instrument = Instrument::IMS;
    dom.rotation_global_to_local = Mat3::identity();
    dom.rotation_local_to_global = Mat3::identity();
    dom.geometry.length_m = 1.0;
    dom.geometry.radius_m = 0.05;
    dom.fields.dc.axial_V = ICARION::config::ValueOrWaveform(100.0);
    dom.finalize();
    return dom;
}

FieldArray make_unit_field(bool include_phi = true) {
    FieldArray field;
    field.nx = 2;
    field.ny = 2;
    field.nz = 2;
    field.xs = {0.0, 1.0};
    field.ys = {0.0, 1.0};
    field.zs = {0.0, 1.0};
    field.Ex.assign(8, 1.0);
    field.Ey.assign(8, 2.0);
    field.Ez.assign(8, 3.0);
    if (include_phi) {
        field.phi.assign(8, 4.0);
    }
    return field;
}

CompositeFieldProvider::FieldTerm make_constant_term(
    const FieldArray& field,
    double scale,
    OutsideGridPolicy outside_grid_policy = OutsideGridPolicy::Error) {
    CompositeFieldProvider::FieldTerm term{
        &field,
        ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind::Constant,
        scale,
        0.0,
        0.0,
    };
    term.outside_grid_policy = outside_grid_policy;
    return term;
}

} // namespace

TEST_CASE("FieldProviderModel feeds ElectricFieldForce", "[field][provider]") {
    // Constant provider field
    Vec3 E_const{1.0, -2.0, 3.5};
    auto provider = std::make_shared<ConstantFieldProvider>(E_const);
    FieldProviderModel model(provider);

    DomainConfig dom = make_dummy_domain();
    ElectricFieldForce force(dom);  // constructed with domain (analytic fallback)

    IonState ion;
    ion.pos = Vec3{0.0, 0.0, 0.0};
    ion.vel = Vec3{0.0, 0.0, 0.0};
    ion.mass_kg = 1.0;
    ion.ion_charge_C = 1.0;
    ion.reduced_mobility_cm2_Vs = 1.0;
    ion.CCS_m2 = 1.0;

    ForceContext ctx{};
    ctx.field_model = &model;   // prefer model path
    ctx.domain = &dom;

    ICARION::core::IonEnsemble ens = ICARION::core::IonEnsemble::from_legacy({ion});
    ctx.ion_ensemble = &ens;
    ctx.ion_index = 0;
    Vec3 F = force.compute(ens, 0, 0.0, ctx);
    // Force = q * E, q=1
    REQUIRE(F.x == Approx(E_const.x));
    REQUIRE(F.y == Approx(E_const.y));
    REQUIRE(F.z == Approx(E_const.z));
}

TEST_CASE("Single field terms bypass scaling only for unity constants", "[field][provider]") {
    FieldArray field;
    CompositeFieldProvider::FieldTerm term{
        &field,
        ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind::Constant,
        1.0,
        0.0,
        0.0,
    };

    CHECK(can_use_unscaled_grid_provider(term));
    term.constant_scale = 2.0;
    CHECK_FALSE(can_use_unscaled_grid_provider(term));
    term.constant_scale = 1.0;
    term.kind = ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind::DC_Axial;
    CHECK_FALSE(can_use_unscaled_grid_provider(term));
    term.kind = ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind::RF;
    CHECK_FALSE(can_use_unscaled_grid_provider(term));
}

TEST_CASE("CompositeFieldProvider scales a single constant field term", "[field][provider]") {
    FieldArray field = make_unit_field(false);
    field.Ex.assign(8, 2.0);
    field.Ey.assign(8, -1.0);
    field.Ez.assign(8, 0.5);

    auto domain = make_dummy_domain();
    auto term = make_constant_term(field, 3.0);
    CompositeFieldProvider provider({term}, &domain);

    const auto electric_field = provider.get_E(Vec3{0.5, 0.5, 0.5}, 0.0);
    CHECK(electric_field.x == Approx(6.0));
    CHECK(electric_field.y == Approx(-3.0));
    CHECK(electric_field.z == Approx(1.5));
}

TEST_CASE("GridFieldProvider honors outside-grid policy for single unity terms", "[field][provider]") {
    FieldArray field = make_unit_field();
    GridFieldProvider error_provider(&field, OutsideGridPolicy::Error);
    GridFieldProvider zero_provider(&field, OutsideGridPolicy::Zero);

    CHECK(error_provider.get_E(Vec3{0.5, 0.5, 0.5}).x == Approx(1.0));
    CHECK_THROWS_WITH(error_provider.get_E(Vec3{2.0, 0.5, 0.5}),
                      Catch::Matchers::ContainsSubstring("field-array sample failed"));

    const auto outside_zero = zero_provider.get_E(Vec3{2.0, 0.5, 0.5});
    CHECK(outside_zero.x == Approx(0.0));
    CHECK(outside_zero.y == Approx(0.0));
    CHECK(outside_zero.z == Approx(0.0));
}

TEST_CASE("Absorb identifies only supported numerical field boundaries", "[field][provider]") {
    FieldArray field = make_unit_field();
    auto domain = make_dummy_domain();
    GridFieldProvider grid(&field, OutsideGridPolicy::Absorb);
    CompositeFieldProvider composite({make_constant_term(field, 1.0, OutsideGridPolicy::Absorb)}, &domain);
    const Vec3 outside{2.0, 0.5, 0.5};
    try {
        grid.get_E(outside);
        FAIL("Expected numerical boundary event");
    } catch (const ICARION::FieldSampleAbsorption& event) {
        CHECK(event.status() == FieldSampleStatus::OutsideGrid);
        CHECK(event.ion_position().x == outside.x);
    }
    CHECK_THROWS_AS(composite.get_E(outside, 0.0), ICARION::FieldSampleAbsorption);

    field.valid_mask.assign(8, 1);
    field.valid_mask[0] = 0;
    GridFieldProvider masked_grid(&field, OutsideGridPolicy::Absorb);
    CompositeFieldProvider masked_composite(
        {make_constant_term(field, 1.0, OutsideGridPolicy::Absorb)}, &domain);
    try {
        masked_grid.get_E(Vec3{0.0, 0.0, 0.0});
        FAIL("Expected masked boundary event");
    } catch (const ICARION::FieldSampleAbsorption& event) {
        CHECK(event.status() == FieldSampleStatus::InvalidMask);
    }
    CHECK_THROWS_AS(masked_composite.get_E(Vec3{0.0, 0.0, 0.0}, 0.0),
                    ICARION::FieldSampleAbsorption);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const auto& sample : {0, 1}) {
        try {
            if (sample == 0) grid.get_E(Vec3{nan, 0.5, 0.5});
            else composite.get_E(Vec3{nan, 0.5, 0.5}, 0.0);
            FAIL("Invalid particle coordinate did not fail");
        } catch (const ICARION::FieldSampleAbsorption&) {
            FAIL("Invalid particle coordinate was absorbed");
        } catch (const std::runtime_error&) {
            SUCCEED();
        }
    }
    CHECK_FALSE(ICARION::is_absorbable_field_status(FieldSampleStatus::NonFiniteData));
    CHECK_FALSE(ICARION::is_absorbable_field_status(FieldSampleStatus::InvalidPosition));
    FieldArray non_finite = make_unit_field();
    non_finite.Ex[0] = nan;
    CHECK_THROWS(GridFieldProvider(&non_finite, OutsideGridPolicy::Absorb));
    CHECK_THROWS(CompositeFieldProvider(
        {make_constant_term(non_finite, 1.0, OutsideGridPolicy::Absorb)}, &domain));
}

TEST_CASE("CompositeFieldProvider applies outside-grid zero only to outside samples", "[field][provider]") {
    FieldArray field = make_unit_field();
    auto domain = make_dummy_domain();

    CompositeFieldProvider zero_provider({make_constant_term(field, 2.0, OutsideGridPolicy::Zero)}, &domain);
    const auto outside_zero = zero_provider.get_E(Vec3{2.0, 0.5, 0.5}, 0.0);
    CHECK(outside_zero.x == Approx(0.0));
    CHECK(outside_zero.y == Approx(0.0));
    CHECK(outside_zero.z == Approx(0.0));

    CompositeFieldProvider error_provider({make_constant_term(field, 2.0, OutsideGridPolicy::Error)}, &domain);
    CHECK_THROWS_WITH(error_provider.get_E(Vec3{2.0, 0.5, 0.5}, 0.0),
                      Catch::Matchers::ContainsSubstring("OutsideGrid"));
}

TEST_CASE("Non-finite sample positions are invalid under both outside-grid policies", "[field][provider]") {
    FieldArray field = make_unit_field();
    auto domain = make_dummy_domain();
    GridFieldProvider grid_zero(&field, OutsideGridPolicy::Zero);
    CompositeFieldProvider composite_zero({make_constant_term(field, 1.0, OutsideGridPolicy::Zero)}, &domain);

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<Vec3> bad_positions = {
        Vec3{nan, 0.5, 0.5},
        Vec3{0.5, nan, 0.5},
        Vec3{0.5, 0.5, nan},
        Vec3{inf, 0.5, 0.5},
        Vec3{0.5, inf, 0.5},
        Vec3{0.5, 0.5, inf},
        Vec3{-inf, 0.5, 0.5},
        Vec3{0.5, -inf, 0.5},
        Vec3{0.5, 0.5, -inf},
    };

    for (const auto& pos : bad_positions) {
        CHECK(interpolate_field_checked(field, pos).status == FieldSampleStatus::InvalidPosition);
        CHECK_THROWS_WITH(grid_zero.get_E(pos), Catch::Matchers::ContainsSubstring("sample failed"));
        CHECK_THROWS_WITH(composite_zero.get_E(pos, 0.0), Catch::Matchers::ContainsSubstring("InvalidPosition"));
    }
}

TEST_CASE("Invalid FieldArray samples are never hidden by zero outside-grid policy", "[field][provider]") {
    auto domain = make_dummy_domain();
    for (const auto policy : {OutsideGridPolicy::Error, OutsideGridPolicy::Zero}) {
        FieldArray masked = make_unit_field();
        masked.valid_mask.assign(masked.nx * masked.ny * masked.nz, 1);
        masked.valid_mask[0] = 0;
        GridFieldProvider masked_grid(&masked, policy);
        CompositeFieldProvider masked_composite({make_constant_term(masked, 1.0, policy)}, &domain);
        CHECK_THROWS(masked_grid.get_E(Vec3{0.0, 0.0, 0.0}));
        CHECK_THROWS(masked_composite.get_E(Vec3{0.0, 0.0, 0.0}, 0.0));

        FieldArray non_finite = make_unit_field();
        non_finite.Ex[0] = std::numeric_limits<double>::quiet_NaN();
        CHECK_THROWS(GridFieldProvider(&non_finite, policy));
        CHECK_THROWS(CompositeFieldProvider({make_constant_term(non_finite, 1.0, policy)}, &domain));

        FieldArray invalid = make_unit_field();
        invalid.xs = {0.0, 0.0};
        CHECK_THROWS(GridFieldProvider(&invalid, policy));
        CHECK_THROWS(CompositeFieldProvider({make_constant_term(invalid, 1.0, policy)}, &domain));
    }
}

TEST_CASE("FieldArray potential interpolation follows scaling and outside-grid policy", "[field][provider]") {
    FieldArray field = make_unit_field(true);
    auto domain = make_dummy_domain();

    GridFieldProvider grid(&field, OutsideGridPolicy::Error);
    CHECK(grid.get_phi(Vec3{0.5, 0.5, 0.5}) == Approx(4.0));

    CompositeFieldProvider composite({make_constant_term(field, 2.5, OutsideGridPolicy::Error)}, &domain);
    CHECK(composite.get_phi(Vec3{0.5, 0.5, 0.5}, 0.0) == Approx(10.0));

    CompositeFieldProvider zero_composite({make_constant_term(field, 2.5, OutsideGridPolicy::Zero)}, &domain);
    CHECK(zero_composite.get_phi(Vec3{2.0, 0.5, 0.5}, 0.0) == Approx(0.0));

    FieldArray no_phi = make_unit_field(false);
    GridFieldProvider no_phi_grid(&no_phi, OutsideGridPolicy::Error);
    CompositeFieldProvider no_phi_composite({make_constant_term(no_phi, 1.0, OutsideGridPolicy::Error)}, &domain);
    CHECK_THROWS_WITH(no_phi_grid.get_phi(Vec3{0.5, 0.5, 0.5}),
                      Catch::Matchers::ContainsSubstring("no potential"));
    CHECK_THROWS_WITH(no_phi_composite.get_phi(Vec3{0.5, 0.5, 0.5}, 0.0),
                      Catch::Matchers::ContainsSubstring("no potential"));
}

TEST_CASE("CompositeFieldProvider refuses partial potential with analytical overlay", "[field][provider]") {
    FieldArray field = make_unit_field(true);
    auto domain = make_dummy_domain();
    auto overlay = domain;
    overlay.fields.dc.axial_V = ICARION::config::ValueOrWaveform(1.0);

    CompositeFieldProvider provider({make_constant_term(field, 1.0, OutsideGridPolicy::Error)}, &domain, overlay);

    CHECK_NOTHROW(provider.get_E(Vec3{0.5, 0.5, 0.5}, 0.0));
    CHECK_THROWS_WITH(provider.get_phi(Vec3{0.5, 0.5, 0.5}, 0.0),
                      Catch::Matchers::ContainsSubstring("analytical overlay"));
}

TEST_CASE("CompositeFieldProvider scales and shifts TWIMS field terms", "[field][provider]") {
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

    auto domain = make_dummy_domain();
    CompositeFieldProvider::FieldTerm term{
        &field,
        ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind::TWIMS,
        1.0,
        0.0,
        0.0,
    };
    term.twims_amplitude_V = 2.0;
    term.twims_offset_V = 3.0;
    term.twims_frequency_Hz = 0.0;
    term.twims_wavelength_m = 1.0;
    term.twims_electrode_position_m = 1.0;
    term.twims_phase_rad = 2.5 * M_PI;

    CompositeFieldProvider provider({term}, &domain);

    // The global z=1.5 point is outside the unit map unless TWIMS shifts it
    // into the local electrode coordinate system. At t=0 the sinusoidal scale is 5 V.
    const auto electric_field = provider.get_E(Vec3{0.5, 0.5, 1.5}, 0.0);
    CHECK(electric_field.x == Approx(5.0));
    CHECK(electric_field.y == Approx(0.0));
    CHECK(electric_field.z == Approx(0.0));
}

TEST_CASE("CompositeFieldProvider can add analytical RF overlay", "[field][provider]") {
    FieldArray field;
    field.nx = 2;
    field.ny = 2;
    field.nz = 2;
    field.xs = {0.0, 1.0};
    field.ys = {0.0, 1.0};
    field.zs = {0.0, 1.0};
    field.Ex.assign(8, 1.0);
    field.Ey.assign(8, 2.0);
    field.Ez.assign(8, 3.0);

    auto domain = make_dummy_domain();
    domain.fields.dc.axial_V = ICARION::config::ValueOrWaveform(0.0);
    domain.fields.rf.voltage_V = ICARION::config::ValueOrWaveform(100.0);
    domain.fields.rf.frequency_Hz = ICARION::config::ValueOrWaveform(1.0);

    CompositeFieldProvider::FieldTerm term{
        &field,
        ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind::Constant,
        1.0,
        0.0,
        0.0,
    };

    CompositeFieldProvider provider({term}, &domain, domain);

    const auto electric_field = provider.get_E(Vec3{0.01, 0.02, 0.5}, 0.0);
    CHECK(electric_field.x == Approx(1.0 - 800.0));
    CHECK(electric_field.y == Approx(2.0 + 1600.0));
    CHECK(electric_field.z == Approx(3.0));
}

TEST_CASE("FieldArrayTermScaling computes TWIMS scale and sample position", "[field][provider]") {
    auto domain = make_dummy_domain();
    FieldArrayTermRuntime term;
    term.kind = ICARION::config::FieldsConfig::FieldArrayTerm::ScaleKind::TWIMS;
    term.twims_amplitude_V = 4.0;
    term.twims_offset_V = 1.0;
    term.twims_frequency_Hz = 0.0;
    term.twims_wavelength_m = 1.0;
    term.twims_electrode_position_m = 0.25;
    term.twims_phase_rad = 0.5 * M_PI;

    CHECK(compute_field_array_scale(term, domain, 0.0) == Approx(1.0));

    term.twims_phase_rad = M_PI;
    term.twims_waveform =
        ICARION::config::FieldsConfig::FieldArrayTerm::TwimsWaveformKind::AsymmetricSquare;
    term.twims_duty_cycle = 0.5;
    CHECK(compute_field_array_scale(term, domain, 0.0) == Approx(5.0));

    const auto sample_pos = sample_position_for_field_array_term(term, Vec3{0.1, 0.2, 0.7});
    CHECK(sample_pos.x == Approx(0.1));
    CHECK(sample_pos.y == Approx(0.2));
    CHECK(sample_pos.z == Approx(0.45));
}
