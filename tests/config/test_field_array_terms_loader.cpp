// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file test_field_array_terms_loader.cpp
 * @brief Unit tests for field_array_terms JSON loading
 * 
 * Tests DomainConfigLoader's ability to parse field_array_terms from JSON.
 */

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "core/config/loader/DomainConfigLoader.h"
#include <json/json.h>

using Catch::Approx;
using namespace ICARION::config;

// Helper to create minimal domain config with field_array_terms
Json::Value create_domain_with_field_terms(const Json::Value& field_array_terms) {
    Json::Value json;
    json["name"] = "test_domain";
    json["instrument"] = "IMS";
    
    // Minimal geometry
    Json::Value geometry;
    geometry["origin_m"] = Json::arrayValue;
    geometry["origin_m"].append(0.0);
    geometry["origin_m"].append(0.0);
    geometry["origin_m"].append(0.0);
    geometry["length_m"] = 0.1;
    geometry["radius_m"] = 0.05;
    json["geometry"] = geometry;
    
    // Minimal environment
    Json::Value env;
    env["temperature_K"] = 300.0;
    env["pressure_Pa"] = 101325.0;
    json["env"] = env;
    
    // Fields with field_array_terms
    Json::Value fields;
    fields["field_array_terms"] = field_array_terms;
    json["fields"] = fields;
    
    return json;
}

using namespace ICARION::config;

TEST_CASE("FieldArrayTerms: Load single constant term", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    
    Json::Value term;
    term["file"] = "test_field.h5";
    term["scale_type"] = "Constant";
    term["constant_V"] = 100.0;
    terms.append(term);
    
    Json::Value domain_json = create_domain_with_field_terms(terms);
    DomainConfig domain = DomainConfigLoader::load(domain_json);
    
    REQUIRE(domain.fields.field_array_terms.size() == 1);
    REQUIRE(domain.fields.field_array_terms[0].file == "test_field.h5");
    REQUIRE(domain.fields.field_array_terms[0].kind == FieldsConfig::FieldArrayTerm::ScaleKind::Constant);
    REQUIRE(domain.fields.field_array_terms[0].constant == 100.0);
}

TEST_CASE("FieldArrayTerms: Load DC_Axial term", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    
    Json::Value term;
    term["file"] = "bem_field.h5";
    term["scale_type"] = "DC_Axial";
    terms.append(term);
    
    Json::Value domain_json = create_domain_with_field_terms(terms);
    DomainConfig domain = DomainConfigLoader::load(domain_json);
    
    REQUIRE(domain.fields.field_array_terms.size() == 1);
    REQUIRE(domain.fields.field_array_terms[0].file == "bem_field.h5");
    REQUIRE(domain.fields.field_array_terms[0].kind == FieldsConfig::FieldArrayTerm::ScaleKind::DC_Axial);
}

TEST_CASE("FieldArrayTerms: Load RF term with phase", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    
    Json::Value term;
    term["file"] = "rf_field.h5";
    term["scale_type"] = "RF";
    term["phase_rad"] = 1.57;  // π/2
    term["frequency_Hz"] = 1e6;  // 1 MHz
    terms.append(term);
    
    Json::Value domain_json = create_domain_with_field_terms(terms);
    DomainConfig domain = DomainConfigLoader::load(domain_json);
    
    REQUIRE(domain.fields.field_array_terms.size() == 1);
    REQUIRE(domain.fields.field_array_terms[0].file == "rf_field.h5");
    REQUIRE(domain.fields.field_array_terms[0].kind == FieldsConfig::FieldArrayTerm::ScaleKind::RF);
    REQUIRE(domain.fields.field_array_terms[0].phase_rad == Approx(1.57));
    REQUIRE(domain.fields.field_array_terms[0].frequency_Hz == Approx(1e6));
}

TEST_CASE("FieldArrayTerms: Load multiple terms", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    
    // Term 1: DC Axial
    Json::Value term1;
    term1["file"] = "dc_axial.h5";
    term1["scale_type"] = "DC_Axial";
    terms.append(term1);
    
    // Term 2: DC Quad
    Json::Value term2;
    term2["file"] = "dc_quad.h5";
    term2["scale_type"] = "DC_Quad";
    terms.append(term2);
    
    // Term 3: RF
    Json::Value term3;
    term3["file"] = "rf_trap.h5";
    term3["scale_type"] = "RF";
    term3["phase_rad"] = 0.0;
    terms.append(term3);
    
    Json::Value domain_json = create_domain_with_field_terms(terms);
    DomainConfig domain = DomainConfigLoader::load(domain_json);
    
    REQUIRE(domain.fields.field_array_terms.size() == 3);
    
    REQUIRE(domain.fields.field_array_terms[0].kind == FieldsConfig::FieldArrayTerm::ScaleKind::DC_Axial);
    REQUIRE(domain.fields.field_array_terms[1].kind == FieldsConfig::FieldArrayTerm::ScaleKind::DC_Quad);
    REQUIRE(domain.fields.field_array_terms[2].kind == FieldsConfig::FieldArrayTerm::ScaleKind::RF);
}

TEST_CASE("FieldArrayTerms: Default values", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    
    Json::Value term;
    term["file"] = "field.h5";
    // No scale_type → defaults to Constant
    // No constant_V → defaults to 1.0
    // No phase_rad → defaults to 0.0
    // No frequency_Hz → defaults to 0.0
    terms.append(term);
    
    Json::Value domain_json = create_domain_with_field_terms(terms);
    DomainConfig domain = DomainConfigLoader::load(domain_json);
    
    REQUIRE(domain.fields.field_array_terms.size() == 1);
    REQUIRE(domain.fields.field_array_terms[0].kind == FieldsConfig::FieldArrayTerm::ScaleKind::Constant);
    REQUIRE(domain.fields.field_array_terms[0].constant == Approx(1.0));
    REQUIRE(domain.fields.field_array_terms[0].phase_rad == Approx(0.0));
    REQUIRE(domain.fields.field_array_terms[0].frequency_Hz == Approx(0.0));
    REQUIRE(domain.fields.field_array_terms[0].outside_grid_policy
            == FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error);
    REQUIRE(domain.fields.field_array_terms[0].field_evaluation_method
            == FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::StoredField);
}

TEST_CASE("FieldArrayTerms: Load potential-derived evaluation provenance", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    Json::Value term;
    term["file"] = "potential.h5";
    term["field_evaluation_method"] = "trilinear_phi_gradient";
    term["potential_interpolation"] = "trilinear";
    term["field_derived_from_potential"] = true;
    terms.append(term);

    const auto domain = DomainConfigLoader::load(create_domain_with_field_terms(terms));
    REQUIRE(domain.fields.field_array_terms[0].field_evaluation_method
            == FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::TrilinearPhiGradient);
}

TEST_CASE("FieldArrayTerms: Reject inconsistent potential-derived provenance", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    Json::Value term;
    term["file"] = "potential.h5";
    term["field_evaluation_method"] = "trilinear_phi_gradient";
    term["field_derived_from_potential"] = false;
    terms.append(term);
    REQUIRE_THROWS_AS(DomainConfigLoader::load(create_domain_with_field_terms(terms)), std::runtime_error);
}

TEST_CASE("FieldArrayTerms: Load outside grid zero policy", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    Json::Value term;
    term["file"] = "field.h5";
    term["outside_grid_policy"] = "zero";
    terms.append(term);

    Json::Value domain_json = create_domain_with_field_terms(terms);
    DomainConfig domain = DomainConfigLoader::load(domain_json);

    REQUIRE(domain.fields.field_array_terms.size() == 1);
    CHECK(domain.fields.field_array_terms[0].outside_grid_policy
          == FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Zero);
}

TEST_CASE("FieldArrayTerms: Load explicit absorb policy", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    Json::Value term;
    term["file"] = "field.h5";
    term["outside_grid_policy"] = "absorb";
    terms.append(term);
    const auto domain = DomainConfigLoader::load(create_domain_with_field_terms(terms));
    REQUIRE(domain.fields.field_array_terms[0].outside_grid_policy
            == FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Absorb);
}

TEST_CASE("FieldArrayTerms: All scale types", "[config][field_array]") {
    std::vector<std::string> scale_types = {
        "Constant", "DC_Axial", "DC_Quad", "DC_Radial", "RF", "TWIMS"
    };
    
    std::vector<FieldsConfig::FieldArrayTerm::ScaleKind> expected_kinds = {
        FieldsConfig::FieldArrayTerm::ScaleKind::Constant,
        FieldsConfig::FieldArrayTerm::ScaleKind::DC_Axial,
        FieldsConfig::FieldArrayTerm::ScaleKind::DC_Quad,
        FieldsConfig::FieldArrayTerm::ScaleKind::DC_Radial,
        FieldsConfig::FieldArrayTerm::ScaleKind::RF,
        FieldsConfig::FieldArrayTerm::ScaleKind::TWIMS
    };
    
    for (size_t i = 0; i < scale_types.size(); ++i) {
        Json::Value terms = Json::arrayValue;
        
        Json::Value term;
        term["file"] = "test.h5";
        term["scale_type"] = scale_types[i];
        if (scale_types[i] == "TWIMS") {
            term["twims_wavelength_m"] = 0.01;
        }
        terms.append(term);
        
        Json::Value domain_json = create_domain_with_field_terms(terms);
        DomainConfig domain = DomainConfigLoader::load(domain_json);
        
        REQUIRE(domain.fields.field_array_terms[0].kind == expected_kinds[i]);
    }
}

TEST_CASE("FieldArrayTerms: Load TWIMS parameters", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;

    Json::Value term;
    term["file"] = "twims_unit.h5";
    term["scale_type"] = "TWIMS";
    term["twims_amplitude_V"] = 25.0;
    term["twims_offset_V"] = 5.0;
    term["twims_frequency_Hz"] = 30000.0;
    term["twims_wavelength_m"] = 0.01;
    term["twims_electrode_position_m"] = 0.003;
    term["twims_phase_rad"] = 0.5;
    term["twims_waveform"] = "asymmetric_square";
    term["twims_duty_cycle"] = 0.25;
    terms.append(term);

    Json::Value domain_json = create_domain_with_field_terms(terms);
    DomainConfig domain = DomainConfigLoader::load(domain_json);

    REQUIRE(domain.fields.field_array_terms.size() == 1);
    const auto& parsed = domain.fields.field_array_terms[0];
    REQUIRE(parsed.kind == FieldsConfig::FieldArrayTerm::ScaleKind::TWIMS);
    CHECK(parsed.twims_amplitude_V == Approx(25.0));
    CHECK(parsed.twims_offset_V == Approx(5.0));
    CHECK(parsed.twims_frequency_Hz == Approx(30000.0));
    CHECK(parsed.twims_wavelength_m == Approx(0.01));
    CHECK(parsed.twims_electrode_position_m == Approx(0.003));
    CHECK(parsed.twims_phase_rad == Approx(0.5));
    CHECK(parsed.twims_waveform == FieldsConfig::FieldArrayTerm::TwimsWaveformKind::AsymmetricSquare);
    CHECK(parsed.twims_duty_cycle == Approx(0.25));
}

TEST_CASE("FieldArrayTerms: Error - missing file", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    
    Json::Value term;
    // No "file" field!
    term["scale_type"] = "Constant";
    terms.append(term);
    
    Json::Value domain_json = create_domain_with_field_terms(terms);
    REQUIRE_THROWS_AS(DomainConfigLoader::load(domain_json), std::runtime_error);
}

TEST_CASE("FieldArrayTerms: Error - unknown scale_type", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;
    
    Json::Value term;
    term["file"] = "test.h5";
    term["scale_type"] = "InvalidType";
    terms.append(term);
    
    Json::Value domain_json = create_domain_with_field_terms(terms);
    REQUIRE_THROWS_AS(DomainConfigLoader::load(domain_json), std::runtime_error);
}

TEST_CASE("FieldArrayTerms: Empty array is valid", "[config][field_array]") {
    Json::Value terms = Json::arrayValue;  // Empty array
    
    Json::Value domain_json = create_domain_with_field_terms(terms);
    DomainConfig domain = DomainConfigLoader::load(domain_json);
    
    REQUIRE(domain.fields.field_array_terms.empty());
}

TEST_CASE("FieldArrayTerms: No field_array_terms key is valid", "[config][field_array]") {
    Json::Value json;
    json["name"] = "test_domain";
    json["instrument"] = "IMS";
    
    Json::Value geometry;
    geometry["origin_m"] = Json::arrayValue;
    geometry["origin_m"].append(0.0);
    geometry["origin_m"].append(0.0);
    geometry["origin_m"].append(0.0);
    geometry["length_m"] = 0.1;
    geometry["radius_m"] = 0.05;
    json["geometry"] = geometry;
    
    Json::Value env;
    env["temperature_K"] = 300.0;
    env["pressure_Pa"] = 101325.0;
    json["env"] = env;
    // No "fields" or "field_array_terms" key at all
    
    DomainConfig domain = DomainConfigLoader::load(json);
    
    REQUIRE(domain.fields.field_array_terms.empty());
}

TEST_CASE("FieldArrayTerms: native FEM selection is explicit and forbids silent fallbacks",
          "[config][native_tet]") {
    Json::Value terms(Json::arrayValue), term;
    term["file"] = "native.h5";
    term["scale_type"] = "Constant";
    term["field_evaluation_method"] = "native_fem";
    term["field_derived_from_potential"] = true;
    terms.append(term);
    auto parsed = DomainConfigLoader::load(create_domain_with_field_terms(terms));
    CHECK(parsed.fields.field_array_terms[0].field_evaluation_method ==
          FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::NativeFem);
    for (const auto* key :
         {"outside_grid_policy", "potential_interpolation", "field_derived_from_potential"}) {
        auto invalid = terms;
        if (std::string(key) == "outside_grid_policy")
            invalid[0][key] = "zero";
        else if (std::string(key) == "potential_interpolation")
            invalid[0][key] = "trilinear";
        else
            invalid[0][key] = false;
        CHECK_THROWS(DomainConfigLoader::load(create_domain_with_field_terms(invalid)));
    }
}

TEST_CASE("Ring RZ terms require explicit safe coverage and preserve RF reference", "[config][rings]") {
    Json::Value terms(Json::arrayValue),term;
    term["file"]="rings.h5";term["scale_type"]="TWIMS";
    term["field_evaluation_method"]="ring_rz";term["field_derived_from_potential"]=true;
    term["twims_amplitude_V"]=10.;term["twims_frequency_Hz"]=30000.;term["twims_wavelength_m"]=.01;
    terms.append(term);
    auto doc=create_domain_with_field_terms(terms);doc["fields"]["RF"]["reference_radius_m"]=.004;
    auto parsed=DomainConfigLoader::load(doc);CHECK(parsed.fields.field_array_terms[0].field_evaluation_method==FieldsConfig::FieldArrayTerm::FieldEvaluationMethod::RingRZ);CHECK(parsed.fields.rf.reference_radius_m.value()==.004);
    for(const char* key:{"outside_grid_policy","twims_electrode_position_m","field_derived_from_potential","potential_interpolation"}) {
        auto invalid=doc;
        if(std::string(key)=="outside_grid_policy")invalid["fields"]["field_array_terms"][0][key]="zero";
        else if(std::string(key)=="twims_electrode_position_m")invalid["fields"]["field_array_terms"][0][key]=.001;
        else if(std::string(key)=="field_derived_from_potential")invalid["fields"]["field_array_terms"][0][key]=false;
        else invalid["fields"]["field_array_terms"][0][key]="trilinear";
        CHECK_THROWS(DomainConfigLoader::load(invalid));
    }
    for(double r:{0.,-.004}){auto invalid=doc;invalid["fields"]["RF"]["reference_radius_m"]=r;CHECK_THROWS(DomainConfigLoader::load(invalid));}
    doc["instrument"]="Orbitrap";CHECK_THROWS(DomainConfigLoader::load(doc));
}
