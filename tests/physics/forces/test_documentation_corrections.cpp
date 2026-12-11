// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "core/config/loader/DomainConfigLoader.h"
#include "core/config/loader/WaveformLoader.h"
#include "core/config/types/AnalyticalFieldModel.h"
#include "core/config/types/TIMSAxialFieldModel.h"
#include "core/physics/fields/fieldSampling.h"
#include "fieldsolver/utils/FieldArrayTermScaling.h"
#include "utils/constants.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
using namespace ICARION::config;
using Catch::Approx;
namespace {
Json::Value json(const char* text) { Json::Value j; std::istringstream input(text); input >> j; return j; }
Json::Value domain_json() {
    return json(R"({"name":"test","instrument":"IMS","geometry":{"origin_m":[0,0,0],"length_m":0.01,"radius_m":0.01},"env":{"pressure_Pa":100,"temperature_K":300,"gas_species":"He"},"fields":{"DC":{"EN_Td":10}}})");
}
}
TEST_CASE("Snapshot interpolation preserves every corner and component", "[doc_correction][snapshot]") {
    for (int corner=0;corner<8;++corner) {
        ICARION::fields::FieldSnapshot s; auto& g=s.grid;
        g.nx=g.ny=g.nz=2; g.Ex.assign(8,0); g.Ey.assign(8,0); g.Ez.assign(8,0);
        g.Ex[corner]=2; g.Ey[corner]=-3; g.Ez[corner]=8;
        for (auto p : std::array<ICARION::fields::Vec3d,4>{{{.5,.5,.5},{.2,.3,.7},{1,0,1},{-1,.4,2}}}) {
            double weight=1; std::array<double,3> coords{{p.x,p.y,p.z}};
            for(int axis=0;axis<3;++axis) { const auto v=std::clamp(coords[axis],0.,1.); weight*=((corner>>axis)&1)?v:1-v; }
            const auto e=ICARION::fields::sample_field(s,p);
            CHECK(e.x==Approx(2*weight).margin(1e-14)); CHECK(e.y==Approx(-3*weight).margin(1e-14)); CHECK(e.z==Approx(8*weight).margin(1e-14));
        }
    }
}
TEST_CASE("Reduced field waveforms retain units and explicit axial precedence", "[doc_correction][en]") {
    const auto original=domain_json();
    const auto numeric=DomainConfigLoader::load(original);
    const std::array<const char*,8> waves{{R"({"type":"constant","value":10})",R"({"type":"linear","start":10,"end":20,"end_time_s":0.001})",R"({"type":"quadratic","a":10,"b":1000,"c":2000})",R"({"type":"exponential","amplitude":10,"offset":2,"rate_per_s":100})",R"({"type":"sinusoidal","amplitude":10,"offset":2,"frequency_Hz":1000})",R"({"type":"pwm","low":2,"high":10,"frequency_Hz":1000,"duty_cycle":0.3})",R"({"type":"pulsed","low":2,"high":10,"pulse_start_s":0.0001,"pulse_width_s":0.0002})",R"({"type":"arbitrary","times":[0,0.001,0.002],"values":[10,20,5],"interpolation":"cubic"})"}};
    for(const auto* definition:waves) {
        auto input=original; input["fields"]["DC"]["EN_Td"]=json(definition);
        auto d=DomainConfigLoader::load(input); const auto wave=WaveformLoader::load(json(definition));
        const double n=100./(BOLTZMANN_CONSTANT*300.);
        for(double t:{0.,0.0001,0.0004,0.001,0.003}) {
            CHECK(AnalyticalFieldModel(d).E({0,0,.005},t).z==Approx(wave.evaluate(t)*1e-21*n).margin(1e-10));
            FieldArrayTermRuntime term;term.kind=FieldsConfig::FieldArrayTerm::ScaleKind::DC_Axial;
            CHECK(compute_field_array_scale(term,d,t)==Approx(wave.evaluate(t)*1e-21*n*.01).margin(1e-12));
        }
        input["fields"]["DC"]["axial_V"]=3.; d=DomainConfigLoader::load(input);
        CHECK(AnalyticalFieldModel(d).E({0,0,.005},.0003).z==Approx(300.));
    }
    auto named=original;named["fields"]["waveforms"]["en"]=json(waves[0]);named["fields"]["DC"]["EN_Td"]="@en";
    auto d=DomainConfigLoader::load(named);
    CHECK(AnalyticalFieldModel(d).E({0,0,.005},0).z==Approx(AnalyticalFieldModel(numeric).E({0,0,.005},0).z));
}
TEST_CASE("Reduced field with varying pressure is rejected only when conversion is needed", "[doc_correction][en]") {
    auto input=domain_json();input["env"]["pressure_Pa"]=json(R"({"type":"linear","start":100,"end":200,"end_time_s":1})");
    input["fields"]["DC"]["EN_Td"]=json(R"({"type":"constant","value":10})");
    CHECK_THROWS_WITH(DomainConfigLoader::load(input),"Failed to load DC EN_Td: Waveform EN_Td with time-dependent pressure requires explicit axial_V");
    input["fields"]["DC"]["axial_V"]=3.;CHECK_NOTHROW(DomainConfigLoader::load(input));
}
TEST_CASE("Analytical RF phase follows the configured cosine for every applicable model", "[doc_correction][rf]") {
    for(auto inst:{Instrument::IMS,Instrument::TWIMS,Instrument::LQIT,Instrument::QuadrupoleRF,Instrument::TIMS}) {
        DomainConfig d;d.instrument=inst;d.geometry.radius_m=.01;d.geometry.length_m=.1;
        d.fields.rf.voltage_V=ValueOrWaveform(4.);d.fields.rf.frequency_Hz=ValueOrWaveform(1000.);
        for(double phase:{0.,M_PI/2,M_PI,-.3})for(double t:{0.,.00013}) {
            d.fields.rf.phase_rad=phase;const Vec3 p{.001,-.002,.005};
            const auto e=inst==Instrument::TIMS?TIMSAxialFieldModel(d).E(p,t):AnalyticalFieldModel(d).E(p,t);
            const auto v=4.*std::cos(2*M_PI*1000*t+phase);
            CHECK(e.x==Approx(-2*p.x*v/.0001).margin(1e-10));CHECK(e.y==Approx(2*p.y*v/.0001).margin(1e-10));
            FieldArrayTermRuntime term;term.kind=FieldsConfig::FieldArrayTerm::ScaleKind::RF;term.phase_rad=phase;
            CHECK(compute_field_array_scale(term,d,t)==Approx(v).margin(1e-13));
        }
    }
}

TEST_CASE("Reduced field conversion respects density length and named input ownership", "[doc_correction][en]") {
    for (double pressure : {10., 1000.}) for (double temperature : {200., 600.}) for (double length : {.005, .02}) {
        auto input = domain_json();
        input["env"]["pressure_Pa"] = pressure;
        input["env"]["temperature_K"] = temperature;
        input["geometry"]["length_m"] = length;
        const auto numeric = DomainConfigLoader::load(input);
        std::map<std::string, Waveform> library;
        library["reduced_field"] = WaveformLoader::load(json(R"({"type":"constant","value":10})"));
        input["fields"]["DC"]["EN_Td"] = "@reduced_field";
        const auto converted = DomainConfigLoader::load(input, "RK4", library);
        const double expected = 10. * 1e-21 * pressure / (BOLTZMANN_CONSTANT * temperature);
        CHECK(AnalyticalFieldModel(converted).E({0,0,0},0).z == Approx(expected));
        CHECK(converted.fields.dc.axial_V.evaluate(0,{}) == Approx(expected * length));
        CHECK(converted.fields.dc.axial_V.evaluate(0,{}) == Approx(numeric.fields.dc.axial_V.constant_value.value()));
        CHECK(library.at("reduced_field").evaluate(0) == 10.);
        input["fields"]["DC"]["axial_V"] = json(R"({"type":"linear","start":1,"end":2,"end_time_s":1})");
        const auto overridden = DomainConfigLoader::load(input, "RK4", library);
        CHECK(overridden.fields.dc.axial_V.evaluate(.5,{}) == Approx(1.5));
    }
}
