// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file test_collision_factory.cpp
 * @brief Unit tests for CollisionHandlerFactory
 * 
 * Tests factory creation logic, validation, and SSOT compliance.
 */

#include "core/physics/collisions/CollisionHandlerFactory.h"
#include "core/physics/collisions/GrHssCollisionHandler.h"
#include "core/physics/collisions/HSSCollisionHandler.h"
#include "core/physics/collisions/OUCollisionHandler.h"
#include <catch2/catch_test_macros.hpp>
#include <memory>

using namespace ICARION::physics;
using namespace ICARION::config;

// =====================================================================
// Test Fixture Helper
// =====================================================================

struct CollisionFactoryTestFixture {
    CollisionFactoryTestFixture() {
        // Create minimal geometry map for EHSS tests
        geometry_map_["test_species"] = GeometryData{
            {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},  // positions
            {1.0, 1.0}                            // radii
        };
    }

    PhysicsConfig config_;
    GeometryMap geometry_map_;
    const double gamma_test_ = 1e5;  // Test gamma coefficient
};

// =====================================================================
// Test Cases
// =====================================================================

TEST_CASE("CollisionHandlerFactory: GR-HSS handler creation", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::GRHSS;
    
    auto handler = CollisionHandlerFactory::create(
        fixture.config_,
        &fixture.geometry_map_,
        0.0,
        false,
        nullptr
    );
    
    REQUIRE(handler != nullptr);
    REQUIRE(handler->name() == "GR-HSS");
    
    // Verify it's actually an EHSS handler (dynamic cast)
    auto* ehss = dynamic_cast<GrHssCollisionHandler*>(handler.get());
    REQUIRE(ehss != nullptr);
}

TEST_CASE("CollisionHandlerFactory: GR-HSS requires geometry", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::GRHSS;
    
    REQUIRE_THROWS_AS(
        CollisionHandlerFactory::create(fixture.config_, nullptr, 0.0, false, nullptr),
        std::invalid_argument
    );
}

TEST_CASE("CollisionHandlerFactory: strict GR-HSS runtime does not require legacy geometry",
          "[collision][factory][gr-hss]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::GRHSS;
    GrHssRuntimeData runtime;
    RigidSiteGeometry ion;
    ion.species_id = "test_species";
    ion.total_mass_u = 10.0;
    ion.sites.push_back({"C", {0.0, 0.0, 0.0}, 1.7e-10, 10.0});
    runtime.ion_geometries.emplace(ion.species_id, ion);
    RigidSiteGeometry neutral;
    neutral.species_id = "He";
    neutral.total_mass_u = 4.0;
    neutral.sites.push_back({"He", {0.0, 0.0, 0.0}, 1.4e-10, 4.0});
    runtime.neutral_geometries.emplace(neutral.species_id, neutral);

    auto handler = CollisionHandlerFactory::create(
        fixture.config_, nullptr, 0.0, false, nullptr, false, 42, 5000, &runtime);
    REQUIRE(handler != nullptr);
    REQUIRE(handler->name() == "GR-HSS");
}

TEST_CASE("CollisionHandlerFactory: HSS handler creation", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::HSS;
    
    auto handler = CollisionHandlerFactory::create(
        fixture.config_,
        nullptr,  // HSS doesn't need geometry
        0.0,
        false,
        nullptr
    );
    
    REQUIRE(handler != nullptr);
    
    auto* hss = dynamic_cast<HSSCollisionHandler*>(handler.get());
    REQUIRE(hss != nullptr);
}

TEST_CASE("CollisionHandlerFactory: OU handler with Friction", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::Friction;
    fixture.config_.enable_ou_thermalization = true;
    
    auto handler = CollisionHandlerFactory::create(
        fixture.config_,
        nullptr,
        0.0,
        false,
        nullptr
    );
    
    REQUIRE(handler != nullptr);
    
    auto* ou = dynamic_cast<OUCollisionHandler*>(handler.get());
    REQUIRE(ou != nullptr);
    REQUIRE(ou->uses_local_mobility());
    REQUIRE_THROWS_AS(ou->gamma(), std::logic_error);
    REQUIRE_THROWS_AS(CollisionHandlerFactory::create(
        fixture.config_, nullptr, fixture.gamma_test_, false), std::invalid_argument);
}

TEST_CASE("CollisionHandlerFactory rejects double stochastic thermalization", "[collision][factory][ou]") {
    for (auto model : {CollisionModel::HSS, CollisionModel::GRHSS, CollisionModel::InteractionPotentialModel}) {
        PhysicsConfig config;
        config.collision_model = model;
        config.enable_ou_thermalization = true;
        REQUIRE_THROWS_AS(CollisionHandlerFactory::create(config, nullptr, 0., false), std::invalid_argument);
    }
}

TEST_CASE("CollisionHandlerFactory: OU requires positive gamma", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::Langevin;
    fixture.config_.enable_ou_thermalization = true;
    
    // gamma <= 0 should throw
    REQUIRE_THROWS_AS(
        CollisionHandlerFactory::create(fixture.config_, nullptr, 0.0, false),
        std::invalid_argument
    );
    
    REQUIRE_THROWS_AS(
        CollisionHandlerFactory::create(fixture.config_, nullptr, -1.0, false),
        std::invalid_argument
    );
}

TEST_CASE("CollisionHandlerFactory: Deterministic without OU returns null", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::Friction;
    fixture.config_.enable_ou_thermalization = false;
    
    auto handler = CollisionHandlerFactory::create(
        fixture.config_,
        nullptr,
        0.0,
        false,
        nullptr
    );
    
    REQUIRE(handler == nullptr);
}

TEST_CASE("CollisionHandlerFactory rejects unwired deterministic models without OU", "[collision][factory]") {
    for (auto model:{ICARION::config::CollisionModel::HSD,ICARION::config::CollisionModel::Langevin}) {
        ICARION::config::PhysicsConfig config;config.collision_model=model;
        REQUIRE_FALSE(config.validate().valid);
        REQUIRE_THROWS_AS(CollisionHandlerFactory::create(config),std::invalid_argument);
    }
}

TEST_CASE("CollisionHandlerFactory: NoCollisions returns null", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::NoCollisions;
    
    auto handler = CollisionHandlerFactory::create(
        fixture.config_,
        nullptr,
        0.0,
        false,
        nullptr
    );
    
    REQUIRE(handler == nullptr);
}

TEST_CASE("CollisionHandlerFactory: Unknown model throws", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::UnknownCollisionModel;
    
    REQUIRE_THROWS_AS(
        CollisionHandlerFactory::create(fixture.config_, nullptr, 0.0, false),
        std::invalid_argument
    );
}

TEST_CASE("CollisionHandlerFactory: HSD OU refuses an unestablished relaxation law", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::HSD;
    fixture.config_.enable_ou_thermalization = true;
    REQUIRE_THROWS_AS(CollisionHandlerFactory::create(
        fixture.config_, nullptr, fixture.gamma_test_, false, nullptr), std::invalid_argument);
}

TEST_CASE("CollisionHandlerFactory: Logging enabled works", "[collision][factory]") {
    CollisionFactoryTestFixture fixture;
    fixture.config_.collision_model = ICARION::config::CollisionModel::HSS;
    
    // Should not throw with logging enabled
    auto handler = CollisionHandlerFactory::create(
        fixture.config_,
        nullptr,
        0.0,
        true,  // enable_logging
        nullptr
    );
    
    REQUIRE(handler != nullptr);
}

TEST_CASE("Unsupported OU combinations reject during validation and construction", "[collision][factory][ou]") {
    using ICARION::config::CollisionModel;
    for (auto model:{CollisionModel::NoCollisions,CollisionModel::HSD,CollisionModel::Langevin,
                    CollisionModel::HSS,CollisionModel::GRHSS,CollisionModel::InteractionPotentialModel}) {
        ICARION::config::PhysicsConfig config;
        config.collision_model=model;config.enable_ou_thermalization=true;
        REQUIRE_FALSE(config.validate().valid);
        REQUIRE_THROWS_AS(CollisionHandlerFactory::create(config),std::invalid_argument);
    }
}
