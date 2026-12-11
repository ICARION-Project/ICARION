// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "CollisionHandlerFactory.h"
#include "core/log/Logger.h"
#include <sstream>

namespace ICARION::physics {

std::unique_ptr<ICollisionHandler> CollisionHandlerFactory::create(
    const config::PhysicsConfig& config,
    const GeometryMap* geometry_map,
    double gamma_for_ou,
    bool enable_logging,
    const config::SpeciesDatabase* species_db,
    bool enable_gpu,
    unsigned long long gpu_seed,
    size_t gpu_threshold,
    const GrHssRuntimeData* gr_hss_runtime) {
    using config::CollisionModel;
    if (config.collision_model == CollisionModel::HSD || config.collision_model == CollisionModel::Langevin)
        throw std::invalid_argument("HSD/Langevin relaxation law and production damping are not established; "
                                    "no silent no-damping or fixed-rate fallback is supported");
    if (config.enable_ou_thermalization &&
        (config.collision_model == CollisionModel::HSS || config.collision_model == CollisionModel::GRHSS ||
         config.collision_model == CollisionModel::InteractionPotentialModel))
        throw std::invalid_argument("OU is incompatible with stochastic collision thermalization");

#ifndef ICARION_USE_GPU
    (void)enable_gpu;
    (void)gpu_seed;
    (void)gpu_threshold;
#endif

    // Handle stochastic collision models
    switch (config.collision_model) {
        
        case CollisionModel::GRHSS: {
            if (gr_hss_runtime) {
                if (enable_gpu) {
                    ICARION::log::Logger::get("collision")->warn(
                        "[GR-HSS] CUDA multi-site scattering is not available yet; "
                        "using the whole-handler CPU path.");
                }
                return std::make_unique<GrHssCollisionHandler>(
                    *gr_hss_runtime, enable_logging);
            }
            // Compatibility constructor for embedding code not yet supplying
            // fully resolved GR-HSS runtime data.
            if (!geometry_map) {
                throw std::invalid_argument(
                    "[CollisionHandlerFactory] GR-HSS collision model requires "
                    "molecular geometry map, but geometry_map is nullptr"
                );
            }
            
            if (enable_logging) {
                ICARION::log::debug_log(
                    "[CollisionHandlerFactory] Creating GR-HSS handler "
                    "with geometry map"
                );
            }
            
            GeometryMap geometry_copy = *geometry_map;
            auto cpu_handler = std::make_unique<GrHssCollisionHandler>(
                std::move(geometry_copy),
                enable_logging,
                species_db
            );

#ifdef ICARION_USE_GPU
            if (enable_gpu) {
                return std::make_unique<GPUCollisionHandler>(
                    std::move(cpu_handler),
                    "GR-HSS",
                    geometry_map,
                    enable_logging,
                    species_db,
                    gpu_seed,
                    gpu_threshold
                );
            }
#endif
            return cpu_handler;
        }
        
        case CollisionModel::HSS: {
            if (enable_logging) {
                ICARION::log::debug_log(
                    "[CollisionHandlerFactory] Creating HSSCollisionHandler "
                    "(mixture-aware HSS)"
                );
            }
            
            auto cpu_handler = std::make_unique<HSSCollisionHandler>(enable_logging, species_db);
#ifdef ICARION_USE_GPU
            if (enable_gpu) {
                return std::make_unique<GPUCollisionHandler>(
                    std::move(cpu_handler),
                    "HSS",
                    nullptr,
                    enable_logging,
                    species_db,
                    gpu_seed,
                    gpu_threshold
                );
            }
#endif
            return cpu_handler;
        }

        case CollisionModel::InteractionPotentialModel: {
            if (enable_logging) {
                ICARION::log::debug_log(
                    "[CollisionHandlerFactory] Creating InteractionPotentialCollisionHandler "
                    "(offline samples)"
                );
            }

            auto cpu_handler = std::make_unique<InteractionPotentialCollisionHandler>(
                enable_logging,
                species_db,
                config.ipm_orientation_mode,
                config.ipm_fixed_orientation_index,
                config.ipm_vrel_log_prefix,
                config.ipm_momentum_log_prefix
            );
            return cpu_handler;
        }
        
        // Deterministic models - use DampingForce for damping
        case CollisionModel::Friction:
        case CollisionModel::Langevin:
        case CollisionModel::HSD: {
            // Check if OU thermalization should be added
            if (config.enable_ou_thermalization) {
                if (config.collision_model == CollisionModel::Friction) {
                    if (gamma_for_ou != 0.)
                        throw std::invalid_argument("Friction OU derives a local mobility rate; fixed gamma overrides are unsupported");
                    return std::make_unique<OUCollisionHandler>(OUCollisionHandler::LocalMobility{}, species_db);
                }
                throw std::invalid_argument(
                    "HSD/Langevin OU relaxation law is not established; no fixed global gamma fallback is supported");
            }
            
            // No OU thermalization - deterministic damping only via DampingForce
            if (enable_logging) {
                ICARION::log::debug_log(
                    "[CollisionHandlerFactory] Deterministic model without OU - "
                    "returning nullptr (use DampingForce only)"
                );
            }
            return nullptr;
        }
        
        case CollisionModel::NoCollisions: {
            if (config.enable_ou_thermalization)
                throw std::invalid_argument("NoCollisions does not define OU thermalization; select Friction");
            if (enable_logging) {
                ICARION::log::debug_log(
                    "[CollisionHandlerFactory] NoCollisions model - returning nullptr"
                );
            }
            return nullptr;
        }
        
        case CollisionModel::UnknownCollisionModel:
        default: {
            throw std::invalid_argument(
                "[CollisionHandlerFactory] Unknown or unsupported collision model"
            );
        }
    }
}

} // namespace ICARION::physics
