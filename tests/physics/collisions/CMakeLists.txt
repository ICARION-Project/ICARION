# SPDX-License-Identifier: GPL-3.0-only
# SPDX-FileCopyrightText: 2026 Christoph Schaefer

# Collision handler tests

# Test: CollisionGeometry (core module - Phase 1)
add_executable(test_collision_geometry core/test_collision_geometry.cpp)
target_link_libraries(test_collision_geometry PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_collision_geometry PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME CollisionGeometry COMMAND test_collision_geometry)

# Test: VelocitySampling (core module - Phase 2)
add_executable(test_velocity_sampling core/test_velocity_sampling.cpp)
target_link_libraries(test_velocity_sampling PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_velocity_sampling PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME VelocitySampling COMMAND test_velocity_sampling)

# Test: CollisionKernels (core module - Phase 3)
add_executable(test_collision_kernels core/test_collision_kernels.cpp)
target_link_libraries(test_collision_kernels PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_collision_kernels PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME CollisionKernels COMMAND test_collision_kernels)

# Test: Collision Handler Factory
add_executable(test_collision_factory test_collision_factory.cpp)
target_link_libraries(test_collision_factory PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_collision_factory PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME CollisionFactory COMMAND test_collision_factory)

# Test: EHSS Collision Handler (thermalization)
add_executable(test_gr_hss_collision_handler test_gr_hss_collision_handler.cpp)
target_link_libraries(test_gr_hss_collision_handler PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_gr_hss_collision_handler PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME GrHssCollisionHandler COMMAND test_gr_hss_collision_handler)

# Collision diagnostics (GPU only)
if(ICARION_USE_GPU)
    add_executable(test_collision_diagnostics test_collision_diagnostics.cpp)
    target_link_libraries(test_collision_diagnostics PRIVATE icarion_core)
    target_include_directories(test_collision_diagnostics PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )
endif()

# Test: HSS Collision Handler (thermalization)
add_executable(test_hss_collision_handler test_hss_collision_handler.cpp)
target_link_libraries(test_hss_collision_handler PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_hss_collision_handler PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME HSSCollisionHandler COMMAND test_hss_collision_handler)

# Test: OU Collision Handler (thermalization)
add_executable(test_ou_collision_handler test_ou_collision_handler.cpp)
target_link_libraries(test_ou_collision_handler PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_ou_collision_handler PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME OUCollisionHandler COMMAND test_ou_collision_handler)

# Test: Geometry Utils (conversion, loading)
add_executable(test_geometry_utils test_geometry_utils.cpp)
target_link_libraries(test_geometry_utils PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_geometry_utils PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME GeometryUtils COMMAND test_geometry_utils)

# GR-HSS vdW parameter-set resolution, canonicalization, and config parsing
add_executable(test_gr_hss_vdw_parameter_set test_gr_hss_vdw_parameter_set.cpp)
target_link_libraries(test_gr_hss_vdw_parameter_set PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_gr_hss_vdw_parameter_set PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME GrHssVdwParameterSet COMMAND test_gr_hss_vdw_parameter_set)

# Shared rigid-site ion and neutral geometry resolution for GR-HSS
add_executable(test_rigid_site_geometry test_rigid_site_geometry.cpp)
target_link_libraries(test_rigid_site_geometry PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_rigid_site_geometry PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME RigidSiteGeometry COMMAND test_rigid_site_geometry)

# Versioned deterministic GR-HSS precompute format and compatibility checks
add_executable(test_gr_hss_precompute test_gr_hss_precompute.cpp)
target_link_libraries(test_gr_hss_precompute PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_gr_hss_precompute PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME GrHssPrecompute COMMAND test_gr_hss_precompute)

# Test: Energy conservation in collision models
add_executable(test_collision_energy_conservation test_collision_energy_conservation.cpp)
target_link_libraries(test_collision_energy_conservation PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_collision_energy_conservation PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME CollisionEnergyConservation COMMAND test_collision_energy_conservation)

# Test: EHSS samples loader
add_executable(test_legacy_ehss_samples_loader test_legacy_ehss_samples_loader.cpp)
target_link_libraries(test_legacy_ehss_samples_loader PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_legacy_ehss_samples_loader PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME LegacyEhssSamplesLoader COMMAND test_legacy_ehss_samples_loader)

# Test: Interaction-potential collision handler
add_executable(test_interaction_potential_collision_handler test_interaction_potential_collision_handler.cpp)
target_link_libraries(test_interaction_potential_collision_handler PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_interaction_potential_collision_handler PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME InteractionPotentialCollisionHandler COMMAND test_interaction_potential_collision_handler)

add_executable(ipm_loader_probe ipm_loader_probe.cpp)
target_link_libraries(ipm_loader_probe PRIVATE icarion_core)
target_include_directories(ipm_loader_probe PRIVATE ${CMAKE_SOURCE_DIR}/src ${CMAKE_SOURCE_DIR}/include)

find_program(Python3_EXECUTABLE NAMES python3 python)
if(Python3_EXECUTABLE)
    add_test(
        NAME InteractionPotentialPrecomputeSmoke
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_ipm_precompute_smoke.py
            --repo-root ${CMAKE_SOURCE_DIR}
            --precompute-bin $<TARGET_FILE:interaction_potential_precompute>
            --loader-bin $<TARGET_FILE:ipm_loader_probe>
            --expected-version ${PROJECT_VERSION}
            --expected-config $<CONFIG>
            --expected-cuda $<BOOL:${USE_GPU_ACCEL}>
            --expected-core-only $<BOOL:${ICARION_BUILD_CORE_ONLY}>
    )
    add_test(
        NAME InteractionPotentialRQMCAndCRN
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_ipm_rqmc_crn.py
            --repo-root ${CMAKE_SOURCE_DIR}
            --precompute-bin $<TARGET_FILE:interaction_potential_precompute>
    )
endif()

# Diagnostic: Energy distribution analysis
add_executable(test_collision_energy_diagnostic test_collision_energy_diagnostic.cpp)
target_link_libraries(test_collision_energy_diagnostic PRIVATE
    icarion_core
)
target_include_directories(test_collision_energy_diagnostic PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_collision_energy_diagnostic PRIVATE OpenMP::OpenMP_CXX)
endif()

# Diagnostic: Thermalization convergence (time evolution)
add_executable(test_thermalization_convergence test_thermalization_convergence.cpp)
target_link_libraries(test_thermalization_convergence PRIVATE
    icarion_core
)
target_include_directories(test_thermalization_convergence PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_thermalization_convergence PRIVATE OpenMP::OpenMP_CXX)
endif()

# Test: Temperature scaling validation
add_executable(test_temperature_scaling test_temperature_scaling.cpp)
target_link_libraries(test_temperature_scaling PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_temperature_scaling PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_temperature_scaling PRIVATE OpenMP::OpenMP_CXX)
endif()
target_compile_definitions(test_temperature_scaling PRIVATE
    ICARION_TEST_MOLECULE_DIR="${CMAKE_SOURCE_DIR}/data/molecules"
)
add_test(NAME TemperatureScaling COMMAND test_temperature_scaling)

# Diagnostic: Realistic energy transfer with sampled neutrals
add_executable(test_realistic_transfer test_realistic_transfer.cpp)
target_link_libraries(test_realistic_transfer PRIVATE icarion_core)
target_include_directories(test_realistic_transfer PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)

# Multi-gas collision handler
add_executable(test_multi_gas_collision test_multi_gas_collision.cpp)
target_link_libraries(test_multi_gas_collision PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_multi_gas_collision PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME MultiGasCollision COMMAND test_multi_gas_collision)

# AoS vs SoA parity for collision handlers
add_executable(test_collision_soa_parity test_collision_soa_parity.cpp)
target_link_libraries(test_collision_soa_parity PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)
target_include_directories(test_collision_soa_parity PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)
add_test(NAME CollisionSoAParity COMMAND test_collision_soa_parity)

# GPU collision parity test (CPU vs GPU collision results)
if(ICARION_USE_GPU)
    add_executable(test_gpu_collision_parity test_gpu_collision_parity.cpp)
    target_link_libraries(test_gpu_collision_parity PRIVATE
        icarion_core
        Catch2::Catch2WithMain
    )
    target_include_directories(test_gpu_collision_parity PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )
    add_test(NAME GPUCollisionParity COMMAND test_gpu_collision_parity)

    add_executable(test_gpu_multi_gas_parity test_gpu_multi_gas_parity.cpp)
    target_link_libraries(test_gpu_multi_gas_parity PRIVATE
        icarion_core
        Catch2::Catch2WithMain
    )
    target_include_directories(test_gpu_multi_gas_parity PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )
    add_test(NAME GPUMultiGasParity COMMAND test_gpu_multi_gas_parity)
    
    # Quick standalone physics test
    add_executable(test_hss_physics_parity test_hss_physics_parity.cpp)
    target_link_libraries(test_hss_physics_parity PRIVATE icarion_core)
    target_include_directories(test_hss_physics_parity PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )
    
    # GPU thermalization convergence test
    add_executable(test_gpu_thermalization test_gpu_thermalization.cpp)
    target_link_libraries(test_gpu_thermalization PRIVATE icarion_core)
    target_include_directories(test_gpu_thermalization PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )
endif()

if(ICARION_USE_GPU)
    add_executable(test_gpu_only_therm test_gpu_only_therm.cpp)
    target_link_libraries(test_gpu_only_therm PRIVATE icarion_core)
    target_include_directories(test_gpu_only_therm PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )
    
    add_executable(test_gpu_legacy_ehss_thermalization test_gpu_legacy_ehss_thermalization.cpp)
    target_link_libraries(test_gpu_legacy_ehss_thermalization PRIVATE icarion_core)
    target_include_directories(test_gpu_legacy_ehss_thermalization PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )
    target_compile_definitions(test_gpu_legacy_ehss_thermalization PRIVATE ICARION_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

    add_executable(test_gpu_legacy_ehss_mapping test_gpu_legacy_ehss_mapping.cpp)
    target_link_libraries(test_gpu_legacy_ehss_mapping PRIVATE icarion_core)
    target_include_directories(test_gpu_legacy_ehss_mapping PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )

    add_executable(test_gpu_legacy_ehss_parity test_gpu_legacy_ehss_parity.cpp)
    target_link_libraries(test_gpu_legacy_ehss_parity PRIVATE icarion_core)
    target_include_directories(test_gpu_legacy_ehss_parity PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )
endif()
