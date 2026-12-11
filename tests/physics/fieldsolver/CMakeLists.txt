# SPDX-License-Identifier: GPL-3.0-only
# SPDX-FileCopyrightText: 2026 Christoph Schaefer

add_executable(test_fieldsolver_contracts
    test_fieldsolver_contracts.cpp
    test_fem_reaction_physics.cpp
    test_native_tet_sampling.cpp
    test_native_tet_artifact.cpp
    test_native_tet_trajectory.cpp
    test_native_tet_segment.cpp
)

target_link_libraries(test_fieldsolver_contracts
    PRIVATE
        icarion_core
        Catch2::Catch2WithMain
)

target_include_directories(test_fieldsolver_contracts
    PRIVATE
        ${CMAKE_SOURCE_DIR}/src
)

add_test(NAME FieldSolverContracts COMMAND test_fieldsolver_contracts)

# Explicit offline diagnostic target; not an expensive default CTest.
add_executable(native_fem_probe native_fem_probe.cpp)
target_link_libraries(native_fem_probe PRIVATE icarion_core)
target_include_directories(native_fem_probe PRIVATE ${CMAKE_SOURCE_DIR}/src)
