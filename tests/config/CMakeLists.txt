# SPDX-License-Identifier: GPL-3.0-only
# SPDX-FileCopyrightText: 2026 Christoph Schaefer

# Config system tests
add_executable(test_config_loader
    test_config_loader.cpp
    test_configuration_corrections.cpp
)

target_link_libraries(test_config_loader
    PRIVATE
        icarion_core
        Catch2::Catch2WithMain
)

target_include_directories(test_config_loader
    PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
)

add_test(NAME ConfigLoader COMMAND test_config_loader)
set_tests_properties(ConfigLoader PROPERTIES
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)

find_program(Python3_EXECUTABLE NAMES python3 python)
if(Python3_EXECUTABLE)
    add_test(NAME UserAnnotationSchema
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_annotation_schema.py
                ${CMAKE_SOURCE_DIR})
    add_test(NAME GrHssSchemas
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_gr_hss_schemas.py
                ${CMAKE_SOURCE_DIR})
endif()

add_executable(test_config_override
    test_config_override.cpp
    test_cli_snapshot.cpp
)

target_link_libraries(test_config_override
    PRIVATE
        icarion_core
        Catch2::Catch2WithMain
)

target_include_directories(test_config_override
    PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
)

add_test(NAME ConfigOverride COMMAND test_config_override)

# Waveform config tests
add_executable(test_waveform_types
    test_waveform_types.cpp
)

target_link_libraries(test_waveform_types
    PRIVATE
        icarion_core
        Catch2::Catch2WithMain
)

target_include_directories(test_waveform_types
    PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
)

add_test(NAME WaveformTypes COMMAND test_waveform_types)

add_executable(test_waveform_loader
    test_waveform_loader.cpp
)

target_link_libraries(test_waveform_loader
    PRIVATE
        icarion_core
        Catch2::Catch2WithMain
)

target_include_directories(test_waveform_loader
    PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
)

add_test(NAME WaveformLoader COMMAND test_waveform_loader)

# Species and Reaction loader smoke tests
add_executable(test_species_loader_smoke
    test_species_loader.cpp
)

target_link_libraries(test_species_loader_smoke
    PRIVATE
    icarion_core
    icarion_test_data
)

target_include_directories(test_species_loader_smoke
    PRIVATE
    ${CMAKE_SOURCE_DIR}/src
)

target_compile_definitions(test_species_loader_smoke PRIVATE
    ICARION_TEST_DATA_DIR="${CMAKE_SOURCE_DIR}/data"
)
add_test(NAME SpeciesLoaderSmoke COMMAND test_species_loader_smoke)

# Species loader unit tests
add_executable(test_species_loader_unit
    test_species_loader_unit.cpp
)

target_link_libraries(test_species_loader_unit
    PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)

target_include_directories(test_species_loader_unit
    PRIVATE
    ${CMAKE_SOURCE_DIR}/src
)

add_test(NAME SpeciesLoaderUnit COMMAND test_species_loader_unit)

# Reaction loader unit tests
add_executable(test_reaction_loader_unit
    test_reaction_loader_unit.cpp
)

target_link_libraries(test_reaction_loader_unit
    PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)

target_include_directories(test_reaction_loader_unit
    PRIVATE
    ${CMAKE_SOURCE_DIR}/src
)

add_test(NAME ReactionLoaderUnit COMMAND test_reaction_loader_unit)

# Reaction validation tests (order term validation rules #1-5)
add_executable(test_reaction_validation
    test_reaction_validation.cpp
)

target_link_libraries(test_reaction_validation
    PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)

target_include_directories(test_reaction_validation
    PRIVATE
    ${CMAKE_SOURCE_DIR}/src
)

add_test(NAME ReactionValidation COMMAND test_reaction_validation)

# Database integration test (ConfigLoader with species/reactions)
add_executable(test_database_integration
    test_database_integration.cpp
)

target_link_libraries(test_database_integration
    PRIVATE
    icarion_core
)

target_include_directories(test_database_integration
    PRIVATE
    ${CMAKE_SOURCE_DIR}/src
)
target_compile_definitions(test_database_integration PRIVATE ICARION_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

add_test(NAME DatabaseIntegration COMMAND test_database_integration)
set_tests_properties(DatabaseIntegration PROPERTIES
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)

# Ion loader tests
add_executable(test_ion_loader
    test_ion_loader.cpp
)

target_link_libraries(test_ion_loader
    PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)

target_include_directories(test_ion_loader
    PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)

add_test(NAME IonLoader COMMAND test_ion_loader)

# Field array terms loader tests
add_executable(test_field_array_terms_loader
    test_field_array_terms_loader.cpp
)

target_link_libraries(test_field_array_terms_loader
    PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)

target_include_directories(test_field_array_terms_loader
    PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)

add_test(NAME FieldArrayTermsLoader COMMAND test_field_array_terms_loader)

add_executable(test_field_array_e2e
    test_field_array_e2e.cpp
)

target_link_libraries(test_field_array_e2e
    PRIVATE
    icarion_core
    Catch2::Catch2WithMain
)

target_include_directories(test_field_array_e2e
    PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/include
)

add_test(NAME FieldArrayE2E COMMAND test_field_array_e2e)
if(NOT Python3_EXECUTABLE)
    message(FATAL_ERROR "FieldArrayE2E requires Python for its analytical fixture")
endif()
add_test(NAME FieldArrayE2EFixture
    COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/prepare_field_array_fixture.py
        --generator ${CMAKE_SOURCE_DIR}/examples/field_arrays/create_example_field_array.py
        --contract ${CMAKE_CURRENT_SOURCE_DIR}/field_array_fixture_contract.json
        --output-dir examples/field_arrays)
set_tests_properties(FieldArrayE2EFixture PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    FIXTURES_SETUP FieldArrayE2EData)
set_tests_properties(FieldArrayE2E PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    FIXTURES_REQUIRED FieldArrayE2EData
)

if(NOT ICARION_BUILD_CORE_ONLY)
    add_executable(test_fieldsolver_config_loader
        test_fieldsolver_config_loader.cpp
        test_fieldsolver_hardening.cpp
    )

    target_link_libraries(test_fieldsolver_config_loader
        PRIVATE
        icarion_core
        Catch2::Catch2WithMain
    )

    target_include_directories(test_fieldsolver_config_loader
        PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/include
    )

    add_test(NAME FieldSolverConfigLoader COMMAND test_fieldsolver_config_loader)
endif()
