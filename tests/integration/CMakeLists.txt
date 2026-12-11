# SPDX-License-Identifier: GPL-3.0-only
# SPDX-FileCopyrightText: 2026 Christoph Schaefer

# Integration tests - test complete workflows

add_executable(test_main_integration test_main_integration.cpp)
target_link_libraries(test_main_integration
    PRIVATE
        icarion_core
        Catch2::Catch2WithMain
)
target_include_directories(test_main_integration
    PRIVATE
        ${CMAKE_SOURCE_DIR}/include
        ${CMAKE_SOURCE_DIR}/src
)

add_test(NAME test_main_integration COMMAND test_main_integration)

if(NOT ICARION_BUILD_CORE_ONLY)
    add_executable(test_fieldsolver_preprocessor
        test_fieldsolver_preprocessor.cpp
        ${CMAKE_SOURCE_DIR}/src/main/setup/FieldSolverPreprocessor.cpp
    )
    target_link_libraries(test_fieldsolver_preprocessor
        PRIVATE
            icarion_core
            Catch2::Catch2WithMain
    )
    target_include_directories(test_fieldsolver_preprocessor
        PRIVATE
            ${CMAKE_SOURCE_DIR}/include
            ${CMAKE_SOURCE_DIR}/src
            ${CMAKE_SOURCE_DIR}/src/main/setup
    )
    target_compile_definitions(test_fieldsolver_preprocessor PRIVATE ICARION_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

    add_test(NAME FieldSolverPreprocessor COMMAND test_fieldsolver_preprocessor)
endif()

find_program(Python3_EXECUTABLE NAMES python3 python)
if(Python3_EXECUTABLE)
    add_test(NAME AnalysisContracts
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_analysis_contracts.py ${CMAKE_SOURCE_DIR})
    add_test(NAME NumericSpeciesReader
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_species_reader.py ${CMAKE_SOURCE_DIR})
    add_test(NAME CollisionResultContract
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_collision_result.py
            --repo-root ${CMAKE_SOURCE_DIR}
            --icarion $<TARGET_FILE:icarion_main>)
    add_test(NAME FieldArrayEmbedding
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_fieldarray_embedding.py
            --repo-root ${CMAKE_SOURCE_DIR}
            --icarion $<TARGET_FILE:icarion_main>)
    add_test(NAME AbsorbRk4Endpoint
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_absorb_rk4_endpoint.py
            --repo-root ${CMAKE_SOURCE_DIR}
            --icarion $<TARGET_FILE:icarion_main>)
    if(NOT ICARION_BUILD_CORE_ONLY)
        add_test(NAME TwimsFieldDomain
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_twims_field_domain.py
                --repo-root ${CMAKE_SOURCE_DIR}
                --fieldsolver $<TARGET_FILE:fieldsolver>)
        add_test(NAME FieldSolverPortableProject
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_fieldsolver_project.py
                --repo-root ${CMAKE_SOURCE_DIR}
                --fieldsolver $<TARGET_FILE:fieldsolver>
                --icarion $<TARGET_FILE:icarion_main>)
        add_test(NAME NativeTetFieldWorkflow
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_native_tet_workflow.py
                --repo-root ${CMAKE_SOURCE_DIR}
                --icarion $<TARGET_FILE:icarion_main>)
        add_test(NAME FieldSolverEinzelLensExample
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_einzel_lens.py
                --icarion $<TARGET_FILE:icarion_main>)
    endif()
    add_test(NAME UserAnnotationSimulationCLI
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_annotation_cli.py
                --repo-root ${CMAKE_SOURCE_DIR}
                --icarion-bin $<TARGET_FILE:icarion_main>)
endif()
