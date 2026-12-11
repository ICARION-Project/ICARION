# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
# =====================================================================
#   ICARION - Ion Collision And Reaction IntegratiON
# =====================================================================
#   Modular C++ framework for simulating ion trajectories in
#   user-defined electric fields and background gas environments.
#
#   Build Configuration:
#     cmake -B build -DCMAKE_BUILD_TYPE=Release
#     cmake --build build -j$(nproc)
#
#   GPU Support:
#     cmake -B build -DUSE_GPU_ACCEL=ON
#
# =====================================================================

cmake_minimum_required(VERSION 3.19)

# Project name aligned with repository. Enable CUDA language so that
# check_language(CUDA) works reliably when -DUSE_GPU_ACCEL=ON is passed.
project(ICARION VERSION 1.2.0 LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ─────────────────────────────────────────────────────────────────────
# Build Configuration Options
# ─────────────────────────────────────────────────────────────────────

option(ICARION_BUILD_CORE_ONLY 
       "Build only ICARION Core (no FieldSolver)"
       OFF)

option(USE_GPU_ACCEL 
       "Enable CUDA GPU acceleration" 
       OFF)

option(ICARION_BUILD_TESTS
    "Build unit, integration, and regression tests"
    ON)

# Propagate core-only flag to compiler
if(ICARION_BUILD_CORE_ONLY)
    add_compile_definitions(ICARION_BUILD_CORE_ONLY)
    message(STATUS "ICARION Core-Only build enabled (no FieldSolver)")
endif()

# ─────────────────────────────────────────────────────────────────────
# Version and Git Information
# ─────────────────────────────────────────────────────────────────────

# Set version compile definition
add_compile_definitions(ICARION_VERSION="${PROJECT_VERSION}")

# Get git commit hash
find_package(Git QUIET)
if(GIT_FOUND)
    execute_process(
        COMMAND ${GIT_EXECUTABLE} rev-parse --short HEAD
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        OUTPUT_VARIABLE GIT_HASH
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
    )
    if(NOT GIT_HASH)
        set(GIT_HASH "unknown")
    endif()
    execute_process(
        COMMAND ${GIT_EXECUTABLE} status --porcelain
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        OUTPUT_VARIABLE GIT_STATUS_PORCELAIN
        RESULT_VARIABLE GIT_STATUS_RESULT
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
    )
    if(NOT GIT_STATUS_RESULT EQUAL 0)
        set(ICARION_GIT_STATE "unknown")
    elseif(GIT_STATUS_PORCELAIN)
        set(ICARION_GIT_STATE "dirty")
    else()
        set(ICARION_GIT_STATE "clean")
    endif()
else()
    set(GIT_HASH "unknown")
    set(ICARION_GIT_STATE "unknown")
endif()
# Stable build identity: explicit SOURCE_DATE_EPOCH, otherwise the base commit
# epoch (0 for a source archive without Git metadata). Never use wall-clock
# compiler timestamps: independently rebuilt binaries remain hash-comparable.
if(DEFINED ENV{SOURCE_DATE_EPOCH})
    set(ICARION_BUILD_EPOCH "$ENV{SOURCE_DATE_EPOCH}")
    set(ICARION_BUILD_EPOCH_ORIGIN "SOURCE_DATE_EPOCH")
else()
    execute_process(COMMAND git log -1 --format=%ct
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        OUTPUT_VARIABLE ICARION_BUILD_EPOCH OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    set(ICARION_BUILD_EPOCH_ORIGIN "base_commit")
    if(NOT ICARION_BUILD_EPOCH)
        set(ICARION_BUILD_EPOCH "0")
        set(ICARION_BUILD_EPOCH_ORIGIN "archive_epoch_zero")
    endif()
endif()
if(NOT ICARION_BUILD_EPOCH MATCHES "^[0-9]+$" OR ICARION_BUILD_EPOCH GREATER 253402300799)
    message(FATAL_ERROR "SOURCE_DATE_EPOCH must be an integer Unix epoch in [0,253402300799]")
endif()
# string(TIMESTAMP) honours SOURCE_DATE_EPOCH; restore the caller environment.
if(DEFINED ENV{SOURCE_DATE_EPOCH})
    set(ICARION_SAVED_BUILD_EPOCH "$ENV{SOURCE_DATE_EPOCH}")
else()
    unset(ICARION_SAVED_BUILD_EPOCH)
endif()
set(ENV{SOURCE_DATE_EPOCH} "${ICARION_BUILD_EPOCH}")
string(TIMESTAMP ICARION_BUILD_TIMESTAMP "%Y-%m-%dT%H:%M:%SZ" UTC)
if(DEFINED ICARION_SAVED_BUILD_EPOCH)
    set(ENV{SOURCE_DATE_EPOCH} "${ICARION_SAVED_BUILD_EPOCH}")
else()
    unset(ENV{SOURCE_DATE_EPOCH})
endif()
add_compile_definitions(
    ICARION_BUILD_TIMESTAMP="${ICARION_BUILD_TIMESTAMP}"
    ICARION_BUILD_EPOCH="${ICARION_BUILD_EPOCH}"
    ICARION_BUILD_EPOCH_ORIGIN="${ICARION_BUILD_EPOCH_ORIGIN}"
)
message(STATUS "Build identity epoch: ${ICARION_BUILD_EPOCH} (${ICARION_BUILD_EPOCH_ORIGIN})")
add_compile_definitions(GIT_HASH="${GIT_HASH}")
add_compile_definitions(
    ICARION_GIT_STATE="${ICARION_GIT_STATE}"
    ICARION_GIT_STATE_CAPTURE="configure_time"
    ICARION_BUILD_CONFIGURATION="$<CONFIG>"
    ICARION_CMAKE_GPU_ENABLED=$<BOOL:${USE_GPU_ACCEL}>
    ICARION_CMAKE_CORE_ONLY_ENABLED=$<BOOL:${ICARION_BUILD_CORE_ONLY}>
)
message(STATUS "Git commit hash: ${GIT_HASH}")

# ─────────────────────────────────────────────────────────────────────
# CMake Modules (Modular Configuration)
# ─────────────────────────────────────────────────────────────────────

include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/CompilerSettings.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/Dependencies.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/Targets.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/CUDAConfig.cmake)
include(GNUInstallDirs)

# ─────────────────────────────────────────────────────────────────────
# Global Include Paths
# ─────────────────────────────────────────────────────────────────────

include_directories(${PROJECT_SOURCE_DIR}/src)

# ─────────────────────────────────────────────────────────────────────
# Testing (must be at top level for CTest to work)
# ─────────────────────────────────────────────────────────────────────

if(ICARION_BUILD_TESTS)
    enable_testing()
endif()

# ─────────────────────────────────────────────────────────────────────
# Build Subdirectories
# ─────────────────────────────────────────────────────────────────────

add_subdirectory(src)
if(ICARION_BUILD_TESTS)
    add_subdirectory(tests)
endif()

# Install/package configuration is intentionally kept after all targets have
# been declared so CPack sees the complete install tree.
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/Packaging.cmake)

# ─────────────────────────────────────────────────────────────────────
# Build Summary
# ─────────────────────────────────────────────────────────────────────

message(STATUS "")
message(STATUS "========================================")
message(STATUS "ICARION v${PROJECT_VERSION} Configuration")
message(STATUS "========================================")
message(STATUS "Build type:        ${CMAKE_BUILD_TYPE}")
message(STATUS "Compiler:          ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
message(STATUS "C++ standard:      ${CMAKE_CXX_STANDARD}")
message(STATUS "Git commit:        ${GIT_HASH}")
message(STATUS "")
message(STATUS "Features:")
if(OpenMP_CXX_FOUND)
    message(STATUS "  OpenMP:          ${OpenMP_CXX_VERSION}")
else()
    message(STATUS "  OpenMP:          Not found")
endif()
if(USE_GPU_ACCEL)
    message(STATUS "  GPU (CUDA):      Enabled")
else()
    message(STATUS "  GPU (CUDA):      Disabled")
endif()
if(ICARION_BUILD_CORE_ONLY)
    message(STATUS "  Build mode:      Core-only")
else()
    message(STATUS "  Build mode:      Full")
endif()
message(STATUS "")
message(STATUS "Install prefix:    ${CMAKE_INSTALL_PREFIX}")
message(STATUS "========================================")
message(STATUS "")

# Native artifacts identify the compiled field subsystem, including dirty-source
# changes. This is a scoped source digest, not a complete executable attestation.
if(NOT ICARION_BUILD_CORE_ONLY)
    file(GLOB_RECURSE ICARION_NATIVE_ID_SOURCES CONFIGURE_DEPENDS
        "${CMAKE_SOURCE_DIR}/src/fieldsolver/*.cpp" "${CMAKE_SOURCE_DIR}/src/fieldsolver/*.h"
        "${CMAKE_SOURCE_DIR}/src/core/geometry/*.h")
    list(SORT ICARION_NATIVE_ID_SOURCES)
    set(ICARION_NATIVE_ID_TEXT "")
    foreach(ICARION_NATIVE_SOURCE IN LISTS ICARION_NATIVE_ID_SOURCES)
        file(SHA256 "${ICARION_NATIVE_SOURCE}" ICARION_NATIVE_ONE_HASH)
        file(RELATIVE_PATH ICARION_NATIVE_RELATIVE "${CMAKE_SOURCE_DIR}" "${ICARION_NATIVE_SOURCE}")
        string(APPEND ICARION_NATIVE_ID_TEXT "${ICARION_NATIVE_RELATIVE}:${ICARION_NATIVE_ONE_HASH}\n")
    endforeach()
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${ICARION_NATIVE_ID_SOURCES})
    string(SHA256 ICARION_NATIVE_SOURCE_DIGEST "${ICARION_NATIVE_ID_TEXT}")
    execute_process(COMMAND git rev-parse HEAD WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        OUTPUT_VARIABLE ICARION_NATIVE_FULL_COMMIT OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    configure_file("${CMAKE_SOURCE_DIR}/cmake/NativeFemBuildIdentity.h.in"
        "${CMAKE_BINARY_DIR}/generated/NativeFemBuildIdentity.h" @ONLY)
    target_include_directories(icarion_core PRIVATE "${CMAKE_BINARY_DIR}/generated")
endif()
