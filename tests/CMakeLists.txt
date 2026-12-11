# SPDX-License-Identifier: GPL-3.0-only
# SPDX-FileCopyrightText: 2026 Christoph Schaefer

# Enable testing
enable_testing()

# One interpreter for test subprocesses; honors an explicit Python3_EXECUTABLE.
find_package(Python3 COMPONENTS Interpreter REQUIRED)

# Find Catch2
find_package(Catch2 3 REQUIRED)

# Opt-in source data for tests; independent of build depth and working directory.
add_library(icarion_test_data INTERFACE)
target_compile_definitions(icarion_test_data INTERFACE
    "ICARION_TEST_DATA_DIR=\"${CMAKE_SOURCE_DIR}/data\""
)

# Add test subdirectories
add_subdirectory(unit)
add_subdirectory(config)
add_subdirectory(io)
add_subdirectory(utils)
add_subdirectory(physics)
add_subdirectory(integrator)
add_subdirectory(integration)
add_subdirectory(instruments)

# GPU tests (if GPU acceleration enabled)
if(USE_GPU_ACCEL)
    add_subdirectory(gpu)
endif()
