# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
# SHA256 hash utility tests

add_executable(test_hash test_hash.cpp)
target_link_libraries(test_hash PRIVATE icarion_core Catch2::Catch2WithMain)
target_include_directories(test_hash PRIVATE ${CMAKE_SOURCE_DIR}/src)

add_test(NAME test_hash COMMAND test_hash)

add_executable(test_user_annotation test_user_annotation.cpp)
target_link_libraries(test_user_annotation PRIVATE icarion_core Catch2::Catch2WithMain)
target_include_directories(test_user_annotation PRIVATE ${CMAKE_SOURCE_DIR}/src)
add_test(NAME UserAnnotation COMMAND test_user_annotation)

add_executable(logger_probe logger_probe.cpp)
target_link_libraries(logger_probe PRIVATE icarion_core)
target_include_directories(logger_probe PRIVATE ${CMAKE_SOURCE_DIR}/src)
add_test(NAME JsonLogging
    COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/test_json_logging.py
        --probe $<TARGET_FILE:logger_probe>
        --main $<TARGET_FILE:icarion_main>
        --source ${CMAKE_SOURCE_DIR})
