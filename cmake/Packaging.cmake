# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
# =====================================================================
# ICARION - Install and package configuration
# =====================================================================

set(ICARION_INSTALL_DATADIR "${CMAKE_INSTALL_DATADIR}/icarion"
    CACHE PATH "Install directory for ICARION examples, schemas, and runtime data")

install(DIRECTORY "${CMAKE_SOURCE_DIR}/data"
        DESTINATION "${ICARION_INSTALL_DATADIR}"
        COMPONENT runtime
        PATTERN "jobs" EXCLUDE
        PATTERN "precomputed_lr1264" EXCLUDE
        PATTERN "*.Zone.Identifier" EXCLUDE
        PATTERN "*:Zone.Identifier" EXCLUDE)

install(DIRECTORY "${CMAKE_SOURCE_DIR}/examples"
        DESTINATION "${ICARION_INSTALL_DATADIR}"
        COMPONENT examples
        PATTERN "results" EXCLUDE
        PATTERN "*.h5" EXCLUDE
        PATTERN "__pycache__" EXCLUDE)

install(DIRECTORY "${CMAKE_SOURCE_DIR}/schema"
        DESTINATION "${ICARION_INSTALL_DATADIR}"
        COMPONENT runtime
        PATTERN "__pycache__" EXCLUDE)

install(DIRECTORY "${CMAKE_SOURCE_DIR}/analysis"
        DESTINATION "${ICARION_INSTALL_DATADIR}"
        COMPONENT runtime
        PATTERN "__pycache__" EXCLUDE
        PATTERN "output" EXCLUDE
        PATTERN "ccs_scaling" EXCLUDE
        PATTERN "initial_velocity_sensitivity" EXCLUDE
        PATTERN "initial_velocity_sensitivity_denseEN" EXCLUDE
        PATTERN "length_scaling" EXCLUDE
        PATTERN "mass_scaling" EXCLUDE
        PATTERN "variance_diagnostics" EXCLUDE)

install(FILES "${CMAKE_SOURCE_DIR}/requirements-analysis.txt"
        DESTINATION "${ICARION_INSTALL_DATADIR}"
        COMPONENT runtime)

if(NOT ICARION_BUILD_CORE_ONLY)
    install(PROGRAMS "${CMAKE_SOURCE_DIR}/tools/fieldsolver_replay.py"
            DESTINATION "${ICARION_INSTALL_DATADIR}/tools"
            COMPONENT runtime)
    install(PROGRAMS "${CMAKE_SOURCE_DIR}/tools/fieldsolver_geometry_build.py"
            DESTINATION "${ICARION_INSTALL_DATADIR}/tools"
            COMPONENT runtime)
    install(PROGRAMS "${CMAKE_SOURCE_DIR}/tools/fieldsolver_geometry_build.py"
            DESTINATION "${CMAKE_INSTALL_BINDIR}"
            RENAME "icarion-fieldsolver-geometry-build"
            COMPONENT runtime)
    install(FILES "${CMAKE_SOURCE_DIR}/requirements-fieldsolver-geometry.txt"
            DESTINATION "${ICARION_INSTALL_DATADIR}"
            COMPONENT runtime)
    if(WIN32)
        install(PROGRAMS "${CMAKE_SOURCE_DIR}/packaging/windows/icarion-fieldsolver-geometry-build.bat"
                DESTINATION "${CMAKE_INSTALL_BINDIR}"
                COMPONENT runtime)
    endif()
endif()

# Keep technical and RTD Markdown siblings so their relative links survive installation.
install(DIRECTORY "${CMAKE_SOURCE_DIR}/docs" "${CMAKE_SOURCE_DIR}/rtd"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}"
        COMPONENT docs
        FILES_MATCHING
        PATTERN "*.md"
        PATTERN "*.png"
        PATTERN "*.jpg"
        PATTERN "*.jpeg"
        PATTERN "*.svg"
        PATTERN "*.gif"
        PATTERN "*.webp"
        PATTERN "*.pdf"
        PATTERN "_build" EXCLUDE
        PATTERN "site" EXCLUDE
        PATTERN ".cache" EXCLUDE
        PATTERN "__pycache__" EXCLUDE)

install(FILES
        "${CMAKE_SOURCE_DIR}/README.md"
        "${CMAKE_SOURCE_DIR}/CHANGELOG.md"
        "${CMAKE_SOURCE_DIR}/LICENSE"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}"
        COMPONENT docs)


# Public reference pages outside docs/ and rtd/ retain source-relative paths.
install(FILES "${CMAKE_SOURCE_DIR}/analysis/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/analysis" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/examples/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/examples" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/examples/fieldsolver/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/examples/fieldsolver" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/examples/fieldsolver/einzel_lens/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/examples/fieldsolver/einzel_lens" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/examples/fieldsolver/end_to_end/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/examples/fieldsolver/end_to_end" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/examples/fieldsolver/fem_reaction/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/examples/fieldsolver/fem_reaction" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/examples/fieldsolver/native_tet/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/examples/fieldsolver/native_tet" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/schema/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/schema" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/tests/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/tests" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/tools/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/tools" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/validation/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/validation" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/validation/scripts/README.md"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/validation/scripts" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/examples/fieldsolver/einzel_lens/figures/03_focusing.png"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/examples/fieldsolver/einzel_lens/figures" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/examples/fieldsolver/einzel_lens/figures/02_trajectories.png"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/examples/fieldsolver/einzel_lens/figures" COMPONENT docs)
install(FILES "${CMAKE_SOURCE_DIR}/examples/fieldsolver/einzel_lens/figures/01_potential.png"
        DESTINATION "${CMAKE_INSTALL_DOCDIR}/examples/fieldsolver/einzel_lens/figures" COMPONENT docs)

if(UNIX AND NOT APPLE)
    install(PROGRAMS "${CMAKE_SOURCE_DIR}/packaging/linux/ICARION-Launcher.sh"
            DESTINATION "${CMAKE_INSTALL_BINDIR}"
            RENAME "icarion-launcher"
            COMPONENT runtime)
endif()

set(CPACK_PACKAGE_NAME "icarion")
set(CPACK_PACKAGE_VENDOR "ICARION Project")
set(CPACK_PACKAGE_CONTACT "ICARION Project")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY
    "Ion Collision And Reaction IntegratiON simulation framework")
set(CPACK_PACKAGE_HOMEPAGE_URL "https://github.com/ICARION-Project/ICARION")
set(CPACK_PACKAGE_VERSION "${PROJECT_VERSION}")
set(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_SOURCE_DIR}/LICENSE")
set(CPACK_RESOURCE_FILE_README "${CMAKE_SOURCE_DIR}/README.md")
set(CPACK_PACKAGE_CHECKSUM SHA256)
set(CPACK_STRIP_FILES TRUE)

set(CPACK_GENERATOR "TGZ")
if(UNIX AND NOT APPLE)
    list(APPEND CPACK_GENERATOR "DEB")
    set(CPACK_DEBIAN_PACKAGE_SECTION "science")
    set(CPACK_DEBIAN_PACKAGE_PRIORITY "optional")
    set(CPACK_DEBIAN_PACKAGE_SHLIBDEPS ON)
    set(CPACK_DEBIAN_FILE_NAME DEB-DEFAULT)
endif()

# Source archives omit local build/output and internal maintainer evidence.
set(CPACK_SOURCE_GENERATOR "TGZ")
set(CPACK_SOURCE_IGNORE_FILES
    "/[.]git($|/)" "/build[^/]*/" "/site/" "/__pycache__/" "[.]pyc$"
    "[.]Zone[.]Identifier$" "/tmp/" "/validation/runs/" "/validation/audits/"
    "/validation/results/" "/validation/published/" "/validation/logs/"
    "/analysis/output/" "/validation/scripts/configs/"
    "/validation/validation/" "/validation/scripts/validation/" "/validation/scripts/results/"
    "/validation/scripts/(create_(simple_spectra|fticr_spectrum|orbitrap_spectrum|tof_spectrum)|generate_all_spectra)[.]py$"
    "/validation/scripts/instrumentation/quadrupole/plot_quad_stability[.]py$"
    "/data/jobs/" "/data/precomputed_lr1264/"
    "/examples/.*[.]h5$" "[.]log$" "~$")

include(CPack)
