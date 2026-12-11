# SPDX-License-Identifier: GPL-3.0-only
# SPDX-FileCopyrightText: 2026 Christoph Schaefer

# Physics test subdirectories
add_subdirectory(forces)
add_subdirectory(collisions)
add_subdirectory(reactions)
add_subdirectory(spacecharge)
if(NOT ICARION_BUILD_CORE_ONLY)
    add_subdirectory(fieldsolver)
endif()
