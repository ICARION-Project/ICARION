// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/core/FieldSolverTypes.h"

#include <string>

namespace ICARION::fieldsolver {

void write_rotational_symmetric_rz_hdf5(
    const std::string& path,
    const RotationalSymmetricFieldMap& field,
    const FieldMapMetadata* metadata = nullptr);

} // namespace ICARION::fieldsolver
