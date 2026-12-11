// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "core/io/fieldArrayLoader.h"
#include "fieldsolver/backends/rotational_symmetric_fd/GridRZ.h"
#include "fieldsolver/core/FieldSolverTypes.h"
#include "fieldsolver/core/PreparedFieldProblem.h"

namespace ICARION::fieldsolver::rotational_symmetric_fd {

void mark_embedded_rz_conductors(RotationalSymmetricFieldMap& field,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes);

FieldArray sample_cartesian_field_array(const GridRZ& rz_grid, const SolverGridSpec& output_grid,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes = {});

} // namespace ICARION::fieldsolver::rotational_symmetric_fd
