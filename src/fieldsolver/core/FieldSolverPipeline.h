// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/core/IFieldSolverBackend.h"

namespace ICARION::fieldsolver {

class FieldSolverPipeline {
public:
    explicit FieldSolverPipeline(IFieldSolverBackend& backend);

    FieldSolution run(const FieldSolverConfig& config) const;
    FieldSolution run_prepared(const PreparedFieldProblem& problem) const;
    FieldSolution run_prepared(const PreparedFieldProblem& problem, const SolverGridSpec& grid) const;
    std::unique_ptr<ISolvedField> solve_prepared(const PreparedFieldProblem& problem) const;

private:
    IFieldSolverBackend& backend_;
};

} // namespace ICARION::fieldsolver
