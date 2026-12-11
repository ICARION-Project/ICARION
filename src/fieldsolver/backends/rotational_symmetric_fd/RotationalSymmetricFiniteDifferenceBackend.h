// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/core/IFieldSolverBackend.h"

namespace ICARION::fieldsolver::rotational_symmetric_fd {

class RotationalSymmetricFiniteDifferenceBackend final : public IFieldSolverBackend {
public:
    std::string name() const override;
    bool supports(const PreparedFieldProblem& problem) const override;
    std::unique_ptr<ISolvedField> solve(const PreparedFieldProblem& problem) override;
};

} // namespace ICARION::fieldsolver::rotational_symmetric_fd
