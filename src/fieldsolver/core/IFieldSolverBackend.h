// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/core/PreparedFieldProblem.h"

#include <memory>
#include <optional>
#include <string>

namespace ICARION::fieldsolver {

class ISolvedField {
public:
    virtual ~ISolvedField() = default;

    virtual const FieldMapMetadata& metadata() const = 0;
    virtual FieldArray sample_cartesian(const SolverGridSpec& grid) const = 0;
    virtual std::optional<RotationalSymmetricFieldMap> native_rotational_field() const = 0;
};

class IFieldSolverBackend {
public:
    virtual ~IFieldSolverBackend() = default;

    virtual std::string name() const = 0;
    virtual bool supports(const PreparedFieldProblem& problem) const = 0;
    virtual std::unique_ptr<ISolvedField> solve(const PreparedFieldProblem& problem) = 0;
};

} // namespace ICARION::fieldsolver
