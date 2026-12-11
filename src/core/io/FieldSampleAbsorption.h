// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "core/io/fieldArrayLoader.h"
#include "core/types/Vec3.h"
#include <stdexcept>

namespace ICARION {

// Numerical field support ended during a trajectory stage. This is not a
// physical conductor contact or a certificate of the boundary crossing point.
inline bool is_absorbable_field_status(FieldSampleStatus status) {
    return status == FieldSampleStatus::OutsideGrid || status == FieldSampleStatus::InvalidMask;
}

class FieldSampleAbsorption final : public std::runtime_error {
public:
    FieldSampleAbsorption(FieldSampleStatus status, const Vec3& ion_position)
        : std::runtime_error("ion reached numerical field-array boundary"),
          status_(status), ion_position_(ion_position) {
        if (!is_absorbable_field_status(status))
            throw std::invalid_argument("field status cannot terminate an ion");
    }
    FieldSampleStatus status() const noexcept { return status_; }
    const Vec3& ion_position() const noexcept { return ion_position_; }

private:
    FieldSampleStatus status_;
    Vec3 ion_position_;
};

} // namespace ICARION
