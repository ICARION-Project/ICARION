// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file GridFieldProvider.h
 * @brief Grid-based field provider using precomputed field arrays
 */
#pragma once

#include "IFieldProvider.h"
#include "core/config/types/FieldsConfig.h"
#include "core/physics/fields/fieldSampling.h"
#include "core/io/fieldArrayLoader.h"
#include "core/io/FieldSampleAbsorption.h"

#include <sstream>
#include <stdexcept>

// Convert between Vec3 and Vec3d
inline ICARION::fields::Vec3d to_Vec3d(const Vec3& v) {
    return ICARION::fields::Vec3d(v.x, v.y, v.z);
}

inline Vec3 from_Vec3d(const ICARION::fields::Vec3d& v) {
    return Vec3{v.x, v.y, v.z};
}

/**
 * @class GridFieldProvider
 * @brief Field provider using trilinear interpolation on regular 3D grid
 * 
 * Wraps precomputed electric field data from:
 * - FieldArray: Loaded from HDF5 files (BEM/FEM solver output)
 * - FieldServer snapshots: Live field updates (for adaptive meshes - Full build only)
 * 
 * Provides fast field evaluation via trilinear interpolation.
 * Suitable for static fields or slowly-varying time-dependent fields.
 */
class GridFieldProvider : public IFieldProvider {
public:
    /**
     * @brief Construct from FieldServer snapshot (for adaptive field updates - Full build only)
     * @param snapshot Pointer to FieldServer snapshot (must remain valid during usage)
     */
    GridFieldProvider(const ICARION::fields::FieldSnapshot* snapshot) 
        : snapshot_(snapshot), fld_(nullptr) {}

    /**
     * @brief Construct from preloaded FieldArray (most common usage)
     * @param fld Pointer to FieldArray with Ex, Ey, Ez data (must remain valid)
     */
    GridFieldProvider(
        const FieldArray* fld,
        ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy outside_grid_policy =
            ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error,
        FieldEvaluationMethod field_evaluation_method = FieldEvaluationMethod::StoredField)
        : snapshot_(nullptr), fld_(fld), outside_grid_policy_(outside_grid_policy),
          field_evaluation_method_(field_evaluation_method) {
        if (fld_) {
            validate_field_array_strict(*fld_);
            if (field_evaluation_method_ == FieldEvaluationMethod::TrilinearPhiGradient) {
                validate_potential_gradient_grid(*fld_);
            }
        }
    }

    /**
     * @brief Evaluate electric field at position using trilinear interpolation
     * @param pos Position [m] in simulation domain
     * @return Electric field E [V/m] interpolated from grid data
     * 
     * Interpolation steps:
     * 1. Find enclosing grid cell from position
     * 2. Compute fractional coordinates within cell
     * 3. Interpolate E-field from 8 surrounding grid points
     * 4. Return zero field if position is outside grid bounds
     */
    Vec3 get_E(const Vec3& pos) const override {
        if (snapshot_) {
            auto ed = ICARION::fields::sample_field(*snapshot_, to_Vec3d(pos));
            return from_Vec3d(ed);
        }
        if (fld_) {
            const auto result = interpolate_field_checked(*fld_, pos, field_evaluation_method_);
            if (!result.is_valid()) {
                if (outside_grid_policy_ == ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Absorb
                    && ICARION::is_absorbable_field_status(result.status))
                    throw ICARION::FieldSampleAbsorption(result.status, pos);
                if (result.status == FieldSampleStatus::OutsideGrid
                    && outside_grid_policy_
                           == ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Zero) {
                    return Vec3{0.0, 0.0, 0.0};
                }
                std::ostringstream message;
                message << "GridFieldProvider: field-array sample failed with status "
                        << static_cast<int>(result.status) << " at position ("
                        << pos.x << ", " << pos.y << ", " << pos.z << ")";
                throw std::runtime_error(message.str());
            }
            return result.electric_field;
        }
        return Vec3{0.0,0.0,0.0};
    }

    /**
     * @brief Get potential at position
     * @param pos Position [m]
     * @return Interpolated potential [V] from the optional FieldArray phi dataset.
     * Throws for invalid samples or a missing phi dataset. The configured zero
     * outside-grid policy applies outside the grid, but not to masked samples.
     */
    double get_phi(const Vec3& pos) const override {
        if (fld_) {
            const auto result = interpolate_field_checked(*fld_, pos, field_evaluation_method_);
            if (!result.is_valid()) {
                if (result.status == FieldSampleStatus::OutsideGrid
                    && outside_grid_policy_
                           == ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Zero) {
                    return 0.0;
                }
                throw std::runtime_error("GridFieldProvider: potential sample failed");
            }
            if (!result.potential.has_value()) {
                throw std::runtime_error("GridFieldProvider: field array has no potential dataset");
            }
            return *result.potential;
        }
        (void)pos;
        return 0.0;
    }

    /**
     * @brief Get underlying FieldArray (for GPU upload)
     * @return Pointer to FieldArray or nullptr if using FieldSnapshot
     * 
     * Used by GPU integration to extract field data for texture upload.
     * Returns nullptr if provider was constructed from FieldSnapshot.
     */
    const FieldArray* get_field_array() const {
        return fld_;
    }

private:
    const ICARION::fields::FieldSnapshot* snapshot_ = nullptr;  ///< Live field server snapshot (optional)
    const FieldArray* fld_ = nullptr;          ///< Preloaded field array (alternative source)
    ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy outside_grid_policy_ =
        ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error;
    FieldEvaluationMethod field_evaluation_method_ = FieldEvaluationMethod::StoredField;
};
