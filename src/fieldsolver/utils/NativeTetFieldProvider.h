// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "IFieldProvider.h"
#include "fieldsolver/io/NativeTetFieldArtifact.h"

namespace ICARION::fieldsolver {
enum class NativeFieldStatus {
    ValidVacuum,
    PhysicalBoundary,
    InsideConductor,
    OutsideReferenceBox,
    VacuumOutsideMesh,
    InvalidPosition,
    InvalidData
};
struct NativeFieldSample {
    NativeFieldStatus status = NativeFieldStatus::InvalidData;
    fem_tet::TetPointEvaluation value;
    geometry::PhysicalPoint physical;
};
// The caller owns each locality cache. Immutable provider/mesh may be shared.
// Field validity and physical contact are deliberately separate APIs.
class NativeTetFieldProvider final : public IFieldProvider {
  public:
    explicit NativeTetFieldProvider(LoadedNativeTetField field);
    explicit NativeTetFieldProvider(const std::filesystem::path& path,
                                    const NativeTetLoadLimits& limits = {});
    NativeFieldSample sample_checked(const Vec3& p, fem_tet::TetQueryCache& cache) const;
    Vec3 get_E(const Vec3& p) const override;
    Vec3 get_E_for_trajectory(const Vec3& p, double t, std::size_t id) const override;
    std::shared_ptr<const geometry::IConductorGeometry> conductor_geometry() const override {
        return loaded_.physical_geometry;
    }
    void validate_contact_approach(const Vec3& a, const Vec3& b) const override;
    double get_phi(const Vec3& p) const override;
    const NativePhysicalGeometry& physical_geometry() const {
        return *loaded_.physical_geometry;
    }
    const LoadedNativeTetField& loaded() const {
        return loaded_;
    }
    static const char* status_name(NativeFieldStatus status);

  private:
    NativeFieldSample require_sample(const Vec3& p, fem_tet::TetQueryCache& cache) const;
    LoadedNativeTetField loaded_;
};
} // namespace ICARION::fieldsolver
