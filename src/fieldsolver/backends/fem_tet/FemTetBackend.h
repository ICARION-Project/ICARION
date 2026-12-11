// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/backends/fem_tet/TetMeshIO.h"
#include "fieldsolver/backends/fem_tet/TetP2.h"
#include "fieldsolver/core/IFieldSolverBackend.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace ICARION::fieldsolver::fem_tet {

struct TetPointEvaluation {
    double potential_V = 0.0;
    Vec3 electric_field_V_per_m;
    std::size_t tetrahedron_index = 0;
    bool valid = false;
};

// One cache per trajectory; never share it between concurrent queries.
struct TetQueryCache {
    std::uint64_t owner = 0;
    std::size_t tetrahedron_index = static_cast<std::size_t>(-1);
    std::size_t locality_hits = 0;
    std::size_t indexed_queries = 0;
    std::size_t tested_tetrahedra = 0;
};

// Discrete weak-form source: integral rho*N_i dV = charge_C*N_i(position_m).
// Callers supply only active sources in the vacuum mesh, in SI units.
struct TetPointCharge {
    Vec3 position_m;
    double charge_C = 0.0;
};

class ISolvedTetField : public ISolvedField {
public:
    virtual std::vector<TetPointEvaluation> sample_points(
        const std::vector<Vec3>& points) const = 0;
    // Evaluation in the solved, linearly faceted mesh. No extrapolation and no
    // full-mesh fallback. Mesh membership alone does not classify original CAD
    // solids; in particular a failed lookup does not identify a conductor.
    virtual TetPointEvaluation sample_point(const Vec3& point, TetQueryCache& cache) const = 0;
    // Geometry-only, bounded coverage certificate; no padded internal joins.
    // Optional contact metadata admits a rounded endpoint only under the
    // original native point rule AND an exact proof that the omitted suffix
    // is inside the declared physical conductor (not unsupported vacuum).
    virtual bool supports_segment(const Vec3& a, const Vec3& b,
                                  std::size_t last_cell = static_cast<std::size_t>(-1),
                                  const std::vector<std::array<double,4>>& contact_halfspaces = {}) const = 0;
    virtual const TetMesh& native_mesh() const = 0;
    virtual const std::vector<double>& native_potential() const = 0;
    virtual const TetP2Topology* native_p2_topology() const = 0;
};

// Reconstruct a sampler from retained solved coefficients, without solving.
std::unique_ptr<ISolvedTetField> restore_tet_field(TetMesh mesh, std::vector<double> potential_V,
                                                   int element_order,
                                                   std::size_t maximum_index_entries = 64000000);

class FemTetBackend : public IFieldSolverBackend {
public:
    std::string name() const override;
    bool supports(const PreparedFieldProblem& problem) const override;
    std::unique_ptr<ISolvedField> solve(const PreparedFieldProblem& problem) override;
    // P1 only for now. No self-force subtraction or Runtime particle coupling.
    std::unique_ptr<ISolvedField> solve_with_point_charges(
        const PreparedFieldProblem& problem, const std::vector<TetPointCharge>& sources);
};

// Reusable vacuum P1 reaction solve: Laplace(phi_reaction)=0 and
// phi_reaction=-phi_Coulomb on every fixed-potential boundary. The externally
// applied electrode field is not part of this incremental response.
struct FemReactionTimings {
    double locate_seconds = 0.0;
    double boundary_seconds = 0.0;
    double solve_seconds = 0.0;
    double sample_seconds = 0.0;
    std::size_t mesh_nodes = 0;
    std::size_t mesh_tets = 0;
    std::size_t boundary_nodes = 0;
    std::size_t free_dofs = 0;
};

class FemTetReactionSolver {
public:
    explicit FemTetReactionSolver(const PreparedFieldProblem& problem);
    ~FemTetReactionSolver();
    FemTetReactionSolver(const FemTetReactionSolver&) = delete;
    FemTetReactionSolver& operator=(const FemTetReactionSolver&) = delete;
    std::vector<Vec3> electric_fields(const std::vector<TetPointCharge>& sources,
                                     const std::vector<Vec3>& targets);
    // Reaction-only potential and field from the same solve. No singular direct
    // self potential or applied electrode potential is included.
    std::vector<TetPointEvaluation> sample_response(const std::vector<TetPointCharge>& sources,
                                                   const std::vector<Vec3>& targets);
    // Particle fields F_i/q_i from -d(1/2 sum q*phi_R)/dx_i, including
    // source dependence via an adjoint solve. Defined by continuity at q_i=0.
    std::vector<Vec3> energy_consistent_fields(const std::vector<TetPointCharge>& sources);
    const FemReactionTimings& last_timings() const;
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

void reset_tet_spatial_index_build_count_for_tests();
int tet_spatial_index_build_count_for_tests();

} // namespace ICARION::fieldsolver::fem_tet
