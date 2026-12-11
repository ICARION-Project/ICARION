// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricFiniteDifferenceBackend.h"

#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricFieldSampler.h"
#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricPoissonSolver.h"
#include "utils/constants.h"

#include <algorithm>
#include <memory>
#include <sstream>
#include <stdexcept>

namespace ICARION::fieldsolver::rotational_symmetric_fd {
namespace {

class SolvedRotationalField final : public ISolvedField {
public:
    SolvedRotationalField(FieldMapMetadata metadata, RotationalSymmetricFieldMap field,
        std::vector<PreparedRotationalEmbeddedElectrode> electrodes)
        : metadata_(std::move(metadata)), field_(std::move(field)), electrodes_(std::move(electrodes)) {
        rotational_symmetric_fd::mark_embedded_rz_conductors(field_, electrodes_);
    }

    const FieldMapMetadata& metadata() const override {
        return metadata_;
    }

    FieldArray sample_cartesian(const SolverGridSpec& grid) const override {
        GridRZ rz_grid(field_.nr,
                       field_.nz,
                       field_.r_m.front(),
                       field_.r_m.back(),
                       field_.z_m.front(),
                       field_.z_m.back());
        rz_grid.phi = field_.potential_V;
        rz_grid.Er = field_.electric_r_V_per_m;
        rz_grid.Ez = field_.electric_z_V_per_m;
        return sample_cartesian_field_array(rz_grid, grid, electrodes_);
    }

    std::optional<RotationalSymmetricFieldMap> native_rotational_field() const override {
        return field_;
    }

private:
    FieldMapMetadata metadata_;
    RotationalSymmetricFieldMap field_;
    std::vector<PreparedRotationalEmbeddedElectrode> electrodes_;
};

bool supports_boundary_condition(const PreparedBoundaryCondition& condition) {
    if (condition.kind == BoundaryConditionKind::Dirichlet) {
        return condition.region == BoundaryRegion::RMin || condition.region == BoundaryRegion::RMax
               || condition.region == BoundaryRegion::ZMin || condition.region == BoundaryRegion::ZMax
               || condition.region == BoundaryRegion::Embedded || condition.region == BoundaryRegion::OuterBox;
    }
    if (condition.kind == BoundaryConditionKind::Neumann) {
        return condition.region == BoundaryRegion::RMin || condition.region == BoundaryRegion::RMax
               || condition.region == BoundaryRegion::ZMin || condition.region == BoundaryRegion::ZMax;
    }
    if (condition.kind == BoundaryConditionKind::FloatingPotential) {
        return condition.region == BoundaryRegion::RMin || condition.region == BoundaryRegion::RMax
               || condition.region == BoundaryRegion::ZMin || condition.region == BoundaryRegion::ZMax
               || condition.region == BoundaryRegion::Embedded;
    }
    return false;
}

const PreparedRotationalEmbeddedElectrode& find_embedded_electrode(
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes,
    const std::string& id) {
    const auto it = std::find_if(electrodes.begin(), electrodes.end(), [&](const auto& electrode) {
        return electrode.id == id;
    });
    if (it == electrodes.end()) {
        throw std::invalid_argument("Unknown embedded rotational FieldSolver electrode: " + id);
    }
    return *it;
}

std::vector<std::size_t> embedded_node_indices(
    const GridRZ& grid,
    const PreparedRotationalEmbeddedElectrode& electrode) {
    // Volume primitives become conductor masks on the backend-local RZ grid.
    std::vector<std::size_t> indices;
    std::vector<char> radial_lines(static_cast<std::size_t>(grid.Nr), 0);
    std::vector<char> axial_lines(static_cast<std::size_t>(grid.Nz), 0);
    for (int j = 0; j < grid.Nz; ++j) {
        const double z = grid.z[static_cast<std::size_t>(j)];
        if (z < electrode.z_min_m || z > electrode.z_max_m) {
            continue;
        }
        for (int i = 0; i < grid.Nr; ++i) {
            const double r = grid.r[static_cast<std::size_t>(i)];
            if (r >= electrode.r_min_m && r <= electrode.r_max_m) {
                indices.push_back(grid.index(i, j));
                radial_lines[static_cast<std::size_t>(i)] = 1;
                axial_lines[static_cast<std::size_t>(j)] = 1;
            }
        }
    }
    if (indices.empty()) {
        throw std::invalid_argument(
            "Embedded rotational FieldSolver electrode '" + electrode.id
            + "' selects no grid nodes; refine the FD grid or enlarge the primitive");
    }
    const auto radial_count = static_cast<int>(std::count(radial_lines.begin(), radial_lines.end(), 1));
    const auto axial_count = static_cast<int>(std::count(axial_lines.begin(), axial_lines.end(), 1));
    const int min_axial_count = electrode.kind == RotationalEmbeddedPrimitiveKind::Disk ? 1 : 2;
    if (radial_count < 2 || axial_count < min_axial_count) {
        std::ostringstream oss;
        oss << "Embedded rotational FieldSolver electrode '" << electrode.id
            << "' is under-resolved on the FD grid; selected radial lines="
            << radial_count << ", axial lines=" << axial_count;
        throw std::invalid_argument(oss.str());
    }
    return indices;
}

void apply_dirichlet_boundary(RotationalSymmetricPoissonSolver& solver, const PreparedBoundaryCondition& condition) {
    // Prepared boundary regions avoid backend-local string parsing.
    if (condition.region == BoundaryRegion::RMin) {
        solver.set_r_min_dirichlet_boundary(
            condition.potential_V, condition.z_min_m, condition.z_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::RMax) {
        solver.set_radial_dirichlet_boundary(
            condition.potential_V, condition.z_min_m, condition.z_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::ZMin) {
        solver.set_z_min_dirichlet_boundary(
            condition.potential_V, condition.r_min_m, condition.r_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::ZMax) {
        solver.set_z_max_dirichlet_boundary(
            condition.potential_V, condition.r_min_m, condition.r_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::OuterBox) {
        solver.set_outer_box_dirichlet(condition.potential_V);
        return;
    }
    throw std::invalid_argument("Unsupported rotationally symmetric Dirichlet boundary region");
}

void apply_neumann_boundary(RotationalSymmetricPoissonSolver& solver, const PreparedBoundaryCondition& condition) {
    // Apply outward-normal dphi/dn values on supported physical boundaries.
    if (condition.region == BoundaryRegion::RMin) {
        solver.set_r_min_neumann_boundary(
            condition.normal_dphi_dn_V_per_m, condition.z_min_m, condition.z_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::RMax) {
        solver.set_radial_neumann_boundary(
            condition.normal_dphi_dn_V_per_m, condition.z_min_m, condition.z_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::ZMin) {
        solver.set_z_min_neumann_boundary(
            condition.normal_dphi_dn_V_per_m, condition.r_min_m, condition.r_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::ZMax) {
        solver.set_z_max_neumann_boundary(
            condition.normal_dphi_dn_V_per_m, condition.r_min_m, condition.r_max_m);
        return;
    }
    throw std::invalid_argument("Unsupported rotationally symmetric Neumann boundary region");
}

void apply_floating_boundary(RotationalSymmetricPoissonSolver& solver,
                             const PreparedBoundaryCondition& condition) {
    // Floating boundaries are equipotential; the solver updates their value from the charge constraint.
    if (condition.region == BoundaryRegion::RMin) {
        solver.set_r_min_floating_boundary(
            condition.floating_net_charge_C, condition.z_min_m, condition.z_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::RMax) {
        solver.set_radial_floating_boundary(
            condition.floating_net_charge_C, condition.z_min_m, condition.z_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::ZMin) {
        solver.set_z_min_floating_boundary(
            condition.floating_net_charge_C, condition.r_min_m, condition.r_max_m);
        return;
    }
    if (condition.region == BoundaryRegion::ZMax) {
        solver.set_z_max_floating_boundary(
            condition.floating_net_charge_C, condition.r_min_m, condition.r_max_m);
        return;
    }
    throw std::invalid_argument("Unsupported rotationally symmetric floating-potential boundary region");
}

void apply_embedded_boundary(
    RotationalSymmetricPoissonSolver& solver,
    const PreparedBoundaryCondition& condition,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes) {
    const auto& electrode = find_embedded_electrode(electrodes, condition.embedded_id);
    const auto nodes = embedded_node_indices(solver.grid(), electrode);
    if (condition.kind == BoundaryConditionKind::Dirichlet) {
        solver.set_embedded_dirichlet_nodes(nodes, condition.potential_V);
        return;
    }
    if (condition.kind == BoundaryConditionKind::FloatingPotential) {
        solver.set_embedded_floating_nodes(nodes, condition.floating_net_charge_C);
        return;
    }
    throw std::invalid_argument("Embedded rotational FieldSolver electrodes do not support this BC type");
}

void apply_boundaries(
    RotationalSymmetricPoissonSolver& solver,
    const std::vector<PreparedBoundaryCondition>& boundaries,
    const std::vector<PreparedRotationalEmbeddedElectrode>& embedded_electrodes) {
    // Apply only numerical BCs here; config and target-name validation already happened upstream.
    for (const auto& condition : boundaries) {
        if (condition.region == BoundaryRegion::Embedded) {
            apply_embedded_boundary(solver, condition, embedded_electrodes);
            continue;
        }
        switch (condition.kind) {
            case BoundaryConditionKind::Dirichlet:
                apply_dirichlet_boundary(solver, condition);
                break;
            case BoundaryConditionKind::Neumann:
                apply_neumann_boundary(solver, condition);
                break;
            case BoundaryConditionKind::FloatingPotential:
                apply_floating_boundary(solver, condition);
                break;
        }
    }
}

} // namespace

std::string RotationalSymmetricFiniteDifferenceBackend::name() const {
    return "rotational_symmetric_fd";
}

bool RotationalSymmetricFiniteDifferenceBackend::supports(const PreparedFieldProblem& problem) const {
    // This backend accepts only prepared rotational FD problems with supported numerical BCs.
    return problem.backend == FieldSolverBackendKind::RotationalSymmetricFD
           && problem.geometry == GeometryKind::RotationalSymmetric
           && problem.is_valid()
           && std::all_of(problem.boundaries.begin(), problem.boundaries.end(), supports_boundary_condition);
}

std::unique_ptr<ISolvedField> RotationalSymmetricFiniteDifferenceBackend::solve(const PreparedFieldProblem& problem) {
    if (!supports(problem)) {
        throw std::invalid_argument("Rotationally symmetric finite-difference backend does not support this problem");
    }

    const auto& domain = problem.rotational_domain;
    // Build the backend-local numerical grid from the already prepared RZ domain.
    GridRZ grid(domain.r_nodes, domain.z_nodes, domain.r_min_m, domain.r_max_m, domain.z_min_m, domain.z_max_m);
    RotationalSymmetricPoissonSolver solver(std::move(grid));
    // Boundary application is numerical only; names and config validation happened upstream.
    apply_boundaries(solver, problem.boundaries, problem.rotational_embedded_electrodes);
    solver.clear_source_term();
    solver.reset_potential(0.0);

    // Solve the prepared RZ problem once. Cartesian outputs are sampled later from the solved state.
    const auto stats = solver.solve_sor(EPSILON_0,
                                        problem.numerics.tolerance,
                                        problem.numerics.max_iterations,
                                        problem.numerics.relaxation);
    if (!stats.converged) {
        std::ostringstream oss;
        oss << "Rotationally symmetric finite-difference solve did not converge after "
            << stats.iterations << " iterations; residual=" << stats.residual;
        throw std::runtime_error(oss.str());
    }
    solver.compute_electric_field();

    FieldMapMetadata metadata;
    metadata.source_backend = name();
    metadata.solver_algorithm = "sor";
    metadata.solver_converged = 1;
    metadata.geometry_kind = "rotational_symmetric";
    metadata.solver_tolerance = problem.numerics.tolerance;
    metadata.solver_max_iterations = problem.numerics.max_iterations;
    metadata.solver_relaxation = problem.numerics.relaxation;
    metadata.solver_iterations = stats.iterations;
    metadata.solver_mean_potential_update_V = stats.residual;
    metadata.solver_maximum_pde_residual_V_per_m2 = stats.maximum_pde_residual_V_per_m2;
    RotationalSymmetricFieldMap rz_field{
        solver.grid().Nr,
        solver.grid().Nz,
        solver.grid().r,
        solver.grid().z,
        solver.grid().phi,
        solver.grid().Er,
        solver.grid().Ez,
        {},
    };
    return std::make_unique<SolvedRotationalField>(std::move(metadata), std::move(rz_field),
        problem.rotational_embedded_electrodes);
}

} // namespace ICARION::fieldsolver::rotational_symmetric_fd
