// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricPoissonSolver.h"

#include "utils/constants.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace ICARION::fieldsolver::rotational_symmetric_fd {

RotationalSymmetricPoissonSolver::RotationalSymmetricPoissonSolver(GridRZ grid)
    : grid_(std::move(grid))
{
}

void RotationalSymmetricPoissonSolver::reset_potential(double value) {
    // Initialize the iterative solve field, then immediately restore pinned nodes.
    std::fill(grid_.phi.begin(), grid_.phi.end(), value);
    apply_dirichlet_values();
}

void RotationalSymmetricPoissonSolver::set_source_term(const std::vector<double>& rho) {
    // rho is stored on the same RZ nodes as phi.
    if (rho.size() != grid_.size()) {
        throw std::invalid_argument("Rotationally symmetric source term size mismatch");
    }
    grid_.rho = rho;
}

void RotationalSymmetricPoissonSolver::clear_source_term() {
    std::fill(grid_.rho.begin(), grid_.rho.end(), 0.0);
}

void RotationalSymmetricPoissonSolver::set_dirichlet_node(int i, int j, double potential_V) {
    // Dirichlet nodes are pinned after every SOR sweep.
    if (!grid_.valid_index(i, j)) {
        throw std::out_of_range("Rotationally symmetric Dirichlet node is outside the grid");
    }
    const std::size_t idx = grid_.index(i, j);
    grid_.dirichlet_mask[idx] = 1;
    grid_.dirichlet_values[idx] = potential_V;
    grid_.phi[idx] = potential_V;
}

void RotationalSymmetricPoissonSolver::set_radial_neumann_node(int i,
                                                               int j,
                                                               double normal_dphi_dn_V_per_m) {
    // Outward normal on r_max is +r, so the stored value is dphi/dr.
    if (!grid_.valid_index(i, j)) {
        throw std::out_of_range("Rotationally symmetric Neumann node is outside the grid");
    }
    if (i != grid_.Nr - 1) {
        throw std::invalid_argument("Rotationally symmetric radial Neumann boundary must be on r_max");
    }
    const std::size_t idx = grid_.index(i, j);
    if (!grid_.dirichlet_mask[idx]) {
        grid_.radial_neumann_mask[idx] = 1;
        grid_.radial_neumann_values[idx] = normal_dphi_dn_V_per_m;
    }
}

void RotationalSymmetricPoissonSolver::set_r_min_neumann_node(
    int j,
    double normal_dphi_dn_V_per_m) {
    // Outward domain normal on a physical r_min wall points in the -r direction.
    if (grid_.r_min <= 0.0) {
        throw std::invalid_argument("The symmetry axis cannot be assigned an r_min boundary condition");
    }
    if (!grid_.valid_index(0, j)) {
        throw std::out_of_range("Rotationally symmetric r_min Neumann node is outside the grid");
    }
    const std::size_t idx = grid_.index(0, j);
    if (!grid_.dirichlet_mask[idx]) {
        grid_.r_min_neumann_mask[idx] = 1;
        grid_.r_min_neumann_values[idx] = normal_dphi_dn_V_per_m;
    }
}

void RotationalSymmetricPoissonSolver::set_z_min_neumann_node(int i, double normal_dphi_dn_V_per_m) {
    // Outward normal on z_min is -z, so dphi/dz = -dphi/dn.
    if (!grid_.valid_index(i, 0)) {
        throw std::out_of_range("Rotationally symmetric z_min Neumann node is outside the grid");
    }
    const std::size_t idx = grid_.index(i, 0);
    if (!grid_.dirichlet_mask[idx]) {
        grid_.z_min_neumann_mask[idx] = 1;
        grid_.z_min_neumann_values[idx] = normal_dphi_dn_V_per_m;
    }
}

void RotationalSymmetricPoissonSolver::set_z_max_neumann_node(int i, double normal_dphi_dn_V_per_m) {
    // Outward normal on z_max is +z, so dphi/dz = dphi/dn.
    if (!grid_.valid_index(i, grid_.Nz - 1)) {
        throw std::out_of_range("Rotationally symmetric z_max Neumann node is outside the grid");
    }
    const std::size_t idx = grid_.index(i, grid_.Nz - 1);
    if (!grid_.dirichlet_mask[idx]) {
        grid_.z_max_neumann_mask[idx] = 1;
        grid_.z_max_neumann_values[idx] = normal_dphi_dn_V_per_m;
    }
}

void RotationalSymmetricPoissonSolver::add_floating_boundary(std::vector<FloatingNode> nodes,
                                                             double net_charge_C) {
    // Floating nodes are pinned like Dirichlet nodes, but their common value is updated during SOR.
    if (nodes.empty()) {
        throw std::invalid_argument("Floating-potential boundary has no unconstrained nodes");
    }
    for (const auto& node : nodes) {
        grid_.dirichlet_mask[node.boundary_idx] = 1;
        grid_.dirichlet_values[node.boundary_idx] = grid_.phi[node.boundary_idx];
    }
    floating_boundaries_.push_back(FloatingBoundary{std::move(nodes), net_charge_C});
}

std::vector<int> RotationalSymmetricPoissonSolver::radial_boundary_node_indices(
    std::optional<double> z_min_m,
    std::optional<double> z_max_m) const {
    // Adjacent segments use [z_min, z_max); the domain-ending segment owns the last node.
    const double lower = z_min_m.value_or(grid_.z_min);
    const double upper = z_max_m.value_or(grid_.z_max);
    const bool includes_domain_end = upper >= grid_.z_max;
    std::vector<int> indices;
    for (int j = 0; j < grid_.Nz; ++j) {
        const double z = grid_.z[static_cast<std::size_t>(j)];
        if (z >= lower && (z < upper || (includes_domain_end && z <= upper))) {
            indices.push_back(j);
        }
    }
    if (indices.empty()) {
        throw std::invalid_argument("Rotational boundary segment selects no grid nodes");
    }
    return indices;
}

std::vector<int> RotationalSymmetricPoissonSolver::axial_boundary_node_indices(
    std::optional<double> r_min_m,
    std::optional<double> r_max_m) const {
    // Radial segments use the same half-open ownership rule as axial segments.
    const double lower = r_min_m.value_or(grid_.r_min);
    const double upper = r_max_m.value_or(grid_.r_max);
    const bool includes_domain_end = upper >= grid_.r_max;
    std::vector<int> indices;
    for (int i = 0; i < grid_.Nr; ++i) {
        const double r = grid_.r[static_cast<std::size_t>(i)];
        if (r >= lower && (r < upper || (includes_domain_end && r <= upper))) {
            indices.push_back(i);
        }
    }
    if (indices.empty()) {
        throw std::invalid_argument("Rotational boundary segment selects no grid nodes");
    }
    return indices;
}

void RotationalSymmetricPoissonSolver::set_radial_dirichlet_boundary(
    double potential_V,
    std::optional<double> z_min_m,
    std::optional<double> z_max_m) {
    // Convert the physical axial interval to outer-wall nodes in one backend-local place.
    for (const int j : radial_boundary_node_indices(z_min_m, z_max_m)) {
        set_dirichlet_node(grid_.Nr - 1, j, potential_V);
    }
}

void RotationalSymmetricPoissonSolver::set_r_min_dirichlet_boundary(
    double potential_V,
    std::optional<double> z_min_m,
    std::optional<double> z_max_m) {
    if (grid_.r_min <= 0.0) {
        throw std::invalid_argument("The symmetry axis cannot be assigned an r_min boundary condition");
    }
    for (const int j : radial_boundary_node_indices(z_min_m, z_max_m)) {
        set_dirichlet_node(0, j, potential_V);
    }
}

void RotationalSymmetricPoissonSolver::set_radial_neumann_boundary(
    double normal_dphi_dn_V_per_m,
    std::optional<double> z_min_m,
    std::optional<double> z_max_m) {
    for (const int j : radial_boundary_node_indices(z_min_m, z_max_m)) {
        set_radial_neumann_node(grid_.Nr - 1, j, normal_dphi_dn_V_per_m);
    }
}

void RotationalSymmetricPoissonSolver::set_r_min_neumann_boundary(
    double normal_dphi_dn_V_per_m,
    std::optional<double> z_min_m,
    std::optional<double> z_max_m) {
    for (const int j : radial_boundary_node_indices(z_min_m, z_max_m)) {
        set_r_min_neumann_node(j, normal_dphi_dn_V_per_m);
    }
}

void RotationalSymmetricPoissonSolver::set_radial_floating_boundary(
    double net_charge_C,
    std::optional<double> z_min_m,
    std::optional<double> z_max_m) {
    // r_max floating electrodes use rotational surface weights, A/dr.
    std::vector<FloatingNode> nodes;
    const auto axial_indices = radial_boundary_node_indices(z_min_m, z_max_m);
    nodes.reserve(axial_indices.size());
    const int i = grid_.Nr - 1;
    const double area = TWO_PI * grid_.r[static_cast<std::size_t>(i)] * grid_.dz;
    for (const int j : axial_indices) {
        const std::size_t boundary_idx = grid_.index(i, j);
        if (grid_.dirichlet_mask[boundary_idx]) {
            continue;
        }
        nodes.push_back(FloatingNode{
            boundary_idx,
            grid_.index(i - 1, j),
            area / grid_.dr,
        });
    }
    add_floating_boundary(std::move(nodes), net_charge_C);
}

void RotationalSymmetricPoissonSolver::set_r_min_floating_boundary(
    double net_charge_C,
    std::optional<double> z_min_m,
    std::optional<double> z_max_m) {
    if (grid_.r_min <= 0.0) {
        throw std::invalid_argument("The symmetry axis cannot be a floating r_min boundary");
    }
    std::vector<FloatingNode> nodes;
    const auto axial_indices = radial_boundary_node_indices(z_min_m, z_max_m);
    nodes.reserve(axial_indices.size());
    const double area = TWO_PI * grid_.r_min * grid_.dz;
    for (const int j : axial_indices) {
        const std::size_t boundary_idx = grid_.index(0, j);
        if (grid_.dirichlet_mask[boundary_idx]) {
            continue;
        }
        nodes.push_back(FloatingNode{
            boundary_idx,
            grid_.index(1, j),
            area / grid_.dr,
        });
    }
    add_floating_boundary(std::move(nodes), net_charge_C);
}

void RotationalSymmetricPoissonSolver::set_z_min_dirichlet_boundary(
    double potential_V,
    std::optional<double> r_min_m,
    std::optional<double> r_max_m) {
    for (const int i : axial_boundary_node_indices(r_min_m, r_max_m)) {
        set_dirichlet_node(i, 0, potential_V);
    }
}

void RotationalSymmetricPoissonSolver::set_z_max_dirichlet_boundary(
    double potential_V,
    std::optional<double> r_min_m,
    std::optional<double> r_max_m) {
    for (const int i : axial_boundary_node_indices(r_min_m, r_max_m)) {
        set_dirichlet_node(i, grid_.Nz - 1, potential_V);
    }
}

void RotationalSymmetricPoissonSolver::set_z_min_neumann_boundary(
    double normal_dphi_dn_V_per_m,
    std::optional<double> r_min_m,
    std::optional<double> r_max_m) {
    for (const int i : axial_boundary_node_indices(r_min_m, r_max_m)) {
        set_z_min_neumann_node(i, normal_dphi_dn_V_per_m);
    }
}

void RotationalSymmetricPoissonSolver::set_z_max_neumann_boundary(
    double normal_dphi_dn_V_per_m,
    std::optional<double> r_min_m,
    std::optional<double> r_max_m) {
    for (const int i : axial_boundary_node_indices(r_min_m, r_max_m)) {
        set_z_max_neumann_node(i, normal_dphi_dn_V_per_m);
    }
}

void RotationalSymmetricPoissonSolver::set_z_min_floating_boundary(
    double net_charge_C,
    std::optional<double> r_min_m,
    std::optional<double> r_max_m) {
    // z_min floating electrodes use annular face weights, A/dz.
    std::vector<FloatingNode> nodes;
    const auto radial_indices = axial_boundary_node_indices(r_min_m, r_max_m);
    nodes.reserve(radial_indices.size());
    for (const int i : radial_indices) {
        const std::size_t boundary_idx = grid_.index(i, 0);
        if (grid_.dirichlet_mask[boundary_idx]) {
            continue;
        }
        const double r = grid_.r[static_cast<std::size_t>(i)];
        const double r_minus = std::max(grid_.r_min, r - 0.5 * grid_.dr);
        const double r_plus = r + 0.5 * grid_.dr;
        const double area = 0.5 * TWO_PI * (r_plus * r_plus - r_minus * r_minus);
        nodes.push_back(FloatingNode{
            boundary_idx,
            grid_.index(i, 1),
            area / grid_.dz,
        });
    }
    add_floating_boundary(std::move(nodes), net_charge_C);
}

void RotationalSymmetricPoissonSolver::set_z_max_floating_boundary(
    double net_charge_C,
    std::optional<double> r_min_m,
    std::optional<double> r_max_m) {
    // z_max is identical to z_min except for the adjacent interior plane.
    std::vector<FloatingNode> nodes;
    const auto radial_indices = axial_boundary_node_indices(r_min_m, r_max_m);
    nodes.reserve(radial_indices.size());
    for (const int i : radial_indices) {
        const std::size_t boundary_idx = grid_.index(i, grid_.Nz - 1);
        if (grid_.dirichlet_mask[boundary_idx]) {
            continue;
        }
        const double r = grid_.r[static_cast<std::size_t>(i)];
        const double r_minus = std::max(grid_.r_min, r - 0.5 * grid_.dr);
        const double r_plus = r + 0.5 * grid_.dr;
        const double area = 0.5 * TWO_PI * (r_plus * r_plus - r_minus * r_minus);
        nodes.push_back(FloatingNode{
            boundary_idx,
            grid_.index(i, grid_.Nz - 2),
            area / grid_.dz,
        });
    }
    add_floating_boundary(std::move(nodes), net_charge_C);
}

void RotationalSymmetricPoissonSolver::set_embedded_dirichlet_nodes(
    const std::vector<std::size_t>& node_indices,
    double potential_V) {
    // Embedded conductors are represented as pinned RZ grid nodes.
    if (node_indices.empty()) {
        throw std::invalid_argument("Embedded Dirichlet electrode selects no grid nodes");
    }
    for (const auto idx : node_indices) {
        if (idx >= grid_.size()) {
            throw std::out_of_range("Embedded Dirichlet electrode node is outside the grid");
        }
        const int i = static_cast<int>(idx % static_cast<std::size_t>(grid_.Nr));
        const int j = static_cast<int>(idx / static_cast<std::size_t>(grid_.Nr));
        set_dirichlet_node(i, j, potential_V);
    }
}

void RotationalSymmetricPoissonSolver::set_embedded_floating_nodes(
    const std::vector<std::size_t>& node_indices,
    double net_charge_C) {
    // Couple the conductor mask to every neighboring non-conductor node through face weights.
    if (node_indices.empty()) {
        throw std::invalid_argument("Embedded floating electrode selects no grid nodes");
    }
    std::vector<char> conductor(grid_.size(), 0);
    for (const auto idx : node_indices) {
        if (idx >= grid_.size()) {
            throw std::out_of_range("Embedded floating electrode node is outside the grid");
        }
        conductor[idx] = 1;
    }

    std::vector<FloatingNode> nodes;
    for (const auto idx : node_indices) {
        const int i = static_cast<int>(idx % static_cast<std::size_t>(grid_.Nr));
        const int j = static_cast<int>(idx / static_cast<std::size_t>(grid_.Nr));
        if (i == 0 && grid_.r_min <= 0.0) {
            continue;
        }

        auto add_neighbor = [&](int ni, int nj, double weight) {
            if (!grid_.valid_index(ni, nj)) {
                return;
            }
            const auto adjacent_idx = grid_.index(ni, nj);
            if (conductor[adjacent_idx] || weight <= 0.0) {
                return;
            }
            nodes.push_back(FloatingNode{idx, adjacent_idx, weight});
        };

        const double r = grid_.r[static_cast<std::size_t>(i)];
        if (i > 0) {
            const double r_face = std::max(grid_.r_min, r - 0.5 * grid_.dr);
            add_neighbor(i - 1, j, TWO_PI * r_face * grid_.dz / grid_.dr);
        }
        if (i < grid_.Nr - 1) {
            const double r_face = r + 0.5 * grid_.dr;
            add_neighbor(i + 1, j, TWO_PI * r_face * grid_.dz / grid_.dr);
        }
        const double r_minus = std::max(grid_.r_min, r - 0.5 * grid_.dr);
        const double r_plus = r + 0.5 * grid_.dr;
        const double axial_weight = 0.5 * TWO_PI * (r_plus * r_plus - r_minus * r_minus) / grid_.dz;
        if (j > 0) {
            add_neighbor(i, j - 1, axial_weight);
        }
        if (j < grid_.Nz - 1) {
            add_neighbor(i, j + 1, axial_weight);
        }
    }
    add_floating_boundary(std::move(nodes), net_charge_C);
}

void RotationalSymmetricPoissonSolver::set_outer_box_dirichlet(double potential_V) {
    // Outer box means both axial end planes and every physical radial wall.
    for (int i = 0; i < grid_.Nr; ++i) {
        set_dirichlet_node(i, 0, potential_V);
        set_dirichlet_node(i, grid_.Nz - 1, potential_V);
    }
    for (int j = 0; j < grid_.Nz; ++j) {
        set_dirichlet_node(grid_.Nr - 1, j, potential_V);
        if (grid_.r_min > 0.0) {
            set_dirichlet_node(0, j, potential_V);
        }
    }
}

void RotationalSymmetricPoissonSolver::apply_dirichlet_values() {
    // Re-pin prescribed potentials after each iterative update.
    for (std::size_t idx = 0; idx < grid_.size(); ++idx) {
        if (grid_.dirichlet_mask[idx]) {
            grid_.phi[idx] = grid_.dirichlet_values[idx];
        }
    }
}

void RotationalSymmetricPoissonSolver::apply_neumann_values() {
    // Enforce prescribed normal derivative using one-sided boundary updates.
    for (int j = 0; j < grid_.Nz; ++j) {
        if (grid_.r_min > 0.0) {
            const std::size_t rmin_idx = grid_.index(0, j);
            if (grid_.r_min_neumann_mask[rmin_idx] && !grid_.dirichlet_mask[rmin_idx]) {
                grid_.phi[rmin_idx] = grid_.phi[grid_.index(1, j)]
                                      + grid_.r_min_neumann_values[rmin_idx] * grid_.dr;
            }
        }

        const std::size_t idx = grid_.index(grid_.Nr - 1, j);
        if (grid_.radial_neumann_mask[idx] && !grid_.dirichlet_mask[idx]) {
            grid_.phi[idx] = grid_.phi[grid_.index(grid_.Nr - 2, j)]
                             + grid_.radial_neumann_values[idx] * grid_.dr;
        }
    }
    for (int i = 0; i < grid_.Nr; ++i) {
        const std::size_t zmin_idx = grid_.index(i, 0);
        if (grid_.z_min_neumann_mask[zmin_idx] && !grid_.dirichlet_mask[zmin_idx]) {
            grid_.phi[zmin_idx] = grid_.phi[grid_.index(i, 1)]
                                  + grid_.z_min_neumann_values[zmin_idx] * grid_.dz;
        }

        const std::size_t zmax_idx = grid_.index(i, grid_.Nz - 1);
        if (grid_.z_max_neumann_mask[zmax_idx] && !grid_.dirichlet_mask[zmax_idx]) {
            grid_.phi[zmax_idx] = grid_.phi[grid_.index(i, grid_.Nz - 2)]
                                  + grid_.z_max_neumann_values[zmax_idx] * grid_.dz;
        }
    }
}

void RotationalSymmetricPoissonSolver::apply_floating_potential_values(double eps0) {
    // Pick one equipotential value per floating electrode from the net-charge constraint.
    if (eps0 <= 0.0) {
        throw std::invalid_argument("Floating-potential update requires positive eps0");
    }
    for (const auto& boundary : floating_boundaries_) {
        double weighted_adjacent_sum = 0.0;
        double weight_sum = 0.0;
        for (const auto& node : boundary.nodes) {
            weighted_adjacent_sum += node.conductance_weight_m * grid_.phi[node.adjacent_idx];
            weight_sum += node.conductance_weight_m;
        }
        if (weight_sum <= 0.0) {
            throw std::runtime_error("Floating-potential boundary has invalid weights");
        }

        const double potential_V = (weighted_adjacent_sum + boundary.net_charge_C / eps0) / weight_sum;
        for (const auto& node : boundary.nodes) {
            grid_.phi[node.boundary_idx] = potential_V;
            grid_.dirichlet_values[node.boundary_idx] = potential_V;
        }
    }
}

double RotationalSymmetricPoissonSolver::update_node(int i, int j, double eps0) const {
    // Finite-volume cylindrical Laplacian for rotational symmetry.
    const double dr2 = grid_.dr * grid_.dr;
    const double dz2 = grid_.dz * grid_.dz;
    const double az = 1.0 / dz2;
    const std::size_t idx = grid_.index(i, j);

    if (i == 0 && grid_.r_min <= 0.0) {
        // Symmetry axis limit: (1/r)d/dr(r dphi/dr) -> 2*d2phi/dr2.
        const double ar_axis = 4.0 / dr2;
        const double denom = ar_axis + 2.0 * az;
        return (ar_axis * grid_.phi[grid_.index(1, j)]
                + az * (grid_.phi[grid_.index(0, j - 1)] + grid_.phi[grid_.index(0, j + 1)])
                + grid_.rho[idx] / eps0) / denom;
    }

    const double r = grid_.r[static_cast<std::size_t>(i)];
    // Away from the axis, use radial face areas at r +/- dr/2.
    const double r_plus = r + 0.5 * grid_.dr;
    const double r_minus = std::max(grid_.r_min, r - 0.5 * grid_.dr);
    const double ar_plus = r_plus / (r * dr2);
    const double ar_minus = r_minus / (r * dr2);
    const double denom = ar_plus + ar_minus + 2.0 * az;

    return (ar_plus * grid_.phi[grid_.index(i + 1, j)]
            + ar_minus * grid_.phi[grid_.index(i - 1, j)]
            + az * (grid_.phi[grid_.index(i, j - 1)] + grid_.phi[grid_.index(i, j + 1)])
            + grid_.rho[idx] / eps0) / denom;
}

SolveStats RotationalSymmetricPoissonSolver::solve_sor(double eps0,
                                                       double tolerance,
                                                       int max_iterations,
                                                       double omega) {
    if (eps0 <= 0.0 || tolerance <= 0.0 || max_iterations <= 0) {
        throw std::invalid_argument("Rotationally symmetric solver parameters are invalid");
    }
    if (omega <= 0.0 || omega >= 2.0) {
        throw std::invalid_argument("SOR omega must be in (0, 2)");
    }

    apply_dirichlet_values();
    apply_neumann_values();
    apply_floating_potential_values(eps0);
    apply_dirichlet_values();

    // Mean absolute update is used as a simple convergence monitor.
    SolveStats stats;
    double residual = 0.0;

    for (int iter = 1; iter <= max_iterations; ++iter) {
        // Update unconstrained nodes only; BCs are re-applied after each sweep.
        double delta_sum = 0.0;
        int updated = 0;

        const int i_start = grid_.r_min > 0.0 ? 1 : 0;
        for (int j = 1; j < grid_.Nz - 1; ++j) {
            for (int i = i_start; i < grid_.Nr - 1; ++i) {
                const std::size_t idx = grid_.index(i, j);
                if (grid_.dirichlet_mask[idx]) {
                    continue;
                }

                const double old_phi = grid_.phi[idx];
                const double gs_phi = update_node(i, j, eps0);
                const double new_phi = old_phi + omega * (gs_phi - old_phi);
                grid_.phi[idx] = new_phi;
                delta_sum += std::abs(new_phi - old_phi);
                ++updated;
            }
        }

        apply_neumann_values();
        apply_floating_potential_values(eps0);
        apply_dirichlet_values();

        residual = updated > 0 ? delta_sum / static_cast<double>(updated) : 0.0;
        stats.iterations = iter;
        stats.residual = residual;
        stats.converged = residual <= tolerance;
        if (stats.converged) {
            break;
        }
    }

    apply_neumann_values();
    apply_floating_potential_values(eps0);
    apply_dirichlet_values();
    // Report the actual interior discrete Poisson residual separately from the
    // historical potential-update stopping criterion (which has units of volts).
    for (int j = 1; j < grid_.Nz - 1; ++j) {
        for (int i = grid_.r_min > 0.0 ? 1 : 0; i < grid_.Nr - 1; ++i) {
            const auto idx = grid_.index(i, j);
            if (grid_.dirichlet_mask[idx]) continue;
            const double diagonal = (i == 0 ? 4.0 : 2.0) / (grid_.dr * grid_.dr)
                + 2.0 / (grid_.dz * grid_.dz);
            stats.maximum_pde_residual_V_per_m2 = std::max(stats.maximum_pde_residual_V_per_m2,
                std::abs(diagonal * (update_node(i, j, eps0) - grid_.phi[idx])));
        }
    }
    return stats;
}

void RotationalSymmetricPoissonSolver::compute_electric_field() {
    // Convert potential to cylindrical E components: E = -grad(phi).
    for (int j = 0; j < grid_.Nz; ++j) {
        for (int i = 0; i < grid_.Nr; ++i) {
            const std::size_t idx = grid_.index(i, j);

            double dphidr = 0.0;
            if (i == 0 && grid_.r_min <= 0.0) {
                dphidr = 0.0;
            } else if (i == 0) {
                dphidr = (grid_.phi[grid_.index(i + 1, j)] - grid_.phi[idx]) / grid_.dr;
            } else if (i == grid_.Nr - 1) {
                dphidr = (grid_.phi[idx] - grid_.phi[grid_.index(i - 1, j)]) / grid_.dr;
            } else {
                dphidr = (grid_.phi[grid_.index(i + 1, j)] - grid_.phi[grid_.index(i - 1, j)])
                         / (2.0 * grid_.dr);
            }

            double dphidz = 0.0;
            if (j == 0) {
                dphidz = (grid_.phi[grid_.index(i, j + 1)] - grid_.phi[idx]) / grid_.dz;
            } else if (j == grid_.Nz - 1) {
                dphidz = (grid_.phi[idx] - grid_.phi[grid_.index(i, j - 1)]) / grid_.dz;
            } else {
                dphidz = (grid_.phi[grid_.index(i, j + 1)] - grid_.phi[grid_.index(i, j - 1)])
                         / (2.0 * grid_.dz);
            }

            grid_.Er[idx] = -dphidr;
            grid_.Ez[idx] = -dphidz;
        }
    }
}

} // namespace ICARION::fieldsolver::rotational_symmetric_fd
