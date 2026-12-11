// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/backends/rotational_symmetric_fd/GridRZ.h"

#include <cstddef>
#include <optional>
#include <vector>

namespace ICARION::fieldsolver::rotational_symmetric_fd {

struct SolveStats {
    int iterations = 0;
    double residual = 0.0;
    bool converged = false;
    double maximum_pde_residual_V_per_m2 = 0.0;
};

class RotationalSymmetricPoissonSolver {
public:
    explicit RotationalSymmetricPoissonSolver(GridRZ grid);

    GridRZ& grid() { return grid_; }
    const GridRZ& grid() const { return grid_; }

    void reset_potential(double value = 0.0);
    void set_source_term(const std::vector<double>& rho);
    void clear_source_term();

    void set_dirichlet_node(int i, int j, double potential_V);
    void set_radial_neumann_node(int i, int j, double normal_dphi_dn_V_per_m);
    void set_r_min_neumann_node(int j, double normal_dphi_dn_V_per_m);
    void set_z_min_neumann_node(int i, double normal_dphi_dn_V_per_m);
    void set_z_max_neumann_node(int i, double normal_dphi_dn_V_per_m);
    void set_radial_dirichlet_boundary(double potential_V,
                                       std::optional<double> z_min_m = std::nullopt,
                                       std::optional<double> z_max_m = std::nullopt);
    void set_r_min_dirichlet_boundary(double potential_V,
                                      std::optional<double> z_min_m = std::nullopt,
                                      std::optional<double> z_max_m = std::nullopt);
    void set_radial_neumann_boundary(double normal_dphi_dn_V_per_m,
                                     std::optional<double> z_min_m = std::nullopt,
                                     std::optional<double> z_max_m = std::nullopt);
    void set_r_min_neumann_boundary(double normal_dphi_dn_V_per_m,
                                    std::optional<double> z_min_m = std::nullopt,
                                    std::optional<double> z_max_m = std::nullopt);
    void set_radial_floating_boundary(double net_charge_C,
                                      std::optional<double> z_min_m = std::nullopt,
                                      std::optional<double> z_max_m = std::nullopt);
    void set_r_min_floating_boundary(double net_charge_C,
                                     std::optional<double> z_min_m = std::nullopt,
                                     std::optional<double> z_max_m = std::nullopt);
    void set_z_min_dirichlet_boundary(double potential_V,
                                      std::optional<double> r_min_m = std::nullopt,
                                      std::optional<double> r_max_m = std::nullopt);
    void set_z_max_dirichlet_boundary(double potential_V,
                                      std::optional<double> r_min_m = std::nullopt,
                                      std::optional<double> r_max_m = std::nullopt);
    void set_z_min_neumann_boundary(double normal_dphi_dn_V_per_m,
                                    std::optional<double> r_min_m = std::nullopt,
                                    std::optional<double> r_max_m = std::nullopt);
    void set_z_max_neumann_boundary(double normal_dphi_dn_V_per_m,
                                    std::optional<double> r_min_m = std::nullopt,
                                    std::optional<double> r_max_m = std::nullopt);
    void set_z_min_floating_boundary(double net_charge_C,
                                     std::optional<double> r_min_m = std::nullopt,
                                     std::optional<double> r_max_m = std::nullopt);
    void set_z_max_floating_boundary(double net_charge_C,
                                     std::optional<double> r_min_m = std::nullopt,
                                     std::optional<double> r_max_m = std::nullopt);
    void set_embedded_dirichlet_nodes(const std::vector<std::size_t>& node_indices,
                                      double potential_V);
    void set_embedded_floating_nodes(const std::vector<std::size_t>& node_indices,
                                     double net_charge_C);
    void set_outer_box_dirichlet(double potential_V);
    void apply_dirichlet_values();
    void apply_neumann_values();
    void apply_floating_potential_values(double eps0);

    SolveStats solve_sor(double eps0, double tolerance, int max_iterations, double omega = 1.8);
    void compute_electric_field();

private:
    struct FloatingNode {
        std::size_t boundary_idx = 0;
        std::size_t adjacent_idx = 0;
        double conductance_weight_m = 0.0;
    };

    struct FloatingBoundary {
        std::vector<FloatingNode> nodes;
        double net_charge_C = 0.0;
    };

    double update_node(int i, int j, double eps0) const;
    void add_floating_boundary(std::vector<FloatingNode> nodes, double net_charge_C);
    std::vector<int> radial_boundary_node_indices(std::optional<double> z_min_m,
                                                  std::optional<double> z_max_m) const;
    std::vector<int> axial_boundary_node_indices(std::optional<double> r_min_m,
                                                 std::optional<double> r_max_m) const;

    GridRZ grid_;
    std::vector<FloatingBoundary> floating_boundaries_;
};

} // namespace ICARION::fieldsolver::rotational_symmetric_fd
