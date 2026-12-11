// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "poissonSolver.h"
#include "core/log/Logger.h"
#include <cmath>
#include <iostream>
#include <algorithm>
#include <numeric>

PoissonSolver::PoissonSolver(Grid3D& grid)
    : m_grid(grid)
{
    m_rho.resize(grid.size(), 0.0);
}

void PoissonSolver::setBoundaryConditions(const BoundaryConditions& bc) {
    if (bc.type != BoundaryConditions::Type::Dirichlet || !std::isfinite(bc.value))
        throw std::invalid_argument("CPU space-charge Poisson supports Dirichlet boundaries only");
    m_bc = bc;
    for (int k = 0; k < m_grid.Nz; ++k)
        for (int j = 0; j < m_grid.Ny; ++j)
            for (int i = 0; i < m_grid.Nx; ++i)
                if (i == 0 || j == 0 || k == 0 || i == m_grid.Nx - 1 || j == m_grid.Ny - 1 ||
                    k == m_grid.Nz - 1)
                    m_grid.phi[m_grid.index(i, j, k)] = bc.value;
}

/**
 * @brief Set the source term (charge density) for the Poisson equation.
 * @param rho Charge density array (size = Nx*Ny*Nz)
 * 
 * NOTE: Sign convention handled in solvers (all use -rho/eps0 as per Poisson equation).
 * Do NOT negate here - would cause double negation!
 */
void PoissonSolver::setSourceTerm(const std::vector<double>& rho) {
    if (rho.size() != m_grid.size())
        throw std::runtime_error("Source term size mismatch with grid dimensions.");
    
    m_rho = rho;  // Direct copy, no negation
}

/**
 * @brief Reset the solver state (potential and fields).
 */
void PoissonSolver::reset() {
    std::fill(m_grid.phi.begin(), m_grid.phi.end(), 0.0);
    std::fill(m_grid.E.begin(), m_grid.E.end(), Vec3{0.0,0.0,0.0});
}

/**
 * @brief Solve the reduced Dirichlet Poisson system with verified PCG convergence.
 * @details
 * Iteratively updates the potential φ until convergence or max iterations.
 * @param eps0 Permittivity of free space
 * @param tol  Convergence tolerance
 * @param max_iter Maximum number of iterations
 *
 */
void PoissonSolver::solve(double eps0, double tol, int max_iter) {
    if (!std::isfinite(eps0) || eps0 <= 0 || !std::isfinite(tol) || tol <= 0 || max_iter < 1)
        throw std::invalid_argument("Invalid Poisson solve controls");
    if (m_grid.Nx < 3 || m_grid.Ny < 3 || m_grid.Nz < 3 || !std::isfinite(m_grid.dx) ||
        m_grid.dx <= 0 || !std::isfinite(m_grid.dy) || m_grid.dy <= 0 ||
        !std::isfinite(m_grid.dz) || m_grid.dz <= 0)
        throw std::invalid_argument("Invalid Poisson grid");
    const auto n = m_grid.size();
    if ((!m_dirichlet_mask.empty() && m_dirichlet_mask.size() != n) ||
        (!m_dirichlet_values.empty() && m_dirichlet_values.size() != n) ||
        (!m_dirichlet_mask.empty() && m_dirichlet_values.empty()))
        throw std::invalid_argument("Invalid Poisson Dirichlet arrays");
    const double wx = 1 / (m_grid.dx * m_grid.dx), wy = 1 / (m_grid.dy * m_grid.dy),
                 wz = 1 / (m_grid.dz * m_grid.dz);
    const double diagonal = 2 * (wx + wy + wz);
    auto fixed = [&](int i, int j, int k) {
        return i == 0 || j == 0 || k == 0 || i == m_grid.Nx - 1 || j == m_grid.Ny - 1 ||
               k == m_grid.Nz - 1 ||
               (!m_dirichlet_mask.empty() && m_dirichlet_mask[m_grid.index(i, j, k)]);
    };
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(m_rho[i]) || !std::isfinite(m_grid.phi[i]) ||
            (!m_dirichlet_values.empty() && !std::isfinite(m_dirichlet_values[i])))
            throw std::invalid_argument("Non-finite Poisson input");
        if (!m_dirichlet_mask.empty() && m_dirichlet_mask[i])
            m_grid.phi[i] = m_dirichlet_values[i];
    }
    // Norm of the reduced Dirichlet system RHS, including boundary contributions.
    double rhs_sq = 0;
    for (int k = 1; k < m_grid.Nz - 1; ++k)
        for (int j = 1; j < m_grid.Ny - 1; ++j)
            for (int i = 1; i < m_grid.Nx - 1; ++i) {
                if (fixed(i, j, k))
                    continue;
                double b = m_rho[m_grid.index(i, j, k)] / eps0;
                for (int sign : {-1, 1}) {
                    if (fixed(i + sign, j, k))
                        b += wx * m_grid.phi[m_grid.index(i + sign, j, k)];
                    if (fixed(i, j + sign, k))
                        b += wy * m_grid.phi[m_grid.index(i, j + sign, k)];
                    if (fixed(i, j, k + sign))
                        b += wz * m_grid.phi[m_grid.index(i, j, k + sign)];
                }
                rhs_sq += b * b;
            }
    if (!std::isfinite(rhs_sq))
        throw std::runtime_error("Poisson RHS norm overflow");
    if (rhs_sq == 0) {
        for (int k = 1; k < m_grid.Nz - 1; ++k)
            for (int j = 1; j < m_grid.Ny - 1; ++j)
                for (int i = 1; i < m_grid.Nx - 1; ++i)
                    if (!fixed(i, j, k))
                        m_grid.phi[m_grid.index(i, j, k)] = 0;
        m_lastResidual = 0;
        return;
    }
    // One numerical contract at every resolution. Jacobi PCG internally measures
    // sqrt(r^T M^-1 r); convert the public relative L2 tolerance to that norm.
    solveConjugateGradient(eps0, tol * std::sqrt(rhs_sq / diagonal), max_iter);
    double residual_sq = 0;
    for (int k = 1; k < m_grid.Nz - 1; ++k)
        for (int j = 1; j < m_grid.Ny - 1; ++j)
            for (int i = 1; i < m_grid.Nx - 1; ++i) {
                if (fixed(i, j, k))
                    continue;
                const auto idx = m_grid.index(i, j, k);
                const double residual = m_rho[idx] / eps0 - diagonal * m_grid.phi[idx] +
                                        wx * (m_grid.phi[m_grid.index(i - 1, j, k)] +
                                              m_grid.phi[m_grid.index(i + 1, j, k)]) +
                                        wy * (m_grid.phi[m_grid.index(i, j - 1, k)] +
                                              m_grid.phi[m_grid.index(i, j + 1, k)]) +
                                        wz * (m_grid.phi[m_grid.index(i, j, k - 1)] +
                                              m_grid.phi[m_grid.index(i, j, k + 1)]);
                residual_sq += residual * residual;
            }
    m_lastResidual = std::sqrt(residual_sq / rhs_sq);
    if (!std::isfinite(m_lastResidual) || m_lastResidual > tol * 1.01)
        throw std::runtime_error("Space-charge Poisson solve did not converge: relative residual=" +
                                 std::to_string(m_lastResidual));
}

// Helper: initialize phi at Dirichlet nodes if mask/values provided
static inline void initialize_dirichlet(std::vector<double>& phi, const std::vector<char>& mask,
                                       const std::vector<double>& values) {
    if (mask.empty() || values.empty()) return;
    size_t N = phi.size();
    if (mask.size() != N || values.size() != N) return;
    for (size_t i = 0; i < N; ++i) {
        if (mask[i]) phi[i] = values[i];
    }
}

/**
 * @brief Preconditioned Conjugate Gradient solver - much faster for large systems
 * @details
 * Uses Jacobi preconditioning for better convergence.
 * Ideal for large grids where iterative methods become slow.
 */
void PoissonSolver::solveConjugateGradient(double eps0, double tol, int max_iter) {
    const int Nx = m_grid.Nx, Ny = m_grid.Ny, Nz = m_grid.Nz;
    const double dx2 = m_grid.dx * m_grid.dx;
    const double dy2 = m_grid.dy * m_grid.dy;
    const double dz2 = m_grid.dz * m_grid.dz;
    const double diag = 2.0 * (1.0/dx2 + 1.0/dy2 + 1.0/dz2);
    
    size_t N = m_grid.size();
    std::vector<double> r(N), p(N), Ap(N), z(N);
    
    // initialize Dirichlet nodes into phi
    initialize_dirichlet(m_grid.phi, m_dirichlet_mask, m_dirichlet_values);

    // Initial residual: r = b - A*x (where b = -rho/eps0, x = phi)
    #pragma omp parallel for
    for (int k = 1; k < Nz - 1; ++k) {
        for (int j = 1; j < Ny - 1; ++j) {
            for (int i = 1; i < Nx - 1; ++i) {
                int idx = m_grid.index(i,j,k);
                if (!m_dirichlet_mask.empty() && m_dirichlet_mask[idx]) {
                    r[idx] = 0.0; // Dirichlet nodes considered satisfied
                    continue;
                }
                double Ax = diag * m_grid.phi[idx] -
                    (m_grid.phi[m_grid.index(i+1,j,k)] + m_grid.phi[m_grid.index(i-1,j,k)]) / dx2 -
                    (m_grid.phi[m_grid.index(i,j+1,k)] + m_grid.phi[m_grid.index(i,j-1,k)]) / dy2 -
                    (m_grid.phi[m_grid.index(i,j,k+1)] + m_grid.phi[m_grid.index(i,j,k-1)]) / dz2;
                r[idx] = m_rho[idx] / eps0 - Ax;  // r = b - Ax, where b = ρ/ε₀ (note: Poisson is ∇²φ = -ρ/ε₀, but discretized form uses +ρ/ε₀)
            }
        }
    }
    
    // Jacobi preconditioner: z = r / diag
    #pragma omp parallel for
    for (size_t i = 0; i < N; ++i) {
        z[i] = r[i] / diag;
        p[i] = z[i];
    }
    
    double rsold = 0.0;
    #pragma omp parallel for reduction(+:rsold)
    for (size_t i = 0; i < N; ++i) {
        rsold += r[i] * z[i];
    }
    
    int iter = 0;
    double res = std::sqrt(rsold);
    
    while (res > tol && iter < max_iter) {
        // A * p
        #pragma omp parallel for
        for (int k = 1; k < Nz - 1; ++k) {
            for (int j = 1; j < Ny - 1; ++j) {
                for (int i = 1; i < Nx - 1; ++i) {
                    int idx = m_grid.index(i,j,k);
                    if (!m_dirichlet_mask.empty() && m_dirichlet_mask[idx]) { Ap[idx] = 0.0; continue; }
                    Ap[idx] = diag * p[idx] -
                        (p[m_grid.index(i+1,j,k)] + p[m_grid.index(i-1,j,k)]) / dx2 -
                        (p[m_grid.index(i,j+1,k)] + p[m_grid.index(i,j-1,k)]) / dy2 -
                        (p[m_grid.index(i,j,k+1)] + p[m_grid.index(i,j,k-1)]) / dz2;
                }
            }
        }
        
        double pAp = 0.0;
        #pragma omp parallel for reduction(+:pAp)
        for (size_t i = 0; i < N; ++i) {
            pAp += p[i] * Ap[i];
        }

        if (!std::isfinite(pAp) || pAp <= 0.0)
            throw std::runtime_error("Poisson PCG breakdown");
        double alpha = rsold / pAp;
        
        // Update solution and residual
        #pragma omp parallel for
        for (size_t i = 0; i < N; ++i) {
            m_grid.phi[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            z[i] = r[i] / diag; // Preconditioner
        }
        
        double rsnew = 0.0;
        #pragma omp parallel for reduction(+:rsnew)
        for (size_t i = 0; i < N; ++i) {
            rsnew += r[i] * z[i];
        }
        
        double beta = rsnew / rsold;
        
        #pragma omp parallel for
        for (size_t i = 0; i < N; ++i) {
            p[i] = z[i] + beta * p[i];
        }
        
        rsold = rsnew;
        res = std::sqrt(rsnew);
        ++iter;
        
        if (iter % 50 == 0) {
            ICARION::log::debug_log(std::string("[CG iter ") + std::to_string(iter) + "] residual=" + std::to_string(res));
        }
    }
    
    m_lastResidual = res;
    ICARION::log::debug_log(std::string("[PoissonSolver CG] Converged in ") + std::to_string(iter) + " iterations, residual " + std::to_string(res));

    if (iter == max_iter && res > tol)
        std::cerr << "[PoissonSolver CG] Warning: reached max iterations (" << max_iter << ")\n";
}

/**
 * @brief Compute electric field from potential φ via central differences.
 * @details
 * E = -∇φ computed at cell centers.
 * Simply loops over grid points and calculates E components from derivatives.
 */
void PoissonSolver::computeElectricField() {
    const int Nx = m_grid.Nx, Ny = m_grid.Ny, Nz = m_grid.Nz;
    const double dx = m_grid.dx, dy = m_grid.dy, dz = m_grid.dz;

    for (int k = 1; k < Nz - 1; ++k) {
        for (int j = 1; j < Ny - 1; ++j) {
            for (int i = 1; i < Nx - 1; ++i) {
                int idx = m_grid.index(i,j,k);
                double dphidx = (m_grid.phi[m_grid.index(i+1,j,k)] - m_grid.phi[m_grid.index(i-1,j,k)]) / (2*dx);
                double dphidy = (m_grid.phi[m_grid.index(i,j+1,k)] - m_grid.phi[m_grid.index(i,j-1,k)]) / (2*dy);
                double dphidz = (m_grid.phi[m_grid.index(i,j,k+1)] - m_grid.phi[m_grid.index(i,j,k-1)]) / (2*dz);
                // E = -∇φ (standard convention)
                m_grid.E[idx] = Vec3{-dphidx, -dphidy, -dphidz};
            }
        }
    }
}
