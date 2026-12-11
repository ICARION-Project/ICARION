// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/backends/rotational_symmetric_fd/GridRZ.h"

namespace ICARION::fieldsolver::rotational_symmetric_fd {

GridRZ::GridRZ(int nr, int nz, double r_min_m, double r_max_m, double z_min_m, double z_max_m)
    : Nr(nr), Nz(nz), r_min(r_min_m), r_max(r_max_m), z_min(z_min_m), z_max(z_max_m)
{
    if (Nr < 3 || Nz < 3) {
        throw std::invalid_argument("GridRZ requires at least 3x3 nodes");
    }
    if (r_min < 0.0 || r_max <= r_min || z_max <= z_min) {
        throw std::invalid_argument("GridRZ extents are invalid");
    }

    // Build a uniform finite-difference mesh in cylindrical coordinates.
    dr = (r_max - r_min) / static_cast<double>(Nr - 1);
    dz = (z_max - z_min) / static_cast<double>(Nz - 1);

    // Store physical coordinates explicitly so stencils and samplers use one grid definition.
    r.resize(static_cast<std::size_t>(Nr));
    z.resize(static_cast<std::size_t>(Nz));
    for (int i = 0; i < Nr; ++i) {
        r[static_cast<std::size_t>(i)] = r_min + static_cast<double>(i) * dr;
    }
    for (int j = 0; j < Nz; ++j) {
        z[static_cast<std::size_t>(j)] = z_min + static_cast<double>(j) * dz;
    }

    // Store potential, source term, field components, and numerical BC masks on the same RZ grid.
    const std::size_t n = size();
    phi.assign(n, 0.0);
    Er.assign(n, 0.0);
    Ez.assign(n, 0.0);
    rho.assign(n, 0.0);
    dirichlet_mask.assign(n, 0);
    dirichlet_values.assign(n, 0.0);
    radial_neumann_mask.assign(n, 0);
    radial_neumann_values.assign(n, 0.0);
    r_min_neumann_mask.assign(n, 0);
    r_min_neumann_values.assign(n, 0.0);
    z_min_neumann_mask.assign(n, 0);
    z_min_neumann_values.assign(n, 0.0);
    z_max_neumann_mask.assign(n, 0);
    z_max_neumann_values.assign(n, 0.0);
}

} // namespace ICARION::fieldsolver::rotational_symmetric_fd
