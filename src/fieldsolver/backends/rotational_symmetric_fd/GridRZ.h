// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace ICARION::fieldsolver::rotational_symmetric_fd {

struct GridRZ {
    int Nr = 0;
    int Nz = 0;
    double r_min = 0.0;
    double r_max = 0.0;
    double z_min = 0.0;
    double z_max = 0.0;
    double dr = 0.0;
    double dz = 0.0;

    std::vector<double> r;
    std::vector<double> z;
    std::vector<double> phi;
    std::vector<double> Er;
    std::vector<double> Ez;
    std::vector<double> rho;
    std::vector<char> dirichlet_mask;
    std::vector<double> dirichlet_values;
    std::vector<char> radial_neumann_mask;
    std::vector<double> radial_neumann_values;
    std::vector<char> r_min_neumann_mask;
    std::vector<double> r_min_neumann_values;
    std::vector<char> z_min_neumann_mask;
    std::vector<double> z_min_neumann_values;
    std::vector<char> z_max_neumann_mask;
    std::vector<double> z_max_neumann_values;

    GridRZ() = default;

    GridRZ(int nr, int nz, double r_min_m, double r_max_m, double z_min_m, double z_max_m);

    std::size_t index(int i, int j) const {
        return static_cast<std::size_t>(i) + static_cast<std::size_t>(Nr) * static_cast<std::size_t>(j);
    }

    std::size_t size() const {
        return static_cast<std::size_t>(Nr) * static_cast<std::size_t>(Nz);
    }

    bool valid_index(int i, int j) const {
        return i >= 0 && j >= 0 && i < Nr && j < Nz;
    }
};

} // namespace ICARION::fieldsolver::rotational_symmetric_fd
