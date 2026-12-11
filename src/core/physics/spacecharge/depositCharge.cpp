// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "core/physics/spacecharge/depositCharge.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace {
struct Source {
    Vec3 position;
    double charge;
    bool enabled;
};

// Both ensemble representations use the same CIC weights, independently of N.
// Nodes include both domain endpoints; an exact high-end sample uses weight 1
// on the high node of the final cell, rather than losing the whole charge.
template <class ReadSource>
std::vector<double> deposit(std::size_t count, const Grid3D& grid,
                            const ICARION::config::IDomainGeometry* geometry, ReadSource read) {
    const double volume = grid.dx * grid.dy * grid.dz;
    if (grid.Nx < 2 || grid.Ny < 2 || grid.Nz < 2 || !std::isfinite(volume) || grid.dx <= 0 ||
        grid.dy <= 0 || grid.dz <= 0 || volume <= 0)
        throw std::invalid_argument("Invalid charge-deposition grid");
    for (std::size_t i = 0; i < count; ++i) {
        const auto s = read(i);
        if (s.enabled && (!std::isfinite(s.charge) || !std::isfinite(s.position.x) ||
                          !std::isfinite(s.position.y) || !std::isfinite(s.position.z)))
            throw std::invalid_argument("Non-finite charge-deposition source");
    }
    std::vector<double> rho(grid.size(), 0.0);
#pragma omp parallel for
    for (std::size_t index = 0; index < count; ++index) {
        const auto source = read(index);
        if (!source.enabled || (geometry && !geometry->contains(source.position)))
            continue;
        const std::array<double, 3> rel{(source.position.x - grid.origin_m.x) / grid.dx,
                                        (source.position.y - grid.origin_m.y) / grid.dy,
                                        (source.position.z - grid.origin_m.z) / grid.dz};
        const std::array<int, 3> nodes{grid.Nx, grid.Ny, grid.Nz};
        std::array<int, 3> base{};
        std::array<double, 3> fraction{};
        bool inside = true;
        for (int axis = 0; axis < 3; ++axis) {
            const double last = nodes[axis] - 1;
            if (rel[axis] < 0 || rel[axis] > last) {
                inside = false;
                break;
            }
            base[axis] = std::min(static_cast<int>(std::floor(rel[axis])), nodes[axis] - 2);
            fraction[axis] = rel[axis] - base[axis];
        }
        if (!inside)
            continue;
        for (int dk = 0; dk < 2; ++dk)
            for (int dj = 0; dj < 2; ++dj)
                for (int di = 0; di < 2; ++di) {
                    const double weight = (di ? fraction[0] : 1 - fraction[0]) *
                                          (dj ? fraction[1] : 1 - fraction[1]) *
                                          (dk ? fraction[2] : 1 - fraction[2]);
                    const auto target = grid.index(base[0] + di, base[1] + dj, base[2] + dk);
                    const double value = source.charge / volume * weight;
#pragma omp atomic
                    rho[target] += value;
                }
    }
    return rho;
}
} // namespace

std::vector<double> deposit_charge(const std::vector<IonState>& ions, const Grid3D& grid,
                                   const ICARION::config::IDomainGeometry* geometry) {
    return deposit(ions.size(), grid, geometry, [&](std::size_t i) {
        const auto& ion = ions[i];
        return Source{ion.pos, ion.ion_charge_C, ion.active && ion.born};
    });
}

std::vector<double> deposit_charge(const ICARION::core::IonEnsemble& ions, const Grid3D& grid,
                                   const ICARION::config::IDomainGeometry* geometry) {
    return deposit(ions.size(), grid, geometry, [&](std::size_t i) {
        return Source{{ions.pos_x_data()[i], ions.pos_y_data()[i], ions.pos_z_data()[i]},
                      ions.charge_data()[i],
                      ions.active_data()[i] != 0 && ions.born_data()[i] != 0};
    });
}
