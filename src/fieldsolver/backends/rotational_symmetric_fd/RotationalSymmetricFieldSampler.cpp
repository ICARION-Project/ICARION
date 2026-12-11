// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricFieldSampler.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ICARION::fieldsolver::rotational_symmetric_fd {
namespace {

std::size_t field_index(std::size_t i, std::size_t j, std::size_t k, std::size_t nx, std::size_t ny) {
    return i + nx * (j + ny * k);
}

double lerp(double a, double b, double t) {
    return a * (1.0 - t) + b * t;
}

struct RZSample {
    double phi = 0.0;
    double Er = 0.0;
    double Ez = 0.0;
};

RZSample sample_rz(const GridRZ& grid, double r, double z) {
    const double rc = r;
    const double zc = z;

    const double r_rel = (rc - grid.r_min) / grid.dr;
    const double z_rel = (zc - grid.z_min) / grid.dz;
    int i0 = static_cast<int>(std::floor(r_rel));
    int j0 = static_cast<int>(std::floor(z_rel));
    i0 = std::clamp(i0, 0, grid.Nr - 2);
    j0 = std::clamp(j0, 0, grid.Nz - 2);
    const int i1 = i0 + 1;
    const int j1 = j0 + 1;
    const double ar = std::clamp(r_rel - static_cast<double>(i0), 0.0, 1.0);
    const double az = std::clamp(z_rel - static_cast<double>(j0), 0.0, 1.0);

    auto bilinear = [&](const std::vector<double>& values) {
        // Bilinear interpolation on the solved RZ grid.
        const double v00 = values[grid.index(i0, j0)];
        const double v10 = values[grid.index(i1, j0)];
        const double v01 = values[grid.index(i0, j1)];
        const double v11 = values[grid.index(i1, j1)];
        return lerp(lerp(v00, v10, ar), lerp(v01, v11, ar), az);
    };

    return RZSample{bilinear(grid.phi), bilinear(grid.Er), bilinear(grid.Ez)};
}

} // namespace

void mark_embedded_rz_conductors(RotationalSymmetricFieldMap& field,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes) {
    field.valid_mask.assign(field.potential_V.size(), 1);
    for (int j = 0; j < field.nz; ++j)
        for (int i = 0; i < field.nr; ++i)
            for (const auto& e : electrodes)
                if (field.r_m[i] >= e.r_min_m && field.r_m[i] <= e.r_max_m
                    && field.z_m[j] >= e.z_min_m && field.z_m[j] <= e.z_max_m)
                    field.valid_mask[static_cast<std::size_t>(i + field.nr * j)] = 0;
}

FieldArray sample_cartesian_field_array(const GridRZ& rz_grid, const SolverGridSpec& output_grid,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes) {
    if (!output_grid.is_valid()) {
        throw std::invalid_argument("Cartesian export grid requires at least 2 nodes per axis");
    }

    FieldArray field;
    // Preserve the shared FieldArray layout expected by the runtime loader/writer.
    field.nx = output_grid.x_m.size();
    field.ny = output_grid.y_m.size();
    field.nz = output_grid.z_m.size();
    field.xs = output_grid.x_m;
    field.ys = output_grid.y_m;
    field.zs = output_grid.z_m;

    const std::size_t n = field.nx * field.ny * field.nz;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    field.Ex.assign(n, nan);
    field.Ey.assign(n, nan);
    field.Ez.assign(n, nan);
    field.phi.assign(n, nan);
    field.valid_mask.assign(n, 0);

    for (std::size_t k = 0; k < field.nz; ++k) {
        for (std::size_t j = 0; j < field.ny; ++j) {
            for (std::size_t i = 0; i < field.nx; ++i) {
                // Map cylindrical Er onto Cartesian Ex/Ey; Ez is unchanged.
                const double x = field.xs[i];
                const double y = field.ys[j];
                const double z = field.zs[k];
                const double r = std::hypot(x, y);
                const std::size_t idx = field_index(i, j, k, field.nx, field.ny);
                if (r < rz_grid.r_min || r > rz_grid.r_max || z < rz_grid.z_min || z > rz_grid.z_max) {
                    continue;
                }
                const RZSample sample = sample_rz(rz_grid, r, z);

                field.valid_mask[idx] = 1;
                field.phi[idx] = sample.phi;
                field.Ez[idx] = sample.Ez;
                field.Ex[idx] = 0.0;
                field.Ey[idx] = 0.0;
                if (r > 0.0) {
                    field.Ex[idx] = sample.Er * x / r;
                    field.Ey[idx] = sample.Er * y / r;
                }
            }
        }
    }

    if (electrodes.empty()) return field;
    // A node-only inside/outside test misses thin conductors between output nodes.
    // Invalidate every corner of a cell intersecting a conductor. This deliberately
    // leaves a conservative clearance layer: refine the output grid near electrodes.
    auto min_abs = [](double lo, double hi) {
        return lo <= 0.0 && hi >= 0.0 ? 0.0 : std::min(std::abs(lo), std::abs(hi));
    };
    for (std::size_t k = 0; k + 1 < field.nz; ++k) {
        for (std::size_t j = 0; j + 1 < field.ny; ++j) {
            for (std::size_t i = 0; i + 1 < field.nx; ++i) {
                const double rlo = std::hypot(min_abs(field.xs[i], field.xs[i + 1]),
                                              min_abs(field.ys[j], field.ys[j + 1]));
                const double rhi = std::hypot(std::max(std::abs(field.xs[i]), std::abs(field.xs[i + 1])),
                                              std::max(std::abs(field.ys[j]), std::abs(field.ys[j + 1])));
                const bool intersects = std::any_of(electrodes.begin(), electrodes.end(), [&](const auto& e) {
                    return rlo <= e.r_max_m && rhi >= e.r_min_m
                        && field.zs[k] <= e.z_max_m && field.zs[k + 1] >= e.z_min_m;
                });
                if (!intersects) continue;
                for (std::size_t dk = 0; dk < 2; ++dk)
                    for (std::size_t dj = 0; dj < 2; ++dj)
                        for (std::size_t di = 0; di < 2; ++di) {
                            const auto idx = field_index(i + di, j + dj, k + dk, field.nx, field.ny);
                            field.valid_mask[idx] = 0;
                            field.Ex[idx] = field.Ey[idx] = field.Ez[idx] = field.phi[idx] = nan;
                        }
            }
        }
    }
    return field;
}

} // namespace ICARION::fieldsolver::rotational_symmetric_fd
