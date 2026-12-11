// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/backends/fem_tet/FemTetBackend.h"

#include "fieldsolver/backends/fem_tet/TetMeshIO.h"
#include "fieldsolver/backends/fem_tet/TetP2.h"
#include "fieldsolver/backends/fem_tet/TetSegmentSupport.h"
#include "utils/constants.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <limits>
#include <memory>
#include <map>
#include <set>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#ifndef _WIN32
#include <sys/resource.h>
#endif

namespace ICARION::fieldsolver::fem_tet {
namespace {

constexpr double BARYCENTRIC_TOLERANCE = 1e-10;
constexpr double DEGENERATE_TET_TOLERANCE = 1e-30;
std::atomic<int> g_tet_spatial_index_build_count{0};
std::atomic<std::uint64_t> g_native_field_identity{1};

struct SparseEntry {
    int column = 0;
    double value = 0.0;
};

struct P2SparseEntry {
    std::size_t column = 0;
    double value = 0.0;
};

struct SolveDiagnostics {
    int iterations = 0;
    double relative_residual = 0.0;
    double absolute_residual = 0.0;
    double assembly_seconds = 0.0;
    double solve_seconds = 0.0;
    std::size_t matrix_nonzeros = 0;
    double peak_rss_mib = 0.0;
    double estimated_matrix_storage_bytes = 0.0;
};

struct P2SolveResult {
    std::vector<double> potential_V;
    TetP2Topology topology;
    SolveDiagnostics diagnostics;
};

struct TetCache {
    std::array<int, 4> nodes{};
    int physical_tag = -1;
    double volume_m3 = 0.0;
    std::array<std::array<double, 4>, 4> shape_coeff{};
    std::array<std::array<double, 3>, 4> grad{};
    double x_min_m = 0.0;
    double x_max_m = 0.0;
    double y_min_m = 0.0;
    double y_max_m = 0.0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
};

struct TetSpatialIndex {
    double x_min_m = 0.0;
    double x_max_m = 0.0;
    double y_min_m = 0.0;
    double y_max_m = 0.0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
    double dx_m = 0.0;
    double dy_m = 0.0;
    double dz_m = 0.0;
    int nx = 0;
    int ny = 0;
    int nz = 0;
    std::vector<std::vector<int>> bins;
};

struct BoundaryMatch {
    PreparedBoundaryCondition condition;
    int physical_tag = -1;
};

struct FloatingBoundaryGroup {
    std::vector<int> nodes;
    double net_charge_C = 0.0;
};

struct P2FloatingBoundaryGroup {
    std::vector<std::size_t> dofs;
    double net_charge_C = 0.0;
};

double peak_rss_mib() {
#ifdef _WIN32
    return 0.0;
#elif defined(__linux__)
    std::ifstream status("/proc/self/status");
    std::string key;
    while (status >> key) {
        if (key == "VmHWM:") {
            double value_kib = 0.0;
            std::string units;
            status >> value_kib >> units;
            return value_kib / 1024.0;
        }
        status.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
    }
    return 0.0;
#else
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) != 0) {
        return 0.0;
    }
    return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);
#endif
}

double dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

Vec3 cross(const Vec3& a, const Vec3& b) {
    return Vec3{
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    };
}

double norm(const Vec3& value) {
    return std::sqrt(dot(value, value));
}

int clamp_int(int value, int lo, int hi) {
    return std::max(lo, std::min(hi, value));
}

std::size_t flat_bin_index(int i, int j, int k, int nx, int ny) {
    return static_cast<std::size_t>(i)
           + static_cast<std::size_t>(nx)
                 * (static_cast<std::size_t>(j)
                    + static_cast<std::size_t>(ny) * static_cast<std::size_t>(k));
}

double determinant4(const std::array<std::array<double, 4>, 4>& matrix) {
    auto work = matrix;
    double det = 1.0;
    for (int col = 0; col < 4; ++col) {
        int pivot = col;
        for (int row = col + 1; row < 4; ++row) {
            if (std::abs(work[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)])
                > std::abs(work[static_cast<std::size_t>(pivot)][static_cast<std::size_t>(col)])) {
                pivot = row;
            }
        }
        const double pivot_value = work[static_cast<std::size_t>(pivot)][static_cast<std::size_t>(col)];
        if (std::abs(pivot_value) < DEGENERATE_TET_TOLERANCE) {
            return 0.0;
        }
        if (pivot != col) {
            std::swap(work[static_cast<std::size_t>(pivot)], work[static_cast<std::size_t>(col)]);
            det = -det;
        }
        det *= work[static_cast<std::size_t>(col)][static_cast<std::size_t>(col)];
        for (int row = col + 1; row < 4; ++row) {
            const double factor =
                work[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)]
                / work[static_cast<std::size_t>(col)][static_cast<std::size_t>(col)];
            for (int next_col = col + 1; next_col < 4; ++next_col) {
                work[static_cast<std::size_t>(row)][static_cast<std::size_t>(next_col)] -=
                    factor * work[static_cast<std::size_t>(col)][static_cast<std::size_t>(next_col)];
            }
        }
    }
    return det;
}

std::array<std::array<double, 4>, 4> invert4(
    const std::array<std::array<double, 4>, 4>& matrix) {
    std::array<std::array<double, 8>, 4> work{};
    for (int row = 0; row < 4; ++row) {
        for (int col = 0; col < 4; ++col) {
            work[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)] =
                matrix[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)];
        }
        work[static_cast<std::size_t>(row)][static_cast<std::size_t>(4 + row)] = 1.0;
    }

    for (int col = 0; col < 4; ++col) {
        int pivot = col;
        for (int row = col + 1; row < 4; ++row) {
            if (std::abs(work[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)])
                > std::abs(work[static_cast<std::size_t>(pivot)][static_cast<std::size_t>(col)])) {
                pivot = row;
            }
        }
        const double pivot_value = work[static_cast<std::size_t>(pivot)][static_cast<std::size_t>(col)];
        if (std::abs(pivot_value) < DEGENERATE_TET_TOLERANCE) {
            throw std::runtime_error("Degenerate tetrahedron in fem_tet mesh");
        }
        if (pivot != col) {
            std::swap(work[static_cast<std::size_t>(pivot)], work[static_cast<std::size_t>(col)]);
        }
        for (int idx = 0; idx < 8; ++idx) {
            work[static_cast<std::size_t>(col)][static_cast<std::size_t>(idx)] /= pivot_value;
        }
        for (int row = 0; row < 4; ++row) {
            if (row == col) {
                continue;
            }
            const double factor = work[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)];
            for (int idx = 0; idx < 8; ++idx) {
                work[static_cast<std::size_t>(row)][static_cast<std::size_t>(idx)] -=
                    factor * work[static_cast<std::size_t>(col)][static_cast<std::size_t>(idx)];
            }
        }
    }

    std::array<std::array<double, 4>, 4> inverse{};
    for (int row = 0; row < 4; ++row) {
        for (int col = 0; col < 4; ++col) {
            inverse[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)] =
                work[static_cast<std::size_t>(row)][static_cast<std::size_t>(4 + col)];
        }
    }
    return inverse;
}

TetCache build_tet_cache(const TetMesh& mesh, const TetElement& tet) {
    TetCache cache;
    cache.nodes = tet.nodes;
    cache.physical_tag = tet.physical_tag;
    std::array<std::array<double, 4>, 4> basis{};
    for (int local = 0; local < 4; ++local) {
        const auto& node = mesh.nodes[static_cast<std::size_t>(tet.nodes[static_cast<std::size_t>(local)])];
        basis[static_cast<std::size_t>(local)] = {1.0, node.x, node.y, node.z};
    }

    const double det = determinant4(basis);
    cache.volume_m3 = std::abs(det) / 6.0;
    if (!(cache.volume_m3 > 0.0)) {
        throw std::runtime_error("Degenerate tetrahedron in fem_tet mesh");
    }

    const auto inverse = invert4(basis);
    for (int local = 0; local < 4; ++local) {
        // Column `local` gives the coefficients of that node's P1 basis function.
        cache.shape_coeff[static_cast<std::size_t>(local)] = {
            inverse[static_cast<std::size_t>(0)][static_cast<std::size_t>(local)],
            inverse[static_cast<std::size_t>(1)][static_cast<std::size_t>(local)],
            inverse[static_cast<std::size_t>(2)][static_cast<std::size_t>(local)],
            inverse[static_cast<std::size_t>(3)][static_cast<std::size_t>(local)],
        };
        cache.grad[static_cast<std::size_t>(local)] = {
            inverse[static_cast<std::size_t>(1)][static_cast<std::size_t>(local)],
            inverse[static_cast<std::size_t>(2)][static_cast<std::size_t>(local)],
            inverse[static_cast<std::size_t>(3)][static_cast<std::size_t>(local)],
        };
    }

    cache.x_min_m = cache.y_min_m = cache.z_min_m = std::numeric_limits<double>::max();
    cache.x_max_m = cache.y_max_m = cache.z_max_m = std::numeric_limits<double>::lowest();
    for (const auto node_index : tet.nodes) {
        const auto& node = mesh.nodes[static_cast<std::size_t>(node_index)];
        cache.x_min_m = std::min(cache.x_min_m, node.x);
        cache.x_max_m = std::max(cache.x_max_m, node.x);
        cache.y_min_m = std::min(cache.y_min_m, node.y);
        cache.y_max_m = std::max(cache.y_max_m, node.y);
        cache.z_min_m = std::min(cache.z_min_m, node.z);
        cache.z_max_m = std::max(cache.z_max_m, node.z);
    }
    return cache;
}

std::vector<TetCache> build_tet_caches(const TetMesh& mesh) {
    std::vector<TetCache> caches;
    caches.reserve(mesh.tets.size());
    for (const auto& tet : mesh.tets) {
        caches.push_back(build_tet_cache(mesh, tet));
    }
    return caches;
}

TetSpatialIndex
build_tet_spatial_index(const std::vector<TetCache>& caches,
                        std::size_t maximum_entries = std::numeric_limits<std::size_t>::max()) {
    std::size_t entries = 0;
    ++g_tet_spatial_index_build_count;
    TetSpatialIndex index;
    if (caches.empty()) {
        return index;
    }

    index.x_min_m = index.y_min_m = index.z_min_m = std::numeric_limits<double>::max();
    index.x_max_m = index.y_max_m = index.z_max_m = std::numeric_limits<double>::lowest();
    for (const auto& tet : caches) {
        index.x_min_m = std::min(index.x_min_m, tet.x_min_m);
        index.x_max_m = std::max(index.x_max_m, tet.x_max_m);
        index.y_min_m = std::min(index.y_min_m, tet.y_min_m);
        index.y_max_m = std::max(index.y_max_m, tet.y_max_m);
        index.z_min_m = std::min(index.z_min_m, tet.z_min_m);
        index.z_max_m = std::max(index.z_max_m, tet.z_max_m);
    }

    const double sx = std::max(1e-15, index.x_max_m - index.x_min_m);
    const double sy = std::max(1e-15, index.y_max_m - index.y_min_m);
    const double sz = std::max(1e-15, index.z_max_m - index.z_min_m);
    const double smax = std::max({sx, sy, sz});
    const int target = clamp_int(
        static_cast<int>(std::cbrt(static_cast<double>(caches.size()))), 4, 64);
    index.nx = clamp_int(static_cast<int>(std::round(target * sx / smax)), 1, 128);
    index.ny = clamp_int(static_cast<int>(std::round(target * sy / smax)), 1, 128);
    index.nz = clamp_int(static_cast<int>(std::round(target * sz / smax)), 1, 128);
    index.dx_m = sx / static_cast<double>(index.nx);
    index.dy_m = sy / static_cast<double>(index.ny);
    index.dz_m = sz / static_cast<double>(index.nz);
    index.bins.resize(
        static_cast<std::size_t>(index.nx) * static_cast<std::size_t>(index.ny)
        * static_cast<std::size_t>(index.nz));

    for (std::size_t tet_index = 0; tet_index < caches.size(); ++tet_index) {
        const auto& tet = caches[tet_index];
        const int i0 = clamp_int(
            static_cast<int>(std::floor((tet.x_min_m - index.x_min_m) / index.dx_m)),
            0, index.nx - 1);
        const int i1 = clamp_int(
            static_cast<int>(std::floor((tet.x_max_m - index.x_min_m) / index.dx_m)),
            0, index.nx - 1);
        const int j0 = clamp_int(
            static_cast<int>(std::floor((tet.y_min_m - index.y_min_m) / index.dy_m)),
            0, index.ny - 1);
        const int j1 = clamp_int(
            static_cast<int>(std::floor((tet.y_max_m - index.y_min_m) / index.dy_m)),
            0, index.ny - 1);
        const int k0 = clamp_int(
            static_cast<int>(std::floor((tet.z_min_m - index.z_min_m) / index.dz_m)),
            0, index.nz - 1);
        const int k1 = clamp_int(
            static_cast<int>(std::floor((tet.z_max_m - index.z_min_m) / index.dz_m)),
            0, index.nz - 1);

        for (int k = k0; k <= k1; ++k) {
            for (int j = j0; j <= j1; ++j) {
                for (int i = i0; i <= i1; ++i) {
                    if (entries == maximum_entries)
                        throw std::runtime_error("Native FEM spatial index exceeds entry budget");
                    ++entries;
                    index.bins[flat_bin_index(i, j, k, index.nx, index.ny)].push_back(
                        static_cast<int>(tet_index));
                }
            }
        }
    }

    return index;
}

bool condition_matches_tag(const PreparedBoundaryCondition& condition,
                           int physical_tag,
                           const TetMesh& mesh) {
    if (condition.region != BoundaryRegion::MeshPhysicalGroup) {
        return false;
    }
    if (condition.mesh_physical_group_dimension >= 0 || condition.mesh_physical_group_tag > 0) {
        return condition.mesh_physical_group_dimension == 2
               && condition.mesh_physical_group_tag == physical_tag;
    }
    if (condition.mesh_physical_group == std::to_string(physical_tag)) {
        return true;
    }
    const auto name_it = mesh.physical_names.find(PhysicalGroupKey{2, physical_tag});
    return name_it != mesh.physical_names.end() && name_it->second == condition.mesh_physical_group;
}

std::string available_boundary_groups(const TetMesh& mesh) {
    std::ostringstream out;
    bool first = true;
    for (const auto& [key, name] : mesh.physical_names) {
        if (key.dimension != 2) {
            continue;
        }
        if (!first) {
            out << ", ";
        }
        out << name << " (" << key.tag << ")";
        first = false;
    }
    return out.str();
}

std::vector<BoundaryMatch> map_boundary_conditions(
    const TetMesh& mesh,
    const std::vector<PreparedBoundaryCondition>& conditions) {
    std::vector<BoundaryMatch> matches;
    std::unordered_set<int> face_tags;
    for (const auto& face : mesh.boundary_faces) {
        face_tags.insert(face.physical_tag);
    }

    for (const auto& condition : conditions) {
        bool found = false;
        for (const auto tag : face_tags) {
            if (condition_matches_tag(condition, tag, mesh)) {
                const bool already_matched = std::any_of(
                    matches.begin(), matches.end(), [&](const auto& match) {
                        return match.physical_tag == tag;
                    });
                if (already_matched) {
                    throw std::runtime_error("Conflicting fem_tet boundary conditions on physical group: "
                                             + std::to_string(tag));
                }
                matches.push_back(BoundaryMatch{condition, tag});
                found = true;
            }
        }
        if (!found) {
            throw std::runtime_error("fem_tet boundary target is not a mesh physical group: "
                                     + condition.mesh_physical_group
                                     + "; available boundary groups: "
                                     + available_boundary_groups(mesh));
        }
    }
    return matches;
}

const PreparedBoundaryCondition* find_face_condition(const std::vector<BoundaryMatch>& matches,
                                                     int physical_tag) {
    for (const auto& match : matches) {
        if (match.physical_tag == physical_tag) {
            return &match.condition;
        }
    }
    return nullptr;
}

double triangle_area(const TetMesh& mesh, const TriFace& face) {
    const auto& a = mesh.nodes[static_cast<std::size_t>(face.nodes[0])];
    const auto& b = mesh.nodes[static_cast<std::size_t>(face.nodes[1])];
    const auto& c = mesh.nodes[static_cast<std::size_t>(face.nodes[2])];
    return 0.5 * norm(cross(b - a, c - a));
}

void apply_dirichlet_boundaries(const TetMesh& mesh,
                                const std::vector<BoundaryMatch>& matches,
                                std::vector<char>& dirichlet_mask,
                                std::vector<double>& dirichlet_values) {
    for (const auto& face : mesh.boundary_faces) {
        const auto* condition = find_face_condition(matches, face.physical_tag);
        if (condition == nullptr || condition->kind != BoundaryConditionKind::Dirichlet) {
            continue;
        }
        for (const auto node : face.nodes) {
            const auto idx = static_cast<std::size_t>(node);
            if (dirichlet_mask[idx]
                && std::abs(dirichlet_values[idx] - condition->potential_V) > 1e-12) {
                throw std::runtime_error("Conflicting fem_tet Dirichlet potentials on one mesh node");
            }
            dirichlet_mask[idx] = 1;
            dirichlet_values[idx] = condition->potential_V;
        }
    }
}

void apply_neumann_boundaries(const TetMesh& mesh,
                              const std::vector<BoundaryMatch>& matches,
                              std::vector<double>& rhs) {
    for (const auto& face : mesh.boundary_faces) {
        const auto* condition = find_face_condition(matches, face.physical_tag);
        if (condition == nullptr || condition->kind != BoundaryConditionKind::Neumann) {
            continue;
        }
        const double contribution =
            condition->normal_dphi_dn_V_per_m * triangle_area(mesh, face) / 3.0;
        for (const auto node : face.nodes) {
            rhs[static_cast<std::size_t>(node)] += contribution;
        }
    }
}

void add_floating_node(int node,
                       int group_index,
                       const std::vector<char>& dirichlet_mask,
                       std::vector<int>& floating_group_by_node,
                       FloatingBoundaryGroup& group) {
    if (dirichlet_mask[static_cast<std::size_t>(node)]) {
        return;
    }
    auto& assigned_group = floating_group_by_node[static_cast<std::size_t>(node)];
    if (assigned_group == group_index) {
        return;
    }
    if (assigned_group >= 0) {
        throw std::invalid_argument("fem_tet floating boundaries overlap on a mesh node");
    }
    assigned_group = group_index;
    group.nodes.push_back(node);
}

std::vector<FloatingBoundaryGroup> apply_floating_boundaries(
    const TetMesh& mesh,
    const std::vector<BoundaryMatch>& matches,
    const std::vector<char>& dirichlet_mask,
    std::vector<int>& floating_group_by_node) {
    std::vector<FloatingBoundaryGroup> groups;
    for (const auto& match : matches) {
        if (match.condition.kind != BoundaryConditionKind::FloatingPotential) {
            continue;
        }
        const auto group_index = static_cast<int>(groups.size());
        FloatingBoundaryGroup group;
        group.net_charge_C = match.condition.floating_net_charge_C;
        for (const auto& face : mesh.boundary_faces) {
            if (face.physical_tag != match.physical_tag) {
                continue;
            }
            for (const auto node : face.nodes) {
                add_floating_node(node, group_index, dirichlet_mask, floating_group_by_node, group);
            }
        }
        if (group.nodes.empty()) {
            throw std::invalid_argument("fem_tet floating boundary selects no unconstrained mesh nodes");
        }
        groups.push_back(std::move(group));
    }
    return groups;
}

double dot_product(const std::vector<double>& lhs, const std::vector<double>& rhs) {
    double value = 0.0;
    for (std::size_t idx = 0; idx < lhs.size(); ++idx) {
        value += lhs[idx] * rhs[idx];
    }
    return value;
}

std::vector<double> multiply_sparse(const std::vector<std::vector<SparseEntry>>& rows,
                                    const std::vector<double>& vector) {
    std::vector<double> result(rows.size(), 0.0);
    for (std::size_t row = 0; row < rows.size(); ++row) {
        for (const auto& entry : rows[row]) {
            result[row] += entry.value * vector[static_cast<std::size_t>(entry.column)];
        }
    }
    return result;
}

void compress_sparse_rows(std::vector<std::vector<SparseEntry>>& rows) {
    for (auto& row : rows) {
        if (row.size() < 2) {
            continue;
        }
        std::sort(row.begin(), row.end(), [](const auto& lhs, const auto& rhs) {
            return lhs.column < rhs.column;
        });

        std::vector<SparseEntry> compressed;
        compressed.reserve(row.size());
        for (const auto& entry : row) {
            if (!compressed.empty() && compressed.back().column == entry.column) {
                compressed.back().value += entry.value;
            } else {
                compressed.push_back(entry);
            }
        }
        row = std::move(compressed);
    }
}

std::vector<double> conjugate_gradient(const std::vector<std::vector<SparseEntry>>& rows,
                                       const std::vector<double>& rhs,
                                       double tolerance,
                                       int max_iterations,
                                       SolveDiagnostics* diagnostics = nullptr) {
    if (!std::isfinite(tolerance) || tolerance <= 0.0 || tolerance >= 1.0)
        throw std::invalid_argument("FEM tolerance must satisfy 0 < tolerance < 1");
    std::vector<double> x(rhs.size(), 0.0);
    std::vector<double> residual = rhs;
    std::vector<double> direction = residual;
    double residual_sq = dot_product(residual, residual);
    const double rhs_norm = std::sqrt(dot_product(rhs, rhs));
    const double target_sq = tolerance * tolerance * rhs_norm * rhs_norm;
    if (diagnostics) {
        diagnostics->iterations = 0;
        diagnostics->absolute_residual = std::sqrt(residual_sq);
        diagnostics->relative_residual = rhs_norm > 0.0 ? std::sqrt(residual_sq) / rhs_norm : 0.0;
    }
    if (residual_sq <= target_sq) {
        return x;
    }

    for (int iter = 0; iter < max_iterations; ++iter) {
        const auto ad = multiply_sparse(rows, direction);
        const double denom = dot_product(direction, ad);
        if (!(denom > 0.0) || !std::isfinite(denom)) {
            throw std::runtime_error("fem_tet CG encountered a non-positive search denominator");
        }
        const double alpha = residual_sq / denom;
        for (std::size_t idx = 0; idx < x.size(); ++idx) {
            x[idx] += alpha * direction[idx];
            residual[idx] -= alpha * ad[idx];
        }
        const double next_residual_sq = dot_product(residual, residual);
        if (diagnostics) {
            diagnostics->iterations = iter + 1;
            diagnostics->absolute_residual = std::sqrt(next_residual_sq);
            diagnostics->relative_residual = std::sqrt(next_residual_sq) / rhs_norm;
        }
        if (next_residual_sq <= target_sq) {
            return x;
        }
        const double beta = next_residual_sq / residual_sq;
        for (std::size_t idx = 0; idx < direction.size(); ++idx) {
            direction[idx] = residual[idx] + beta * direction[idx];
        }
        residual_sq = next_residual_sq;
    }

    std::ostringstream oss;
    oss << "fem_tet solve failed after " << max_iterations
        << " iterations; relative residual=" << std::sqrt(residual_sq) / rhs_norm;
    throw std::runtime_error(oss.str());
}

std::array<Vec3, 4> barycentric_gradients(const TetCache& tet) {
    std::array<Vec3, 4> result{};
    for (std::size_t local = 0; local < result.size(); ++local) {
        result[local] = Vec3{
            tet.grad[local][0],
            tet.grad[local][1],
            tet.grad[local][2],
        };
    }
    return result;
}

void compress_p2_sparse_rows(std::vector<std::vector<P2SparseEntry>>& rows) {
    for (auto& row : rows) {
        std::sort(row.begin(), row.end(), [](const auto& lhs, const auto& rhs) {
            return lhs.column < rhs.column;
        });
        std::size_t output = 0;
        for (const auto& entry : row) {
            if (output > 0 && row[output - 1].column == entry.column) {
                row[output - 1].value += entry.value;
            } else {
                row[output++] = entry;
            }
        }
        row.resize(output);
    }
}

std::vector<double> multiply_p2_sparse(
    const std::vector<std::vector<P2SparseEntry>>& rows,
    const std::vector<double>& vector) {
    std::vector<double> result(rows.size(), 0.0);
    for (std::size_t row = 0; row < rows.size(); ++row) {
        for (const auto& entry : rows[row]) {
            result[row] += entry.value * vector[entry.column];
        }
    }
    return result;
}

std::vector<double> p2_preconditioned_conjugate_gradient(
    const std::vector<std::vector<P2SparseEntry>>& rows,
    const std::vector<double>& rhs,
    const SolverNumerics& numerics,
    SolveDiagnostics& diagnostics) {
    if (!std::isfinite(numerics.tolerance) || numerics.tolerance <= 0.0 || numerics.tolerance >= 1.0)
        throw std::invalid_argument("FEM tolerance must satisfy 0 < tolerance < 1");
    std::vector<double> x(rhs.size(), 0.0);
    std::vector<double> residual = rhs;
    std::vector<double> inverse_diagonal(rhs.size(), 1.0);
    if (numerics.preconditioner == "jacobi") {
        for (std::size_t row = 0; row < rows.size(); ++row) {
            const auto diagonal = std::find_if(
                rows[row].begin(), rows[row].end(), [row](const auto& entry) {
                    return entry.column == row;
                });
            if (diagonal == rows[row].end() || !(diagonal->value > 0.0)
                || !std::isfinite(diagonal->value)) {
                throw std::runtime_error(
                    "fem_tet P2 Jacobi preconditioner encountered an invalid diagonal");
            }
            inverse_diagonal[row] = 1.0 / diagonal->value;
        }
    } else if (numerics.preconditioner != "none") {
        throw std::runtime_error(
            "fem_tet P2 preconditioner must be 'none' or 'jacobi'");
    }
    std::vector<double> preconditioned(rhs.size(), 0.0);
    for (std::size_t index = 0; index < rhs.size(); ++index) {
        preconditioned[index] = inverse_diagonal[index] * residual[index];
    }
    std::vector<double> direction = preconditioned;
    double residual_preconditioned = dot_product(residual, preconditioned);
    const double rhs_norm = std::max(std::sqrt(dot_product(rhs, rhs)),
                                     std::numeric_limits<double>::min());
    double absolute_residual = std::sqrt(dot_product(residual, residual));
    const double target = numerics.tolerance * rhs_norm;
    if (absolute_residual <= target) {
        diagnostics.absolute_residual = absolute_residual;
        diagnostics.relative_residual = absolute_residual / rhs_norm;
        return x;
    }

    for (int iteration = 1; iteration <= numerics.max_iterations; ++iteration) {
        const auto matrix_direction = multiply_p2_sparse(rows, direction);
        const double denominator = dot_product(direction, matrix_direction);
        if (!(denominator > 0.0) || !std::isfinite(denominator)) {
            throw std::runtime_error(
                "fem_tet P2 CG encountered a non-positive search denominator");
        }
        const double alpha = residual_preconditioned / denominator;
        for (std::size_t index = 0; index < x.size(); ++index) {
            x[index] += alpha * direction[index];
            residual[index] -= alpha * matrix_direction[index];
        }
        absolute_residual = std::sqrt(dot_product(residual, residual));
        diagnostics.iterations = iteration;
        diagnostics.absolute_residual = absolute_residual;
        diagnostics.relative_residual = absolute_residual / rhs_norm;
        if (absolute_residual <= target) {
            return x;
        }
        for (std::size_t index = 0; index < rhs.size(); ++index) {
            preconditioned[index] = inverse_diagonal[index] * residual[index];
        }
        const double next = dot_product(residual, preconditioned);
        if (!(next >= 0.0) || !std::isfinite(next)) {
            throw std::runtime_error(
                "fem_tet P2 CG encountered a non-finite preconditioned residual");
        }
        const double beta = next / residual_preconditioned;
        for (std::size_t index = 0; index < direction.size(); ++index) {
            direction[index] = preconditioned[index] + beta * direction[index];
        }
        residual_preconditioned = next;
    }
    std::ostringstream message;
    message << "fem_tet P2 solve failed after " << numerics.max_iterations
            << " iterations; relative residual=" << diagnostics.relative_residual
            << "; absolute residual=" << diagnostics.absolute_residual;
    throw std::runtime_error(message.str());
}

std::vector<std::vector<SparseEntry>> assemble_p1_stiffness(
    const TetMesh& mesh, const std::vector<TetCache>& caches) {
    std::vector<std::vector<SparseEntry>> full_rows(mesh.nodes.size());
    // Standard P1 tetrahedral Laplace assembly: K_ij = volume * grad(N_i).grad(N_j).
    for (const auto& tet : caches) {
        for (int a = 0; a < 4; ++a) {
            const int ia = tet.nodes[static_cast<std::size_t>(a)];
            for (int b = 0; b < 4; ++b) {
                const int ib = tet.nodes[static_cast<std::size_t>(b)];
                const auto& ga = tet.grad[static_cast<std::size_t>(a)];
                const auto& gb = tet.grad[static_cast<std::size_t>(b)];
                const double stiffness =
                    tet.volume_m3 * (ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2]);
                full_rows[static_cast<std::size_t>(ia)].push_back(SparseEntry{ib, stiffness});
            }
        }
    }
    compress_sparse_rows(full_rows);
    return full_rows;
}

struct P1ReducedSystem {
    std::vector<std::vector<SparseEntry>> rows;
    std::vector<std::vector<SparseEntry>> boundary_rows;
    std::vector<int> node_unknown;
};

P1ReducedSystem reduce_p1_system(const std::vector<std::vector<SparseEntry>>& full_rows,
                                 const std::vector<int>& node_unknown,
                                 const std::vector<char>& dirichlet_mask,
                                 std::size_t unknown_count) {
    P1ReducedSystem system;
    system.rows.resize(unknown_count);
    system.boundary_rows.resize(unknown_count);
    system.node_unknown = node_unknown;
    for (std::size_t node = 0; node < full_rows.size(); ++node) {
        const int row = node_unknown[node];
        if (row < 0) continue;
        for (const auto& entry : full_rows[node]) {
            if (dirichlet_mask[static_cast<std::size_t>(entry.column)])
                system.boundary_rows[static_cast<std::size_t>(row)].push_back(entry);
            else
                system.rows[static_cast<std::size_t>(row)].push_back(
                    {node_unknown[static_cast<std::size_t>(entry.column)], entry.value});
        }
    }
    compress_sparse_rows(system.rows);
    compress_sparse_rows(system.boundary_rows);
    return system;
}

void apply_p1_boundary_load(const P1ReducedSystem& system,
                            const std::vector<double>& values, std::vector<double>& rhs) {
    for (std::size_t row = 0; row < rhs.size(); ++row)
        for (const auto& entry : system.boundary_rows[row])
            rhs[row] -= entry.value * values[static_cast<std::size_t>(entry.column)];
}

std::vector<double> solve_laplace(const TetMesh& mesh,
                                  const std::vector<TetCache>& caches,
                                  const std::vector<BoundaryMatch>& matches,
                                  const SolverNumerics& numerics,
                                  const std::vector<double>& source_load,
                                  SolveDiagnostics& diagnostics) {
    const auto assembly_start = std::chrono::steady_clock::now();
    const int n_nodes = static_cast<int>(mesh.nodes.size());
    const auto full_rows = assemble_p1_stiffness(mesh, caches);
    std::vector<double> full_rhs = source_load;

    apply_neumann_boundaries(mesh, matches, full_rhs);

    std::vector<char> dirichlet_mask(static_cast<std::size_t>(n_nodes), 0);
    std::vector<double> dirichlet_values(static_cast<std::size_t>(n_nodes), 0.0);
    apply_dirichlet_boundaries(mesh, matches, dirichlet_mask, dirichlet_values);
    std::vector<int> floating_group_by_node(static_cast<std::size_t>(n_nodes), -1);
    const auto floating_groups =
        apply_floating_boundaries(mesh, matches, dirichlet_mask, floating_group_by_node);

    std::vector<int> node_unknown(static_cast<std::size_t>(n_nodes), -1);
    int unknown_count = 0;
    for (std::size_t group = 0; group < floating_groups.size(); ++group) {
        const int unknown = unknown_count++;
        for (const auto node : floating_groups[group].nodes) {
            node_unknown[static_cast<std::size_t>(node)] = unknown;
        }
    }
    for (int node = 0; node < n_nodes; ++node) {
        if (!dirichlet_mask[static_cast<std::size_t>(node)]
            && floating_group_by_node[static_cast<std::size_t>(node)] < 0) {
            node_unknown[static_cast<std::size_t>(node)] = unknown_count++;
        }
    }
    if (std::none_of(dirichlet_mask.begin(), dirichlet_mask.end(),
                     [](char fixed) { return fixed != 0; })) {
        throw std::runtime_error("fem_tet requires at least one Dirichlet boundary");
    }

    const auto reduced = reduce_p1_system(full_rows, node_unknown, dirichlet_mask,
                                          static_cast<std::size_t>(unknown_count));
    std::vector<double> rhs(static_cast<std::size_t>(unknown_count), 0.0);
    // Strong Dirichlet elimination keeps the reduced matrix symmetric positive definite.
    for (int row_node = 0; row_node < n_nodes; ++row_node) {
        const int row_unknown = node_unknown[static_cast<std::size_t>(row_node)];
        if (row_unknown < 0) {
            continue;
        }
        rhs[static_cast<std::size_t>(row_unknown)] += full_rhs[static_cast<std::size_t>(row_node)];
    }
    apply_p1_boundary_load(reduced, dirichlet_values, rhs);
    for (std::size_t group = 0; group < floating_groups.size(); ++group) {
        rhs[group] += floating_groups[group].net_charge_C / EPSILON_0;
    }

    for (const auto& row : reduced.rows) diagnostics.matrix_nonzeros += row.size();
    diagnostics.assembly_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - assembly_start).count();
    const auto solve_start = std::chrono::steady_clock::now();
    const auto reduced_phi = conjugate_gradient(reduced.rows, rhs, numerics.tolerance,
                                                numerics.max_iterations, &diagnostics);
    diagnostics.solve_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - solve_start).count();
    std::vector<double> phi(static_cast<std::size_t>(n_nodes), 0.0);
    for (int node = 0; node < n_nodes; ++node) {
        if (dirichlet_mask[static_cast<std::size_t>(node)]) {
            phi[static_cast<std::size_t>(node)] = dirichlet_values[static_cast<std::size_t>(node)];
        } else {
            phi[static_cast<std::size_t>(node)] =
                reduced_phi[static_cast<std::size_t>(node_unknown[static_cast<std::size_t>(node)])];
        }
    }
    return phi;
}

P2SolveResult solve_laplace_p2(const TetMesh& mesh,
                               const std::vector<TetCache>& caches,
                               const std::vector<BoundaryMatch>& matches,
                               const SolverNumerics& numerics) {
    P2SolveResult result;
    result.topology = build_tet_p2_topology(mesh);
    const std::size_t dof_count = result.topology.total_dofs();
    const std::size_t estimated_bytes =
        estimate_tet_p2_matrix_storage_bytes(mesh, result.topology);
    result.diagnostics.estimated_matrix_storage_bytes =
        static_cast<double>(estimated_bytes);
    if (numerics.maximum_dofs.has_value() && dof_count > *numerics.maximum_dofs) {
        throw std::runtime_error(
            "fem_tet P2 preflight rejected allocation: estimated DOFs "
            + std::to_string(dof_count) + " exceed maximum_dofs "
            + std::to_string(*numerics.maximum_dofs));
    }
    if (numerics.maximum_matrix_bytes.has_value()
        && estimated_bytes > *numerics.maximum_matrix_bytes) {
        throw std::runtime_error(
            "fem_tet P2 preflight rejected allocation: estimated matrix storage "
            + std::to_string(estimated_bytes) + " bytes exceeds maximum_matrix_bytes "
            + std::to_string(*numerics.maximum_matrix_bytes));
    }

    const auto assembly_start = std::chrono::steady_clock::now();
    std::vector<std::vector<P2SparseEntry>> full_rows(dof_count);
    for (std::size_t tet_index = 0; tet_index < caches.size(); ++tet_index) {
        const auto matrix = tet_p2_local_stiffness(
            caches[tet_index].volume_m3,
            barycentric_gradients(caches[tet_index]));
        const auto& dofs = result.topology.element_dofs[tet_index];
        for (std::size_t row = 0; row < 10; ++row) {
            double null_sum = 0.0;
            for (std::size_t column = 0; column < 10; ++column) {
                const double value = matrix[row][column];
                if (std::abs(value - matrix[column][row])
                    > 1e-12 * std::max({1.0, std::abs(value), std::abs(matrix[column][row])})) {
                    throw std::runtime_error("fem_tet P2 local stiffness is not symmetric");
                }
                null_sum += value;
                full_rows[dofs[row]].push_back(P2SparseEntry{dofs[column], value});
            }
            double row_scale = 0.0;
            for (const double value : matrix[row]) {
                row_scale += std::abs(value);
            }
            if (std::abs(null_sum) > 1e-12 * std::max(row_scale, 1e-30)) {
                throw std::runtime_error(
                    "fem_tet P2 local stiffness does not preserve the constant null mode");
            }
        }
    }
    compress_p2_sparse_rows(full_rows);
    for (std::size_t row = 0; row < full_rows.size(); ++row) {
        for (const auto& entry : full_rows[row]) {
            if (!std::isfinite(entry.value)) {
                throw std::runtime_error(
                    "fem_tet P2 global stiffness contains a non-finite coefficient");
            }
            const auto& transpose_row = full_rows[entry.column];
            const auto transpose = std::lower_bound(
                transpose_row.begin(), transpose_row.end(), row,
                [](const auto& candidate, std::size_t column) {
                    return candidate.column < column;
                });
            if (transpose == transpose_row.end() || transpose->column != row
                || std::abs(entry.value - transpose->value)
                    > 1e-11 * std::max({1.0, std::abs(entry.value), std::abs(transpose->value)})) {
                throw std::runtime_error("fem_tet P2 global stiffness is not symmetric");
            }
        }
    }

    std::vector<char> dirichlet_mask(dof_count, 0);
    std::vector<double> dirichlet_values(dof_count, 0.0);
    std::vector<double> full_rhs(dof_count, 0.0);
    const auto assign_dirichlet = [&](std::size_t dof, double value) {
        if (dirichlet_mask[dof]
            && std::abs(dirichlet_values[dof] - value) > 1e-12) {
            throw std::runtime_error(
                "Conflicting fem_tet P2 Dirichlet potentials on a shared boundary DOF");
        }
        dirichlet_mask[dof] = 1;
        dirichlet_values[dof] = value;
    };
    for (const auto& face : mesh.boundary_faces) {
        const auto* condition = find_face_condition(matches, face.physical_tag);
        if (condition == nullptr || condition->kind != BoundaryConditionKind::Dirichlet) {
            continue;
        }
        for (const auto dof : tet_p2_boundary_dofs(result.topology, face)) {
            assign_dirichlet(dof, condition->potential_V);
        }
    }
    if (std::none_of(dirichlet_mask.begin(), dirichlet_mask.end(),
                     [](char value) { return value != 0; })) {
        throw std::runtime_error("fem_tet P2 requires at least one Dirichlet boundary");
    }

    for (const auto& face : mesh.boundary_faces) {
        const auto* condition = find_face_condition(matches, face.physical_tag);
        if (condition == nullptr || condition->kind != BoundaryConditionKind::Neumann) {
            continue;
        }
        const auto dofs = tet_p2_boundary_dofs(result.topology, face);
        const auto load = tet_p2_constant_neumann_load(
            triangle_area(mesh, face), condition->normal_dphi_dn_V_per_m);
        for (std::size_t local = 0; local < dofs.size(); ++local) {
            full_rhs[dofs[local]] += load[local];
        }
    }

    std::vector<int> floating_group_by_dof(dof_count, -1);
    std::vector<P2FloatingBoundaryGroup> floating_groups;
    for (const auto& match : matches) {
        if (match.condition.kind != BoundaryConditionKind::FloatingPotential) {
            continue;
        }
        const int group_index = static_cast<int>(floating_groups.size());
        P2FloatingBoundaryGroup group;
        group.net_charge_C = match.condition.floating_net_charge_C;
        for (const auto& face : mesh.boundary_faces) {
            if (face.physical_tag != match.physical_tag) {
                continue;
            }
            for (const auto dof : tet_p2_boundary_dofs(result.topology, face)) {
                if (dirichlet_mask[dof]) {
                    throw std::invalid_argument(
                        "fem_tet P2 floating and Dirichlet boundaries overlap on a DOF");
                }
                auto& assigned = floating_group_by_dof[dof];
                if (assigned == group_index) {
                    continue;
                }
                if (assigned >= 0) {
                    throw std::invalid_argument(
                        "fem_tet P2 floating boundaries overlap on a DOF");
                }
                assigned = group_index;
                group.dofs.push_back(dof);
            }
        }
        if (group.dofs.empty()) {
            throw std::invalid_argument(
                "fem_tet P2 floating boundary selects no unconstrained DOFs");
        }
        floating_groups.push_back(std::move(group));
    }

    std::vector<std::size_t> unknown(dof_count, std::numeric_limits<std::size_t>::max());
    std::size_t unknown_count = 0;
    for (std::size_t group = 0; group < floating_groups.size(); ++group) {
        const std::size_t group_unknown = unknown_count++;
        for (const auto dof : floating_groups[group].dofs) {
            unknown[dof] = group_unknown;
        }
    }
    for (std::size_t dof = 0; dof < dof_count; ++dof) {
        if (!dirichlet_mask[dof] && floating_group_by_dof[dof] < 0) {
            unknown[dof] = unknown_count++;
        }
    }
    std::vector<std::vector<P2SparseEntry>> rows(unknown_count);
    std::vector<double> rhs(unknown_count, 0.0);
    for (std::size_t full_row = 0; full_row < dof_count; ++full_row) {
        if (dirichlet_mask[full_row]) {
            continue;
        }
        const std::size_t row = unknown[full_row];
        rhs[row] += full_rhs[full_row];
        for (const auto& entry : full_rows[full_row]) {
            if (dirichlet_mask[entry.column]) {
                rhs[row] -= entry.value * dirichlet_values[entry.column];
            } else {
                rows[row].push_back(P2SparseEntry{unknown[entry.column], entry.value});
            }
        }
    }
    for (std::size_t group = 0; group < floating_groups.size(); ++group) {
        rhs[group] += floating_groups[group].net_charge_C / EPSILON_0;
    }
    full_rows.clear();
    full_rows.shrink_to_fit();
    compress_p2_sparse_rows(rows);
    for (const auto& row : rows) {
        result.diagnostics.matrix_nonzeros += row.size();
    }
    result.diagnostics.assembly_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - assembly_start).count();

    const auto solve_start = std::chrono::steady_clock::now();
    const auto reduced = p2_preconditioned_conjugate_gradient(
        rows, rhs, numerics, result.diagnostics);
    result.diagnostics.solve_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - solve_start).count();
    result.diagnostics.peak_rss_mib = peak_rss_mib();
    result.potential_V.assign(dof_count, 0.0);
    for (std::size_t dof = 0; dof < dof_count; ++dof) {
        result.potential_V[dof] = dirichlet_mask[dof]
            ? dirichlet_values[dof]
            : reduced[unknown[dof]];
    }
    return result;
}

std::array<double, 4> barycentric(const TetMesh& mesh, const TetCache& tet, const Vec3& point) {
    (void)mesh;
    std::array<double, 4> values{};
    for (int local = 0; local < 4; ++local) {
        const auto& coeff = tet.shape_coeff[static_cast<std::size_t>(local)];
        values[static_cast<std::size_t>(local)] =
            coeff[0] + coeff[1] * point.x + coeff[2] * point.y + coeff[3] * point.z;
    }
    return values;
}

// Native point containment has its original binary64 roundoff allowance,
// distinct from the legacy Cartesian-export containment policy below.
bool contains_native_barycentric(const std::array<double, 4>& values) {
    constexpr double roundoff = 64. * std::numeric_limits<double>::epsilon();
    for (double w : values)
        if (!std::isfinite(w) || w < -roundoff || w > 1. + roundoff) return false;
    return true;
}

bool contains_barycentric(const std::array<double, 4>& values) {
    double sum = 0.0;
    for (const auto value : values) {
        if (value < -BARYCENTRIC_TOLERANCE || value > 1.0 + BARYCENTRIC_TOLERANCE) {
            return false;
        }
        sum += value;
    }
    return std::abs(sum - 1.0) <= 1e-8;
}

bool passes_aabb(const TetCache& tet, const Vec3& point) {
    return point.x >= tet.x_min_m - BARYCENTRIC_TOLERANCE
           && point.x <= tet.x_max_m + BARYCENTRIC_TOLERANCE
           && point.y >= tet.y_min_m - BARYCENTRIC_TOLERANCE
           && point.y <= tet.y_max_m + BARYCENTRIC_TOLERANCE
           && point.z >= tet.z_min_m - BARYCENTRIC_TOLERANCE
           && point.z <= tet.z_max_m + BARYCENTRIC_TOLERANCE;
}

const TetCache* find_containing_tet_in_candidates(
    const TetMesh& mesh,
    const std::vector<TetCache>& caches,
    const Vec3& point,
    const std::vector<int>& candidates,
    std::array<double, 4>& bary) {
    for (const int candidate : candidates) {
        if (candidate < 0 || static_cast<std::size_t>(candidate) >= caches.size()) {
            continue;
        }
        const auto& tet = caches[static_cast<std::size_t>(candidate)];
        if (!passes_aabb(tet, point)) {
            continue;
        }
        bary = barycentric(mesh, tet, point);
        if (contains_barycentric(bary)) {
            return &tet;
        }
    }
    return nullptr;
}

void collect_spatial_candidates(const TetSpatialIndex& index,
                                const Vec3& point,
                                std::vector<int>& candidates,
                                std::vector<int>& marks,
                                int& mark_token) {
    candidates.clear();
    if (index.bins.empty()) {
        return;
    }
    if (point.x < index.x_min_m - BARYCENTRIC_TOLERANCE
        || point.x > index.x_max_m + BARYCENTRIC_TOLERANCE
        || point.y < index.y_min_m - BARYCENTRIC_TOLERANCE
        || point.y > index.y_max_m + BARYCENTRIC_TOLERANCE
        || point.z < index.z_min_m - BARYCENTRIC_TOLERANCE
        || point.z > index.z_max_m + BARYCENTRIC_TOLERANCE) {
        return;
    }

    ++mark_token;
    if (mark_token >= std::numeric_limits<int>::max() - 1) {
        std::fill(marks.begin(), marks.end(), 0);
        mark_token = 1;
    }

    const int ci = clamp_int(
        static_cast<int>(std::floor((point.x - index.x_min_m) / index.dx_m)), 0, index.nx - 1);
    const int cj = clamp_int(
        static_cast<int>(std::floor((point.y - index.y_min_m) / index.dy_m)), 0, index.ny - 1);
    const int ck = clamp_int(
        static_cast<int>(std::floor((point.z - index.z_min_m) / index.dz_m)), 0, index.nz - 1);

    // Neighbor bins cover points on cell boundaries and skinny tets spanning adjacent cells.
    for (int k = std::max(0, ck - 1); k <= std::min(index.nz - 1, ck + 1); ++k) {
        for (int j = std::max(0, cj - 1); j <= std::min(index.ny - 1, cj + 1); ++j) {
            for (int i = std::max(0, ci - 1); i <= std::min(index.nx - 1, ci + 1); ++i) {
                const auto& bin = index.bins[flat_bin_index(i, j, k, index.nx, index.ny)];
                for (const int tet_index : bin) {
                    const auto mark_idx = static_cast<std::size_t>(tet_index);
                    if (mark_idx >= marks.size() || marks[mark_idx] == mark_token) {
                        continue;
                    }
                    marks[mark_idx] = mark_token;
                    candidates.push_back(tet_index);
                }
            }
        }
    }
}

bool point_in_spatial_bounds(const TetSpatialIndex& index, const Vec3& point) {
    return !index.bins.empty()
           && point.x >= index.x_min_m - BARYCENTRIC_TOLERANCE
           && point.x <= index.x_max_m + BARYCENTRIC_TOLERANCE
           && point.y >= index.y_min_m - BARYCENTRIC_TOLERANCE
           && point.y <= index.y_max_m + BARYCENTRIC_TOLERANCE
           && point.z >= index.z_min_m - BARYCENTRIC_TOLERANCE
           && point.z <= index.z_max_m + BARYCENTRIC_TOLERANCE;
}

const TetCache* find_containing_tet(const TetMesh& mesh,
                                    const std::vector<TetCache>& caches,
                                    const TetSpatialIndex& spatial_index,
                                    const Vec3& point,
                                    std::vector<int>& candidates,
                                    std::vector<int>& marks,
                                    int& mark_token,
                                    std::array<double, 4>& bary) {
    if (!point_in_spatial_bounds(spatial_index, point)) {
        return nullptr;
    }

    collect_spatial_candidates(spatial_index, point, candidates, marks, mark_token);
    if (const auto* tet =
            find_containing_tet_in_candidates(mesh, caches, point, candidates, bary)) {
        return tet;
    }

    // Fallback preserves exact old behavior if the coarse bins miss a boundary case.
    candidates.resize(caches.size());
    std::iota(candidates.begin(), candidates.end(), 0);
    if (const auto* tet =
            find_containing_tet_in_candidates(mesh, caches, point, candidates, bary)) {
        return tet;
    }
    return nullptr;
}

FieldArray sample_field_array(const TetMesh& mesh, const std::vector<TetCache>& caches,
                              const TetSpatialIndex& spatial_index, const std::vector<double>& phi,
                              const SolverGridSpec& grid, int element_order,
                              const TetP2Topology* p2_topology) {
    if (element_order == 2 && p2_topology == nullptr) {
        throw std::runtime_error("P2 sampling requires P2 topology");
    }
    FieldArray field;
    field.xs = grid.x_m;
    field.ys = grid.y_m;
    field.zs = grid.z_m;
    field.nx = field.xs.size();
    field.ny = field.ys.size();
    field.nz = field.zs.size();
    const auto total = field.nx * field.ny * field.nz;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    field.Ex.assign(total, nan);
    field.Ey.assign(total, nan);
    field.Ez.assign(total, nan);
    field.phi.assign(total, nan);
    field.valid_mask.assign(total, 0);

    // Each output grid point is sampled from the containing tetrahedron; outside points stay zero.
#pragma omp parallel
    {
        std::vector<int> local_candidates;
        std::vector<int> local_marks(caches.size(), 0);
        int local_mark_token = 0;

#pragma omp for collapse(3)
        for (std::ptrdiff_t k = 0; k < static_cast<std::ptrdiff_t>(field.nz); ++k) {
            for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(field.ny); ++j) {
                for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(field.nx); ++i) {
                    const auto ii = static_cast<std::size_t>(i);
                    const auto jj = static_cast<std::size_t>(j);
                    const auto kk = static_cast<std::size_t>(k);
                    const std::size_t idx = ii + field.nx * (jj + field.ny * kk);
                    const Vec3 point{field.xs[ii], field.ys[jj], field.zs[kk]};
                    std::array<double, 4> weights{};
                    const auto* tet = find_containing_tet(
                        mesh,
                        caches,
                        spatial_index,
                        point,
                        local_candidates,
                        local_marks,
                        local_mark_token,
                        weights);
                    if (tet == nullptr) {
                        continue;
                    }

                    field.valid_mask[idx] = 1;
                    if (element_order == 2) {
                        const auto tet_index = static_cast<std::size_t>(tet - caches.data());
                        std::array<double, 10> local_potential{};
                        for (std::size_t local = 0; local < local_potential.size(); ++local) {
                            local_potential[local] =
                                phi[p2_topology->element_dofs[tet_index][local]];
                        }
                        const auto evaluated = evaluate_tet_p2(
                            weights, barycentric_gradients(*tet), local_potential);
                        field.phi[idx] = evaluated.potential_V;
                        field.Ex[idx] = evaluated.electric_field_V_per_m.x;
                        field.Ey[idx] = evaluated.electric_field_V_per_m.y;
                        field.Ez[idx] = evaluated.electric_field_V_per_m.z;
                    } else {
                        Vec3 grad_phi;
                        double phi_value = 0.0;
                        for (int local = 0; local < 4; ++local) {
                            const int node = tet->nodes[static_cast<std::size_t>(local)];
                            const double value = phi[static_cast<std::size_t>(node)];
                            const auto& grad = tet->grad[static_cast<std::size_t>(local)];
                            phi_value += weights[static_cast<std::size_t>(local)] * value;
                            grad_phi.x += value * grad[0];
                            grad_phi.y += value * grad[1];
                            grad_phi.z += value * grad[2];
                        }
                        field.phi[idx] = phi_value;
                        field.Ex[idx] = -grad_phi.x;
                        field.Ey[idx] = -grad_phi.y;
                        field.Ez[idx] = -grad_phi.z;
                    }
                }
            }
        }
    }
    field.metadata.fem_element_order = element_order;
    field.metadata.geometric_element_order = 1;
    field.metadata.potential_basis = element_order == 2 ? "P2" : "P1";
    field.metadata.field_source = "direct_fem_gradient";
    return field;
}

class SolvedTetField final : public ISolvedTetField {
public:
    SolvedTetField(FieldMapMetadata metadata,
                   TetMesh mesh,
                   std::vector<TetCache> caches,
                   TetSpatialIndex spatial_index,
                   std::vector<double> phi,
                   int element_order,
                   std::optional<TetP2Topology> p2_topology)
        : metadata_(std::move(metadata)),
          mesh_(std::move(mesh)),
          caches_(std::move(caches)),
          spatial_index_(std::move(spatial_index)),
          phi_(std::move(phi)),
          element_order_(element_order),
          p2_topology_(std::move(p2_topology)) {}

    const FieldMapMetadata& metadata() const override {
        return metadata_;
    }

    FieldArray sample_cartesian(const SolverGridSpec& grid) const override {
        return sample_field_array(mesh_, caches_, spatial_index_, phi_, grid, element_order_,
                                  p2_topology_ ? &*p2_topology_ : nullptr);
    }

    std::optional<RotationalSymmetricFieldMap> native_rotational_field() const override {
        return std::nullopt;
    }

    const TetMesh& native_mesh() const override {
        return mesh_;
    }
    const TetP2Topology* native_p2_topology() const override {
        return p2_topology_ ? &*p2_topology_ : nullptr;
    }
    const std::vector<double>& native_potential() const override {
        return phi_;
    }

    TetPointEvaluation sample_point(const Vec3& point, TetQueryCache& cache) const override {
        if (cache.owner != identity_) {
            cache.owner = identity_;
            cache.tetrahedron_index = static_cast<std::size_t>(-1);
        }
        if (!std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z)) {
            throw std::invalid_argument("Non-finite native FEM query position");
        }
        std::array<double, 4> weights{};
        const TetCache* found = nullptr;
        const auto test = [&](std::size_t index) {
            ++cache.tested_tetrahedra;
            const auto& tet = caches_[index];
            if (!passes_aabb(tet, point))
                return false;
            weights = barycentric(mesh_, tet, point);
            return contains_native_barycentric(weights);
        };
        if (cache.tetrahedron_index < caches_.size() && test(cache.tetrahedron_index)) {
            found = &caches_[cache.tetrahedron_index];
            ++cache.locality_hits;
        } else if (point_in_spatial_bounds(spatial_index_, point)) {
            ++cache.indexed_queries;
            // Construction inserts each tetrahedron into every bin intersected
            // by its AABB. Neighbor bins also cover containment roundoff at a
            // bin boundary. No unrestricted mesh scan is needed on misses.
            const auto& s = spatial_index_;
            const int ci = clamp_int(static_cast<int>(std::floor((point.x - s.x_min_m) / s.dx_m)),
                                     0, s.nx - 1);
            const int cj = clamp_int(static_cast<int>(std::floor((point.y - s.y_min_m) / s.dy_m)),
                                     0, s.ny - 1);
            const int ck = clamp_int(static_cast<int>(std::floor((point.z - s.z_min_m) / s.dz_m)),
                                     0, s.nz - 1);
            for (int radius = 0; radius <= 1 && !found; ++radius) {
                for (int k = std::max(0, ck - radius);
                     k <= std::min(s.nz - 1, ck + radius) && !found; ++k) {
                    for (int j = std::max(0, cj - radius);
                         j <= std::min(s.ny - 1, cj + radius) && !found; ++j) {
                        for (int i = std::max(0, ci - radius);
                             i <= std::min(s.nx - 1, ci + radius) && !found; ++i) {
                            if (radius == 1 && i == ci && j == cj && k == ck)
                                continue;
                            for (int candidate : s.bins[flat_bin_index(i, j, k, s.nx, s.ny)]) {
                                if (test(static_cast<std::size_t>(candidate))) {
                                    cache.tetrahedron_index = static_cast<std::size_t>(candidate);
                                    found = &caches_[cache.tetrahedron_index];
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
        TetPointEvaluation sample;
        if (!found) {
            cache.tetrahedron_index = static_cast<std::size_t>(-1);
            return sample;
        }
        sample.valid = true;
        sample.tetrahedron_index = cache.tetrahedron_index;
        return evaluate_point(sample.tetrahedron_index, weights);
    }

    bool supports_segment(const Vec3& a, const Vec3& b, std::size_t last_cell,
                          const std::vector<std::array<double,4>>& contact_halfspaces) const override {
        // This fallback is only needed for final contact approaches whose
        // endpoints occupy different elements. Reuse the existing AABB index;
        // never scan the entire mesh or allocate mesh-sized per-query state.
        constexpr std::size_t maximum_bins = 4096, maximum_entries = 65536,
                              maximum_candidates = 4096, maximum_links = 65536;
        const auto admitted_endpoint = [&](std::size_t cell, const Vec3& point) {
            return cell < caches_.size() && passes_aabb(caches_[cell], point) &&
                   contains_native_barycentric(barycentric(mesh_, caches_[cell], point));
        };
        const bool last_admitted = !contact_halfspaces.empty() && contact_halfspaces.size()<=64 &&
                                   admitted_endpoint(last_cell,b);
        const auto& s = spatial_index_;
        const std::array<double, 3> p{a.x, a.y, a.z}, q{b.x, b.y, b.z},
            minimum{s.x_min_m, s.y_min_m, s.z_min_m},
            maximum{s.x_max_m, s.y_max_m, s.z_max_m}, spacing{s.dx_m, s.dy_m, s.dz_m};
        const std::array<int, 3> dimensions{s.nx, s.ny, s.nz};
        std::array<int, 3> lo{}, hi{};
        std::size_t bins = 1;
        for (unsigned axis = 0; axis < 3; ++axis) {
            if (!std::isfinite(p[axis]) || !std::isfinite(q[axis]) ||
                (p[axis] < minimum[axis] || p[axis] > maximum[axis]) ||
                ((!last_admitted) && (q[axis] < minimum[axis] || q[axis] > maximum[axis])) ||
                !(spacing[axis] > 0.)) return false;
            const double lower_coordinate = std::max(minimum[axis], std::min(p[axis], q[axis]));
            const double upper_coordinate = std::min(maximum[axis], std::max(p[axis], q[axis]));
            if (lower_coordinate > upper_coordinate) return false;
            const double lower = (lower_coordinate - minimum[axis]) / spacing[axis];
            const double upper = (upper_coordinate - minimum[axis]) / spacing[axis];
            if (!std::isfinite(lower) || !std::isfinite(upper)) return false;
            // Neighbor bins cover floating-point bin-boundary assignment only;
            // they do not enlarge any geometric support interval.
            lo[axis] = std::max(0, static_cast<int>(std::floor(lower)) - 1);
            hi[axis] = std::min(dimensions[axis] - 1, static_cast<int>(std::floor(upper)) + 1);
            bins *= static_cast<std::size_t>(hi[axis] - lo[axis] + 1);
            if (bins > maximum_bins) return false;
        }
        std::set<std::size_t> candidates;
        std::size_t entries = 0;
        for (int k = lo[2]; k <= hi[2]; ++k)
            for (int j = lo[1]; j <= hi[1]; ++j)
                for (int i = lo[0]; i <= hi[0]; ++i)
                    for (int index : s.bins[flat_bin_index(i, j, k, s.nx, s.ny)]) {
                        if (++entries > maximum_entries) return false;
                        candidates.insert(static_cast<std::size_t>(index));
                        if (candidates.size() > maximum_candidates) return false;
                    }
        using namespace segment_detail;
        Arithmetic arithmetic;
        const auto start = Arithmetic::point(a), end = Arithmetic::point(b);
        struct Covered { std::size_t tet; Interval interval; };
        std::vector<Covered> covered;
        std::unordered_map<int, std::vector<std::size_t>> incident;
        for (auto index : candidates) {
            const auto& tet = mesh_.tets[index];
            std::array<Point, 4> vertices;
            for (unsigned n = 0; n < 4; ++n)
                vertices[n] = Arithmetic::point(mesh_.nodes[tet.nodes[n]]);
            auto interval = arithmetic.clip(vertices, start, end);
            if (!interval) continue;
            // Never fill a vacuum gap, including a curved faceted gap at the
            // target. Only retain already-admitted contact roundoff AFTER an
            // exact proof that the entire remaining suffix is in conductor.
            if (index == last_cell && last_admitted &&
                arithmetic.suffix_inside_conductor(start,end,interval->upper,contact_halfspaces))
                interval->upper = Fraction{Integer::one(), Integer::one()};
            const auto position = covered.size();
            covered.push_back({index, std::move(*interval)});
            for (int vertex : tet.nodes) incident[vertex].push_back(position);
        }
        // Every queued interval is connected to parameter zero through exact
        // overlapping/touching intervals and shared mesh nodes. Shared faces,
        // edges and vertices all work; disconnected components cannot bridge a
        // gap, even one below floating-point containment tolerances.
        const Fraction zero, one{Integer::one(), Integer::one()};
        std::vector<unsigned char> seen(covered.size(), 0);
        std::vector<std::size_t> queue;
        for (std::size_t i = 0; i < covered.size(); ++i)
            if (arithmetic.compare(covered[i].interval.lower, zero) == 0) {
                seen[i] = 1;
                queue.push_back(i);
            }
        std::size_t links = 0;
        for (std::size_t head = 0; head < queue.size(); ++head) {
            const auto current = queue[head];
            const auto& interval = covered[current].interval;
            if (arithmetic.compare(interval.upper, one) == 0) return true;
            for (int vertex : mesh_.tets[covered[current].tet].nodes)
                for (auto next : incident.at(vertex)) {
                    if (++links > maximum_links) return false;
                    if (seen[next]) continue;
                    const auto& other = covered[next].interval;
                    if (arithmetic.compare(other.lower, interval.upper) <= 0 &&
                        arithmetic.compare(interval.lower, other.upper) <= 0) {
                        seen[next] = 1;
                        queue.push_back(next);
                    }
                }
        }
        return false;
    }

    TetPointEvaluation evaluate_point(std::size_t index,
                                      const std::array<double, 4>& weights) const {
        const auto& tet = caches_[index];
        TetPointEvaluation sample;
        sample.valid = true;
        sample.tetrahedron_index = index;
        if (element_order_ == 2) {
            std::array<double, 10> local{};
            for (std::size_t i = 0; i < local.size(); ++i)
                local[i] = phi_[p2_topology_->element_dofs[sample.tetrahedron_index][i]];
            const auto value = evaluate_tet_p2(weights, barycentric_gradients(tet), local);
            sample.potential_V = value.potential_V;
            sample.electric_field_V_per_m = value.electric_field_V_per_m;
        } else {
            for (std::size_t i = 0; i < 4; ++i) {
                const double value = phi_[static_cast<std::size_t>(tet.nodes[i])];
                sample.potential_V += weights[i] * value;
                sample.electric_field_V_per_m.x -= value * tet.grad[i][0];
                sample.electric_field_V_per_m.y -= value * tet.grad[i][1];
                sample.electric_field_V_per_m.z -= value * tet.grad[i][2];
            }
        }
        const auto& e = sample.electric_field_V_per_m;
        if (!std::isfinite(sample.potential_V) || !std::isfinite(e.x) || !std::isfinite(e.y) ||
            !std::isfinite(e.z))
            throw std::runtime_error("Non-finite native FEM field data");
        return sample;
    }

    std::vector<TetPointEvaluation> sample_points(
        const std::vector<Vec3>& points) const override {
        std::vector<TetPointEvaluation> samples;
        samples.reserve(points.size());
        std::vector<int> candidates;
        std::vector<int> marks(caches_.size(), 0);
        int mark_token = 0;
        for (const auto& point : points) {
            std::array<double, 4> weights{};
            const auto* tet = find_containing_tet(
                mesh_,
                caches_,
                spatial_index_,
                point,
                candidates,
                marks,
                mark_token,
                weights);
            TetPointEvaluation sample;
            if (tet == nullptr) {
                samples.push_back(sample);
                continue;
            }
            sample = evaluate_point(static_cast<std::size_t>(tet - caches_.data()), weights);
            samples.push_back(sample);
        }
        return samples;
    }

  private:
    const std::uint64_t identity_ = g_native_field_identity.fetch_add(1);
    FieldMapMetadata metadata_;
    TetMesh mesh_;
    std::vector<TetCache> caches_;
    TetSpatialIndex spatial_index_;
    std::vector<double> phi_;
    int element_order_ = 1;
    std::optional<TetP2Topology> p2_topology_;
};

bool supports_boundary_condition(const PreparedBoundaryCondition& condition) {
    return condition.region == BoundaryRegion::MeshPhysicalGroup
           && (condition.kind == BoundaryConditionKind::Dirichlet
               || condition.kind == BoundaryConditionKind::Neumann
               || condition.kind == BoundaryConditionKind::FloatingPotential);
}

} // namespace

std::unique_ptr<ISolvedTetField> restore_tet_field(TetMesh mesh, std::vector<double> potential_V,
                                                   int element_order,
                                                   std::size_t maximum_index_entries) {
    if (element_order != 1 && element_order != 2)
        throw std::invalid_argument("Native FEM element order must be 1 or 2");
    if (mesh.nodes.empty() || mesh.tets.empty())
        throw std::invalid_argument("Empty native FEM mesh");
    for (const auto& p : mesh.nodes)
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
            throw std::invalid_argument("Non-finite native FEM vertex");
    for (const auto& tet : mesh.tets)
        for (int node : tet.nodes)
            if (node < 0 || static_cast<std::size_t>(node) >= mesh.nodes.size())
                throw std::invalid_argument("Invalid native FEM connectivity");
    std::optional<TetP2Topology> topology;
    if (element_order == 2)
        topology = build_tet_p2_topology(mesh);
    const auto count = topology ? topology->total_dofs() : mesh.nodes.size();
    if (potential_V.size() != count)
        throw std::invalid_argument("Native FEM coefficient count mismatch");
    for (double value : potential_V)
        if (!std::isfinite(value))
            throw std::invalid_argument("Non-finite native FEM coefficient");
    auto caches = build_tet_caches(mesh);
    for (const auto& tet : caches) {
        if (!std::isfinite(tet.volume_m3))
            throw std::invalid_argument("Invalid native tetrahedron volume");
        for (const auto& row : tet.shape_coeff)
            for (double value : row)
                if (!std::isfinite(value))
                    throw std::invalid_argument("Invalid native affine geometry");
    }
    auto index = build_tet_spatial_index(caches, maximum_index_entries);
    FieldMapMetadata metadata;
    metadata.source_backend = "fem_tet";
    metadata.fem_element_order = element_order;
    metadata.geometric_element_order = 1;
    metadata.potential_basis = element_order == 2 ? "P2" : "P1";
    metadata.field_source = "direct_fem_gradient";
    return std::make_unique<SolvedTetField>(std::move(metadata), std::move(mesh), std::move(caches),
                                            std::move(index), std::move(potential_V), element_order,
                                            std::move(topology));
}

struct FemTetReactionSolver::Impl {
    FemReactionTimings timings;
    TetMesh mesh;
    std::vector<TetCache> caches;
    TetSpatialIndex index;
    std::vector<BoundaryMatch> matches;
    SolverNumerics numerics;
    P1ReducedSystem reduced;
    std::set<std::array<int, 3>> boundary_faces;
    std::vector<char> boundary_nodes;
    std::size_t boundary_node_count = 0;
    std::vector<int> candidates;
    std::vector<int> marks;
    int token = 0;

    explicit Impl(const PreparedFieldProblem& problem) : numerics(problem.numerics) {
        if (!FemTetBackend{}.supports(problem) || problem.fem_element_order != 1 ||
            !std::isfinite(numerics.tolerance) || numerics.tolerance <= 0.0 ||
            numerics.tolerance >= 1.0 || numerics.max_iterations < 1)
            throw std::invalid_argument("Reaction solve requires a valid P1 FEM problem");
        for (const auto& boundary : problem.boundaries)
            if (boundary.kind != BoundaryConditionKind::Dirichlet)
                throw std::invalid_argument("Reaction solve supports fixed Dirichlet boundaries only");
        mesh = load_gmsh2_tet_mesh(problem.mesh_file);
        matches = map_boundary_conditions(mesh, problem.boundaries);
        // Applied voltages belong to the external field, not this reaction solve.
        for (auto& match : matches)
            match.condition.potential_V = 0.0;
        boundary_nodes.assign(mesh.nodes.size(), 0);
        for (const auto& face : mesh.boundary_faces) {
            if (!find_face_condition(matches, face.physical_tag))
                throw std::invalid_argument("Reaction solve requires every mesh boundary to be Dirichlet");
            auto nodes = face.nodes;
            std::sort(nodes.begin(), nodes.end());
            if (!boundary_faces.insert(nodes).second)
                throw std::invalid_argument("Duplicate reaction mesh boundary face");
            for (const auto node : nodes)
                boundary_nodes[static_cast<std::size_t>(node)] = 1;
        }
        std::map<std::array<int, 3>, int> face_counts;
        for (const auto& tet : mesh.tets)
            for (int opposite = 0; opposite < 4; ++opposite) {
                std::array<int, 3> face{};
                int next = 0;
                for (int local = 0; local < 4; ++local)
                    if (local != opposite) face[next++] = tet.nodes[local];
                std::sort(face.begin(), face.end());
                ++face_counts[face];
            }
        std::set<std::array<int, 3>> exterior;
        for (const auto& [face, count] : face_counts) {
            if (count == 1) exterior.insert(face);
            if (count > 2) throw std::invalid_argument("Nonmanifold reaction mesh");
        }
        if (exterior.empty() || exterior != boundary_faces)
            throw std::invalid_argument("Reaction mesh must describe its complete exterior boundary");
        boundary_node_count = std::count(boundary_nodes.begin(), boundary_nodes.end(), 1);
        caches = build_tet_caches(mesh);
        index = build_tet_spatial_index(caches);
        marks.assign(caches.size(), 0);
        std::vector<int> node_unknown(mesh.nodes.size(), -1);
        int unknown_count = 0;
        for (std::size_t node = 0; node < mesh.nodes.size(); ++node)
            if (!boundary_nodes[node]) node_unknown[node] = unknown_count++;
        reduced = reduce_p1_system(assemble_p1_stiffness(mesh, caches), node_unknown,
                                  boundary_nodes, static_cast<std::size_t>(unknown_count));
    }

    const TetCache& locate_interior(const Vec3& point, std::array<double, 4>& weights) {
        if (!std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z))
            throw std::invalid_argument("Non-finite reaction source or target");
        const auto* tet = find_containing_tet(mesh, caches, index, point,
                                              candidates, marks, token, weights);
        if (!tet) throw std::invalid_argument("Reaction source or target outside vacuum mesh");
        for (int opposite = 0; opposite < 4; ++opposite) {
            if (weights[opposite] > BARYCENTRIC_TOLERANCE) continue;
            std::array<int, 3> face{};
            int next = 0;
            for (int local = 0; local < 4; ++local)
                if (local != opposite) face[next++] = tet->nodes[local];
            std::sort(face.begin(), face.end());
            if (boundary_faces.count(face))
                throw std::invalid_argument("Reaction source or target touches a mesh boundary");
        }
        return *tet;
    }
};

FemTetReactionSolver::FemTetReactionSolver(const PreparedFieldProblem& problem)
    : impl_(std::make_unique<Impl>(problem)) {}
FemTetReactionSolver::~FemTetReactionSolver() = default;

const FemReactionTimings& FemTetReactionSolver::last_timings() const { return impl_->timings; }

std::vector<Vec3> FemTetReactionSolver::electric_fields(
    const std::vector<TetPointCharge>& sources, const std::vector<Vec3>& targets) {
    const auto samples = sample_response(sources, targets);
    std::vector<Vec3> fields;
    fields.reserve(samples.size());
    for (const auto& sample : samples) fields.push_back(sample.electric_field_V_per_m);
    return fields;
}

std::vector<TetPointEvaluation> FemTetReactionSolver::sample_response(
    const std::vector<TetPointCharge>& sources, const std::vector<Vec3>& targets) {
    auto& p = *impl_;
    using Clock = std::chrono::steady_clock;
    auto begin = Clock::now();
    p.timings = {};
    p.timings.mesh_nodes = p.mesh.nodes.size();
    p.timings.mesh_tets = p.mesh.tets.size();
    p.timings.boundary_nodes = p.boundary_node_count;
    p.timings.free_dofs = p.reduced.rows.size();
    for (const auto& source : sources) {
        if (!std::isfinite(source.charge_C))
            throw std::invalid_argument("Non-finite reaction source charge");
        std::array<double, 4> weights{};
        p.locate_interior(source.position_m, weights);
    }
    std::vector<const TetCache*> target_tets;
    std::vector<std::array<double, 4>> target_weights;
    for (const auto& target : targets) {
        std::array<double, 4> weights{};
        target_tets.push_back(&p.locate_interior(target, weights));
        target_weights.push_back(weights);
    }
    p.timings.locate_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    begin = Clock::now();
    std::vector<double> values(p.mesh.nodes.size(), 0.0);
    for (std::size_t node = 0; node < values.size(); ++node) {
        if (!p.boundary_nodes[node]) continue;
        for (const auto& source : sources) {
            const auto delta = p.mesh.nodes[node] - source.position_m;
            const double radius = std::hypot(delta.x, delta.y, delta.z);
            if (!(radius > 0.0)) throw std::invalid_argument("Source on a boundary node");
            values[node] -= COULOMB_CONST * source.charge_C / radius;
        }
        if (!std::isfinite(values[node]))
            throw std::invalid_argument("Reaction boundary potential overflow");
    }
    p.timings.boundary_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    begin = Clock::now();
    std::vector<double> rhs(p.reduced.rows.size(), 0.0);
    apply_p1_boundary_load(p.reduced, values, rhs);
    const auto solution = conjugate_gradient(p.reduced.rows, rhs, p.numerics.tolerance,
                                              p.numerics.max_iterations);
    auto phi = values;
    for (std::size_t node = 0; node < phi.size(); ++node) {
        const int unknown = p.reduced.node_unknown[node];
        if (unknown >= 0) phi[node] = solution[static_cast<std::size_t>(unknown)];
    }
    p.timings.solve_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    begin = Clock::now();
    std::vector<TetPointEvaluation> samples;
    samples.reserve(targets.size());
    for (std::size_t i = 0; i < target_tets.size(); ++i) {
        const auto* tet = target_tets[i];
        Vec3 field;
        double potential = 0.0;
        for (int local = 0; local < 4; ++local) {
            const double value = phi[static_cast<std::size_t>(tet->nodes[local])];
            potential += target_weights[i][local] * value;
            field.x -= value * tet->grad[local][0];
            field.y -= value * tet->grad[local][1];
            field.z -= value * tet->grad[local][2];
        }
        if (!std::isfinite(potential) || !std::isfinite(field.x) || !std::isfinite(field.y) || !std::isfinite(field.z))
            throw std::runtime_error("Non-finite FEM reaction field");
        samples.push_back({potential, field, static_cast<std::size_t>(tet - p.caches.data()), true});
    }
    p.timings.sample_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    return samples;
}

std::vector<Vec3> FemTetReactionSolver::energy_consistent_fields(
    const std::vector<TetPointCharge>& sources) {
    std::vector<Vec3> points;
    points.reserve(sources.size());
    for (const auto& source : sources) points.push_back(source.position_m);
    const auto samples = sample_response(sources, points);
    auto& p = *impl_;
    using Clock = std::chrono::steady_clock;
    auto begin = Clock::now();
    // U=1/2 d^T phi, phi_f=-A^-1 K_fb g. Thus the boundary
    // sensitivity is w=d_b-K_fb^T A^-1 d_f. A is symmetric.
    std::vector<double> deposited(p.mesh.nodes.size(), 0.0);
    for (const auto& source : sources) {
        std::array<double, 4> weights{};
        const auto& tet = p.locate_interior(source.position_m, weights);
        for (int local = 0; local < 4; ++local)
            deposited[static_cast<std::size_t>(tet.nodes[local])] += source.charge_C * weights[local];
    }
    std::vector<double> rhs(p.reduced.rows.size(), 0.0);
    for (std::size_t node = 0; node < deposited.size(); ++node) {
        if (!std::isfinite(deposited[node])) throw std::runtime_error("Reaction adjoint load overflow");
        const int unknown = p.reduced.node_unknown[node];
        if (unknown >= 0) rhs[static_cast<std::size_t>(unknown)] = deposited[node];
    }
    p.timings.locate_seconds += std::chrono::duration<double>(Clock::now() - begin).count();
    begin = Clock::now();
    const auto adjoint = conjugate_gradient(p.reduced.rows, rhs, p.numerics.tolerance,
                                            p.numerics.max_iterations);
    p.timings.solve_seconds += std::chrono::duration<double>(Clock::now() - begin).count();
    begin = Clock::now();
    auto sensitivity = deposited;
    for (std::size_t row = 0; row < adjoint.size(); ++row)
        for (const auto& entry : p.reduced.boundary_rows[row])
            sensitivity[static_cast<std::size_t>(entry.column)] -= entry.value * adjoint[row];
    std::vector<Vec3> fields;
    fields.reserve(sources.size());
    for (std::size_t i = 0; i < sources.size(); ++i) {
        auto field = samples[i].electric_field_V_per_m * 0.5;
        // -1/(2q_i) w^T dg/dx_i = k/2 sum_b w_b (b-x_i)/|b-x_i|^3.
        // Do not divide by particle charge: neutral probes remain well defined.
        for (std::size_t node = 0; node < sensitivity.size(); ++node) {
            if (!p.boundary_nodes[node]) continue;
            const auto delta = p.mesh.nodes[node] - sources[i].position_m;
            const double radius = std::hypot(delta.x, delta.y, delta.z);
            field += (delta / radius) * (0.5 * COULOMB_CONST * sensitivity[node] / radius / radius);
        }
        if (!std::isfinite(field.x) || !std::isfinite(field.y) || !std::isfinite(field.z))
            throw std::runtime_error("Non-finite energy-consistent reaction field");
        fields.push_back(field);
    }
    p.timings.sample_seconds += std::chrono::duration<double>(Clock::now() - begin).count();
    return fields;
}

std::string FemTetBackend::name() const {
    return "fem_tet";
}

bool FemTetBackend::supports(const PreparedFieldProblem& problem) const {
    if (problem.backend != FieldSolverBackendKind::FemTet
        || problem.geometry != GeometryKind::ImportedMesh
        || !problem.is_valid()) {
        return false;
    }
    if (problem.fem_element_order != 1 && problem.fem_element_order != 2) {
        return false;
    }
    return std::all_of(problem.boundaries.begin(), problem.boundaries.end(),
                       supports_boundary_condition);
}

std::unique_ptr<ISolvedField> FemTetBackend::solve(const PreparedFieldProblem& problem) {
    return solve_with_point_charges(problem, {});
}

std::unique_ptr<ISolvedField> FemTetBackend::solve_with_point_charges(
    const PreparedFieldProblem& problem, const std::vector<TetPointCharge>& sources) {
    if (!supports(problem)) {
        throw std::runtime_error(
            "fem_tet supports imported tetra meshes; element_order=1 supports "
            "Dirichlet/Neumann/floating physical groups and element_order=2 supports "
            "Dirichlet/Neumann/floating physical groups");
    }

    if (!sources.empty() && problem.fem_element_order != 1) {
        throw std::invalid_argument("Point-charge source assembly currently requires P1 tetrahedra");
    }
    auto mesh = load_gmsh2_tet_mesh(problem.mesh_file);
    const auto matches = map_boundary_conditions(mesh, problem.boundaries);
    auto caches = build_tet_caches(mesh);
    auto spatial_index = build_tet_spatial_index(caches);
    std::vector<double> source_load(mesh.nodes.size(), 0.0);
    std::vector<int> candidates;
    std::vector<int> marks(caches.size(), 0);
    int mark_token = 0;
    for (const auto& source : sources) {
        const auto& point = source.position_m;
        if (!std::isfinite(source.charge_C) || !std::isfinite(point.x) ||
            !std::isfinite(point.y) || !std::isfinite(point.z)) {
            throw std::invalid_argument("Non-finite FEM point-charge source");
        }
        std::array<double, 4> weights{};
        const auto* tet = find_containing_tet(
            mesh, caches, spatial_index, point, candidates, marks, mark_token, weights);
        if (tet == nullptr) {
            throw std::invalid_argument("FEM point-charge source lies outside the vacuum mesh");
        }
        // Remove containment-roundoff excursions and retain partition of unity.
        double sum = 0.0;
        for (auto& weight : weights) {
            weight = std::clamp(weight, 0.0, 1.0);
            sum += weight;
        }
        for (std::size_t local = 0; local < weights.size(); ++local) {
            auto& load = source_load[static_cast<std::size_t>(tet->nodes[local])];
            load += (source.charge_C / EPSILON_0) * (weights[local] / sum);
            if (!std::isfinite(load)) {
                throw std::invalid_argument("FEM point-charge load overflow");
            }
        }
    }
    std::vector<double> phi;
    std::optional<TetP2Topology> p2_topology;
    SolveDiagnostics diagnostics;
    if (problem.fem_element_order == 2) {
        auto p2 = solve_laplace_p2(mesh, caches, matches, problem.numerics);
        phi = std::move(p2.potential_V);
        p2_topology = std::move(p2.topology);
        diagnostics = p2.diagnostics;
    } else {
        phi = solve_laplace(mesh, caches, matches, problem.numerics, source_load, diagnostics);
        diagnostics.peak_rss_mib = peak_rss_mib();
    }
    FieldMapMetadata metadata;
    metadata.source_backend = name();
    metadata.solver_algorithm = "conjugate_gradient";
    metadata.solver_preconditioner = problem.fem_element_order == 2 ? problem.numerics.preconditioner : "none";
    metadata.solver_stopping_measure = "recursive_residual_l2_relative_to_rhs";
    metadata.solver_converged = 1;
    metadata.geometry_kind = "imported_mesh";
    metadata.source_mesh_file = problem.mesh_file;
    metadata.solver_tolerance = problem.numerics.tolerance;
    metadata.solver_max_iterations = problem.numerics.max_iterations;
    metadata.fem_element_order = problem.fem_element_order;
    metadata.geometric_element_order = 1;
    metadata.potential_basis = problem.fem_element_order == 2 ? "P2" : "P1";
    metadata.field_source = "direct_fem_gradient";
    metadata.fem_vertex_dofs = mesh.nodes.size();
    metadata.fem_edge_dofs =
        p2_topology.has_value() ? p2_topology->edge_dofs() : 0U;
    metadata.fem_total_dofs = phi.size();
    metadata.fem_matrix_nonzeros = diagnostics.matrix_nonzeros;
    metadata.solver_iterations = diagnostics.iterations;
    metadata.solver_relative_residual = diagnostics.relative_residual;
    metadata.solver_absolute_residual = diagnostics.absolute_residual;
    metadata.assembly_seconds = diagnostics.assembly_seconds;
    metadata.solve_seconds = diagnostics.solve_seconds;
    if (diagnostics.peak_rss_mib > 0.0)
        metadata.peak_rss_mib = diagnostics.peak_rss_mib;
    if (problem.fem_element_order == 2)
        metadata.estimated_matrix_storage_bytes = diagnostics.estimated_matrix_storage_bytes;
    return std::make_unique<SolvedTetField>(
        std::move(metadata),
        std::move(mesh),
        std::move(caches),
        std::move(spatial_index),
        std::move(phi),
        problem.fem_element_order,
        std::move(p2_topology));
}

void reset_tet_spatial_index_build_count_for_tests() {
    g_tet_spatial_index_build_count.store(0);
}

int tet_spatial_index_build_count_for_tests() {
    return g_tet_spatial_index_build_count.load();
}

} // namespace ICARION::fieldsolver::fem_tet
