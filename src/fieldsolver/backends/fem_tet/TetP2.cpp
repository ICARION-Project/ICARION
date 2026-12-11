// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/backends/fem_tet/TetP2.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace ICARION::fieldsolver::fem_tet {
namespace {

double dot(const Vec3& lhs, const Vec3& rhs) {
    return lhs.x * rhs.x + lhs.y * rhs.y + lhs.z * rhs.z;
}

Vec3 scaled(const Vec3& value, double factor) {
    return Vec3{factor * value.x, factor * value.y, factor * value.z};
}

Vec3 add(const Vec3& lhs, const Vec3& rhs) {
    return Vec3{lhs.x + rhs.x, lhs.y + rhs.y, lhs.z + rhs.z};
}

} // namespace

TetP2Edge make_tet_p2_edge(int first, int second) {
    if (first == second || first < 0 || second < 0) {
        throw std::invalid_argument("P2 tetrahedral edge requires two distinct non-negative nodes");
    }
    return std::minmax(first, second);
}

TetP2Topology build_tet_p2_topology(const TetMesh& mesh) {
    TetP2Topology topology;
    topology.vertex_dofs = mesh.nodes.size();
    std::set<TetP2Edge> unique_edges;
    for (const auto& tet : mesh.tets) {
        for (const auto& local_edge : TET_P2_LOCAL_EDGES) {
            unique_edges.insert(make_tet_p2_edge(
                tet.nodes[static_cast<std::size_t>(local_edge[0])],
                tet.nodes[static_cast<std::size_t>(local_edge[1])]));
        }
    }
    topology.edges.assign(unique_edges.begin(), unique_edges.end());
    if (topology.vertex_dofs
        > std::numeric_limits<std::size_t>::max() - topology.edges.size()) {
        throw std::overflow_error("P2 tetrahedral DOF count overflows size_t");
    }
    for (std::size_t edge_index = 0; edge_index < topology.edges.size(); ++edge_index) {
        topology.edge_dof.emplace(
            topology.edges[edge_index], topology.vertex_dofs + edge_index);
    }
    topology.element_dofs.reserve(mesh.tets.size());
    for (const auto& tet : mesh.tets) {
        std::array<std::size_t, 10> dofs{};
        for (int local = 0; local < 4; ++local) {
            const int node = tet.nodes[static_cast<std::size_t>(local)];
            if (node < 0 || static_cast<std::size_t>(node) >= mesh.nodes.size()) {
                throw std::runtime_error("P2 tetrahedral topology contains an invalid node");
            }
            dofs[static_cast<std::size_t>(local)] = static_cast<std::size_t>(node);
        }
        for (std::size_t edge = 0; edge < TET_P2_LOCAL_EDGES.size(); ++edge) {
            const auto local_edge = TET_P2_LOCAL_EDGES[edge];
            const auto key = make_tet_p2_edge(
                tet.nodes[static_cast<std::size_t>(local_edge[0])],
                tet.nodes[static_cast<std::size_t>(local_edge[1])]);
            dofs[4 + edge] = topology.edge_dof.at(key);
        }
        topology.element_dofs.push_back(dofs);
    }
    return topology;
}

std::array<std::size_t, 6> tet_p2_boundary_dofs(
    const TetP2Topology& topology,
    const TriFace& face) {
    std::array<std::size_t, 6> dofs{{
        static_cast<std::size_t>(face.nodes[0]),
        static_cast<std::size_t>(face.nodes[1]),
        static_cast<std::size_t>(face.nodes[2]),
        topology.edge_dof.at(make_tet_p2_edge(face.nodes[0], face.nodes[1])),
        topology.edge_dof.at(make_tet_p2_edge(face.nodes[0], face.nodes[2])),
        topology.edge_dof.at(make_tet_p2_edge(face.nodes[1], face.nodes[2])),
    }};
    return dofs;
}

TetP2BasisValues tet_p2_basis(
    const std::array<double, 4>& barycentric,
    const std::array<Vec3, 4>& barycentric_gradients) {
    TetP2BasisValues basis;
    for (std::size_t vertex = 0; vertex < 4; ++vertex) {
        const double lambda = barycentric[vertex];
        basis.values[vertex] = lambda * (2.0 * lambda - 1.0);
        basis.gradients[vertex] =
            scaled(barycentric_gradients[vertex], 4.0 * lambda - 1.0);
    }
    for (std::size_t edge = 0; edge < TET_P2_LOCAL_EDGES.size(); ++edge) {
        const auto local_edge = TET_P2_LOCAL_EDGES[edge];
        const auto first = static_cast<std::size_t>(local_edge[0]);
        const auto second = static_cast<std::size_t>(local_edge[1]);
        basis.values[4 + edge] =
            4.0 * barycentric[first] * barycentric[second];
        basis.gradients[4 + edge] = scaled(
            add(
                scaled(barycentric_gradients[second], barycentric[first]),
                scaled(barycentric_gradients[first], barycentric[second])),
            4.0);
    }
    return basis;
}

std::array<std::array<double, 10>, 10> tet_p2_local_stiffness(
    double volume_m3,
    const std::array<Vec3, 4>& barycentric_gradients) {
    if (!(volume_m3 > 0.0) || !std::isfinite(volume_m3)) {
        throw std::invalid_argument("P2 local stiffness requires a finite positive volume");
    }
    // Symmetric four-point tetrahedral rule, exact through polynomial degree two.
    constexpr double a = 0.5854101966249685;
    constexpr double b = 0.1381966011250105;
    constexpr std::array<std::array<double, 4>, 4> points{{
        {{a, b, b, b}},
        {{b, a, b, b}},
        {{b, b, a, b}},
        {{b, b, b, a}},
    }};
    std::array<std::array<double, 10>, 10> matrix{};
    for (const auto& point : points) {
        const auto basis = tet_p2_basis(point, barycentric_gradients);
        for (std::size_t row = 0; row < 10; ++row) {
            for (std::size_t column = 0; column < 10; ++column) {
                matrix[row][column] +=
                    0.25 * volume_m3
                    * dot(basis.gradients[row], basis.gradients[column]);
            }
        }
    }
    for (const auto& row : matrix) {
        for (const double value : row) {
            if (!std::isfinite(value)) {
                throw std::runtime_error("P2 local stiffness contains a non-finite coefficient");
            }
        }
    }
    return matrix;
}

TetP2Evaluation evaluate_tet_p2(
    const std::array<double, 4>& barycentric,
    const std::array<Vec3, 4>& barycentric_gradients,
    const std::array<double, 10>& local_potential_V) {
    const auto basis = tet_p2_basis(barycentric, barycentric_gradients);
    TetP2Evaluation result;
    Vec3 gradient;
    for (std::size_t local = 0; local < 10; ++local) {
        result.potential_V += basis.values[local] * local_potential_V[local];
        gradient += basis.gradients[local] * local_potential_V[local];
    }
    result.electric_field_V_per_m = gradient * -1.0;
    return result;
}

std::array<double, 6> tet_p2_constant_neumann_load(
    double area_m2,
    double normal_dphi_dn_V_per_m) {
    if (!(area_m2 > 0.0) || !std::isfinite(area_m2)
        || !std::isfinite(normal_dphi_dn_V_per_m)) {
        throw std::invalid_argument(
            "P2 Neumann load requires finite data and positive triangle area");
    }
    // For a quadratic triangle, integral N_vertex dA = 0 and
    // integral N_edge dA = area / 3 for constant boundary data.
    const double edge_load = normal_dphi_dn_V_per_m * area_m2 / 3.0;
    return {{0.0, 0.0, 0.0, edge_load, edge_load, edge_load}};
}

std::size_t estimate_tet_p2_matrix_storage_bytes(
    const TetMesh& mesh,
    const TetP2Topology& topology) {
    constexpr std::size_t bytes_per_sparse_entry =
        sizeof(std::size_t) + sizeof(double) + sizeof(void*);
    if (mesh.tets.size() > std::numeric_limits<std::size_t>::max() / 100U) {
        throw std::overflow_error("P2 matrix-entry estimate overflows size_t");
    }
    const std::size_t uncompressed_entries = mesh.tets.size() * 100U;
    constexpr std::size_t bytes_per_dof =
        sizeof(std::vector<double>) + 8U * sizeof(double);
    if (topology.total_dofs()
        > std::numeric_limits<std::size_t>::max() / bytes_per_dof) {
        throw std::overflow_error("P2 vector-storage estimate overflows size_t");
    }
    const std::size_t vectors = topology.total_dofs() * bytes_per_dof;
    if (uncompressed_entries
        > (std::numeric_limits<std::size_t>::max() - vectors) / bytes_per_sparse_entry) {
        throw std::overflow_error("P2 matrix-storage estimate overflows size_t");
    }
    return uncompressed_entries * bytes_per_sparse_entry + vectors;
}

} // namespace ICARION::fieldsolver::fem_tet
