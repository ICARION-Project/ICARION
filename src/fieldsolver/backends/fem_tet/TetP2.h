// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "fieldsolver/backends/fem_tet/TetMeshIO.h"

#include <array>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

namespace ICARION::fieldsolver::fem_tet {

using TetP2Edge = std::pair<int, int>;

inline constexpr std::array<std::array<int, 2>, 6> TET_P2_LOCAL_EDGES{{
    {{0, 1}},
    {{0, 2}},
    {{0, 3}},
    {{1, 2}},
    {{1, 3}},
    {{2, 3}},
}};

struct TetP2Topology {
    std::size_t vertex_dofs = 0;
    std::vector<TetP2Edge> edges;
    std::map<TetP2Edge, std::size_t> edge_dof;
    std::vector<std::array<std::size_t, 10>> element_dofs;

    std::size_t edge_dofs() const {
        return edges.size();
    }

    std::size_t total_dofs() const {
        return vertex_dofs + edge_dofs();
    }
};

struct TetP2BasisValues {
    std::array<double, 10> values{};
    std::array<Vec3, 10> gradients{};
};

struct TetP2Evaluation {
    double potential_V = 0.0;
    Vec3 electric_field_V_per_m;
};

TetP2Edge make_tet_p2_edge(int first, int second);
TetP2Topology build_tet_p2_topology(const TetMesh& mesh);
std::array<std::size_t, 6> tet_p2_boundary_dofs(
    const TetP2Topology& topology,
    const TriFace& face);
std::array<std::array<double, 10>, 10> tet_p2_local_stiffness(
    double volume_m3,
    const std::array<Vec3, 4>& barycentric_gradients);
TetP2BasisValues tet_p2_basis(
    const std::array<double, 4>& barycentric,
    const std::array<Vec3, 4>& barycentric_gradients);
TetP2Evaluation evaluate_tet_p2(
    const std::array<double, 4>& barycentric,
    const std::array<Vec3, 4>& barycentric_gradients,
    const std::array<double, 10>& local_potential_V);
std::array<double, 6> tet_p2_constant_neumann_load(
    double area_m2,
    double normal_dphi_dn_V_per_m);
std::size_t estimate_tet_p2_matrix_storage_bytes(
    const TetMesh& mesh,
    const TetP2Topology& topology);

} // namespace ICARION::fieldsolver::fem_tet
