// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include "core/types/Vec3.h"

#include <array>
#include <string>
#include <unordered_map>
#include <vector>

namespace ICARION::fieldsolver::fem_tet {

struct PhysicalGroupKey {
    int dimension = -1;
    int tag = -1;

    bool operator==(const PhysicalGroupKey& other) const {
        return dimension == other.dimension && tag == other.tag;
    }
};

struct PhysicalGroupKeyHash {
    std::size_t operator()(const PhysicalGroupKey& key) const {
        return (static_cast<std::size_t>(key.dimension) << 32U)
               ^ static_cast<std::size_t>(key.tag);
    }
};

struct TetElement {
    std::array<int, 4> nodes{};
    int physical_tag = -1;
};

struct TriFace {
    std::array<int, 3> nodes{};
    int physical_tag = -1;
};

struct TetMesh {
    std::vector<Vec3> nodes;
    std::vector<TetElement> tets;
    std::vector<TriFace> boundary_faces;
    std::unordered_map<PhysicalGroupKey, std::string, PhysicalGroupKeyHash> physical_names;
};

TetMesh load_gmsh2_tet_mesh(const std::string& mesh_path);

} // namespace ICARION::fieldsolver::fem_tet
