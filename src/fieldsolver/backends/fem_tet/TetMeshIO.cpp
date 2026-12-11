// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/backends/fem_tet/TetMeshIO.h"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
#include <unordered_map>

namespace ICARION::fieldsolver::fem_tet {
namespace {

constexpr int GMSH_ASCII_FILE_TYPE = 0;
constexpr int GMSH_TRIANGLE_ELEMENT = 2;
constexpr int GMSH_TET_ELEMENT = 4;
constexpr double GMSH2_MIN_VERSION = 2.0;
constexpr double GMSH2_MAX_EXCLUSIVE_VERSION = 3.0;

std::vector<int> parse_ints(const std::string& line) {
    std::istringstream iss(line);
    std::vector<int> values;
    int value = 0;
    while (iss >> value) {
        values.push_back(value);
    }
    return values;
}

std::string parse_physical_name(const std::string& line) {
    const auto first = line.find('"');
    const auto last = line.rfind('"');
    if (first == std::string::npos || last == std::string::npos || last <= first) {
        throw std::runtime_error("Malformed Gmsh PhysicalNames entry");
    }
    return line.substr(first + 1, last - first - 1);
}

int local_node(const std::unordered_map<int, int>& gmsh_to_local, int gmsh_id) {
    const auto it = gmsh_to_local.find(gmsh_id);
    if (it == gmsh_to_local.end()) {
        throw std::runtime_error("Gmsh element references unknown node id: "
                                 + std::to_string(gmsh_id));
    }
    return it->second;
}

std::string dimension_name_key(int dimension, const std::string& name) {
    return std::to_string(dimension) + "\n" + name;
}

} // namespace

TetMesh load_gmsh2_tet_mesh(const std::string& mesh_path) {
    std::ifstream input(mesh_path);
    if (!input) {
        throw std::runtime_error("Cannot open fem_tet mesh: " + mesh_path);
    }

    TetMesh mesh;
    std::unordered_map<int, int> gmsh_to_local_node;
    std::string line;
    bool mesh_format_ok = false;

    while (std::getline(input, line)) {
        if (line == "$MeshFormat") {
            if (!std::getline(input, line)) {
                throw std::runtime_error("Invalid $MeshFormat section in: " + mesh_path);
            }
            std::istringstream fmt(line);
            double version = 0.0;
            int file_type = 0;
            int data_size = 0;
            fmt >> version >> file_type >> data_size;
            if (file_type != GMSH_ASCII_FILE_TYPE
                || version < GMSH2_MIN_VERSION
                || version >= GMSH2_MAX_EXCLUSIVE_VERSION) {
                throw std::runtime_error("fem_tet supports ASCII Gmsh 2.x tetra meshes");
            }
            mesh_format_ok = true;
            continue;
        }

        if (line == "$PhysicalNames") {
            if (!std::getline(input, line)) {
                throw std::runtime_error("Invalid $PhysicalNames section in: " + mesh_path);
            }
            const int name_count = std::stoi(line);
            std::unordered_set<std::string> names_by_dimension;
            for (int idx = 0; idx < name_count; ++idx) {
                if (!std::getline(input, line)) {
                    throw std::runtime_error("Unexpected EOF in $PhysicalNames: " + mesh_path);
                }
                std::istringstream iss(line);
                int dimension = 0;
                int tag = -1;
                if (!(iss >> dimension >> tag)) {
                    throw std::runtime_error("Malformed $PhysicalNames entry in: " + mesh_path);
                }
                const auto name = parse_physical_name(line);
                const PhysicalGroupKey key{dimension, tag};
                if (mesh.physical_names.find(key) != mesh.physical_names.end()) {
                    throw std::runtime_error("Duplicate Gmsh physical group (dimension, tag) in: " + mesh_path);
                }
                if (!names_by_dimension.insert(dimension_name_key(dimension, name)).second) {
                    throw std::runtime_error("Duplicate Gmsh physical name within one dimension in: " + mesh_path);
                }
                mesh.physical_names[key] = name;
            }
            continue;
        }

        if (line == "$Nodes") {
            if (!std::getline(input, line)) {
                throw std::runtime_error("Invalid $Nodes section in: " + mesh_path);
            }
            const int node_count = std::stoi(line);
            mesh.nodes.reserve(static_cast<std::size_t>(node_count));
            for (int idx = 0; idx < node_count; ++idx) {
                if (!std::getline(input, line)) {
                    throw std::runtime_error("Unexpected EOF in $Nodes: " + mesh_path);
                }
                std::istringstream iss(line);
                int node_id = -1;
                double x = 0.0;
                double y = 0.0;
                double z = 0.0;
                if (!(iss >> node_id >> x >> y >> z)) {
                    throw std::runtime_error("Malformed Gmsh node line in: " + mesh_path);
                }
                if (gmsh_to_local_node.find(node_id) != gmsh_to_local_node.end()) {
                    throw std::runtime_error("Duplicate Gmsh node id: " + std::to_string(node_id));
                }
                gmsh_to_local_node[node_id] = static_cast<int>(mesh.nodes.size());
                mesh.nodes.push_back(Vec3{x, y, z});
            }
            continue;
        }

        if (line == "$Elements") {
            if (!std::getline(input, line)) {
                throw std::runtime_error("Invalid $Elements section in: " + mesh_path);
            }
            const int element_count = std::stoi(line);
            for (int idx = 0; idx < element_count; ++idx) {
                if (!std::getline(input, line)) {
                    throw std::runtime_error("Unexpected EOF in $Elements: " + mesh_path);
                }
                const auto values = parse_ints(line);
                if (values.size() < 4) {
                    throw std::runtime_error("Malformed Gmsh element line in: " + mesh_path);
                }
                const int element_type = values[1];
                const int tag_count = values[2];
                const int node_start = 3 + tag_count;
                if (static_cast<int>(values.size()) < node_start) {
                    throw std::runtime_error("Malformed Gmsh element tags in: " + mesh_path);
                }
                const int physical_tag = tag_count >= 1 ? values[3] : -1;

                if (element_type == GMSH_TET_ELEMENT) {
                    if (static_cast<int>(values.size()) != node_start + 4) {
                        throw std::runtime_error("Malformed Gmsh tetra element in: " + mesh_path);
                    }
                    TetElement tet;
                    tet.physical_tag = physical_tag;
                    for (int node = 0; node < 4; ++node) {
                        tet.nodes[static_cast<std::size_t>(node)] =
                            local_node(gmsh_to_local_node, values[static_cast<std::size_t>(node_start + node)]);
                    }
                    mesh.tets.push_back(tet);
                } else if (element_type == GMSH_TRIANGLE_ELEMENT) {
                    if (static_cast<int>(values.size()) != node_start + 3) {
                        throw std::runtime_error("Malformed Gmsh triangle element in: " + mesh_path);
                    }
                    TriFace face;
                    face.physical_tag = physical_tag;
                    for (int node = 0; node < 3; ++node) {
                        face.nodes[static_cast<std::size_t>(node)] =
                            local_node(gmsh_to_local_node, values[static_cast<std::size_t>(node_start + node)]);
                    }
                    mesh.boundary_faces.push_back(face);
                }
            }
        }
    }

    if (!mesh_format_ok) {
        throw std::runtime_error("Missing $MeshFormat section in: " + mesh_path);
    }
    if (mesh.nodes.empty() || mesh.tets.empty()) {
        throw std::runtime_error("fem_tet mesh must contain nodes and tetrahedra: " + mesh_path);
    }
    return mesh;
}

} // namespace ICARION::fieldsolver::fem_tet
