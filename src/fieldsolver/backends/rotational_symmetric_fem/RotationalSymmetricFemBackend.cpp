// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "fieldsolver/backends/rotational_symmetric_fem/RotationalSymmetricFemBackend.h"

#include "fieldsolver/backends/rotational_symmetric_fd/GridRZ.h"
#include "fieldsolver/backends/rotational_symmetric_fd/RotationalSymmetricFieldSampler.h"
#include "utils/constants.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace ICARION::fieldsolver::rotational_symmetric_fem {
namespace {

using rotational_symmetric_fd::GridRZ;
using rotational_symmetric_fd::sample_cartesian_field_array;

constexpr double BARYCENTRIC_TOLERANCE = 1e-10;
constexpr int GMSH_ASCII_FILE_TYPE = 0;
constexpr int GMSH_LINE_ELEMENT = 1;
constexpr int GMSH_TRIANGLE_ELEMENT = 2;
constexpr double GMSH2_MIN_VERSION = 2.0;
constexpr double GMSH2_MAX_EXCLUSIVE_VERSION = 3.0;

struct FemNode {
    double r_m = 0.0;
    double z_m = 0.0;
};

struct FemTriangle {
    std::array<int, 3> node{};
};

struct BoundaryEdge {
    std::array<int, 2> node{};
    int physical_tag = -1;
};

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

struct TriangleCache {
    std::array<int, 3> node{};
    double area_m2 = 0.0;
    double r_weight_m = 0.0;
    double r_min_m = 0.0;
    double r_max_m = 0.0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
    std::array<double, 3> dndr{};
    std::array<double, 3> dndz{};
};

struct SparseEntry {
    int column = 0;
    double value = 0.0;
};

struct FloatingBoundaryGroup {
    std::vector<int> nodes;
    double net_charge_C = 0.0;
};

class SolvedRotationalField final : public ISolvedField {
public:
    SolvedRotationalField(FieldMapMetadata metadata, RotationalSymmetricFieldMap field,
        std::vector<PreparedRotationalEmbeddedElectrode> electrodes)
        : metadata_(std::move(metadata)), field_(std::move(field)), electrodes_(std::move(electrodes)) {
        rotational_symmetric_fd::mark_embedded_rz_conductors(field_, electrodes_);
    }

    const FieldMapMetadata& metadata() const override {
        return metadata_;
    }

    FieldArray sample_cartesian(const SolverGridSpec& grid) const override {
        GridRZ rz_grid(field_.nr,
                       field_.nz,
                       field_.r_m.front(),
                       field_.r_m.back(),
                       field_.z_m.front(),
                       field_.z_m.back());
        rz_grid.phi = field_.potential_V;
        rz_grid.Er = field_.electric_r_V_per_m;
        rz_grid.Ez = field_.electric_z_V_per_m;
        return sample_cartesian_field_array(rz_grid, grid, electrodes_);
    }

    std::optional<RotationalSymmetricFieldMap> native_rotational_field() const override {
        return field_;
    }

private:
    FieldMapMetadata metadata_;
    RotationalSymmetricFieldMap field_;
    std::vector<PreparedRotationalEmbeddedElectrode> electrodes_;
};

struct StructuredRZMesh {
    int nr = 0;
    int nz = 0;
    double r_min_m = 0.0;
    double r_max_m = 0.0;
    double z_min_m = 0.0;
    double z_max_m = 0.0;
    std::vector<FemNode> nodes;
    std::vector<FemTriangle> triangles;
    std::vector<BoundaryEdge> boundary_edges;
    std::unordered_map<PhysicalGroupKey, std::string, PhysicalGroupKeyHash> physical_names;

    int node_index(int i, int j) const {
        return i + nr * j;
    }

    bool is_structured() const {
        return nr >= 2 && nz >= 2;
    }
};

bool is_surface_dirichlet(const PreparedBoundaryCondition& condition) {
    return condition.kind == BoundaryConditionKind::Dirichlet
           && condition.region != BoundaryRegion::Embedded
           && condition.region != BoundaryRegion::OuterBox;
}

bool is_surface_neumann(const PreparedBoundaryCondition& condition) {
    return condition.kind == BoundaryConditionKind::Neumann
           && condition.region != BoundaryRegion::Embedded
           && condition.region != BoundaryRegion::OuterBox;
}

bool supports_boundary_condition(const PreparedBoundaryCondition& condition) {
    // Config parsing and target validation stay upstream; this is only backend capability.
    if (condition.region == BoundaryRegion::Embedded) {
        return condition.kind == BoundaryConditionKind::Dirichlet
               || condition.kind == BoundaryConditionKind::FloatingPotential;
    }
    return is_surface_dirichlet(condition)
           || is_surface_neumann(condition)
           || (condition.kind == BoundaryConditionKind::FloatingPotential
               && condition.region != BoundaryRegion::OuterBox);
}

StructuredRZMesh make_structured_mesh(const RotationalSymmetricDomain& domain) {
    StructuredRZMesh mesh;
    mesh.nr = domain.r_nodes;
    mesh.nz = domain.z_nodes;
    mesh.r_min_m = domain.r_min_m;
    mesh.r_max_m = domain.r_max_m;
    mesh.z_min_m = domain.z_min_m;
    mesh.z_max_m = domain.z_max_m;

    const double dr = (domain.r_max_m - domain.r_min_m) / static_cast<double>(domain.r_nodes - 1);
    const double dz = (domain.z_max_m - domain.z_min_m) / static_cast<double>(domain.z_nodes - 1);

    mesh.nodes.reserve(static_cast<std::size_t>(mesh.nr * mesh.nz));
    for (int j = 0; j < mesh.nz; ++j) {
        const double z = domain.z_min_m + static_cast<double>(j) * dz;
        for (int i = 0; i < mesh.nr; ++i) {
            const double r = domain.r_min_m + static_cast<double>(i) * dr;
            mesh.nodes.push_back(FemNode{r, z});
        }
    }

    mesh.triangles.reserve(static_cast<std::size_t>((mesh.nr - 1) * (mesh.nz - 1) * 2));
    for (int j = 0; j < mesh.nz - 1; ++j) {
        for (int i = 0; i < mesh.nr - 1; ++i) {
            const int n00 = mesh.node_index(i, j);
            const int n10 = mesh.node_index(i + 1, j);
            const int n01 = mesh.node_index(i, j + 1);
            const int n11 = mesh.node_index(i + 1, j + 1);
            mesh.triangles.push_back(FemTriangle{{n00, n10, n11}});
            mesh.triangles.push_back(FemTriangle{{n00, n11, n01}});
        }
    }

    for (int j = 0; j < mesh.nz - 1; ++j) {
        mesh.boundary_edges.push_back(BoundaryEdge{{mesh.node_index(0, j), mesh.node_index(0, j + 1)}, -1});
        mesh.boundary_edges.push_back(
            BoundaryEdge{{mesh.node_index(mesh.nr - 1, j), mesh.node_index(mesh.nr - 1, j + 1)}, -1});
    }
    for (int i = 0; i < mesh.nr - 1; ++i) {
        mesh.boundary_edges.push_back(BoundaryEdge{{mesh.node_index(i, 0), mesh.node_index(i + 1, 0)}, -1});
        mesh.boundary_edges.push_back(
            BoundaryEdge{{mesh.node_index(i, mesh.nz - 1), mesh.node_index(i + 1, mesh.nz - 1)}, -1});
    }
    return mesh;
}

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

std::string dimension_name_key(int dimension, const std::string& name) {
    return std::to_string(dimension) + "\n" + name;
}

StructuredRZMesh load_gmsh2_rz_mesh(const std::string& mesh_path) {
    std::ifstream input(mesh_path);
    if (!input) {
        throw std::runtime_error("Cannot open rotational FEM mesh: " + mesh_path);
    }

    StructuredRZMesh mesh;
    std::unordered_map<int, int> node_id_to_local;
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
                throw std::runtime_error("rotational_symmetric_fem supports ASCII Gmsh 2.x RZ meshes");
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
                    throw std::runtime_error("Unexpected EOF in $PhysicalNames section: " + mesh_path);
                }
                std::istringstream iss(line);
                int dimension = 0;
                int tag = -1;
                iss >> dimension >> tag;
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
            for (int n = 0; n < node_count; ++n) {
                if (!std::getline(input, line)) {
                    throw std::runtime_error("Unexpected EOF in $Nodes section: " + mesh_path);
                }
                std::istringstream iss(line);
                int node_id = -1;
                double r = 0.0;
                double z = 0.0;
                double unused = 0.0;
                if (!(iss >> node_id >> r >> z >> unused)) {
                    throw std::runtime_error("Malformed node line in: " + mesh_path);
                }
                if (r < 0.0) {
                    throw std::runtime_error("Rotational FEM imported mesh contains negative r coordinate");
                }
                node_id_to_local[node_id] = static_cast<int>(mesh.nodes.size());
                mesh.nodes.push_back(FemNode{r, z});
            }
            continue;
        }

        if (line == "$Elements") {
            if (!std::getline(input, line)) {
                throw std::runtime_error("Invalid $Elements section in: " + mesh_path);
            }
            const int element_count = std::stoi(line);
            for (int e = 0; e < element_count; ++e) {
                if (!std::getline(input, line)) {
                    throw std::runtime_error("Unexpected EOF in $Elements section: " + mesh_path);
                }
                const auto values = parse_ints(line);
                if (values.size() < 4) {
                    throw std::runtime_error("Malformed element line in: " + mesh_path);
                }
                const int element_type = values[1];
                const int tag_count = values[2];
                const int node_start = 3 + tag_count;
                const int physical_tag = tag_count > 0 ? values[3] : -1;
                if (element_type == GMSH_LINE_ELEMENT) {
                    if (static_cast<int>(values.size()) != node_start + 2) {
                        throw std::runtime_error("Malformed line element in: " + mesh_path);
                    }
                    mesh.boundary_edges.push_back(BoundaryEdge{{
                        node_id_to_local.at(values[static_cast<std::size_t>(node_start)]),
                        node_id_to_local.at(values[static_cast<std::size_t>(node_start + 1)]),
                    }, physical_tag});
                } else if (element_type == GMSH_TRIANGLE_ELEMENT) {
                    if (static_cast<int>(values.size()) != node_start + 3) {
                        throw std::runtime_error("Malformed triangle element in: " + mesh_path);
                    }
                    mesh.triangles.push_back(FemTriangle{{
                        node_id_to_local.at(values[static_cast<std::size_t>(node_start)]),
                        node_id_to_local.at(values[static_cast<std::size_t>(node_start + 1)]),
                        node_id_to_local.at(values[static_cast<std::size_t>(node_start + 2)]),
                    }});
                }
            }
            continue;
        }
    }

    if (!mesh_format_ok || mesh.nodes.empty() || mesh.triangles.empty()) {
        throw std::runtime_error("Rotational FEM imported mesh needs Gmsh 2.x format, nodes, and triangles");
    }
    mesh.r_min_m = mesh.r_max_m = mesh.nodes.front().r_m;
    mesh.z_min_m = mesh.z_max_m = mesh.nodes.front().z_m;
    for (const auto& node : mesh.nodes) {
        mesh.r_min_m = std::min(mesh.r_min_m, node.r_m);
        mesh.r_max_m = std::max(mesh.r_max_m, node.r_m);
        mesh.z_min_m = std::min(mesh.z_min_m, node.z_m);
        mesh.z_max_m = std::max(mesh.z_max_m, node.z_m);
    }
    return mesh;
}

TriangleCache make_triangle_cache(const StructuredRZMesh& mesh, const FemTriangle& triangle) {
    const auto& a = mesh.nodes[static_cast<std::size_t>(triangle.node[0])];
    const auto& b = mesh.nodes[static_cast<std::size_t>(triangle.node[1])];
    const auto& c = mesh.nodes[static_cast<std::size_t>(triangle.node[2])];

    const double det = (b.r_m - a.r_m) * (c.z_m - a.z_m)
                       - (c.r_m - a.r_m) * (b.z_m - a.z_m);
    const double area = 0.5 * std::abs(det);
    if (!(area > 0.0) || !std::isfinite(area)) {
        throw std::runtime_error("Degenerate rotational FEM triangle");
    }

    TriangleCache cache;
    cache.node = triangle.node;
    cache.area_m2 = area;
    cache.r_weight_m = std::max(0.0, (a.r_m + b.r_m + c.r_m) / 3.0);
    cache.r_min_m = std::min({a.r_m, b.r_m, c.r_m});
    cache.r_max_m = std::max({a.r_m, b.r_m, c.r_m});
    cache.z_min_m = std::min({a.z_m, b.z_m, c.z_m});
    cache.z_max_m = std::max({a.z_m, b.z_m, c.z_m});

    const double inv_det = 1.0 / det;
    cache.dndr[0] = (b.z_m - c.z_m) * inv_det;
    cache.dndr[1] = (c.z_m - a.z_m) * inv_det;
    cache.dndr[2] = (a.z_m - b.z_m) * inv_det;
    cache.dndz[0] = (c.r_m - b.r_m) * inv_det;
    cache.dndz[1] = (a.r_m - c.r_m) * inv_det;
    cache.dndz[2] = (b.r_m - a.r_m) * inv_det;
    return cache;
}

std::vector<TriangleCache> make_triangle_caches(const StructuredRZMesh& mesh) {
    std::vector<TriangleCache> caches;
    caches.reserve(mesh.triangles.size());
    for (const auto& triangle : mesh.triangles) {
        caches.push_back(make_triangle_cache(mesh, triangle));
    }
    return caches;
}

bool in_interval(double value, std::optional<double> lower, std::optional<double> upper) {
    if (lower.has_value() && value < *lower - BARYCENTRIC_TOLERANCE) {
        return false;
    }
    if (upper.has_value() && value > *upper + BARYCENTRIC_TOLERANCE) {
        return false;
    }
    return true;
}

double boundary_tolerance(const StructuredRZMesh& mesh) {
    const double scale = std::max({1.0,
                                   std::abs(mesh.r_min_m),
                                   std::abs(mesh.r_max_m),
                                   std::abs(mesh.z_min_m),
                                   std::abs(mesh.z_max_m)});
    return BARYCENTRIC_TOLERANCE * scale;
}

bool close_to_boundary(double value, double boundary_value, const StructuredRZMesh& mesh) {
    return std::abs(value - boundary_value) <= boundary_tolerance(mesh);
}

bool physical_group_matches(const StructuredRZMesh& mesh,
                            const BoundaryEdge& edge,
                            const PreparedBoundaryCondition& condition) {
    if (condition.mesh_physical_group_dimension >= 0 || condition.mesh_physical_group_tag > 0) {
        return condition.mesh_physical_group_dimension == 1
               && condition.mesh_physical_group_tag == edge.physical_tag;
    }
    if (condition.mesh_physical_group.empty()) {
        return false;
    }
    const auto it = mesh.physical_names.find(PhysicalGroupKey{1, edge.physical_tag});
    if (it != mesh.physical_names.end() && it->second == condition.mesh_physical_group) {
        return true;
    }
    return std::to_string(edge.physical_tag) == condition.mesh_physical_group;
}

std::string available_boundary_groups(const StructuredRZMesh& mesh) {
    std::ostringstream out;
    bool first = true;
    for (const auto& [key, name] : mesh.physical_names) {
        if (key.dimension != 1) {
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

bool node_matches_region(const StructuredRZMesh& mesh,
                         int node_index,
                         const PreparedBoundaryCondition& condition) {
    const auto& node = mesh.nodes[static_cast<std::size_t>(node_index)];
    if (condition.region == BoundaryRegion::RMin) {
        return close_to_boundary(node.r_m, mesh.r_min_m, mesh)
               && in_interval(node.z_m, condition.z_min_m, condition.z_max_m);
    }
    if (condition.region == BoundaryRegion::RMax) {
        return close_to_boundary(node.r_m, mesh.r_max_m, mesh)
               && in_interval(node.z_m, condition.z_min_m, condition.z_max_m);
    }
    if (condition.region == BoundaryRegion::ZMin) {
        return close_to_boundary(node.z_m, mesh.z_min_m, mesh)
               && in_interval(node.r_m, condition.r_min_m, condition.r_max_m);
    }
    if (condition.region == BoundaryRegion::ZMax) {
        return close_to_boundary(node.z_m, mesh.z_max_m, mesh)
               && in_interval(node.r_m, condition.r_min_m, condition.r_max_m);
    }
    return false;
}

std::string condition_kind_label(BoundaryConditionKind kind) {
    switch (kind) {
        case BoundaryConditionKind::Dirichlet:
            return "Dirichlet";
        case BoundaryConditionKind::Neumann:
            return "Neumann";
        case BoundaryConditionKind::FloatingPotential:
            return "FloatingPotential";
    }
    return "Unknown";
}

std::string boundary_edge_key(const BoundaryEdge& edge) {
    const int a = std::min(edge.node[0], edge.node[1]);
    const int b = std::max(edge.node[0], edge.node[1]);
    return std::to_string(a) + ":" + std::to_string(b);
}

bool edge_matches_region(const StructuredRZMesh& mesh,
                         const BoundaryEdge& edge,
                         const PreparedBoundaryCondition& condition) {
    if (condition.region == BoundaryRegion::MeshPhysicalGroup) {
        return physical_group_matches(mesh, edge, condition);
    }
    const auto& a = mesh.nodes[static_cast<std::size_t>(edge.node[0])];
    const auto& b = mesh.nodes[static_cast<std::size_t>(edge.node[1])];
    const double r_mid = 0.5 * (a.r_m + b.r_m);
    const double z_mid = 0.5 * (a.z_m + b.z_m);
    if (condition.region == BoundaryRegion::RMin) {
        return close_to_boundary(r_mid, mesh.r_min_m, mesh)
               && in_interval(z_mid, condition.z_min_m, condition.z_max_m);
    }
    if (condition.region == BoundaryRegion::RMax) {
        return close_to_boundary(r_mid, mesh.r_max_m, mesh)
               && in_interval(z_mid, condition.z_min_m, condition.z_max_m);
    }
    if (condition.region == BoundaryRegion::ZMin) {
        return close_to_boundary(z_mid, mesh.z_min_m, mesh)
               && in_interval(r_mid, condition.r_min_m, condition.r_max_m);
    }
    if (condition.region == BoundaryRegion::ZMax) {
        return close_to_boundary(z_mid, mesh.z_max_m, mesh)
               && in_interval(r_mid, condition.r_min_m, condition.r_max_m);
    }
    return false;
}

std::vector<int> boundary_node_indices(const StructuredRZMesh& mesh,
                                       const PreparedBoundaryCondition& condition) {
    if (condition.region == BoundaryRegion::RMin && mesh.r_min_m <= 0.0) {
        throw std::invalid_argument("Rotational FEM cannot assign boundary condition on symmetry-axis r_min");
    }
    std::vector<char> selected(mesh.nodes.size(), 0);
    if (condition.region == BoundaryRegion::MeshPhysicalGroup) {
        for (const auto& edge : mesh.boundary_edges) {
            if (!physical_group_matches(mesh, edge, condition)) {
                continue;
            }
            selected[static_cast<std::size_t>(edge.node[0])] = 1;
            selected[static_cast<std::size_t>(edge.node[1])] = 1;
        }
    } else {
        for (int node = 0; node < static_cast<int>(mesh.nodes.size()); ++node) {
            if (node_matches_region(mesh, node, condition)) {
                selected[static_cast<std::size_t>(node)] = 1;
            }
        }
    }

    std::vector<int> nodes;
    for (int node = 0; node < static_cast<int>(selected.size()); ++node) {
        if (selected[static_cast<std::size_t>(node)]) {
            nodes.push_back(node);
        }
    }
    if (nodes.empty()) {
        std::string message = "Rotational FEM boundary selects no mesh nodes";
        if (condition.region == BoundaryRegion::MeshPhysicalGroup) {
            message += ": " + condition.mesh_physical_group
                       + "; available boundary groups: "
                       + available_boundary_groups(mesh);
        }
        throw std::invalid_argument(message);
    }
    return nodes;
}

void mark_dirichlet_boundary(const StructuredRZMesh& mesh,
                             const PreparedBoundaryCondition& condition,
                             std::vector<char>& mask,
                             std::vector<double>& values) {
    for (const auto node : boundary_node_indices(mesh, condition)) {
        const auto idx = static_cast<std::size_t>(node);
        mask[idx] = 1;
        values[idx] = condition.potential_V;
    }
}

void apply_dirichlet_boundaries(const StructuredRZMesh& mesh,
                                const std::vector<PreparedBoundaryCondition>& boundaries,
                                std::vector<char>& mask,
                                std::vector<double>& values) {
    for (const auto& condition : boundaries) {
        if (condition.kind == BoundaryConditionKind::Dirichlet
            && condition.region != BoundaryRegion::Embedded) {
            mark_dirichlet_boundary(mesh, condition, mask, values);
        }
    }
}

void require_dirichlet_nodes(const std::vector<char>& mask) {
    if (std::count(mask.begin(), mask.end(), 1) == 0) {
        throw std::runtime_error("Rotational FEM problem has no Dirichlet nodes");
    }
}

void add_neumann_edge_rhs(const StructuredRZMesh& mesh,
                          int node_a,
                          int node_b,
                          double normal_dphi_dn_V_per_m,
                          std::vector<double>& rhs) {
    const auto& a = mesh.nodes[static_cast<std::size_t>(node_a)];
    const auto& b = mesh.nodes[static_cast<std::size_t>(node_b)];
    const double dr = b.r_m - a.r_m;
    const double dz = b.z_m - a.z_m;
    const double length = std::sqrt(dr * dr + dz * dz);
    const double r_weight = 0.5 * (a.r_m + b.r_m);
    // Natural Neumann data contributes the edge integral of r * (dphi/dn) * N_i.
    const double contribution = 0.5 * normal_dphi_dn_V_per_m * r_weight * length;
    rhs[static_cast<std::size_t>(node_a)] += contribution;
    rhs[static_cast<std::size_t>(node_b)] += contribution;
}

void apply_neumann_boundary(const StructuredRZMesh& mesh,
                            const PreparedBoundaryCondition& condition,
                            std::vector<double>& rhs) {
    if (condition.region == BoundaryRegion::RMin && mesh.r_min_m <= 0.0) {
        throw std::invalid_argument("Rotational FEM cannot assign Neumann on symmetry-axis r_min");
    }
    bool matched = false;
    for (const auto& edge : mesh.boundary_edges) {
        if (edge_matches_region(mesh, edge, condition)) {
            add_neumann_edge_rhs(
                mesh, edge.node[0], edge.node[1], condition.normal_dphi_dn_V_per_m, rhs);
            matched = true;
        }
    }
    if (!matched) {
        throw std::invalid_argument("Rotational FEM Neumann boundary selects no mesh edges");
    }
}

void apply_neumann_boundaries(const StructuredRZMesh& mesh,
                              const std::vector<PreparedBoundaryCondition>& boundaries,
                              std::vector<double>& rhs) {
    for (const auto& condition : boundaries) {
        if (condition.kind == BoundaryConditionKind::Neumann) {
            apply_neumann_boundary(mesh, condition, rhs);
        }
    }
}

const PreparedRotationalEmbeddedElectrode& find_embedded_electrode(
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes,
    const std::string& id);

std::vector<int> embedded_node_indices(
    const StructuredRZMesh& mesh,
    const PreparedRotationalEmbeddedElectrode& electrode);

std::string boundary_label(const PreparedBoundaryCondition& condition) {
    if (condition.region == BoundaryRegion::MeshPhysicalGroup) {
        return condition.mesh_physical_group;
    }
    if (condition.region == BoundaryRegion::Embedded) {
        return "embedded:" + condition.embedded_id;
    }
    switch (condition.region) {
        case BoundaryRegion::RMin:
            return "r_min";
        case BoundaryRegion::RMax:
            return "r_max";
        case BoundaryRegion::ZMin:
            return "z_min";
        case BoundaryRegion::ZMax:
            return "z_max";
        case BoundaryRegion::OuterBox:
            return "outer_box";
        case BoundaryRegion::MeshPhysicalGroup:
        case BoundaryRegion::Embedded:
            break;
    }
    return "unknown";
}

std::vector<int> selected_nodes_for_condition(
    const StructuredRZMesh& mesh,
    const PreparedBoundaryCondition& condition,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes) {
    if (condition.region == BoundaryRegion::Embedded) {
        return embedded_node_indices(mesh, find_embedded_electrode(electrodes, condition.embedded_id));
    }
    return boundary_node_indices(mesh, condition);
}

void validate_boundary_conflicts(
    const StructuredRZMesh& mesh,
    const std::vector<PreparedBoundaryCondition>& boundaries,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes) {
    struct Owner {
        std::string target;
        BoundaryConditionKind kind = BoundaryConditionKind::Dirichlet;
        double value = 0.0;
    };
    std::unordered_map<std::string, Owner> boundary_edges;
    std::unordered_map<int, Owner> embedded_nodes;

    for (const auto& condition : boundaries) {
        const auto label = boundary_label(condition);
        if (condition.region == BoundaryRegion::Embedded) {
            for (const auto node : selected_nodes_for_condition(mesh, condition, electrodes)) {
                const auto existing = embedded_nodes.find(node);
                if (existing == embedded_nodes.end()) {
                    embedded_nodes.emplace(node, Owner{label, condition.kind, condition.potential_V});
                    continue;
                }
                const auto& owner = existing->second;
                if (condition.kind == BoundaryConditionKind::Dirichlet
                    && owner.kind == BoundaryConditionKind::Dirichlet
                    && std::abs(owner.value - condition.potential_V) <= 1e-12) {
                    continue;
                }
                throw std::invalid_argument(
                    "Rotational FEM embedded boundary conflict between "
                    + owner.target + " (" + condition_kind_label(owner.kind) + ") and "
                    + label + " (" + condition_kind_label(condition.kind) + ")");
            }
            continue;
        }

        bool matched = false;
        for (const auto& edge : mesh.boundary_edges) {
            if (!edge_matches_region(mesh, edge, condition)) {
                continue;
            }
            matched = true;
            const auto key = boundary_edge_key(edge);
            const auto existing = boundary_edges.find(key);
            if (existing == boundary_edges.end()) {
                boundary_edges.emplace(key, Owner{label, condition.kind, condition.potential_V});
                continue;
            }
            const auto& owner = existing->second;
            if (condition.kind == BoundaryConditionKind::Dirichlet
                && owner.kind == BoundaryConditionKind::Dirichlet
                && std::abs(owner.value - condition.potential_V) <= 1e-12) {
                    continue;
            }
            throw std::invalid_argument(
                "Rotational FEM boundary edge conflict between "
                + owner.target + " (" + condition_kind_label(owner.kind) + ") and "
                + label + " (" + condition_kind_label(condition.kind) + ")");
        }
        if (!matched) {
            throw std::invalid_argument(
                "Rotational FEM boundary selects no mesh edges: " + label
                + " (" + condition_kind_label(condition.kind) + ")");
        }
    }
}

const PreparedRotationalEmbeddedElectrode& find_embedded_electrode(
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes,
    const std::string& id) {
    const auto it = std::find_if(electrodes.begin(), electrodes.end(), [&](const auto& electrode) {
        return electrode.id == id;
    });
    if (it == electrodes.end()) {
        throw std::invalid_argument("Unknown embedded rotational FEM electrode: " + id);
    }
    return *it;
}

std::vector<int> embedded_node_indices(
    const StructuredRZMesh& mesh,
    const PreparedRotationalEmbeddedElectrode& electrode) {
    // Primitive-to-node mapping is backend-local; the primitive contract is shared upstream.
    std::vector<int> indices;
    std::vector<char> radial_lines(static_cast<std::size_t>(mesh.nr), 0);
    std::vector<char> axial_lines(static_cast<std::size_t>(mesh.nz), 0);
    for (int j = 0; j < mesh.nz; ++j) {
        for (int i = 0; i < mesh.nr; ++i) {
            const auto idx = mesh.node_index(i, j);
            const auto& node = mesh.nodes[static_cast<std::size_t>(idx)];
            if (node.r_m >= electrode.r_min_m && node.r_m <= electrode.r_max_m
                && node.z_m >= electrode.z_min_m && node.z_m <= electrode.z_max_m) {
                indices.push_back(idx);
                radial_lines[static_cast<std::size_t>(i)] = 1;
                axial_lines[static_cast<std::size_t>(j)] = 1;
            }
        }
    }
    if (indices.empty()) {
        throw std::invalid_argument(
            "Embedded rotational FEM electrode '" + electrode.id
            + "' selects no mesh nodes; refine the FEM grid or enlarge the primitive");
    }
    const auto radial_count = static_cast<int>(std::count(radial_lines.begin(), radial_lines.end(), 1));
    const auto axial_count = static_cast<int>(std::count(axial_lines.begin(), axial_lines.end(), 1));
    const int min_axial_count = electrode.kind == RotationalEmbeddedPrimitiveKind::Disk ? 1 : 2;
    if (radial_count < 2 || axial_count < min_axial_count) {
        std::ostringstream oss;
        oss << "Embedded rotational FEM electrode '" << electrode.id
            << "' is under-resolved on the FEM mesh; selected radial lines="
            << radial_count << ", axial lines=" << axial_count;
        throw std::invalid_argument(oss.str());
    }
    return indices;
}

void apply_embedded_dirichlet_boundaries(
    const StructuredRZMesh& mesh,
    const std::vector<PreparedBoundaryCondition>& boundaries,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes,
    std::vector<char>& mask,
    std::vector<double>& values) {
    for (const auto& condition : boundaries) {
        if (condition.region != BoundaryRegion::Embedded
            || condition.kind != BoundaryConditionKind::Dirichlet) {
            continue;
        }
        const auto& electrode = find_embedded_electrode(electrodes, condition.embedded_id);
        for (const auto node : embedded_node_indices(mesh, electrode)) {
            mask[static_cast<std::size_t>(node)] = 1;
            values[static_cast<std::size_t>(node)] = condition.potential_V;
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
    if (assigned_group >= 0) {
        throw std::invalid_argument("Rotational FEM floating boundaries overlap on a mesh node");
    }
    assigned_group = group_index;
    group.nodes.push_back(node);
}

void mark_floating_boundary(const StructuredRZMesh& mesh,
                            const PreparedBoundaryCondition& condition,
                            const std::vector<char>& dirichlet_mask,
                            std::vector<int>& floating_group_by_node,
                            std::vector<FloatingBoundaryGroup>& groups) {
    const auto group_index = static_cast<int>(groups.size());
    FloatingBoundaryGroup group;
    group.net_charge_C = condition.floating_net_charge_C;
    for (const auto node : boundary_node_indices(mesh, condition)) {
        add_floating_node(node, group_index, dirichlet_mask, floating_group_by_node, group);
    }
    if (group.nodes.empty()) {
        throw std::invalid_argument("Rotational FEM floating boundary selects no unconstrained mesh nodes");
    }
    groups.push_back(std::move(group));
}

void mark_embedded_floating_boundary(
    const StructuredRZMesh& mesh,
    const PreparedBoundaryCondition& condition,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes,
    const std::vector<char>& dirichlet_mask,
    std::vector<int>& floating_group_by_node,
    std::vector<FloatingBoundaryGroup>& groups) {
    const auto& electrode = find_embedded_electrode(electrodes, condition.embedded_id);
    const auto group_index = static_cast<int>(groups.size());
    FloatingBoundaryGroup group;
    group.net_charge_C = condition.floating_net_charge_C;
    for (const auto node : embedded_node_indices(mesh, electrode)) {
        add_floating_node(node, group_index, dirichlet_mask, floating_group_by_node, group);
    }
    if (group.nodes.empty()) {
        throw std::invalid_argument("Embedded rotational FEM floating electrode has no unconstrained mesh nodes");
    }
    groups.push_back(std::move(group));
}

std::vector<FloatingBoundaryGroup> apply_floating_boundaries(
    const StructuredRZMesh& mesh,
    const std::vector<PreparedBoundaryCondition>& boundaries,
    const std::vector<PreparedRotationalEmbeddedElectrode>& electrodes,
    const std::vector<char>& dirichlet_mask,
    std::vector<int>& floating_group_by_node) {
    std::vector<FloatingBoundaryGroup> groups;
    for (const auto& condition : boundaries) {
        if (condition.kind != BoundaryConditionKind::FloatingPotential) {
            continue;
        }
        if (condition.region == BoundaryRegion::Embedded) {
            mark_embedded_floating_boundary(
                mesh, condition, electrodes, dirichlet_mask, floating_group_by_node, groups);
        } else {
            mark_floating_boundary(mesh, condition, dirichlet_mask, floating_group_by_node, groups);
        }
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
        double value = 0.0;
        for (const auto& entry : rows[row]) {
            value += entry.value * vector[static_cast<std::size_t>(entry.column)];
        }
        result[row] = value;
    }
    return result;
}

std::vector<double> conjugate_gradient(const std::vector<std::vector<SparseEntry>>& rows,
                                       const std::vector<double>& rhs,
                                       double tolerance,
                                       int max_iterations) {
    if (!std::isfinite(tolerance) || tolerance <= 0.0 || tolerance >= 1.0)
        throw std::invalid_argument("FEM tolerance must satisfy 0 < tolerance < 1");
    std::vector<double> x(rhs.size(), 0.0);
    // Solve A*(x/scale) = b/scale. This leaves CG and the physical system
    // unchanged while avoiding amplitude-induced under/overflow in dot products.
    double rhs_scale = 0.0;
    for (const double value : rhs) {
        if (!std::isfinite(value)) {
            throw std::runtime_error("Rotational FEM CG encountered a non-finite RHS");
        }
        rhs_scale = std::max(rhs_scale, std::abs(value));
    }
    if (rhs_scale == 0.0) {
        return x; // Exact zero RHS (including an empty reduced system); no division.
    }
    std::vector<double> residual = rhs;
    for (double& value : residual) {
        value /= rhs_scale;
    }
    std::vector<double> direction = residual;
    double residual_sq = dot_product(residual, residual);
    const auto l2_norm = [](const std::vector<double>& values) {
        double norm = 0.0;
        for (const double value : values) norm = std::hypot(norm, value);
        return norm;
    };
    const double rhs_norm = l2_norm(residual);
    double relative_residual = 1.0; // Nonzero RHS and a zero initial guess.

    for (int iter = 0; iter < max_iterations; ++iter) {
        const auto ad = multiply_sparse(rows, direction);
        const double denom = dot_product(direction, ad);
        if (!(denom > 0.0) || !std::isfinite(denom)) {
            throw std::runtime_error("Rotational FEM CG encountered a non-positive search denominator");
        }

        const double alpha = residual_sq / denom;
        for (std::size_t idx = 0; idx < x.size(); ++idx) {
            x[idx] += alpha * direction[idx];
            residual[idx] -= alpha * ad[idx];
        }

        // Compare norms, not squared dimensional residuals or tolerance*||b||.
        relative_residual = l2_norm(residual) / rhs_norm;
        if (relative_residual <= tolerance) {
            for (double& value : x) value *= rhs_scale;
            return x;
        }

        const double next_residual_sq = dot_product(residual, residual);
        const double beta = next_residual_sq / residual_sq;
        for (std::size_t idx = 0; idx < direction.size(); ++idx) {
            direction[idx] = residual[idx] + beta * direction[idx];
        }
        residual_sq = next_residual_sq;
    }

    std::ostringstream oss;
    oss << "Rotational FEM solve failed after " << max_iterations
        << " iterations; relative residual=" << relative_residual;
    throw std::runtime_error(oss.str());
}

std::vector<double> solve_laplace(const StructuredRZMesh& mesh,
                                  const std::vector<TriangleCache>& triangles,
                                  const std::vector<PreparedBoundaryCondition>& boundaries,
                                  const std::vector<char>& dirichlet_mask,
                                  const std::vector<double>& dirichlet_values,
                                  const std::vector<int>& floating_group_by_node,
                                  const std::vector<FloatingBoundaryGroup>& floating_groups,
                                  const SolverNumerics& numerics) {
    const auto n_nodes = static_cast<int>(mesh.nodes.size());
    std::vector<std::vector<SparseEntry>> full_rows(static_cast<std::size_t>(n_nodes));
    std::vector<double> full_rhs(static_cast<std::size_t>(n_nodes), 0.0);

    for (const auto& triangle : triangles) {
        for (int a = 0; a < 3; ++a) {
            const int ia = triangle.node[static_cast<std::size_t>(a)];
            for (int b = 0; b < 3; ++b) {
                const int ib = triangle.node[static_cast<std::size_t>(b)];
                const double stiffness = triangle.r_weight_m * triangle.area_m2
                    * (triangle.dndr[static_cast<std::size_t>(a)]
                           * triangle.dndr[static_cast<std::size_t>(b)]
                       + triangle.dndz[static_cast<std::size_t>(a)]
                           * triangle.dndz[static_cast<std::size_t>(b)]);
                full_rows[static_cast<std::size_t>(ia)].push_back(SparseEntry{ib, stiffness});
            }
        }
    }

    apply_neumann_boundaries(mesh, boundaries, full_rhs);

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

    std::vector<std::vector<SparseEntry>> rows(static_cast<std::size_t>(unknown_count));
    std::vector<double> rhs(static_cast<std::size_t>(unknown_count), 0.0);
    for (int row_node = 0; row_node < n_nodes; ++row_node) {
        const int row_unknown = node_unknown[static_cast<std::size_t>(row_node)];
        if (row_unknown < 0) {
            continue;
        }
        auto& reduced_row = rows[static_cast<std::size_t>(row_unknown)];
        rhs[static_cast<std::size_t>(row_unknown)] += full_rhs[static_cast<std::size_t>(row_node)];
        for (const auto& entry : full_rows[static_cast<std::size_t>(row_node)]) {
            if (dirichlet_mask[static_cast<std::size_t>(entry.column)]) {
                rhs[static_cast<std::size_t>(row_unknown)] -=
                    entry.value * dirichlet_values[static_cast<std::size_t>(entry.column)];
            } else {
                reduced_row.push_back(SparseEntry{
                    node_unknown[static_cast<std::size_t>(entry.column)],
                    entry.value,
                });
            }
        }
    }
    for (std::size_t group = 0; group < floating_groups.size(); ++group) {
        // The rotational weak form omits the common 2*pi factor, so Q/eps0 is scaled likewise.
        rhs[group] += floating_groups[group].net_charge_C / (TWO_PI * EPSILON_0);
    }

    const auto reduced_phi = conjugate_gradient(rows, rhs, numerics.tolerance, numerics.max_iterations);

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

std::array<double, 3> barycentric(const StructuredRZMesh& mesh,
                                  const TriangleCache& triangle,
                                  double r_m,
                                  double z_m) {
    const auto& a = mesh.nodes[static_cast<std::size_t>(triangle.node[0])];
    const auto& b = mesh.nodes[static_cast<std::size_t>(triangle.node[1])];
    const auto& c = mesh.nodes[static_cast<std::size_t>(triangle.node[2])];
    const double det = (b.z_m - c.z_m) * (a.r_m - c.r_m)
                       + (c.r_m - b.r_m) * (a.z_m - c.z_m);
    const double l0 = ((b.z_m - c.z_m) * (r_m - c.r_m)
                       + (c.r_m - b.r_m) * (z_m - c.z_m)) / det;
    const double l1 = ((c.z_m - a.z_m) * (r_m - c.r_m)
                       + (a.r_m - c.r_m) * (z_m - c.z_m)) / det;
    return {l0, l1, 1.0 - l0 - l1};
}

bool contains_barycentric(const std::array<double, 3>& values) {
    return values[0] >= -BARYCENTRIC_TOLERANCE
           && values[1] >= -BARYCENTRIC_TOLERANCE
           && values[2] >= -BARYCENTRIC_TOLERANCE
           && values[0] <= 1.0 + BARYCENTRIC_TOLERANCE
           && values[1] <= 1.0 + BARYCENTRIC_TOLERANCE
           && values[2] <= 1.0 + BARYCENTRIC_TOLERANCE;
}

const TriangleCache& find_containing_triangle(const StructuredRZMesh& mesh,
                                              const std::vector<TriangleCache>& triangles,
                                              double r_m,
                                              double z_m,
                                              std::array<double, 3>& bary_out) {
    for (const auto& triangle : triangles) {
        if (r_m < triangle.r_min_m - BARYCENTRIC_TOLERANCE
            || r_m > triangle.r_max_m + BARYCENTRIC_TOLERANCE
            || z_m < triangle.z_min_m - BARYCENTRIC_TOLERANCE
            || z_m > triangle.z_max_m + BARYCENTRIC_TOLERANCE) {
            continue;
        }
        const auto bary = barycentric(mesh, triangle, r_m, z_m);
        if (contains_barycentric(bary)) {
            bary_out = bary;
            return triangle;
        }
    }
    throw std::runtime_error("Rotational FEM interpolation point lies outside the structured mesh");
}

RotationalSymmetricFieldMap interpolate_to_rz_map(const StructuredRZMesh& mesh,
                                                  const std::vector<TriangleCache>& triangles,
                                                  const std::vector<double>& phi,
                                                  int r_nodes,
                                                  int z_nodes) {
    GridRZ rz(r_nodes, z_nodes, mesh.r_min_m, mesh.r_max_m, mesh.z_min_m, mesh.z_max_m);

    for (int j = 0; j < rz.Nz; ++j) {
        for (int i = 0; i < rz.Nr; ++i) {
            const double r = rz.r[static_cast<std::size_t>(i)];
            const double z = rz.z[static_cast<std::size_t>(j)];
            std::array<double, 3> bary{};
            const auto& triangle = find_containing_triangle(mesh, triangles, r, z, bary);

            double value = 0.0;
            double dphidr = 0.0;
            double dphidz = 0.0;
            for (int local = 0; local < 3; ++local) {
                const int node = triangle.node[static_cast<std::size_t>(local)];
                value += bary[static_cast<std::size_t>(local)] * phi[node];
                dphidr += triangle.dndr[static_cast<std::size_t>(local)] * phi[node];
                dphidz += triangle.dndz[static_cast<std::size_t>(local)] * phi[node];
            }

            const auto idx = rz.index(i, j);
            rz.phi[idx] = value;
            rz.Er[idx] = (i == 0 && mesh.r_min_m <= 0.0) ? 0.0 : -dphidr;
            rz.Ez[idx] = -dphidz;
        }
    }

    return RotationalSymmetricFieldMap{
        rz.Nr,
        rz.Nz,
        rz.r,
        rz.z,
        rz.phi,
        rz.Er,
        rz.Ez,
        {},
    };
}

} // namespace

std::string RotationalSymmetricFemBackend::name() const {
    return "rotational_symmetric_fem";
}

bool RotationalSymmetricFemBackend::supports(const PreparedFieldProblem& problem) const {
    return problem.backend == FieldSolverBackendKind::RotationalSymmetricFem
           && (problem.geometry == GeometryKind::RotationalSymmetric
               || problem.geometry == GeometryKind::ImportedMesh)
           && problem.is_valid()
           && std::all_of(problem.boundaries.begin(), problem.boundaries.end(), supports_boundary_condition);
}

std::unique_ptr<ISolvedField> RotationalSymmetricFemBackend::solve(const PreparedFieldProblem& problem) {
    if (!supports(problem)) {
        throw std::invalid_argument("Rotationally symmetric FEM backend does not support this problem");
    }

    const auto mesh = problem.geometry == GeometryKind::ImportedMesh
        ? load_gmsh2_rz_mesh(problem.mesh_file)
        : make_structured_mesh(problem.rotational_domain);
    validate_boundary_conflicts(mesh, problem.boundaries, problem.rotational_embedded_electrodes);
    const auto triangles = make_triangle_caches(mesh);
    std::vector<char> dirichlet_mask(mesh.nodes.size(), 0);
    std::vector<double> dirichlet_values(mesh.nodes.size(), 0.0);
    apply_dirichlet_boundaries(mesh, problem.boundaries, dirichlet_mask, dirichlet_values);
    apply_embedded_dirichlet_boundaries(mesh,
                                        problem.boundaries,
                                        problem.rotational_embedded_electrodes,
                                        dirichlet_mask,
                                        dirichlet_values);
    require_dirichlet_nodes(dirichlet_mask);
    std::vector<int> floating_group_by_node(mesh.nodes.size(), -1);
    const auto floating_groups =
        apply_floating_boundaries(mesh,
                                  problem.boundaries,
                                  problem.rotational_embedded_electrodes,
                                  dirichlet_mask,
                                  floating_group_by_node);

    const auto phi =
        solve_laplace(mesh,
                      triangles,
                      problem.boundaries,
                      dirichlet_mask,
                      dirichlet_values,
                      floating_group_by_node,
                      floating_groups,
                      problem.numerics);
    FieldMapMetadata metadata;
    metadata.source_backend = name();
    metadata.solver_algorithm = "conjugate_gradient";
    metadata.solver_preconditioner = "none";
    metadata.solver_stopping_measure = "recursive_residual_l2_relative_to_rhs";
    metadata.solver_converged = 1;
    metadata.fem_element_order = 1;
    metadata.geometric_element_order = 1;
    metadata.potential_basis = "P1";
    metadata.fem_total_dofs = phi.size();
    metadata.geometry_kind =
        problem.geometry == GeometryKind::ImportedMesh ? "imported_mesh" : "rotational_symmetric";
    metadata.source_mesh_file = problem.mesh_file;
    metadata.solver_tolerance = problem.numerics.tolerance;
    metadata.solver_max_iterations = problem.numerics.max_iterations;
    const int r_nodes = mesh.is_structured() ? mesh.nr : problem.numerics.r_nodes;
    const int z_nodes = mesh.is_structured() ? mesh.nz : problem.numerics.z_nodes;
    const auto rz_field = interpolate_to_rz_map(mesh, triangles, phi, r_nodes, z_nodes);
    return std::make_unique<SolvedRotationalField>(std::move(metadata), rz_field,
        problem.rotational_embedded_electrodes);
}

} // namespace ICARION::fieldsolver::rotational_symmetric_fem
