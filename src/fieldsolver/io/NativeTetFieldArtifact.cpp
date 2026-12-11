// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "NativeTetFieldArtifact.h"
#include "NativeFemBuildIdentity.h"
#include "fieldsolver/backends/fem_tet/TetP2.h"
#include "fieldsolver/io/FieldSolverProvenance.h"
#include <H5Cpp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <openssl/evp.h>
#include <set>
#include <sstream>
#include <stdexcept>

#ifndef ICARION_NATIVE_SOURCE_COMMIT
#define ICARION_NATIVE_SOURCE_COMMIT "unavailable"
#endif
#ifndef ICARION_NATIVE_FEM_SOURCE_SHA256
#define ICARION_NATIVE_FEM_SOURCE_SHA256 "unavailable"
#endif
#ifndef ICARION_GIT_STATE
#define ICARION_GIT_STATE "unknown"
#endif

namespace ICARION::fieldsolver {
namespace {
constexpr std::size_t JSON_LIMIT = 16 * 1024 * 1024;
const char* FORMAT = "icarion-native-tetrahedral-field";
std::string compact(const Json::Value& j) {
    Json::StreamWriterBuilder b;
    b["indentation"] = "";
    return Json::writeString(b, j);
}
Json::Value parse(const std::string& s) {
    Json::CharReaderBuilder b;
    b["rejectDupKeys"] = true;
    b["failIfExtra"] = true;
    Json::Value j;
    std::string errors;
    std::unique_ptr<Json::CharReader> r(b.newCharReader());
    if (!r->parse(s.data(), s.data() + s.size(), &j, &errors))
        throw std::runtime_error("Invalid native JSON: " + errors);
    return j;
}
void string_attr(H5::H5Object& o, const char* key, const std::string& value) {
    H5::StrType t(H5::PredType::C_S1, value.size());
    auto a = o.createAttribute(key, t, H5::DataSpace(H5S_SCALAR));
    a.write(t, value);
}
std::string string_attr(H5::H5Object& o, const char* key) {
    if (!o.attrExists(key))
        throw std::runtime_error(std::string("Missing native attribute: ") + key);
    auto a = o.openAttribute(key);
    if (a.getTypeClass() != H5T_STRING || a.getSpace().getSimpleExtentNpoints() != 1 ||
        H5Tis_variable_str(a.getDataType().getId()) > 0 || a.getDataType().getSize() > 256)
        throw std::runtime_error("Invalid native string attribute");
    std::string v;
    a.read(a.getStrType(), v);
    if (v.size() > 256)
        throw std::runtime_error("Oversize native string attribute");
    return v;
}
std::vector<hsize_t> dims(H5::DataSet& d) {
    auto space = d.getSpace();
    int rank = space.getSimpleExtentNdims();
    if (rank < 1 || rank > 2)
        throw std::runtime_error("Invalid native dataset rank");
    std::vector<hsize_t> shape(rank);
    space.getSimpleExtentDims(shape.data());
    for (auto n : shape)
        if (!n)
            throw std::runtime_error("Empty native dataset");
    return shape;
}
std::size_t bytes(const std::vector<hsize_t>& shape, std::size_t size) {
    for (auto n : shape) {
        if (n > std::numeric_limits<std::size_t>::max() / size)
            throw std::runtime_error("Native dataset size overflow");
        size *= n;
    }
    return size;
}
std::string dataset_hash(H5::DataSet& d) {
    const auto shape = dims(d);
    const auto type = d.getDataType();
    const std::size_t columns = shape.size() == 2 ? shape[1] : 1;
    const auto row_size = bytes({columns}, type.getSize());
    if (row_size > 65536)
        throw std::runtime_error("Invalid native row size");
    const std::size_t block = std::max<std::size_t>(1, 65536 / row_size);
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx(EVP_MD_CTX_new(), EVP_MD_CTX_free);
    if (!ctx || EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) != 1)
        throw std::runtime_error("Native digest failure");
    std::vector<unsigned char> buffer(block * row_size);
    for (hsize_t offset = 0; offset < shape[0]; offset += block) {
        auto count = shape;
        count[0] = std::min<hsize_t>(block, shape[0] - offset);
        std::vector<hsize_t> start(shape.size(), 0);
        start[0] = offset;
        auto file = d.getSpace();
        file.selectHyperslab(H5S_SELECT_SET, count.data(), start.data());
        H5::DataSpace memory(count.size(), count.data());
        d.read(buffer.data(), type, memory, file);
        if (EVP_DigestUpdate(ctx.get(), buffer.data(), count[0] * row_size) != 1)
            throw std::runtime_error("Native digest failure");
    }
    unsigned char digest[EVP_MAX_MD_SIZE];
    unsigned int n = 0;
    if (EVP_DigestFinal_ex(ctx.get(), digest, &n) != 1)
        throw std::runtime_error("Native digest failure");
    std::ostringstream out;
    for (unsigned int i = 0; i < n; ++i)
        out << std::hex << std::setw(2) << std::setfill('0') << int(digest[i]);
    return out.str();
}
Json::Value description(H5::DataSet& d, const std::string& type) {
    Json::Value j;
    j["type"] = type;
    for (auto n : dims(d))
        j["shape"].append(Json::UInt64(n));
    j["sha256"] = dataset_hash(d);
    return j;
}
template <class T, class Fill>
void write_rows(H5::H5File& file, Json::Value& manifest, const char* name, const H5::DataType& disk,
                const H5::DataType& memory, const char* type, hsize_t rows, hsize_t columns,
                Fill fill) {
    std::vector<hsize_t> shape =
        columns ? std::vector<hsize_t>{rows, columns} : std::vector<hsize_t>{rows};
    H5::DataSpace space(shape.size(), shape.data());
    auto data = file.createDataSet(name, disk, space);
    const hsize_t width = columns ? columns : 1,
                  block = std::max<hsize_t>(1, 65536 / (sizeof(T) * width));
    std::vector<T> buffer(block * width);
    for (hsize_t offset = 0; offset < rows; offset += block) {
        hsize_t nr = std::min(block, rows - offset);
        fill(offset, nr, buffer.data());
        auto count = shape;
        count[0] = nr;
        std::vector<hsize_t> start(shape.size(), 0);
        start[0] = offset;
        auto fs = data.getSpace();
        fs.selectHyperslab(H5S_SELECT_SET, count.data(), start.data());
        H5::DataSpace ms(count.size(), count.data());
        data.write(buffer.data(), memory, ms, fs);
    }
    manifest["datasets"][name] = description(data, type);
}
void write_json(H5::H5File& f, Json::Value& manifest, const char* name, const Json::Value& j) {
    auto text = compact(j);
    if (text.empty() || text.size() > JSON_LIMIT)
        throw std::runtime_error("Native JSON exceeds limit");
    write_rows<unsigned char>(
        f, manifest, name, H5::PredType::STD_U8LE, H5::PredType::NATIVE_UCHAR, "u8", text.size(), 0,
        [&](auto offset, auto count, auto* p) { std::copy_n(text.data() + offset, count, p); });
}
void hard_link(H5::H5File& f, const std::string& name) {
    H5L_info_t info{};
    if (H5Lget_info(f.getId(), name.c_str(), &info, H5P_DEFAULT) < 0 || info.type != H5L_TYPE_HARD)
        throw std::runtime_error("Native artifacts forbid missing, external or soft links: " +
                                 name);
}
void internal_storage(H5::DataSet& d) {
    auto p = d.getCreatePlist();
    if (H5Pget_external_count(p.getId()) != 0 || H5Pget_layout(p.getId()) == H5D_VIRTUAL)
        throw std::runtime_error("Native artifacts require self-contained nonvirtual datasets");
}
std::string read_text(H5::H5File& file, const char* name) {
    hard_link(file, name);
    auto d = file.openDataSet(name);
    internal_storage(d);
    auto shape = dims(d);
    if (shape.size() != 1 || shape[0] > JSON_LIMIT ||
        H5Tequal(d.getDataType().getId(), H5::PredType::STD_U8LE.getId()) <= 0)
        throw std::runtime_error("Invalid native JSON dataset");
    std::string text(shape[0], '\0');
    d.read(text.data(), H5::PredType::NATIVE_UCHAR);
    return text;
}
const H5::DataType& disk_type(const std::string& name) {
    if (name == "f64")
        return H5::PredType::IEEE_F64LE;
    if (name == "i64")
        return H5::PredType::STD_I64LE;
    if (name == "i32")
        return H5::PredType::STD_I32LE;
    if (name == "u64")
        return H5::PredType::STD_U64LE;
    if (name == "u8")
        return H5::PredType::STD_U8LE;
    throw std::runtime_error("Unknown native scalar type");
}
template <class T, class Consume>
void read_rows(H5::H5File& file, const char* name, const H5::DataType& memory, Consume consume) {
    hard_link(file, name);
    auto d = file.openDataSet(name);
    internal_storage(d);
    auto shape = dims(d);
    const hsize_t width = shape.size() == 2 ? shape[1] : 1,
                  block = std::max<hsize_t>(1, 65536 / (sizeof(T) * width));
    std::vector<T> buffer(block * width);
    for (hsize_t offset = 0; offset < shape[0]; offset += block) {
        auto count = shape;
        count[0] = std::min(block, shape[0] - offset);
        std::vector<hsize_t> start(shape.size(), 0);
        start[0] = offset;
        auto fs = d.getSpace();
        fs.selectHyperslab(H5S_SELECT_SET, count.data(), start.data());
        H5::DataSpace ms(count.size(), count.data());
        d.read(buffer.data(), memory, ms, fs);
        consume(offset, count[0], buffer.data());
    }
}
void provenance_valid(const Json::Value& p) {
    if (!p.isObject() || p["backend"] != "fem_tet" || !p["source_identity"].isString() ||
        p["source_identity"].asString().empty() || !p["input_mesh_sha256"].isString() ||
        p["input_mesh_sha256"].asString().size() != 64 ||
        (p["coefficient_origin"] != "fem_solve" &&
         p["coefficient_origin"] != "manufactured_reference"))
        throw std::runtime_error("Missing native FEM source/mesh/solver provenance");
    if (p["coefficient_origin"] == "fem_solve" && p["solver"]["converged"] != 1)
        throw std::runtime_error("Native field requires converged solve provenance");
}
} // namespace
void write_native_tet_field(const std::filesystem::path& path,
                            const fem_tet::ISolvedTetField& field, const Json::Value& geometry,
                            const Json::Value& provenance) {
    try {
        provenance_valid(provenance);
        NativePhysicalGeometry physical(geometry);
        const auto& mesh = field.native_mesh();
        const auto& phi = field.native_potential();
        const int order = field.metadata().fem_element_order.value_or(0);
        if (order != 1 && order != 2)
            throw std::runtime_error("Invalid native FEM order");
        for (double x : phi)
            if (!std::isfinite(x))
                throw std::runtime_error("Nonfinite native potential coefficient");
        double deviation = physical.validate_mesh(mesh);
        const auto* topology = field.native_p2_topology();
        if (order == 2 && !topology)
            throw std::runtime_error("Missing solved native P2 topology");
        if (std::filesystem::exists(path))
            throw std::runtime_error("Refusing to overwrite an existing native field artifact");
        H5::H5File file(path.string(), H5F_ACC_EXCL);
        file.createGroup("native_tet");
        Json::Value m;
        m["format"] = FORMAT;
        m["version"] = "1.0.0";
        m["coordinate_system"] = "cartesian_global";
        m["units_coordinates"] = "m";
        m["units_potential"] = "V";
        m["units_field"] = "V/m";
        m["electric_field_convention"] = "E=-grad(phi)";
        m["geometric_element_order"] = 1;
        m["potential_order"] = order;
        m["material_model"] = "homogeneous_vacuum";
        m["relative_permittivity"] = 1.;
        m["dof_layout"] = "vertices_then_lexicographic_undirected_edges";
        m["physical_geometry_sha256"] = physical.identity();
        m["geometry_deviation_bound_m"] = deviation;
        write_rows<double>(file, m, "native_tet/vertices_m", H5::PredType::IEEE_F64LE,
                           H5::PredType::NATIVE_DOUBLE, "f64", mesh.nodes.size(), 3,
                           [&](auto o, auto n, auto* p) {
                               for (std::size_t i = 0; i < n; ++i) {
                                   auto v = mesh.nodes[o + i];
                                   p[3 * i] = v.x;
                                   p[3 * i + 1] = v.y;
                                   p[3 * i + 2] = v.z;
                               }
                           });
        write_rows<std::int64_t>(file, m, "native_tet/tetrahedra", H5::PredType::STD_I64LE,
                                 H5::PredType::NATIVE_INT64, "i64", mesh.tets.size(), 4,
                                 [&](auto o, auto n, auto* p) {
                                     for (std::size_t i = 0; i < n; ++i)
                                         for (int k = 0; k < 4; ++k)
                                             p[4 * i + k] = mesh.tets[o + i].nodes[k];
                                 });
        write_rows<std::int32_t>(file, m, "native_tet/volume_tags", H5::PredType::STD_I32LE,
                                 H5::PredType::NATIVE_INT32, "i32", mesh.tets.size(), 0,
                                 [&](auto o, auto n, auto* p) {
                                     for (std::size_t i = 0; i < n; ++i)
                                         p[i] = mesh.tets[o + i].physical_tag;
                                 });
        write_rows<double>(file, m, "native_tet/potential_V", H5::PredType::IEEE_F64LE,
                           H5::PredType::NATIVE_DOUBLE, "f64", phi.size(), 0,
                           [&](auto o, auto n, auto* p) { std::copy_n(phi.data() + o, n, p); });
        write_rows<std::uint64_t>(file, m, "native_tet/element_dofs", H5::PredType::STD_U64LE,
                                  H5::PredType::NATIVE_UINT64, "u64", mesh.tets.size(),
                                  order == 2 ? 10 : 4, [&](auto o, auto n, auto* p) {
                                      for (std::size_t i = 0; i < n; ++i)
                                          for (int k = 0; k < (order == 2 ? 10 : 4); ++k)
                                              p[i * (order == 2 ? 10 : 4) + k] =
                                                  order == 2 ? topology->element_dofs[o + i][k]
                                                             : mesh.tets[o + i].nodes[k];
                                  });
        write_rows<std::int64_t>(file, m, "native_tet/boundary_triangles", H5::PredType::STD_I64LE,
                                 H5::PredType::NATIVE_INT64, "i64", mesh.boundary_faces.size(), 3,
                                 [&](auto o, auto n, auto* p) {
                                     for (std::size_t i = 0; i < n; ++i)
                                         for (int k = 0; k < 3; ++k)
                                             p[3 * i + k] = mesh.boundary_faces[o + i].nodes[k];
                                 });
        write_rows<std::int32_t>(file, m, "native_tet/boundary_tags", H5::PredType::STD_I32LE,
                                 H5::PredType::NATIVE_INT32, "i32", mesh.boundary_faces.size(), 0,
                                 [&](auto o, auto n, auto* p) {
                                     for (std::size_t i = 0; i < n; ++i)
                                         p[i] = mesh.boundary_faces[o + i].physical_tag;
                                 });
        Json::Value names(Json::arrayValue);
        for (auto& [key, name] : mesh.physical_names) {
            Json::Value j;
            j["dimension"] = key.dimension;
            j["tag"] = key.tag;
            j["name"] = name;
            names.append(j);
        }
        write_json(file, m, "native_tet/physical_groups_json", names);
        write_json(file, m, "native_tet/geometry_json", geometry);
        write_json(file, m, "native_tet/provenance_json", provenance);
        const auto text = compact(m);
        Json::Value unused;
        write_rows<unsigned char>(
            file, unused, "manifest_json", H5::PredType::STD_U8LE, H5::PredType::NATIVE_UCHAR, "u8",
            text.size(), 0, [&](auto o, auto n, auto* p) { std::copy_n(text.data() + o, n, p); });
        string_attr(file, "native_fem_format", FORMAT);
        string_attr(file, "native_fem_format_version", "1.0.0");
        string_attr(file, "manifest_sha256", native_sha256(text.data(), text.size()));
        for (auto key : {"coordinate_system", "units_coordinates", "units_field", "units_potential",
                         "electric_field_convention"})
            string_attr(file, key, m[key].asString());
        file.flush(H5F_SCOPE_GLOBAL);
    } catch (const H5::Exception& e) {
        throw std::runtime_error("Native FEM artifact write: " + e.getDetailMsg());
    }
}
LoadedNativeTetField load_native_tet_field(const std::filesystem::path& path,
                                           const NativeTetLoadLimits& limits) {
    try {
        auto start = std::chrono::steady_clock::now();
        H5::H5File file(path.string(), H5F_ACC_RDONLY);
        if (string_attr(file, "native_fem_format") != FORMAT ||
            string_attr(file, "native_fem_format_version") != "1.0.0")
            throw std::runtime_error("Unsupported native field format/version; legacy Cartesian "
                                     "files are not native coefficients");
        hard_link(file, "native_tet");
        auto text = read_text(file, "manifest_json");
        if (native_sha256(text.data(), text.size()) != string_attr(file, "manifest_sha256"))
            throw std::runtime_error("Native manifest integrity failure");
        auto m = parse(text);
        if (m["format"] != FORMAT || m["version"] != "1.0.0" || m["geometric_element_order"] != 1 ||
            m["material_model"] != "homogeneous_vacuum" || m["relative_permittivity"] != 1. ||
            m["dof_layout"] != "vertices_then_lexicographic_undirected_edges")
            throw std::runtime_error("Unsupported native basis/material contract");
        for (auto [key, value] :
             {std::pair{"coordinate_system", "cartesian_global"},
              std::pair{"units_coordinates", "m"}, std::pair{"units_potential", "V"},
              std::pair{"units_field", "V/m"},
              std::pair{"electric_field_convention", "E=-grad(phi)"}})
            if (m[key] != value || string_attr(file, key) != value)
                throw std::runtime_error("Invalid native coordinates/units/gradient convention");
        if (!m["potential_order"].isInt())
            throw std::runtime_error("Invalid native element order");
        int order = m["potential_order"].asInt();
        if (order != 1 && order != 2)
            throw std::runtime_error("Unsupported native element order");
        const std::map<std::string, std::pair<std::string, std::size_t>> required = {
            {"native_tet/vertices_m", {"f64", 3}},
            {"native_tet/tetrahedra", {"i64", 4}},
            {"native_tet/volume_tags", {"i32", 0}},
            {"native_tet/potential_V", {"f64", 0}},
            {"native_tet/element_dofs", {"u64", order == 2 ? 10u : 4u}},
            {"native_tet/boundary_triangles", {"i64", 3}},
            {"native_tet/boundary_tags", {"i32", 0}},
            {"native_tet/physical_groups_json", {"u8", 0}},
            {"native_tet/geometry_json", {"u8", 0}},
            {"native_tet/provenance_json", {"u8", 0}}};
        if (!m["datasets"].isObject() || m["datasets"].size() != required.size())
            throw std::runtime_error("Missing/unknown native payloads");
        std::map<std::string, hsize_t> rows;
        std::size_t total = 0;
        for (auto& [name, spec] : required) {
            if (H5Lexists(file.getId(), name.c_str(), H5P_DEFAULT) <= 0)
                throw std::runtime_error("Missing native dataset: " + name);
            hard_link(file, name);
            auto d = file.openDataSet(name);
            internal_storage(d);
            auto shape = dims(d);
            if (shape.size() != (spec.second ? 2u : 1u) ||
                (spec.second && shape[1] != spec.second) ||
                H5Tequal(d.getDataType().getId(), disk_type(spec.first).getId()) <= 0)
                throw std::runtime_error("Invalid native dataset type/shape: " + name);
            std::size_t n = bytes(shape, d.getDataType().getSize());
            if (n > limits.maximum_payload_bytes - total)
                throw std::runtime_error("Native payload exceeds configured load limit");
            total += n;
            rows[name] = shape[0];
            if (compact(m["datasets"][name]) != compact(description(d, spec.first)))
                throw std::runtime_error("Native payload integrity failure: " + name);
        }
        std::size_t nv = rows["native_tet/vertices_m"], nt = rows["native_tet/tetrahedra"],
                    nd = rows["native_tet/potential_V"], nb = rows["native_tet/boundary_triangles"];
        if (nv > limits.maximum_vertices || nt > limits.maximum_tetrahedra ||
            nd > limits.maximum_dofs || nv > std::size_t(std::numeric_limits<int>::max()) ||
            nb > 4 * nt || rows["native_tet/volume_tags"] != nt ||
            rows["native_tet/element_dofs"] != nt || rows["native_tet/boundary_tags"] != nb)
            throw std::runtime_error("Invalid native payload inventory or load count limit");
        if (nt > (limits.maximum_estimated_workspace_bytes / 2048) ||
            nv > (limits.maximum_estimated_workspace_bytes / 128) ||
            nd > (limits.maximum_estimated_workspace_bytes / 128))
            throw std::runtime_error("Native reconstruction workspace exceeds configured limit");
        std::size_t estimate = 0;
        for (auto term : {nt * 2048, nv * 128, nd * 128}) {
            if (term > limits.maximum_estimated_workspace_bytes - estimate)
                throw std::runtime_error(
                    "Native reconstruction workspace exceeds configured limit");
            estimate += term;
        }
        LoadedNativeTetField out;
        out.provenance = parse(read_text(file, "native_tet/provenance_json"));
        provenance_valid(out.provenance);
        auto physical = std::make_shared<NativePhysicalGeometry>(
            parse(read_text(file, "native_tet/geometry_json")));
        if (physical->identity() != m["physical_geometry_sha256"].asString())
            throw std::runtime_error("Native physical-geometry identity mismatch");
        fem_tet::TetMesh mesh;
        mesh.nodes.resize(nv);
        mesh.tets.resize(nt);
        mesh.boundary_faces.resize(nb);
        std::vector<double> phi(nd);
        read_rows<double>(file, "native_tet/vertices_m", H5::PredType::NATIVE_DOUBLE,
                          [&](auto o, auto n, auto* p) {
                              for (std::size_t i = 0; i < n; ++i)
                                  mesh.nodes[o + i] = {p[3 * i], p[3 * i + 1], p[3 * i + 2]};
                          });
        read_rows<std::int64_t>(file, "native_tet/tetrahedra", H5::PredType::NATIVE_INT64,
                                [&](auto o, auto n, auto* p) {
                                    for (std::size_t i = 0; i < n; ++i)
                                        for (int k = 0; k < 4; ++k) {
                                            auto v = p[4 * i + k];
                                            if (v < 0 || std::uint64_t(v) >= nv)
                                                throw std::runtime_error(
                                                    "Invalid native vertex connectivity");
                                            mesh.tets[o + i].nodes[k] = int(v);
                                        }
                                });
        read_rows<std::int32_t>(file, "native_tet/volume_tags", H5::PredType::NATIVE_INT32,
                                [&](auto o, auto n, auto* p) {
                                    for (std::size_t i = 0; i < n; ++i)
                                        mesh.tets[o + i].physical_tag = p[i];
                                });
        read_rows<double>(file, "native_tet/potential_V", H5::PredType::NATIVE_DOUBLE,
                          [&](auto o, auto n, auto* p) { std::copy_n(p, n, phi.data() + o); });
        read_rows<std::int64_t>(file, "native_tet/boundary_triangles", H5::PredType::NATIVE_INT64,
                                [&](auto o, auto n, auto* p) {
                                    for (std::size_t i = 0; i < n; ++i)
                                        for (int k = 0; k < 3; ++k) {
                                            auto v = p[3 * i + k];
                                            if (v < 0 || std::uint64_t(v) >= nv)
                                                throw std::runtime_error(
                                                    "Invalid native boundary connectivity");
                                            mesh.boundary_faces[o + i].nodes[k] = int(v);
                                        }
                                });
        read_rows<std::int32_t>(file, "native_tet/boundary_tags", H5::PredType::NATIVE_INT32,
                                [&](auto o, auto n, auto* p) {
                                    for (std::size_t i = 0; i < n; ++i)
                                        mesh.boundary_faces[o + i].physical_tag = p[i];
                                });
        auto names = parse(read_text(file, "native_tet/physical_groups_json"));
        if (!names.isArray())
            throw std::runtime_error("Invalid native physical groups");
        for (auto& j : names) {
            if (!j["dimension"].isInt() || !j["tag"].isInt() || !j["name"].isString() ||
                !mesh.physical_names
                     .emplace(fem_tet::PhysicalGroupKey{j["dimension"].asInt(), j["tag"].asInt()},
                              j["name"].asString())
                     .second)
                throw std::runtime_error("Invalid native physical group identity");
        }
        out.geometry_deviation_bound_m = physical->validate_mesh(mesh);
        if (!m["geometry_deviation_bound_m"].isNumeric() ||
            out.geometry_deviation_bound_m != m["geometry_deviation_bound_m"].asDouble())
            throw std::runtime_error("Native geometric bound mismatch");
        out.physical_geometry = std::move(physical);
        out.estimated_workspace_bytes = estimate;
        auto reconstruct = std::chrono::steady_clock::now();
        out.field = fem_tet::restore_tet_field(
            std::move(mesh), std::move(phi), order,
            std::min(limits.maximum_spatial_index_entries,
                     limits.maximum_estimated_workspace_bytes / (2 * sizeof(int))));
        out.reconstruct_seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - reconstruct).count();
        const auto* topology = out.field->native_p2_topology();
        const auto& restored = out.field->native_mesh();
        read_rows<std::uint64_t>(
            file, "native_tet/element_dofs", H5::PredType::NATIVE_UINT64,
            [&](auto o, auto n, auto* p) {
                for (std::size_t i = 0; i < n; ++i)
                    for (int k = 0; k < (order == 2 ? 10 : 4); ++k) {
                        auto expected = order == 2 ? topology->element_dofs[o + i][k]
                                                   : std::size_t(restored.tets[o + i].nodes[k]);
                        if (p[i * (order == 2 ? 10 : 4) + k] != expected)
                            throw std::runtime_error(
                                "Invalid/inconsistent native element-to-DOF connectivity");
                    }
            });
        out.load_seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        return out;
    } catch (const H5::Exception& e) {
        throw std::runtime_error("Native FEM artifact read: " + e.getDetailMsg());
    }
}
Json::Value native_build_provenance(const PublicFieldSolverConfig& config,
                                    const FieldMapMetadata& metadata) {
    Json::Value p;
    p["backend"] = "fem_tet";
    p["source_identity"] = ICARION_NATIVE_SOURCE_COMMIT;
    p["native_source_sha256"] = ICARION_NATIVE_FEM_SOURCE_SHA256;
    p["git_state"] = ICARION_GIT_STATE;
    p["source_identity_capture"] = "configure_time_native_sources";
    p["coefficient_origin"] = "fem_solve";
    p["input_mesh_sha256"] = native_file_sha256(metadata.source_mesh_file);
    auto source = config.source_config_json.empty() ? resolved_fieldsolver_json(config)
                                                    : config.source_config_json;
    p["source_config_sha256"] = native_sha256(source.data(), source.size());
    p["source_config"] = parse(source);
    p["resolved_config"] = parse(resolved_fieldsolver_json(config));
    p["geometry_source_path"] = config.geometry.source_path;
    if (!config.geometry.source_path.empty())
        p["geometry_source_sha256"] = native_file_sha256(config.geometry.source_path);
    p["solver"]["converged"] = metadata.solver_converged.value_or(0);
    p["solver"]["iterations"] = metadata.solver_iterations.value_or(0);
    p["solver"]["relative_residual"] = metadata.solver_relative_residual.value_or(0.);
    p["solver"]["stopping_measure"] = metadata.solver_stopping_measure;
    p["solver"]["tolerance"] = metadata.solver_tolerance.value_or(0.);
    return p;
}
} // namespace ICARION::fieldsolver
