// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "NativePhysicalGeometry.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <openssl/evp.h>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ICARION::fieldsolver {
namespace {
double dot(Vec3 a, Vec3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
Vec3 cross(Vec3 a, Vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
double length(Vec3 a) {
    return std::hypot(a.x, a.y, a.z);
}
long double radial_squared_gap(Vec3 r, long double radius) {
    std::array<long double, 3> c{std::abs(static_cast<long double>(r.x)),
                                 std::abs(static_cast<long double>(r.y)),
                                 std::abs(static_cast<long double>(r.z))};
    std::sort(c.begin(), c.end());
    return std::fma(c[2] - radius, c[2] + radius, std::fma(c[0], c[0], c[1] * c[1]));
}

void finite(Vec3 p) {
    if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
        throw std::invalid_argument("Nonfinite physical geometry position");
}
void keys(const Json::Value& j, std::initializer_list<const char*> allowed) {
    if (!j.isObject())
        throw std::invalid_argument("Native physical geometry requires objects");
    std::set<std::string> names;
    for (auto a : allowed)
        names.insert(a);
    for (auto& k : j.getMemberNames())
        if (!names.count(k))
            throw std::invalid_argument("Unknown native geometry member: " + k);
}
double number(const Json::Value& j) {
    if (!j.isNumeric() || j.isBool() || !std::isfinite(j.asDouble()))
        throw std::invalid_argument("Invalid native geometry number");
    return j.asDouble();
}
Vec3 vector3(const Json::Value& j) {
    if (!j.isArray() || j.size() != 3)
        throw std::invalid_argument("Expected native geometry 3-vector");
    return {number(j[0]), number(j[1]), number(j[2])};
}
std::vector<int> tags(const Json::Value& j) {
    if (!j.isArray())
        throw std::invalid_argument("Expected boundary tag array");
    std::vector<int> out;
    for (auto& v : j) {
        if (!v.isInt() || v.asInt() <= 0)
            throw std::invalid_argument("Invalid boundary tag");
        out.push_back(v.asInt());
    }
    return out;
}
// Minimum Euclidean radius on a triangle: plane projection when interior,
// otherwise the minimum over its edges. No FEM basis is reimplemented here.
double triangle_radius_min(Vec3 a, Vec3 b, Vec3 c) {
    Vec3 u = b - a, v = c - a, n = cross(u, v);
    double n2 = dot(n, n);
    if (!(n2 > 0.) || !std::isfinite(n2))
        throw std::invalid_argument("Degenerate native boundary triangle");
    Vec3 q = n * (dot(n, a) / n2), w = q - a;
    double uu = dot(u, u), uv = dot(u, v), vv = dot(v, v), den = n2;
    double s = (dot(w, u) * vv - dot(w, v) * uv) / den, t = (dot(w, v) * uu - dot(w, u) * uv) / den;
    if (s >= 0. && t >= 0. && s + t <= 1.)
        return length(q);
    double best = std::numeric_limits<double>::infinity();
    for (auto edge : {std::pair{a, b}, std::pair{b, c}, std::pair{c, a}}) {
        Vec3 d = edge.second - edge.first;
        double h = std::clamp(-dot(edge.first, d) / dot(d, d), 0., 1.);
        best = std::min(best, length(edge.first + d * h));
    }
    return best;
}
std::string digest(EVP_MD_CTX* ctx) {
    unsigned char md[EVP_MAX_MD_SIZE];
    unsigned int count = 0;
    if (EVP_DigestFinal_ex(ctx, md, &count) != 1)
        throw std::runtime_error("Native SHA256 failure");
    std::ostringstream s;
    for (unsigned int i = 0; i < count; ++i)
        s << std::hex << std::setw(2) << std::setfill('0') << int(md[i]);
    return s.str();
}
} // namespace
std::string native_sha256(const void* data, std::size_t size) {
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> c(EVP_MD_CTX_new(), EVP_MD_CTX_free);
    if (!c || EVP_DigestInit_ex(c.get(), EVP_sha256(), nullptr) != 1 ||
        EVP_DigestUpdate(c.get(), data, size) != 1)
        throw std::runtime_error("Native SHA256 failure");
    return digest(c.get());
}
std::string native_file_sha256(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f)
        throw std::runtime_error("Cannot hash native source: " + path);
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> c(EVP_MD_CTX_new(), EVP_MD_CTX_free);
    if (!c || EVP_DigestInit_ex(c.get(), EVP_sha256(), nullptr) != 1)
        throw std::runtime_error("Native SHA256 failure");
    char buf[65536];
    while (f) {
        f.read(buf, sizeof(buf));
        if (f.gcount() && EVP_DigestUpdate(c.get(), buf, f.gcount()) != 1)
            throw std::runtime_error("Native SHA256 failure");
    }
    if (!f.eof())
        throw std::runtime_error("Native source hash read failure");
    return digest(c.get());
}
NativePhysicalGeometry::NativePhysicalGeometry(const std::string& text)
    : NativePhysicalGeometry([&] {
          Json::CharReaderBuilder builder;
          builder["rejectDupKeys"] = true;
          builder["failIfExtra"] = true;
          Json::Value value;
          std::string errors;
          std::unique_ptr<Json::CharReader> reader(builder.newCharReader());
          if (!reader->parse(text.data(), text.data() + text.size(), &value, &errors))
              throw std::invalid_argument("Invalid physical geometry JSON: " + errors);
          return value;
      }()) {}
NativePhysicalGeometry::NativePhysicalGeometry(const Json::Value& j) : description_(j) {
    keys(j, {"contract", "reference_box_m", "conductors", "reference_boundary_tags",
             "maximum_conductor_deviation_m"});
    if (j["contract"] != "analytic_physical_mesh_intersection_v1")
        throw std::invalid_argument(
            "Unsupported native physical geometry contract; exact STEP/CAD is not inferred");
    const auto& box = j["reference_box_m"];
    if (!box.isArray() || box.size() != 2)
        throw std::invalid_argument("Missing native reference box");
    box_min_ = vector3(box[0]);
    box_max_ = vector3(box[1]);
    if (!(box_min_.x < box_max_.x && box_min_.y < box_max_.y && box_min_.z < box_max_.z))
        throw std::invalid_argument("Invalid native reference box");
    maximum_deviation_m_ = number(j["maximum_conductor_deviation_m"]);
    if (maximum_deviation_m_ < 0.)
        throw std::invalid_argument("Negative native geometric accuracy budget");
    reference_tags_ = tags(j["reference_boundary_tags"]);
    const auto& list = j["conductors"];
    if (!list.isArray() || list.size() > 256)
        throw std::invalid_argument("Invalid native conductor list");
    std::set<std::string> ids;
    std::set<int> owned(reference_tags_.begin(), reference_tags_.end());
    if (owned.size() != reference_tags_.size())
        throw std::invalid_argument("Duplicate reference boundary tag");
    for (auto& value : list) {
        keys(value, {"id", "kind", "center_m", "radius_m", "planes", "boundary_tags"});
        Body b;
        if (!value["id"].isString() || value["id"].asString().empty() ||
            !ids.insert(value["id"].asString()).second)
            throw std::invalid_argument("Invalid native conductor identity");
        b.id = value["id"].asString();
        b.kind = value["kind"].asString();
        b.tags = tags(value["boundary_tags"]);
        if (b.tags.empty())
            throw std::invalid_argument("Conductor requires boundary tags");
        for (int tag : b.tags)
            if (!owned.insert(tag).second)
                throw std::invalid_argument("Ambiguous native boundary ownership");
        if (b.kind == "sphere" || b.kind == "exterior_sphere") {
            if (value.isMember("planes"))
                throw std::invalid_argument("Sphere cannot specify planes");
            b.center = vector3(value["center_m"]);
            b.radius = number(value["radius_m"]);
            if (!(b.radius > 0.))
                throw std::invalid_argument("Invalid physical sphere radius");
        } else if (b.kind == "halfspaces") {
            if (value.isMember("center_m") || value.isMember("radius_m"))
                throw std::invalid_argument("Halfspaces cannot specify sphere parameters");
            auto& ps = value["planes"];
            if (!ps.isArray() || ps.empty() || ps.size() > 64)
                throw std::invalid_argument("Invalid physical halfspaces");
            for (auto& plane : ps) {
                if (!plane.isArray() || plane.size() != 4)
                    throw std::invalid_argument("Plane requires nx,ny,nz,d in metres");
                Vec3 n{number(plane[0]), number(plane[1]), number(plane[2])};
                double d = number(plane[3]), scale = length(n);
                if (!(scale > 0.) || !std::isfinite(scale))
                    throw std::invalid_argument("Invalid physical plane normal");
                b.planes.push_back({n.x / scale, n.y / scale, n.z / scale, d / scale});
            }
        } else
            throw std::invalid_argument("Unsupported physical conductor primitive: " + b.kind);
        if (b.kind == "halfspaces") {
            for (std::size_t i = 0; i < b.planes.size(); ++i)
                for (std::size_t k = 0; k < i; ++k) {
                    const auto& a = b.planes[i];
                    const auto& c = b.planes[k];
                    double cosine = a[0] * c[0] + a[1] * c[1] + a[2] * c[2];
                    if (std::abs(cosine) > 64 * std::numeric_limits<double>::epsilon() &&
                        std::abs(std::abs(cosine) - 1.) >
                            64 * std::numeric_limits<double>::epsilon())
                        throw std::invalid_argument(
                            "Native v1 halfspaces require orthogonal or parallel plane normals");
                    if (cosine < -.5 && a[3] + c[3] <= 0.)
                        throw std::invalid_argument("Empty or zero-thickness physical conductor");
                }
        }
        bodies_.push_back(std::move(b));
    }
    Json::StreamWriterBuilder builder;
    builder["indentation"] = "";
    const auto canonical = Json::writeString(builder, description_);
    identity_ = native_sha256(canonical.data(), canonical.size());
}
bool NativePhysicalGeometry::in_reference_box(const Vec3& p) const {
    finite(p);
    return p.x >= box_min_.x && p.x <= box_max_.x && p.y >= box_min_.y && p.y <= box_max_.y &&
           p.z >= box_min_.z && p.z <= box_max_.z;
}
double NativePhysicalGeometry::Body::distance(const Vec3& p) const {
    if (kind == "sphere" || kind == "exterior_sphere") {
        const Vec3 r = p - center;
        const double radial = length(r), separation = radial - radius;
        // A precision filter, not a physical boundary layer: use ordinary
        // subtraction only when its sign is separated from roundoff. The
        // cancellation-prone neighborhood uses the factored expression below.
        if (std::abs(separation) >
            32. * std::numeric_limits<double>::epsilon() * std::max(radial, radius))
            return kind == "sphere" ? separation : -separation;
        std::array<long double, 3> component{std::abs(static_cast<long double>(r.x)),
                                             std::abs(static_cast<long double>(r.y)),
                                             std::abs(static_cast<long double>(r.z))};
        std::sort(component.begin(), component.end());
        const long double R = radius;
        // (|r|-R)=(|r|^2-R^2)/(|r|+R). Factoring the largest
        // component preserves the tiny positive clearance along an exact
        // tangent where hypot(r)-R rounds to zero. No geometric skin is added.
        const long double gap = radial_squared_gap(r, R);
        const long double denominator = std::hypot(component[0], component[1], component[2]) + R;
        return static_cast<double>((kind == "sphere" ? gap : -gap) / denominator);
    }
    double d = -std::numeric_limits<double>::infinity();
    for (auto& q : planes)
        d = std::max(d, q[0] * p.x + q[1] * p.y + q[2] * p.z - q[3]);
    return d;
}
Vec3 NativePhysicalGeometry::Body::normal(const Vec3& p) const {
    if (kind == "sphere" || kind == "exterior_sphere") {
        Vec3 d = p - center;
        double r = length(d);
        if (!(r > 0.))
            throw std::runtime_error("Undefined physical sphere normal");
        return d * ((kind == "sphere" ? 1. : -1.) / r);
    }
    auto it = std::max_element(planes.begin(), planes.end(), [&](auto& a, auto& b) {
        return a[0] * p.x + a[1] * p.y + a[2] * p.z - a[3] <
               b[0] * p.x + b[1] * p.y + b[2] * p.z - b[3];
    });
    return {(*it)[0], (*it)[1], (*it)[2]};
}
geometry::PhysicalPoint NativePhysicalGeometry::classify(const Vec3& p) const {
    finite(p);
    geometry::PhysicalPoint out;
    out.vacuum_distance_m = std::numeric_limits<double>::infinity();
    for (auto& b : bodies_) {
        double d = b.distance(p);
        if (!std::isfinite(d))
            throw std::runtime_error("Nonfinite physical classification");
        if (d < out.vacuum_distance_m) {
            out.vacuum_distance_m = d;
            out.conductor_id = b.id;
        }
    }
    out.kind = out.vacuum_distance_m < 0.    ? geometry::PhysicalPointKind::ConductorInterior
               : out.vacuum_distance_m == 0. ? geometry::PhysicalPointKind::Boundary
                                             : geometry::PhysicalPointKind::Vacuum;
    return out;
}
std::optional<double> NativePhysicalGeometry::Body::entry(const Vec3& a, const Vec3& b) const {
    if (distance(a) <= 0.)
        return 0.;
    Vec3 d = b - a;
    if (kind == "halfspaces") {
        double lo = 0., hi = 1.;
        for (auto& p : planes) {
            double c = p[0] * a.x + p[1] * a.y + p[2] * a.z - p[3],
                   v = p[0] * d.x + p[1] * d.y + p[2] * d.z;
            if (v == 0.) {
                if (c > 0.)
                    return {};
                continue;
            }
            double t = -c / v;
            if (v < 0.)
                lo = std::max(lo, t);
            else
                hi = std::min(hi, t);
            if (lo > hi)
                return {};
        }
        return lo <= 1. && hi >= 0. ? std::optional<double>(lo) : std::nullopt;
    }
    Vec3 r = a - center;
    double scale = std::max({length(r), length(d), radius});
    r = {r.x / scale, r.y / scale, r.z / scale};
    d = {d.x / scale, d.y / scale, d.z / scale};
    const double rr = radius / scale, speed = length(d);
    if (!(speed > 0.))
        return {};
    const Vec3 direction{d.x / speed, d.y / speed, d.z / speed};
    // Compute the discriminant from the perpendicular line distance. B*B-A*C
    // cancels at tangency and can turn an exact touch into a missed contact.
    const double line_distance = length(cross(r, direction));
    if (line_distance > rr)
        return {};
    const double root = std::sqrt((rr - line_distance) * (rr + line_distance));
    const double B = dot(r, direction);
    const double C = static_cast<double>(radial_squared_gap(r, rr));
    const double q = -B - std::copysign(root, B);
    double lo = q / speed, hi = q == 0. ? 0. : C / (q * speed);
    if (lo > hi)
        std::swap(lo, hi);
    double t = kind == "sphere" ? lo : hi;
    if (t >= 0. && t <= 1.)
        return t;
    return {};
}
std::optional<geometry::ConductorContact>
NativePhysicalGeometry::first_contact(const Vec3& a, const Vec3& b) const {
    finite(a);
    finite(b);
    std::optional<geometry::ConductorContact> out;
    for (auto& body : bodies_) {
        auto t = body.entry(a, b);
        if (t && (!out || *t < out->fraction)) {
            Vec3 p = a + (b - a) * (*t);
            out = geometry::ConductorContact{*t, p, body.normal(p), body.id};
        }
    }
    return out;
}
double NativePhysicalGeometry::Body::triangle_deviation(const Vec3& a, const Vec3& b,
                                                        const Vec3& c) const {
    if (kind == "sphere" || kind == "exterior_sphere") {
        double lo = triangle_radius_min(a - center, b - center, c - center),
               hi = std::max({length(a - center), length(b - center), length(c - center)});
        return std::max(std::abs(lo - radius), std::abs(hi - radius));
    }
    double best = std::numeric_limits<double>::infinity();
    for (auto& p : planes) {
        double bound = 0.;
        for (Vec3 v : {a, b, c})
            bound = std::max(bound, std::abs(p[0] * v.x + p[1] * v.y + p[2] * v.z - p[3]));
        best = std::min(best, bound);
    } // Distance to a trimmed orthogonal face is bounded by its plane distance
    // plus the corrections needed to satisfy every other halfspace.
    double trim = 0.;
    for (auto& p : planes) {
        double violation = 0.;
        for (Vec3 v : {a, b, c})
            violation = std::max(violation, p[0] * v.x + p[1] * v.y + p[2] * v.z - p[3]);
        trim += violation;
    }
    return best + trim;
}
double NativePhysicalGeometry::validate_mesh(const fem_tet::TetMesh& mesh) const {
    if (mesh.nodes.empty() || mesh.tets.empty() || mesh.boundary_faces.empty())
        throw std::invalid_argument("Native mesh requires a complete boundary");
    for (auto p : mesh.nodes)
        if (!in_reference_box(p))
            throw std::invalid_argument("Native vertex outside physical reference box");
    struct Face {
        std::array<int, 3> n;
        std::size_t owner;
    };
    std::vector<Face> faces;
    faces.reserve(4 * mesh.tets.size());
    for (std::size_t i = 0; i < mesh.tets.size(); ++i) {
        auto n = mesh.tets[i].nodes;
        std::set<int> unique;
        for (int v : n)
            if (v < 0 || std::size_t(v) >= mesh.nodes.size() || !unique.insert(v).second)
                throw std::invalid_argument("Invalid native tetrahedral connectivity");
        for (int omit = 0; omit < 4; ++omit) {
            std::array<int, 3> f{};
            int j = 0;
            for (int k = 0; k < 4; ++k)
                if (k != omit)
                    f[j++] = n[k];
            std::sort(f.begin(), f.end());
            faces.push_back({f, i});
        }
    }
    std::sort(faces.begin(), faces.end(), [](auto& a, auto& b) { return a.n < b.n; });
    std::map<std::array<int, 3>, std::size_t> external;
    auto centroid = [&](std::size_t t) {
        Vec3 c;
        for (int v : mesh.tets[t].nodes)
            c = c + mesh.nodes[v] * .25;
        return c;
    };
    for (std::size_t i = 0; i < faces.size();) {
        std::size_t j = i + 1;
        while (j < faces.size() && faces[j].n == faces[i].n)
            ++j;
        if (j - i == 1)
            external.emplace(faces[i].n, faces[i].owner);
        else if (j - i == 2) {
            auto n = faces[i].n;
            Vec3 a = mesh.nodes[n[0]], normal = cross(mesh.nodes[n[1]] - a, mesh.nodes[n[2]] - a);
            if (!(dot(centroid(faces[i].owner) - a, normal) *
                      dot(centroid(faces[i + 1].owner) - a, normal) <
                  0.))
                throw std::invalid_argument("Overlapping/nonconforming native tetrahedra");
        } else
            throw std::invalid_argument("Nonmanifold native mesh");
        i = j;
    }
    if (external.size() != mesh.boundary_faces.size())
        throw std::invalid_argument("Native boundary does not cover the numerical vacuum");
    double bound = 0.;
    std::map<int, std::size_t> counts;
    for (auto& f : mesh.boundary_faces) {
        auto n = f.nodes;
        std::sort(n.begin(), n.end());
        auto it = external.find(n);
        if (it == external.end())
            throw std::invalid_argument("Duplicate or non-boundary native face");
        Vec3 a = mesh.nodes[n[0]], b = mesh.nodes[n[1]], c = mesh.nodes[n[2]],
             middle = (a + b + c) * (1. / 3.);
        bool assigned = false;
        for (auto& body : bodies_)
            if (std::find(body.tags.begin(), body.tags.end(), f.physical_tag) != body.tags.end()) {
                assigned = true;
                double error = body.triangle_deviation(a, b, c);
                if (!std::isfinite(error) || error > maximum_deviation_m_)
                    throw std::invalid_argument(
                        "Native mesh exceeds declared physical surface deviation budget");
                const Vec3 facet_normal = cross(b - a, c - a);
                // Orient the facet by its adjacent tetrahedron, then compare
                // with the physical normal. Centroid-to-face displacement can
                // have a large tangential part in valid sliver tetrahedra.
                if (!(dot(centroid(it->second) - middle, facet_normal) *
                          dot(facet_normal, body.normal(middle)) >
                      0.))
                    throw std::invalid_argument(
                        "Native conductor boundary has wrong vacuum-side orientation");
                bound = std::max(bound, error);
                ++counts[f.physical_tag];
                break;
            }
        if (!assigned && std::find(reference_tags_.begin(), reference_tags_.end(),
                                   f.physical_tag) == reference_tags_.end())
            throw std::invalid_argument("Native boundary lacks physical/numerical ownership");
        external.erase(it);
    }
    for (auto& body : bodies_)
        for (int tag : body.tags)
            if (!counts[tag])
                throw std::invalid_argument("Declared physical conductor boundary is absent");
    return bound;
}
} // namespace ICARION::fieldsolver
