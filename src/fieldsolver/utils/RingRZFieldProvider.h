// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "IFieldProvider.h"
#include "core/geometry/RingConductorGeometry.h"
#include "core/utils/hash.h"
#include <H5Cpp.h>
#include <algorithm>
#include <cmath>
#include <json/json.h>
#include <memory>
#include <sstream>
#include <set>
#include <stdexcept>
#include <vector>

// Strict native RZ potential interpolation in conductor-aligned vacuum cells.
// No Cartesian masked-stencil fallback, extrapolation or conductor interpolation.
class RingRZFieldProvider final : public IFieldProvider {
  public:
    explicit RingRZFieldProvider(const std::string& path) try {
        H5::H5File f(path, H5F_ACC_RDONLY);
        auto attr = [&](const char* key, const char* expected) {
            auto a = f.openAttribute(key);
            std::string v;
            a.read(a.getStrType(), v);
            if (v != expected)
                throw std::runtime_error(std::string("Unexpected RZ attribute: ") + key);
        };
        attr("icarion_artifact_type", "rotational_symmetric_field");
        attr("rotational_field_format_version", "1.0.0");
        attr("coordinate_system", "cylindrical_rz");
        attr("axis_order", "r,z");
        attr("indexing_semantics", "field[ir,iz]");
        attr("units_coordinates", "m");
        attr("units_field", "V/m");
        attr("units_potential", "V");
        attr("electric_field_convention", "E=-grad(phi)");
        auto axis = [&](const char* name, std::vector<double>& a) {
            auto d = f.openDataSet(name);
            auto space = d.getSpace();
            hsize_t n;
            if (space.getSimpleExtentNdims() != 1)
                throw std::runtime_error("RZ axis rank");
            space.getSimpleExtentDims(&n);
            if (n < 2 || n > 100000)
                throw std::runtime_error("RZ axis size");
            a.resize(n);
            d.read(a.data(), H5::PredType::NATIVE_DOUBLE);
            for (size_t i = 0; i < a.size(); ++i)
                if (!std::isfinite(a[i]) || (i && !(a[i] > a[i - 1])))
                    throw std::runtime_error("Invalid RZ axis");
        };
        axis("r", r_);
        axis("z", z_);
        if (r_.front() != 0 || r_.size() > 4000000 / z_.size())
            throw std::runtime_error("Unsupported RZ extent/size");
        auto data = [&](const char* name, void* p, const H5::DataType& type) {
            auto d = f.openDataSet(name);
            auto space = d.getSpace();
            hsize_t n[2];
            if (space.getSimpleExtentNdims() != 2)
                throw std::runtime_error("RZ data rank");
            space.getSimpleExtentDims(n);
            if (n[0] != r_.size() || n[1] != z_.size())
                throw std::runtime_error("RZ data shape");
            d.read(p, type);
        };
        phi_.resize(r_.size() * z_.size());
        mask_.resize(phi_.size());
        data("solver_phi", phi_.data(), H5::PredType::NATIVE_DOUBLE);
        data("valid_mask", mask_.data(), H5::PredType::NATIVE_UINT8);
        auto provenance = f.openGroup("fieldsolver_provenance");
        for (auto kv : {std::pair{"format_version", "1.0.0"},
                        {"physical_model", "homogeneous_vacuum_electrostatics"}}) {
            auto a = provenance.openAttribute(kv.first);
            if (a.getSpace().getSimpleExtentType() != H5S_SCALAR ||
                a.getDataType().getClass() != H5T_STRING)
                throw std::runtime_error("Invalid RZ provenance attribute");
            std::string value;
            a.read(a.getStrType(), value);
            if (value != kv.second)
                throw std::runtime_error(std::string("Unsupported RZ provenance: ") + kv.first);
        }
        auto d = provenance.openDataSet("resolved_config");
        auto space = d.getSpace();
        hsize_t n;
        if (space.getSimpleExtentNdims() != 1)
            throw std::runtime_error("RZ provenance rank");
        space.getSimpleExtentDims(&n);
        if (!n || n > 16 * 1024 * 1024)
            throw std::runtime_error("RZ provenance too large");
        const auto type = d.getDataType();
        if (type.getClass() != H5T_INTEGER || type.getSize() != 1 ||
            H5Tget_sign(type.getId()) != H5T_SGN_NONE)
            throw std::runtime_error("RZ provenance must contain unsigned bytes");
        std::string text(n, '\0');
        d.read(text.data(), H5::PredType::NATIVE_UINT8);
        // The provenance writer hashes the exact stored byte snapshot, not
        // parsed/reformatted JSON. Verify before consuming any geometry.
        auto checksum = d.openAttribute("sha256");
        if (checksum.getSpace().getSimpleExtentType() != H5S_SCALAR ||
            checksum.getDataType().getClass() != H5T_STRING)
            throw std::runtime_error("Invalid RZ provenance checksum attribute");
        std::string expected;
        checksum.read(checksum.getStrType(), expected);
        if (expected != ICARION::utils::sha256_bytes(text))
            throw std::runtime_error("RZ provenance SHA256 mismatch");
        Json::CharReaderBuilder reader;
        Json::CharReaderBuilder::strictMode(&reader.settings_);
        Json::Value config;
        std::string errors;
        std::istringstream stream(text);
        if (!Json::parseFromStream(reader, stream, &config, &errors))
            throw std::runtime_error("RZ provenance JSON");
        if (config["fieldsolver"]["backend"] != "rotational_symmetric_fd")
            throw std::runtime_error("Ring RZ provider requires FD provenance");
        const auto& geom = config["fieldsolver"]["geometry"];
        if (!geom.isObject() || geom["source"] != "inline" ||
            geom["type"] != "rotational_symmetric" ||
            !geom["embedded_electrodes"].isArray() || geom["embedded_electrodes"].empty())
            throw std::runtime_error("Unsupported RZ provenance geometry");
        const auto& domain = geom["domain"];
        if (!domain.isObject() || number(domain["r_min_m"]) != r_.front() ||
            number(domain["r_max_m"]) != r_.back() ||
            number(domain["z_min_m"]) != z_.front() ||
            number(domain["z_max_m"]) != z_.back())
            throw std::runtime_error("RZ provenance domain differs from stored axes");
        std::set<std::string> ids;
        std::vector<ICARION::geometry::RingVolume> rings;
        for (const auto& e : geom["embedded_electrodes"]) {
            if (!e.isObject() || e["type"] != "ring" || !e["id"].isString() ||
                e["id"].asString().empty() || !ids.insert(e["id"].asString()).second)
                throw std::runtime_error("Ring RZ geometry requires only finite rings");
            rings.push_back({e["id"].asString(), number(e["r_min_m"]), number(e["r_max_m"]),
                             number(e["z_min_m"]), number(e["z_max_m"])});
        }
        Json::StreamWriterBuilder writer;
        writer["indentation"] = "";
        geometry_ = std::make_shared<ICARION::geometry::RingConductorGeometry>(
            rings, "aligned-rz-rings:" + Json::writeString(writer, geom));
        for (const auto& e : rings) {
            for (double v : {e.ri, e.ro})
                aligned(r_, v);
            for (double v : {e.z0, e.z1})
                aligned(z_, v);
        }
        for (size_t i = 0; i < r_.size(); ++i)
            for (size_t j = 0; j < z_.size(); ++j) {
                auto k = index(i, j);
                if (!std::isfinite(phi_[k]) || mask_[k] > 1)
                    throw std::runtime_error("Invalid RZ potential/mask");
                if (!mask_[k] && geometry_->classify({r_[i], 0, z_[j]}).kind ==
                                     ICARION::geometry::PhysicalPointKind::Vacuum)
                    throw std::runtime_error("Masked RZ vacuum node");
            }
        vacuum_cells_.assign((r_.size() - 1) * (z_.size() - 1), 0);
        for (size_t i = 0; i + 1 < r_.size(); ++i)
            for (size_t j = 0; j + 1 < z_.size(); ++j) {
                bool valid =
                    geometry_->classify({(r_[i] + r_[i + 1]) * .5, 0, (z_[j] + z_[j + 1]) * .5})
                        .kind == ICARION::geometry::PhysicalPointKind::Vacuum;
                for (size_t a = 0; a < 2; ++a)
                    for (size_t b = 0; b < 2; ++b)
                        if (geometry_->classify({r_[i + a], 0, z_[j + b]}).kind ==
                            ICARION::geometry::PhysicalPointKind::ConductorInterior)
                            valid = false;
                vacuum_cells_[i * (z_.size() - 1) + j] = valid ? 1 : 0;
            }
    } catch (const H5::Exception& error) {
        throw std::runtime_error("Cannot load ring_rz artifact: " + error.getDetailMsg());
    }
    std::shared_ptr<const ICARION::geometry::IConductorGeometry>
    conductor_geometry() const override {
        return geometry_;
    }
    Vec3 get_E(const Vec3& p) const override {
        return sample(p).first;
    }
    double get_phi(const Vec3& p) const override {
        return sample(p).second;
    }
    void validate_contact_approach(const Vec3& a, const Vec3& b) const override {
        // Aligned vacuum cells cover the entire domain outside the explicit rings.
        // Prove no earlier physical entry and check the final accepted vacuum state.
        sample(a);
        auto hit = geometry_->first_contact(a, b);
        const double scale = std::max({std::hypot(a.x, a.y, a.z), std::hypot(b.x, b.y, b.z),
                                       std::numeric_limits<double>::min()});
        if (hit &&
            std::hypot(hit->position_m.x - b.x, hit->position_m.y - b.y, hit->position_m.z - b.z) >
                32 * std::numeric_limits<double>::epsilon() * scale)
            throw std::runtime_error("Unsupported RZ contact approach: earlier conductor crossing");
    }

  private:
    static double number(const Json::Value& v) {
        if (!v.isNumeric() || v.isBool() || !std::isfinite(v.asDouble()))
            throw std::runtime_error("Invalid RZ ring number");
        return v.asDouble();
    }
    static void aligned(const std::vector<double>& a, double v) {
        if (!std::binary_search(a.begin(), a.end(), v))
            throw std::runtime_error("Ring faces must coincide exactly with native RZ grid nodes");
    }
    static size_t cell(const std::vector<double>& a, double v) {
        return std::min(size_t(std::upper_bound(a.begin(), a.end(), v) - a.begin() - 1),
                        a.size() - 2);
    }
    size_t index(size_t i, size_t j) const {
        return i * z_.size() + j;
    }
    std::pair<Vec3, double> sample(const Vec3& p) const {
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
            throw std::runtime_error("Nonfinite RZ query");
        const double radius = std::hypot(p.x, p.y);
        if (radius > r_.back() || p.z < z_.front() || p.z > z_.back())
            throw std::runtime_error("Outside solved RZ field");
        if (geometry_->classify(p).kind != ICARION::geometry::PhysicalPointKind::Vacuum)
            throw std::runtime_error("RZ field requested on/inside conductor");
        const size_t i = cell(r_, radius), j = cell(z_, p.z);
        const double dr = r_[i + 1] - r_[i], dz = z_[j + 1] - z_[j];
        if (!vacuum_cells_[i * (z_.size() - 1) + j])
            throw std::runtime_error("RZ stencil crosses conductor or unsupported vacuum cell");
        // Axis-adjacent cell uses even r^2 interpolation to respect regularity.
        const double u = i == 0 ? radius * radius / (r_[1] * r_[1]) : (radius - r_[i]) / dr,
                     v = (p.z - z_[j]) / dz;
        const double du = i == 0 ? 2 * radius / (r_[1] * r_[1]) : 1 / dr;
        const double f00 = phi_[index(i, j)], f10 = phi_[index(i + 1, j)],
                     f01 = phi_[index(i, j + 1)], f11 = phi_[index(i + 1, j + 1)];
        const double f0 = f00 + (f10 - f00) * u, f1 = f01 + (f11 - f01) * u;
        const double er = -((1 - v) * (f10 - f00) + v * (f11 - f01)) * du, ez = -(f1 - f0) / dz;
        const Vec3 E = radius > 0 ? Vec3{er * p.x / radius, er * p.y / radius, ez} : Vec3{0, 0, ez};
        return {E, f0 + (f1 - f0) * v};
    }
    std::vector<double> r_, z_, phi_;
    std::vector<unsigned char> mask_, vacuum_cells_;
    std::shared_ptr<ICARION::geometry::RingConductorGeometry> geometry_;
};
