// SPDX-License-Identifier: GPL-3.0-only
// Validation-only CLI: existing providers own all physical interpretation.
#include "core/utils/hash.h"
#include "fieldsolver/utils/GridFieldProvider.h"
#include "fieldsolver/utils/RingRZFieldProvider.h"
#ifndef ICARION_BUILD_CORE_ONLY
#include "fieldsolver/utils/NativeTetFieldProvider.h"
#endif
#include <iostream>
#include <json/json.h>

int main(int argc, char** argv) {
    H5::Exception::dontPrint();
    if (argc != 3) {
        std::cerr << "usage: field_artifact_validate METHOD ARTIFACT\n";
        return 2;
    }
    try {
        const std::string method = argv[1], path = argv[2];
        const auto before = ICARION::utils::sha256_file(path);
        std::string geometry;
        if (method == "ring_rz") {
            RingRZFieldProvider provider(path);
            const auto physical = provider.conductor_geometry();
            geometry = physical->identity();
            // Validate exported mask ownership using the existing physical
            // classifier, never a second geometry/interpolation implementation.
            H5::H5File file(path, H5F_ACC_RDONLY);
            auto rdata = file.openDataSet("r"), zdata = file.openDataSet("z");
            hsize_t nr, nz;
            rdata.getSpace().getSimpleExtentDims(&nr);
            zdata.getSpace().getSimpleExtentDims(&nz);
            std::vector<double> r(nr), z(nz);
            std::vector<unsigned char> mask(nr * nz);
            rdata.read(r.data(), H5::PredType::NATIVE_DOUBLE);
            zdata.read(z.data(), H5::PredType::NATIVE_DOUBLE);
            file.openDataSet("valid_mask").read(mask.data(), H5::PredType::NATIVE_UINT8);
            for (std::size_t i = 0; i < nr; ++i)
                for (std::size_t j = 0; j < nz; ++j) {
                    const bool vacuum = physical->classify({r[i], 0, z[j]}).kind ==
                        ICARION::geometry::PhysicalPointKind::Vacuum;
                    if (bool(mask[i * nz + j]) != vacuum)
                        throw std::runtime_error("RZ export mask contradicts physical geometry");
                }
        } else if (method == "native_fem") {
#ifdef ICARION_BUILD_CORE_ONLY
            throw std::runtime_error("native_fem unavailable in core-only validation");
#else
            ICARION::fieldsolver::NativeTetFieldProvider provider(path);
            geometry = provider.conductor_geometry()->identity();
#endif
        } else if (method == "stored_field" || method == "trilinear_phi_gradient") {
            auto field = load_field_array(path);
            GridFieldProvider provider(&field,
                ICARION::config::FieldsConfig::FieldArrayTerm::OutsideGridPolicy::Error,
                method == "stored_field" ? FieldEvaluationMethod::StoredField
                                         : FieldEvaluationMethod::TrilinearPhiGradient);
        } else {
            throw std::runtime_error("Unsupported field evaluation method");
        }
        if (ICARION::utils::sha256_file(path) != before)
            throw std::runtime_error("Artifact changed during validation");
        Json::Value result;
        result["status"] = "PASS";
        result["method"] = method;
        result["sha256"] = before;
        result["geometry_identity"] = geometry;
        Json::StreamWriterBuilder writer;
        writer["indentation"] = "";
        std::cout << Json::writeString(writer, result) << '\n';
        return 0;
    } catch (const H5::Exception& error) {
        std::cerr << error.getDetailMsg() << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
    }
    return 1;
}
