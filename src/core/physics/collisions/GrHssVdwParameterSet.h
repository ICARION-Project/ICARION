// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <filesystem>
#include <map>
#include <set>
#include <string>

#include <json/json.h>

namespace ICARION::physics {

inline constexpr const char* GR_HSS_VDW_PARAMETER_SET_FORMAT =
    "icarion-vdw-parameter-set";
inline constexpr int GR_HSS_VDW_PARAMETER_SET_VERSION = 1;

enum class GrHssVdwParameterSource {
    Builtin,
    File,
    Inline
};

struct GrHssVdwParameterSetSpec {
    GrHssVdwParameterSource source = GrHssVdwParameterSource::Builtin;
    std::string builtin_id = "mantina-2009";
    std::filesystem::path file;
    Json::Value inline_document;
};

struct GrHssVdwParameterSet {
    std::string name;
    std::string citation;
    GrHssVdwParameterSource source = GrHssVdwParameterSource::Builtin;
    std::string source_label;
    std::map<std::string, double> radii_m;
    std::string canonical_json;
    std::string physical_sha256;
    std::string original_input;
    std::string original_input_sha256;

    double radius_m(const std::string& element) const;
    void require_elements(const std::set<std::string>& elements) const;
};

std::string normalize_element_symbol(const std::string& symbol);
std::string gr_hss_vdw_source_to_string(GrHssVdwParameterSource source);

GrHssVdwParameterSet resolve_gr_hss_vdw_parameter_set(
    const GrHssVdwParameterSetSpec& spec
);

} // namespace ICARION::physics
