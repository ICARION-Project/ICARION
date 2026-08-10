// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "GrHssVdwParameterSet.h"

#include "core/utils/hash.h"
#include "utils/vdw_radii.h"

#include <charconv>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace ICARION::physics {
namespace {

std::string read_file_bytes(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        throw std::runtime_error(
            "Cannot open GR-HSS vdW parameter file: " + path.string());
    }
    std::ostringstream bytes;
    bytes << input.rdbuf();
    if (input.bad()) {
        throw std::runtime_error(
            "Failed reading GR-HSS vdW parameter file: " + path.string());
    }
    return bytes.str();
}

Json::Value parse_json(const std::string& bytes, const std::string& label) {
    Json::CharReaderBuilder builder;
    Json::Value document;
    std::string errors;
    std::istringstream input(bytes);
    if (!Json::parseFromStream(builder, input, &document, &errors)) {
        throw std::runtime_error(
            "Invalid GR-HSS vdW parameter JSON in " + label + ": " + errors);
    }
    return document;
}

std::string compact_json(const Json::Value& value) {
    Json::StreamWriterBuilder builder;
    builder["indentation"] = "";
    builder["commentStyle"] = "None";
    return Json::writeString(builder, value);
}

void require_exact_members(
    const Json::Value& object,
    const std::set<std::string>& allowed,
    const std::string& context
) {
    for (const auto& member : object.getMemberNames()) {
        if (!allowed.contains(member)) {
            throw std::runtime_error(
                context + " contains unknown property '" + member + "'");
        }
    }
}

std::map<std::string, double> parse_radii(const Json::Value& radii) {
    if (!radii.isObject() || radii.empty()) {
        throw std::runtime_error(
            "GR-HSS vdW parameter set requires a non-empty 'radii_A' object");
    }

    std::map<std::string, double> result;
    for (const auto& raw_symbol : radii.getMemberNames()) {
        const auto symbol = normalize_element_symbol(raw_symbol);
        const auto& value = radii[raw_symbol];
        if (!value.isNumeric()) {
            throw std::runtime_error(
                "GR-HSS vdW radius for '" + raw_symbol + "' must be numeric");
        }
        const double radius_A = value.asDouble();
        if (!std::isfinite(radius_A) || radius_A <= 0.0) {
            throw std::runtime_error(
                "GR-HSS vdW radius for '" + raw_symbol +
                "' must be finite and positive");
        }
        if (!result.emplace(symbol, radius_A * 1e-10).second) {
            throw std::runtime_error(
                "GR-HSS vdW parameter set contains duplicate normalized element '" +
                symbol + "'");
        }
    }
    return result;
}

GrHssVdwParameterSet parse_parameter_document(
    const Json::Value& document,
    GrHssVdwParameterSource source,
    const std::string& source_label,
    const std::string& original_input
) {
    if (!document.isObject()) {
        throw std::runtime_error("GR-HSS vdW parameter set must be a JSON object");
    }
    require_exact_members(
        document,
        {"format", "version", "name", "citation", "radii_A"},
        "GR-HSS vdW parameter set");

    if (!document.isMember("format") || !document["format"].isString() ||
        document["format"].asString() != GR_HSS_VDW_PARAMETER_SET_FORMAT) {
        throw std::runtime_error(
            std::string("GR-HSS vdW parameter set 'format' must be '") +
            GR_HSS_VDW_PARAMETER_SET_FORMAT + "'");
    }
    if (!document.isMember("version") || !document["version"].isInt() ||
        document["version"].asInt() != GR_HSS_VDW_PARAMETER_SET_VERSION) {
        throw std::runtime_error("GR-HSS vdW parameter set 'version' must be 1");
    }
    if (!document.isMember("name") || !document["name"].isString() ||
        document["name"].asString().empty()) {
        throw std::runtime_error(
            "GR-HSS vdW parameter set requires a non-empty string 'name'");
    }
    if (document.isMember("citation") && !document["citation"].isString()) {
        throw std::runtime_error(
            "GR-HSS vdW parameter set 'citation' must be a string");
    }

    GrHssVdwParameterSet result;
    result.name = document["name"].asString();
    result.citation = document.get("citation", "").asString();
    result.source = source;
    result.source_label = source_label;
    result.radii_m = parse_radii(document["radii_A"]);
    result.original_input = original_input;
    result.original_input_sha256 = ICARION::utils::sha256_bytes(original_input);
    return result;
}

std::string json_escape(const std::string& value) {
    Json::Value wrapped(value);
    const std::string encoded = compact_json(wrapped);
    return encoded.empty() || encoded.back() != '\n'
        ? encoded
        : encoded.substr(0, encoded.size() - 1);
}

std::string canonical_double(double value) {
    std::array<char, 64> buffer{};
    const auto result = std::to_chars(
        buffer.data(), buffer.data() + buffer.size(), value,
        std::chars_format::scientific,
        std::numeric_limits<double>::max_digits10);
    if (result.ec != std::errc{}) {
        throw std::runtime_error("Failed to serialize GR-HSS vdW radius");
    }
    return std::string(buffer.data(), result.ptr);
}

std::string canonicalize(const std::map<std::string, double>& radii_m) {
    std::string result =
        "{\"format\":\"icarion-vdw-parameter-set\",\"radii_m\":{";
    bool first = true;
    for (const auto& [symbol, radius] : radii_m) {
        if (!first) {
            result += ',';
        }
        first = false;
        result += json_escape(symbol);
        result += ':';
        result += canonical_double(radius);
    }
    result += "},\"version\":1}";
    return result;
}

Json::Value builtin_document() {
    Json::Value document(Json::objectValue);
    document["format"] = GR_HSS_VDW_PARAMETER_SET_FORMAT;
    document["version"] = GR_HSS_VDW_PARAMETER_SET_VERSION;
    document["name"] = std::string(GR_HSS_MANTINA2009_PARAMETER_SET_ID);
    document["citation"] =
        "Mantina et al., J. Phys. Chem. A 2009, 113, 5806-5812; "
        "DOI: 10.1021/jp8111556; Table 12";
    Json::Value radii(Json::objectValue);
    for (const auto& [symbol, radius_A] : MANTINA2009_VDW_RADII_ANGSTROM) {
        radii[std::string(symbol)] = radius_A;
    }
    document["radii_A"] = std::move(radii);
    return document;
}

} // namespace

std::string normalize_element_symbol(const std::string& symbol) {
    if (symbol.empty() || symbol.size() > 2) {
        throw std::runtime_error("Invalid chemical element symbol '" + symbol + "'");
    }
    std::string normalized = symbol;
    if (normalized[0] < 'A' || normalized[0] > 'Z') {
        throw std::runtime_error(
            "Chemical element symbol must use canonical capitalization: '" +
            symbol + "'");
    }
    if (normalized.size() == 2 &&
        (normalized[1] < 'a' || normalized[1] > 'z')) {
        throw std::runtime_error(
            "Chemical element symbol must use canonical capitalization: '" +
            symbol + "'");
    }
    return normalized;
}

std::string gr_hss_vdw_source_to_string(GrHssVdwParameterSource source) {
    switch (source) {
        case GrHssVdwParameterSource::Builtin: return "builtin";
        case GrHssVdwParameterSource::File: return "file";
        case GrHssVdwParameterSource::Inline: return "inline";
    }
    throw std::runtime_error("Unknown GR-HSS vdW parameter source");
}

double GrHssVdwParameterSet::radius_m(const std::string& element) const {
    const auto symbol = normalize_element_symbol(element);
    const auto found = radii_m.find(symbol);
    if (found == radii_m.end()) {
        throw std::runtime_error(
            "GR-HSS vdW parameter set '" + name +
            "' has no radius for element '" + symbol + "' (no fallback)");
    }
    return found->second;
}

void GrHssVdwParameterSet::require_elements(
    const std::set<std::string>& elements
) const {
    std::vector<std::string> missing;
    for (const auto& element : elements) {
        const auto symbol = normalize_element_symbol(element);
        if (!radii_m.contains(symbol)) {
            missing.push_back(symbol);
        }
    }
    if (!missing.empty()) {
        std::string message = "GR-HSS vdW parameter set '" + name +
            "' is incomplete for the active calculation; missing:";
        for (const auto& symbol : missing) {
            message += " " + symbol;
        }
        message += " (no built-in or LJ fallback)";
        throw std::runtime_error(message);
    }
}

GrHssVdwParameterSet resolve_gr_hss_vdw_parameter_set(
    const GrHssVdwParameterSetSpec& spec
) {
    GrHssVdwParameterSet result;
    if (spec.source == GrHssVdwParameterSource::Builtin) {
        if (spec.builtin_id != GR_HSS_MANTINA2009_PARAMETER_SET_ID) {
            throw std::runtime_error(
                "Unknown built-in GR-HSS vdW parameter set '" +
                spec.builtin_id + "'");
        }
        const Json::Value document = builtin_document();
        const std::string snapshot = compact_json(document);
        result = parse_parameter_document(
            document, spec.source, spec.builtin_id, snapshot);
    } else if (spec.source == GrHssVdwParameterSource::File) {
        if (spec.file.empty()) {
            throw std::runtime_error("GR-HSS vdW parameter file path is empty");
        }
        const std::string bytes = read_file_bytes(spec.file);
        result = parse_parameter_document(
            parse_json(bytes, spec.file.string()), spec.source,
            spec.file.filename().string(), bytes);
    } else {
        if (spec.inline_document.isNull()) {
            throw std::runtime_error("Inline GR-HSS vdW parameter set is empty");
        }
        const std::string snapshot = compact_json(spec.inline_document);
        result = parse_parameter_document(
            spec.inline_document, spec.source, "inline", snapshot);
    }

    result.canonical_json = canonicalize(result.radii_m);
    result.physical_sha256 =
        ICARION::utils::sha256_bytes(result.canonical_json);
    return result;
}

} // namespace ICARION::physics
