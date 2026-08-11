// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "GrHssPrecompute.h"

#include "core/utils/mathUtils.h"
#include "core/utils/hash.h"

#include <array>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

#include <json/json.h>

namespace ICARION::physics {
namespace {

std::string canonical_double(double value) {
    if (!std::isfinite(value)) {
        throw std::runtime_error("GR-HSS precompute contains a non-finite value");
    }
    std::array<char, 64> buffer{};
    const auto result = std::to_chars(
        buffer.data(), buffer.data() + buffer.size(), value,
        std::chars_format::scientific, std::numeric_limits<double>::max_digits10);
    if (result.ec != std::errc{}) {
        throw std::runtime_error("Failed to serialize GR-HSS precompute value");
    }
    return std::string(buffer.data(), result.ptr);
}

std::string json_string(const std::string& value) {
    Json::StreamWriterBuilder writer;
    writer["indentation"] = "";
    std::string encoded = Json::writeString(writer, Json::Value(value));
    if (!encoded.empty() && encoded.back() == '\n') encoded.pop_back();
    return encoded;
}

void require_hash(const std::string& value, const std::string& field) {
    if (value.size() != 64 || value.find_first_not_of("0123456789abcdef") != std::string::npos) {
        throw std::runtime_error("GR-HSS precompute '" + field + "' must be a lowercase SHA-256");
    }
}

void require_members(
    const Json::Value& value,
    const std::set<std::string>& members,
    const std::string& context
) {
    if (!value.isObject()) throw std::runtime_error(context + " must be an object");
    for (const auto& name : value.getMemberNames()) {
        if (!members.contains(name)) {
            throw std::runtime_error(context + " contains unknown property '" + name + "'");
        }
    }
    for (const auto& name : members) {
        if (!value.isMember(name)) {
            throw std::runtime_error(context + " is missing property '" + name + "'");
        }
    }
}

std::string read_bytes(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot open GR-HSS precompute: " + path.string());
    std::ostringstream bytes;
    bytes << input.rdbuf();
    if (input.bad()) throw std::runtime_error("Failed reading GR-HSS precompute: " + path.string());
    return bytes.str();
}

Json::Value parse_json(const std::string& bytes, const std::filesystem::path& path) {
    Json::CharReaderBuilder reader;
    Json::Value root;
    std::string errors;
    std::istringstream input(bytes);
    if (!Json::parseFromStream(reader, input, &root, &errors)) {
        throw std::runtime_error("Invalid GR-HSS precompute JSON in " + path.string() + ": " + errors);
    }
    return root;
}

void append_double_array(std::string& out, const std::vector<double>& values) {
    out += '[';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out += ',';
        out += canonical_double(values[i]);
    }
    out += ']';
}

std::string canonical_directions(const std::vector<Vec3>& values) {
    std::string out = "[";
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out += ',';
        out += '[' + canonical_double(values[i].x) + ',' + canonical_double(values[i].y) + ',' + canonical_double(values[i].z) + ']';
    }
    return out + ']';
}

std::string canonical_quaternions(const std::vector<std::array<double, 4>>& values) {
    std::string out = "[";
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out += ',';
        out += '[' + canonical_double(values[i][0]) + ',' + canonical_double(values[i][1]) + ',' +
            canonical_double(values[i][2]) + ',' + canonical_double(values[i][3]) + ']';
    }
    return out + ']';
}

std::string canonical_doubles(const std::vector<double>& values) {
    std::string out;
    append_double_array(out, values);
    return out;
}

Json::Value double_array(const std::vector<double>& values) {
    Json::Value result(Json::arrayValue);
    for (double value : values) result.append(value);
    return result;
}

std::string string_field(const Json::Value& value, const char* key) {
    if (!value[key].isString()) throw std::runtime_error(std::string("GR-HSS precompute '") + key + "' must be a string");
    return value[key].asString();
}

double number_field(const Json::Value& value, const char* key) {
    if (!value[key].isNumeric()) throw std::runtime_error(std::string("GR-HSS precompute '") + key + "' must be numeric");
    return value[key].asDouble();
}

} // namespace

bool GrHssPrecompute::valid() const {
    const std::size_t count = incident_directions_ion_frame.size();
    if (!complete || count == 0 || neutral_orientations_quat.size() != count ||
        effective_areas_m2.size() != count || mu_stride == 0 ||
        mu_samples_flat.size() != count * mu_stride || ion_mass_u <= 0.0 ||
        neutral_mass_u <= 0.0 || contact_rule != GR_HSS_CONTACT_RULE ||
        orientation_sampler != GR_HSS_ORIENTATION_SAMPLER) return false;
    for (std::size_t i = 0; i < count; ++i) {
        const Vec3& d = incident_directions_ion_frame[i];
        if (!std::isfinite(d.x) || !std::isfinite(d.y) || !std::isfinite(d.z) ||
            std::abs(dot(d, d) - 1.0) > 1e-12 || !(effective_areas_m2[i] > 0.0) ||
            !std::isfinite(effective_areas_m2[i])) return false;
        double q2 = 0.0;
        for (double q : neutral_orientations_quat[i]) {
            if (!std::isfinite(q)) return false;
            q2 += q * q;
        }
        if (std::abs(q2 - 1.0) > 1e-12) return false;
    }
    for (double mu : mu_samples_flat) {
        if (!std::isfinite(mu) || mu < -1.0 || mu > 1.0) return false;
    }
    return !ion_species.empty() && !neutral_species.empty() &&
        !ion_geometry_canonical_json.empty() && !neutral_geometry_canonical_json.empty() &&
        !vdw_parameter_set_canonical_json.empty() &&
        !ion_geometry_original_input.empty() &&
        !neutral_geometry_original_input.empty() &&
        !vdw_parameter_set_original_input.empty();
}

std::string gr_hss_precompute_canonical_content(const GrHssPrecompute& data) {
    std::string out = "{\"complete\":" + std::string(data.complete ? "true" : "false") +
        ",\"completed_orientation_count\":" + std::to_string(data.incident_directions_ion_frame.size()) +
        ",\"completed_scattering_sample_count\":" + std::to_string(data.mu_samples_flat.size()) +
        ",\"centering\":" + json_string(GR_HSS_CENTERING) +
        ",\"contact_rule\":" + json_string(data.contact_rule) +
        ",\"effective_areas_m2\":";
    append_double_array(out, data.effective_areas_m2);
    out += ",\"effective_areas_sha256\":" + json_string(data.effective_areas_sha256) +
        ",\"generator_options\":" + json_string(data.generator_options) +
        ",\"git_commit\":" + json_string(data.git_commit) +
        ",\"icarion_version\":" + json_string(data.icarion_version) +
        ",\"incident_directions_ion_frame\":" + canonical_directions(data.incident_directions_ion_frame) +
        ",\"incident_directions_sha256\":" + json_string(data.incident_directions_sha256) +
        ",\"ion_geometry_canonical_json\":" + json_string(data.ion_geometry_canonical_json) +
        ",\"ion_geometry_sha256\":" + json_string(data.ion_geometry_sha256) +
        ",\"ion_geometry_original_input\":" + json_string(data.ion_geometry_original_input) +
        ",\"ion_geometry_original_input_sha256\":" + json_string(data.ion_geometry_original_input_sha256) +
        ",\"ion_mass_u\":" + canonical_double(data.ion_mass_u) +
        ",\"ion_species\":" + json_string(data.ion_species) +
        ",\"length_units\":" + json_string(GR_HSS_LENGTH_UNITS) +
        ",\"mu_samples_flat\":";
    append_double_array(out, data.mu_samples_flat);
    out += ",\"mu_samples_sha256\":" + json_string(data.mu_samples_sha256) +
        ",\"mu_stride\":" + std::to_string(data.mu_stride) +
        ",\"neutral_geometry_canonical_json\":" + json_string(data.neutral_geometry_canonical_json) +
        ",\"neutral_geometry_sha256\":" + json_string(data.neutral_geometry_sha256) +
        ",\"neutral_geometry_original_input\":" + json_string(data.neutral_geometry_original_input) +
        ",\"neutral_geometry_original_input_sha256\":" + json_string(data.neutral_geometry_original_input_sha256) +
        ",\"neutral_mass_u\":" + canonical_double(data.neutral_mass_u) +
        ",\"neutral_orientations_quat\":" + canonical_quaternions(data.neutral_orientations_quat) +
        ",\"neutral_orientations_sha256\":" + json_string(data.neutral_orientations_sha256) +
        ",\"neutral_species\":" + json_string(data.neutral_species) +
        ",\"orientation_sampler\":" + json_string(data.orientation_sampler) +
        ",\"area_units\":" + json_string(GR_HSS_AREA_UNITS) +
        ",\"rng_algorithm\":" + json_string(data.rng_algorithm) +
        ",\"rng_seed\":" + std::to_string(data.rng_seed) +
        ",\"vdw_parameter_set_canonical_json\":" + json_string(data.vdw_parameter_set_canonical_json) +
        ",\"vdw_parameter_set_original_input\":" + json_string(data.vdw_parameter_set_original_input) +
        ",\"vdw_parameter_set_original_input_sha256\":" + json_string(data.vdw_parameter_set_original_input_sha256) +
        ",\"vdw_parameter_set_sha256\":" + json_string(data.vdw_parameter_set_sha256) + '}';
    return out;
}

void write_gr_hss_precompute_file(const std::filesystem::path& path, GrHssPrecompute data) {
    if (!data.valid()) throw std::runtime_error("Cannot write invalid or incomplete GR-HSS precompute");
    require_hash(data.ion_geometry_sha256, "ion_geometry_sha256");
    require_hash(data.neutral_geometry_sha256, "neutral_geometry_sha256");
    require_hash(data.vdw_parameter_set_sha256, "vdw_parameter_set_sha256");
    if (ICARION::utils::sha256_bytes(data.ion_geometry_canonical_json) != data.ion_geometry_sha256 ||
        ICARION::utils::sha256_bytes(data.neutral_geometry_canonical_json) != data.neutral_geometry_sha256 ||
        ICARION::utils::sha256_bytes(data.vdw_parameter_set_canonical_json) != data.vdw_parameter_set_sha256)
        throw std::runtime_error("GR-HSS precompute canonical snapshot hash mismatch");
    data.ion_geometry_original_input_sha256 = ICARION::utils::sha256_bytes(data.ion_geometry_original_input);
    data.neutral_geometry_original_input_sha256 = ICARION::utils::sha256_bytes(data.neutral_geometry_original_input);
    data.vdw_parameter_set_original_input_sha256 = ICARION::utils::sha256_bytes(data.vdw_parameter_set_original_input);
    data.incident_directions_sha256 = ICARION::utils::sha256_bytes(canonical_directions(data.incident_directions_ion_frame));
    data.neutral_orientations_sha256 = ICARION::utils::sha256_bytes(canonical_quaternions(data.neutral_orientations_quat));
    data.effective_areas_sha256 = ICARION::utils::sha256_bytes(canonical_doubles(data.effective_areas_m2));
    data.mu_samples_sha256 = ICARION::utils::sha256_bytes(canonical_doubles(data.mu_samples_flat));
    data.scientific_content_sha256 = ICARION::utils::sha256_bytes(
        gr_hss_precompute_canonical_content(data));

    Json::Value payload;
    payload["icarion_version"] = data.icarion_version;
    payload["git_commit"] = data.git_commit;
    payload["generator_options"] = data.generator_options;
    payload["rng_algorithm"] = data.rng_algorithm;
    payload["rng_seed"] = Json::UInt64(data.rng_seed);
    payload["complete"] = data.complete;
    payload["completed_orientation_count"] = Json::UInt64(data.incident_directions_ion_frame.size());
    payload["completed_scattering_sample_count"] = Json::UInt64(data.mu_samples_flat.size());
    payload["centering"] = GR_HSS_CENTERING;
    payload["length_units"] = GR_HSS_LENGTH_UNITS;
    payload["area_units"] = GR_HSS_AREA_UNITS;
    payload["ion_species"] = data.ion_species;
    payload["ion_mass_u"] = data.ion_mass_u;
    payload["ion_geometry_canonical_json"] = data.ion_geometry_canonical_json;
    payload["ion_geometry_sha256"] = data.ion_geometry_sha256;
    payload["ion_geometry_original_input"] = data.ion_geometry_original_input;
    payload["ion_geometry_original_input_sha256"] = data.ion_geometry_original_input_sha256;
    payload["neutral_species"] = data.neutral_species;
    payload["neutral_mass_u"] = data.neutral_mass_u;
    payload["neutral_geometry_canonical_json"] = data.neutral_geometry_canonical_json;
    payload["neutral_geometry_sha256"] = data.neutral_geometry_sha256;
    payload["neutral_geometry_original_input"] = data.neutral_geometry_original_input;
    payload["neutral_geometry_original_input_sha256"] = data.neutral_geometry_original_input_sha256;
    payload["vdw_parameter_set_canonical_json"] = data.vdw_parameter_set_canonical_json;
    payload["vdw_parameter_set_sha256"] = data.vdw_parameter_set_sha256;
    payload["vdw_parameter_set_original_input"] = data.vdw_parameter_set_original_input;
    payload["vdw_parameter_set_original_input_sha256"] = data.vdw_parameter_set_original_input_sha256;
    payload["contact_rule"] = data.contact_rule;
    payload["orientation_sampler"] = data.orientation_sampler;
    payload["mu_stride"] = Json::UInt64(data.mu_stride);
    payload["effective_areas_m2"] = double_array(data.effective_areas_m2);
    payload["mu_samples_flat"] = double_array(data.mu_samples_flat);
    payload["incident_directions_sha256"] = data.incident_directions_sha256;
    payload["neutral_orientations_sha256"] = data.neutral_orientations_sha256;
    payload["effective_areas_sha256"] = data.effective_areas_sha256;
    payload["mu_samples_sha256"] = data.mu_samples_sha256;
    Json::Value directions(Json::arrayValue);
    for (const Vec3& d : data.incident_directions_ion_frame) {
        Json::Value row(Json::arrayValue); row.append(d.x); row.append(d.y); row.append(d.z); directions.append(row);
    }
    payload["incident_directions_ion_frame"] = directions;
    Json::Value rotations(Json::arrayValue);
    for (const auto& q : data.neutral_orientations_quat) {
        Json::Value row(Json::arrayValue); for (double value : q) row.append(value); rotations.append(row);
    }
    payload["neutral_orientations_quat"] = rotations;

    Json::Value root;
    root["format"] = GR_HSS_PRECOMPUTE_FORMAT;
    root["version"] = GR_HSS_PRECOMPUTE_VERSION;
    root["scientific_content_sha256"] = data.scientific_content_sha256;
    root["payload"] = payload;
    Json::StreamWriterBuilder writer;
    writer["indentation"] = "  ";
    const std::string bytes = Json::writeString(writer, root);
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot create GR-HSS precompute: " + path.string());
    output.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    if (!output) throw std::runtime_error("Failed writing GR-HSS precompute: " + path.string());
}

GrHssPrecompute load_gr_hss_precompute_file(
    const std::filesystem::path& path,
    const GrHssPrecomputeCompatibility& expected
) {
    const Json::Value root = parse_json(read_bytes(path), path);
    require_members(root, {"format", "version", "scientific_content_sha256", "payload"}, "GR-HSS precompute root");
    if (!root["format"].isString() || root["format"].asString() != GR_HSS_PRECOMPUTE_FORMAT)
        throw std::runtime_error("GR-HSS precompute format is not supported");
    if (!root["version"].isInt() || root["version"].asInt() != GR_HSS_PRECOMPUTE_VERSION)
        throw std::runtime_error("GR-HSS precompute version is not supported");
    const Json::Value& p = root["payload"];
    require_members(p, {"icarion_version", "git_commit", "generator_options", "rng_algorithm", "rng_seed", "complete",
        "completed_orientation_count", "completed_scattering_sample_count", "centering", "length_units", "area_units",
        "ion_species", "ion_mass_u", "ion_geometry_canonical_json", "ion_geometry_sha256", "ion_geometry_original_input", "ion_geometry_original_input_sha256",
        "neutral_species", "neutral_mass_u", "neutral_geometry_canonical_json", "neutral_geometry_sha256", "neutral_geometry_original_input", "neutral_geometry_original_input_sha256",
        "vdw_parameter_set_canonical_json", "vdw_parameter_set_sha256", "vdw_parameter_set_original_input", "vdw_parameter_set_original_input_sha256",
        "contact_rule", "orientation_sampler", "incident_directions_ion_frame", "neutral_orientations_quat", "effective_areas_m2", "mu_samples_flat", "mu_stride",
        "incident_directions_sha256", "neutral_orientations_sha256", "effective_areas_sha256", "mu_samples_sha256"},
        "GR-HSS precompute payload");

    GrHssPrecompute data;
    data.icarion_version = string_field(p, "icarion_version"); data.git_commit = string_field(p, "git_commit");
    data.generator_options = string_field(p, "generator_options"); data.rng_algorithm = string_field(p, "rng_algorithm");
    if (!p["rng_seed"].isUInt64() || !p["complete"].isBool() || !p["mu_stride"].isUInt64())
        throw std::runtime_error("GR-HSS precompute has invalid seed, completion, or sample dimensions");
    data.rng_seed = p["rng_seed"].asUInt64(); data.complete = p["complete"].asBool(); data.mu_stride = p["mu_stride"].asUInt64();
    if (!p["completed_orientation_count"].isUInt64() || !p["completed_scattering_sample_count"].isUInt64() ||
        string_field(p, "centering") != GR_HSS_CENTERING || string_field(p, "length_units") != GR_HSS_LENGTH_UNITS ||
        string_field(p, "area_units") != GR_HSS_AREA_UNITS)
        throw std::runtime_error("GR-HSS precompute has invalid completion counts, centering, or units");
    data.ion_species = string_field(p, "ion_species"); data.ion_mass_u = number_field(p, "ion_mass_u");
    data.ion_geometry_canonical_json = string_field(p, "ion_geometry_canonical_json"); data.ion_geometry_sha256 = string_field(p, "ion_geometry_sha256");
    data.ion_geometry_original_input = string_field(p, "ion_geometry_original_input"); data.ion_geometry_original_input_sha256 = string_field(p, "ion_geometry_original_input_sha256");
    data.neutral_species = string_field(p, "neutral_species"); data.neutral_mass_u = number_field(p, "neutral_mass_u");
    data.neutral_geometry_canonical_json = string_field(p, "neutral_geometry_canonical_json"); data.neutral_geometry_sha256 = string_field(p, "neutral_geometry_sha256");
    data.neutral_geometry_original_input = string_field(p, "neutral_geometry_original_input"); data.neutral_geometry_original_input_sha256 = string_field(p, "neutral_geometry_original_input_sha256");
    data.vdw_parameter_set_canonical_json = string_field(p, "vdw_parameter_set_canonical_json"); data.vdw_parameter_set_sha256 = string_field(p, "vdw_parameter_set_sha256");
    data.vdw_parameter_set_original_input = string_field(p, "vdw_parameter_set_original_input"); data.vdw_parameter_set_original_input_sha256 = string_field(p, "vdw_parameter_set_original_input_sha256");
    data.incident_directions_sha256 = string_field(p, "incident_directions_sha256"); data.neutral_orientations_sha256 = string_field(p, "neutral_orientations_sha256");
    data.effective_areas_sha256 = string_field(p, "effective_areas_sha256"); data.mu_samples_sha256 = string_field(p, "mu_samples_sha256");
    data.contact_rule = string_field(p, "contact_rule"); data.orientation_sampler = string_field(p, "orientation_sampler");
    if (!p["incident_directions_ion_frame"].isArray() ||
        !p["neutral_orientations_quat"].isArray() ||
        !p["effective_areas_m2"].isArray() || !p["mu_samples_flat"].isArray())
        throw std::runtime_error("GR-HSS precompute scientific datasets must be arrays");
    for (const auto& row : p["incident_directions_ion_frame"]) {
        if (!row.isArray() || row.size() != 3 || !row[0].isNumeric() ||
            !row[1].isNumeric() || !row[2].isNumeric())
            throw std::runtime_error("GR-HSS incident direction must have three numeric entries");
        data.incident_directions_ion_frame.push_back({row[0].asDouble(), row[1].asDouble(), row[2].asDouble()});
    }
    for (const auto& row : p["neutral_orientations_quat"]) {
        if (!row.isArray() || row.size() != 4 || !row[0].isNumeric() ||
            !row[1].isNumeric() || !row[2].isNumeric() || !row[3].isNumeric())
            throw std::runtime_error("GR-HSS neutral quaternion must have four numeric entries");
        data.neutral_orientations_quat.push_back({row[0].asDouble(), row[1].asDouble(), row[2].asDouble(), row[3].asDouble()});
    }
    for (const auto& value : p["effective_areas_m2"]) {
        if (!value.isNumeric()) throw std::runtime_error("GR-HSS effective areas must be numeric");
        data.effective_areas_m2.push_back(value.asDouble());
    }
    for (const auto& value : p["mu_samples_flat"]) {
        if (!value.isNumeric()) throw std::runtime_error("GR-HSS scattering samples must be numeric");
        data.mu_samples_flat.push_back(value.asDouble());
    }
    if (p["completed_orientation_count"].asUInt64() != data.incident_directions_ion_frame.size() ||
        p["completed_scattering_sample_count"].asUInt64() != data.mu_samples_flat.size())
        throw std::runtime_error("GR-HSS precompute completion counts do not match datasets");
    if (!data.valid()) throw std::runtime_error("GR-HSS precompute payload is invalid or incomplete");
    require_hash(data.ion_geometry_sha256, "ion_geometry_sha256"); require_hash(data.neutral_geometry_sha256, "neutral_geometry_sha256");
    require_hash(data.vdw_parameter_set_sha256, "vdw_parameter_set_sha256");
    if (ICARION::utils::sha256_bytes(data.ion_geometry_canonical_json) != data.ion_geometry_sha256 ||
        ICARION::utils::sha256_bytes(data.neutral_geometry_canonical_json) != data.neutral_geometry_sha256 ||
        ICARION::utils::sha256_bytes(data.vdw_parameter_set_canonical_json) != data.vdw_parameter_set_sha256)
        throw std::runtime_error("GR-HSS precompute canonical snapshot hash mismatch");
    require_hash(data.ion_geometry_original_input_sha256, "ion_geometry_original_input_sha256");
    require_hash(data.neutral_geometry_original_input_sha256, "neutral_geometry_original_input_sha256");
    require_hash(data.vdw_parameter_set_original_input_sha256, "vdw_parameter_set_original_input_sha256");
    require_hash(data.incident_directions_sha256, "incident_directions_sha256");
    require_hash(data.neutral_orientations_sha256, "neutral_orientations_sha256");
    require_hash(data.effective_areas_sha256, "effective_areas_sha256");
    require_hash(data.mu_samples_sha256, "mu_samples_sha256");
    if (ICARION::utils::sha256_bytes(data.ion_geometry_original_input) != data.ion_geometry_original_input_sha256 ||
        ICARION::utils::sha256_bytes(data.neutral_geometry_original_input) != data.neutral_geometry_original_input_sha256 ||
        ICARION::utils::sha256_bytes(data.vdw_parameter_set_original_input) != data.vdw_parameter_set_original_input_sha256 ||
        ICARION::utils::sha256_bytes(canonical_directions(data.incident_directions_ion_frame)) != data.incident_directions_sha256 ||
        ICARION::utils::sha256_bytes(canonical_quaternions(data.neutral_orientations_quat)) != data.neutral_orientations_sha256 ||
        ICARION::utils::sha256_bytes(canonical_doubles(data.effective_areas_m2)) != data.effective_areas_sha256 ||
        ICARION::utils::sha256_bytes(canonical_doubles(data.mu_samples_flat)) != data.mu_samples_sha256)
        throw std::runtime_error("GR-HSS precompute input or dataset checksum mismatch");
    data.scientific_content_sha256 = string_field(root, "scientific_content_sha256");
    require_hash(data.scientific_content_sha256, "scientific_content_sha256");
    if (ICARION::utils::sha256_bytes(gr_hss_precompute_canonical_content(data)) != data.scientific_content_sha256)
        throw std::runtime_error("GR-HSS precompute scientific content hash mismatch");

    const auto mismatch = [&](const std::string& actual, const std::string& wanted, const char* field) {
        if (actual != wanted) throw std::runtime_error(std::string("GR-HSS precompute compatibility mismatch: ") + field);
    };
    mismatch(data.ion_species, expected.ion_species, "ion species"); mismatch(data.ion_geometry_sha256, expected.ion_geometry_sha256, "ion geometry");
    mismatch(data.neutral_species, expected.neutral_species, "neutral species"); mismatch(data.neutral_geometry_sha256, expected.neutral_geometry_sha256, "neutral geometry");
    mismatch(data.vdw_parameter_set_sha256, expected.vdw_parameter_set_sha256, "vdW parameter set"); mismatch(data.contact_rule, expected.contact_rule, "contact rule");
    return data;
}

} // namespace ICARION::physics
