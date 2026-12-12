// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include <H5Cpp.h>
#include <algorithm>
#include <memory>
#include <string>
#include <stdexcept>
#include <vector>

namespace ICARION::tests {
// Decode scalar string storage according to its declared HDF5 padding contract.
inline std::string read_hdf5_string(const H5::DataSet& dataset) {
    const auto type = dataset.getStrType();
    if (type.isVariableStr()) {
        char* value = nullptr;
        dataset.read(&value, type);
        const std::unique_ptr<char, decltype(&H5free_memory)> owned(value, &H5free_memory);
        return value ? std::string(value) : std::string{};
    }
    std::vector<char> bytes(type.getSize());
    dataset.read(bytes.data(), type);
    auto end = bytes.end();
    switch (type.getStrpad()) {
    case H5T_STR_NULLTERM:
        end = std::find(bytes.begin(), end, '\0');
        break;
    case H5T_STR_NULLPAD:
        while (end != bytes.begin() && *(end - 1) == '\0') --end;
        break;
    case H5T_STR_SPACEPAD:
        while (end != bytes.begin() && *(end - 1) == ' ') --end;
        break;
    default:
        throw std::runtime_error("Unsupported HDF5 string padding");
    }
    return std::string(bytes.begin(), end);
}
}
