// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once

#include <atomic>
#include <chrono>
#include <filesystem>
#include <string>
#include <system_error>
#include <utility>

namespace ICARION::tests {

class TemporaryDirectory {
public:
    TemporaryDirectory() {
        static std::atomic<unsigned long long> serial{0};
        const auto root = std::filesystem::temp_directory_path();
        for (;;) {
            const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
            auto candidate = root / ("icarion-test-" + std::to_string(stamp) + "-"
                                     + std::to_string(serial.fetch_add(1)));
            std::error_code error;
            if (std::filesystem::create_directory(candidate, error)) {
                path_ = std::move(candidate);
                return;
            }
            // Another process may have claimed this name. Never remove its directory.
            if (error && error != std::errc::file_exists) {
                throw std::filesystem::filesystem_error("Cannot create test temporary directory",
                                                       candidate, error);
            }
        }
    }

    ~TemporaryDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path_, error);
    }

    TemporaryDirectory(const TemporaryDirectory&) = delete;
    TemporaryDirectory& operator=(const TemporaryDirectory&) = delete;

    const std::filesystem::path& path() const { return path_; }

private:
    std::filesystem::path path_;
};

// One owned namespace per test process; removed after its test-local resources close.
inline std::string temporary_path(const std::string& name = "") {
    static const TemporaryDirectory directory;
    return (directory.path() / name).string();
}

} // namespace ICARION::tests
