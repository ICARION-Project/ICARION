// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include <string>
#include <vector>

namespace ICARION::utils {
// Launch an argv vector without a shell and return the child exit status.
int run_process(const std::vector<std::string>& argv);
#ifdef _WIN32
namespace detail {
std::wstring utf8_to_wide(const std::string& value);
std::string wide_to_utf8(const std::wstring& value);
std::wstring windows_quote_argument(const std::wstring& argument);
std::wstring windows_build_command_line(const std::vector<std::wstring>& argv);
std::wstring windows_cmd_quote_argument(const std::wstring& argument);
std::wstring windows_build_cmd_script_command_line(const std::wstring& cmd_exe,
                                                  const std::vector<std::wstring>& argv);
}
#endif
}
