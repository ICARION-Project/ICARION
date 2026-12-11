// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "Process.h"
#include <filesystem>
#include <stdexcept>
#include <algorithm>
#include <cwctype>
#include <cstdlib>
#include <cerrno>
#include <cstring>
#ifdef _WIN32
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace ICARION::utils {
#ifdef _WIN32
namespace detail {

std::wstring utf8_to_wide(const std::string& value) {
    if (value.empty()) {
        return {};
    }
    const int size = MultiByteToWideChar(
        CP_UTF8, MB_ERR_INVALID_CHARS, value.data(), static_cast<int>(value.size()), nullptr, 0);
    if (size <= 0) {
        throw std::runtime_error("Failed to convert child process argument to UTF-16");
    }
    std::wstring out(static_cast<std::size_t>(size), L'\0');
    MultiByteToWideChar(
        CP_UTF8, MB_ERR_INVALID_CHARS, value.data(), static_cast<int>(value.size()), out.data(), size);
    return out;
}

std::string wide_to_utf8(const std::wstring& value) {
    if (value.empty()) {
        return {};
    }
    const int size = WideCharToMultiByte(
        CP_UTF8, 0, value.data(), static_cast<int>(value.size()), nullptr, 0, nullptr, nullptr);
    if (size <= 0) {
        return {};
    }
    std::string out(static_cast<std::size_t>(size), '\0');
    WideCharToMultiByte(
        CP_UTF8, 0, value.data(), static_cast<int>(value.size()), out.data(), size, nullptr, nullptr);
    return out;
}

std::string windows_error_message(DWORD error) {
    wchar_t* buffer = nullptr;
    const DWORD length = FormatMessageW(
        FORMAT_MESSAGE_ALLOCATE_BUFFER | FORMAT_MESSAGE_FROM_SYSTEM | FORMAT_MESSAGE_IGNORE_INSERTS,
        nullptr,
        error,
        0,
        reinterpret_cast<LPWSTR>(&buffer),
        0,
        nullptr);
    std::wstring message;
    if (length > 0 && buffer != nullptr) {
        message.assign(buffer, length);
        LocalFree(buffer);
    }
    while (!message.empty() && (message.back() == L'\r' || message.back() == L'\n' || message.back() == L'.')) {
        message.pop_back();
    }
    return message.empty() ? ("Windows error " + std::to_string(error)) : wide_to_utf8(message);
}

std::wstring windows_quote_argument(const std::wstring& argument) {
    if (argument.empty()) {
        return L"\"\"";
    }
    const bool needs_quotes = argument.find_first_of(L" \t\n\v\"") != std::wstring::npos;
    if (!needs_quotes) {
        return argument;
    }
    std::wstring out = L"\"";
    std::size_t backslashes = 0;
    for (const wchar_t ch : argument) {
        if (ch == L'\\') {
            ++backslashes;
            continue;
        }
        if (ch == L'"') {
            out.append(backslashes * 2 + 1, L'\\');
            out.push_back(ch);
            backslashes = 0;
            continue;
        }
        out.append(backslashes, L'\\');
        backslashes = 0;
        out.push_back(ch);
    }
    out.append(backslashes * 2, L'\\');
    out.push_back(L'"');
    return out;
}

std::wstring windows_build_command_line(const std::vector<std::wstring>& argv) {
    std::wstring command_line;
    for (const auto& arg : argv) {
        if (!command_line.empty()) {
            command_line.push_back(L' ');
        }
        command_line += windows_quote_argument(arg);
    }
    return command_line;
}

std::wstring windows_cmd_quote_argument(const std::wstring& argument) {
    std::wstring out = L"\"";
    for (const wchar_t ch : argument) {
        if (ch == L'"') {
            out += L"^\"";
        } else {
            if (ch == L'&' || ch == L'|' || ch == L'<' || ch == L'>'
                || ch == L'(' || ch == L')' || ch == L'^') {
                out.push_back(L'^');
            }
            out.push_back(ch);
        }
    }
    out.push_back(L'"');
    return out;
}

std::wstring windows_cmd_exe_path() {
    std::wstring buffer(32768, L'\0');
    const DWORD size = GetEnvironmentVariableW(L"ComSpec", buffer.data(), static_cast<DWORD>(buffer.size()));
    if (size > 0 && size < buffer.size()) {
        buffer.resize(size);
        return buffer;
    }
    return L"cmd.exe";
}

std::wstring windows_build_cmd_script_command_line(const std::wstring& cmd_exe,
                                                   const std::vector<std::wstring>& argv) {
    std::wstring payload = L"call";
    for (const auto& arg : argv) {
        payload.push_back(L' ');
        payload += windows_cmd_quote_argument(arg);
    }

    // cmd /s /c strips the outer quote pair and parses the payload itself.
    // CRT argv quoting would turn its internal quotes into literal backslash-
    // quote sequences, breaking batch paths containing spaces.
    return windows_quote_argument(cmd_exe) + L" /d /s /c \"" + payload + L"\"";
}

} // namespace detail
#endif

namespace {
int run_process_impl(const std::vector<std::string>& argv) {
    if (argv.empty()) {
        throw std::runtime_error("Cannot run an empty child process command");
    }
#ifdef _WIN32
    std::vector<std::wstring> wide_argv;
    wide_argv.reserve(argv.size());
    for (const auto& arg : argv) {
        wide_argv.push_back(detail::utf8_to_wide(arg));
    }

    auto extension = std::filesystem::path(wide_argv.front()).extension().wstring();
    std::transform(extension.begin(), extension.end(), extension.begin(), [](wchar_t ch) {
        return static_cast<wchar_t>(std::towlower(ch));
    });
    const bool is_script = extension == L".bat" || extension == L".cmd";
    const auto executable = is_script ? detail::windows_cmd_exe_path() : wide_argv.front();
    // Batch launchers are retained for ordinary filesystem arguments. Exact
    // arbitrary argv preservation is guaranteed for direct executables/Python,
    // not for custom cmd.exe metacharacter payloads.
    auto command_line = is_script
        ? detail::windows_build_cmd_script_command_line(executable, wide_argv)
        : detail::windows_build_command_line(wide_argv);

    STARTUPINFOW startup{};
    startup.cb = sizeof(startup);
    PROCESS_INFORMATION process{};
    const BOOL launched = CreateProcessW(
        is_script ? executable.c_str() : nullptr,
        command_line.data(),
        nullptr,
        nullptr,
        TRUE,
        0,
        nullptr,
        nullptr,
        &startup,
        &process);
    if (!launched) {
        const DWORD error = GetLastError();
        throw std::runtime_error(
            "Failed to launch child process command '" + argv.front()
            + "': " + detail::windows_error_message(error));
    }
    if (WaitForSingleObject(process.hProcess, INFINITE) != WAIT_OBJECT_0) {
        const DWORD error = GetLastError();
        CloseHandle(process.hThread);
        CloseHandle(process.hProcess);
        throw std::runtime_error("Failed waiting for child process: " + detail::windows_error_message(error));
    }
    DWORD exit_code = 0;
    if (!GetExitCodeProcess(process.hProcess, &exit_code)) {
        const DWORD error = GetLastError();
        CloseHandle(process.hThread);
        CloseHandle(process.hProcess);
        throw std::runtime_error(
            "Failed to obtain child process exit code for '" + argv.front()
            + "': " + detail::windows_error_message(error));
    }
    CloseHandle(process.hThread);
    CloseHandle(process.hProcess);
    return static_cast<int>(exit_code);
#else
    int error_pipe[2] = {-1, -1};
    if (pipe(error_pipe) != 0) {
        throw std::runtime_error("Failed to create child process launch-error pipe");
    }
    const int flags = fcntl(error_pipe[1], F_GETFD);
    if (flags < 0 || fcntl(error_pipe[1], F_SETFD, flags | FD_CLOEXEC) < 0) {
        close(error_pipe[0]);
        close(error_pipe[1]);
        throw std::runtime_error("Failed to configure child process launch-error pipe");
    }

    pid_t pid = fork();
    if (pid < 0) {
        close(error_pipe[0]);
        close(error_pipe[1]);
        throw std::runtime_error("Failed to fork child process command");
    }
    if (pid == 0) {
        close(error_pipe[0]);
        std::vector<char*> args;
        args.reserve(argv.size() + 1);
        for (const auto& arg : argv) {
            args.push_back(const_cast<char*>(arg.c_str()));
        }
        args.push_back(nullptr);
        execvp(argv.front().c_str(), args.data());
        const int exec_errno = errno;
        const auto ignored = write(error_pipe[1], &exec_errno, sizeof(exec_errno));
        (void)ignored;
        _exit(126);
    }
    close(error_pipe[1]);
    int exec_errno = 0;
    const ssize_t bytes = read(error_pipe[0], &exec_errno, sizeof(exec_errno));
    close(error_pipe[0]);
    if (bytes > 0) {
        int ignored_status = 0;
        (void)waitpid(pid, &ignored_status, 0);
        throw std::runtime_error(
            "Failed to launch child process command '" + argv.front()
            + "': " + std::strerror(exec_errno));
    }
    int status = 0;
    if (waitpid(pid, &status, 0) < 0) {
        throw std::runtime_error("Failed waiting for child process command");
    }
    if (WIFEXITED(status)) {
        return WEXITSTATUS(status);
    }
    return 128;
#endif
}

}
int run_process(const std::vector<std::string>& argv) {
    return run_process_impl(argv);
}
}
