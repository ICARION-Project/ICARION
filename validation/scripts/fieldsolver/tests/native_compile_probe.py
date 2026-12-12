# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Compile test controls using the active native build's CMake toolchain."""
import os
import subprocess
from pathlib import Path


def compile_probe(unit, source_root, *, executable=False, gpu=False):
    cache = Path(os.environ["ICARION_TEST_BUILD_DIR"]) / "CMakeCache.txt"
    values = {}
    for line in cache.read_text().splitlines():
        if line and not line.startswith(("#", "//")) and ":" in line and "=" in line:
            key, value = line.split("=", 1)
            values[key.split(":", 1)[0]] = value
    project = unit.parent / "native-probe"
    project.mkdir()
    kind = "add_executable(probe" if executable else "add_library(probe OBJECT"
    includes = [source_root / "src", Path(values["HDF5_CXX_INCLUDE_DIR"])]
    quote = lambda value: '[=[' + Path(value).as_posix() + ']=]'
    (project / "CMakeLists.txt").write_text(
        'cmake_minimum_required(VERSION 3.20)\nproject(NativeProbe LANGUAGES CXX)\n'
        + kind + ' ' + quote(unit) + ')\n'
        + 'target_compile_features(probe PRIVATE cxx_std_20)\n'
        + 'target_include_directories(probe PRIVATE ' + ' '.join(map(quote, includes)) + ')\n'
        + ('target_compile_definitions(probe PRIVATE ICARION_USE_GPU=1)\n' if gpu else '')
    )
    build = project / "build"
    configure = ["cmake", "-S", str(project), "-B", str(build), "-G", values["CMAKE_GENERATOR"]]
    for key in ("CMAKE_GENERATOR_PLATFORM", "CMAKE_GENERATOR_INSTANCE", "CMAKE_GENERATOR_TOOLSET"):
        if values.get(key):
            configure += ['-D' + key + '=' + values[key]]
    # These probes need no package discovery or downloads; headers come from the binding above.
    subprocess.run(configure, check=True, capture_output=True, text=True)
    subprocess.run(["cmake", "--build", str(build), "--config", "Release"],
                   check=True, capture_output=True, text=True)
    return build / "Release" / "probe.exe"
