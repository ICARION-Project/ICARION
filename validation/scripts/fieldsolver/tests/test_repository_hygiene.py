# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
from __future__ import annotations

import os
import shlex
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[4]


def read_tree(paths: tuple[Path, ...], suffixes: tuple[str, ...]) -> str:
    chunks: list[str] = []
    for base in paths:
        for path in base.rglob("*"):
            if path.is_file() and path.suffix in suffixes:
                chunks.append(path.read_text(encoding="utf-8", errors="replace"))
    return "\n".join(chunks)


def test_legacy_fieldsolver_configuration_is_absent() -> None:
    deleted = (
        ROOT / "src/fieldsolver/io/SolverConfig.h",
        ROOT / "src/fieldsolver/io/SolverConfig.cpp",
    )
    assert all(not path.exists() for path in deleted)
    source = read_tree(
        (ROOT / "src/fieldsolver",),
        (".h", ".hpp", ".cpp"),
    )
    for symbol in (
        "load_config_json",
        "GeometryEntry",
        "AdaptiveParams",
        "FMMParams",
        "ElectrodeBCMap",
        "fieldsolver/io/SolverConfig.h",
    ):
        assert symbol not in source


def test_optimizer_header_is_absent() -> None:
    optimizer = ROOT / "src/optimizer"
    assert not (optimizer / "SimulationContext.h").exists()
    assert not optimizer.exists() or not any(
        path.suffix in (".h", ".hpp", ".cpp") for path in optimizer.rglob("*")
    )


@pytest.mark.parametrize(
    "header",
    (
        "fieldsolver/config/FieldSolverDefaults.h",
        "fieldsolver/config/FieldSolverPublicConfig.h",
        "fieldsolver/core/FieldSolverTypes.h",
    ),
)
def test_public_fieldsolver_header_is_self_contained(
    header: str,
    tmp_path: Path,
) -> None:
    translation_unit = tmp_path / "header_check.cpp"
    translation_unit.write_text(f'#include "{header}"\nint main() {{ return 0; }}\n')
    if os.name == "nt":
        from native_compile_probe import compile_probe
        compile_probe(translation_unit, ROOT)
    else:
        hdf5_cflags = shlex.split(
            subprocess.check_output(
                ["pkg-config", "--cflags", "hdf5"],
                text=True,
            )
        )
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-fsyntax-only",
                f"-I{ROOT / 'src'}",
                *hdf5_cflags,
                str(translation_unit),
            ],
            check=True,
            capture_output=True,
            text=True,
        )


def test_rejected_recovery_is_not_an_active_feature() -> None:
    recovery_name = "TetGradient" + "Recovery"
    rejected_method = "nodal_" + "volume_weighted"
    assert not (ROOT / f"src/fieldsolver/backends/fem_tet/{recovery_name}.h").exists()
    assert not (ROOT / f"src/fieldsolver/backends/fem_tet/{recovery_name}.cpp").exists()
    active = read_tree(
        (
            ROOT / "src/fieldsolver",
            ROOT / "schema",
            ROOT / "rtd",
            ROOT / "examples",
            ROOT / "validation/scripts/fieldsolver",
        ),
        (".h", ".hpp", ".cpp", ".json", ".md", ".py"),
    )
    assert rejected_method not in active
    assert recovery_name not in (ROOT / "src/CMakeLists.txt").read_text()


def test_release_documentation_and_ssot_exist() -> None:
    assert (ROOT / "docs/releases/RELEASE_NOTES_v1.2.0.md").exists()
    assert (ROOT / "docs/FIELD_ARRAY_FORMAT.md").exists()
    assert (ROOT / "src/fieldsolver/config/FieldSolverDefaults.h").exists()
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "ICARION v1.2.0" in readme
    assert "No full-field solver" not in readme


def test_current_cpp_contract_and_dead_fmm_cleanup():
    for relative in ("README.md", "docs/ARCHITECTURE.md", "rtd/installation.md"):
        text = (ROOT / relative).read_text()
        assert "C++20" in text
        assert "C++17" not in text
    for suffix in ("h", "cpp"):
        assert not (ROOT / f"src/fieldsolver/fmm/gpu_fmm.{suffix}").exists()


def test_active_source_uses_canonical_gpu_macro() -> None:
    source = read_tree((ROOT / "src",), (".h", ".hpp", ".cpp", ".cu", ".cuh"))
    assert "ICARION_ENABLE_CUDA" not in source
    assert "USE_CUDA" not in source
    assert "ICARION_USE_GPU" in (ROOT / "cmake/CUDAConfig.cmake").read_text()
    for relative in (
        "src/core/utils/startupBanner.h",
        "src/core/io/hdf5Writer.cpp",
        "src/core/integrator/OutputManager.cpp",
        "src/utils/cli_parser.cpp",
    ):
        assert "ICARION_USE_GPU" in (ROOT / relative).read_text()


@pytest.mark.parametrize("gpu_enabled", (False, True))
def test_startup_banner_reports_compiled_gpu_support(
    gpu_enabled: bool, tmp_path: Path,
) -> None:
    # Exercise the build-feature guard without requiring CUDA hardware/toolkit.
    unit = tmp_path / "banner.cpp"
    unit.write_text(
        '#include <sstream>\n#include "core/utils/startupBanner.h"\n'
        'int main() { ICARION::utils::print_startup_banner("test", "test", "test", "info"); }\n'
    )
    binary = tmp_path / "banner"
    if os.name == "nt":
        from native_compile_probe import compile_probe
        binary = compile_probe(unit, ROOT, executable=True, gpu=gpu_enabled)
    else:
        subprocess.run(
            [os.environ.get("CXX", "c++"), "-std=c++20", f"-I{ROOT / 'src'}",
             *(["-DICARION_USE_GPU=1"] if gpu_enabled else []),
             str(unit), "-o", str(binary)],
            check=True, capture_output=True, text=True,
        )
    output = subprocess.check_output([str(binary)], text=True)
    assert (" + CUDA" in output) == gpu_enabled
    assert ("CUDA enabled" in output) == gpu_enabled
