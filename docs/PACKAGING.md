# Building, installing and packaging ICARION

A Full build provides ion trajectories, standalone FieldSolver and integrated
FieldSolver preprocessing. Core-only provides trajectory and collision tools and
can consume supported Cartesian FieldArray files prepared elsewhere. It omits
FieldSolver/native FEM implementations, mesh-building/replay tools and FEM-reaction
space charge. Shared examples and schemas can still describe Full-only features;
their presence is not proof that Core-only supports them.

This reference describes the build and distribution rules in the source tree.
The [installation guide](../rtd/installation.md) gives the shorter user workflow.
A package's actual availability, tested platforms and runtime requirements must
come from its release notes and accompanying files. A workflow definition or
successful source build does not establish acceptance of a particular release asset.

## Build requirements

The host C++ code requires **C++20**, including the relevant standard-library
facilities. C is enabled for dependencies. **CMake 3.19 or later** is required.
The required imported targets set this floor: `BLAS::BLAS` is available from 3.18,
and `HDF5::HDF5` from 3.19. The minimum follows from the build sources and CMake's
versioned module implementations; it has not been tested with a 3.19 executable.
The directly tested Linux toolchain uses GCC 13.3 and CMake 3.28.3. Compiler,
library and optional toolkit compatibility must also satisfy the selected dependencies.

[Dependency declarations](https://github.com/ICARION-Project/ICARION/blob/main/cmake/Dependencies.cmake),
[build options](https://github.com/ICARION-Project/ICARION/blob/main/CMakeLists.txt), [targets](https://github.com/ICARION-Project/ICARION/blob/main/src/CMakeLists.txt) and
[install rules](https://github.com/ICARION-Project/ICARION/blob/main/cmake/Packaging.cmake) define the interface.

| Dependency | Requirement and purpose |
| --- | --- |
| JsonCpp | CMake config package, version ≥1.9.0; configuration and metadata |
| HDF5 | C and C++ components, version ≥1.10.0; fields and output |
| Threads | Required platform thread support |
| BLAS | Required by configuration; no library version minimum declared |
| OpenSSL Crypto | Required for SHA-256; no version minimum declared |
| cxxopts | Installed CMake package, or FetchContent fallback tag `v3.1.1` |
| spdlog | Installed CMake package, or FetchContent fallback tag `v1.12.0` |
| OpenMP | Optional version ≥4.5; otherwise the build uses serial CPU execution |
| Catch2 | Version ≥3 when `ICARION_BUILD_TESTS=ON` |
| nlohmann-json headers | Used by an instrument test when tests are built; not a current runtime/core dependency |

Eigen is listed by some workflow provisioning scripts but is not used by the current
production or test source. It is not a current CMake-required dependency. Full
FieldSolver uses the same declared C++ dependencies; it does not require an external
Elmer solver or a linked Gmsh library to solve an existing supported mesh.

Installed cxxopts/spdlog versions are not constrained by an explicit minimum in
their `find_package` calls; the fallback versions are not a general compatibility
promise for every other version. FetchContent can need Git and network access when
the packages are absent. An offline build must provide installed CMake packages or
local sources through `FETCHCONTENT_SOURCE_DIR_CXXOPTS` and
`FETCHCONTENT_SOURCE_DIR_SPDLOG`. The vcpkg list in
[the Windows dependency file](https://github.com/ICARION-Project/ICARION/blob/main/.github/vcpkg-windows-deps.txt) contains package
names/triplets, not a complete version lock.

Python is not needed for a basic trajectory run. Schema checking, analysis, mesh
construction and validation use separate Python tools. Use Python 3 compatible
with the shipped scripts and requirements; current Linux checks use Python 3.12,
and the Windows workflow selects 3.11 for its Python checks. These are tested or
configured versions, not an asserted universal Python minimum.

| Python task | Requirements |
| --- | --- |
| CLI `--validate-schema` | `jsonschema`; `python3` on Linux or `python` on Windows must be on PATH |
| Packaged analysis | [requirements-analysis.txt](https://github.com/ICARION-Project/ICARION/blob/main/requirements-analysis.txt): numpy, h5py, matplotlib, scipy, pytest |
| Geometry Builder | [requirements-fieldsolver-geometry.txt](https://github.com/ICARION-Project/ICARION/blob/main/requirements-fieldsolver-geometry.txt): gmsh, jsonschema; Linux Gmsh may also need system GL/GLU libraries |
| Physical FieldSolver validation | [requirements-fieldsolver-validation.txt](https://github.com/ICARION-Project/ICARION/blob/main/requirements-fieldsolver-validation.txt), plus campaign-specific tools such as Elmer; these are not ordinary runtime requirements |

## CPU build and private installation

From the source root, configure a Release CPU build without the optional test suite:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DUSE_GPU_ACCEL=OFF -DICARION_BUILD_TESTS=OFF
cmake --build build --parallel 2
```

For Core-only, use a separate build directory:

```bash
cmake -S . -B build-core -DCMAKE_BUILD_TYPE=Release -DUSE_GPU_ACCEL=OFF -DICARION_BUILD_CORE_ONLY=ON -DICARION_BUILD_TESTS=OFF
cmake --build build-core --parallel 2
```

`ICARION_BUILD_CORE_ONLY` and `USE_GPU_ACCEL` default to OFF;
`ICARION_BUILD_TESTS` defaults to ON. `BUILD_TESTING` is not the project's test
option. To build the test suite, use `ICARION_BUILD_TESTS=ON` and provide its dependencies.
The source also supports `ICARION_ENABLE_SANITIZERS` for the configured GNU/Clang
Debug path. This is separate from Release numerical qualification.

The main build-tree executable is `build/src/icarion_main`; installation adds the
`icarion` alias. On multi-configuration generators use `--config Release` for
build/install and inspect the generator's configuration subdirectory for build-tree
executables. For a private install, for example:

```bash
cmake --install build --prefix "$HOME/.local/icarion"
"$HOME/.local/icarion/bin/icarion" --version
```

Use the CLI with explicit resource paths for a custom prefix. The Linux installed
launcher currently assumes `/usr/share/icarion` unless it is the root launcher of
a portable tree. It is not a general custom-prefix resource resolver.

## Windows source builds and CUDA

The Windows packaging workflow configures Visual Studio 17 2022 with `-A x64`
and a vcpkg toolchain, then uses `--config Release`. Its dependency names are in
the linked vcpkg file. Compiler support for C++20 and the selected libraries is
required; that workflow choice is not a separately established minimum MSVC version.
Windows x64 has source/build support. Native execution and distribution checks must
be established for the actual release; Linux tests do not supply Windows evidence.
Other operating systems or architectures are not established by these Linux/x64
and Windows/x64 paths.


The v1.2.0 native Windows x64 MSVC profile is serial for both Full and Core-only.
OpenMP 4.5 is unavailable with the selected MSVC configuration. For this profile,
configure with `-DCMAKE_DISABLE_FIND_PACKAGE_OpenMP=TRUE` so optional diagnostic
targets also remain serial. Keep `-DCMAKE_BUILD_TYPE=Release` and use
`--config Release` for builds and installation. This preserves the qualified
Release HDF5 dependency selection. Linux OpenMP support and its benchmark are
unchanged. Native execution and package qualification are still required before
claiming release acceptance.

`USE_GPU_ACCEL=ON` requests the experimental CUDA build. The current CUDA module
sets CUDA translation units to standard 17, while host C++ remains C++20. It
requires the CUDA toolkit and cuFFT; NCCL is optional and its absence disables the
associated multi-GPU source. `CMAKE_CUDA_ARCHITECTURES` can be set explicitly; source
fallback list is 75, 80, 86, 89 and 90; inspect the configured value because
CMake/toolchain initialization can already supply it. No minimum CUDA toolkit
version is declared.
A successful configuration or an available option does not establish supported
GPU physics or hardware qualification. Consult the accepted model restrictions;
in particular, unsupported GPU space-charge requests reject.

## Installed contents

With the default relative GNU install directories, `<prefix>/bin` contains
`icarion_main`, its `icarion` alias, `ccs_precompute`, `ehss_samples_precompute`,
`ehss_offline_precompute` and `interaction_potential_precompute`.
Linux also installs `icarion-launcher`. Full adds `fieldsolver` and
`icarion-fieldsolver-geometry-build`; Windows additionally installs the Geometry
Builder `.bat` wrapper. Collision tools have their own parsers and output formats.

| Destination relative to prefix | Contents and conditions |
| --- | --- |
| `share/icarion/data/` | Databases, molecular inputs and curated example data; excludes `jobs`, `precomputed_lr1264` and Zone.Identifier files |
| `share/icarion/examples/` | Example inputs; excludes generated `results/`, all `*.h5` example files and Python caches |
| `share/icarion/schema/` | JSON schemas and validator; Python caches excluded |
| `share/icarion/analysis/` | Analysis package/scripts; generated output/study folders and caches excluded |
| `share/icarion/requirements-analysis.txt` | Analysis requirements; Python packages themselves are not bundled |
| `share/icarion/tools/` | Full-only Geometry Builder and replay Python scripts |
| `share/icarion/requirements-fieldsolver-geometry.txt` | Full-only geometry requirements |
| `share/doc/ICARION/` | README, CHANGELOG, LICENSE, `docs/` technical references and `rtd/` Markdown pages/assets |

`ICARION_INSTALL_DATADIR` can override the runtime-data destination. Standard GNU
install directories are configurable, but launchers and automation make assumptions
about the default layout. Core-only still installs shared examples/data/schemas.
A generated field artifact excluded from examples must be supplied or generated
before a configuration that references it can run.

The `docs/` and `rtd/` directories remain siblings beneath the documentation root,
so relative links between them retain their source layout. Markdown and image/PDF
assets are installed; generated sites, build directories, caches and documentation
build requirements are excluded. No HTML site is generated. Links to source files,
workflow definitions and development resources outside this documentation tree may
require the complete source checkout; the installed pages are not a complete offline
copy of the repository. The Windows ZIP copies the entire installed documentation
tree to its root `docs/`, retaining the nested `docs/` and `rtd/` directories.

## Distribution formats

CMake/CPack defines TGZ archives and, on non-Apple Unix, DEB packages. Package
checksums use SHA-256; DEB runtime dependencies are derived with `dpkg-shlibdeps`.
Creating DEB packages requires the relevant Debian packaging tools, including
`dpkg-dev`. A package build uses the same source options; Full is the default.
Core-only can be configured locally but is not a separate release-workflow job or
automatically distinct asset name.

For a maintainer's local package build, after verifying the source and build:

```bash
cmake -S . -B build-package -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/usr -DUSE_GPU_ACCEL=OFF -DICARION_BUILD_TESTS=OFF
cmake --build build-package --parallel 2 --target package
```

This creates local artifacts; it is not an installation or acceptance test.
The [release workflow](https://github.com/ICARION-Project/ICARION/blob/main/.github/workflows/release-packages.yml) defines Linux
package, Windows ZIP, documentation and physical-validation jobs. Its publication
job depends on those jobs and creates a draft release for its tag-triggered path;
manual workflow runs upload artifacts. Inspect actual job results rather than
inferring success from the workflow definition.

The workflow adds a root `ICARION-Launcher.sh` to its Linux TGZ and recomputes that
archive's checksum. Raw CPack installs instead have `bin/icarion-launcher` with the
installed-layout assumption above. The Windows workflow constructs a flatter tree
with `bin`, `data`, `examples`, `schema`, `analysis`, `docs`, top-level requirements
and Windows launchers. It retains `share/icarion/schema` and Full tool resources for
the installed Geometry Builder. Its ZIP contains the tree contents directly;
a workflow artifact download can add a separate outer archive wrapper.

Linux package names depend on CPack's version/host architecture settings. The
Windows workflow names its x64 ZIP from its version/tag or manual-run identifier.
Treat names and checksums supplied with an actual release as authoritative; no
filename pattern establishes that an asset has been built or accepted.

## Runtime dependencies, relocation and launchers

A portable layout is not a statically linked, self-contained runtime. Linux
install rules do not bundle all shared libraries. Inspect the built binary with
`ldd` and use compatible HDF5, JsonCpp, OpenSSL, C++/C runtimes and other libraries
that its loader actually requires. BLAS is required at configuration; a linker can
omit unused libraries from a particular executable's runtime dependency list.
OpenMP builds can require their runtime library even when a simulation disables
parallel execution. Newer glibc/C++ ABI requirements can prevent use on an older
system; copying the directory alone does not repair that mismatch.

The Windows workflow copies vcpkg runtime DLLs to `bin`. That step alone does not
establish every fresh-machine runtime requirement; use the matching compiler
runtime and the package's platform instructions. Keep DLLs with the distributed
binaries rather than substituting unrelated versions.

The workflow Linux root launcher uses relative resources and optional `zenity`,
with terminal prompts when a GUI is unavailable. The `/usr` installed launcher
uses `ICARION_RUN_DIR` or `~/ICARION-runs` as its working/log/analysis directory.
Portable Linux and Windows launchers use the package-root context. A configured
absolute output directory can still determine where simulation data are written.
Launchers offer basic analysis, not a complete analysis workbench. Python analysis
requirements must be installed separately, preferably in a virtual environment.
See [the launcher guide](https://github.com/ICARION-Project/ICARION/blob/main/docs/LAUNCHER_GUIDE.md).

Useful environment variables are `PATH`, CMake dependency search variables,
`OMP_NUM_THREADS`, `ICARION_RUN_DIR` for the installed Linux launcher,
`ICARION_PYTHON` and `ICARION_FIELDSOLVER_GEOMETRY_BUILDER` for Full preprocessing,
and `ICARION_HDF5_MAX_EMBED_BYTES` for per-file embedding. `SOURCE_DATE_EPOCH`
controls recorded build identity, not simulation physics. See
[configuration](CONFIG_GUIDE.md) and [the CLI reference](CLI_USAGE.md) for exact
scope and precedence; `ICARION_PYTHON` does not replace the schema launcher's PATH
interpreter choice.

Every distributed artifact still needs its own installation, relocation, runtime,
platform, checksum and scientific checks. A successful short example establishes
startup/output for that case, not full scientific accuracy or universal portability.
