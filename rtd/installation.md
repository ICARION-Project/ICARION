# Installation

Use a prebuilt package for the intended version when one is provided for your
operating system and architecture. Read its release notes and follow
[release packages](release-packages.md). If no suitable package is provided, build
from the source for that version. The project repository is linked from the
[README](../README.md); a supplied source archive also contains the build files.

Choose **Full** when you need to calculate fields, run FieldSolver preprocessing
or use native FEM/FEM-reaction features. **Core-only** is sufficient for supported
trajectory calculations with analytical fields or Cartesian FieldArray files
prepared elsewhere. It omits the field-solving and mesh-building tools. Shared
examples may include settings that need Full.

Linux x86-64 CPU builds are demonstrated. Windows x64 has build/install code, but
native Windows checks must be established for the release you use. Other platform
support cannot be inferred from these paths. CUDA remains experimental and is not
needed for the first simulation.


The v1.2.0 native Windows x64 MSVC profile is serial for both Full and Core-only.
OpenMP 4.5 is unavailable with the selected MSVC configuration. For this profile,
configure with `-DCMAKE_DISABLE_FIND_PACKAGE_OpenMP=TRUE` so optional diagnostic
targets also remain serial. Keep `-DCMAKE_BUILD_TYPE=Release` and use
`--config Release` for builds and installation. This preserves the qualified
Release HDF5 dependency selection. Linux OpenMP support and its benchmark are
unchanged. Native execution and package qualification are still required before
claiming release acceptance.

## Build on Ubuntu or WSL

Open a terminal in the source directory that contains `CMakeLists.txt`. A working
C++20 compiler and CMake 3.19 or later are required; see the
[technical requirements](../docs/PACKAGING.md#build-requirements) for versions and
optional dependencies. Ubuntu/WSL package names used for a CPU build are:

```bash
sudo apt update
sudo apt install build-essential cmake git pkg-config libjsoncpp-dev libhdf5-dev libssl-dev libopenblas-dev libspdlog-dev libcxxopts-dev python3 python3-venv
```

Configure and build Full:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DUSE_GPU_ACCEL=OFF -DICARION_BUILD_TESTS=OFF
cmake --build build --parallel 2
```

Compiling the test suite is optional. Enable `ICARION_BUILD_TESTS` and provide
Catch2 version 3 or later and the nlohmann-json headers to build it.
To choose Core-only, use the separate
configuration in [the packaging reference](../docs/PACKAGING.md#cpu-build-and-private-installation).
For Windows source builds and experimental CUDA options, use that reference rather
than translating these Ubuntu package commands.

## Check the executable and run a short example

From the source root:

```bash
./build/src/icarion_main --version
./build/src/icarion_main --dump-build-info
./build/src/icarion_main --dry-run examples/ims/ims_basic.json
./build/src/icarion_main examples/ims/ims_basic.json --set simulation.total_time_s=3e-9 --output-dir ./results/installation-check
```

The last command uses the existing IMS example but shortens its duration to three
base timesteps. It should write
`results/installation-check/ims_trajectories.h5` and its adjacent configuration
snapshot. Check the process status, log and HDF5 completion marker. This short run
checks startup and output; its duration is not suitable for measuring mobility.
See [output files](output-files.md) before scientific analysis.

## Optional GPU build

CUDA is experimental and is unnecessary for the first run. The
[technical build reference](../docs/PACKAGING.md#windows-source-builds-and-cuda)
explains the option, dependencies and architecture settings. Compiling CUDA does
not establish hardware or model qualification; retain the documented restrictions.

## Optional installation

You can use the build-tree executable directly. To install into a private directory:

```bash
cmake --install build --prefix "$HOME/.local/icarion"
"$HOME/.local/icarion/bin/icarion" --version
```

Use the CLI with explicit example/resource paths for a custom prefix. The Linux
installed launcher assumes the standard `/usr` resource layout; its portable root
variant has a different layout. [Release packages](release-packages.md) explains
those entry points and writable output locations.

Python is needed for schema checking, analysis and mesh construction, not for a
basic trajectory run. Install the relevant shipped requirements in a virtual
environment; [the packaging reference](../docs/PACKAGING.md#build-requirements)
separates those tasks. Gmsh is needed when building geometry, not for every
precomputed-field simulation.

Continue with [First simulation](first-simulation.md), [configuration](configuration.md)
and [CLI workflows](cli-reference.md). Use [troubleshooting](troubleshooting.md)
if a command fails. Full scientific validation is separate from this installation check.
