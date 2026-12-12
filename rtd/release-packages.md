# Release packages and launchers

Choose an asset supplied for your intended ICARION version, operating system and
architecture. Check its release notes for the included build options, supported
platforms and runtime requirements. Asset availability depends on the release.

The tooling defines Linux DEB and TGZ packages and a Windows x64 ZIP. Full is the
workflow default. Core-only can be built locally but is not a separate automatically
named workflow variant. It omits FieldSolver, geometry/replay tools and FEM-reaction
space charge; shared input examples can still require Full.
The [technical packaging reference](../docs/PACKAGING.md) defines dependencies,
contents, platform limits and build options.

## Windows v1.2.0 serial profile

The native Windows x64 MSVC profile uses serial CPU execution for Full and
Core-only. Its explicit build option is
`-DCMAKE_DISABLE_FIND_PACKAGE_OpenMP=TRUE`; OpenMP 4.5 is unavailable with the
selected compiler. Native acceptance therefore expects 103 Full and 95 Core
CTest registrations. The OpenMP scaling benchmark is not applicable to this
profile. Linux retains its 104/96 registrations and unchanged benchmark criteria.
The complete applicable Python inventory and all other native numerical,
configuration, HDF5, process, resource and package checks remain required.
The 19 internal logging cases are not extra CTests. These inventory requirements
do not establish that native execution has passed.

Use explicit Release configuration and the qualified Release dependency/DLL
bindings. An OpenMP-enabled native Windows distribution and portable benchmark
temporary paths/process identifiers are recorded for v1.2.1; they are not
qualified v1.2.0 distribution capabilities.

## Install or extract the asset

For a supplied Debian package, use its actual filename:

```text
sudo apt install ./<downloaded-package>.deb
```

The standard package prefix is `/usr`. Commands are under `/usr/bin`, resources
under `/usr/share/icarion`, and documentation Markdown under `/usr/share/doc/ICARION`.
Check the command and run a bounded example from a writable directory:

```bash
icarion --version
icarion /usr/share/icarion/examples/ims/ims_basic.json --set simulation.total_time_s=3e-9 --output-dir ./results/installation-check
```

Expected output is `results/installation-check/ims_trajectories.h5`. The three-step
example checks installation, not an experimental transport observable.

For a Linux TGZ, extract the actual downloaded file and inspect the extracted tree.
The workflow-adjusted tree has a root `ICARION-Launcher.sh`; its CLI is `bin/icarion`
and resources are in `share/icarion`. From that tree:

```bash
./bin/icarion --version
./bin/icarion ./share/icarion/examples/ims/ims_basic.json --set simulation.total_time_s=3e-9 --output-dir ./results/installation-check
```

Use `./ICARION-Launcher.sh` when the root script is supplied. Raw CPack trees instead
have `bin/icarion-launcher`, which expects the installed `/usr` layout when run
from `bin`; use the CLI for an unadjusted or custom-prefix tree.
“Portable” describes the layout: compatible runtime shared libraries are still needed.

For a Windows ZIP, extract it and locate `bin\icarion.exe` and the package resources.
A workflow artifact download may wrap the distributable ZIP in a separate outer
archive; a release asset need not have that wrapper. The workflow ZIP itself puts
its tree contents directly at the extraction destination. Optional GUI startup is
`ICARION-Launcher.cmd`, which calls Windows PowerShell/Windows Forms.
Terminal use from the extraction root is:

```powershell
.\bin\icarion.exe --version
.\bin\icarion.exe .\examples\ims\ims_basic.json --set simulation.total_time_s=3e-9 --output-dir .\results\installation-check
```

Follow the Windows asset's platform requirements, including runtime DLL and
compiler-runtime requirements. Windows packages require native Windows testing;
Linux execution does not establish their compatibility.

## Contents and optional tools

All modes provide `icarion`/`icarion_main` and the CCS, historical EHSS and IPM
precomputation tools. Full additionally provides `fieldsolver` and
`icarion-fieldsolver-geometry-build`; Windows uses the Geometry Builder `.bat`
wrapper as well. The Linux standard install also provides `icarion-launcher`.

The Windows workflow flattens `data`, `examples`, `schema`, `analysis` and installed
`docs` into the package root. It retains `share/icarion/schema`, Full Python tools
and geometry requirements for installed tooling. Linux retains the normal
`bin`/`share` hierarchy. Complete destinations and exclusion rules are in the
[installed-content reference](../docs/PACKAGING.md#installed-contents).

Generated example results and example `*.h5` artifacts are excluded. Inputs that
reference an external field or precomputation file may need that file generated or
supplied separately. Curated files under `data` follow the data-install rules;
not every development table is distributed. Installed documentation includes the
technical `docs/` and RTD `rtd/` Markdown trees and their image/PDF assets. They
remain siblings under `share/doc/ICARION` on Linux and under the Windows ZIP's
root `docs/` directory. Generated HTML, documentation build requirements and caches
are excluded. Links to source code or development files may require a source
checkout; this is not a complete offline repository copy.

Replay is a Python script, not a separate installed executable. For a Full Linux
portable tree its help is available as:

```bash
python3 ./share/icarion/tools/fieldsolver_replay.py --help
```

Python packages are separate from binary assets. Analysis uses the shipped
`requirements-analysis.txt`; Geometry Builder uses
`share/icarion/requirements-fieldsolver-geometry.txt` (under `/usr` for a standard
Linux install). Create a virtual environment and use the requirements path supplied
by your layout. For example, from a Linux portable root:

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r ./share/icarion/requirements-analysis.txt
```

The equivalent Windows analysis requirement is at the package root. See
[installation requirements](../docs/PACKAGING.md#build-requirements) for Gmsh,
GL/GLU, schema and validation dependencies. Elmer is a validation-campaign dependency,
not an ordinary Full trajectory/FieldSolver runtime dependency.

## Launchers, outputs and integrity

Launchers select configurations, run a simulation and offer basic analysis actions.
Detailed/batch analysis remains available through the Python scripts. The standard
Linux launcher uses `ICARION_RUN_DIR` or `~/ICARION-runs` for its working context.
Portable Linux and Windows launchers use the package root. Logs and analysis results
are placed in `launcher-logs` and `analysis-output` under that context. Explicit
configuration or CLI output paths can select a different simulation destination.
The Linux root launcher uses `zenity` when available and terminal prompts otherwise.

Use the checksum file supplied with the actual asset. CPack is configured for
SHA-256; workflow-modified Linux archives and Windows ZIPs receive regenerated
checksums. A checksum checks byte identity, not that all platform or scientific
tests passed. For a supplied Linux checksum file:

```text
sha256sum -c <asset-checksum-file>.sha256
```

Before analysis, check logs, process exit status, completion and required HDF5
structures. See [output files](output-files.md) and
[troubleshooting](troubleshooting.md). Use a scientific validation case appropriate
to the intended calculation after checking installation and runtime dependencies.
