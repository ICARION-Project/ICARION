# ICARION v1.2.0

Ion Collision And Reaction IntegratiON

A modular framework for ion trajectory simulations in mass spectrometry, ion mobility spectrometry and ion optics.

---

<p align="center">
  <img src="https://img.shields.io/badge/C%2B%2B-20-blue?style=flat-square" />
  <img src="https://img.shields.io/badge/License-GPL--3.0--only-blue?style=flat-square" />
  <a href="https://icarion.readthedocs.io/en/latest/?badge=latest">
    <img src="https://readthedocs.org/projects/icarion/badge/?version=latest" alt="Documentation Status" />
  </a>
  <a href="https://github.com/ICARION-Project/ICARION/releases/latest">
    <img src="https://img.shields.io/github/v/release/ICARION-Project/ICARION?style=flat-square" alt="Latest Release" />
  </a>
</p>

---

# Download

Latest release packages are available here:

[Download latest release](https://github.com/ICARION-Project/ICARION/releases/latest)

Start with [the launcher guide](https://github.com/ICARION-Project/ICARION/blob/main/docs/LAUNCHER_GUIDE.md) if you use the Windows or Linux launcher.

# Release & API

- **Versioning:** v1.2.0 (semantic versioning). See `CHANGELOG.md`.
- **Public interfaces:** JSON configuration and the FieldArray v1 format.
- **Internal API:** C++ headers/classes are internal and may evolve between minor releases.
- **License:** GPL-3.0-only (see `LICENSE`); third-party dependencies listed in `CMakeLists.txt` and `cmake/`.

# Documentation

The user documentation is available at:

<https://icarion.readthedocs.io/en/latest/>

It includes installation instructions, first simulations, configuration files,
species and reaction databases, collision models, HDF5 output, analysis
workflows, electrostatic field calculations and validation.

For other tools used in ion trajectory simulations and collision cross section calculations, see [Related and Complementary Software](https://github.com/ICARION-Project/ICARION/blob/main/docs/RELATED_SOFTWARE.md). See [IPM precomputation](https://icarion.readthedocs.io/en/latest/ipm-precomputation/) for generating collision tables from interaction potentials.

Additional repository documentation:

- [FieldSolver manual](rtd/fieldsolver.md) — geometry, mesh generation and electrostatic field calculations.
- [P2 tetrahedral FieldSolver](rtd/fieldsolver-p2.md) — quadratic potential basis functions and numerical settings.
- [FieldArray format](docs/FIELD_ARRAY_FORMAT.md) — Cartesian electric field data.
- [Native tetrahedral field format](docs/NATIVE_FEM_ARTIFACT.md) — direct FEM field evaluation.
- [docs/CONFIG_GUIDE.md](docs/CONFIG_GUIDE.md) — configuration fields, schema, and validation.
- [docs/CLI_USAGE.md](docs/CLI_USAGE.md) — command-line flags and batch usage.
- [docs/LAUNCHER_GUIDE.md](https://github.com/ICARION-Project/ICARION/blob/main/docs/LAUNCHER_GUIDE.md) — minimal Windows/Linux launcher usage and basic analysis.
- [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md) — common build/run issues (incl. WSL).
- [docs/HDF5_OUTPUT_STRUCTURE.md](docs/HDF5_OUTPUT_STRUCTURE.md) — output file layout.
- [docs/COLLISION_MODELS.md](docs/COLLISION_MODELS.md) — collision physics background and model guidance.
- [docs/RELATED_SOFTWARE.md](https://github.com/ICARION-Project/ICARION/blob/main/docs/RELATED_SOFTWARE.md) — complementary CCS, mobility, and instrument-simulation software.
- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) — high-level design and module overview.
- [docs/GPU_ARCHITECTURE.md](docs/GPU_ARCHITECTURE.md) — GPU code structure and data flow.
- [docs/JSON_LOGGING.md](docs/JSON_LOGGING.md) — structured logging format and examples.
- [validation/README.md](validation/README.md) — validation suite and ready-to-run configs.
- [validation/VALIDATION_REPORT_v1.0.0.md](https://github.com/ICARION-Project/ICARION/blob/main/validation/VALIDATION_REPORT_v1.0.0.md) — detailed physics validation baseline.

# Simulation capabilities

ICARION calculates ion trajectories in electric and magnetic fields and in neutral gases. Simulations can include ion-neutral collisions, ion-molecule reactions and space charge, subject to the restrictions of the selected models. Multiple instrument regions can be combined in one simulation. The framework includes models for IMS, TIMS, RF quadrupoles, Orbitraps, TOF, linear quadrupole ion traps and FT-ICR.

Electric fields can be defined analytically or calculated with the FieldSolver. Magnetic fields are analytical or uniform; magnetic field maps are not supported. Trajectories are integrated using RK4, RK45 or the Boris pusher, depending on the configuration. RK45 maintains an adaptive timestep for each ion. Batch integration requires a common timestep for the active ions.

The C++ code requires C++20. CPU execution supports OpenMP. GPU support is experimental and depends on the selected models. For supported configurations and scientific limitations, see the [release notes](docs/releases/RELEASE_NOTES_v1.2.0.md).

# Keywords & Acronyms

- IMS: Ion Mobility Spectrometry
- TIMS: Trapped Ion Mobility Spectrometry
- TWIMS: Travelling-Wave Ion Mobility Spectrometry
- IPM: Interaction-Potential Model for ion-neutral collisions
- FEM: Finite Element Method
- P1 / P2: Linear / quadratic approximation of the electric potential within a finite element; both tetrahedral methods use straight geometric elements
- LQIT: Linear Quadrupole Ion Trap
- TOF: Time-of-Flight analyzer
- FT-ICR: Fourier Transform Ion Cyclotron Resonance
- CCS: Collision Cross Section
- GR-HSS / HSS: geometry-resolved single-contact and isotropic hard-sphere scattering (`EHSS` is a legacy input alias)
- P³M: Particle–Particle Particle–Mesh space-charge solver
- EN_Td / E/N: Reduced electric field (Townsend; 1 Td = 1e-21 V·m²)
- RK4 / RK45: Fixed-step and adaptive Runge–Kutta integrators (fourth order or fourth order with fifth-order error control)

# Minimal Example (IMS)

```bash
cmake -B build -S . && cmake --build build
./build/src/icarion_main examples/ims/ims_basic.json
```

Key settings in `examples/ims/ims_basic.json`:

- `simulation.integrator: "RK4"`; `physics.collision_model: "HSS"`
- `simulation.rng_seed: 123` (reproducibility)
- `output.trajectory_file: "ims_trajectories.h5"` (writes HDF5 with version, git hash, build flags, RNG seed, integrator/collision model)
- `simulation.enable_gpu: false` (GPU is optional/experimental)

Run produces `results/ims/ims_trajectories.h5` (plus a config snapshot `ims_trajectories.config.json` alongside the output).

# FieldSolver Workflow

The standalone FieldSolver calculates electric fields for use in ion trajectory simulations:

```text
geometry specification
-> Geometry Builder
-> mesh and geometry manifest
-> FieldSolver
-> FieldArray v1
-> ICARION Runtime
-> trajectories
```

Start with:

```bash
build/src/fieldsolver \
  --config examples/fieldsolver/rotational_parallel_plates_fd.json

build/src/fieldsolver \
  --config examples/fieldsolver/fem_tet_p2_unit_cube.json
```

The tetrahedral solver uses linear (P1) or quadratic (P2) basis functions for the electric potential. Both use straight tetrahedra. For complex electrode geometries, P2 is strongly recommended; check mesh and field-grid convergence for the intended application. Electric fields can be exported to Cartesian FieldArrays. Direct evaluation of native P1/P2 coefficients is also available for the restricted configurations described in the [native field format](docs/NATIVE_FEM_ARTIFACT.md).

- [Standalone FieldSolver](rtd/fieldsolver.md)
- [P2 resource and method guidance](rtd/fieldsolver-p2.md)
- [FieldSolver boundary conditions](rtd/fieldsolver.md#boundary-conditions)
- [FieldArray-v1 format](docs/FIELD_ARRAY_FORMAT.md)
- [FieldSolver validation](rtd/validation.md#fieldsolver-v12-physical-validation)
- [v1.2.0 release notes](docs/releases/RELEASE_NOTES_v1.2.0.md)

Full installed packages provide `icarion` / `icarion_main`, `fieldsolver`, and
`icarion-fieldsolver-geometry-build` (with a Windows `.bat` wrapper). Geometry
building requires its Python dependencies. The replay script lives under
`share/icarion/tools/`; it is not a separate PATH command. Core-only builds
omit FieldSolver tools.

# Key Features

## Physics

- Ion motion in static and time-dependent electric fields and analytical magnetic fields.
- Ion-neutral collisions using mobility-based friction (with optional Ornstein-Uhlenbeck noise), HSS, GR-HSS and precomputed interaction potentials (IPM).
- Ion-molecule reactions with Arrhenius rate coefficients and optional equilibrium-linked reverse reactions.
- Domain-specific gas mixtures, flow velocities, pressure and temperature.
- Space-charge calculations using direct Coulomb interactions, a grid model or the experimental FEM electrode-response model, subject to the restrictions of each model.

## Instruments

- Drift-tube IMS, TIMS and TWIMS.
- RF quadrupoles as ion guides or mass filters.
- Linear quadrupole ion traps (LQIT), including AC excitation.
- Time-of-flight (TOF), Orbitrap and FT-ICR mass analyzers.
- Coupled instrument regions and ion optics using calculated electric fields.

## FieldSolver

- Geometry construction from primitives, Boolean operations and supported STEP inputs, with Gmsh mesh generation and local refinement.
- Axisymmetric finite difference and finite element solvers and three-dimensional P1/P2 tetrahedral finite element solvers.
- Prescribed potentials, normal field boundary conditions and floating conductors with prescribed net charge.
- Cartesian field export, superposition of electric fields and direct native tetrahedral field evaluation in supported configurations.

## Numerics

- Fixed-step RK4, adaptive RK45 and Boris integration.
- Collision subcycling and optional multiple collision events within a timestep; transport observables still require convergence tests.
- Offline generation of interaction-potential collision tables for use in simulations.
- OpenMP for CPU execution; optional experimental GPU support.

Input files and output modes are described in [Input Files](#input-files) and [Output Format (HDF5)](#output-format-hdf5). The [configuration guide](docs/CONFIG_GUIDE.md) and [HDF5 output specification](docs/HDF5_OUTPUT_STRUCTURE.md) provide the complete references.

---

# Building ICARION

## Requirements (CPU build)

- C++20 compiler (GCC/Clang/MSVC)
- CMake ≥ 3.16
- HDF5 ≥ 1.10, Eigen3 ≥ 3.4, jsoncpp ≥ 1.9, nlohmann_json ≥ 3.10, OpenSSL, BLAS, spdlog, cxxopts
- Catch2 v3 (for tests/ctest; tests are enabled by default)
- OpenMP recommended (auto-detected if available)
- A compatible CUDA toolkit and driver only for experimental builds with `-DUSE_GPU_ACCEL=ON` (default: OFF).

### Quick start (Ubuntu/WSL 22.04 / 24.04, CPU)

```bash
sudo apt update && sudo apt install -y \
  build-essential cmake git pkg-config \
  libeigen3-dev libjsoncpp-dev nlohmann-json3-dev libhdf5-dev \
  libssl-dev libopenblas-dev libspdlog-dev libcxxopts-dev

# Optional (tests/ctest): Catch2 v3. If your distro only ships Catch2 v2,
# install Catch2 v3 from source.

cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build -j"$(nproc)"
./build/src/icarion_main examples/ims/ims_basic.json
```

### Build an installable package

```bash
cmake -B build-package -S . \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX=/usr \
  -DUSE_GPU_ACCEL=OFF \
  -DICARION_BUILD_TESTS=OFF
cmake --build build-package -j"$(nproc)"
cmake --build build-package --target package
```

This creates a `.deb` package on Linux plus a `.tar.gz` install archive. See
[docs/PACKAGING.md](docs/PACKAGING.md) for install paths and package usage.
See [docs/LAUNCHER_GUIDE.md](https://github.com/ICARION-Project/ICARION/blob/main/docs/LAUNCHER_GUIDE.md) for the minimal
Windows/Linux launchers and basic analysis buttons.
Pushing a tag like `v1.2.0` also triggers the GitHub Actions release
packaging workflow, including a Windows `.zip` artifact.

### GPU build (optional, dev/experimental)

```bash
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release -DUSE_GPU_ACCEL=ON
cmake --build build -j"$(nproc)"
```

CUDA toolkit and drivers must be installed for experimental GPU builds; the v1.2 release path uses CPU execution.

### Platform tests

The repository contains Linux and native Windows build and package test workflows. Final v1.2 acceptance on the complete distribution remains pending. See [Validation](rtd/validation.md) and [Packaging](docs/PACKAGING.md) for the test procedures and installation requirements.

**From a fresh clone:**

```bash
git clone https://github.com/ICARION-Project/ICARION.git
cd ICARION
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build -j"$(nproc)"
```

**Troubleshooting:** see [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md) for missing packages (HDF5, BLAS/OpenMP, CUDA detection on WSL) and cache cleanup tips.

**Run**

```bash
./build/src/icarion_main input/config.json
```

Use `--help` to list configuration, logging and output options.

---

# Input Files

A JSON simulation configuration is required. It selects the instrument domains, physical models, integration method, initial ions and output settings. Other inputs depend on the selected models.

| Input | Purpose and format | When needed |
|---|---|---|
| Simulation configuration | JSON containing `simulation`, `physics`, `ions`, `domains` and output settings. | Every simulation; start with [the IMS example](https://github.com/ICARION-Project/ICARION/blob/main/examples/ims/ims_basic.json). |
| Species database | JSON with masses, charges, mobilities, collision cross sections and optional geometry references. | Every simulation needs the species it uses. An explicit path is recommended; the loader also searches for a fallback database. |
| Reaction database | JSON with reaction channels, rates, optional Arrhenius parameters and equilibrium thermochemistry. | When reactions are enabled. Disabled reactions do not require a reaction database. |
| Initial ions | Distributions in the simulation JSON, or a JSON ion cloud selected with `ions.from_file`. Cloud entries specify species, position, velocity and optional birth time. | Choose generated ions or an external cloud. Generated positions support point, Gaussian, sphere, cylinder and box distributions; velocities support fixed, thermal, kinetic-energy and Gaussian distributions. Birth times may be fixed or distributed. |
| Fields and waveforms | Analytical instrument fields and uniform or analytical magnetic fields are configured in JSON. Voltage waveforms can be constant, linear, quadratic, exponential, sinusoidal, PWM, pulsed or tabulated time/value arrays. | According to the instrument. Waveforms are defined inline or through named JSON libraries. Magnetic field maps are not supported. |
| Electric field files | HDF5 Cartesian FieldArray v1 maps, or native tetrahedral and ring/RZ field artifacts in their supported configurations. Several fields can be combined and scaled. | When fields are read from files rather than defined analytically. |
| Molecular geometry and parameters | Molecular JSON files, neutral-geometry manifests and built-in, inline or file-based van der Waals parameters. | GR-HSS requires resolved ion and neutral geometries and a complete parameter set. IPM precomputation also uses molecular geometry and interaction-potential parameters. |
| Collision tables | HDF5 IPM tables or strict GR-HSS JSON sample tables in their own versioned format. These formats are distinct from electric field files. | IPM execution requires an IPM table; GR-HSS tables are an alternative to online geometry sampling. |
| Geometry and field-solve inputs | Geometry Builder JSON with primitives or STEP references; generated geometry manifests; FieldSolver JSON with electrical boundary conditions; supported ASCII Gmsh 2.x meshes for imported-mesh solves. | When calculating fields. Rotational geometries can also be specified directly in the solve configuration. |
| FEM space-charge mesh | A compatible P1 mesh and matching electrode provenance in the applied FieldArrays. | Only for experimental `fem_reaction` space charge. |
| User annotation | Optional text in the configuration or a separate text file, also selectable through `--note` or `--note-file`. | To attach a note to output without changing the numerical calculation. |

Species, reaction and ion-cloud paths are resolved relative to the configuration file. Field and output paths retain their working-directory meaning unless `path_base: "config"` is selected. Model-specific paths have their own rules; see the [configuration guide](docs/CONFIG_GUIDE.md).

The [JSON schemas](schema/README.md) describe the input structure. Use `--validate-config` for runtime configuration checks and `--validate-schema` for the Python schema validator. Validation does not replace mesh, timestep or statistical convergence tests.

# Output Format (HDF5)

Set `output.trajectory_mode` to `"full"` (the default) for sampled trajectories or `"minimal"` for compact final states. Both modes store initial ion data, metadata and lifecycle records.

| Location | Contents and availability |
|---|---|
| `/trajectory` | In full mode, `time`, `positions`, `velocities`, `domain_indices` and `species_id_indices` contain sampled states. `time_per_ion` records each ion's own time alongside the global sample time. `species_ids` is also written when the species pool is available. Minimal mode omits these time series. |
| `/ions` | Initial positions and velocities (`initial_pos_x/y/z`, `initial_vel_x/y/z`), `initial_species_id`, `charge_C`, `birth_time_s`, `death_time_s` and `field_boundary_status`. The slash-separated suffixes here denote separate x, y and z datasets. A death time of -1 indicates no recorded termination. |
| `/analysis/minimal_transport` | Minimal mode only: `final_pos_x/y/z`, `final_vel_x/y/z`, `ion_time_s`, `birth_time_s`, `death_time_s`, `domain_index`, `species_id_indices`, `active` and `born`; `species_pool` is included when available. |
| `/domains` | Instrument geometry, gas conditions and field settings. |
| `/metadata` | Configuration and selected physical models, software/build and RNG information, species data, input hashes and reproducibility information. Reaction metadata depends on the loaded reactions. `/metadata/completion/success` records successful finalization; it is not a scientific validation result. |
| `/analysis/deep_collision` | Optional per-ion collision diagnostics. Event samples are written only in the selected event-sampling mode. |
| `/trajectory/sc_energy_kinetic_J`, `sc_energy_pair_J`, `sc_energy_induced_J`, `kinetic_plus_sc_energy_J`, `sc_energy_active_particles` | Optional sample-aligned diagnostics when `output.space_charge_energy` is enabled for supported FEM space-charge calculations with full trajectories. The energy subtotal excludes applied fields, collisions and reactions. |

`/ions/field_boundary_status` uses 0 for no numerical field-boundary termination, 1 for `OutsideGrid` and 2 for an invalid interpolation stencil (`InvalidMask`). Code 0 does not distinguish an active ion from an ion removed by another mechanism. Numerical field-domain absorption records the last accepted state and the start time of the rejected step. It does not locate physical electrode contact.

The simulation also writes a JSON configuration snapshot alongside the HDF5 file. External field artifacts are referenced by path, size and SHA-256 hash by default. Keep them to reproduce a calculation. `output.embed_field_arrays: true` requests embedding subject to the size limit; it does not guarantee that every field is embedded.

FieldSolver writes separate HDF5 field artifacts, including solve provenance and available mesh inputs. IPM and GR-HSS precomputation tools write separate collision tables with their respective formats and provenance. These files are inputs to later simulations, rather than extra trajectory groups. See the [HDF5 output specification](docs/HDF5_OUTPUT_STRUCTURE.md) for complete dataset definitions and [output files](rtd/output-files.md) for analysis examples.

## Console Output

Text logging prints a startup banner with the software version and build information, followed by configuration and progress messages and a final summary. Progress output can be disabled. JSON logging and file logging are available through the command line.

---

# Validation & Physics Benchmarks

The complete v1.2 release acceptance campaign is pending. The tests below describe available checks; their presence does not establish accuracy for every instrument or operating condition.

ICARION provides validation configurations for the following problems:

- IMS mobility vs Mason–Schamp
- Quadrupole a–q stability points
- Orbitrap axial frequency (±1%)
- TOF energy-time scaling
- LQIT secular frequency checks
- dynamic equilibrium reactions
- IPM offline sample generation and use in the Runtime
- TIMS elution ordering
- multi-event collision sampling
- Electrostatic field calculations compared with analytical solutions and external solvers, and ion trajectories in calculated fields

Historical validation results for v1.0.0 are documented in `validation/VALIDATION_REPORT_v1.0.0.md`. See `validation/README.md` for instructions on running the suite. Validation of a particular configuration requires tests of the selected models, geometry and numerical settings.

Fast regression tests (CTests) live under `tests/` and are recommended after a build.
See `tests/README.md` for the complete list and tags. Run from `build/`:

```bash
ctest --output-on-failure
```

---

# Directory Structure

```text
ICARION/
├── CMakeLists.txt, cmake/       # Build configuration and dependencies
├── README.md, CHANGELOG.md     # Overview and release history
├── LICENSE                    # GPL-3.0-only
├── src/
│   ├── core/                  # Trajectories, physical models, configuration and I/O
│   ├── fieldsolver/           # Electrostatic solvers, field formats and geometry
│   ├── main/                  # Simulation entry point and setup
│   └── utils/                 # Shared utilities and CLI
├── data/                      # Species, reactions and molecular geometry
├── schema/                    # JSON schemas and Python validator
├── examples/                  # Instrument and model examples
│   └── fieldsolver/           # Field calculations and complete workflows
├── tools/                     # FieldSolver CLI, geometry/replay and collision tools
├── analysis/                  # Trajectory analysis scripts
├── scripts/                   # Configuration and simulation utilities
├── tests/                     # Unit, integration and regression tests
├── validation/                # Scientific checks, configurations and evidence
├── docs/                      # Technical references and release notes
├── rtd/                       # ReadTheDocs source pages
├── packaging/                 # Distribution launchers and packaging support
└── webui/                     # Browser interface files
```

The `build/` directory is created locally by CMake and is not part of the source tree.

---

# Roadmap (Future Releases)

- Improved CAD import, mesh generation, electrode assignment and graphical tools for ion optics.
- Curved higher-order geometry and adaptive mesh refinement.
- Optimization of instrument geometries and operating parameters.
- Further extensions of collision and reaction models.

---

# License

GNU GPL v3.0, see LICENSE file.

---

# Citation

If you use ICARION in scientific work, please cite the article and the software version used:

Christoph Schaefer, Juraj Jašík and Patrik Španěl. [ICARION: A Modular Framework for Ion Trajectory Simulation in Electric Fields and Neutral Gas Environments](https://doi.org/10.1021/jasms.6c00235). *Journal of the American Society for Mass Spectrometry* **37** (10), 2483–2496 (2026). DOI: 10.1021/jasms.6c00235.

The [software archive](https://doi.org/10.5281/zenodo.20599037) and [GitHub repository](https://github.com/ICARION-Project/ICARION) provide software release information. Record the exact version used in your simulations.
