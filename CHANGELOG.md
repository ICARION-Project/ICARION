# ICARION Changelog

ICARION uses MAJOR.MINOR.PATCH release numbering. Notable compatibility and scientific behavior changes are documented in this file.

## [1.2.0] - 2026-12-14

### Added

- Geometry Builder for constructing electrode geometries and generating Gmsh meshes from geometric primitives, Boolean operations and supported STEP files. Local mesh refinement regions can be defined independently of electrodes.
- FieldSolver for axisymmetric and three-dimensional electrostatic problems. The tetrahedral solver supports linear (P1) and quadratic (P2) potentials on straight tetrahedra, prescribed potentials, nonzero Neumann conditions and floating conductors with prescribed net charge.
- Export of calculated electric fields to Cartesian grids, superposition of basis fields and direct evaluation of native tetrahedral fields in supported configurations.
- Optional absorbing numerical field boundaries (`outside_grid_policy: "absorb"`). In supported single-domain CPU configurations, individual ions can be removed when an RK4 stage or calculated endpoint lacks numerical support. The last accepted state and step-start termination time are retained. The output records the numerical termination reason separately from physical contact.
- Experimental FEM space-charge model for P1 meshes with fixed-potential electrodes. It combines direct ion-ion Coulomb interactions with the electrostatic response of the electrodes. Optional energy diagnostics are available.
- Point-charge source assembly for the P1 tetrahedral Poisson solver.
- Configurable space-charge grid and solver parameters, recorded in HDF5 metadata.
- Optional `path_base: "config"` to resolve field and output paths relative to the configuration file.
- Validation examples comparing calculated fields with analytical solutions and external solvers, including scikit-fem and Elmer.

### Changed

- Compilation requires C++20.
- Electrical boundary conditions are specified in `fieldsolver.boundaries` rather than in geometry files.
- Simulation output references external field files by default. Set `output.embed_field_arrays` to `true` to embed them, subject to the configured size limit. Embedding of configuration and database files is unchanged.
- Field files include the mesh and effective solve configuration with SHA-256 hashes. The replay tool can extract inputs for a separate field solve.
- RK45 permits more trials at force-gradient discontinuities without changing error tolerances or minimum-step acceptance.
- Space-charge calculations require an explicit choice of boundary model. Large `auto` runs require a choice of `direct` or `grid`. The grid solver checks convergence of the incremental electrostatic correction.
- FEM electrode-response forces use the derivative of the discrete induced energy, including its dependence on ion position. The existing direct Coulomb force and applied electric fields are unchanged.
- Cartesian interpolation cells intersecting rotational embedded conductors are masked to prevent interpolation through the conductor.
- FieldSolver validates numerical parameters and reports solver convergence diagnostics separately from input tolerances.

### Fixed

- JSON diagnostic logging now escapes message and category text through the existing JSON serializer, preserving quoted paths, control characters and UTF-8 content. Console and rotating file destinations retain their behavior.
- CPU reaction statistics accumulate correctly during OpenMP execution. The experimental CUDA batch-statistics limitation remains.
- Database overrides are applied before dependent data loads. Output intervals, configuration snapshots and the CLI trajectory-buffer cap are validated consistently.
- Reaction metadata identifies rate units, order and model; inapplicable legacy rate fields use the documented sentinels. Shared species readers and lifecycle analyses reject inconsistent mappings rather than guessing them.

- Waveform-valued reduced electric fields now produce the corresponding axial-voltage waveform for a fixed gas density, with explicit axial voltage retaining precedence.
- Analytical RF confinement now applies the configured phase in IMS/TWIMS, LQIT, Quadrupole and TIMS fields. Zero-phase behavior is preserved.
- Corrected an Ez corner index in the older field-snapshot interpolation helper; checked FieldArray interpolation is unchanged.
- Unsupported production reflection requests are rejected explicitly instead of returning absorbed trajectories. Standalone reflection actions remain available for internal use.

- The last integration step is shortened to reach the requested simulation time without overshooting.
- RK4 propagates worker errors and preserves the last accepted particle state after a rejected step.
- Corrected space-charge grid extents, charge deposition, active-ion and birth handling, charge-cache invalidation and field updates at integration stages.
- Friction with Ornstein-Uhlenbeck noise uses the same local mobility-derived velocity update for damping and noise. Unsupported HSD and Langevin configurations are rejected.
- Native tetrahedral contact checks require continuous mesh support along the final contact segment, including across connected tetrahedra.

### Removed

- Duplicate FieldSolver configuration code, unused experimental GPU-FMM code and experimental nodal field recovery.

Changes released in v1.1.4 and v1.1.5 are included. See the [v1.2.0 release notes](docs/releases/RELEASE_NOTES_v1.2.0.md) for supported configurations, numerical restrictions and compatibility details.

## [1.1.5] - 2026-12-06

### Fixed

- Corrected missing azimuthal randomization around the incident relative-velocity axis in online GR-HSS collisions, restoring rotational invariance. The precomputed GR-HSS path is unaffected.

## [1.1.4] - 2026-11-30

### Added

- Optional shifted-Halton RQMC molecular orientations and uniform-area impact-disk samples in the offline IPM precompute tool for monoatomic gases.
- Optional Common Random Numbers across velocity bins to improve resolution of energy-dependent curve shapes by correlating sampling errors. Smoother curves do not imply greater absolute accuracy.
- Focused sampling, provenance, nested-grid, and checkpoint/resume regression coverage.

### Compatibility

- Default QMC orientations and random impact samples remain unchanged. Existing HDF5 numerical format version 1 remains readable; new settings are recorded in resolved metadata when selected.
- Compact IPM checkpoints can resume only with matching sampling settings and inputs. Full-CDF output retains its existing checkpoint restriction.

## [1.1.3] - 2026-08-11

### Added

- Built-in Mantina-2009 vdW parameters and complete custom parameter sets with canonical hashes.
- Shared rigid multi-site ion and neutral geometries, including molecular-neutral manifests.
- Strict version 2 `icarion-gr-hss-offline-samples` serialization, compatibility checks, and deterministic scientific hashes.
- HDF5 provenance for model selection, actual backend, vdW parameters, geometries, and precompute identity.

### Changed

- Renamed EHSS to **geometry-resolved single-contact hard-sphere scattering (GR-HSS)**. `EHSS` remains a legacy parser alias and produces canonical `GR-HSS` metadata.
- Renamed the active handler, tests, and internal APIs to `GrHss…`; retained v1.x loaders, fields, kernels, and tools only under explicit `LegacyEhss…` or `legacy_ehss…` compatibility names.
- GR-HSS samples incidence on `S²` and molecular-neutral orientation on `SO(3)`, tests every site pair, and applies one elastic impulse at the earliest contact without rotational dynamics.
- Strict GR-HSS uses additive radii from one vdW set and does not fall back to `CCS_EHSS`, legacy EHSS samples, Lennard-Jones radii, effective molecular radii, or HSS physics.
- GR-HSS uses the CPU reference handler in v1.1.3. A GPU request is recorded as a whole-handler CPU fallback; the actual multi-site CUDA kernel is deferred.
- Replaced the legacy EHSS example with an online GR-HSS example for He.

### Fixed

- Collision-conditioned orientation sampling now weights accepted orientations by projected area while preserving deterministic seeded behavior.
- Positive-attempt geometry-sampler exhaustion after event acceptance now fails loudly instead of silently thinning the collision process or recording a false contact.
- Strict offline tables use their mean projected area for the Poisson hazard and select post-acceptance orientations proportional to stored area, matching online GR-HSS semantics at finite time steps.
- A singular strict precompute is rejected for multi-neutral runs instead of silently producing mixed pair coverage.
- Strict GR-HSS thermal sampling and impulses use the resolved neutral-geometry mass rather than duplicate environment gas properties.
- Deep collision output separates the event-rate cross section (`sigma_event_m2`) from a true momentum-transfer cross section (`sigma_mt_m2`); GR-HSS leaves the latter as NaN.
- Canonical GR-HSS is rejected by the experimental GPU collision helper; only the explicitly historical `LEGACY-EHSS` helper mode can reach the old CUDA geometry kernel.
- HSS and the interaction-potential model remain numerically isolated from the GR-HSS migration.

## [1.1.2] - 2026-07-22

### Added

- **Optional user annotations**: simulation and IPM HDF5 files can store an optional exact-byte note supplied through configuration, inline CLI text, or a note file under `/metadata/annotations`.

- **Self-describing IPM sample files**: `interaction_potential_precompute` now
  writes structured reproducibility metadata, resolved species/neutral and
  precompute settings, input SHA-256 hashes and embedded inputs, RNG seed
  provenance, and explicit checkpoint/completion state without changing the
  backward-compatible IPM numerical format.

### Fixed

- **`InteractionPotentialModel` runtime performance**: immutable full-CDF sample
  tables are now validated once when loaded instead of being revalidated on
  every ion timestep, which repeatedly rescanned the complete momentum-sample
  payload. Collision statistics now use thread-local accumulation instead of a
  globally serialized mutex.

### Documentation

- Added public documentation for IPM precomputation, metadata, immutable input provenance, checkpoint/resume behavior, and HDF5 inspection.
- Added scientific context and a related software overview covering MOBCAL/MobCal-MPI, IMoS, Collidoscope, CoSIMS, IDSimF, ITSIM, and SIMION.

## [1.1.1] - 2026-07-20

### Fixed

- **Trajectory output scheduling and HDF5 batching**: removed overlapping
  step-based and time-based output triggers that produced adjacent duplicate
  snapshots. Buffer capacity now controls HDF5 flushes only and no longer
  creates extra trajectory samples. This restores one snapshot per configured
  `simulation.write_interval` and avoids pathological one-snapshot HDF5
  appends and oversized trajectory files.

## [1.1.0] - 2026-07-12

### Added

- **Equilibrium-linked reverse reactions**: forward reactions can provide SI
  thermochemistry metadata (`delta_r_H_J_mol`, `delta_r_S_J_molK`) and
  `equilibrium=true`; ICARION auto-generates the reverse channel and evaluates
  the reverse rate at runtime from the linked forward rate and `K_eq(T)`.
- **InteractionPotentialModel collision path**: IPM now uses
  `ipm_samples_file` HDF5 lookup tables with `format=ipm_offline_samples`,
  generated by `interaction_potential_precompute`.
- **Offline collision precompute tools**: EHSS and IPM tools document their
  runtime formats and generate sample tables consumed directly by the runtime
  collision handlers.
- **IPM example samples and validation**: bundled small IPM example tables for
  H3O+ and PentanalH+ in He, plus an IPM validation runner that generates fresh
  samples and checks runtime wiring, finite observables, and sample coverage.
- **TIMS axial ramp model**: `instrument: "TIMS"` now selects an analytical TIMS
  axial field program with `axial_field_initial_*` / `axial_field_final_*`
  profiles, axial gas-flow parsing, an IMS example, and elution validation.
- **Deep collision diagnostics**: `output.deep_analysis` can write per-ion
  collision summaries and optional event samples to `/analysis/deep_collision`.

### Changed

- Disabled reactions no longer trigger global reaction database fallback
  loading; configs with `physics.enable_reactions=false` run without validating
  or reporting unrelated reaction database warnings.
- Collision subcycling can split stochastic collision handling into smaller
  substeps for high-rate regimes; this improves multi-collision sampling but
  remains an approximation unless the base timestep is chosen small enough.

## [1.0.1] - 2026-06-08

### Fixed

- **EHSS mixture-path collision rate** (`EHSSCollisionHandler`): multi-component gas
  configs incorrectly used the bulk relative velocity `|v_ion − v_drift|` (≈ 0 for cold
  ions) instead of a thermally-sampled per-component velocity, severely underestimating
  the EHSS collision rate.  Each neutral velocity is now sampled from the
  Maxwell-Boltzmann distribution and reused consistently for rate selection and momentum
  transfer.

- **EHSS first-hit atom selection** (`CollisionKernels::detect_atom_collision`): when
  multiple overlapping atoms intersect the collision trajectory the first atom in array
  order was returned instead of the geometrically earliest contact (smallest `s_hit`).
  This biased the contact normal and momentum-transfer cosine distribution.  The fix
  iterates all atoms and selects the one with the smallest `s_hit`.

## [1.0.0] - 2026-05-09

- Initial v1.0.0 release tag.
- Stable JSON configuration schema (SSOT) with validation.
- Reproducible HDF5 output (version, git hash, build flags, RNG seed).
- Instruments: IMS, RF quadrupole, Orbitrap, TOF, LQIT, FT-ICR.
- Physics: HSS/EHSS/Langevin/HardSphere collisions; Arrhenius reactions; space-charge models (direct/grid/GPU experimental).
- Integrators: RK4, RK45, Boris (GPU backend experimental).
- Validation suite shipped in-repo with scripts/results/figures.
- Documentation: architecture, CLI usage, config schema, validation report.

[1.1.3]: https://github.com/ICARION-Project/ICARION/releases/tag/v1.1.3
[1.1.2]: https://github.com/ICARION-Project/ICARION/releases/tag/v1.1.2
[1.1.1]: https://github.com/ICARION-Project/ICARION/releases/tag/v1.1.1
[1.1.0]: https://github.com/ICARION-Project/ICARION/releases/tag/v1.1.0
[1.0.1]: https://github.com/ICARION-Project/ICARION/releases/tag/v1.0.1
[1.0.0]: https://github.com/ICARION-Project/ICARION/releases/tag/v1.0.0
