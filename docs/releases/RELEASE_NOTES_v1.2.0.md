# ICARION v1.2.0 Release Notes

Status: unreleased; publication date not yet assigned.

ICARION v1.2.0 adds tools to construct electrode geometries, calculate electrostatic fields and use the resulting fields in ion trajectory simulations. It also extends the space-charge models and includes the IPM and GR-HSS changes released in v1.1.4 and v1.1.5.

## Geometry and electrostatic fields

The Geometry Builder creates Gmsh meshes from geometric primitives, Boolean operations and supported STEP inputs. A geometry manifest identifies the physical groups used to assign electrical boundary conditions. Local refinement regions can be specified independently of the electrode geometry.

Three electrostatic solvers are available:

- `rotational_symmetric_fd`: finite differences for axisymmetric geometries.
- `rotational_symmetric_fem`: finite elements for axisymmetric geometries.
- `fem_tet`: three-dimensional finite elements using linear (P1) or quadratic (P2) basis functions for the potential.

The tetrahedral solver supports Dirichlet and nonzero Neumann boundary conditions and floating conductors with prescribed net charge. Each floating conductor needs a distinct physical group. The boundary conditions must fix the overall potential reference. Imported solver meshes use supported ASCII Gmsh 2.x tetrahedral and triangle data.

P1 approximates the potential linearly within each tetrahedron. P2 also uses values at the edge midpoints to approximate the potential quadratically. Both use straight tetrahedra. Curved elements, P3 basis functions and adaptive mesh refinement are not implemented. For complex electrode geometries, we strongly recommend P2. It improves the approximation of the potential but does not introduce curved mesh surfaces. Accuracy for a particular instrument requires convergence tests with respect to the mesh, output grid (if used) and trajectory timestep.

The solvers calculate electrostatic fields in vacuum with a uniform permittivity. They do not model dielectric materials or full-wave RF propagation. DC and RF fields can be combined when propagation delays and magnetic induction can be neglected (the electroquasistatic approximation).

## Field data and trajectory integration

A solution can be sampled onto several Cartesian grids. FieldArray v1 (`1.0.0`) stores the axes, electric potential, field components, validity mask, units and provenance. The rotational solvers can also export native RZ diagnostics. In a trajectory simulation, several FieldArrays can be combined and scaled according to the configuration.

Two interpolation methods are available for Cartesian data. `stored_field` interpolates the field components separately and is not generally conservative. `trilinear_phi_gradient` evaluates the negative gradient of the trilinearly interpolated potential. For a FEM-derived map, both require adequate resolution of the original mesh and the Cartesian grid. Trajectory accuracy also depends on the integration timestep.

The native tetrahedral format allows direct evaluation of the P1 or P2 potential and its gradient without resampling onto a Cartesian grid. Native evaluation requires a full build and is restricted to the analytical geometry and single CPU RK4 absorbing cylindrical domain described in [Native tetrahedral field artifacts](../NATIVE_FEM_ARTIFACT.md). Space charge, reactions and spatial TWIMS transformations are excluded in this configuration. Native evaluation is not an automatic fallback for Cartesian interpolation failures.

For rotational embedded conductors, Cartesian cells intersecting the conductor extents are masked. This conservative procedure may also exclude nearby vacuum regions. The grid must therefore leave sufficient clearance along the intended trajectories. A validity mask does not establish where an ion contacts an electrode. General contact detection for arbitrary STEP geometries and the correspondence between curved physical surfaces and straight mesh facets remain limitations.

### Absorption at numerical field boundaries

`outside_grid_policy` defaults to `error`. The explicit `zero` policy returns zero electric field outside the grid, but not for invalid or nonfinite data.

For supported Cartesian FieldArray simulations, `outside_grid_policy: "absorb"` removes individual ions when an RK4 electric-field evaluation, including the calculated endpoint, is outside the grid (`OutsideGrid`) or requires an invalid interpolation stencil (`InvalidMask`). Other ions continue. An ion that starts a step outside the supported field region causes an error. Invalid coordinates, corrupt field data and unrelated numerical failures also remain errors.

The recorded position and velocity are those of the last accepted step. The death time is the start of the rejected step. A rejected RK4 query does not prove that the continuous trajectory crossed a physical surface. The crossing is not localized, and the reported time and position depend on the timestep. `/ions/field_boundary_status` records 1 for `OutsideGrid` and 2 for an invalid stencil (`InvalidMask`). Code 0 means no numerical field-boundary termination was recorded; it does not identify physical contact.

This policy requires one absorbing domain other than TWIMS, integrated with CPU RK4. It excludes space charge, reactions, GPU integration, native tetrahedral or ring field providers. Ions use the individual integration path, which disables the RK4 batch path and can increase runtime. OpenMP may still be enabled. Each attempted step that reaches the endpoint requires one additional electric-field evaluation. The other policies retain their existing evaluation count and batch behavior.

### Integration and collisions

The integrator shortens the final step to reach `total_time_s` without overshooting. This includes fractional final steps in fixed and adaptive integration. RK45 permits up to 32 attempts per step when the field gradient changes abruptly. Its error tolerances and minimum-step acceptance rules are unchanged.

Friction with Ornstein-Uhlenbeck noise uses one local mobility-derived velocity update for damping and noise, including gas flow and species properties. An additional damping force is not applied. HSD/Langevin requests are rejected because a supported relaxation law and force implementation are not available.

For a single absorbing TWIMS cylinder, CPU RK4 can estimate the time and position of supported boundary events within a step. This configuration excludes shared space charge, reactions, GPU execution and transfer to another domain. Detector times obtained by interpolation between stored states depend on the sampling interval. Quantitative convergence of driven stochastic TWIMS transport has not been established.

The v1.1.4 offline IPM tool adds optional randomized quasi-Monte Carlo sampling and Common Random Numbers across velocity bins for monoatomic gases. Correlating the sampling errors across bins can improve the resolution of the shape of an energy-dependent curve. It does not establish greater absolute accuracy. The default sampling is unchanged. Checkpoints require matching inputs and sampling settings.

The v1.1.5 online GR-HSS correction randomizes the rotation of the contact geometry around the direction of the incoming relative velocity. It restores rotational invariance and changes the online random-number sequence. Precomputed GR-HSS and HSS are unaffected by this correction.

Waveform-valued `DC.EN_Td` is converted to an axial-voltage waveform for a fixed
gas density and evaluated at integration stages. An explicit `DC.axial_V`
takes precedence. A reduced-field waveform combined with varying pressure is
rejected unless explicit axial voltage overrides it. Analytical RF confinement
now uses the configured RF phase; zero-phase calculations retain their numerical
behavior. See [Fields and waveforms](../../rtd/fields-waveforms.md).

Production reflection boundaries are not supported. Requests for specular,
diffuse or thermal reflection are rejected explicitly during validation and
before propagation. Use the supported absorbing boundaries and domain transfer
rules described in [Boundary conditions](../../rtd/boundary-conditions.md).

## Space charge

The CPU grid model adds the electric field of the ions using zero correction potential at the grid boundary. It checks solver convergence and updates this correction during integration. The applied electrode fields are supplied separately.

The experimental `fem_reaction` model calculates how fixed-potential electrodes
respond to the ions, alongside the direct Coulomb interactions between ions.
This allows the electrode response to influence ion motion. It requires a P1
mesh in a single domain and checks that the mesh and electrode definitions
match the applied FieldArrays. Floating and Neumann electrodes, P2 meshes and
multi-domain coupling are not supported. The mathematical method and its
limits are described in [Space charge](../../rtd/space-charge.md). Curved
Orbitrap grid masks, dynamic space-charge field snapshots and validated GPU
space charge are also unavailable.

The optional `output.space_charge_energy` records kinetic energy, direct ion-pair energy and energy from the electrode response at accepted states. Their sum excludes applied fields, collisions and chemical reactions. Ions scheduled to enter the simulation are introduced at step endpoints. In this model, absorption is recorded at a detected accepted endpoint; the time of impact within a step is not calculated. Direct pair sums scale as O(N²); no general performance guarantee is made for 10,000–100,000 ions.

Transport accuracy for large ion populations requires further testing with well-defined wall and end conditions. Selecting a model and passing its numerical checks alone does not establish that accuracy. See [Space charge](../../rtd/space-charge.md) for the supported models and limitations.

## Configuration and output compatibility

Electrical boundary conditions must be specified in a nonempty `fieldsolver.boundaries` array in the solve configuration. Move electrical conditions from older geometry files to this array without changing the corresponding physical-group identifiers. FEM relative tolerance must be greater than zero and less than one; relaxation must be greater than zero and less than two. Invalid values are rejected. The FD tolerance controls the mean absolute potential update in volts. The maximum discrete PDE residual is reported separately in V/m². The output distinguishes measured convergence diagnostics from requested solver settings.

FieldArray files are no longer embedded in trajectory HDF5 by default. The trajectory file stores the path, size, SHA-256 hash and available format metadata. Keep the referenced files to reproduce the simulation. The trajectory output remains readable without them. To retain the previous embedding behavior, use `"output": {"embed_field_arrays": true}`. Embedding remains subject to `ICARION_HDF5_MAX_EMBED_BYTES`; payloads that exceed the limit are marked `skipped_size_limit`. Disabled field embedding is marked `disabled_by_config`. Configuration, species and reaction embedding is unchanged. For example, embedding a 1.8 GB field adds about 1.8 GB to a trajectory file even if the trajectories occupy only 6 MB.

Use `path_base: "config"` to resolve field and output paths relative to the configuration file. Without this option, these paths remain relative to the working directory. The `examples/fieldsolver/end_to_end` project illustrates geometry construction, field solving and trajectory integration from one simulation configuration. Field HDF5 stores the effective configuration and mesh with their hashes. `tools/fieldsolver_replay.py` extracts a standalone configuration for a separate field solve. The external-field preflight tool checks file hashes and replacement paths when a project is moved. A separate simulation run is still required.

Reaction summaries identify the rate model, reaction order and base-rate units.
Legacy two-body rate fields use the documented NaN/0 sentinels where they do not
apply. Readers that assume finite legacy rates must handle these cases; see the
[HDF5 output contract](../HDF5_OUTPUT_STRUCTURE.md). The contract version is
independent of the software release version.

JSON diagnostic logging preserves decoded message content while escaping quotes,
backslashes and control characters. Direct console prints can still accompany
logger records; diagnostic logs do not replace scientific HDF5 data or provide a
complete event history. See [JSON logging](../JSON_LOGGING.md). CPU reaction
statistics support concurrent OpenMP accumulation; the experimental CUDA batch
reaction-statistics omission remains.

## Build and computing resources

The C++ implementation requires C++20. FieldSolver and the corresponding Runtime calculations are intended to run on the CPU. GPU helpers remain experimental and do not implement this FieldSolver. Strict GR-HSS uses the CPU reference implementation.

P2 adds unknown potential values at edge midpoints, which increases memory and computation time. Memory use depends on the number of vertices, edges and nonzero matrix entries. Set `maximum_dofs` and `maximum_matrix_bytes` to reject problems that exceed the configured size estimates. These limits do not bound every allocation or guarantee the peak memory use of a solve.

The repository contains Linux and native Windows/MSVC build workflows and checks for extracted distribution packages, portable workflows and FEM reaction examples. These checks are part of the pending final acceptance campaign. Installation on a clean Windows machine without the required Python dependencies has not been demonstrated.

## Validation and scientific scope

FieldSolver tests cover analytical parallel-plate, coaxial and spherical-capacitor fields; comparisons among rotational and three-dimensional backends; Neumann and floating-charge conditions; field superposition; mesh and grid refinement; independent scikit-fem P2 calculations; and ion trajectories. External Elmer comparisons use matching and separately generated meshes. Both mesh families use Gmsh/OCC and do not provide independent CAD geometry models.

Space-charge tests include image forces, convergence of signed particle clouds and coupled RK4/RK45 calculations. Short tests of energy conservation and force convergence do not establish trajectory accuracy at instrument scales.

The documented HSS algorithm includes finite-step sampling, collision kinematics and subcycling. Quantitative transport requires configuration-specific timestep, collision-resolution and statistical convergence tests for the observables of interest. Convergence of the investigated driven HSS transport has not been established. In the tested drift benchmark, comparison with a smaller-timestep single-event reference supports only the stated observations of median arrival time and active fraction. It does not establish agreement in mean energy.

The complete v1.2 release validation is pending. Earlier results apply to the configurations and software versions for which they were obtained. See [Validation and tests](../../rtd/validation.md) for the tests and their scope, and [the scientific claim policy](https://github.com/ICARION-Project/ICARION/blob/main/validation/config/scientific_claim_policy.json) for the formal limits on quantitative claims.

## Further documentation

- [FieldSolver manual](../../rtd/fieldsolver.md)
- [P2 method and resource guidance](../../rtd/fieldsolver-p2.md)
- [FieldArray HDF5 specification](../FIELD_ARRAY_FORMAT.md)
- [Native tetrahedral field format](../NATIVE_FEM_ARTIFACT.md)
- [Space-charge models](../../rtd/space-charge.md)
