# Experimental response of conducting electrodes to an ion cloud

Free-space Coulomb forces describe interactions between ions without conducting
boundaries. Fixed-potential electrodes also redistribute surface charge in response
to the cloud. The resulting additional field changes each ion's force, including
its interaction with its own induced electrode charge.

This example couples direct ion-ion forces to that electrode response in a grounded
unit cube. Here “reaction” means the electrostatic reaction field, not chemical
species conversion. The calculation is an experimental small-ensemble reference;
it is not a general self-consistent Poisson capability or a validated instrument model.

## Physical and numerical model

The incremental potential is split into analytic Coulomb and harmonic reaction
parts. The reaction boundary values cancel the Coulomb potential on fixed
Dirichlet electrodes, making the total incremental potential zero there. Applied
electrode potentials remain in the external field. Thus homogeneous *incremental*
boundary conditions do not require a separate applied-field calculation to have
all electrode voltages zero; the supplied example happens to ground them all.

The model sums unsoftened Coulomb interactions over distinct pairs. It excludes
the singular free-space self term, retains each ion's induced self-response and
rejects coincident distinct point particles. Its force is the negative derivative
of the discrete induced energy, including the dependence on moving source charges.
An adjoint solve supplies that contribution; sampling only a target gradient would
not implement the same force. See the [accepted model description](../../../rtd/space-charge.md#experimental-electrode-response).

The supported response mesh is imported, straight-sided **P1**, homogeneous vacuum
with complete fixed Dirichlet coverage. It requires Full, one transport domain,
RK4 or RK45 and explicit provenance-bearing Cartesian FieldArray inputs. The
reference geometry/mesh and runtime field provenance must agree. Space-charge
fields refresh at the integration stages. P2 response, floating response boundaries,
dielectrics, GPU/Boris coupling and arbitrary multi-domain coupling are unsupported.
The general [P2 recommendation for applied fields](../../../rtd/fieldsolver-p2.md)
does not extend this P1-only experimental response model.

## Supplied calculation and inputs

`simulation.json` generates the cube using
`../geometry_build/unit_cube_occ.json`, then solves `fieldsolver.json` for its
zero applied field. Eight H3O+ ions start as a small Gaussian cloud around
(0.5,0.5,0.4) m with thermal velocities at 300 K. RK4 uses a 1 ns base timestep
for 100 ns. Chemical reactions and ion-gas collisions are disabled; the positive
N2 pressure is environment metadata. The transport cylinder lies inside the cube.
The metre-scale geometry makes the electrode response small and does not test
instrument-scale accuracy.

Use a Full CPU build and the Geometry Builder's Gmsh/jsonschema dependencies.
From the source root:

```bash
build/src/icarion_main examples/fieldsolver/fem_reaction/simulation.json --dry-run
build/src/icarion_main examples/fieldsolver/fem_reaction/simulation.json
```

Paths are config-relative. Outputs are beside the inputs in `results/`:
`mesh.msh`, `geometry.json`, `field.h5`, `trajectories.h5` and its adjacent
configuration snapshot. Rerunning uses the same paths; copy the resource/project
layout to a writable destination when preserving a run or using installed examples.
Core-only rejects this model. Dry-run checks the plan; actual construction checks
provenance and mesh coverage.

## Energy and output

`output.space_charge_energy` is enabled. Saved full trajectories include:

| Dataset under `/trajectory` | Meaning, in joules unless stated |
| --- | --- |
| `sc_energy_kinetic_J` | Sum of m*v²/2 for active, born ions |
| `sc_energy_pair_J` | Sum over distinct pairs i<j of k*q_i*q_j/r_ij |
| `sc_energy_induced_J` | Half the sum q_i*phi_reaction(x_i), including induced self-response |
| `kinetic_plus_sc_energy_J` | Sum of those three terms |
| `sc_energy_active_particles` | Number of included active, born particles |

The sum is **not general total system energy**. It excludes applied-field,
collision and chemical-reaction energy. Births and losses change the included
population. The force identifier `p1_reaction_energy_gradient_adjoint_v1` distinguishes
the current energy-gradient law from older target-gradient outputs.

`/metadata/config` records the selected model, energy contract and lack of SC field
snapshots. `/space_charge_provenance` preserves the reference inputs; `field.h5`
is the static applied field, not a time series of the evolving SC field. Retain
external inputs and check [HDF5 completion](../../../rtd/output-files.md#check-completion-before-analysis).
Ordinary reaction summary metadata does not describe the electrode response.

There is no dedicated SC-energy plotting CLI. Inspect these named datasets with
h5py or another reader after checking the population and time alignment.
`analysis/spacecharge_diagnostics.py` plots cloud centroids and widths, not pair
or induced energy. A cloud-size change alone cannot identify the electrode force.

## Computational cost and limitations

Direct pair summation costs O(N²) per refresh. The electrode response adds FEM
linear solves, including the adjoint, at each requested stage; the mesh can be
reused, but the boundary data depend on current charges. Energy recording adds a
response solve and pair sum per saved snapshot. Disable only this optional
recording with `--set output.space_charge_energy=false` when it is not needed.

Before interpreting electrode effects, refine the mesh and trajectory timestep,
check solver tolerances and use independent image-force/electrode benchmarks.
P1 gradients can change across faces. Finite stage refresh and a visually smooth
cloud do not prove energy conservation or quantitative space-charge transport.
The small grounded-box example is not evidence for arbitrary Poisson sources,
interfaces or general coupling. Preserve the [model restrictions and diagnostic
definitions](../../../rtd/space-charge.md#optional-fem-energy-diagnostics).
