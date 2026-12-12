# Standalone tools

Tools prepare inputs or inspect existing artifacts; their successful execution does
not establish absolute physical accuracy. Use a complete source checkout for helpers
that are not installed. This page owns tool entry points and availability; the
[collision reference](../docs/COLLISION_MODELS.md) and
[IPM reference](../rtd/ipm-precomputation.md) own model and file semantics.

## Build and availability

Single-config build-tree executables are under `build/src/`, not `build/`.
`ccs_precompute`, `ehss_samples_precompute`, `ehss_offline_precompute` and
`interaction_potential_precompute` are declared in Full and Core builds.
`fieldsolver` is Full-only. Installed executable names are unchanged and the
trajectory program also has an installed `icarion` alias. Building only main does
not build every precompute target.

```bash
cmake --build build --target interaction_potential_precompute --parallel 2
build/src/interaction_potential_precompute --help
```

Some compatibility binaries print usage with nonzero status even for `--help`.
Check the source/parser and output; do not classify a usage-only probe as a scientific
run. Python help is available for the listed argparse helpers. System dependencies
and source/private-install layout are in [packaging](../docs/PACKAGING.md).

## Tool inventory

| Entry point | Inputs and output | Availability / scope |
| --- | --- | --- |
| `ccs_precompute` | Species database and reference gas/CCS -> species JSON with gas-specific CCS maps. | Full/Core executable; HSS or legacy EHSS approximation. |
| `ehss_samples_precompute` | Species geometry -> orientation/projected-area JSON. | Full/Core compatibility executable; not strict GR-HSS version2. |
| `ehss_offline_precompute` | Species/gas geometry sampling -> legacy version1 JSON or HDF5 cross-section/scattering table. | Full/Core compatibility executable; not a current strict GR-HSS table. |
| `interaction_potential_precompute` | Species/molecular/potential inputs and numerical sampling -> IPM HDF5 table/checkpoint; optional deflection CSV. | Full/Core executable; CPU/OpenMP precomputation, potentially expensive. |
| `fieldsolver` | Public field config/geometry/mesh -> requested Cartesian/RZ/native field artifacts. | Full executable; see [FieldSolver](../rtd/fieldsolver.md). |
| `fieldsolver_geometry_build.py` | Geometry recipe + `--mesh-output`, optional `--geometry-output` -> mesh/geometry/manifest. | Full-installed script and `icarion-fieldsolver-geometry-build` alias; Python/Gmsh required. |
| `fieldsolver_replay.py` | Field HDF5 + new `--output-dir` -> verified embedded solve inputs/configuration. | Full-installed script. Expects supported `/fieldsolver_provenance`; not automatic native-artifact or trajectory replay. |
| `convert_field_array_format.py` | Input HDF5, optional output, explicit `--overwrite` -> inspect or convert unversioned Cartesian data to v1. | Source-only Python helper; h5py/NumPy and source validation contract module. It cannot recover missing physical units/geometry. |
| `ehss_samples_sanity.py` | Legacy samples, gas/bin/geometry/plot options -> summaries and optional PNGs. | Source-only Python compatibility helper, not a scientific acceptance gate. |
| `generate_twims_ring_array_example.py` | Ring/phase/mesh/field/trajectory controls -> JSON recipe/configurations. | Source-only Python generator; field maps are produced later by Full preprocessing, not by JSON generation alone. |
| `generate_ipm_example_samples.sh` | Environment-selected binary, species and numerical controls -> generated example tables. | Source-only shell workflow; can launch expensive precomputations. |
| `run_fem_sc_scaling.py` | Benchmark and FieldSolver executables, optional main, new output directory -> repeated timings/fields/energy evidence. | Source-only diagnostic workflow; not a release gate or general scalable-SC validity claim. |
| `benchmark_fem_reaction_compare.py` | Reference/candidate benchmark outputs, explicit tolerances -> field comparison. | Source-only h5py/NumPy diagnostic; defaults belong to that benchmark comparison. |

Strict GR-HSS version-2 serialization/loading is implemented by
`src/core/physics/collisions/GrHssPrecompute.*`, with rigid-site/neutral/parameter
provenance and compatibility checks. The current target graph supplies no dedicated
standalone GR-HSS table generator. Do not rename a legacy EHSS artifact or IPM table
to use it as `gr_hss_precompute_file`. Online rigid-site GR-HSS and its compatible
table path have the scope described in [collision models](../docs/COLLISION_MODELS.md#gr-hss).

## CCS and legacy EHSS interfaces

`ccs_precompute` requires `--input`, `--output`, `--ref-gas`, a positive
`--ref-ccs-A2` and a nonempty `--species` list of comma-separated IDs.
`--model` defaults to HSS and `--n-orientations` to 300. An unrecognized model
name is reset to HSS by this compatibility parser; check the resulting map key.
`--override` permits replacement of existing map entries. Supported built-in gas
radii cover He, Ar, CO2, Ne, N2, O2 and H2O. CCS input/output uses Å²; internal
areas use m². HSS derives an effective radius from the reference area, not an
independent molecular transport calculation.

Successful completion writes the complete species JSON to `--output`, including
when existing maps or a selection with no processable species leave it unchanged.
Input and output failures return a nonzero exit status.

Legacy EHSS mode averages an enclosing projected disk from geometry, rather than
computing the union of projected sites;
missing/unloadable geometry can warn and retain HSS-derived entries under the
legacy key. That behavior is not a strict GR-HSS geometry validation path.
`ehss_samples_precompute` requires input/output/species and defaults to 300
orientations, 8000 samples/orientation and seed12345. It writes quaternion/projected
area samples for its built-in gas radii.

`ehss_offline_precompute` requires input/output/species; defaults are gas He,
1000 orientations, 10000 area samples, 2000 conditional scattering samples and
seed12345. It centers geometry by default. Format can be JSON or HDF5, selected
explicitly or from the output suffix. Its `ehss_offline_samples` version1 data include
orientations, `sigma_eff_m2` and conditional cosine samples. These compatibility
outputs do not satisfy the strict version2 GR-HSS contact/geometry contract.

## Interaction-potential precomputation

Required options are `--input`, `--species`, `--output`. The species database
provides the selected molecular geometry/parameters. Relative geometry is resolved
from that database; auxiliary gas/element files and default resource paths also
need to be available. Run from a suitable source/resource directory or provide
explicit files, especially from a custom installation prefix.

| Setting | Actual defaults / units / limits |
| --- | --- |
| Gas/model | He, `mono`; built-in masses/parameters cover He, Ar, CO2, Ne, N2, O2, H2O where the selected model permits. Diatomic implementation is N2-specific. |
| Potential/parameters | `lj1264`, `sigma_epsilon`, Lorentz–Berthelot `lb`, partial polarization. `exp6` and explicit MMFF/pair alternatives have compatibility rules; `mmff_reij` requires exp6. |
| Velocity grid |32 natural-log relative-speed bins; explicit `--v-min`/`--v-max` are m/s. Default range derives from selected/reference temperature, with 300 K fallback. This is not a temperature-averaged mobility calculation. |
| Orientations |50; `qmc` default, with `random`, `lebedev`, `rqmc` alternatives. Runtime orientation sampling uses the stored table contract; it does not generally consume Lebedev weights. |
| Impact trials |20000 per orientation/velocity cell; uniform disk uses square-root radial sampling. `--impact-grid random|rqmc` defaults to random. Impact/cutoff lengths exposed with `-A` are Å. |
| Correlated sampling |`--common-energy-samples` reuses normalized impact samples across velocity bins. RQMC orientation/impact and CRN require `--gas-model mono`; restrictions also apply to deflection scans. |
| Seed/threads |Omitted seed derives from species/gas; explicit uint64 seed is recorded. Threads0 means runtime default when OpenMP is present. Equal seeds/sampling modes do not establish absolute physical accuracy. |
| Integration controls |Deflection tolerance1e-4, initial b guess20 Å, b growth2, relative b tolerance1e-3, eta-dt0.02, max steps200000, allowed non-asymptotic fraction0.005. These are tool defaults, not universal scientific acceptance settings. |
| Output |HDF5 runtime table by default, full conditional momentum CDF. `--compact-dp-stats` selects a lower-fidelity statistics path. Although help/parser mentions JSON, ordinary JSON table output is not implemented. |

Orientation/impact RQMC uses randomized shifts; independent replicates and convergence
remain needed for uncertainty. Common Random Numbers can reduce comparison noise,
not model bias. Event-rate `sigma_event_m2`, diagnostic momentum-transfer
`sigma_mt_m2` and projected geometric areas are different observables. Do not
substitute one for another or infer mobility accuracy from repeatability.

A command template for generating a normal HDF5 table is:

```bash
build/src/interaction_potential_precompute --input data/species_database_v1.json --species H3O+ --gas He --output /tmp/H3O_He_ipm.h5 --seed 12345
```

This is an expensive generation command, not a bounded smoke check. Follow the
[IPM reference](../rtd/ipm-precomputation.md) for completed-table checks, provenance,
coverage, runtime use and unchanged scientific criteria. The example shell workflow
sets stricter max-step/non-asymptotic controls than the ordinary CLI defaults; do
not loosen those merely to pass validation.

Compact output supports `--checkpoint-cells` and `--resume`; full CDF does not support
periodic checkpoints. Resume checks resolved settings, seed, grids, used input hashes
and annotation compatibility before reusing completed cells. Checkpoint completeness
is distinct from a production success marker. `--stop-after-checkpoint` deliberately
returns 2 after an incomplete checkpoint. JSON/help output, an existing HDF5 file or
exit2 is not a completed production table.

`--note`/`--note-file` attach bounded UTF-8 annotation metadata; they are not physical
parameters. Resume preserves the original annotation and requires any supplied
content to match. See the [IPM metadata reference](../rtd/ipm-precomputation.md#checkpoint-and-resume-workflow)
for exact provenance and resume semantics.

## Geometry and field utilities

Geometry Builder supports its specified primitives, STEP volume/RZ surface import
and Boolean operations using Gmsh/OpenCASCADE. This is mesh preprocessing; arbitrary
CAD contact geometry and curved FEM elements do not follow from a successful import.
Use [the example inventory](../examples/fieldsolver/README.md) for recipe and solve
prerequisites. Generated meshes and maps need their original units, boundary labels
and scientific provenance.

The TWIMS generator defaults to 40 rings/8 phases and writes configurations for later
field preparation and a collisional trajectory. Help exposes dimensions, field and
sampling controls. The finite-ring workflow is not calibrated quantitative TWIMS
transport validation. Conversion/replay helpers likewise preserve stated formats;
they do not convert incompatible native/coefficient/trajectory artifacts into an
equivalent physical calculation.

Only Geometry Builder and FieldSolver replay Python scripts are installed by the
current Full runtime rules. The other Python/shell helpers need a source checkout.
Runtime packages can omit generated example HDF5 files and unshipped molecular
artifacts. Check [installed contents](../docs/PACKAGING.md#installed-contents) before
using a source-tree command with an installed prefix.
