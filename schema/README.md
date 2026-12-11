# Configuration schemas

The schemas describe JSON structure, types, ranges and recognized input names.
They help detect mistakes before a calculation. They do not supply defaults to the
C++ executable, open field files, select a physical model or establish numerical
accuracy. Use them together with the actual configuration loader and setup path.
The [configuration tutorial](../rtd/configuration.md) guides construction of a run;
the [technical reference](../docs/CONFIG_GUIDE.md) documents runtime defaults,
precedence and restrictions.

## Available schemas

| File | Purpose |
| --- | --- |
| `icarion-config.schema.json` | Main trajectory configuration and preprocessing jobs |
| `simulation.schema.json` | Time, execution requests, numerical-safety input and reserved controls |
| `physics.schema.json` | Collision selection, OU, reactions, space charge and GR-HSS inputs |
| `output.schema.json` | Trajectory modes, embedding and diagnostic controls |
| `domain.schema.json` | Instrument region and its nested sections |
| `geometry.schema.json` | Cylindrical, TOF and Orbitrap dimensions |
| `environment.schema.json` | Gas pressure, temperature, flow, mixtures and reservoir flags |
| `fields.schema.json` | Analytical fields, dipolar axes and external/native field terms |
| `waveform.schema.json` | Eight waveform families, values/references and libraries |
| `boundary.schema.json` | Boundary input names, including reflection names rejected at runtime |
| `ions.schema.json` | Generated species distributions, birth times or a cloud path |
| `species.schema.json` | Species database; this is a separate document from the main configuration |
| `reactions.schema.json` | Reaction database and thermochemical metadata |
| `gr-hss-neutral-geometries.schema.json` | Molecular-neutral rigid-site manifests |
| `fieldsolver.schema.json` | Standalone FieldSolver problem, including its mesh/geometry, boundaries, numerics and outputs |
| `fieldsolver-geometry-build.schema.json` | Geometry construction objects, operations and physical-group assignments |
| `metadata.schema.json` | Inline note or note-file selection |
| `common-types.schema.json` | Shared vectors, quantities and selector definitions |

Most schemas declare Draft 2020-12. Ions, species and reactions retain Draft-07.
The main trajectory and FieldSolver schema IDs use v1.2; unchanged component IDs
retain their earlier versions. IDs are reference identifiers, not a statement that
all described options have been physically qualified. Local references and the
repository validator's store allow this mixed version set to resolve without
fetching schemas from the network.

## Trajectory and FieldSolver validation

From the repository root, with the Python `jsonschema` dependency installed:

```bash
python3 schema/validator.py /path/to/simulation.json
python3 schema/validator.py --verbose examples/ims/ims_basic.json
python3 schema/validator.py first.json second.json
python3 schema/validator.py examples/fieldsolver/rotational_segmented.json
```

The positional arguments are input documents. Do not pass a schema filename as a
positional argument to choose a schema. `--schema-dir` selects the directory of
this complete schema set, not an arbitrary single schema.

The checker recognizes main trajectory documents, supported standalone FieldSolver
forms and standalone JSON ion clouds. Ion clouds use a dedicated structural check,
not a claim that the file is a trajectory restart. The checker recursively removes
keys beginning with `_` before checking. This does not make JSON `//` comments or
trailing syntax valid in the Python parser. Prefer portable strict JSON.

The Python API is available from the repository root:

```python
from pathlib import Path
import sys
sys.path.insert(0, "schema")
from validator import IcarionConfigValidator
checker = IcarionConfigValidator(Path("schema"))
valid, errors = checker.validate_file(Path("simulation.json"))
```

## Species and reaction databases

The repository command-line checker does not autodetect these two database formats.
Select their schema explicitly through the Python library, for example:

```python
import json
from pathlib import Path
from jsonschema.validators import validator_for
schema = json.loads(Path("schema/species.schema.json").read_text())
instance = json.loads(Path("species.json").read_text())
validator_for(schema)(schema).validate(instance)
```

Use `reactions.schema.json` and the reaction file for the corresponding check.
These database schemas do not contain external references. The example uses the
draft declared by the selected schema. An application validating other component
schemas must also provide local reference resolution; use the repository checker
for complete trajectory/FieldSolver documents.

A species-schema `patternProperties` rule checks matching species keys. The
species dictionary currently does not close unmatched keys, so an unusual key
can escape those entry checks. Use conventional ASCII IDs consistently and verify
the actual loader. A schema pass is not proof that every database entry is valid.

## Runtime validation and known differences

After schema validation, run the executable's dry run:

```bash
./build/src/icarion_main --dry-run /path/to/simulation.json
```

It loads the configuration and databases, applies supported normal CLI overrides
and checks typed restrictions. It returns before ion generation, field loading,
precomputation-table setup, the FieldSolver preprocessing solve and integration.
Missing or incompatible physical artifacts and later combination checks can still
fail in a real run. `--validate-config` includes database selections but returns
before other normal CLI overrides. A short actual simulation is needed after these
checks.

| Difference | Actual behavior to use |
| --- | --- |
| Schema `default` annotations | Not inserted by the validator; the loader's defaults apply |
| Domain identity | The schema does not require `name`; the runtime loader does |
| Required `ions` | Not required by the master schema, but a normal trajectory run needs a generated species list or JSON cloud |
| Selector spelling | Schema enums are explicit strings; some C++ instrument/collision aliases are case-insensitive, while the production global integrator factory requires `RK4`, `RK45` or `Boris` |
| `rk45_settings` | Only `dt_min` is wired to production; remaining properties are reserved, including their annotated tolerances |
| `rk45_settings.dt_min` | The schema's explicit value must be positive, although the omitted default and direct `rk45_min_step_s: 0` disable the absolute floor |
| Continuation fields | Parsed but no production HDF5 restart/automatic continuation path is dispatched |
| `geometry.end_aperture_m` | Runtime default is 0; schema annotation is 0.001 m |
| Species `geometry_file` description | The production geometry reader expects ICARION molecular JSON, not direct XYZ/PDB |
| Neutral geometry availability | A rigid-site resolver's built-in geometry does not extend the public environment's accepted gas list |
| Reflection enum names | Recognized input, rejected for trajectory production |
| FieldArray/native/space-charge requests | Setup enforces file contents, provenance, method and model-combination restrictions beyond schema structure |
| Database path `--set` overrides | Selected before database loading; CLI-relative paths use the working directory, JSON-relative paths the main configuration base |
| Unknown override keys | Warn and are ignored; this is separate from schema checking of JSON |
| LQIT lock and nested safety-policy controls | Parsed compatibility/settings fields do not dispatch the advertised feedback or helper-policy configuration |
| Unknown JSON keys | Many schemas reject them, but C++ behavior varies by section; some keys are ignored |
| Nonpositive `write_interval` | Schema and runtime reject before output-schedule construction; repeated/CLI finalization uses the same runtime validation rule |

Waveform support applies to the specific loaded voltage/frequency, TIMS fraction
and pressure fields, not every numeric setting. A structural waveform pass does
not establish convergence across discontinuities. See
[Fields and waveforms](../rtd/fields-waveforms.md) and
[waveform time integration](../rtd/waveform-time-integration.md).

The accepted FieldSolver problem still passes through its public loader, bridge
and backend before writing an artifact. Cartesian FieldArrays and native artifacts
have different runtime readers. See [FieldSolver](../rtd/fieldsolver.md),
[FieldArray format](../docs/FIELD_ARRAY_FORMAT.md) and
[native FEM format](../docs/NATIVE_FEM_ARTIFACT.md).

Schemas neither enable unsupported physics nor relax the scientific limitations
of collision, space-charge or reaction models. Use the physical-model documents
and validate the intended observable for the actual instrument.
