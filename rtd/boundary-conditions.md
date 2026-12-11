# Boundary conditions

ICARION uses three different kinds of boundary: the edge of a trajectory domain,
the limit of available numerical field data, and an electrical boundary in a
field calculation. A field lookup failure does not establish that an ion has
hit metal.

## Trajectory-domain boundaries

Each domain can contain a `boundary` block:

```json
"boundary": {
  "type": "Absorption"
}
```

`Absorption` is the configuration default. In the general CPU simulation path,
an ion outside all domains is deactivated. Its death time is the time of the
accepted endpoint where the loss was detected, rather than a continuously
localized wall-impact time. An ion starting outside every domain is deactivated
before integration. Transfer to another domain is considered before general
endpoint loss; see [Multi-domain simulations](multi-domain.md).

The parser also accepts the following names and aliases:

| Canonical name | Alias | Current production behavior |
| --- | --- | --- |
| `Absorption` | `absorption` | Escaping ions are removed, subject to domain transfer. |
| `SpecularReflection` | `specular` | Rejected by production configuration validation. |
| `DiffuseReflection` | `diffuse` | Rejected by production configuration validation. |
| `ThermalReflection` | `thermal` | Rejected by production configuration validation. |

Trajectory simulations support absorbing boundaries and the supported domain
transfer rules. Specular, diffuse and thermal reflection are unsupported;
configurations requesting them are rejected during validation and before
propagation. The recognized selector names and aliases remain available for
explicit compatibility errors.

## Supported localization within a step

A separate CPU RK4 path refines boundary events for a single absorbing TWIMS
cylinder, or a supported native conductor geometry. It excludes space charge,
reactions, GPU propagation and domain transfer. Accepted elapsed time up to a
localized contact is passed to the existing collision handling. This does not
establish convergence of driven stochastic TWIMS transport.

Native tetrahedral and ring/RZ providers supply their own supported analytical
conductor geometry. Contact is found by a geometry operation; unavailable field
samples remain errors. The final native tetrahedral contact segment must have
continuous numerical mesh support. Curved geometric elements and general
contact with arbitrary STEP surfaces are not supported. See the
[native tetrahedral specification](../docs/NATIVE_FEM_ARTIFACT.md) and
[ring/RZ restrictions](fields-waveforms.md#ring-aligned-native-rz-fields).

These localized events differ from the ordinary endpoint loss and from the
numerical field-domain absorption described next.

## Numerical field boundaries

For configured CPU FieldArray terms, `outside_grid_policy` defaults to `error`,
including terms that load unversioned legacy files. The file's format does not
select the policy. State a policy explicitly when preparing a calculation:

```json
"fields": {
  "field_array_terms": [
    {
      "file": "examples/field_arrays/dc_axial_unit.h5",
      "scale_type": "Constant",
      "constant_V": 1.0,
      "outside_grid_policy": "error"
    }
  ]
}
```

The field file must exist; the example generator creates this example artifact.

| Policy | Consequence |
| --- | --- |
| `error` | An unsupported field query stops the calculation with an error. It helps expose insufficient field coverage. |
| `zero` | An `OutsideGrid` query contributes zero from that term. Other terms and analytical fields can still contribute. Mask errors and invalid data remain errors. |
| `absorb` | An eligible `OutsideGrid` or `InvalidMask` query during RK4 removes that ion; other ions continue. The supported configuration is restricted as described below. |

Assuming zero field outside a numerical map does not model an electrode or
establish a field-free physical region. It can produce physically inappropriate
ballistic motion, artificial changes in acceleration or misleading transmission.
Use `zero` only when that continuation is justified by the physical model.

Cartesian `absorb` requires one absorbing domain other than TWIMS, using CPU
RK4 without reactions, space charge, GPU propagation, native tetrahedral or
ring providers. The calculated RK4 endpoint is checked before commitment as
well as the intermediate stages. The ion retains its last accepted position
and velocity, with death time at the start of the rejected step. The crossing
is not localized; state and time depend on the timestep. Invalid starting
positions, corrupt data and unrelated numerical failures remain errors.

`InvalidMask` concerns the required interpolation stencil, which can be invalid
at a physical vacuum position near an electrode. It is not a contact
classification. The [FieldArray specification](../docs/FIELD_ARRAY_FORMAT.md#boundary-policies)
defines statuses, output codes and performance implications.

The experimental CUDA sampling helper has its own hard-coded zero return
outside its texture bounds; it does not implement these CPU term policies.
The older snapshot helper clamps to its grid edge. Neither helper establishes
a legacy JSON default of `zero`. The supported v1.2 FieldSolver trajectory
workflow uses the CPU configuration described above.

## Output interpretation

`/ions/death_time_s` records termination time, with -1 when no termination was
recorded. `/ions/field_boundary_status` uses 0 for no numerical field-boundary
termination, 1 for `OutsideGrid` and 2 for an invalid stencil (`InvalidMask`).
Code 0 does not distinguish an active ion from physical or domain absorption.
Stored samples alone do not provide a complete physical collision history.
See [Output files](output-files.md).

## Electrical FieldSolver boundaries

Electrical boundary conditions determine the field solution; they do not set
the trajectory loss rule.

| Type | Required value | Meaning |
| --- | --- | --- |
| `dirichlet` | `potential_V` | Prescribed conductor potential |
| `neumann` | `normal_dphi_dn_V_per_m` | Outward normal derivative of potential; outward normal E has the opposite sign |
| `floating_potential` | `constraint: {"kind": "net_charge_C", "value": ...}` | Equipotential conductor with prescribed net charge |

Tetrahedral FEM requires at least one Dirichlet boundary to fix the potential
reference. Unassigned tetrahedral faces retain the natural zero-Neumann
condition. Rotational surface partitions must provide their required complete
coverage. See [FieldSolver boundary conditions](fieldsolver.md#boundary-conditions).
