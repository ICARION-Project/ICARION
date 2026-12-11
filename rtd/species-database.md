# Species database

The species database connects an identifier such as `H3O+` to its physical
properties. Ion initialization and reaction channels use this identifier exactly,
including spelling and case. The optional `name` is a label, not an identifier.
Species files contain JSON and are selected with top-level `species_database` in
the [simulation configuration](configuration.md).

## Small species database

Save the following as `species.json` beside the complete configuration on the
[configuration page](configuration.md#start-from-a-complete-example):

```json
{
  "species": {
    "H3O+": {
      "mass_amu": 19.02,
      "charge": 1,
      "mobility_cm2Vs": 24.1,
      "CCS_A2": 24.9
    }
  }
}
```

These mobility and area values illustrate input syntax. Their use for a particular
gas and transport measurement needs appropriate reference data and validation.
Mass and integer charge are required for every species; mobility, area and geometry
are required only by the selected physical model. A neutral entry uses `charge: 0`.
The loader warns when an ion has neither mobility nor generic CCS, but that warning
does not establish whether the selected model has sufficient data.

## Properties, units and model use

| Key | Input unit or format | Meaning and use |
| --- | --- | --- |
| `mass_amu` | Atomic mass units, positive | Particle mass; converted using `AMU_TO_KG` |
| `charge` | Integer elementary charges | Signed charge state; multiplied by the elementary charge |
| `mobility_cm2Vs` | cm²/(V s) | Reduced mobility for Friction and its OU coupling; multiplied by `1e-4` for SI |
| `CCS_A2` | Å² | Generic area copied into the particle; HSS fallback and mixture mobility estimates; multiplied by `1e-20` |
| `CCS_HSS` | Object mapping gas IDs to Å² | Gas-specific HSS event areas; also used in the mixture mobility heuristic |
| `CCS_reference_gas` | Gas ID string | Reference for HSS conversion between effective gas radii when a target area is absent |
| `CCS_model` | Model label | Provenance label; does not select the runtime collision model |
| `polarizability_A3` | Å³ | Polarizability volume, converted by `1e-30`; not a general override of the runtime's built-in gas properties |
| `geometry_file` | Molecular JSON file | Required ion geometry for strict GR-HSS, including when a precomputed GR-HSS table is used |
| `gr_hss_precompute_file` | Version-2 GR-HSS JSON table | Optional compatible table for one ion–neutral pair |
| `ipm_samples_file` | IPM HDF5 table | Required table for InteractionPotentialModel |
| `CCS_EHSS` | Gas-to-area map, Å² | Retained legacy data; not consumed by strict GR-HSS |
| `EHSS_samples_file`, `EHSS_offline_samples_file` | Legacy file paths | Retained compatibility fields; not strict GR-HSS inputs |
| `name`, `ccs_method` | Strings | Human-readable name and provenance |
| `reference_temperature_K`, `reference_pressure_Pa` | K, Pa | Reference-condition metadata; not temperature-dependent property tables |

Missing optional properties are not measurements of zero. For single-gas Friction,
a missing positive mobility gives no drag; OU requires a positive local relaxation
rate and fails if it cannot be obtained. For HSS, the handler uses its resolved area
or, in the single-gas path, produces no event for a nonpositive area. Supply the
intended inputs explicitly. Reactions replace a particle's mass, charge, generic
CCS and mobility with the product entry, so product properties also matter for
subsequent transport.

The parser does not load a free-form `note` property into the species object.
Keep unsupported annotations in an accompanying description, or use the main
configuration's supported `metadata` note. The schema is stricter than the C++
loader for several optional values and identifier patterns; validate both the
file structure and its physical use.

## Mobility and temperature

Friction converts the input reduced mobility using the implemented convention

```text
K = mobility_cm2Vs * 1e-4 * (N0/N) * sqrt(273.15 K/max(T,1 K)),
N0 = 2.6867811e25 m^-3,          gamma = |q|/(m*K).
```

The optional reference-temperature and reference-pressure fields do not change
this law. They do not supply a measured high-field mobility function or a
CCS-versus-temperature curve. The runtime HSS area is constant for a selected
pair. IPM can vary its sampled scattering with relative speed through its table.
These are separate model assumptions; see [Collision models](collision-models.md).

## Gas-specific areas and cross-section meaning

A gas-specific entry is supplied as follows. This is a complete species database,
not a complete simulation configuration:

```json
{
  "species": {
    "H3O+": {
      "mass_amu": 19.02,
      "charge": 1,
      "CCS_A2": 24.9,
      "CCS_reference_gas": "He",
      "CCS_HSS": {"He": 24.9, "N2": 104.02}
    }
  }
}
```

HSS prefers `CCS_HSS[gas]`. Without it, a generic area or positive mixture
`cross_section_m2` can supply an initial value; reference-gas derivation may
replace that initial value. The latter is a geometric effective-radius estimate.
A mixture component's `cross_section_m2` already uses m², unlike species areas.
The [detailed collision reference](../docs/COLLISION_MODELS.md#hss) gives the full
precedence and limitations.

A measured mobility-derived CCS is a transport collision integral. It is not
generally a geometric event area. GR-HSS derives its event area from the projected
union of atomic sites. IPM distinguishes `sigma_event_m2` from the deflection-weighted
`sigma_mt_m2`; its probability uses the former. These quantities must not be
substituted without stating and validating the model assumption.

Runtime gas mass, radius and polarizability are normally derived from the domain's
supported gas definitions, not an arbitrary neutral species entry. Pure-gas names
are case-sensitive: He, N2, Ar, O2, CO2, Ne, Air and Default. The mixture table
supports He, N2, Ar, O2, CO2, Ne and H2O. A species entry alone does not extend these
runtime gas sets. Reaction-only reservoirs may name other known neutral species
under the [reservoir rules](reactions.md#collision-inactive-reaction-reservoirs).

## Molecular geometry and GR-HSS

`geometry_file` is resolved relative to the species database. The current reader
expects ICARION molecular JSON, not direct XYZ or PDB input. Its essential layout
is shown below. Coordinates in `pos` use Å, site masses use atomic mass units and
partial charges use elementary-charge units. This one-site example illustrates
the file structure; it is not a chemical model of hydronium.

```json
{
  "molecule": {
    "name": "ExampleIon+",
    "atoms": [{
      "element": "He",
      "pos": [0, 0, 0],
      "mass_u": 4.0026,
      "partial_charge_e": 1.0
    }]
  }
}
```

For real ion geometry, use the same molecule name as the species ID and the intended
atomic masses and positions. See the repository's
[hydronium geometry](https://github.com/ICARION-Project/ICARION/blob/main/data/molecules/H3O%2B.json) for the actual format. Strict
GR-HSS resolves contact radii from one complete set selected by
`physics.gr_hss.vdw_parameter_set`: the built-in `mantina-2009`, a custom file or an
inline set. Custom radii use Å and must cover every active ion and neutral element.
LJ parameters or generic CCS do not replace missing vdW radii.

The rigid-site resolver has built-in monatomic He, Ne, Ar, Kr and Xe geometries,
but the public environment loader currently accepts only a subset of those as
gases. In particular Kr/Xe geometry availability does not make Kr/Xe a supported
trajectory gas input. Molecular neutrals require the separate
`physics.gr_hss.neutral_geometries_file` manifest, with site `position_A` and
`mass_u`; it uses [its own schema](https://github.com/ICARION-Project/ICARION/blob/main/schema/gr-hss-neutral-geometries.schema.json).

A precomputed GR-HSS table must match species and neutral identities, both
geometries, the radius set and contact rule. All still need to resolve at setup.
The singular `gr_hss_precompute_file` requires exactly one collision-active neutral
across the entire run. Mixtures or domains with different active neutrals use
online geometry. The online v1.1.5 roll correction changes its random sequence;
compatible precomputed version-2 tables retain their interpretation. No rotational
dynamics or long-range potential is implied by these inputs.

When ions are read from a cloud rather than a generated species list, current
GR-HSS setup considers the database species set. Unrelated neutral/database entries
may therefore also trigger geometry requirements. Use a focused database and test
actual setup; a dry run stops earlier.

## IPM tables and legacy inputs

`ipm_samples_file` is relative to the species database and names a supported HDF5
numeric format-1 table. It must match the ion and gas and supply suitable speed
coverage. Full-CDF tables preserve the joint stored momentum kicks; compact
`dp_stats` tables lose information and are intended for debugging or legacy use.
Only one collision-active neutral per domain is currently supported by the runtime
handler. A requested gas mixture does not automatically combine multiple tables.

See [IPM precomputation](ipm-precomputation.md) for potentials, resolved parameters,
full-CDF storage, non-asymptotic rejects and the v1.1.4 RQMC/common-energy options.
Those optional sampling choices retain the numeric table format and do not
necessarily improve absolute accuracy. The ion species file does not configure
the offline potential by adding arbitrary per-species parameter keys.

`EHSS` remains a legacy selector alias for strict GR-HSS. Loading old EHSS map/file
properties does not select the old scattering implementation or supply a fallback
for missing strict geometry. Archive those files if needed for historical replay,
without claiming that the current strict path consumes them.

## Validation and archiving

Validate the species file with `species.schema.json` as described in
[Schema documentation](../schema/README.md#species-and-reaction-databases), then
check the complete simulation with the executable. The schema currently describes
`geometry_file` with examples of extensions that the reader does not directly
support; the actual molecular JSON contract above applies. Schema acceptance does
not open or inspect the geometry or collision table.

Archive the species database, molecular geometry, neutral manifest, custom radius
set and precomputed tables actually used, together with the simulation configuration
and output identities. A species database alone does not preserve the full physical
input of GR-HSS or IPM.
