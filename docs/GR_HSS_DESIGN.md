# GR-HSS design for ICARION v1.1.3

Status: implemented v1.1.3 scientific and compatibility contract. The actual
multi-site CUDA kernel is explicitly deferred; v1.1.3 uses the CPU reference
handler for GR-HSS.

## Scope and terminology

ICARION v1.1.3 shall use **geometry-resolved single-contact hard-sphere
scattering (GR-HSS)** as the canonical name for the model currently exposed as
EHSS. `GR-HSS` describes the implemented physics more precisely: rigid
multi-site geometries determine the first hard-sphere contact, and one elastic
specular impulse is applied at that contact. The collision does not propagate
ion or neutral rotational dynamics.

`EHSS` remains accepted only as a legacy input alias. Parsed configurations,
logs, newly generated files, HDF5 output, documentation, and enum-to-string
conversion use `GR-HSS`. Existing collision-model tokens remain readable, but
legacy EHSS sample and CCS inputs are not silently promoted to strict GR-HSS.

This work deliberately leaves the isotropic HSS and interaction-potential
models numerically unchanged.

## Scientific definition

An ion and a neutral are represented as rigid unions of atomic hard spheres:

```text
ion:     {(x_i, r_i)}
neutral: {(y_j, r_j)}
```

The center-to-center contact distance for site pair `(i, j)` is additive:

```text
d_contact(i,j) = r_i + r_j
```

Both radii must come from the same resolved vdW parameter set. Lennard-Jones
sigma values, kinetic diameters, and effective molecular radii are not fallback
sources for GR-HSS atomic radii.

For a straight relative trajectory, all site-pair intersections are evaluated.
The collision is the intersection with the smallest forward trajectory
parameter. The contact normal is the normalized vector between the two site
centres at that instant. Exactly one elastic, frictionless, specular impulse is
applied along that normal. Ties within a documented numerical tolerance are
resolved deterministically by stable ion-site then neutral-site index.

The translational two-body update conserves total linear momentum and kinetic
energy to floating-point tolerance. Neither body receives or retains angular
velocity. A new neutral orientation is sampled for a later independent
encounter; there is no rotation during or after a collision.

## Relative-orientation sampling

For a collision with spherical sites but rigid multi-site bodies, the relevant
configuration has five rotational degrees of freedom:

1. the incident relative-velocity direction in the ion body frame, sampled
   uniformly on `S²`; and
2. the neutral body orientation relative to the ion body, sampled uniformly
   from Haar measure on `SO(3)`.

A common rotation of ion, neutral, and trajectory is physically redundant. The
implementation therefore fixes the ion body frame, samples the incident
direction, and samples one relative neutral quaternion. Uniform `SO(3)` samples
use a documented Shoemake-style unit-quaternion algorithm. Quaternion sign is
canonicalized for serialization only; `q` and `-q` represent the same rotation.

This scheme is equivalent to independently orienting both rigid bodies in the
laboratory and then removing their common global rotation. It avoids sampling
only the ion projection while silently treating a molecular neutral as a
single effective sphere.

Precomputation stores or deterministically regenerates both variables. Runtime
online sampling consumes the same RNG distribution and contact kernel. Fixed
orientation modes, when provided for diagnostics, name both the incident
direction index and relative-neutral-orientation index.

## Geometry inputs

Ion and molecular-neutral geometry use one common validated representation:

```text
RigidSiteGeometry
  species_id
  sites[]: {element, position_m, radius_m}
  centering: center_of_mass
  geometry_sha256
  radius_parameter_set_sha256
```

Coordinates are converted to SI and centred on the centre of mass before use.
Atom order is retained because it is part of deterministic tie-breaking.
Geometry identity is computed from a canonical resolved representation, not
from the spelling of an input path.

Monatomic gases use a one-site geometry generated from their element and the
resolved parameter set. Molecular gases require an explicit rigid geometry;
there is no conversion from a molecular kinetic diameter or averaged gas
radius. Missing elements, non-finite coordinates, duplicate/empty geometry, or
an element without a radius are fatal configuration errors.

Neutral geometry is independent of the ion species database so the same gas
definition can be shared by all ions and by mixtures. Mixtures resolve and
validate one geometry per participating neutral species.

## vdW parameter sets

### Built-in default

The built-in parameter set is named `mantina-2009` and is the default for
GR-HSS. Its values and literature attribution have a single source in the
codebase. `constants.h` must not duplicate GR-HSS atom-radius numbers.

The built-in set is immutable and versioned by its canonical content hash. A
human-readable name is metadata, not identity.

### Custom sets

Users may select either the built-in set, a complete inline custom set, or a
complete custom JSON file. Inline and file forms resolve to the same data model:

```json
{
  "format": "icarion-vdw-parameter-set",
  "version": 1,
  "name": "example-set",
  "citation": "...",
  "radii_A": {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "He": 1.40
  }
}
```

A custom set is **complete for the active calculation**: it must contain every
element present in every active ion and neutral geometry. Custom values are not
merged with Mantina or any other built-in table. Partial overrides and silent
fallbacks are rejected. Values must be finite, positive, and expressed in the
schema-declared unit.

The proposed simulation configuration is:

```json
{
  "physics": {
    "collision_model": "GR-HSS",
    "gr_hss": {
      "vdw_parameter_set": {"builtin": "mantina-2009"},
      "neutral_geometries_file": "neutral_geometries.json"
    }
  }
}
```

Exactly one of `builtin`, `file`, or `inline` is allowed under
`vdw_parameter_set`. A monatomic-only calculation may omit
`neutral_geometries_file`; its gas site is generated from the selected set.
Molecular gases must be present in that file. Configuration paths are resolved
relative to the containing configuration file, never the process working
directory.

### Canonicalization and hashes

Parameter-set identity is SHA-256 of canonical resolved JSON with these rules:

- UTF-8, no byte-order mark;
- object keys sorted lexicographically by Unicode code point;
- arrays retain order;
- no insignificant whitespace;
- normalized element symbols;
- radii converted to metres and serialized with a specified round-trip decimal
  representation;
- descriptive `name`, source path, and formatting excluded from physical
  identity; format version, radii, and physics-relevant options included.

Thus files with different key order or whitespace but identical resolved
values have the same hash. The original user input is separately snapshotted
and hashed for provenance.

The canonicalization implementation must be shared by runtime and precompute;
neither tool may implement its own serializer.

## Precompute format

New files use a versioned canonical format name such as
`gr_hss_offline_samples`, version 2. The exact name is finalized once in code
and schema. At minimum each file records:

- ICARION version and exact git commit;
- generator command options and RNG algorithm/seed;
- completed sample counts and completion state;
- ion species, mass, canonical geometry snapshot, and geometry hash;
- neutral species, mass, canonical geometry snapshot, and geometry hash;
- canonical resolved vdW parameter set and its physical hash;
- original parameter/geometry input snapshots and byte hashes;
- centering convention, units, format version, and contact-rule identifier;
- incident directions, relative neutral orientations, effective areas, and
  scattering samples needed by runtime;
- dataset-level checksums and whole-file companion SHA-256 where applicable.

The generator must be deterministic for identical executable, options, input
content, and seed. A regression test runs the same small precompute twice and
requires identical scientific datasets, metadata, and canonical hashes. HDF5
container bytes are required to match only if the selected HDF5 writer can
guarantee stable layout; otherwise a canonical content hash is authoritative.

Legacy `ehss_offline_samples` files are retained only for reproducing older
workflows. They are not accepted by strict GR-HSS. Strict offline input uses
format `icarion-gr-hss-offline-samples`, version 2. The parser continues to
accept the legacy `EHSS` model token with a warning, but it selects the same
strict physics as `GR-HSS`; newly produced results are always labelled GR-HSS.

## Runtime compatibility checks

Before the first time step, each precompute is checked against the fully
resolved runtime configuration. The following must match exactly:

- collision/contact-rule and precompute format versions;
- ion species and canonical geometry hash;
- neutral species and canonical geometry hash;
- vdW parameter-set physical hash;
- centering and unit conventions;
- required datasets and completed sample counts.

Mismatch is fatal. GR-HSS must not warn and fall back to online geometry,
effective CCS, LJ radii, or an HSS kernel. A user chooses online GR-HSS or a
precomputed GR-HSS source explicitly so output provenance cannot conceal a
changed numerical path.

## Output provenance

Simulation HDF5 output records the canonical name `GR-HSS` even when input used
the `EHSS` alias. It also records:

- the original collision-model token and whether a legacy alias was used;
- execution path (`online` or `offline-precomputed`);
- CPU or CUDA backend actually used, including fallback count;
- resolved vdW set name, canonical content, physical SHA-256, source kind, and
  original-input byte hash;
- ion and neutral resolved geometries and their hashes;
- precompute file byte SHA-256 and embedded canonical content hash;
- orientation sampler, contact rule, and numerical tolerances.

Paths are provenance hints only and are stored as portable basenames or
user-provided logical labels. Reproducibility must depend on embedded content
and hashes, not absolute local paths.

## CPU reference and deferred CUDA path

The CPU contact implementation is the reference. In v1.1.3, requesting GPU
execution for GR-HSS selects a clearly recorded whole-handler CPU fallback.
The legacy GPU geometry plumbing is not presented as a working multi-site
GR-HSS device path, and an HSS substitution is never treated as parity.

Parity tests use identical pre-generated neutral velocities, incident
directions, relative orientations, impact parameters, and geometries. They
compare:

- hit/miss decision and selected site pair;
- earliest contact parameter and normal;
- post-collision ion velocity;
- accumulated collision statistics.

Tests cover monatomic He, a linear molecular neutral, a nonlinear molecular
neutral, mixtures, grazing contacts, deterministic ties, and no-hit cases.
Numerical tolerances are explicit. A CUDA build without a working GR-HSS device
path reports the feature unavailable or uses a clearly recorded whole-handler
CPU fallback; it never reports a CUDA GR-HSS result produced by HSS.

## Validation plan

The implementation is accepted only with tests for:

1. `GR-HSS` parsing, canonical output spelling, and case-insensitive legacy
   `EHSS` alias parsing with a once-only warning;
2. Mantina built-in values, absence of duplicated constants, and additive
   contact distance for monatomic and multi-site pairs;
3. inline/file custom-set equivalence, key-order-independent hashes, and hard
   failures for partial, invalid, or unknown-element sets;
4. uniform `S²` and `SO(3)` sampler moments plus deterministic seeded sequences;
5. analytical one-site and two-site projected areas within Monte Carlo
   tolerance;
6. earliest site-pair contact, conservation laws, tie-breaking, and the absence
   of persistent rotational state;
7. precompute determinism, full metadata, tamper detection, and strict runtime
   mismatch rejection;
8. HSS and interaction-potential regression tests proving numerical isolation;
9. whole-handler CPU fallback and truthful backend provenance when CUDA is requested;
10. portable output with no required absolute paths.

## Implementation sequence

Stages 1–7 are implemented, stage 8 is deferred, and stage 9 completes the
v1.1.3 release documentation:

1. Add this design contract.
2. Introduce the canonical Mantina/custom parameter-set resolver,
   canonicalization, hashes, schema, and unit tests without changing dispatch.
3. Introduce shared rigid ion/neutral geometry resolution and provenance.
4. Rename the public model and APIs to GR-HSS, retaining read-only EHSS aliases
   for configuration and legacy sample fields.
5. Implement and test the CPU multi-site relative-orientation/contact kernel.
6. Add the versioned deterministic GR-HSS precompute writer/reader and strict
   compatibility validation.
7. Extend simulation HDF5 provenance and portable input snapshots.
8. Deferred: implement the actual CUDA multi-site kernel and event-level parity suite.
9. Migrate examples and documentation, add release notes, and bump to v1.1.3.

Large regenerated scientific precompute tables, if distributed in the source
repository at all, are committed separately from code and documentation. Their
manifest names the exact approved code commit used to create them.

## Decisions intentionally excluded from implicit defaults

- No molecular effective-radius fallback.
- No LJ-sigma-derived atomic-radius fallback.
- No partial custom parameter overlay.
- No rotational energy transfer or post-collision orientation integration.
- No silent online/offline or GR-HSS/HSS fallback.
- No absolute path as reproducibility identity.

Adding any of these later changes the scientific model or provenance contract
and requires an explicit format/version decision.
