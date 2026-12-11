# B1 configuration migration report

Local final repair, 2026-10-13. **Infrastructure ready for the scoped campaign**.
The output embedding follow-up resolves the last mandatory contract failure;
physical campaign acceptance remains pending.
No production physics, scientific thresholds or historical inputs were changed.

## Inventory and reproduction

The CSV contains 842 rows: 507 original inputs (497 simulations and 10 auxiliary)
plus 335 concrete generated configurations. Original simulations comprise
251 active validation, 12 active diagnostic/performance, 72 historical quadrupole
and 162 disconnected transport inputs. Stored inputs remain unchanged.

303 generated configurations pass schema: 295 simulation configs also pass
runtime dry-run; eight TWIMS phase-solve configs are not submitted to the
simulation-only dry-run interface. The other 32 are incompatible: 24 performance
and eight legacy SC. Of those, 26 accept dry-run despite schema failures and six
Generic SC fail. Ignored keys can explain dry-run success; it is not physics proof.

Generated classifications: 274 MIGRATED, 29 CURRENT, 32 INCOMPATIBLE.
255 stored active inputs are marked RUN_COPY_MIGRATED, without overwriting them.
Stored and generated rows overlap and are not independent benchmark counts.

Reproduce using a fresh directory:

```bash
python3 validation/audits/v1.2/inventory_b1.py \
  --output-dir /tmp/icarion-b1-inventory-review \
  --icarion-bin /absolute/path/to/icarion_main
```

Recorded inputs/logs: /tmp/icarion-b1-final-inventory-4.
Selected existing build: build-release-repair-20261006/src/icarion_main.
No rebuild or complete physical campaign was performed.

## Database decision

[B1_DATABASE_IDENTITY.json](B1_DATABASE_IDENTITY.json) records both database
identities, relevant properties and available sample/geometry paths and SHA256.
Original database SHA256:
3dad8a83381351801837f4c79152edb2ffc930373df501768dbb2f279583a723.
Current-tree database SHA256:
2be0b0b097fca4426655e138583c29f6427c29158ba2539393a48454e8a34be9.

These are not identical. H3O+/PentanalH+ IPM references and the 26DTBPH+ EHSS
reference differ. Pentanal legacy EHSS sample areas actually differ; equal
masses or formatting do not establish equivalence.

Current EnumMapper.h maps EHSS to GRHSS. PhysicsSetup.cpp builds the strict
GRHSS runtime from ion geometry and optional GR-HSS precompute;
CollisionHandlerFactory.cpp selects its strict constructor. This path does
not consume legacy EHSS orientation samples. IPM samples belong to the
InteractionPotential model, not these HSS/GRHSS cases. The three relevant ion
geometry files are byte-identical and He is identical. SpeciesLoader resolves
relative references against the database parent; reading a property does not
mean that the active model loads the referenced sample.

Six bounded old/local comparisons (three species times HSS/EHSS) produced
exactly equal stored time, position and velocity arrays: four ions, ten original
timesteps, seed 42, one thread on both sides. This corroborates current v1.2
input equivalence, NOT historical legacy-EHSS reproduction.
The generator now uses the current-tree database; per-run provenance binds the
database, required geometry/precompute and unused legacy reference identities.
Missing required inputs fail. No external developer-tree database is required.

## Narrow migrations and effective-parameter checks

- 153 instruments: IMS 106, TOF 5, LQIT 7, quadrupole 30, Orbitrap 1, FT-ICR 4.
  Canonical collision alias, verified list-order domain index, CLI thread
  selection, redundant IMS cylinder type and supported database paths are
  normalized only in run copies. The ignored database key is replaced by the
  actual current-tree FullConfig fallback. Regression comparisons preserve the
  entire remaining physical payload: geometry, mass/charge, initialization,
  RF/DC/magnetic fields, gas, reactions, integrator and stepping. Six family
  representatives, four ions and 20 original timesteps, compare exactly.
- 90 thermalization and two OU cases: scalar He and removal of unsupported
  zero-field dictionaries preserve loader defaults.
- Eight reactions: collision alias, verified list-order index and resolved
  database references; complete physical-payload preservation tests.
- Five mobility and five mixture thermalization: required scalar gas fallback
  added without changing the explicit mixture consumed by the loader.
- Three combined drift and four diffusion: supported species_database key;
  diffusion removes redundant IMS geometry/index and represents the zero field
  as axial_V=0. Combined drift already uses axial voltage. Seven bounded pairs
  compare exactly, with gas, species, geometry, field, model and timestep intact.
- Four stored IMS SC run copies: same narrow normalization, no box/Generic
  replacement and no quantitative SC acceptance claim.

All 153 instrument and seven transport copies pass schema and dry-run.
[B1_RUNTIME_COMPARISONS.json](B1_RUNTIME_COMPARISONS.json) retains binary identity,
complete probe inputs and array digests for 19 pairs / 38 short simulations.
Count and duration reductions apply equally to probes only, not campaign copies.
This establishes bounded input/wiring evidence, not physical accuracy or
full-ensemble convergence.

## Dynamic defaults and preserved incompatibilities

Materialized defaults: IPM one runtime case with CTest/precompute dependencies;
TWIMS eight phase solves plus one trajectory; multi-event two primary plus ten
convergence runs; output diagnostics three cases. IPM samples are generated
run-locally. No required default recipe remains unmaterialized.

24 performance box and eight generated legacy SC configurations stay
INCOMPATIBLE. A box is not replaced by a cylinder; Generic is not relabelled IMS.
72 historical quadrupole and 162 disconnected transport files remain untouched.
The latter contain ignored uniform-field keys; no reproduction is claimed.
Unsupported JSON threads are mapped to explicit recorded CLI intent, not
interpreted as valid loader fields. No performance/scaling claim is made.

The separately authorized output embedding repair passes the mandatory real
three-case E2E with byte-level checks. Its cap case now includes a small empty
reaction database as a positive control; reactions remain disabled.
See [final scope](B1_FINAL_SCOPE.md).
