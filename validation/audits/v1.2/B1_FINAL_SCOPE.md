# B1 final scoped campaign

Status, 2026-10-13: **Infrastructure ready for the scoped campaign**.
This is infrastructure readiness evidence, not physical campaign acceptance.
[B1_FINAL_SCOPE.json](B1_FINAL_SCOPE.json) defines case IDs, generators, analyzers,
counts, references, existing criteria, dependencies and limitations.
The separate F01–F05 FieldSolver release gate remains unchanged.

## Required and diagnostic coverage

All six instrument families have schema-valid run copies: IMS 106, TOF 5,
LQIT 7, quadrupole 30, Orbitrap 1, FT-ICR 4 (153 total).
Physics defaults comprise thermalization 90, gas flow 3, combined drift 3,
mobility 5, mixture thermalization 5, stored IMS SC 4, reactions 8, IPM 1,
TIMS 1, TWIMS 1 trajectory with eight prerequisite solves, multi-event 12,
output diagnostics 3, diffusion 4 and OU 2.

All these groups remain required execution coverage of the scoped campaign;
diagnostic groups are not silently removed. DIAGNOSTIC release relevance is
assigned to diffusion and empirical SC. Thermalization, reactions, IPM and
most instruments also have diagnostic rather than independent physical
acceptance conclusions, even when their execution is mandatory.
TWIMS/output checks establish workflow/output contracts, not field accuracy.

Existing quantitative gates remain unchanged: gas-flow/combined-drift 30%
relative error (including original reduced-field selection), mobility and
mixture temperature strict 10%, OU temperature 20%, existing quadrupole
Mathieu/transmission agreement, TIMS policy and multi-event default gates.
Exact script predicates govern acceptance; no new threshold is supplied here.

24 performance box and eight generated legacy SC cases are INCOMPATIBLE.
72 historical quadrupole and 162 disconnected transport cases are HISTORICAL.
Their exclusion reflects existing runner scope or unsupported representations,
not a new successful-validation claim. They remain preserved.

Scientific future work includes independent quantitative reaction and
thermalization acceptance criteria, diffusion uncertainty/convergence and
analytical SC benchmarks. Empirical square-root cloud fits are not analytical
Coulomb-expansion validation. Schema checks and bounded equal-input probes
cannot substitute for the physical campaign.

## Output-contract evidence

A real output-diagnostics run after the authorized embedding repair passed:
expected/attempted/executed/readable/analyzed = 3/3/3/3/3, failed = 0,
missing = 0. The mandatory cap case checks actual bytes, source hashes and
statuses, with both small and oversized external inputs. The earlier failure
is resolved without removing the case. The small real IPM test also passed
its four existing gates. Neither result establishes full physical validation.

## Scoped campaign commands

Run from the repository root, with fresh output directories and an explicitly
selected build containing icarion_main, interaction_potential_precompute and
its CTest binaries. Python scientific/HDF5/schema dependencies are required.
These commands match actual script interfaces; they were not executed as a
full campaign during this repair.

```bash
bash validation/scripts/run_physics_suite.sh \
  --icarion-bin /absolute/path/to/build/src/icarion_main \
  --thermalization-mode full --run-dir /tmp/icarion-v12-physics-final

bash validation/scripts/run_instrument_suite.sh \
  --binary /absolute/path/to/build/src/icarion_main \
  --run-dir /tmp/icarion-v12-instruments-final
```

Without explicit target arguments the suites select all their default targets.
Thermalization full is required for the 90-case inventory; quick/subset runs
are partial coverage. Custom config directories likewise define custom scope.
Keep initial/final manifests, process receipts, stage counts, analyzer summaries
and failed-case logs. A successful diagnostic analyzer is not physical PASS.
No FieldSolver release-gate success is inferred from these suites.
