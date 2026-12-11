# Ordered v1.2 validation plan

This is a proposed execution plan, not a record of executed release validation.
Commands refer to the inspected CLI interfaces. No command below was run as a
campaign during the audit. Do not start with the all-suite umbrella.

## 0. Resolve acceptance and source preconditions — mandatory, currently blocked

Resolve F01–F05 in `AUDIT_FINDINGS.md`: strict statuses/test results, evidence
identity, supplement integration and release dependencies. Decide the required
non-FieldSolver scope; correct relevant F06–F10 contracts before calling their
outputs physical PASS. Keep thresholds unchanged unless separately reviewed
scientific work justifies a future policy revision.

The current tree is dirty, including intentional repairs and this audit. The
aggregator/supplement require clean Git source. A clean local commit/worktree
requires separate user authorization; this audit does not authorize or perform
it. A copied directory without Git metadata does not satisfy those scripts.
Record the exact source and build identity before starting. No push, tag or
release publication is needed for local validation.

## 1. Fresh run area, dependencies and CPU build — mandatory

From the reviewed repository root, in a shell used for the subsequent steps:

```bash
cd /home/chsch95/ICARION-v1.2-sync
mkdir -p build
RUN=$(mktemp -d "$PWD/build/release-acceptance-XXXXXXXX")
BUILD="$RUN/cpu-build"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
set -o pipefail
python3 -m venv "$RUN/python"
source "$RUN/python/bin/activate"
python -m pip install -r requirements-analysis.txt \
  -r requirements-fieldsolver-validation.txt \
  -r requirements-fieldsolver-geometry.txt -r rtd/requirements.txt \
  pytest ruff
python -m pip freeze > "$RUN/python-packages.txt"
git rev-parse HEAD > "$RUN/source-commit.txt"
git status --porcelain > "$RUN/source-status.txt"
test ! -s "$RUN/source-status.txt"
cmake -S . -B "$BUILD" -DCMAKE_BUILD_TYPE=Release \
  -DICARION_BUILD_TESTS=ON -DUSE_GPU_ACCEL=OFF \
  -DPython3_EXECUTABLE="$RUN/python/bin/python"
cmake --build "$BUILD" -j2
sha256sum "$BUILD/src/fieldsolver" "$BUILD/src/icarion_main" \
  > "$RUN/executable-sha256.txt"
```

System dependencies: C++ toolchain, CMake, Catch2, Eigen, HDF5, jsoncpp/nlohmann
JSON, OpenBLAS and required OpenSSL/pkg-config packages; Gmsh runtime libraries
(including GL/GLU on Linux). Elmer is separately required in step 5. Preserve
CMakeCache and compiler/version logs. Dependency versions are recorded rather
than assumed equal to historical runs. Installation may need network access in
this future setup step; no dependency installation was done during this audit.

Runtime/resource estimate: fresh build time and peak RAM were not measured by
this audit. Use conservative `-j2` until local resources are known. Output:
fresh binaries, build metadata and checksums. Pass: build succeeds and source is
the agreed clean identity; do not accept an unrelated preexisting executable.

## 2. Contract, analytical unit and documentation checks — mandatory

```bash
ctest --test-dir "$BUILD" --output-on-failure --no-tests=error \
  | tee "$RUN/cpp-tests.log"
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest \
  validation/scripts/fieldsolver/tests -q | tee "$RUN/python-tests.log"
ruff check validation/scripts/fieldsolver tools/fieldsolver_geometry_build.py \
  schema/validator.py examples/fieldsolver/einzel_lens \
  tests/integration/test_einzel_lens.py
python schema/validator.py examples/fieldsolver/*.json \
  examples/fieldsolver/geometries/*.json examples/fieldsolver/einzel_lens/*.json
mkdocs build --strict --site-dir "$RUN/site"
git diff --check
```

Includes all SC/fem_reaction, collision/reaction, integrator and instrument CTests,
portable project and Einzel tests. Review hidden and `[!mayfail]` exclusions;
90 registered CTests does not imply every Catch2 fixture is enforced. Retain
structured CTest results and process exit codes in addition to logs after F01.
The existing CLI accepts logs, so the command remains valid, but the marker alone
is not sufficient acceptance until the gate is repaired.

Measured audit costs: FieldSolver pytest 33.94 s, eight selected CTests 2.85 s.
Full CTest runtime was not measured here. Pass: zero failures, required test
inventory present, finite analytical assertions, schema/Ruff/docs success. Output:
test logs/results and built site. No tolerance relaxation.

## 3. Generated geometry and broad analytic campaign — mandatory

```bash
python validation/scripts/fieldsolver/run_geometry_fieldsolver_e2e.py \
  --fieldsolver "$BUILD/src/fieldsolver" --output-dir "$RUN/geometry-e2e"
python validation/scripts/fieldsolver/run_fieldsolver_v12_campaign.py \
  --fieldsolver "$BUILD/src/fieldsolver" --preset full \
  --output-dir "$RUN/analytic-campaign"
```

Dependencies: Gmsh, Python scientific packages, FieldSolver. Output: generated
meshes/manifests/fields and summaries. Pass: every required non-diagnostic row
PASS, correct nonzero count, default committed policy (`--threshold-scale` must
not be enlarged). Do not enable optional thread scaling as a physical gate.
Runtime not measured here; smaller than the full high-resolution Elmer suite,
but a numerical wall-time promise is not available.

## 4. P1 compatibility and complete P2 physical campaign — mandatory

```bash
python validation/scripts/fieldsolver/run_fieldsolver_physical_validation.py \
  --preset release --cases PV-01,PV-05,PV-07 --tet-element-order 1 \
  --fieldsolver "$BUILD/src/fieldsolver" \
  --icarion-main "$BUILD/src/icarion_main" \
  --builder tools/fieldsolver_geometry_build.py --reference-solver scikit-fem \
  --fieldsolver-timeout-s 600 --output-dir "$RUN/p1"
python validation/scripts/fieldsolver/run_fieldsolver_physical_validation.py \
  --preset release --tet-element-order 2 \
  --fieldsolver "$BUILD/src/fieldsolver" \
  --icarion-main "$BUILD/src/icarion_main" \
  --builder tools/fieldsolver_geometry_build.py --reference-solver scikit-fem \
  --fieldsolver-timeout-s 600 --output-dir "$RUN/p2"
```

All PV-01…PV-10 subcases are required for the second call; no `--cases` subset,
no disabled reference, no rotational-only refinement. Dependencies include
scikit-fem/meshio/SciPy/Gmsh. Preserve `summary.json`, `release_evidence.json`,
`physical_validation_manifest.json`, every config, mesh, field, trajectory,
metric, point cloud and subprocess log. Pass: every mandatory gate PASS with
finite metrics within the unchanged threshold file, no missing cases/artifacts.
The first command's selected-case release marker is not full P2 acceptance.
600 s is a per-solver timeout, not a total runtime estimate. Peak memory and
overall runtime require local measurement; do not launch concurrently with the
large Elmer/sphere jobs on an unmeasured memory budget.

## 5. Spherical and external Elmer supplement — mandatory for agreed FEM scope

These serial Elmer paths are documented by the retained local comparison; verify
their existence and matching module installation first. A different installation
is acceptable if its version, binary/module hashes and solver options are recorded.

```bash
test -x /home/chsch95/elmerfem/build_min/elmergrid/src/ElmerGrid
test -x /home/chsch95/elmerfem/build_min/fem/src/ElmerSolver
python validation/scripts/fieldsolver/run_fem_release_supplement.py \
  --fieldsolver "$BUILD/src/fieldsolver" \
  --elmergrid /home/chsch95/elmerfem/build_min/elmergrid/src/ElmerGrid \
  --elmersolver /home/chsch95/elmerfem/build_min/fem/src/ElmerSolver \
  --elmer-modules /home/chsch95/elmerfem/build_min/fem/src/modules \
  --output-dir "$RUN/fem-supplement"
```

This runs the seven-level P1/P2 sphere and both complete Elmer studies, the second
with external mesh scale 0.9. Do not use `--allow-dirty` for acceptance. Output:
supplement `summary.json`, three campaign trees, SIFs/VTUs, hashes and logs.
Pass: supplement PASS (not DIAGNOSTIC_PASS), all nonempty child checks PASS,
same source and executable identities as steps 2–4, complete expected case counts.
The default child timeout is 600 s per process; total resource costs are not
measured by this audit. Historical finest sphere mesh: ~1.05 million tetrahedra
before P2 DOFs. This is an expensive step; ensure measured peak memory plus margin.

## 6. P2-B closure and independent evidence review — mandatory

```bash
python validation/scripts/fieldsolver/run_p2_b_evidence.py \
  --campaign-root "$RUN/p2" --p1-compatibility-root "$RUN/p1" \
  --fieldsolver "$BUILD/src/fieldsolver" --icarion-main "$BUILD/src/icarion_main" \
  --cpp-test-log "$RUN/cpp-tests.log" --python-test-log "$RUN/python-tests.log" \
  --output-dir "$RUN/closure"
```

The current CLI has no supplement parameter: do not invent one. F04 must define
its integration or a mandatory separate final review. Closure itself runs extra
independent solves, element-interior checks and trajectory/map refinements, so
it is not a cheap JSON-only command. Runtime/RAM unknown here. Preserve all
P2-B evidence, manifests and resource tables. Pass requires the final marker,
all strict prerequisites after F01–F03, supplement PASS and identical source/
binary/policy identities. A marker alone is explicitly insufficient.

## 7. Scoped non-FieldSolver validation — mandatory selections, blocked legacy gates

Full CTests in step 2 are mandatory for integrators, direct/grid SC, FEM reaction,
collisions, reactions, transitions and existing instrument contracts. Do not
rerun expensive SC performance to substitute for these checks.

The following existing CLI invocations are verified from their implementations.
They are an execution plan after the findings are addressed, not instructions to
accept their present exit codes as scientific verdicts. Some subrunners still
require `build/src/icarion_main` despite a suite override; resolve F14 before
executing these against the fresh build. Never substitute a stale default binary.

```bash
mkdir -p "$RUN/physics"
ICARION_BIN="$BUILD/src/icarion_main" bash validation/scripts/run_physics_suite.sh \
  --icarion-bin "$BUILD/src/icarion_main" --run-dir "$RUN/physics" \
  --config-jobs 1 --thermalization-mode full \
  thermalization gas_flow combined_drift mobility mixture_thermalization \
  reactions ipm tims twims multi_event output_diagnostics ou
ICARION_VALIDATION_RUN_DIR="$RUN/physics" \
  bash validation/scripts/run_physics_analysis.sh \
  thermalization transport reactions ipm tims multi_event output_diagnostics
```

Dependencies: CPU binary, IPM precompute binary and tests, NumPy/h5py/SciPy/
Matplotlib, species and reaction databases; Gmsh/FieldSolver for TWIMS. Outputs:
suite manifests, simulation config snapshots, HDF5, logs and analysis figures.
Runtime can be substantial (90 thermal configurations alone); the README's
general “up to ~30 minutes” is not a verified budget for this complete list.

Acceptance must cover all requested cases and quantify temperature, low-field
drift, mixture behavior and kinetic observables with the reviewed criteria.
Retain warning-only findings and expected-failure exclusions. IPM/TWIMS/output
cases may be accepted explicitly as workflow gates, not scientific transport
certification. Reaction fit and mixture completeness repairs are preconditions.

Diffusion is optional diagnostic until F08 defines a valid gate. If reviewed:

```bash
ICARION_VALIDATION_RUN_DIR="$RUN/physics" \
  python validation/scripts/physics/validate_diffusion_einstein.py \
  --icarion-bin "$BUILD/src/icarion_main"
```

Default four cases: two species × HSS/EHSS, 400 ions, one seed, 2.8 ms/10 ns;
timeout up to 1800 s per case. Output includes ratio/R² tables and MSD figures.
There is currently no defensible numerical pass criterion in this script; a
successful exit must remain diagnostic, not a new Einstein-validation claim.

The legacy SC expansion runner/analyzer is not mandatory physical acceptance
until F09 is corrected. Use production direct/grid/fem_reaction analytical CTests
from step 2. Large cloud, dielectric and scalable-SC studies are future work.

## 8. Instrument compatibility and selected analytical comparisons

Mandatory for instrument-wide claims; otherwise document this as unchanged
legacy scope plus the mandatory instrument CTests. Repair schema/generator and
analysis-gating issues first. The active six-instrument CLI is:

```bash
mkdir -p "$RUN/instruments"
bash validation/scripts/run_instrument_suite.sh \
  --binary "$BUILD/src/icarion_main" --run-dir "$RUN/instruments" \
  --jobs 1 --threads 1 --suite-jobs 1 ims fticr lqit orbitrap tof quadrupole
ICARION_VALIDATION_RUN_DIR="$RUN/instruments" \
  bash validation/scripts/run_instrument_analysis.sh
```

Outputs: per-instrument HDF5/configs, manifests, analysis tables/plots. Pass must
require expected configurations, no silent skipped instrument, finite meaningful
observables and reviewed analytical/error criteria. Printed quality grades alone
do not meet this requirement. Use the active quadrupole suite, not
`quadrupole_old_partial`. TIMS and TWIMS are already in step 7. No reliable current
aggregate time/memory estimate is available; run serially first and retain timing.

## 9. Package/install and final archive — mandatory

```bash
cmake --install "$BUILD" --prefix "$RUN/install"
cpack --config "$BUILD/CPackConfig.cmake" -G TGZ -B "$RUN/packages"
```

These build local artifacts only. Then perform the installed/extracted-tree
preprocessing/geometry/FieldArray smoke checks specified in the package workflow,
using those installed executables and fresh output paths with spaces. The source-
tree `FieldSolverPortableProject` test is mandatory but does not alone prove the
extracted package. Native Windows selected tests/package execution require a
Windows environment and are not replaceable by Linux success. Exact platform
scripts are embedded in `.github/workflows/release-packages.yml`; do not run its
publication job. Runtime depends on platform and packaging; unmeasured here.

Pass: runnable package, complete schemas/data/examples, portable relative paths,
required source/build identity and no missing runtime dependencies. Export small
reports plus explicit references/checksums for raw HDF5/meshes. Do not assume the
legacy exporter captures all FieldSolver artifacts. Verify the final bundle
against its manifest before updating provisional validation wording.

## Optional performance follow-up

CPU thread scaling and SC field-update/short-trajectory benchmarks are not
physical release gates. `tools/run_fem_sc_scaling.py` is the current scoped SC
entry; see `tests/physics/spacecharge/FEM_SC_SCALING.md` for its verified command.
Do not run 100k direct pairs as an incidental preflight. Compare identical
physics, source, hardware, threads, output cadence and accuracy before declaring
a performance regression. GPU requires separate hardware/build/runtime evidence.
