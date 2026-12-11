# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Rebuild the B1 runner-linked inventory without executing simulations.

Static classification follows the three suite entry points, not directory age.
Generated recipes without a materialized config are explicitly NOT_RUN.
"""

import argparse
import contextlib
import copy
import csv
import hashlib
import importlib.util
import io
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SCRIPTS = ROOT / "validation/scripts"
COLUMNS = ("path", "generator", "referencing_runner", "classification", "historical_version",
           "schema_valid", "runtime_dry_run", "migration_required", "migration_status",
           "physical_equivalence_verified", "unresolved_issue", "release_relevance")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def classify(path):
    text = str(path)
    if "/databases/" in text or text.startswith("validation/config/"):
        return "E", "auxiliary database/policy; not a simulation", "NONE"
    if "/quadrupole_old_partial/" in text:
        return "C", "no active runner reference; preserved historical partial grid", "NONE"
    if "/transport/" in text:
        return "D", "no reference from active umbrellas; transport runners generate their own cases", "NONE"
    if "/instruments/" in text:
        return "A", "run_instrument_suite.sh -> run_instrument_tests.sh (*.json)", "SCOPED_INSTRUMENT"
    if "/thermalization/" in text:
        return "A", "run_physics_suite.sh -> thermalization/run_thermalization_tests.sh (quick/subset/full)", "SCOPED_PHYSICS"
    if "/reactions/" in text:
        return "A", "run_physics_suite.sh -> physics/validate_reaction_kinetics.py SCENARIOS", "SCOPED_PHYSICS"
    if "/spacecharge/" in text:
        return "B", "run_physics_suite.sh run_spacecharge_configs (*.json)", "DIAGNOSTIC_ONLY"
    if "/performance/" in text:
        return "B", "performance/run_performance_suite.sh CPU_CATEGORY_GLOBS", "OPTIONAL_PERFORMANCE"
    raise ValueError(f"Unclassified configuration: {path}")


def write_scope(rows, output):
    """Explicit default matrices, without promoting diagnostics to acceptance."""
    definitions = [
        ('thermalization', 90, 'thermalization/analyze_thermalization_complete.py', 'Temperature and velocity distributions', 'Maxwell-Boltzmann', 'Diagnostic quality bands only; no physical PASS gate'),
        ('gas_flow_transport', 3, 'physics/validate_gas_flow_transport.py', 'Mean axial velocity', 'Carrier-gas velocity', 'Existing relative error <=30%'),
        ('combined_drift', 3, 'physics/validate_combined_drift.py', 'Mean axial drift', 'Mobility * electric field + gas flow', 'Existing relative error <=30%; default reduced-field filter retained'),
        ('mobility', 5, 'physics/validate_gas_mixture_mobility.py', 'Mixture mobility', "Blanc's law", 'All five cases; existing strict <10% error'),
        ('mixture_thermalization', 5, 'physics/validate_mixture_thermalization.py', 'Final kinetic temperature', '300 K gas equilibrium', 'All five cases; existing strict <10% temperature error'),
        ('spacecharge_ims', 4, 'physics/analyze_spacecharge.py', 'Cloud widths and finite trajectories', 'Empirical fit only', 'Diagnostic, not analytical SC acceptance'),
        ('reactions', 8, 'physics/analyze_reactions.py', 'Species populations and fitted rates', 'Existing scenario rate equations', 'Diagnostic observations/warnings, no new quantitative gate'),
        ('ipm', 1, 'physics/validate_ipm.py', 'Sample metadata, momentum and transport diagnostics', 'Existing IPM gates A-D', 'Existing script checks unchanged; CTest and precompute required'),
        ('tims_elution', 1, 'physics/validate_tims_elution.py', 'Species elution times/order/separation', 'Existing mobility/ramp reference', 'Existing validate() policy; no new bounds'),
        ('twims_fieldsolver_example', 9, 'physics/validate_twims_fieldsolver_example.py', '8 nonzero field maps and one trajectory case', 'Workflow smoke, not independent accuracy reference', 'Existing survival OR exit-transport condition; all eight maps required'),
        ('multi_event_mode', 12, 'physics/validate_multi_event_mode.py', 'Subcycling, transport envelope, timestep convergence', 'Single-event baseline plus original timestep ladder', 'Existing CLI-default gates; incomplete or PARTIAL is not PASS'),
        ('output_diagnostics_e2e', 3, 'physics/validate_output_diagnostics_e2e.py', 'Minimal/full output and capped embedding', 'Same simulation settings in existing output modes', 'Existing output-contract checks; not physical validation'),
        ('diffusion_einstein', 4, 'physics/validate_diffusion_einstein.py', 'MSD slope and Einstein ratio', 'Database mobility based Einstein relation', 'Finite diagnostics only; no diffusion-accuracy gate'),
        ('ou_comparison', 2, 'physics/validate_ou_comparison.py', 'Final kinetic temperature', 'Gas temperature', 'Existing +/-20% bound'),
    ]
    for family, count in [('ims',106), ('tof',5), ('lqit',7), ('quadrupole',30), ('orbitrap',1), ('fticr',4)]:
        definitions.append(('instruments/' + family, count, 'instrumentation/analyze_case.py',
                            'Existing ' + family + ' observables', 'Existing instrument analytical reference',
                            'Existing Mathieu/transmission agreement' if family == 'quadrupole' else 'Existing diagnostic analysis; no new quantitative acceptance gate'))
    groups = []
    for group, expected, analyzer, observable, reference, criterion in definitions:
        cases = [row for row in rows if row['path'].startswith('generated/' + group + '/')]
        if len(cases) != expected or len({row['path'] for row in cases}) != expected:
            raise ValueError(f'Missing/duplicate default cases for {group}: {len(cases)}/{expected}')
        diagnostic = group in ('diffusion_einstein', 'spacecharge_ims')
        groups.append(dict(case_identifier=group, owning_suite='instrument' if group.startswith('instruments/') else 'physics',
            configuration_generator=sorted({r['generator'] for r in cases}), executable='explicitly selected icarion_main',
            analyzer='validation/scripts/' + analyzer, expected_case_count=1 if group == 'twims_fieldsolver_example' else expected,
            expected_configuration_count=expected,
            cases=[r['path'] for r in cases], physical_observable=observable, reference=reference,
            existing_acceptance_criterion=criterion,
            required_dependencies=['Selected build, repository species database, Python analysis dependencies'] +
                (['Matching interaction_potential_precompute and CTest build; run-local generated IPM samples'] if group == 'ipm' else []) +
                (['Eight generated FieldSolver configs; same selected executable for preprocessing'] if group == 'twims_fieldsolver_example' else []),
            execution_status='NOT_RUN', analysis_status='NOT_RUN', physical_validation_status='NOT_ESTABLISHED',
            release_relevance='DIAGNOSTIC' if diagnostic else 'MANDATORY_SCOPED_CAMPAIGN', mandatory_execution=True,
            configuration_readiness='READY' if all(r['schema_valid'] == 'TRUE' for r in cases) else 'NOT_READY',
            known_limitations=['No full physical campaign in this repair; schema/dry-run are not physical acceptance.'] +
                (['Nine configurations represent eight prerequisite solves plus ONE trajectory run.'] if group == 'twims_fieldsolver_example' else [])))
    for name, prefix, expected, relevance in [
        ('legacy_performance', 'generated/performance/', 24, 'INCOMPATIBLE'),
        ('legacy_generated_sc', 'generated/spacecharge/', 8, 'INCOMPATIBLE'),
        ('historical_quadrupole', 'validation/configs/instruments/quadrupole_old_partial/', 72, 'HISTORICAL'),
        ('disconnected_transport', 'validation/configs/physics/transport/', 162, 'HISTORICAL')]:
        cases = [r['path'] for r in rows if r['path'].startswith(prefix)]
        if len(cases) != expected:
            raise ValueError(f'Historical/incompatible inventory changed: {name}')
        groups.append(dict(case_identifier=name, owning_suite='legacy', configuration_generator=prefix,
            executable=None, analyzer=None, expected_case_count=expected, cases=cases, physical_observable=None,
            reference=None, existing_acceptance_criterion=None, required_dependencies=[], execution_status='NOT_RUN',
            analysis_status='NOT_RUN', physical_validation_status='NOT_ESTABLISHED', release_relevance=relevance,
            mandatory_execution=False, configuration_readiness='NOT_READY',
            known_limitations=['Preserved, not silently migrated; no current validation-coverage claim.']))
    for group in groups:
        if group['case_identifier'] == 'twims_fieldsolver_example':
            group['prerequisite_configurations'] = [p for p in group['cases'] if '/twims40_phase' in p]
            group['cases'] = [p for p in group['cases'] if '/twims40_phase' not in p]
    scope = dict(schema_version=1, status='INFRASTRUCTURE_READY_NOT_CAMPAIGN_ACCEPTANCE', groups=groups,
                 mandatory_release_gate='Separate existing validation/scripts/fieldsolver/release_acceptance.py; not expanded by B1',
                 future_work=['Independent quantitative reaction/thermalization criteria, diffusion uncertainty, analytical SC references'])
    (output / 'B1_FINAL_SCOPE.json').write_text(json.dumps(scope, indent=2) + '\n')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--icarion-bin", type=Path)
    args = parser.parse_args(argv)
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    validator = load("b1_schema", ROOT / "schema/validator.py").IcarionConfigValidator(ROOT / "schema")
    original = json.loads((Path(__file__).parent / "diagnostics/schema_results.json").read_text())
    rows = []

    def add(path, identity, category, runner, relevance, generator="NONE", status="UNMODIFIED", equivalent="NOT_VERIFIED"):
        row = dict.fromkeys(COLUMNS, "UNKNOWN")
        row.update(path=identity, classification=category, generator=generator,
                   referencing_runner=runner, release_relevance=relevance,
                   historical_version="UNKNOWN", runtime_dry_run="NOT_RUN",
                   migration_status=status, physical_equivalence_verified=equivalent)
        if not path.is_file():
            row.update(schema_valid="MISSING", migration_required="YES", unresolved_issue="Missing referenced configuration")
        else:
            config = json.loads(path.read_text())
            if "simulation" not in config and "fieldsolver" not in config:
                row.update(schema_valid="NOT_APPLICABLE", migration_required="NO", unresolved_issue="Auxiliary; not simulation schema")
            else:
                valid, errors = validator.validate_config(config)
                row.update(schema_valid=str(valid).upper(), migration_required="NO" if valid else "YES",
                           unresolved_issue="; ".join(errors) or "Effective parameters are not all exposed by dry-run")
                if args.icarion_bin and category in ("A", "B") and "simulation" in config:
                    result = subprocess.run([str(args.icarion_bin.resolve()), str(path), "--dry-run"],
                                            cwd=ROOT, capture_output=True, text=True, timeout=30)
                    log = output / f"dry-run-{len(rows):04d}.log"
                    log.write_text(result.stdout + result.stderr)
                    row["runtime_dry_run"] = "PASS" if result.returncode == 0 else "FAIL"
        rows.append(row)

    for item in original:
        path = Path(item["path"])
        category, runner, relevance = classify(path)
        add(ROOT / path, str(path), category, runner, relevance)

    instrument_migration = load("b1_instrument_migration", SCRIPTS / "instrumentation/prepare_config.py")
    for item in original:
        source = ROOT / item["path"]
        is_sc = '/physics/spacecharge/' in item['path']
        if ("/instruments/" not in item["path"] and not is_sc) or "/quadrupole_old_partial/" in item["path"]:
            continue
        config = instrument_migration.migrate(json.loads(source.read_text()), source, 4)
        group = 'spacecharge_ims' if is_sc else 'instruments/' + source.parent.name
        folder = output / group
        folder.mkdir(parents=True, exist_ok=True)
        config["output"]["folder"] = str(folder / source.stem)
        path = folder / source.name
        path.write_text(json.dumps(config, indent=2))
        add(path, "generated/" + group + "/" + source.name,
            "B" if is_sc else "A", "run_physics_suite.sh spacecharge" if is_sc else "run_instrument_tests.sh", "DIAGNOSTIC_ONLY" if is_sc else "SCOPED_INSTRUMENT",
            "instrumentation/prepare_config.py", "MIGRATED", "SOURCE_REVIEW")

    # Materialize only safe generators, in new audit output folders.
    for name, rel, category in (
        ("performance", "performance/generate_performance_configs.py", "B"),
        ("spacecharge", "instrumentation/configs/generate_spacecharge_configs.py", "B"),
        ("thermalization", "thermalization/generate_thermalization_configs.py", "A"),
    ):
        module = load("b1_gen_" + name, SCRIPTS / rel)
        folder = output / name
        with contextlib.redirect_stdout(io.StringIO()):
            module.main(["--output-dir", str(folder)])
        for path in sorted(folder.glob("*.json")):
            add(path, f"generated/{name}/{path.name}", category,
                "generator; runner consumes checked-in snapshot unless explicitly selected",
                "SCOPED_PHYSICS" if category == "A" else "DIAGNOSTIC_ONLY",
                "validation/scripts/" + rel,
                "MIGRATED" if name == "thermalization" else "INCOMPATIBLE_GEOMETRY",
                "SOURCE_REVIEW" if name == "thermalization" else "NO")

    reactions = load("b1_reactions", SCRIPTS / "physics/validate_reaction_kinetics.py")
    for scenario in reactions.SCENARIOS.values():
        for run in scenario.runs:
            path = output / "reactions" / run.config_path.name
            reactions.prepare_config_for_run(run.config_path, output / "reaction-results" / scenario.key, path)
            add(path, "generated/reactions/" + path.name, "A", "physics/validate_reaction_kinetics.py SCENARIOS",
                "SCOPED_PHYSICS", "physics/validate_reaction_kinetics.py prepare_config_for_run", "MIGRATED", "SOURCE_REVIEW")

    mobility = load("b1_mobility", SCRIPTS / "physics/validate_gas_mixture_mobility.py")
    for mixture in mobility.test_mixtures:
        path = output / (mixture["name"] + ".json")
        mobility.create_config(mixture["name"], mixture["He"], mixture["N2"], path)
        add(path, "generated/mobility/" + path.name, "A", "run_physics_suite.sh gas_mixture_mobility",
            "SCOPED_PHYSICS", "physics/validate_gas_mixture_mobility.py", "MIGRATED", "SOURCE_REVIEW")

    def generated(target, config, filename):
        folder = output / target
        folder.mkdir(exist_ok=True)
        path = folder / filename
        path.write_text(json.dumps(config, indent=2))
        add(path, f"generated/{target}/{filename}", "A" if target != "diffusion_einstein" else "B",
            "run_physics_suite.sh", "SCOPED_PHYSICS" if target != "diffusion_einstein" else "DIAGNOSTIC_ONLY",
            f"physics/validate_{target}.py", "MIGRATED" if target in ("ou_comparison", "combined_drift", "diffusion_einstein") else "CURRENT_GENERATOR",
            "SOURCE_AND_BOUNDED_RUNTIME" if target in ("combined_drift", "diffusion_einstein") else "SOURCE_REVIEW" if target == "ou_comparison" else "NOT_VERIFIED")

    # Capture the exact default transport selection by replacing only its
    # process boundary. No simulator or plotter is called.
    for target in ("gas_flow_transport", "combined_drift"):
        module = load("b1_" + target, SCRIPTS / f"physics/validate_{target}.py")
        folder = output / target
        folder.mkdir()
        module.RESULTS_DIR = folder
        def capture(name, config, target=target):
            generated(target, config, name)
            return None
        module.run_simulation = capture
        module.plot_results = lambda results: None
        with contextlib.redirect_stdout(io.StringIO()):
            module.run_validation()

    module = load("b1_mix_thermal", SCRIPTS / "physics/validate_mixture_thermalization.py")
    folder = output / "mixture_thermalization"
    folder.mkdir()
    module.RESULTS_DIR = folder
    for mixture in module.test_mixtures:
        path = folder / (mixture["name"] + ".json")
        module.create_config(mixture["name"], mixture["He"], mixture["N2"], path)
        add(path, "generated/mixture_thermalization/" + path.name, "A", "run_physics_suite.sh",
            "SCOPED_PHYSICS", "physics/validate_mixture_thermalization.py", "MIGRATED", "SOURCE_REVIEW")

    module = load("b1_ou", SCRIPTS / "physics/validate_ou_comparison.py")
    for model in module.MODELS:
        name = model["collision_model"]
        generated("ou_comparison", module._build_config(model, name + ".h5"), name + ".json")
    module = load("b1_tims", SCRIPTS / "physics/validate_tims_elution.py")
    generated("tims_elution", module.create_config("tims.h5"), "tims.json")

    module = load("b1_diffusion", SCRIPTS / "physics/validate_diffusion_einstein.py")
    previous_argv = sys.argv
    try:
        sys.argv = ["inventory-defaults"]
        defaults = module.parse_args()
    finally:
        sys.argv = previous_argv
    for model in defaults.models:
        for species in defaults.species:
            name = model + "_" + species
            config = module._create_config(species, model, defaults.gas_species, defaults.pressure_pa,
                                           defaults.temperature_k, defaults.total_time_s, defaults.dt_s,
                                           defaults.write_interval, defaults.ion_count, name + ".h5")
            generated("diffusion_einstein", config, name + ".json")

    def default_args(module):
        previous = sys.argv
        try:
            sys.argv = ["inventory-defaults"]
            return module.parse_args()
        finally:
            sys.argv = previous

    module = load("b1_output", SCRIPTS / "physics/validate_output_diagnostics_e2e.py")
    defaults = default_args(module)
    for case, mode in (("primary", "minimal"), ("full", "full"), ("embed_cap", "minimal")):
        config = (module.prepare_cap_config(defaults, output / "output_diagnostics_e2e", case + ".h5")
                  if case == "embed_cap" else module.build_config(defaults, output / "output_diagnostics_e2e", case + ".h5", mode))
        generated("output_diagnostics_e2e", config, case + ".json")
        if case == "embed_cap":
            rows[-1]["unresolved_issue"] = f"Execution requires ICARION_HDF5_MAX_EMBED_BYTES={defaults.embed_cap_bytes}"

    module = load("b1_multi", SCRIPTS / "physics/validate_multi_event_mode.py")
    defaults = default_args(module)
    base = module.build_config(defaults, "unused.h5")
    cases = [("single_event_baseline", False, defaults.dt_s), ("multi_event_enabled", True, defaults.dt_s)]
    for dt in sorted({float(v) for v in defaults.convergence_dt_values.split(',')} | {defaults.convergence_reference_dt}):
        cases.extend((f"conv_{mode}_{dt:.12g}", enabled, dt) for mode, enabled in (("single", False), ("multi", True)))
    for case, enabled, dt in cases:
        config = copy.deepcopy(base)
        config["simulation"]["dt_s"] = dt
        config["physics"]["collision_multi_event_mode"] = enabled
        if enabled:
            config["physics"]["collision_max_events_per_step"] = defaults.max_events if case == "multi_event_enabled" else defaults.convergence_recommended_max_events
        config["output"].update(folder=str(output / "multi_event_mode"), trajectory_file=case + ".h5")
        generated("multi_event_mode", config, case + ".json")

    module = load("b1_ipm", SCRIPTS / "physics/validate_ipm.py")
    defaults = default_args(module)
    folder = output / "ipm"
    folder.mkdir()
    path = folder / "ipm_validation.json"
    sample = folder / "precomputed_ipm" / f"{defaults.species}_ipm_samples_{defaults.gas}.h5"
    module.write_runtime_config(defaults, path, folder, sample)
    add(path, "generated/ipm/ipm_validation.json", "A", "run_physics_suite.sh ipm", "SCOPED_PHYSICS",
        "physics/validate_ipm.py", "CURRENT_GENERATOR")
    rows[-1]["unresolved_issue"] = "Runtime requires run-local samples from precompute_ipm; CTests require matching --build-dir. Dry-run does not initialize collisions."

    # The existing TWIMS generator requires a directory under its repository.
    # Generate only configs, never run its FieldSolver or trajectory campaign.
    twims = ROOT / "tmp" / ("b1-twims-" + output.name + '-' + hashlib.sha256(str(output).encode()).hexdigest()[:8])
    if twims.exists():
        raise FileExistsError(twims)
    subprocess.run([sys.executable, str(ROOT / "tools/generate_twims_ring_array_example.py"),
                    "--output-dir", str(twims)], cwd=ROOT, check=True, capture_output=True, text=True)
    for path in sorted(twims.glob("*.json")):
        add(path, "generated/twims_fieldsolver_example/" + path.name, "A", "run_physics_suite.sh twims",
            "SCOPED_PHYSICS", "tools/generate_twims_ring_array_example.py", "CURRENT_GENERATOR")
        if 'fieldsolver' in json.loads(path.read_text()):
            rows[-1]['runtime_dry_run'] = 'NOT_RUN'
            rows[-1]['unresolved_issue'] = 'Standalone FieldSolver schema checked; normal simulation --dry-run does not initialize its preprocessing solves'
    for row in rows:
        if row['path'].startswith('validation/configs/') and (row['classification'] == 'A' or '/physics/spacecharge/' in row['path']):
            row['migration_status'] = 'RUN_COPY_MIGRATED'
            row['migration_required'] = 'NO_HISTORICAL_EDIT'
            row['unresolved_issue'] += '; source snapshot preserved; schema-valid run-copy representation available'
        if row['path'].startswith(('generated/instruments/', 'generated/thermalization/')):
            row['physical_equivalence_verified'] = 'SOURCE_AND_REPRESENTATIVE_RUNTIME'
    write_scope(rows, output)
    with (output / "B1_CONFIGURATION_INVENTORY.csv").open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps({"rows": len(rows), "output": str(output)}))
    return rows


if __name__ == "__main__":
    main()
