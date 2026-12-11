#!/bin/bash
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
# Single thermalization config runner (invokes icarion_main)
# Usage: ./test_single_config.sh path/to/config.json

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 <config.json>" >&2
    exit 1
fi

CONFIG="$1"
if [[ ! -f "$CONFIG" ]]; then
    echo "Error: Config file '$CONFIG' not found" >&2
    exit 1
fi

ICARION_ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
ICARION_BIN="${ICARION_BIN:-$ICARION_ROOT/build/src/icarion_main}"
THERM_THREADS=${THERM_THREADS:-1}
export OMP_NUM_THREADS="$THERM_THREADS"
if [[ ! -x "$ICARION_BIN" ]]; then
    echo "Error: icarion_main not found or not executable at '$ICARION_BIN'" >&2
    exit 1
fi

TEST_NAME=$(basename "$CONFIG" .json)
if [[ -n "${THERM_CASE_OUTPUT_DIR:-}" ]]; then
    OUTPUT_DIR="$THERM_CASE_OUTPUT_DIR"
elif [[ -n "${ICARION_VALIDATION_RUN_DIR:-}" ]]; then
    OUTPUT_DIR="$ICARION_VALIDATION_RUN_DIR/results/physics/thermalization_single/${TEST_NAME}_$(date +%Y%m%d_%H%M%S)"
else
    OUTPUT_DIR="$ICARION_ROOT/validation/results/thermalization_single/${TEST_NAME}_$(date +%Y%m%d_%H%M%S)"
fi
mkdir -p "$(dirname "$OUTPUT_DIR")"
mkdir "$OUTPUT_DIR"
ICARION_THERM_ROOT="$ICARION_ROOT" ICARION_THERM_BINARY="$ICARION_BIN" ICARION_THERM_THREADS="$THERM_THREADS" python3 - "$CONFIG" "$OUTPUT_DIR" <<'PY'
import json
import hashlib
import os
import sys
from pathlib import Path
source, output = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
config = json.loads(source.read_text())
# The runner's script location, not another developer tree, selects the inputs.
repo = Path(os.environ["ICARION_THERM_ROOT"])
sys.path.insert(0, str(repo / "validation/scripts/thermalization"))
from database_identity import LOCAL_DATABASE, database_provenance
selected = config.get("species_database", str(LOCAL_DATABASE))
if selected not in (str(LOCAL_DATABASE), "/home/chsch95/ICARION/data/species_database_v1.json"):
    raise ValueError("Unreviewed thermalization database; explicit input-equivalence review required")
config["species_database"] = str(LOCAL_DATABASE)
provenance = database_provenance(config)
(output / "database_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
for domain in config["domains"]:
    env = domain.get("environment", domain.get("env", {}))
    # The legacy singleton array is ignored by the loader, whose default is He.
    # Only this exact historical case is equivalent to an explicit He string.
    if env.get("gas_species") == ["He"]:
        env["gas_species"] = "He"
    fields = domain.get("fields", {})
    for key in ("electric", "magnetic"):
        if fields.get(key) == {"type": "none"}:
            del fields[key]  # Both representations select the default zero field.
config.setdefault("output", {})["folder"] = str(output)
trajectory = Path(config["output"].get("trajectory_file", "trajectory.h5"))
if trajectory.is_absolute() or ".." in trajectory.parts:
    raise ValueError("trajectory_file must remain inside the fresh output directory")
for key in ("species_database", "reaction_database"):
    if key in config and not Path(config[key]).is_absolute():
        config[key] = str((source.parent / config[key]).resolve())
(output / "config.json").write_text(json.dumps(config, indent=2) + "\n")
(output / "source_config.sha256").write_text(hashlib.sha256(source.read_bytes()).hexdigest() + "\n")
binary = Path(os.environ['ICARION_THERM_BINARY']).resolve()
with (output / 'manifest.json').open('x') as handle:
    json.dump(dict(binary=str(binary), binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                   source_config_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                   effective_config_sha256=hashlib.sha256((output / 'config.json').read_bytes()).hexdigest(),
                   threads=int(os.environ['ICARION_THERM_THREADS'])), handle, indent=2)
PY

echo "==========================================="
echo "Thermalization single test"
echo "Config   : $CONFIG"
echo "Output   : $OUTPUT_DIR"
echo "Binary   : $ICARION_BIN"
echo "Threads  : $THERM_THREADS"
echo "Timestamp: $(date)"
echo "==========================================="

START_TIME=$(date +%s)
if (cd "$ICARION_ROOT" && "$ICARION_BIN" "$OUTPUT_DIR/config.json" --threads "$THERM_THREADS" >"$OUTPUT_DIR/simulation.log" 2>&1); then
    echo 0 >"$OUTPUT_DIR/simulation.exitcode"
    if ! python3 - "$OUTPUT_DIR/config.json" >>"$OUTPUT_DIR/simulation.log" 2>&1 <<'PY'
import json
import sys
from pathlib import Path
import h5py
import numpy as np
config = json.loads(Path(sys.argv[1]).read_text())
output = config["output"]
with h5py.File(Path(output["folder"]) / output.get("trajectory_file", "trajectory.h5"), "r") as handle:
    for key in ("trajectory/positions", "trajectory/time"):
        if key not in handle or handle[key].size == 0:
            raise ValueError(f"Missing or empty output: {key}")
        if not np.all(np.isfinite(handle[key][...])):
            raise ValueError(f"Nonfinite output: {key}")
    times = handle["trajectory/time"][...]
    if times.ndim != 1 or len(times) < 2 or not np.all(np.diff(times) > 0):
        raise ValueError("Expected increasing trajectory times")
Path(output["folder"]).joinpath("output.valid").touch(exist_ok=False)
PY
    then
        echo "Status: EXECUTION_FAIL (missing or malformed HDF5 output)" >"$OUTPUT_DIR/status.txt"
        exit 1
    fi
    if ! python3 "$ICARION_ROOT/validation/scripts/thermalization/analyze_thermalization_complete.py" \
        --case-report "$OUTPUT_DIR/config.json" "$OUTPUT_DIR/analysis.json" \
        >"$OUTPUT_DIR/analysis.stdout" 2>"$OUTPUT_DIR/analysis.stderr"; then
        echo "Status: EXECUTION_PASS; ANALYSIS_FAIL; PHYSICAL_VALIDATION_NOT_ESTABLISHED" >"$OUTPUT_DIR/status.txt"
        exit 1
    fi
    END_TIME=$(date +%s)
    RUNTIME=$((END_TIME - START_TIME))
    echo "✅ SUCCESS (${RUNTIME}s)"
    echo "Status: EXECUTION_PASS" >"$OUTPUT_DIR/status.txt"
    echo "Analysis: ANALYSIS_PASS; PHYSICAL_VALIDATION_NOT_ESTABLISHED" >>"$OUTPUT_DIR/status.txt"
    echo "Runtime: ${RUNTIME}s" >>"$OUTPUT_DIR/status.txt"
    echo "Timestamp: $(date)" >>"$OUTPUT_DIR/status.txt"
    exit 0
else
    echo "$?" >"$OUTPUT_DIR/simulation.exitcode"
    END_TIME=$(date +%s)
    RUNTIME=$((END_TIME - START_TIME))
    echo "❌ FAILED (${RUNTIME}s)"
    echo "Status: EXECUTION_FAIL" >"$OUTPUT_DIR/status.txt"
    echo "Runtime: ${RUNTIME}s" >>"$OUTPUT_DIR/status.txt"
    echo "Timestamp: $(date)" >>"$OUTPUT_DIR/status.txt"
    tail -40 "$OUTPUT_DIR/simulation.log" >&2 || true
    exit 1
fi
