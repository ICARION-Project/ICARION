#!/bin/bash
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
# Unified entrypoint for ICARION instrument validation suites.
# Runs isolated per-case executions and the existing instrument analyzers.

set -euo pipefail

usage() {
  cat <<'EOF'
Usage: ./scripts/run_instrument_tests.sh [options] <instrument> [instrument-args]

Options:
  -j, --jobs <N>          Number of concurrent simulations (default: 2)
  -t, --threads <N>       Threads passed to icarion_main (default: 4)
  -b, --binary <path>     Path to icarion_main (default: ../build/src/icarion_main)
  -c, --config-dir <dir>  Override config directory
  -o, --output-root <dir> Override log/output root for this run (must be new)
  -h, --help              Show this help message

Examples:
  ./scripts/run_instrument_tests.sh ims
  ./scripts/run_instrument_tests.sh -j 4 quadrupole

The IMS and Quadrupole compatibility wrappers use this same execution path.
Analysis success is distinct from quantitative physical acceptance.
EOF
}

normalize_instrument() {
  local raw="${1,,}"
  case "$raw" in
    ims|ion-mobility|ionmobility)
      printf '%s' "ims"
      ;;
    quadrupole|quad|quadrupole_stability)
      printf '%s' "quadrupole"
      ;;
    fticr|ft-icr)
      printf '%s' "fticr"
      ;;
    lqit)
      printf '%s' "lqit"
      ;;
    orbitrap)
      printf '%s' "orbitrap"
      ;;
    tof)
      printf '%s' "tof"
      ;;
    *)
      printf '%s' "$raw"
      ;;
  esac
}

require_positive_integer() {
  local value="$1"
  local label="$2"
  if ! [[ "$value" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: $label must be a positive integer (got '$value')." >&2
    exit 1
  fi
}

to_abs_path() {
  local path="$1"
  if [[ -z "$path" ]]; then
    return 1
  fi
  if [[ "$path" = /* ]]; then
    printf '%s' "$path"
  else
    printf '%s/%s' "$(pwd)" "$path"
  fi
}

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
VALIDATION_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="$(cd "$VALIDATION_DIR/.." && pwd)"
DEFAULT_BINARY="${ICARION_BIN:-$REPO_ROOT/build/src/icarion_main}"
DEFAULT_CONFIG_ROOT="$VALIDATION_DIR/configs/instruments"
DEFAULT_OUTPUT_ROOT="$VALIDATION_DIR/runs/instruments-$(date +%Y%m%d-%H%M%S-%N)"

JOBS=2
THREADS=4
CONFIG_OVERRIDE=""
OUTPUT_OVERRIDE=""
BINARY_OVERRIDE=""
CUSTOM_OPTIONS_USED=false

while [[ $# -gt 0 ]]; do
  case "$1" in
    -j|--jobs)
      [[ $# -lt 2 ]] && usage && exit 1
      JOBS="$2"
      CUSTOM_OPTIONS_USED=true
      shift 2
      ;;
    -t|--threads)
      [[ $# -lt 2 ]] && usage && exit 1
      THREADS="$2"
      CUSTOM_OPTIONS_USED=true
      shift 2
      ;;
    -b|--binary)
      [[ $# -lt 2 ]] && usage && exit 1
      BINARY_OVERRIDE="$2"
      CUSTOM_OPTIONS_USED=true
      shift 2
      ;;
    -c|--config-dir)
      [[ $# -lt 2 ]] && usage && exit 1
      CONFIG_OVERRIDE="$2"
      CUSTOM_OPTIONS_USED=true
      shift 2
      ;;
    -o|--output-root)
      [[ $# -lt 2 ]] && usage && exit 1
      OUTPUT_OVERRIDE="$2"
      CUSTOM_OPTIONS_USED=true
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    --)
      shift
      break
      ;;
    -*)
      echo "Unknown option: $1" >&2
      usage
      exit 1
      ;;
    *)
      break
      ;;
  esac
done

if [[ $# -lt 1 ]]; then
  usage
  exit 1
fi

RAW_INSTRUMENT="$1"
shift
INSTRUMENT_ARGS=("$@")
INSTRUMENT="$(normalize_instrument "$RAW_INSTRUMENT")"

require_positive_integer "$JOBS" "jobs"
require_positive_integer "$THREADS" "threads"

if [[ ${#INSTRUMENT_ARGS[@]} -gt 0 ]]; then
  echo "ERROR: Extra arguments '${INSTRUMENT_ARGS[*]}' are not supported in generic mode." >&2
  exit 1
fi

if [[ -n "$BINARY_OVERRIDE" ]]; then
  ICARION_BIN="$(to_abs_path "$BINARY_OVERRIDE")"
else
  ICARION_BIN="$DEFAULT_BINARY"
fi
if [[ ! -x "$ICARION_BIN" ]]; then
  echo "ERROR: ICARION binary not found or not executable: $ICARION_BIN" >&2
  echo "Build it via: cd \"$REPO_ROOT\"/build && make -j\$(nproc)" >&2
  exit 1
fi

if [[ -n "$CONFIG_OVERRIDE" ]]; then
  CONFIG_DIR="$(to_abs_path "$CONFIG_OVERRIDE")"
else
  CONFIG_DIR="$DEFAULT_CONFIG_ROOT/$INSTRUMENT"
fi
if [[ ! -d "$CONFIG_DIR" ]]; then
  echo "ERROR: Config directory not found: $CONFIG_DIR" >&2
  exit 1
fi
CONFIG_DIR="$(cd "$CONFIG_DIR" && pwd)"
python3 "$SCRIPT_DIR/check_required_configs.py" "$CONFIG_DIR"

if [[ -n "$OUTPUT_OVERRIDE" ]]; then
  OUTPUT_ROOT="$(to_abs_path "$OUTPUT_OVERRIDE")"
else
  OUTPUT_ROOT="$DEFAULT_OUTPUT_ROOT/$INSTRUMENT"
fi
mkdir -p "$(dirname "$OUTPUT_ROOT")"
mkdir "$OUTPUT_ROOT"
OUTPUT_ROOT="$(cd "$OUTPUT_ROOT" && pwd)"
SESSION_STAMP="$(date +%Y%m%d_%H%M%S)"
SESSION_LOG_DIR="$OUTPUT_ROOT/run_logs/$SESSION_STAMP"
mkdir -p "$SESSION_LOG_DIR"

mapfile -t CONFIG_FILES < <(find "$CONFIG_DIR" -type f -name '*.json' | sort)
CONFIG_TOTAL=${#CONFIG_FILES[@]}
if [[ $CONFIG_TOTAL -eq 0 ]]; then
  echo "ERROR: No JSON configs found under $CONFIG_DIR" >&2
  exit 1
fi

printf '==============================================\n'
printf 'ICARION Instrument Validation (generic mode)\n'
printf '==============================================\n'
printf 'Instrument : %s\n' "$INSTRUMENT"
printf 'Configs    : %s\n' "$CONFIG_DIR"
printf 'Binary     : %s\n' "$ICARION_BIN"
printf 'Jobs       : %s\n' "$JOBS"
printf 'Threads    : %s\n' "$THREADS"
printf 'Log dir    : %s\n' "$SESSION_LOG_DIR"
printf 'Started    : %s\n' "$(date)"
printf 'Total runs : %d\n' "$CONFIG_TOTAL"
printf '==============================================\n\n'

PASSED=0
FAILED=0
declare -a FAILED_CONFIGS=()
declare -a RUNNING_PIDS=()
ACTIVE_JOBS=0
STATUS_LOG="$SESSION_LOG_DIR/status.tsv"
: >"$STATUS_LOG"

cleanup() {
  if [[ ${#RUNNING_PIDS[@]} -gt 0 ]]; then
    kill "${RUNNING_PIDS[@]}" 2>/dev/null || true
  fi
}
trap cleanup INT TERM

run_config() {
  local config="$1"
  local ordinal="$2"
  local total="$3"
  local name
  name="$(basename "$config" .json)"
  local effective_config="$config"
  local case_output="$OUTPUT_ROOT/$name"
  mkdir "$case_output" || return 1
  local stdout_log="$SESSION_LOG_DIR/${name}_stdout.log"
  local stderr_log="$SESSION_LOG_DIR/${name}_stderr.log"

  # Snapshot config and override output.folder into OUTPUT_ROOT so generic mode
  # does not clobber committed baselines and so run-dir outputs stay contained.
  if command -v python3 >/dev/null 2>&1; then
    local snapshot_cfg="$SESSION_LOG_DIR/${name}.run_config.json"
    REPO_ROOT="$REPO_ROOT" \
    CASE_THREADS="$THREADS" \
    CASE_BINARY="$ICARION_BIN" \
    OUT_DIR="$case_output" \
    python3 - "$config" "$snapshot_cfg" <<'PY' || return 1
import json
import hashlib
import os
import sys
from pathlib import Path

src = Path(sys.argv[1])
dst = Path(sys.argv[2])
repo_root = Path(os.environ["REPO_ROOT"]).resolve()
out_dir = Path(os.environ["OUT_DIR"]).resolve()

with src.open("r", encoding="utf-8") as handle:
    cfg = json.load(handle)
sys.path.insert(0, str(repo_root / "validation/scripts/instrumentation"))
from prepare_config import migrate
cfg = migrate(cfg, src, int(os.environ["CASE_THREADS"]))

output = cfg.get("output") or {}
trajectory = Path(output.get("trajectory_file", "trajectory.h5"))
if trajectory.is_absolute() or ".." in trajectory.parts:
    raise ValueError("Trajectory output must remain within the new case directory")
output["folder"] = str(out_dir)
cfg["output"] = output

for key in ("species_database_path", "species_database", "reaction_database", "reaction_database_path"):
    if key in cfg and isinstance(cfg[key], str):
        p = Path(cfg[key])
        if not p.is_absolute():
            cfg[key] = str((src.resolve().parent / p).resolve())

dst.parent.mkdir(parents=True, exist_ok=True)
with dst.open("w", encoding="utf-8") as handle:
    json.dump(cfg, handle, indent=2)
    handle.write("\n")
binary = Path(os.environ['CASE_BINARY']).resolve()
with (out_dir / 'manifest.json').open('x') as handle:
    json.dump(dict(binary=str(binary), binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                   source_config_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
                   effective_config_sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),
                   threads=int(os.environ['CASE_THREADS'])), handle, indent=2)
PY
    effective_config="$snapshot_cfg"
    python3 "$REPO_ROOT/schema/validator.py" "$effective_config" >"$SESSION_LOG_DIR/${name}.schema.log" 2>&1 || return 1
  fi

  [[ "$effective_config" != "$config" ]] || return 1

  printf '[%s] [%d/%d] Starting %s\n' "$(date '+%H:%M:%S')" "$ordinal" "$total" "$name"
  if (cd "$REPO_ROOT" && "$ICARION_BIN" "$effective_config" --threads "$THREADS" >"$stdout_log" 2>"$stderr_log"); then
    printf '[%s] [%d/%d] ✅ %s\n' "$(date '+%H:%M:%S')" "$ordinal" "$total" "$name"
    echo 0 >"$SESSION_LOG_DIR/$name.exitcode"
    python3 "$SCRIPT_DIR/instrumentation/analyze_case.py" "$INSTRUMENT" "$effective_config" \
      "$SESSION_LOG_DIR/$name.analysis.json" >"$SESSION_LOG_DIR/$name.analysis.stdout" 2>"$SESSION_LOG_DIR/$name.analysis.stderr"
    return $?
  else
    echo "$?" >"$SESSION_LOG_DIR/$name.exitcode"
    printf '[%s] [%d/%d] ❌ %s\n' "$(date '+%H:%M:%S')" "$ordinal" "$total" "$name"
    tail -n 20 "$stderr_log" >&2 || true
    return 1
  fi
}

for idx in "${!CONFIG_FILES[@]}"; do
  config="${CONFIG_FILES[$idx]}"
  ordinal=$((idx + 1))
  (
    if run_config "$config" "$ordinal" "$CONFIG_TOTAL"; then status=0; else status=$?; fi
    printf '%s\t%d\t%s\n' "$$" "$status" "$config" >>"$STATUS_LOG"
    exit "$status"
  ) &
  pid=$!
  RUNNING_PIDS+=("$pid")
  ((ACTIVE_JOBS+=1))

  if [[ $ACTIVE_JOBS -ge $JOBS ]]; then
    wait -n || true
    ((ACTIVE_JOBS-=1)) || true
  fi
done

while [[ $ACTIVE_JOBS -gt 0 ]]; do
  wait -n || true
  ((ACTIVE_JOBS-=1)) || true
done

while IFS=$'\t' read -r pid status config; do
  if [[ -z "$pid" ]]; then
    continue
  fi
  if [[ "$status" -eq 0 ]]; then
    ((PASSED+=1))
  else
    ((FAILED+=1))
    FAILED_CONFIGS+=("$config")
  fi
done <"$STATUS_LOG" || true

# Retain all process and analysis records.

SUCCESS_RATE=$(awk -v p="$PASSED" -v t="$CONFIG_TOTAL" 'BEGIN { if (t == 0) { print "0.0" } else { printf "%.1f", (p/t)*100 } }')

printf '\n==============================================\n'
printf 'Validation summary\n'
printf '==============================================\n'
printf 'Total configs : %d\n' "$CONFIG_TOTAL"
printf 'Passed        : %d\n' "$PASSED"
printf 'Failed        : %d\n' "$FAILED"
printf 'Success rate  : %s%%%%\n' "$SUCCESS_RATE"
printf 'Logs captured : %s\n' "$SESSION_LOG_DIR"
printf 'Finished      : %s\n' "$(date)"
printf '==============================================\n'

if [[ $FAILED -gt 0 || $PASSED -ne $CONFIG_TOTAL ]]; then
  printf '\nFailed configurations:\n'
  for cfg in "${FAILED_CONFIGS[@]}"; do
    printf '  - %s\n' "$(basename "$cfg")"
  done
  printf '\nReview stderr logs under %s for details.\n' "$SESSION_LOG_DIR"
fi

printf "\nNote: Simulation outputs follow each config's 'output.folder'.\n"
if [[ $FAILED -eq 0 && $PASSED -eq $CONFIG_TOTAL ]]; then
  STATUS="OK"
else
  STATUS="FAIL"
fi
printf 'Generic runner exit status: %s\n' "$STATUS"

python3 - "$SESSION_LOG_DIR" "$OUTPUT_ROOT" "$CONFIG_TOTAL" "$PASSED" "$ICARION_BIN" <<'PY'
import hashlib
import json
import sys
from pathlib import Path
logs, output = map(Path, sys.argv[1:3])
expected, passed = map(int, sys.argv[3:5])
codes = [int(p.read_text()) for p in logs.glob("*.exitcode")]
analyses = [json.loads(p.read_text()) for p in logs.glob("*.analysis.json")]
report = dict(expected=expected, attempted=len(codes), executed=codes.count(0),
              valid_output=sum(r["valid_output"] for r in analyses),
              analyzed=sum(r["analyzed"] for r in analyses),
              physically_validated=sum(r["physical_status"] == "PHYSICAL_VALIDATION_PASS" for r in analyses),
              failed=expected-passed, skipped=0,
              binary=str(Path(sys.argv[5]).resolve()),
              binary_sha256=hashlib.sha256(Path(sys.argv[5]).read_bytes()).hexdigest(),
              complete=expected > 0 and passed == expected,
              analysis=analyses)
with (output / "summary.json").open("x") as handle:
    json.dump(report, handle, indent=2, allow_nan=False)
PY

if [[ $FAILED -gt 0 || $PASSED -ne $CONFIG_TOTAL ]]; then
  exit 1
fi
