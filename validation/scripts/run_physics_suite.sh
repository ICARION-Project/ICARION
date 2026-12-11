#!/bin/bash
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
# Orchestrator for the core physics validation drivers.

set -euo pipefail

ORIGINAL_ARGS=("$@")

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VALIDATION_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="$(cd "$VALIDATION_DIR/.." && pwd)"
THERMALIZATION_RUNNER="$VALIDATION_DIR/scripts/thermalization/run_thermalization_tests.sh"
PHYSICS_SCRIPT_DIR="$VALIDATION_DIR/scripts/physics"
THERMALIZATION_RUNNER_DIR="$(dirname "$THERMALIZATION_RUNNER")"

PYTHON_BIN=${PYTHON_BIN:-python3}
# Default to full sweep to cover all thermalization configs
THERMALIZATION_MODE="full"
ICARION_BIN="${ICARION_BIN:-}"
DRY_RUN=false
CONFIG_JOBS=${CONFIG_JOBS:-8}
SELECTED_TARGETS=()
RUN_ID=${RUN_ID:-""}
RUN_DIR=${RUN_DIR:-""}

AVAILABLE_TARGETS=(
  thermalization
  gas_flow
  combined_drift
  gas_mixture_mobility
  mixture_thermalization
  spacecharge
  reactions
  ipm
  tims
  twims_fieldsolver
  multi_event
  output_diagnostics
  diffusion
  ou_comparison
)

declare -A TARGET_LABELS=(
  [thermalization]="Session 2 thermalization sweep"
  [gas_flow]="Gas flow transport (E=0)"
  [combined_drift]="Combined drift (E + gas flow)"
  [gas_mixture_mobility]="Blanc's law mixture mobility"
  [mixture_thermalization]="Gas mixture thermalization"
  [spacecharge]="Space charge expansion / IMS space charge"
  [reactions]="Reaction kinetics scenarios"
  [ipm]="InteractionPotentialModel validation gates"
  [tims]="TIMS mobility-sorted elution"
  [twims_fieldsolver]="TWIMS FieldSolver preprocessing and runtime scaling"
  [multi_event]="Collision multi-event mode"
  [output_diagnostics]="Minimal output and deep collision diagnostics"
  [diffusion]="Einstein diffusion relation"
  [ou_comparison]="Friction/HSD Ornstein-Uhlenbeck thermalization"
)

print_usage() {
  cat <<'EOF'
Usage: ./run_physics_suite.sh [options] [target ...]

Options:
  --python PATH              Python interpreter to use (default: $PYTHON_BIN)
  --thermalization-mode MODE Mode passed to run_thermalization_tests.sh (quick|subset|full)
  --icarion-bin PATH         Use PATH for every ICARION subprocess in this suite
  --run-id ID                Run identifier (default: YYYYmmdd_HHMMSS)
  --run-dir PATH             Output directory for this run (default: validation/runs/<run-id>)
  --dry-run                  Show the commands without executing them
  --config-jobs N            Max configs to run in parallel (where applicable, default: $CONFIG_JOBS)
  --list                     Show available targets and exit
  -h, --help                 Show this help

Targets (default: all):
  thermalization             ${TARGET_LABELS[thermalization]}
  gas_flow                   ${TARGET_LABELS[gas_flow]}
  combined_drift             ${TARGET_LABELS[combined_drift]}
  gas_mixture_mobility       ${TARGET_LABELS[gas_mixture_mobility]}
  mixture_thermalization     ${TARGET_LABELS[mixture_thermalization]}
  spacecharge                ${TARGET_LABELS[spacecharge]}
  reactions                  ${TARGET_LABELS[reactions]}
  ipm                        ${TARGET_LABELS[ipm]}
  tims                       ${TARGET_LABELS[tims]}
  twims_fieldsolver          ${TARGET_LABELS[twims_fieldsolver]}
  multi_event                ${TARGET_LABELS[multi_event]}
  output_diagnostics         ${TARGET_LABELS[output_diagnostics]}
  diffusion                  ${TARGET_LABELS[diffusion]}
  ou_comparison              ${TARGET_LABELS[ou_comparison]}
EOF
}

normalize_target() {
  local token="${1,,}"
  case "$token" in
    all|suite)
      printf '%s\n' "all"
      ;;
    thermalization|therm|session2)
      printf '%s\n' "thermalization"
      ;;
    gas-flow|gas_flow|gasflow)
      printf '%s\n' "gas_flow"
      ;;
    combined-drift|combined_drift|drift)
      printf '%s\n' "combined_drift"
      ;;
    gas-mixture|gas_mixture|mixture-mobility|blanc|mobility)
      printf '%s\n' "gas_mixture_mobility"
      ;;
    mixture-thermalization|mixture_thermalization|mix-therm)
      printf '%s\n' "mixture_thermalization"
      ;;
    spacecharge|space-charge|sc)
      printf '%s\n' "spacecharge"
      ;;
    reactions|reaction|kinetics)
      printf '%s\n' "reactions"
      ;;
    ipm|interaction-potential|interaction_potential|interactionpotential)
      printf '%s\n' "ipm"
      ;;
    tims|tims-elution|tims_elution)
      printf '%s\n' "tims"
      ;;
    twims|twims-fieldsolver|twims_fieldsolver|travelling-wave|traveling-wave)
      printf '%s\n' "twims_fieldsolver"
      ;;
    multi-event|multi_event|multi)
      printf '%s\n' "multi_event"
      ;;
    output-diagnostics|output_diagnostics|output)
      printf '%s\n' "output_diagnostics"
      ;;
    diffusion|einstein)
      printf '%s\n' "diffusion"
      ;;
    ou|ou-comparison|ou_comparison|ornstein)
      printf '%s\n' "ou_comparison"
      ;;
    *)
      return 1
      ;;
  esac
}

dedupe_array() {
  local -n _arr=$1
  local -A _seen=()
  local _unique=()
  for item in "${_arr[@]:-}"; do
    if [[ -n "$item" && -z "${_seen[$item]:-}" ]]; then
      _unique+=("$item")
      _seen[$item]=1
    fi
  done
  _arr=("${_unique[@]:-}")
}

list_targets() {
  cat <<EOF
Available targets:
  thermalization         ${TARGET_LABELS[thermalization]}
  gas_flow               ${TARGET_LABELS[gas_flow]}
  combined_drift         ${TARGET_LABELS[combined_drift]}
  gas_mixture_mobility   ${TARGET_LABELS[gas_mixture_mobility]}
  mixture_thermalization ${TARGET_LABELS[mixture_thermalization]}
  spacecharge            ${TARGET_LABELS[spacecharge]}
  reactions              ${TARGET_LABELS[reactions]}
  ipm                    ${TARGET_LABELS[ipm]}
  tims                   ${TARGET_LABELS[tims]}
  twims_fieldsolver      ${TARGET_LABELS[twims_fieldsolver]}
  multi_event            ${TARGET_LABELS[multi_event]}
  output_diagnostics     ${TARGET_LABELS[output_diagnostics]}
  diffusion              ${TARGET_LABELS[diffusion]}
  ou_comparison          ${TARGET_LABELS[ou_comparison]}
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --python)
      [[ $# -lt 2 ]] && print_usage && exit 1
      PYTHON_BIN="$2"
      shift 2
      ;;
    --thermalization-mode)
      [[ $# -lt 2 ]] && print_usage && exit 1
      THERMALIZATION_MODE="$2"
      shift 2
      ;;
    --icarion-bin)
      [[ $# -lt 2 ]] && print_usage && exit 1
      ICARION_BIN="$2"
      shift 2
      ;;
    --run-id)
      [[ $# -lt 2 ]] && print_usage && exit 1
      RUN_ID="$2"
      shift 2
      ;;
    --run-dir)
      [[ $# -lt 2 ]] && print_usage && exit 1
      RUN_DIR="$2"
      shift 2
      ;;
    --dry-run)
      DRY_RUN=true
      shift
      ;;
    --config-jobs)
      [[ $# -lt 2 ]] && print_usage && exit 1
      CONFIG_JOBS="$2"
      shift 2
      ;;
    --list)
      list_targets
      exit 0
      ;;
    -h|--help)
      print_usage
      exit 0
      ;;
    --)
      shift
      break
      ;;
    -*)
      echo "Unknown option: $1" >&2
      print_usage >&2
      exit 1
      ;;
    *)
      if ! normalized=$(normalize_target "$1"); then
        echo "Unknown target: $1" >&2
        exit 1
      fi
      if [[ "$normalized" == "all" ]]; then
        SELECTED_TARGETS=("${AVAILABLE_TARGETS[@]}")
      else
        SELECTED_TARGETS+=("$normalized")
      fi
      shift
      ;;
  esac
done

if [[ ${#SELECTED_TARGETS[@]} -eq 0 ]]; then
  SELECTED_TARGETS=("${AVAILABLE_TARGETS[@]}")
fi

dedupe_array SELECTED_TARGETS

if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
  echo "Error: Python interpreter '$PYTHON_BIN' not found" >&2
  exit 1
fi

if [[ ! -x "$THERMALIZATION_RUNNER" ]]; then
  echo "Error: Thermalization runner not found: $THERMALIZATION_RUNNER" >&2
  exit 1
fi

NEED_ICARION=true
NEED_IPM_PRECOMPUTE=false
for tgt in "${SELECTED_TARGETS[@]}"; do
  if [[ "$tgt" == "spacecharge" || "$tgt" == "reactions" || "$tgt" == "ipm" || "$tgt" == "tims" || "$tgt" == "twims_fieldsolver" || "$tgt" == "multi_event" || "$tgt" == "output_diagnostics" || "$tgt" == "diffusion" || "$tgt" == "ou_comparison" ]]; then
    NEED_ICARION=true
  fi
  if [[ "$tgt" == "ipm" ]]; then
    NEED_IPM_PRECOMPUTE=true
  fi
done

if $NEED_ICARION; then
  if [[ -z "$ICARION_BIN" ]]; then
    ICARION_BIN="$REPO_ROOT/build/src/icarion_main"
  fi
  if [[ ! -x "$ICARION_BIN" ]]; then
    echo "Error: ICARION binary not found or not executable: $ICARION_BIN" >&2
    echo "Hint: set --icarion-bin or build the project first." >&2
    exit 1
  fi
fi

ICARION_BIN=$(realpath "$ICARION_BIN")
export ICARION_BIN

if $NEED_IPM_PRECOMPUTE; then
  IPM_PRECOMPUTE_BIN="$(dirname "$ICARION_BIN")/interaction_potential_precompute"
  if [[ ! -x "$IPM_PRECOMPUTE_BIN" ]]; then
    echo "Error: IPM precompute binary not found or not executable: $IPM_PRECOMPUTE_BIN" >&2
    echo "Hint: build it with: cmake --build build --target interaction_potential_precompute" >&2
    exit 1
  fi
fi

if [[ -z "$RUN_ID" ]]; then
  RUN_ID=$(date +%Y%m%d_%H%M%S)
fi

if [[ -z "$RUN_DIR" ]]; then
  RUN_DIR="$VALIDATION_DIR/runs/$RUN_ID"
fi

if [[ -e "$RUN_DIR" ]]; then
  echo "Error: run directory already exists: $RUN_DIR" >&2
  exit 1
fi
mkdir -p "$(dirname "$RUN_DIR")"
mkdir "$RUN_DIR"
RUN_DIR_ABS=$(cd "$RUN_DIR" && pwd)
mkdir -p "$RUN_DIR_ABS/logs" "$RUN_DIR_ABS/figures/physics" "$RUN_DIR_ABS/results"
export ICARION_VALIDATION_RUN_DIR="$RUN_DIR_ABS"

write_manifest() {
  local out_file="$1"
  local cmd
  cmd=$(printf '%q ' "$0" "${ORIGINAL_ARGS[@]}")

  SUITE_NAME="physics" \
  RUN_ID="$RUN_ID" \
  RUN_DIR="$RUN_DIR_ABS" \
  REPO_ROOT="$REPO_ROOT" \
  VALIDATION_DIR="$VALIDATION_DIR" \
  PYTHON_BIN="$PYTHON_BIN" \
  ICARION_BIN="${ICARION_BIN:-}" \
  COMMAND_LINE="$cmd" \
  "$PYTHON_BIN" - "$out_file" <<'PY'
import json
import hashlib
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

out_file = sys.argv[1]

def _cmd(argv):
    try:
        return subprocess.check_output(argv, stderr=subprocess.DEVNULL, text=True).strip()
    except Exception:
        return None

repo_root = os.environ.get("REPO_ROOT")

data = {
    "suite": os.environ.get("SUITE_NAME"),
    "run_id": os.environ.get("RUN_ID"),
    "run_dir": os.environ.get("RUN_DIR"),
    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    "repo_root": repo_root,
    "validation_dir": os.environ.get("VALIDATION_DIR"),
    "command": os.environ.get("COMMAND_LINE"),
    "python": os.environ.get("PYTHON_BIN"),
    "icarion_bin": os.environ.get("ICARION_BIN") or None,
}

data["git_commit"] = _cmd(["git", "-C", repo_root, "rev-parse", "HEAD"]) if repo_root else None
git_status = _cmd(["git", "-C", repo_root, "status", "--porcelain"]) if repo_root else None
data["git_dirty"] = bool(git_status)
binary = Path(data["icarion_bin"]).resolve() if data["icarion_bin"] else None
if binary:
    data["icarion_bin"] = str(binary)
    data["icarion_sha256"] = hashlib.sha256(binary.read_bytes()).hexdigest()
data["configuration_sha256"] = {
    str(path.relative_to(repo_root)): hashlib.sha256(path.read_bytes()).hexdigest()
    for path in sorted((Path(repo_root) / "validation/configs").rglob("*.json"))
}
data["run_json_sha256"] = {
    str(path.relative_to(Path(data["run_dir"]))): hashlib.sha256(path.read_bytes()).hexdigest()
    for path in sorted((Path(data["run_dir"]) / "results").rglob("*.json"))
}

os.makedirs(os.path.dirname(out_file), exist_ok=True)
with open(out_file, "x", encoding="utf-8") as handle:
    json.dump(data, handle, indent=2)
PY
}

write_manifest "$RUN_DIR_ABS/manifest.physics.json"

run_in_repo() {
  (cd "$REPO_ROOT" && "$@")
}

run_spacecharge_configs() {
  local bin="${ICARION_BIN:-$REPO_ROOT/build/src/icarion_main}"
  local cfg_dir="$REPO_ROOT/validation/configs/physics/spacecharge"
  shopt -s nullglob
  local -a cfgs=("$cfg_dir"/*.json)
  shopt -u nullglob
  local out_root="${ICARION_VALIDATION_RUN_DIR:-}"
  local out_dir=""

  if [[ -n "$out_root" ]]; then
    out_dir="$out_root/results/physics/spacecharge"
  else
    echo "[spacecharge] An isolated run directory is required" >&2
    return 1
  fi
  mkdir -p "$(dirname "$out_dir")"
  mkdir "$out_dir" || return 1

  if [[ ! -x "$bin" ]]; then
    echo "[spacecharge] icarion_main not found or not executable at '$bin'" >&2
    return 1
  fi
  if [[ ${#cfgs[@]} -eq 0 ]]; then
    echo "[spacecharge] No configs found in $cfg_dir" >&2
    return 1
  fi

  local -a pids=()
  local failures=0
  "$PYTHON_BIN" "$SCRIPT_DIR/check_required_configs.py" "$cfg_dir" || return 1

  for cfg in "${cfgs[@]}"; do
    [[ -f "$cfg" ]] || return 1

    # Write a per-run copy of the config with an overridden output folder so we
    # do not clobber the committed v1.0.0_test baseline outputs.
    local cfg_base
    cfg_base=$(basename "$cfg")
    local tmp_cfg="$out_dir/${cfg_base%.json}.run_${RUN_ID}.config.json"
    "$PYTHON_BIN" - "$cfg" "$tmp_cfg" "$out_dir" "$REPO_ROOT" <<'PY'
import json
import sys
from pathlib import Path

src, dst, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]
with open(src, "r", encoding="utf-8") as handle:
    cfg = json.load(handle)
sys.path.insert(0, str(Path(sys.argv[4]) / 'validation/scripts/instrumentation'))
from prepare_config import migrate
cfg = migrate(cfg, Path(src), 1)
cfg.setdefault("output", {})["folder"] = out_dir
with open(dst, "w", encoding="utf-8") as handle:
    json.dump(cfg, handle, indent=2)
PY

    echo "[spacecharge] running $cfg_base"
    (set +e
     "$bin" "$tmp_cfg" --threads 1 >"$tmp_cfg.stdout.log" 2>"$tmp_cfg.stderr.log"
     code=$?
     printf '%s\n' "$code" >"$tmp_cfg.exitcode"
     if [[ $code -eq 0 ]]; then
       "$PYTHON_BIN" - "$tmp_cfg" "$PHYSICS_SCRIPT_DIR" >"$tmp_cfg.analysis.stdout" 2>"$tmp_cfg.analysis.stderr" <<'PY'
import json
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, sys.argv[2])
from analyze_spacecharge import read_trajectory_stats
path = Path(sys.argv[1])
config = json.loads(path.read_text())
report = {"analysis_status": "ANALYSIS_FAIL", "physical_status": "PHYSICAL_VALIDATION_NOT_ESTABLISHED"}
try:
    times, mean, std, radial = read_trajectory_stats(Path(config["output"]["folder"]) / config["output"]["trajectory_file"])
    if len(times) < 2 or not all(np.isfinite(a).all() for a in (times, mean, std, radial)):
        raise ValueError("Missing or nonfinite cloud-width diagnostic")
    report.update(analysis_status="ANALYSIS_PASS", frames=len(times), final_width_m=float(radial[-1]))
except Exception as exc:
    report["error"] = str(exc)
with Path(str(path) + ".analysis.json").open("x") as handle:
    json.dump(report, handle, indent=2)
raise SystemExit(0 if report["analysis_status"] == "ANALYSIS_PASS" else 1)
PY
       code=$?
     fi
     exit "$code") &
    pids+=("$!")

    while [[ ${#pids[@]} -ge $CONFIG_JOBS && $CONFIG_JOBS -gt 0 ]]; do
      if ! wait "${pids[0]}"; then
        failures=$((failures + 1))
      fi
      # Reap every PID exactly once; pruning completed PIDs loses their failures.
      pids=("${pids[@]:1}")
    done
  done

  for pid in "${pids[@]}"; do
    wait "$pid" || failures=$((failures + 1))
  done

  "$PYTHON_BIN" - "$out_dir" "${#cfgs[@]}" <<'PY'
import json
import sys
from pathlib import Path
root = Path(sys.argv[1])
expected = int(sys.argv[2])
codes = [int(p.read_text()) for p in root.glob("*.exitcode")]
analyses = [json.loads(p.read_text()) for p in root.glob("*.analysis.json")]
analyzed = sum(row["analysis_status"] == "ANALYSIS_PASS" for row in analyses)
report = dict(expected=expected, attempted=len(codes), executed=codes.count(0),
              valid_output=analyzed, analyzed=analyzed, physically_validated=0,
              failed=expected-analyzed, skipped=0, physical_status="PHYSICAL_VALIDATION_NOT_ESTABLISHED")
with (root / "summary.json").open("x") as handle:
    json.dump(report, handle, indent=2)
PY

  if [[ $failures -gt 0 ]]; then
    echo "[spacecharge] $failures config(s) failed" >&2
    return 1
  fi
  return 0
}

build_command() {
  local target="$1"
  case "$target" in
    thermalization)
      printf '%q ' bash -c \
        "cd \"$THERMALIZATION_RUNNER_DIR\" && THERM_JOBS=\"$CONFIG_JOBS\" ./$(basename "$THERMALIZATION_RUNNER") \"$THERMALIZATION_MODE\""
      ;;
    gas_flow)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_gas_flow_transport.py"
      ;;
    combined_drift)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_combined_drift.py"
      ;;
    gas_mixture_mobility)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_gas_mixture_mobility.py"
      ;;
    mixture_thermalization)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_mixture_thermalization.py"
      ;;
    spacecharge)
      printf '%s' "__SPACECHARGE_INTERNAL__"
      ;;
    reactions)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_reaction_kinetics.py"
      if [[ -n "$ICARION_BIN" ]]; then
        printf '%q ' --icarion-bin "$ICARION_BIN"
      fi
      # Keep all reaction artifacts grouped into the run folder when invoked
      # via this suite runner.
      if [[ -n "${ICARION_VALIDATION_RUN_DIR:-}" ]]; then
        printf '%q ' --output-root "$ICARION_VALIDATION_RUN_DIR/results/physics/reactions"
        printf '%q ' --log-dir "$ICARION_VALIDATION_RUN_DIR/logs"
      fi
      ;;
    ipm)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_ipm.py"
      if [[ -n "$ICARION_BIN" ]]; then
        printf '%q ' --icarion-bin "$ICARION_BIN"
        printf '%q ' --build-dir "$(dirname "$(dirname "$ICARION_BIN")")"
      fi
      if [[ -n "${IPM_PRECOMPUTE_BIN:-}" ]]; then
        printf '%q ' --precompute-bin "$IPM_PRECOMPUTE_BIN"
      fi
      ;;
    tims)
      printf '%q ' env ICARION_BIN="$ICARION_BIN" "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_tims_elution.py"
      ;;
    twims_fieldsolver)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_twims_fieldsolver_example.py"
      if [[ -n "$ICARION_BIN" ]]; then
        printf '%q ' --icarion "$ICARION_BIN"
      fi
      ;;
    multi_event)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_multi_event_mode.py"
      if [[ -n "$ICARION_BIN" ]]; then
        printf '%q ' --icarion-bin "$ICARION_BIN"
      fi
      ;;
    output_diagnostics)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_output_diagnostics_e2e.py"
      if [[ -n "$ICARION_BIN" ]]; then
        printf '%q ' --icarion-bin "$ICARION_BIN"
      fi
      ;;
    diffusion)
      printf '%q ' "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_diffusion_einstein.py"
      if [[ -n "$ICARION_BIN" ]]; then
        printf '%q ' --icarion-bin "$ICARION_BIN"
      fi
      ;;
    ou_comparison)
      printf '%q ' env ICARION_BIN="$ICARION_BIN" "$PYTHON_BIN" "$PHYSICS_SCRIPT_DIR/validate_ou_comparison.py"
      ;;
    *)
      return 1
      ;;
  esac
}

run_target() {
  local target="$1"
  local label="${TARGET_LABELS[$target]}"
  local cmd_str
  if ! cmd_str=$(build_command "$target"); then
    echo "Internal error: unsupported target '$target'" >&2
    return 1
  fi

  if [[ "$cmd_str" == "__SPACECHARGE_INTERNAL__" ]]; then
    echo "============================================================"
    echo "$label"
    echo "============================================================"
    echo "Command: run_spacecharge_configs (jobs=$CONFIG_JOBS)"

    if $DRY_RUN; then
      echo "[dry-run] Skipping execution"
      return 0
    fi

    if run_spacecharge_configs; then
      echo "[$target] ✅ completed"
      return 0
    else
      echo "[$target] ❌ failed" >&2
      return 1
    fi
  fi

  echo "============================================================"
  echo "$label"
  echo "============================================================"
  echo "Command: $cmd_str"

  if $DRY_RUN; then
    echo "[dry-run] Skipping execution"
    return 0
  fi

  if run_in_repo bash -c "$cmd_str"; then
    echo "[$target] ✅ completed"
    return 0
  else
    echo "[$target] ❌ failed" >&2
    return 1
  fi
}

TOTAL=0
PASSED=0
FAILED=0
FAILED_TARGETS=()

START_TIME=$(date)

echo "=============================================="
echo "Physics Validation Suite"
echo "=============================================="
echo "Repo root      : $REPO_ROOT"
echo "Python         : $PYTHON_BIN"
echo "Therm mode     : $THERMALIZATION_MODE"
echo "ICARION bin    : ${ICARION_BIN:-default from scripts}"
echo "Dry run        : $DRY_RUN"
echo "Run ID         : $RUN_ID"
echo "Run dir        : $RUN_DIR_ABS"
echo "Targets        : ${SELECTED_TARGETS[*]}"
echo "Started        : $START_TIME"
echo "=============================================="
echo

for target in "${SELECTED_TARGETS[@]}"; do
  TOTAL=$((TOTAL + 1))
  if run_target "$target"; then
    PASSED=$((PASSED + 1))
    printf '%s\t0\n' "$target" >>"$RUN_DIR_ABS/target_status.tsv"
  else
    FAILED=$((FAILED + 1))
    FAILED_TARGETS+=("$target")
    printf '%s\t1\n' "$target" >>"$RUN_DIR_ABS/target_status.tsv"
  fi
  echo
done

END_TIME=$(date)
write_manifest "$RUN_DIR_ABS/manifest.physics.final.json"

echo "=============================================="
echo "Suite summary"
echo "Execution status only; PHYSICAL_VALIDATION_NOT_ESTABLISHED by this umbrella."
echo "=============================================="
echo "Requested targets : ${SELECTED_TARGETS[*]}"
echo "Succeeded         : $PASSED"
echo "Failed            : $FAILED"
echo "Finished          : $END_TIME"
if [[ $FAILED -gt 0 ]]; then
  echo "Failures          : ${FAILED_TARGETS[*]}" >&2
fi
echo "=============================================="

if [[ $FAILED -gt 0 || $TOTAL -eq 0 || $PASSED -ne ${#SELECTED_TARGETS[@]} ]]; then
  exit 1
fi

exit 0
