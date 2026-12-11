#!/bin/bash
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
# Compatibility entry point, including the historical positional job count.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ARGS=(-j "${INSTRUMENT_JOBS:-2}" -t "${INSTRUMENT_THREADS:-1}")
if [[ -n "${ICARION_BIN_OVERRIDE:-${ICARION_BIN:-}}" ]]; then ARGS+=(-b "${ICARION_BIN_OVERRIDE:-$ICARION_BIN}"); fi
if [[ -n "${INSTRUMENT_CONFIG_DIR_OVERRIDE:-}" ]]; then ARGS+=(-c "$INSTRUMENT_CONFIG_DIR_OVERRIDE"); fi
if [[ -n "${INSTRUMENT_OUTPUT_ROOT_OVERRIDE:-}" ]]; then ARGS+=(-o "$INSTRUMENT_OUTPUT_ROOT_OVERRIDE"); fi
while [[ $# -gt 0 ]]; do
  case "$1" in
    -j|--jobs|-t|--threads|-b|--binary|-c|--config-dir) ARGS+=("$1" "$2"); shift 2 ;;
    -o|--output-dir) ARGS+=(-o "$2"); shift 2 ;;
    -h|--help) exec "$SCRIPT_DIR/../../run_instrument_tests.sh" --help ;;
    *) if [[ "$1" =~ ^[1-9][0-9]*$ ]]; then ARGS+=(-j "$1"); shift; else echo "Unknown argument: $1" >&2; exit 1; fi ;;
  esac
done
exec "$SCRIPT_DIR/../../run_instrument_tests.sh" "${ARGS[@]}" quadrupole
