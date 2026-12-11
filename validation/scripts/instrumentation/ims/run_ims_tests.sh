#!/bin/bash
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
# Compatibility entry point; use the same isolated execution and analysis path.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ARGS=(-j "${INSTRUMENT_JOBS:-${IMS_JOBS:-2}}" -t "${INSTRUMENT_THREADS:-${IMS_THREADS:-4}}")
if [[ -n "${ICARION_BIN_OVERRIDE:-${ICARION_BIN:-}}" ]]; then ARGS+=(-b "${ICARION_BIN_OVERRIDE:-$ICARION_BIN}"); fi
if [[ -n "${INSTRUMENT_CONFIG_DIR_OVERRIDE:-}" ]]; then ARGS+=(-c "$INSTRUMENT_CONFIG_DIR_OVERRIDE"); fi
if [[ -n "${INSTRUMENT_OUTPUT_ROOT_OVERRIDE:-}" ]]; then ARGS+=(-o "$INSTRUMENT_OUTPUT_ROOT_OVERRIDE"); fi
exec "$SCRIPT_DIR/../../run_instrument_tests.sh" "${ARGS[@]}" ims "$@"
