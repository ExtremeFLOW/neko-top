#!/bin/bash
set -euo pipefail

# Launch the POD case "turbulent_10000" of the unsteady mixer: Neko-TOP and the Python
# POD driver in one MPMD job.
#
# The launch itself is that of low_Re_2nodes, which lays out 8 Neko and 48
# Python ranks on every node of the job; this script only points it at this
# case. The variables of that script (NEKO_RANKS_PER_NODE, PY_RANKS_PER_NODE,
# NEKO_GS_COMM, NEKO_LAUNCHER, ...) apply here as well. The job script
# scripts/jobscripts/LUMI-G/unsteady_mixer/POD/default.sh sets them for
# LUMI-G.
#
# Environment variables, all optional:
#   CASE_FILE   case file (default turbulent_10000.case).
#   RUN_NODES   nodes (default SLURM_NNODES, else 1).

if [ -z "${MAIN_DIR:-}" ]; then
    MAIN_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../../.." && pwd)
fi
export MAIN_DIR

# The helpers give the check of the coupled runtime below; sourcing them here
# also tells ./run.sh --all that this example needs a build with ADIOS2.
source "${MAIN_DIR}/scripts/mpmd_run_helpers.sh"

LAUNCH_SCRIPT="${MAIN_DIR}/examples/low_Re_2nodes/run.sh"
if [ ! -x "${LAUNCH_SCRIPT}" ]; then
    echo "Error: launch script not found: ${LAUNCH_SCRIPT}" >&2
    exit 1
fi

export CASE_FILE=${CASE_FILE:-turbulent_10000.case}
export RUN_NODES=${RUN_NODES:-${SLURM_NNODES:-1}}

exec "${LAUNCH_SCRIPT}"
