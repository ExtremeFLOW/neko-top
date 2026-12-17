#!/bin/bash
set -euo pipefail

# Launch the POD rugby-ball example: Neko-TOP and the Python POD driver in one
# MPMD job, through mpirun or srun --multi-prog (scripts/mpmd_run_helpers.sh).
#
# Usage: run.sh [case file] [Python driver]
#
# Environment variables, all optional:
#   NEKO_RANKS  MPI ranks for Neko-TOP (default 6).
#   PY_RANKS    MPI ranks for the Python driver (default 6).
#   NEKO_BIN    Neko-TOP executable (default ./neko, else ../neko).
#   LOG_FILE    output of the launch: the Python driver and the standard
#               error of both programs, and Neko's log (POD streaming
#               lines) and Neko-TOP's log (optimiser, problem,
#               checkpointing) unless NEKO_LOG_FILE or NEKO_TOP_LOG_FILE,
#               respectively, is set (default mpmd_<case>.log).
# The launcher variables (NEKO_LAUNCHER, NEKO_LAUNCHER_FLAGS,
# NEKO_STARTUP_DELAY, OMP_NUM_THREADS, PY_THREADS, PYTHON_BIN) and the log
# variables are described in
# scripts/mpmd_run_helpers.sh.

if [ -z "${MAIN_DIR:-}" ]; then
    MAIN_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
fi

source "${MAIN_DIR}/scripts/mpmd_run_helpers.sh"

CASE_DIR=$(pwd)
CASE_FILE=${1:-"${CASE_DIR}/POD_rugby_ball.case"}
PY_SCRIPT=${2:-"${MAIN_DIR}/scripts/python/pod_state_recover.py"}

NEKO_RANKS=${NEKO_RANKS:-6}
PY_RANKS=${PY_RANKS:-6}

if [ ! -f "${CASE_FILE}" ]; then
    echo "Error: case file not found: ${CASE_FILE}" >&2
    exit 1
fi

mpmd_ensure_runtime "${MAIN_DIR}"

if [ -x "${CASE_DIR}/prepare.sh" ] && [ ! -f "${CASE_DIR}/box.nmsh" ]; then
    ./prepare.sh
fi

if [ -n "${NEKO_BIN:-}" ]; then
    NEKO_EXE="${NEKO_BIN}"
elif [ -x "./neko" ]; then
    NEKO_EXE="./neko"
elif [ -x "../neko" ]; then
    NEKO_EXE="../neko"
else
    echo "Error: no Neko executable found." >&2
    exit 1
fi

CASE_NAME="$(basename "${CASE_FILE}")"
CASE_BASE="${CASE_NAME%.case}"
LOG_FILE=${LOG_FILE:-"mpmd_${CASE_BASE}.log"}

mpmd_print_runtime_env
mpmd_launch_shared "${CASE_FILE}" "${PY_SCRIPT}" "${NEKO_EXE}" \
    "${PY_RANKS}" "${NEKO_RANKS}" "${LOG_FILE}"
