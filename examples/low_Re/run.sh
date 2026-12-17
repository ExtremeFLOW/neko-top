#!/bin/bash
set -euo pipefail

# Launch the low-Re POD example: Neko-TOP and the Python POD driver in one
# MPMD job.
#
# With srun available (and NEKO_LAUNCHER not set to mpirun) this script writes
# its own srun --multi-prog layout for LUMI-G: the Neko ranks first, each on
# the GPU given by its node-local rank (select_gpu), then the Python ranks.
# Without srun it launches through the generic helper in
# scripts/mpmd_run_helpers.sh with mpirun (Python ranks first).
#
# Environment variables, all optional:
#   CASE_FILE           case file (default low_Re.case).
#   PYTHON_SCRIPT       Python driver (default scripts/python/pod_state_recover.py).
#   NEKO_BIN            Neko-TOP executable (default ./neko).
#   NEKO_RANKS          MPI ranks for Neko-TOP (default 8).
#   PY_RANKS            MPI ranks for the Python driver (default 48).
#   NEKO_STARTUP_DELAY  seconds the Neko ranks wait before they start
#                       (default 20).
#   NEKO_GS_COMM        Neko's gather-scatter communication under srun
#                       (default MPI).
#   LOG_FILE            output of the launch: the Python driver and the
#                       standard error of both programs, and Neko's log (POD
#                       streaming lines) and Neko-TOP's log (optimiser,
#                       problem, checkpointing) unless NEKO_LOG_FILE or
#                       NEKO_TOP_LOG_FILE, respectively, is set (default
#                       mpmd.log).
# The launcher variables (NEKO_LAUNCHER, NEKO_LAUNCHER_FLAGS, OMP_NUM_THREADS,
# PY_THREADS, PYTHON_BIN), the log variables and NEKO_POD_OPEN_TIMEOUT are
# described in
# scripts/mpmd_run_helpers.sh.

if [ -z "${MAIN_DIR:-}" ]; then
    MAIN_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
fi

CASE_FILE=${CASE_FILE:-low_Re.case}
PYTHON_SCRIPT=${PYTHON_SCRIPT:-"${MAIN_DIR}/scripts/python/pod_state_recover.py"}
NEKO_EXE=${NEKO_BIN:-./neko}
NEKO_RANKS=${NEKO_RANKS:-8}
PY_RANKS=${PY_RANKS:-48}
PY_THREADS=${PY_THREADS:-1}
LOG_FILE=${LOG_FILE:-mpmd.log}
export NEKO_STARTUP_DELAY=${NEKO_STARTUP_DELAY:-20}

if [ -z "${PYTHON_BIN:-}" ]; then
    PYTHON_BIN=$(command -v python3 || command -v python || true)
fi

if [ ! -f "${CASE_FILE}" ]; then
    echo "Error: case file not found: ${CASE_FILE}" >&2
    exit 1
fi

if [ ! -f "${PYTHON_SCRIPT}" ]; then
    echo "Error: Python driver not found: ${PYTHON_SCRIPT}" >&2
    exit 1
fi

if [ -z "${PYTHON_BIN:-}" ]; then
    echo "Error: could not find python3 or python in PATH." >&2
    exit 1
fi

if [ ! -x "${NEKO_EXE}" ]; then
    echo "Error: Neko executable not found or not executable: ${NEKO_EXE}" >&2
    echo "Build examples/low_Re or set NEKO_BIN explicitly." >&2
    exit 1
fi

if [ "${NEKO_RANKS}" -lt 1 ]; then
    echo "Error: NEKO_RANKS must be at least 1." >&2
    exit 1
fi

if [ "${PY_RANKS}" -lt 1 ]; then
    echo "Error: PY_RANKS must be at least 1." >&2
    exit 1
fi

source "${MAIN_DIR}/scripts/mpmd_run_helpers.sh"

mpmd_ensure_runtime "${MAIN_DIR}"
mpmd_print_runtime_env

if [ "${NEKO_LAUNCHER:-auto}" = "mpirun" ] ||
    ! command -v srun >/dev/null 2>&1
then
    mpmd_launch_shared "${CASE_FILE}" "${PYTHON_SCRIPT}" "${NEKO_EXE}" \
        "${PY_RANKS}" "${NEKO_RANKS}" "${LOG_FILE}"
    exit "$?"
fi

read -r -a launcher_flags <<< "${NEKO_LAUNCHER_FLAGS:-}"

cat <<'EOF' > select_gpu
#!/bin/bash

export ROCR_VISIBLE_DEVICES=${SLURM_LOCALID:-0}
export NEKO_GS_COMM=${NEKO_GS_COMM:-MPI}
sleep "${NEKO_STARTUP_DELAY:-20}"
exec "$@"
EOF

chmod +x ./select_gpu

rm -f ./mpmd.conf
mpmd_remove_stale_sst "$(pwd)"

# Passed on explicitly, like the other variables of the Python ranks.
py_env=""
if [ -n "${NEKO_POD_OPEN_TIMEOUT:-}" ]; then
    py_env="NEKO_POD_OPEN_TIMEOUT=${NEKO_POD_OPEN_TIMEOUT} "
fi

# One line per program with a rank range: srun refuses a --multi-prog file
# larger than 60000 bytes, which one line per rank reaches at a few nodes.
neko_range=$(mpmd_rank_range 0 "${NEKO_RANKS}")
py_range=$(mpmd_rank_range "${NEKO_RANKS}" "${PY_RANKS}")
echo "${neko_range} /usr/bin/env NEKO_COMM_ID=0 OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} NEKO_CTRL_PEER_ROOT=${NEKO_RANKS} ./select_gpu ${NEKO_EXE} ${CASE_FILE}" >> mpmd.conf
echo "${py_range} /usr/bin/env NEKO_COMM_ID=1 NEKO_CTRL_PEER_ROOT=0 OMP_NUM_THREADS=${PY_THREADS} OPENBLAS_NUM_THREADS=${PY_THREADS} ${py_env}${PYTHON_BIN} ${PYTHON_SCRIPT} ${CASE_FILE}" >> mpmd.conf

echo "Launching ${NEKO_RANKS} Neko GPU ranks and ${PY_RANKS} Python ranks"
echo "Case:   ${CASE_FILE}"
echo "Neko:   ${NEKO_EXE}"
echo "Python: ${PYTHON_BIN} ${PYTHON_SCRIPT}"
echo "Output: ${LOG_FILE}"

rc=0
srun "${launcher_flags[@]}" --unbuffered --multi-prog mpmd.conf \
    > "${LOG_FILE}" 2>&1 || rc=$?
rm -f ./select_gpu ./mpmd.conf
mpmd_report_launch "${rc}" "${LOG_FILE}" srun
