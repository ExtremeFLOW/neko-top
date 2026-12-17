#!/bin/bash -l

# LUMI-G submit settings for the two-node low-Re POD example. This case uses a
# full-node MPMD layout: eight GPU-backed Neko ranks plus forty-eight CPU-only
# Python ranks per node.

# All SBATCH settings below are LUMI-G specific and were not tested outside
# LUMI.

# Queue name
#SBATCH --partition=dev-g

# Two full LUMI-G nodes.
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=56
#SBATCH --gpus-per-node=8
#SBATCH --mem=480GB

# Time specifications (dd-hh:mm:ss). The example's case file does not set the
# optimiser's "max_runtime"; if you set it, keep this at least as long. The
# optimiser stops before that limit and writes the checkpoint of its last
# iteration, and scripts/functions.sh requeues the job, which resumes the
# optimisation from that checkpoint. The requeue happens only if SCHEDULER=slurm
# is exported, which run.sh --submit does and the job inherits; a job submitted
# with sbatch directly must export it itself. A requeued POD job has not been
# run.
# POD state recovery rejects only case.restart_file, a restart of the forward
# run.
#SBATCH --time=00-00:20:00

# Notification options
#SBATCH --mail-type=END

# Mandatory options
#SBATCH --open-mode=append
#SBATCH --output=output.log
#SBATCH --error=error.log

set -e

if [[ ! -f "functions.sh" ]]; then
    exit 0
elif [[ -z "$SLURM_JOB_NAME" && (($# > 0)) ]]; then
    example=$1
elif [ -n "${SLURM_JOB_NAME:-}" ]; then
    example=$SLURM_JOB_NAME
else
    printf "ERROR: No example supplied" >&2
    exit 1
fi

# LUMI-specific, not tested outside LUMI: the GPU target and ROCm modules.
# prepare.env may pin a ROCm version on top of this.
ml craype-accel-amd-gfx90a rocm

cat <<'EOF' > select_gpu
#!/bin/bash

export ROCR_VISIBLE_DEVICES=${SLURM_LOCALID:-0}
exec "$@"
EOF

chmod +x ./select_gpu
trap 'rm -f ./select_gpu' EXIT

source functions.sh

# LUMI-specific settings below were not tested outside LUMI.
export MPICH_GPU_SUPPORT_ENABLED=1
# Cray MPICH on LUMI requires this for srun --multi-prog MPMD launches.
export MPICH_DMAPP_APP_IS_WORLD=1
# End the whole job step when any rank fails, so that one side failing does
# not leave the other waiting until the wall-clock limit (srun's
# --kill-on-bad-exit=1).
export SLURM_KILL_BAD_EXIT=1
# CPU binding is left to Slurm's default. To place each Neko rank on a core
# next to its GPU (select_gpu gives local rank i GPU i), pass a map through
# NEKO_LAUNCHER_FLAGS. Derived from the CPU masks of
# scripts/jobscripts/LUMI-G/standard-g.sh, untested: the first eight entries
# are the Neko ranks, the other 48 the Python ranks.
#   export NEKO_LAUNCHER_FLAGS="--cpu-bind=map_cpu:49,57,17,25,1,9,33,41,\
# 2,3,4,5,6,7,10,11,12,13,14,15,18,19,20,21,22,23,26,27,28,29,30,31,\
# 34,35,36,37,38,39,42,43,44,45,46,47,50,51,52,53,54,55,58,59,60,61,62,63"

# The example's run.sh owns the MPMD launch and the delayed select_gpu
# wrapper; the settings below are passed to it.
export CASE_FILE="${CASE_FILE:-low_Re_2nodes.case}"
export PYTHON_BIN="${PYTHON_BIN:-$(command -v python3 || command -v python)}"
export PYTHON_SCRIPT="${PYTHON_SCRIPT:-${MAIN_DIR}/scripts/python/pod_state_recover.py}"
export RUN_NODES="${RUN_NODES:-${SLURM_NNODES:-2}}"
export NEKO_RANKS_PER_NODE="${NEKO_RANKS_PER_NODE:-8}"
export PY_RANKS_PER_NODE="${PY_RANKS_PER_NODE:-48}"
export NEKO_STARTUP_DELAY="${NEKO_STARTUP_DELAY:-20}"
export PY_THREADS="${PY_THREADS:-1}"
# Seconds the POD driver waits for Neko's stream (unset: pySEMTools default).
# export NEKO_POD_OPEN_TIMEOUT=600

run "$example"
