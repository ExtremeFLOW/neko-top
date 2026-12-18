#!/bin/bash -l

# LUMI-G submit settings for the POD cases of the unsteady mixer
# (examples/unsteady_mixer/POD/<case>): 16 nodes, on each of them eight
# GPU-backed Neko ranks plus forty-eight CPU-only Python ranks of the POD
# driver.
#
# The wall time below must equal "max_runtime" in the case files. The
# optimiser stops before it, scripts/functions.sh requeues the job, and the
# next part resumes from the optimiser checkpoint.
#
# The POD pilot (POD/pilot) has a job script of its own.

# All SBATCH settings below are LUMI-G specific.

# Queue name
#SBATCH --partition=standard-g

# Full LUMI-G nodes.
#SBATCH --nodes=16
#SBATCH --ntasks-per-node=56
#SBATCH --gpus-per-node=8
#SBATCH --mem=480GB

# Time specifications (dd-hh:mm:ss)
#SBATCH --time=2-00:00:00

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

source functions.sh

# ============================================================================ #
# Settings of the run

# scripts/functions.sh requeues the job at the runtime limit only with
# SCHEDULER=slurm. run.sh --submit exports it; this covers a job submitted
# with sbatch directly.
export SCHEDULER=${SCHEDULER:-slurm}

export MPICH_GPU_SUPPORT_ENABLED=1
# Cray MPICH on LUMI requires this for srun --multi-prog MPMD launches.
export MPICH_DMAPP_APP_IS_WORLD=1
# End the whole job step when any rank fails, so that one side failing does
# not leave the other waiting until the wall-clock limit (srun's
# --kill-on-bad-exit=1).
export SLURM_KILL_BAD_EXIT=1

# GPU-aware MPI for the gather-scatter, the only variant that has been stable
# on LUMI. It is fixed here so that there is no question of which variant a
# run used: nothing sourced later in this job can change it, and the launch
# script of the example keeps a value that is already set. Neko's log
# (neko.log) must report "Device MPI" for the gather-scatter.
export NEKO_GS_COMM=MPIGPU
readonly NEKO_GS_COMM
export NEKO_GS_STRTGY=3

# One thread per Neko rank, also with a Neko built with OpenMP: the Python
# ranks use the other cores of the node.
export OMP_NUM_THREADS=1
export PY_THREADS="${PY_THREADS:-1}"

# CPU binding is left to Slurm's default, as in the other POD job scripts.

# The example's run.sh owns the MPMD launch and names its case file; the
# settings below are passed to it. The Python interpreter is found there,
# after prepare.env has been sourced.
export RUN_NODES="${RUN_NODES:-${SLURM_NNODES:-1}}"
export NEKO_RANKS_PER_NODE="${NEKO_RANKS_PER_NODE:-8}"
export PY_RANKS_PER_NODE="${PY_RANKS_PER_NODE:-48}"
export NEKO_STARTUP_DELAY="${NEKO_STARTUP_DELAY:-20}"
# Seconds the POD driver waits for Neko's stream (unset: pySEMTools default).
# export NEKO_POD_OPEN_TIMEOUT=600

# The code this part of the job runs, for the record in output.log.
printf "Neko-TOP commit: %s\n" "$(git -C "$MAIN_DIR" rev-parse HEAD 2>/dev/null)"
printf "Neko commit:     %s\n" \
    "$(git -C "$MAIN_DIR/external/neko" rev-parse HEAD 2>/dev/null)"

run "$example"
