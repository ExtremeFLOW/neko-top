#!/bin/bash -l

# LUMI-G submit settings for the POD pilot (examples/unsteady_mixer/POD/pilot,
# formerly examples/low_Re_pilot): a short
# run of the low-Re POD case that checks the coupled launch, the gather-scatter
# communication, the optimiser checkpoints and the requeue, and records step
# times and memory. See examples/unsteady_mixer/POD/pilot/readme.md.
#
# The layout is that of the other POD examples: eight GPU-backed Neko ranks
# plus forty-eight CPU-only Python ranks per node. The mesh and the ranks
# follow the number of nodes, so "--nodes" is the only line to change for a
# run on more nodes.

# All SBATCH settings below are LUMI-G specific.

# Queue name
#SBATCH --partition=dev-g

# Full LUMI-G nodes.
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=56
#SBATCH --gpus-per-node=8
#SBATCH --mem=480GB

# Time specifications (dd-hh:mm:ss), for each part of the job. The case sets
# the optimiser's "max_runtime" to 2 min 50 s, so that the optimiser stops, the
# job is requeued by scripts/functions.sh and the next part resumes from the
# optimiser checkpoint. Keep this well above max_runtime plus the start-up.
#SBATCH --time=00-00:30:00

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

# ============================================================================ #
# Guard against a requeue loop
#
# Every part of the job advances the optimisation by at least one iteration,
# so the pilot needs at most max_iterations - 1 requeues. The restart of a POD
# run is what the pilot tests: if it does not advance, stop here.

PILOT_MAX_RESTARTS=${PILOT_MAX_RESTARTS:-4}
if [ "${SLURM_RESTART_COUNT:-0}" -gt "$PILOT_MAX_RESTARTS" ]; then
    printf "ERROR: The pilot was requeued more than %d times. Stopping.\n" \
        "$PILOT_MAX_RESTARTS" >&2
    exit 1
fi

# ============================================================================ #
# Pilot tracking
#
# Everything goes to pilot_metrics/, which ends up in the results folder after
# a clean end and stays in the log folder otherwise.
#
# The memory sampler writes to a live folder beside the log folder, named
# after the log folder and the job, so that nothing it writes changes a file
# the clean-up of scripts/functions.sh is moving. pilot_end stops it and then
# appends its samples to pilot_metrics/. Every part of a requeued job has the
# same job ID: if a part ends without pilot_end, the next part appends to the
# same live file and moves it at its end.

export MONITOR_DIR=$(pwd)/pilot_metrics
export MONITOR_INTERVAL=${MONITOR_INTERVAL:-5}
mkdir -p "$MONITOR_DIR"
monitor_live=$(cd .. && pwd)/.${PWD##*/}_monitor_${SLURM_JOB_ID:-$$}

# Job, nodes, code and settings at the start of this part of the job
{
    printf "job_id\t%s\n" "$SLURM_JOB_ID"
    printf "restart_count\t%s\n" "${SLURM_RESTART_COUNT:-0}"
    printf "job_name\t%s\n" "$SLURM_JOB_NAME"
    printf "start\t%s\n" "$(date -Is)"
    printf "nodes\t%s\n" "$SLURM_JOB_NUM_NODES"
    printf "nodelist\t%s\n" "$SLURM_JOB_NODELIST"
    printf "neko_top_commit\t%s\n" "$(git -C "$MAIN_DIR" rev-parse HEAD)"
    printf "neko_commit\t%s\n" \
        "$(git -C "$MAIN_DIR/external/neko" rev-parse HEAD)"
    printf "neko_md5\t%s\n" "$(md5sum ./neko | cut -d' ' -f1)"
} >"$MONITOR_DIR/job_${SLURM_JOB_ID}_${SLURM_RESTART_COUNT:-0}.tsv" 2>&1 || true

# Memory of the first node, sampled from this batch script until it ends or
# pilot_end stops it
monitor_pid=""
if [ -f ./monitor.sh ]; then
    mkdir -p "$monitor_live"
    MONITOR_DIR=$monitor_live bash ./monitor.sh $$ </dev/null >/dev/null \
        2>>"$monitor_live/monitor.err" &
    monitor_pid=$!
fi

cat <<'EOF' > select_gpu
#!/bin/bash

export ROCR_VISIBLE_DEVICES=${SLURM_LOCALID:-0}
exec "$@"
EOF

chmod +x ./select_gpu

# The samples, the summary and the Slurm accounting when the script exits,
# whatever the reason. After a clean end (exit status 0) the clean-up has
# moved the files to the results folder, and they go there; otherwise (a
# requeue with exit status 37, a failure) they go to the log folder. The
# sampler is stopped before anything is written, and its live file is appended
# to pilot_metrics/node_<hostname>.tsv, with the header only if that file is
# new. A requeue ends the script soon after, so it gets no Slurm accounting.
function pilot_end {
    local status=$?
    local dest f node moved=true
    rm -f ./select_gpu
    if [ -n "$monitor_pid" ]; then
        kill "$monitor_pid" 2>/dev/null || true
        wait "$monitor_pid" 2>/dev/null || true
    fi

    dest=$(pwd)
    if [[ $status -eq 0 && -n "${RPATH:-}" && \
        -d "$RPATH/$example/pilot_metrics" ]]; then
        dest=$RPATH/$example
    fi
    mkdir -p "$dest/pilot_metrics"

    # The live folder is kept if its files could not be appended.
    if [ -d "$monitor_live" ]; then
        for f in "$monitor_live"/node_*.tsv "$monitor_live"/monitor.err; do
            [ -s "$f" ] || continue
            node=$dest/pilot_metrics/$(basename "$f")
            if [[ -s "$node" && "$f" == *.tsv ]]; then
                tail -n +2 "$f" >>"$node" || moved=false
            else
                cat "$f" >>"$node" || moved=false
            fi
        done
        if [ "$moved" == true ]; then rm -fr "$monitor_live"; fi
    fi

    if [ "$status" -ne 37 ]; then
        sleep 10 # Let Slurm close the accounting of the finished step
        sacct -j "$SLURM_JOB_ID" -D --units=G -p \
            --format=JobID,Start,End,Elapsed,State,NNodes,NTasks,MaxRSS,MaxRSSNode,AveRSS \
            >"$dest/pilot_metrics/sacct_${SLURM_JOB_ID}.txt" 2>&1 || true
    fi
    if [ -f "$dest/summarise.sh" ]; then
        bash "$dest/summarise.sh" "$dest" \
            >"$dest/pilot_metrics/summary.txt" 2>&1 || true
    fi
}
trap pilot_end EXIT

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
# on LUMI. The pilot reports what Neko's log (neko.log) says was used.
export NEKO_GS_COMM=MPIGPU
export NEKO_GS_STRTGY=3

# One thread per Neko rank, also with a Neko built with OpenMP: the Python
# ranks use the other cores of the node.
export OMP_NUM_THREADS=1
export PY_THREADS="${PY_THREADS:-1}"

# CPU binding is left to Slurm's default, as in the other POD job scripts.

# The example's run.sh owns the MPMD launch; the settings below are passed to
# it. The Python interpreter is found there, after prepare.env has been
# sourced.
export CASE_FILE="${CASE_FILE:-low_Re_pilot.case}"
export RUN_NODES="${RUN_NODES:-${SLURM_NNODES:-1}}"
export NEKO_RANKS_PER_NODE="${NEKO_RANKS_PER_NODE:-8}"
export PY_RANKS_PER_NODE="${PY_RANKS_PER_NODE:-48}"
export NEKO_STARTUP_DELAY="${NEKO_STARTUP_DELAY:-20}"
# Seconds the POD driver waits for Neko's stream (unset: pySEMTools default).
# export NEKO_POD_OPEN_TIMEOUT=600

run "$example"
