#!/bin/bash

# Pilot for the final LHC3 runs: the production case
# unsteady_mixer/mma/unsteady_200, as it was on lumi/develop until December
# 2026, with a larger n_memory, for a few iterations, with tracking of memory,
# GPU memory and checkpoint scratch.
#
# On top of the production job script this:
#   - starts examples/unsteady_mixer/checkpoint/monitor.sh on the first rank
#     of every node (through select_gpu), which samples node, NUMA, cgroup and
#     GPU memory and the checkpoint files every MONITOR_INTERVAL seconds;
#   - records the job, the nodes and the Neko binary at the start;
#   - stores the Slurm accounting (sacct) of the job when the script exits.
# Everything goes to pilot_metrics/, which ends up in the results folder after
# a clean end and stays in the log folder otherwise.
# See examples/unsteady_mixer/checkpoint/pilot.md.

# =============================================================================
# Define the SBATCH options here.

# --  Technical Options

# Queue name
#SBATCH --partition=standard-g

# Ask for n cores placed on R host.
#SBATCH --nodes=16
#SBATCH --ntasks-per-node=8
#SBATCH --gpus-per-node=8
#SBATCH --cpus-per-task=6
#SBATCH --mem=0

# Time specifications (dd-hh:mm:ss). Keep equal to max_runtime in the case.
#SBATCH --time 0-12:00:00

# -- Notification options

# Set the email to receive to and when to receive it
#SBATCH --mail-type=END    # Send notification at completion

# -- Mandatory options, change with great care.

# Definitions of output files.
#SBATCH --open-mode=append
#SBATCH --output output.log
#SBATCH --error error.log

# ============================================================================ #
# Determine if the script is run on the HPC or locally

set -e

if [[ ! -f "functions.sh" ]]; then
    exit 0
elif [[ -z "$SLURM_JOB_NAME" && (($# > 0)) ]]; then
    example=$1
elif [ ! -z "$SLURM_JOB_NAME" ]; then
    example=$SLURM_JOB_NAME
else
    printf "ERROR: No example supplied" >&2
    exit 1
fi

# ============================================================================ #
# Pilot tracking

export MONITOR_DIR=$(pwd)/pilot_metrics
export MONITOR_INTERVAL=30
export MONITOR_SCRIPT=$(pwd)/monitor.sh
mkdir -p $MONITOR_DIR

# Job, nodes and binary at the start
{
    printf "job_id\t%s\n" "$SLURM_JOB_ID"
    printf "restart_count\t%s\n" "${SLURM_RESTART_COUNT:-0}"
    printf "job_name\t%s\n" "$SLURM_JOB_NAME"
    printf "start\t%s\n" "$(date -Is)"
    printf "nodes\t%s\n" "$SLURM_JOB_NUM_NODES"
    printf "nodelist\t%s\n" "$SLURM_JOB_NODELIST"
    printf "case\t%s\n" "$(ls *.case)"
    printf "n_memory\t%s\n" "$(grep -o '"n_memory": *[0-9]*' *.case | grep -o '[0-9]*$')"
    printf "neko_md5\t%s\n" "$(md5sum ./neko 2>/dev/null | cut -d' ' -f1)"
    printf "node_memory\t%s\n" "$(scontrol show node "$SLURMD_NODENAME" |
        grep -o -E 'RealMemory=[0-9]+|MemSpecLimit=[0-9]+' | tr '\n' ' ')"
} >"$MONITOR_DIR/job_${SLURM_JOB_ID}_${SLURM_RESTART_COUNT:-0}.tsv" 2>&1 || true

# Slurm accounting when the script exits, whatever the reason. After a clean
# end the cleanup has moved pilot_metrics/ to the results folder.
function pilot_accounting {
    local dest=$MONITOR_DIR
    if [[ -n "$RPATH" && -d "$RPATH/$example/pilot_metrics" ]]; then
        dest=$RPATH/$example/pilot_metrics
    fi
    mkdir -p "$dest"
    sleep 10 # Let Slurm close the accounting of the finished step
    sacct -j "$SLURM_JOB_ID" -D --units=G -p \
        --format=JobID,Start,End,Elapsed,State,NNodes,NTasks,MaxRSS,MaxRSSNode,MaxRSSTask,AveRSS,TRESUsageInMax,TRESUsageInTot \
        >"$dest/sacct_${SLURM_JOB_ID}.txt" 2>&1 || true
}
trap pilot_accounting EXIT

# ============================================================================ #
# Select which GPU to map to which core
source functions.sh

# The first rank on each node also starts the memory sampler, which stops when
# that rank ends. Its output must not reach error.log, which the run function
# reads as a failure.
cat <<EOF >select_gpu
#!/bin/bash

export ROCR_VISIBLE_DEVICES=\$SLURM_LOCALID
if [[ "\$SLURM_LOCALID" == "0" && -f "\$MONITOR_SCRIPT" ]]; then
    bash "\$MONITOR_SCRIPT" \$\$ </dev/null >/dev/null \\
        2>>"\$MONITOR_DIR/monitor_\$(hostname).err" &
fi
exec \$*
EOF

chmod +x ./select_gpu
CPU_BIND="mask_cpu:7e000000000000,7e00000000000000"
CPU_BIND="${CPU_BIND},7e0000,7e000000"
CPU_BIND="${CPU_BIND},7e,7e00"
CPU_BIND="${CPU_BIND},7e00000000,7e0000000000"

export CPU_BIND="${CPU_BIND}"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MPICH_GPU_SUPPORT_ENABLED=1
export NEKO_GS_COMM=MPIGPU

mkdir -p checkpoints
lfs setstripe -c -1 -S 4M checkpoints

run $example

# ==============================   End of File   ==============================
