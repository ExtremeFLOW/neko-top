#!/bin/bash

# LUMI-G submit settings for the checkpoint cases of the unsteady mixer
# (examples/unsteady_mixer/checkpoint): 16 nodes with 8 GPU-backed Neko ranks
# each, 6 threads per rank.
#
# The wall time below must equal "max_runtime" in the case files. The
# optimiser stops before it, scripts/functions.sh requeues the job, and the
# next part resumes from the optimiser checkpoint.
#
# The two pilot cases in the same folder have job scripts of their own.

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

# Time specifications (dd-hh:mm:ss)
#SBATCH --time 2-00:00:00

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
# Select which GPU to map to which core
source functions.sh

cat <<EOF >select_gpu
#!/bin/bash

export ROCR_VISIBLE_DEVICES=\$SLURM_LOCALID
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

# GPU-aware MPI for the gather-scatter, the only variant that has been stable
# on LUMI. It is fixed here so that there is no question of which variant a
# run used: nothing sourced later in this job can change it.
export NEKO_GS_COMM=MPIGPU
readonly NEKO_GS_COMM

# The code this part of the job runs, for the record in output.log.
printf "Neko-TOP commit: %s\n" "$(git -C "$MAIN_DIR" rev-parse HEAD 2>/dev/null)"
printf "Neko commit:     %s\n" \
    "$(git -C "$MAIN_DIR/external/neko" rev-parse HEAD 2>/dev/null)"

mkdir -p checkpoints
lfs setstripe -c -1 -S 4M checkpoints

run $example

# ==============================   End of File   ==============================
