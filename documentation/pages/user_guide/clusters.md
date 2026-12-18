# Cluster configurations {#clusters}

This section describes the configuration of the Neko-TOP library for different
clusters. Each section will describe the preparation needed to run the library
on the given cluster. The preparation is done in a `prepare.env` file in the
root of the Neko-TOP directory, which is loaded by the `setup.sh`, `run.sh` and
`mesh.sh` scripts if it exists. It is loaded again by the job script machinery
(`scripts/functions.sh`) when a submitted job starts, so modules and
environment variables defined there are also available to the job itself.

## Supported clusters {#clusters-supported}

`./run.sh --submit CLUSTER` accepts the following cluster names (the name is
case-insensitive). For each of them the job scripts are kept in
`scripts/jobscripts/CLUSTER/`:

| Cluster  | Scheduler | Account variable | Default job script                                                  |
| -------- | --------- | ---------------- | ------------------------------------------------------------------- |
| `LUMI-C` | Slurm     | `LUMI_ACCOUNT`   | `small` partition, 1 task with 8 CPUs, 10 minutes.                  |
| `LUMI-G` | Slurm     | `LUMI_ACCOUNT`   | `small-g` partition, 1 task with 1 GPU and 6 CPUs, 10 minutes.      |
| `MN5`    | Slurm     | `MN5_ACCOUNT`    | `acc_debug` QOS, 2 tasks with 20 CPUs each and 2 GPUs, 10 minutes.  |

For the Slurm clusters `run.sh` sets `SBATCH_ACCOUNT` from the account variable
of the cluster unless `SBATCH_ACCOUNT` is already set, so either one can be
exported in `prepare.env` or in the shell that calls `run.sh`.

Job scripts for DTU (LSF10 scheduler) exist in `scripts/jobscripts/DTU`, but
`run.sh --submit` does not accept DTU at present; see \ref examples-running.

The job script of an example is chosen by name: `run.sh` first looks for
`scripts/jobscripts/CLUSTER/<path-to-case>.sh`, and otherwise walks up the
folder tree to the nearest `default.sh`. Other files in the folder, such as
`small-g.sh`, `standard-g.sh` and `small.sh`, are only used if an example is
named after them; otherwise they serve as templates for your own job scripts.
Folders named after an example, such as `LUMI-G/unsteady_mixer/`, hold the
settings for that example (here: 16 nodes with 8 GPUs each, two days).

The job scripts load `scripts/functions.sh` and call its `run` function, which
finds the case file, starts Neko with `srun`, and moves the output to
`results/`. The job scripts directly in `LUMI-G/` also export
`MPICH_GPU_SUPPORT_ENABLED=1` and `NEKO_GS_STRTGY=3`, and the LUMI scripts
export `OMP_NUM_THREADS` from the `--cpus-per-task` value they request, which
overrides any value set in the submitting environment. `standard-g.sh` writes a
`select_gpu` wrapper that binds one GPU to each task, and sets `CPU_BIND`
accordingly.

### Time limits and requeueing {#clusters-requeue}

If the optimizer is given a `max_runtime` (see \ref configuration-solver-common),
it measures the time since it started and stops once the time elapsed plus the
average iteration time would pass 99 % of `max_runtime`. Before stopping it
writes a runtime checkpoint (`optimizer_rt_checkpoint`) and prints
`Optimizer stopped due to runtime limit` on the error stream. When
`scripts/functions.sh` finds that message in `error.log`, it exits with status
37 instead of reporting a failure, and under Slurm it first calls
`scontrol requeue` on the job. It recognises Slurm by `SCHEDULER=slurm`, which
`run.sh --submit` exports and the job inherits; a job script submitted with
`sbatch` directly must export `SCHEDULER=slurm` itself to be requeued. The
requeued job restarts from the runtime checkpoint if no
`restart_file` is given, see \ref configuration-checkpointing. The optimizer
cannot know the `--time` of the job script, so `max_runtime` has to be set
shorter than it for this stop to happen before Slurm ends the job.

## Lumi {#lumi}

LUMI is a supercomputer located in Europe, and it is one of the fastest
supercomputers in the world. The system is based on AMD EPYC processors and
AMD GPUs. The system is managed by the LUMI consortium, which includes
Finland, Sweden, Norway, and Denmark. The system is used for a wide range of
scientific applications, including climate modeling, astrophysics, and
computational fluid dynamics.

Please visit the [LUMI website](https://lumi-supercomputer.eu/) for more
information about the system and its capabilities.

### Environment setup
The following examples show how to set up the environment for LUMI. The
`prepare.env` file should be placed in the root of the Neko-TOP directory; the
`setup.sh` script loads it automatically if it exists. Use the CPU variant for
`./setup.sh` (and `LUMI-C`) and the GPU variant for `./setup.sh --device HIP`
(and `LUMI-G`). The GPU variant sets `HIP_DIR`, which `setup.sh` requires for a
HIP build, and `NEKO_CONFIG_FLAGS`, which is passed on to Neko's `configure`.
`NEKO_CFLAGS` and `NEKO_FCFLAGS` override the flags Neko is configured with, and
`NEKO_HIPCC_FLAGS` the flags of the HIP compiler; they only take effect while
Neko is being configured, see \ref installation-setup.

#### CPU Cray
(Tested after LUMI update january 2026)
```bash
# Load modules for the Cray CPU environment
ml CrayEnv cce/20.0.0 cray-mpich/9.0.1 buildtools 2>> /dev/null
export NEKO_CFLAGS="-O3"
export NEKO_FCFLAGS="-O0 -m4"

# # Define the HDF5 support
ml cray-hdf5-parallel/1.14.3.7 2>> /dev/null

# Set CMake build type and compilers
export CMAKE_BUILD_TYPE=Release
export MPIFC=ftn
export MPICC=cc
export MPICXX=CC
export FC=ftn
export CC=cc
```

#### GPU Cray
(Tested after LUMI update january 2026)
```bash
# Load modules for the Cray environment
ml CrayEnv cce/20.0.0 cray-mpich/9.0.1 buildtools 2>> /dev/null
export NEKO_CFLAGS="-O3"
export NEKO_FCFLAGS="-O0 -m4"

# # Define the HDF5 support
ml cray-hdf5-parallel/1.14.3.7 2>> /dev/null

# Load GPU Specific modules
ml craype-accel-amd-gfx90a rocm/6.3.4 2>> /dev/null
export LD_LIBRARY_PATH="$CRAY_LD_LIBRARY_PATH:$LD_LIBRARY_PATH"

export HIP_DIR="${ROCM_PATH}"
export HIPCC=hipcc
export NEKO_HIPCC_FLAGS="-O3 --offload-arch=gfx90a"
export NEKO_CONFIG_FLAGS=(--enable-device-mpi)
export MPICH_GPU_SUPPORT_ENABLED=1

# Set CMake build type and compilers
export CMAKE_BUILD_TYPE=Release
export MPIFC=ftn
export MPICC=cc
export MPICXX=CC
export FC=ftn
export CC=cc
```

### Execution of examples
Examples on LUMI can be executed in two different ways, interactively or as a
submitted batch job.

In order to run the examples interactively, you can use the following command:

```bash
salloc --ntasks 2 -t 00:10:00 --partition=small
./run.sh EXAMPLE_NAME
```

Where `EXAMPLE_NAME` is the name of the example you want to run. This command
will allocate 2 tasks (CPU cores) for 10 minutes in the small partition. Then
whenever an example is invoked from the runscript, it will be executed
on the allocated resources with `srun`.

In order to run the examples as a batch job, you can use the following command:

```bash
./run.sh --submit LUMI-C EXAMPLE_NAME    # or LUMI-G for the GPU partition
```

Where `EXAMPLE_NAME` is the name of the example you want to run. This command
will submit the job to the LUMI batch system based on the jobscript provided in
the `scripts/jobscripts/LUMI-C/` or `scripts/jobscripts/LUMI-G/` folder, see
\ref clusters-supported for how the jobscript is chosen. The jobscript is used
to specify options such as the partition, number of tasks, and time limit. The
jobscript will be submitted to the LUMI batch system using the `sbatch`
command, with the example name as the job name. Set `LUMI_ACCOUNT` (or
`SBATCH_ACCOUNT`) to the project account to charge, for example in
`prepare.env`.
