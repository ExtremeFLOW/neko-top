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
writes a checkpoint of the current iteration (named like an interval
checkpoint) and prints `Optimizer stopped due to runtime limit` on the error
stream. When `scripts/functions.sh` finds that message in `error.log`, it exits
with status 37 instead of reporting a failure, and under Slurm it first calls
`scontrol requeue` on the job. It recognises Slurm by `SCHEDULER=slurm`, which
`run.sh --submit` exports and the job inherits; a job script submitted with
`sbatch` directly must export `SCHEDULER=slurm` itself to be requeued. The
requeued job restarts from the checkpoint of the highest iteration if no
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

### POD state recovery on LUMI-G {#lumi-pod}

This section takes you from a LUMI login to a submitted job of the `low_Re`
example, which uses POD state recovery (see
[Unsteady simulations](@ref unsteady_pod)) with Neko-TOP on the GPUs and the
Python POD driver on the CPU cores of the same nodes. Read
[Installation](@ref installation-pod) for the reasons behind the order of the
build.

\warning **Only the pilot run has been confirmed on LUMI.** The example
[Low-Re POD, pilot](@ref low-re-pod-pilot) ran completely on one LUMI-G node
(HIP backend, Cray MPICH, 8 Neko GPU ranks and 48 Python ranks started with
`srun --multi-prog`, GPU-aware MPI gather-scatter, a case with a scalar, 4
modes), including a stop at the runtime limit, a requeue and a restart from the
optimiser checkpoint. More than one node, the `low_Re_2nodes` layout, a
different GPU backend and runs larger than the pilot have not been run. The
settings come from the configuration used for earlier POD runs on LUMI-G and
from the job scripts of this repository. The table below says, for every
setting, where it comes from and whether the pilot run used it. Several
settings look like the state of a debugging session; they are marked, and not
claimed to be unnecessary either.

#### Rank layout {#lumi-pod-layout}

A LUMI-G node has eight GPU dies (GCDs). The job scripts of the `low_Re`
examples use full nodes with 56 tasks per node:

- 8 Neko-TOP ranks per node, one per GCD. A wrapper, `select_gpu`, sets
  `ROCR_VISIBLE_DEVICES` to the node-local rank of the task.
- 48 Python ranks per node, which use the remaining tasks and no GPU.

The job script requests `--ntasks-per-node=56`, `--gpus-per-node=8` and
`--mem=480GB`; the script of `low_Re_2nodes` counts the tasks and refuses a
layout whose per-node ranks do not add to 56. The ranks are started with
`srun --multi-prog`, with Neko-TOP on the lower world ranks of each node and the
Python driver on the others.

The scripts write the `--multi-prog` file with one line per program and node,
each with a range of ranks, and not one line per rank. For `low_Re_2nodes` the
file has the lines `0-7` (Neko-TOP) and `8-55` (the driver) for the first node,
and `56-63` and `64-111` for the second. The reason is that `srun` refuses a
file larger than 60000 bytes, which one line per rank reaches at a few nodes, as
the comment in the scripts says. A job script with more nodes, or a launcher of
your own, needs a file in the same form.

#### From login to submission {#lumi-pod-steps}

1. **Write `prepare.env`** in the root of Neko-TOP, with the modules, the
   compilers and the settings of the table below. Keep your project account
   in it as `LUMI_ACCOUNT`, which `run.sh --submit` uses for `sbatch`. The
   settings, with placeholders for what is yours:

   ```bash
   # Modules (versions of the earlier LUMI-G runs; check them against the
   # current LUMI stack)
   ml CrayEnv cce/20.0.0 cray-mpich/9.0.1 buildtools 2>> /dev/null
   ml cray-hdf5-parallel/1.14.3.7 2>> /dev/null
   ml craype-accel-amd-gfx90a rocm/6.3.4 2>> /dev/null
   export LD_LIBRARY_PATH="${CRAY_LD_LIBRARY_PATH}${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

   # Compilers
   export MPIFC=ftn MPICC=cc MPICXX=CC FC=ftn CC=cc
   export CMAKE_BUILD_TYPE=Release

   # Neko build flags. -hnocaf is required for the coupled POD launch with the
   # Cray compiler (see the troubleshooting entry of the POD page); the
   # optimisation level is your choice
   export NEKO_CFLAGS="-O3"
   export NEKO_FCFLAGS="-O0 -m4 -hnocaf"
   export HIP_DIR="${ROCM_PATH}"
   export HIPCC=hipcc
   export AMDGPU_TARGETS=gfx90a
   export CMAKE_HIP_ARCHITECTURES=gfx90a
   export NEKO_HIPCC_FLAGS="-O3 --offload-arch=gfx90a"
   NEKO_CONFIG_FLAGS=(--enable-device-mpi)

   # Run time
   export MPICH_GPU_SUPPORT_ENABLED=1
   export MPICH_DMAPP_APP_IS_WORLD=1
   export NEKO_GS_COMM="${NEKO_GS_COMM:-MPI}"
   export NEKO_GS_STRTGY=3

   # ADIOS2 is built into external/adios2; the Python environment is made below
   export ADIOS2_DIR=adios2
   export LUMI_ACCOUNT=project_XXXXXXXXX
   source /path/to/pod-venv/bin/activate
   export PYTHON_BIN=/path/to/pod-venv/bin/python3
   export NEKO_LAUNCHER=srun
   ```

   The `source` line has to be commented out until step 2 has made the
   environment.

2. **Make the Python environment** with the Python of the Cray environment (the
   earlier LUMI-G runs used the `cray-python` module and a source-built
   `mpi4py`; the version is not known). Load the modules of step 1 first, for
   instance by sourcing `prepare.env` with its `source .../activate` line still
   commented out, so that the MPI compiler wrapper is the one everything else
   uses:

   ```bash
   ml cray-python 2>> /dev/null
   python3 -m venv /path/to/pod-venv
   source /path/to/pod-venv/bin/activate
   MPICC=cc python -m pip install --no-cache-dir -r scripts/python/requirements-pod.txt
   ```

   The pinned `numpy` needs Python 3.12 or newer; if the Python of LUMI is
   older, follow the header of the requirements file. Whether the Python of the
   Cray environment ships its development headers, which the build of `mpi4py`
   needs, has not been checked.

3. **Build** ADIOS2, Neko and Neko-TOP for the GPU, limiting the jobs on a login
   node, and check the Python side:

   ```bash
   ./setup.sh -d HIP -e -j 8      # add --openmp for OpenMP in Neko (optional)
   python scripts/python/validate_mpmd_runtime.py
   ```

   `setup.sh` builds ADIOS2 into `external/adios2`, configures Neko with ADIOS2
   and the options of the file, and builds the examples. The validator takes
   ADIOS2 from `ADIOS2_DIR` (here `external/adios2`) and sets the library and
   Python paths for itself; the run script of the example, which the job
   calls, runs the same check before every launch (see [Installation](@ref installation-pod), step 5). `NEKO_FCFLAGS`
   takes effect only when Neko is configured; to change it later add
   `--clean-neko`.
   The ADIOS2 build and the C++ flags it may need are described under
   [Installation](@ref installation-adios2).

   Check the configure summary that Neko's `configure` prints to the terminal
   when `setup.sh` configures it: the line `Coarray Fortran:` has to read
   `no`. If it reads anything
   else, `-hnocaf` did not reach Neko's configure (the flags are read only when
   Neko is configured; rebuild it with `./setup.sh --clean-neko`), and the
   coupled launch will abort at start-up (see
   [Troubleshooting](@ref pod_troubleshooting) of the POD page). On an existing
   executable, `nm -D --undefined-only <neko executable>` lists symbols named
   `__pgas_...` or `__caf_...` when the coarray runtime is linked in; they were
   seen on the failing executable, and that a build with `-hnocaf` lists none is
   expected, not observed.

4. **Submit** from the root of Neko-TOP:

   ```bash
   ./run.sh --submit LUMI-G low_Re
   ```

   `run.sh` builds the examples (if there is a `build` directory), stages the
   example in `logs/low_Re`, copies the job script
   `scripts/jobscripts/LUMI-G/low_Re/default.sh` there as `job_script.sh` and
   calls `sbatch`. Add `--dry-run` to stage everything without submitting. In
   `logs/low_Re`, `output.log` and `error.log` hold the standard output and
   error of the job, `neko.log` and `neko-top.log` hold the logs of Neko and of
   Neko-TOP of rank 0 (the job calls `scripts/functions.sh`, which sets
   `NEKO_LOG_FILE` and `NEKO_TOP_LOG_FILE`), and `mpmd.log` holds the output of
   the Python driver and the standard error of both programs. When the job has
   ended without error the files move to `results/low_Re`. The generic
   options of `run.sh` are described under [Running examples](@ref examples),
   and the logs under [Which log to read](@ref pod_logs).

#### Where the settings come from {#lumi-pod-settings}

Origin "earlier LUMI-G run" means the setting comes from the configuration used
for earlier POD runs on LUMI-G, "script" that a job script or example script of
this repository sets it. The column "Confirmed" is **Pilot** for a setting that
the job script of the pilot run set, which ran completely, and **No** for the
others. **Pilot** says the run worked with the setting, not that it needs it.

| Setting | Value | Origin | Confirmed | Remark |
| ------- | ----- | ------ | ------------- | ------ |
| Modules | `CrayEnv cce/20.0.0 cray-mpich/9.0.1 buildtools`, `cray-hdf5-parallel/1.14.3.7`, `craype-accel-amd-gfx90a`, `rocm/6.3.4` | earlier LUMI-G run; the first group and HDF5 also in the Cray recipe above | No | The job script loads `craype-accel-amd-gfx90a` and `rocm` without versions, on top of what `prepare.env` loads. |
| Compilers | `ftn`, `cc`, `CC` | earlier LUMI-G run | No | |
| `NEKO_FCFLAGS` | `-hnocaf` plus the flags you choose; the earlier LUMI-G runs had `-O0 -m4 -hnocaf` | earlier LUMI-G run | No | **`-hnocaf` is required** for the coupled launch with the Cray compiler: without it Neko's configure finds coarray support, the coarray runtime of the Cray compiler starts before `main`, and every Neko rank aborts at start-up in the job step that also holds the Python ranks (see [Troubleshooting](@ref pod_troubleshooting) of the POD page). The cost is that Neko's coarray gather-scatter backend is not available; the POD job scripts select an MPI one (`NEKO_GS_COMM`). **Re-examine `-O0`**: it switches the optimiser off for the whole of Neko, which looks like a debugging state, and the level is your choice. The recipe above on the page for the Cray CPU environment has `-O0 -m4` without `-hnocaf`, which does not suit the coupled launch. The flags for the pilot build are `-O2 -m4 -hnocaf`; that combination has not been confirmed on LUMI. **Request OpenMP with `--openmp` (or `NEKO_OPENMP=true`), which is how the flag reaches `neko.pc`; the flags in `NEKO_FCFLAGS` must not include `-homp`, nor those in `NEKO_CFLAGS` `-fopenmp`:** a Neko compiled with OpenMP through these variables alone built, but every Neko-TOP executable then failed to link with `undefined reference to '__tgt_unregister_lib'`, because `neko.pc` did not carry the OpenMP flag and Neko-TOP linked without the OpenMP runtime (that the symbol belongs to the OpenMP offload runtime which the Cray compiler expects under a GPU target module is consistent with this, not checked). Rebuild with `./setup.sh --openmp --clean-neko ...` (see [Installation](@ref installation-setup)); the configure output of Neko-TOP then reads `OpenMP (through Neko): TRUE`. That this cures the failure has not been rerun on LUMI. |
| `NEKO_CFLAGS` | `-O3` | earlier LUMI-G run | No | |
| `NEKO_CONFIG_FLAGS` | `--enable-device-mpi` | earlier LUMI-G run | No | |
| HIP | `gfx90a` targets, `NEKO_HIPCC_FLAGS` | earlier LUMI-G run | No | |
| `MPICH_GPU_SUPPORT_ENABLED` | 1 | earlier LUMI-G run and script | Pilot | |
| `MPICH_DMAPP_APP_IS_WORLD` | 1 | earlier LUMI-G run and script | Pilot | The job script says it is required for `srun --multi-prog` MPMD launches on Cray MPICH. Whether it is still needed has not been checked. |
| `NEKO_GS_COMM` | `MPI` | earlier LUMI-G run; script (default in `select_gpu` of `low_Re*/run.sh`) | No | **Re-examine.** This selects host-MPI gather-scatter on a GPU run. The pilot sets `MPIGPU` instead and ran with GPU-aware MPI gather-scatter. Without the variable Neko uses a device-aware variant on accelerator builds (Neko's manual, `NEKO_GS_COMM`). |
| `NEKO_GS_STRTGY` | 3 | earlier LUMI-G run | Pilot | The job script of the pilot sets it, as do the other LUMI-G job scripts; the other POD job scripts do not. |
| `NEKO_STARTUP_DELAY` | 20 s | script (`low_Re*/run.sh`, job scripts) | No | **Re-examine.** The Neko ranks sleep 20 s before they start, in `select_gpu`. Whether the delay is needed once the open time-out of the stream is set well is not known (see below). |
| `SLURM_KILL_BAD_EXIT` | 1 | script | Pilot | Slurm's `--kill-on-bad-exit` for `srun`: ends the job step when any rank exits with an error, so that one program failing does not leave the other waiting until the wall-clock limit. |
| `PY_THREADS` | 1 | script | Pilot | One thread per Python rank (`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`), as 48 ranks share the node. |
| `NEKO_POD_OPEN_TIMEOUT` | commented out (`600`) | script | No | See [Sizing](@ref lumi-pod-sizing). |
| `NEKO_LAUNCHER` | `srun` | earlier LUMI-G run | No | |
| `NEKO_DISABLE_DEVICE_MPI` | 1 | earlier LUMI-G run | No | Not used: nothing in Neko-TOP or in Neko reads it. |
| CPU binding | commented `--cpu-bind=map_cpu` map in the job scripts | script (disabled) | No | Neko rank `i` on the first core next to GPU `i`, the Python ranks on the other 48 cores; derived from the masks of `standard-g.sh`, not tried. |
| Slurm | `standard-g`, 1 node, `--time=00-15:10:00` (`low_Re`); `dev-g`, 2 nodes, `--time=00-00:20:00` (`low_Re_2nodes`) | script | No | The whole `#SBATCH` block is LUMI-specific and was not tested. |

#### Sizing: nodes, wall time and the open time-out {#lumi-pod-sizing}

**More nodes.** The layout scales with whole nodes: 8 Neko ranks and 48 Python
ranks per node. `low_Re_2nodes` takes the number of nodes from the job
(`SLURM_NNODES`, from `#SBATCH --nodes`), so a job script copied from
`scripts/jobscripts/LUMI-G/low_Re_2nodes` with another `--nodes` runs on that
many nodes with the same per-node layout. The mesh is chosen by the defaults of
the example's `prepare.sh` (48x16x16 for `low_Re`, 60x20x20 for `low_Re_2nodes`);
a larger mesh means editing them. The Python ranks may not outnumber the
elements, and the memory of the Python side is of the order given in the
[estimate](@ref pod_sizing), spread over the nodes. No run on more than one node
is known to have completed.

**Wall time.** One pilot run measured the following, on one LUMI-G node with a
mesh of 48x16x16 elements of polynomial order 5: 0.0181 s per forward time step
and 0.0227 s per adjoint time step, which makes about 45 s per design iteration
of 1000 forward and 1000 adjoint steps, and about 2 minutes of preparation
before each launch. These are the figures of that run, not a general
performance figure; no run time has been measured for a larger case, so there
is no number to give for one. The time of an optimisation iteration is that of
a forward run, plus the POD update and the transfer of the modes, plus the
adjoint run with the reconstruction of every state. To size `--time`, run a copy
of the case with `optimization.solver.max_iterations` set to 2 on the `dev-g`
partition (the `low_Re_2nodes` job script asks for 20 minutes there), subtract
the start-up from the elapsed time that `sacct` reports, and scale. The example
[Low-Re POD, pilot](@ref low-re-pod-pilot) is such a shortened `low_Re`, with a
job script that records step times and memory. If the case sets the optimiser's
`max_runtime`, keep `--time` at least as long; of the examples only the pilot
sets it.

**`NEKO_POD_OPEN_TIMEOUT`.** The Python driver starts waiting for Neko-TOP as
soon as it starts, while Neko-TOP opens its side only after it has initialised
the forward and the adjoint case and after the start-up delay. The driver gives
up when its time-out has passed: 300 s for the pinned pySEMTools. The time Neko-TOP
needs grows with the mesh. Set `NEKO_POD_OPEN_TIMEOUT` to something comfortably
above the measured start-up of your case; the commented `600` in the job scripts
is a starting point and not a measurement.

#### Known open risks {#lumi-pod-risks}

- **SST data plane on Cray MPICH.** In the sources of ADIOS2 2.10.1 the "mpi"
  data plane is preferred when the MPI library is of the MPICH family and
  provides `MPI_THREAD_MULTIPLE`. `mpi4py` initialises MPI with that thread
  level, Neko-TOP with plain `MPI_Init` unless its own settings ask for more, so
  the two streams may choose different data planes on LUMI, while on Open MPI they
  both use sockets. Neither Neko-TOP nor the driver can choose: the engine
  parameters are fixed in Neko and in pySEMTools. This is from reading the
  sources and has not been tried.
- **Start-up time-outs** (above): on the Python side the open of the stream, on
  the Neko side a time-out that Neko-TOP cannot set.
- **No requeue.** POD jobs are not set up for the optimiser's `max_runtime`
  pattern. The run scripts forward Neko-TOP's runtime-limit message to
  `error.log`, where the generic job function looks for it. A requeued POD job
  has been run on LUMI-G with [Low-Re POD, pilot](@ref low-re-pod-pilot) only;
  the design iteration in flight is lost, and the mode files of the new job
  overwrite those of the old. The comment in the other LUMI-G job scripts that
  the job is then requeued describes the generic mechanism, not a tested POD
  behaviour.
- **Multi-node runs** are not known to have completed.
- **The device path** has run on one LUMI-G node in the pilot (HIP backend). On
  another GPU backend it has not been run: the copies of the modes and of the
  snapshots between host and device are right by reading there, and untested.
- **Failures** are ended by the abort of the Python side and by
  `SLURM_KILL_BAD_EXIT`; a rank killed by the system, for example for memory, is
  not caught by the driver.
