# Running examples {#examples}
\tableofcontents

The execution of examples have been automated to allow for easy testing and
development of new features. The examples are located in the `examples` folder
and are self-contained with case files and the nmsh files required (or details
on how to get them). The examples are compiled and executed using the `run.sh`
script.

For inline help on the `run.sh` script, use the `-h` or `--help` switch.

```sh
./run.sh [-h] [--help]
```

## Command-line options {#examples-options}

The run script supports the following switches:

- `-a`, `--all`: Queue all discovered examples.
- `-c`, `--clean`: Remove existing logs for queued examples before setup.
- `-d`, `--delete`: Remove all stored results (after asking for confirmation)
  and, without asking, all logs.
- `-h`, `--help`: Print inline help.
- `-n`, `--neko`: Run examples from the Neko repository (`$NEKO_DIR/examples`) instead of Neko-TOP examples.
- `-s`, `--submit CLUSTER`: Submit prepared examples to a batch system.
- `--dry-run`: Prepare logs/job files and stop before execution/submission.
- `-r`, `--re-run`: Re-run examples even if results already exist.
- `-p`, `--procs N`: Set the number of MPI ranks for local execution with
  `mpirun` (it has no effect when `srun` is found or the example has its own
  `run.sh`). The environment variable `NPROCS` does the same. The number of
  OpenMP threads per rank, which only matters if Neko was built with OpenMP
  (`./setup.sh --openmp`), is taken from `OMP_NUM_THREADS` and defaults to 1
  when that is not set. A submitted job uses whatever its job script under
  `scripts/jobscripts/CLUSTER/` sets; some of them export `OMP_NUM_THREADS`
  from the Slurm `--cpus-per-task` value and so override the environment.
- `--sequential`: Chain submitted examples through scheduler dependencies.

Examples:

```sh
# Run one local Neko-TOP example
./run.sh passive_scalar

# Run Neko examples from NEKO_DIR
./run.sh --neko tgv

# Submit to a cluster, each example after the previous one
./run.sh --submit MN5 --sequential static_mixer passive_scalar

# Prepare everything without running/submitting
./run.sh --submit LUMI-G --dry-run thermal_mix_channel
```

## Execution of examples {#examples-running}

The [run.sh](../../run.sh) script is the main driver for all examples. It
constructs a local run directory in `logs/` for each queued example and then
either executes locally or submits with a scheduler.

Input selection supports names, simple patterns, and direct paths to example
folders/case files. Case files can be either `.case` or `.json`. When multiple
files match, all valid matches are queued. A name is looked up directly under
`examples/` (or under the folder given with it, as in `easy-E/easy-E_10`). If
any name matches nothing, the script names it, suggests case files and folders
of that name deeper in `examples/`, and stops with exit status 1 before anything
is built or run. When no examples are found at all (for example with `--all`
on an empty folder), it prints `No examples found.` and exits with status 1.

Before execution/submission, run setup does the following for each queued
example:

- Creates `logs/EXAMPLE_NAME`.
- Copies case files and auxiliary files from the example folder.
- Keeps `.nmsh` files as symbolic links (to avoid large mesh copies).
- Links shared `data/` and `data_local/` directories.
- Copies runtime helper scripts and (for cluster mode) a selected job script.

If a previous run failed, existing log files are archived under `run_XX`
subfolders and a fresh run state is prepared.

For local Neko-TOP examples, the script also builds the `Examples` target from
the project build tree (`build/`, if it exists; run `./setup.sh` first) before
running, with as many parallel jobs as the build tool chooses. On a machine with little memory, build the examples beforehand
with a job limit (`./setup.sh -e -j N`, or
`cmake --build build --target Examples --parallel N`); the build in `run.sh`
then has nothing left to compile.

```sh
./run.sh --neko tgv
```

### Logs {#examples-logs}

A Neko-TOP run writes two logs, each with its own environment variables:

| Log                | Content                                                                                        | Variables                                                  |
|--------------------|------------------------------------------------------------------------------------------------|------------------------------------------------------------|
| Neko log           | The flow and adjoint solves and the simulation components                                      | `NEKO_LOG_FILE`, `NEKO_LOG_LEVEL`, `NEKO_LOG_TAB_SIZE`     |
| Neko-TOP log       | The optimizer, problem, objectives and constraints, design, mappings, MMA and checkpoints      | `NEKO_TOP_LOG_FILE`, `NEKO_TOP_LOG_LEVEL`, `NEKO_TOP_LOG_TAB_SIZE` |

`run.sh` (`run()` in `scripts/functions.sh`) writes them to `neko.log` and
`neko-top.log` in the directory of the case. Variables exported before the
call to `run.sh` override these defaults, for example
`NEKO_TOP_LOG_FILE=my-top.log ./run.sh EXAMPLE_NAME`. When a log file name is
not set at all, e.g. when a driver is started by hand, the corresponding log
is written to the standard output. Neko's own log behaves in the same way.

The Neko-TOP log starts with the Neko-TOP banner and its version, followed by
the build information: the git commit (with `-dirty` appended if there were
uncommitted changes to tracked files at configure time), the build type, and
the compiler and its flags. Next come the version and build information of the
Neko it was built against, and the job information (start time, number of MPI
ranks, CPU and backend).

The `status.sh` script reads both logs, using the same variables to find them.

### Submission of jobs to a cluster.

Cluster submission is enabled with `-s` / `--submit`. For each queued example,
`run.sh` looks up a batch script under:

`scripts/jobscripts/CLUSTER/`

and first tries a case-specific script (`path/to/case.sh`), then recursively
falls back to `default.sh` in parent folders.

Submission behavior:

- If `--sequential` is set, dependencies are also chained across examples, so
  the next example starts after previously submitted jobs complete.
- Existing queued jobs with the same name are skipped.

As for local runs, staged input files live in `logs/`, and completed outputs are
placed under `results/`.

```sh
./run.sh --submit MN5 --neko tgv
```

Currently the following clusters are supported; see \ref clusters for their
job scripts and environment setup:

- MN5: The MareNostrum 5 cluster at BSC. (Utilizes the SLURM scheduler)
- LUMI-C: The LUMI CPU partition. (Utilizes the SLURM scheduler)
- LUMI-G: The LUMI GPU partition. (Utilizes the SLURM scheduler)

Job scripts for DTU, the local cluster at the Technical University of Denmark
(LSF10 scheduler), are kept in `scripts/jobscripts/DTU`, but `run.sh --submit`
does not currently accept DTU.

Unsupported clusters, including DTU, will result in an error message, also with
the `--dry-run` switch. Running `run.sh --dry-run` without `--submit` still
organizes the example files in `logs/`; then one can add a job script and
manually submit the job to the cluster.

### Examples that bring their own run script and software {#examples-own-run}

An example folder with a `run.sh` of its own is run by that script instead of
by `mpirun` or `srun` on the executable; the rank counts then come from the
script's own variables, and `--procs` has no effect. The four POD examples are
of this kind: [POD rugby ball](@ref pod-rugby-ball), [Low-Re POD](@ref low-re-pod),
[Low-Re POD, two nodes](@ref low-re-pod-2nodes) and
[Low-Re POD, pilot](@ref low-re-pod-pilot) start Neko-TOP and a Python
program in one launch, and need the software of
[POD state recovery](@ref installation-pod) (ADIOS2, a Neko built with it, and a
Python environment). They are built with every Neko-TOP, but they stop with an
error naming what is missing when that software is missing. With `--all`, they
are queued only if the CMake cache of `build/` records ADIOS2 as enabled;
otherwise `run.sh` prints one line `Skipping <example>: it needs a Neko-TOP
build with ADIOS2.` for each and queues the others, so that `./run.sh --all` on
a Neko-TOP built without ADIOS2 does not fail on them.

## Adding examples. {#examples-new}

To construct new examples, place a folder in the `examples` folder. Each example
should be self-contained with case files, the nmsh required. Any additional
source files should ideally be placed in that folder as well.

Additionally the following constraints on the structure of the example folder
are required:

- The example is required to contain at most a single `run.sh` script. This
  script indicate the root of the example.
- The example may contain any number of case files, but if there is no `run.sh`
  script, all of them should be placed in the same subfolder of the example.
  Otherwise, each folder containing a case file will be considered an example.
- The folder may contain a `prepare.sh`. The job script machinery
  (`scripts/functions.sh`) runs it in the run directory in `logs/`, before Neko
  is started; if it fails or writes to the error stream, the example is not
  run. The `easy-E` example uses it to generate its mesh with `genmeshbox`.
- The folder needs its own `CMakeLists.txt` (see
  [advanced example setups](@ref examples-advanced)), and the folder must be
  registered with an `add_subdirectory(${EXAMPLES_DIR}/<name>)` line in
  `examples/CMakeLists.txt`. Without it no driver is built for the example, and
  `run.sh` falls back to the plain Neko executable, which does not know the
  Neko-TOP types.

## Case files and meshes. {#examples-data}

When running an example a link is made to the folders `data` and `data_local`
both sitting at the root of Neko-TOP. The `data` folder contain some official
meshes used in the predefined examples. The `data_local` allow the user to save
meshes to a folder accessible to all examples to reduce need for redundancy.
This folder can include anything needed by the examples to run. In general it is
used for local copies of meshes which can be accessed by all examples to avoid
redundancy and copying massive folders around.

The CI job that runs all the examples caps each optimization at two
iterations. A case whose final design needs more iterations to satisfy its
constraints can set its own number in a top-level `ci` object, as in
`"ci": {"iterations": 20}`. The object is read by the case shortener of the
job, `.github/workflows/extra/shorten_cases.py`, which needs to support it; an
older shortener ignores it, as does Neko.

Additionally, we avoid copying meshes contained in the examples by creating a
link to any `.nmsh` files contained in the example folder. This is done to avoid
copying large meshes around and to allow for easy access to the meshes.

## Advanced example setups. {#examples-advanced}

Elaborate examples can be constructed by using the CMakeLists.txt file to
specify the source files and the driver type. The driver type is used to
determine how the example should be compiled and executed. The CMakeLists.txt in
the example folder must call the `build_example` function to setup the example. 

Current driver types:

- "neko":        Pure neko with no user defined source files.
- "neko-user":   Equivalent to using makeneko to generate the executable.
- "topopt":      Topology optimization driver defined in the Neko-TOP library.
- "topopt-user": Topology optimization driver with loading of a Neko user
                 module.
- "custom":      Use the driver.f90 provided in the current example folder or
                 read the cmake variable DRIVER for a fully custom driver.

Additional source files can be added to the example by setting the EXTRA_SOURCES
variable in the CMakeLists.txt file. Preferably these files should be specified
with a full path or using the CMake variables.

Please note that the final entry in the CMakeLists.txt file should be the
call to the `build_example` function. This function will take care of the
rest of the setup.

Example of a CMakeLists.txt file:

```cmake
set(DRIVER_TYPE "custom")

# If example require a custom driver, define the source file here.
# set(DRIVER PATH/TO/CUSTOM/DRIVER.f90)

# Extra sources that need to be compiled into the driver.
# set(EXTRA_SOURCES "")

build_example()

```
